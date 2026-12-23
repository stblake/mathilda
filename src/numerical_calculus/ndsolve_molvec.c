/* Mathilda — vectorised method of lines for NDSolve.  See ndsolve_molvec.h.
 *
 * Layout.  Each spatial axis stores its nodes on a line: n nodes, or for a
 * periodic axis the M distinct nodes (the last user node is the image of the
 * first).  The unknown nodes of an axis are [u0, u0 + nu): everything but the
 * ends that carry a boundary condition.  The grid is x-fastest
 * (g = ix + nx * iy) and the unknowns are node-major: state index
 *   s = p * stride + off[k] + m,  p = px + nux * py,
 * for function k at temporal level m (0 <= m < torder[k]).
 *
 * One right-hand-side evaluation:
 *   1. fill the full grid of every function that is differentiated: interior
 *      values from the state, boundary values from the boundary conditions
 *      (a 2x2 solve per line for a u + b u_n + r == 0 at both ends);
 *   2. apply the differentiation operators along each axis (mixed
 *      derivatives as compositions) at the unknown nodes;
 *   3. run each function's compiled G_k over those arrays.
 *
 * The Jacobian: E_s, the linear part of derivative s as a map from the
 * unknowns of its function to the unknown nodes, is recovered by probing the
 * fill + operator pipeline with grouped unit vectors (nodes farther apart than
 * twice the operator's reach share a probe); the pointwise partials dG_k/d arg
 * come from central differences of the compiled G_k in argument space.
 *   J[(p,k,top), (q,l,0)] = sum_s dG_k/d arg_s (p) * E_s[p, q]
 * plus the diagonal value partials and the chain rows of second-order
 * functions.  Newton solves (I - coef J) dz = G by a sparse LU, reused while
 * coef and J are unchanged. */
#include "ndsolve_molvec.h"
#include "ndsolve_mol_internal.h"
#include "ndsolve_stencil.h"
#include "../compile/compile.h"
#include "../sparse/sparse_la.h"
#include "../sym_names.h"
#include "../sym_intern.h"
#include "../symtab.h"
#include "../attr.h"
#include "../eval.h"
#include "../common.h"
#include "../numeric.h"
#include "../interp.h"
#include "../ndarray.h"
#include "../message.h"
#include <math.h>
#include <float.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#define MV_MAXF   8              /* dependent functions                  */
#define MV_MAXORD 8              /* spatial derivative order per axis    */
#define MV_MAXARG 96             /* arguments of the compiled G          */

static NdMolvecStats g_stats;
const NdMolvecStats* nd_molvec_last_stats(void) { return &g_stats; }

/* ------------------------------------------------------------------ *
 *  Sparse rows                                                         *
 * ------------------------------------------------------------------ */
typedef struct { size_t n; int64_t* rp; int* ci; double* w; } MvCsr;

static void mv_csr_free(MvCsr* A) { free(A->rp); free(A->ci); free(A->w); memset(A, 0, sizeof *A); }

/* Dense n x n (row-major) -> CSR, dropping exact zeros. */
static void mv_csr_from_dense(MvCsr* A, const double* M, size_t n) {
    size_t nnz = 0;
    for (size_t i = 0; i < n * n; i++) if (M[i] != 0.0) nnz++;
    A->n = n; A->rp = malloc(sizeof(int64_t) * (n + 1));
    A->ci = malloc(sizeof(int) * (nnz ? nnz : 1)); A->w = malloc(sizeof(double) * (nnz ? nnz : 1));
    size_t k = 0; A->rp[0] = 0;
    for (size_t i = 0; i < n; i++) {
        for (size_t j = 0; j < n; j++) if (M[i * n + j] != 0.0) { A->ci[k] = (int)j; A->w[k] = M[i * n + j]; k++; }
        A->rp[i + 1] = (int64_t)k;
    }
}

/* ------------------------------------------------------------------ *
 *  Axes and differentiation operators                                  *
 * ------------------------------------------------------------------ */
typedef enum { MV_FD = 0, MV_CHEB, MV_FOURIER } MvKind;

typedef struct {
    const char* var;
    double lo, hi;
    size_t n;              /* stored nodes (periodic: distinct M)          */
    size_t nfull;          /* user nodes (periodic: M + 1)                 */
    double* x;             /* nfull coordinates                            */
    bool periodic;
    bool bc[2];            /* end carries a boundary condition             */
    size_t u0, nu;         /* unknown node range                           */
    MvKind kind;
    int dord;
    int maxord;            /* highest derivative order needed (>= 1)       */
    MvCsr D[MV_MAXORD + 1];
    int reach;             /* dependency reach in node index (probing)     */
    bool dense;
} MvAxis;

static void mv_axis_free(MvAxis* a) {
    free(a->x);
    for (int m = 0; m <= MV_MAXORD; m++) mv_csr_free(&a->D[m]);
}

/* Finite-difference rows of order m on the stored nodes (Fornberg; central
 * where it fits, shifted near an end; cyclic when periodic). */
static void mv_build_fd(MvAxis* a, int m) {
    size_t n = a->n;
    int npts = (m <= 2) ? (a->dord + 1) : (m + a->dord);
    if (npts < m + 1) npts = m + 1;
    if (npts > (int)n) npts = (int)n;
    if (npts > 64) npts = 64;
    MvCsr* A = &a->D[m];
    A->n = n; A->rp = malloc(sizeof(int64_t) * (n + 1));
    A->ci = malloc(sizeof(int) * n * (size_t)npts); A->w = malloc(sizeof(double) * n * (size_t)npts);
    double period = a->hi - a->lo;
    double xs[64], w[64];
    bool uniform = true;
    double h = (a->hi - a->lo) / (double)(a->nfull - 1);
    for (size_t i = 0; i + 1 < a->nfull && uniform; i++)
        if (fabs((a->x[i + 1] - a->x[i]) - h) > 1e-12 * (fabs(h) + fabs(a->x[i]))) uniform = false;
    size_t k = 0; A->rp[0] = 0;
    for (size_t j = 0; j < n; j++) {
        long lo;
        if (a->periodic) lo = (long)j - npts / 2;
        else {
            lo = (long)j - npts / 2;
            if (lo < 0) lo = 0;
            if (lo + npts > (long)n) lo = (long)n - npts;
        }
        int idx[64];
        for (int i = 0; i < npts; i++) {
            long g = lo + i;
            if (uniform) xs[i] = (double)(g - (long)j);
            else if (a->periodic) {
                long gw = ((g % (long)n) + (long)n) % (long)n;
                double wraps = (double)((g - gw) / (long)n);
                xs[i] = a->x[gw] + wraps * period - a->x[j];
            } else xs[i] = a->x[g] - a->x[j];
            idx[i] = (int)(a->periodic ? ((g % (long)n) + (long)n) % (long)n : g);
        }
        nd_fornberg_weights(m, xs, npts, 0.0, w);
        double sc = uniform ? pow(h, (double)m) : 1.0;
        for (int i = 0; i < npts; i++) {
            if (w[i] == 0.0) continue;
            /* a cyclic stencil wider than the line folds onto itself */
            bool merged = false;
            for (int64_t q = A->rp[j]; q < (int64_t)k; q++)
                if (A->ci[q] == idx[i]) { A->w[q] += w[i] / sc; merged = true; break; }
            if (!merged) { A->ci[k] = idx[i]; A->w[k] = w[i] / sc; k++; }
        }
        A->rp[j + 1] = (int64_t)k;
    }
}

/* Dense matrix power C = A^p (n x n). */
static double* mv_mat_pow(const double* A, size_t n, int p) {
    double* R = calloc(n * n, sizeof(double));
    for (size_t i = 0; i < n; i++) R[i * n + i] = 1.0;
    double* T = malloc(sizeof(double) * n * n);
    for (int e = 0; e < p; e++) {
        for (size_t i = 0; i < n; i++)
            for (size_t j = 0; j < n; j++) {
                double s = 0.0;
                for (size_t l = 0; l < n; l++) s += R[i * n + l] * A[l * n + j];
                T[i * n + j] = s;
            }
        memcpy(R, T, sizeof(double) * n * n);
    }
    free(T);
    return R;
}

/* Spectral differentiation: Chebyshev-Gauss-Lobatto (barycentric, with the
 * negative-sum diagonal) or Fourier (periodic). */
static void mv_build_spectral(MvAxis* a) {
    size_t n = a->n;
    double* D1 = calloc(n * n, sizeof(double));
    double* D2 = NULL;
    if (a->kind == MV_CHEB) {
        double* bw = malloc(sizeof(double) * n);
        for (size_t j = 0; j < n; j++) bw[j] = ((j % 2) ? -1.0 : 1.0) * ((j == 0 || j == n - 1) ? 0.5 : 1.0);
        for (size_t i = 0; i < n; i++) {
            double s = 0.0;
            for (size_t j = 0; j < n; j++) {
                if (i == j) continue;
                double v = (bw[j] / bw[i]) / (a->x[i] - a->x[j]);
                D1[i * n + j] = v; s += v;
            }
            D1[i * n + i] = -s;
        }
        free(bw);
    } else {
        double L = a->hi - a->lo, ht = 2.0 * M_PI / (double)n, sc = 2.0 * M_PI / L;
        D2 = calloc(n * n, sizeof(double));
        for (size_t i = 0; i < n; i++)
            for (size_t j = 0; j < n; j++) {
                long dk = (long)i - (long)j;
                double sg = (labs(dk) % 2) ? -1.0 : 1.0;
                if (dk == 0) {
                    D2[i * n + j] = ((n % 2) == 0 ? -M_PI * M_PI / (3.0 * ht * ht) - 1.0 / 6.0
                                                  : -M_PI * M_PI / (3.0 * ht * ht) + 1.0 / 12.0) * sc * sc;
                    continue;
                }
                double arg = (double)dk * ht / 2.0;
                if ((n % 2) == 0) {
                    D1[i * n + j] = 0.5 * sg / tan(arg) * sc;
                    D2[i * n + j] = -0.5 * sg / (sin(arg) * sin(arg)) * sc * sc;
                } else {
                    D1[i * n + j] = 0.5 * sg / sin(arg) * sc;
                    D2[i * n + j] = -0.5 * sg * cos(arg) / (sin(arg) * sin(arg)) * sc * sc;
                }
            }
    }
    for (int m = 1; m <= a->maxord; m++) {
        double* Dm;
        if (a->kind == MV_FOURIER) {
            double* P = mv_mat_pow(D2, n, m / 2);
            if (m % 2) {
                Dm = calloc(n * n, sizeof(double));
                for (size_t i = 0; i < n; i++)
                    for (size_t j = 0; j < n; j++) {
                        double s = 0.0;
                        for (size_t l = 0; l < n; l++) s += D1[i * n + l] * P[l * n + j];
                        Dm[i * n + j] = s;
                    }
                free(P);
            } else Dm = P;
        } else Dm = mv_mat_pow(D1, n, m);
        mv_csr_from_dense(&a->D[m], Dm, n);
        free(Dm);
    }
    free(D1); free(D2);
}

static int mv_cyc(long d, size_t n, bool periodic) {
    long a = labs(d);
    if (periodic && (long)n - a < a) a = (long)n - a;
    return (int)a;
}

static void mv_axis_build(MvAxis* a) {
    if (a->kind == MV_FD) { for (int m = 1; m <= a->maxord; m++) mv_build_fd(a, m); }
    else mv_build_spectral(a);
    a->u0 = (!a->periodic && a->bc[0]) ? 1 : 0;
    a->nu = a->n - a->u0 - ((!a->periodic && a->bc[1]) ? 1 : 0);
    /* reach: the operator rows, plus a boundary row eliminated into them */
    int ro = 0, rb = 0;
    for (int m = 1; m <= a->maxord; m++) {
        MvCsr* A = &a->D[m];
        for (size_t i = 0; i < A->n; i++)
            for (int64_t q = A->rp[i]; q < A->rp[i + 1]; q++) {
                int r = mv_cyc((long)A->ci[q] - (long)i, a->n, a->periodic);
                if (r > ro) ro = r;
            }
    }
    if (!a->periodic) {
        MvCsr* A = &a->D[1];
        for (int e = 0; e < 2; e++) {
            if (!a->bc[e]) continue;
            size_t i = e ? a->n - 1 : 0;
            for (int64_t q = A->rp[i]; q < A->rp[i + 1]; q++) {
                int r = mv_cyc((long)A->ci[q] - (long)i, a->n, false);
                if (r > rb) rb = r;
            }
        }
    }
    a->reach = ro + rb;
    a->dense = (2 * a->reach + 1 >= (int)a->nu) || a->kind != MV_FD;
}

/* ------------------------------------------------------------------ *
 *  Compiled programs                                                   *
 * ------------------------------------------------------------------ */
typedef struct {
    CompiledProgram* arr;     /* array signature (t scalar, the rest rank 1) */
    CompiledProgram* sca;     /* all-scalar signature, run node by node     */
    bool is_const; double cval;
    int deps[MV_MAXARG]; int ndeps;
    /* affine in the state arguments with constant coefficients (heat, wave,
     * advection): out = c0 + sum lc[i] * arg[li[i]], no program run */
    bool linear; double c0; int nlin; int li[MV_MAXARG]; double lc[MV_MAXARG];
} MvProg;

static void mv_prog_free(MvProg* p) { compiled_free(p->arr); compiled_free(p->sca); memset(p, 0, sizeof *p); }

/* Argument kinds of G. */
typedef enum { MA_T = 0, MA_COORD, MA_VAL, MA_DER } MvArgKind;
typedef struct {
    MvArgKind kind;
    int axis;              /* MA_COORD                                 */
    int fn, level;         /* MA_VAL / MA_DER                          */
    int ord[2];            /* MA_DER                                   */
    const char* name;      /* interned argument symbol                 */
    double* buf;           /* nu_total values at the unknown nodes      */
    Expr* nda;             /* NDArray wrapping buf (owns it)           */
} MvArg;

typedef struct {
    const char* name; bool applied; int torder; int off;
    Expr* G;                                  /* solved top derivative   */
    Expr* ic[2];
    /* boundary data per axis per end: a u + b u_n + r == 0 */
    Expr *ba[2][2], *bb[2][2], *br[2][2];
    MvProg pa[2][2], pb[2][2], pr[2][2];
    double *va[2][2], *vb[2][2], *vr[2][2];   /* per transverse node       */
    bool tdep_ab[2][2], tdep_r[2][2];
    bool periodic[2];
    MvProg g;
    bool differentiated;                       /* needs the full-grid fill */
} MvFunc;

typedef struct {
    int ns, nf;
    const char* tvar;
    MvAxis ax[2];
    MvFunc F[MV_MAXF];
    int stride;
    size_t Ng, Nu, d;
    MvArg arg[MV_MAXARG]; int narg;
    const char* argnames[MV_MAXARG];
    bool use_array;
    /* work */
    double* full[MV_MAXF];       /* full grids                              */
    double* tmp;                 /* Ng scratch (mixed derivatives)          */
    double* gout;                /* Nu                                      */
    double* gp; double* gm;      /* partial scratch                          */
    double* scal_args;           /* scalar-path argument vector              */
    double tcur;                 /* time the boundary data were evaluated at */
    bool bc_valid;
    /* Jacobian */
    MvCsr E[MV_MAXARG];          /* linear part of each derivative argument  */
    bool E_valid;
    bool E_tdep;                 /* boundary coefficients depend on t        */
    int64_t *jrp; int64_t *jci; double* jx; size_t jnnz;
    bool J_valid;
    SpFactor* fac; double fac_coef; bool fac_valid;
    double* mx;                  /* I - coef J values                        */
    /* Newton scratch */
    double *nz, *nf_, *ng, *ndz;
    NdTol tol;
} MvEng;

/* Evaluate prog over the Nu unknown nodes (arguments from E->arg), into out. */
static bool mv_prog_eval(MvEng* E, MvProg* p, double t, double* out) {
    size_t Nu = E->Nu;
    if (p->is_const) { for (size_t i = 0; i < Nu; i++) out[i] = p->cval; return true; }
    if (p->linear) {
        for (size_t i = 0; i < Nu; i++) out[i] = p->c0;
        for (int k = 0; k < p->nlin; k++) {
            const double* b = E->arg[p->li[k]].buf; double c = p->lc[k];
            for (size_t i = 0; i < Nu; i++) out[i] += c * b[i];
        }
        return true;
    }
    if (p->arr) {
        CompileValue av[MV_MAXARG];
        for (int a = 0; a < E->narg; a++) {
            if (E->arg[a].kind == MA_T) { av[a].type = CT_REAL; av[a].v.r = t; }
            else { av[a].type = CT_ARRAY(CT_REAL, 1); av[a].v.a = E->arg[a].nda; }
        }
        CompileValue r; memset(&r, 0, sizeof r);
        if (!compiled_eval(p->arr, av, &r)) return false;
        bool ok = true;
        if (r.type == CT_REAL) { for (size_t i = 0; i < Nu; i++) out[i] = r.v.r; }
        else if (r.type == CT_INT) { for (size_t i = 0; i < Nu; i++) out[i] = (double)r.v.i; }
        else if (CT_IS_ARRAY(r.type) && r.v.a && r.v.a->type == EXPR_NDARRAY
                 && (size_t)ndarray_size(r.v.a) == Nu) {
            const Expr* a = r.v.a;
            NDType dt = (NDType)a->data.ndarray.dtype;
            if (dt == NDT_FLOAT64) memcpy(out, a->data.ndarray.data, sizeof(double) * Nu);
            else for (size_t i = 0; i < Nu; i++) { double im; ndt_get(a->data.ndarray.data, i, dt, &out[i], &im); }
        } else ok = false;
        if (CT_IS_ARRAY(r.type) && r.v.a) expr_free(r.v.a);
        if (ok) for (size_t i = 0; i < Nu; i++) if (!isfinite(out[i])) { ok = false; break; }
        return ok;
    }
    if (p->sca) {
        double* A = E->scal_args;
        for (size_t i = 0; i < Nu; i++) {
            for (int a = 0; a < E->narg; a++)
                A[a] = (E->arg[a].kind == MA_T) ? t : E->arg[a].buf[i];
            if (!compiled_eval_real(p->sca, A, &out[i])) return false;
        }
        return true;
    }
    return false;
}

static bool mv_is_number(Expr* e, double* v) {
    return nd_eval_to_double(e, numeric_machine_spec(), v) && isfinite(*v);
}

/* Compile `body` over the engine's argument list. */
static bool mv_prog_compile(MvEng* E, Expr* body, MvProg* p) {
    memset(p, 0, sizeof *p);
    Expr* b = eval_and_free(expr_copy(body));
    if (!b) return false;
    double v;
    if (mv_is_number(b, &v)) { p->is_const = true; p->cval = v; expr_free(b); return true; }
    CompileType ty[MV_MAXARG];
    if (E->use_array) {
        for (int a = 0; a < E->narg; a++) ty[a] = (E->arg[a].kind == MA_T) ? CT_REAL : CT_ARRAY(CT_REAL, 1);
        p->arr = compile_expr(b, E->argnames, ty, (size_t)E->narg);
        if (p->arr) {
            CompileType rt = compiled_result_type(p->arr);
            if (!(rt == CT_REAL || rt == CT_INT || rt == CT_ARRAY(CT_REAL, 1) || rt == CT_ARRAY(CT_INT, 1))) {
                compiled_free(p->arr); p->arr = NULL;
            }
        }
    }
    if (!p->arr) {
        for (int a = 0; a < E->narg; a++) ty[a] = CT_REAL;
        p->sca = compile_expr(b, E->argnames, ty, (size_t)E->narg);
        if (p->sca && compiled_result_type(p->sca) != CT_REAL) { compiled_free(p->sca); p->sca = NULL; }
    }
    CompiledProgram* q = p->arr ? p->arr : p->sca;
    if (q) {
        int deps[MV_MAXARG + 1];
        size_t nd = compiled_arg_deps(q, deps, MV_MAXARG);
        p->ndeps = (int)nd;
        for (size_t i = 0; i < nd; i++) p->deps[i] = deps[i];
        /* the affine fast path: every partial in a state argument a number,
         * and nothing left once they are removed but a number */
        bool lin = true;
        Expr* zero = expr_new_integer(0);
        Expr* lits[MV_MAXARG]; Expr* subs[MV_MAXARG]; int nl = 0;
        for (int i = 0; i < p->ndeps && lin; i++) {
            int a = p->deps[i];
            if (a < 0 || a >= E->narg) { lin = false; break; }
            if (E->arg[a].kind == MA_T || E->arg[a].kind == MA_COORD) { lin = false; break; }
            Expr* sy = expr_new_symbol(E->arg[a].name);
            Expr* da[2] = { expr_copy(b), expr_copy(sy) };
            Expr* dv = eval_and_free(expr_new_function(expr_new_symbol(SYM_D), da, 2));
            double c;
            if (dv && mv_is_number(dv, &c)) { p->li[p->nlin] = a; p->lc[p->nlin] = c; p->nlin++; }
            else lin = false;
            expr_free(dv);
            lits[nl] = sy; subs[nl] = zero; nl++;
        }
        if (lin) {
            Expr* rest = nd_replace_all(expr_copy(b), lits, subs, (size_t)nl);
            lin = rest && mv_is_number(rest, &p->c0);
            expr_free(rest);
        }
        for (int i = 0; i < nl; i++) expr_free(lits[i]);
        expr_free(zero);
        p->linear = lin;
        if (!lin) p->nlin = 0;
    }
    expr_free(b);
    return q != NULL;
}

/* A scalar program in (t, s): boundary coefficients (s tangential). */
static bool mv_bc_compile(const char* tvar, const char* svar, Expr* body, MvProg* p) {
    memset(p, 0, sizeof *p);
    Expr* b = eval_and_free(expr_copy(body));
    double v;
    if (b && mv_is_number(b, &v)) { p->is_const = true; p->cval = v; expr_free(b); return true; }
    const char* nm[2] = { tvar, svar ? svar : intern_symbol("NDSolve`mvS") };
    CompileType ty[2] = { CT_REAL, CT_REAL };
    p->sca = b ? compile_expr(b, nm, ty, 2) : NULL;
    if (p->sca && compiled_result_type(p->sca) != CT_REAL) { compiled_free(p->sca); p->sca = NULL; }
    expr_free(b);
    return p->sca != NULL;
}

static bool mv_bc_eval(MvProg* p, double t, double s, double* out) {
    if (p->is_const) { *out = p->cval; return true; }
    double a[2] = { t, s };
    return compiled_eval_real(p->sca, a, out) && isfinite(*out);
}

/* ------------------------------------------------------------------ *
 *  Boundary data, fill, derivatives                                    *
 * ------------------------------------------------------------------ */
/* the transverse axis of axis a in 2-D (-1 in 1-D) */
static int mv_trans(const MvEng* E, int a) { return E->ns == 2 ? 1 - a : -1; }

static bool mv_bc_values(MvEng* E, double t, bool ab_too) {
    for (int k = 0; k < E->nf; k++) {
        MvFunc* F = &E->F[k];
        for (int a = 0; a < E->ns; a++) {
            if (E->ax[a].periodic) continue;
            int tr = mv_trans(E, a);
            size_t nt = tr >= 0 ? E->ax[tr].n : 1;
            for (int e = 0; e < 2; e++) {
                if (!E->ax[a].bc[e]) continue;
                bool doab = ab_too || F->tdep_ab[a][e];
                if (!doab && !F->tdep_r[a][e] && E->bc_valid) continue;
                for (size_t j = 0; j < nt; j++) {
                    double s = tr >= 0 ? E->ax[tr].x[j] : 0.0;
                    if (doab || !E->bc_valid) {
                        if (!mv_bc_eval(&F->pa[a][e], t, s, &F->va[a][e][j])) return false;
                        if (!mv_bc_eval(&F->pb[a][e], t, s, &F->vb[a][e][j])) return false;
                    }
                    if (!mv_bc_eval(&F->pr[a][e], t, s, &F->vr[a][e][j])) return false;
                }
            }
        }
    }
    E->tcur = t; E->bc_valid = true;
    return true;
}

/* Solve the boundary values on one line of axis a (base, step) of grid U.
 * `affine`: include the r terms (false: the linear part only). */
static bool mv_line_bc(MvEng* E, MvFunc* F, int a, size_t j, double* U, size_t base, size_t step,
                       bool affine) {
    MvAxis* A = &E->ax[a];
    MvCsr* D = &A->D[1];
    size_t n = A->n, iL = 0, iR = n - 1;
    double M[2][2] = { { 0, 0 }, { 0, 0 } }, rhs[2] = { 0, 0 };
    bool g[2] = { A->bc[0], A->bc[1] };
    for (int e = 0; e < 2; e++) {
        if (!g[e]) continue;
        size_t row = e ? iR : iL;
        double av = F->va[a][e][j], bv = F->vb[a][e][j], rv = affine ? F->vr[a][e][j] : 0.0;
        double S = 0.0, cL = 0.0, cR = 0.0;
        if (bv != 0.0)
            for (int64_t q = D->rp[row]; q < D->rp[row + 1]; q++) {
                size_t c = (size_t)D->ci[q];
                if (c == iL && g[0]) cL += D->w[q];
                else if (c == iR && g[1]) cR += D->w[q];
                else S += D->w[q] * U[base + c * step];
            }
        M[e][0] = bv * cL + (e == 0 ? av : 0.0);
        M[e][1] = bv * cR + (e == 1 ? av : 0.0);
        rhs[e] = -(rv + bv * S);
    }
    if (g[0] && g[1]) {
        double det = M[0][0] * M[1][1] - M[0][1] * M[1][0];
        if (det == 0.0 || !isfinite(det)) return false;
        U[base + iL * step] = (rhs[0] * M[1][1] - M[0][1] * rhs[1]) / det;
        U[base + iR * step] = (M[0][0] * rhs[1] - M[1][0] * rhs[0]) / det;
    } else if (g[0]) {
        if (M[0][0] == 0.0) return false;
        U[base] = rhs[0] / M[0][0];
    } else if (g[1]) {
        if (M[1][1] == 0.0) return false;
        U[base + iR * step] = rhs[1] / M[1][1];
    }
    return true;
}

/* Full grid of function k from its unknown-node values v (stride vs). */
static bool mv_fill(MvEng* E, int k, const double* v, size_t vs, double* U, bool affine) {
    MvAxis* X = &E->ax[0];
    size_t nx = X->n, ny = E->ns == 2 ? E->ax[1].n : 1;
    size_t nux = X->nu, nuy = E->ns == 2 ? E->ax[1].nu : 1;
    size_t u0x = X->u0, u0y = E->ns == 2 ? E->ax[1].u0 : 0;
    MvFunc* F = &E->F[k];
    if (E->ns == 2 && (E->ax[0].bc[0] || E->ax[0].bc[1] || E->ax[1].bc[0] || E->ax[1].bc[1]))
        memset(U, 0, sizeof(double) * nx * ny);
    for (size_t py = 0; py < nuy; py++)
        for (size_t px = 0; px < nux; px++)
            U[(u0x + px) + nx * (u0y + py)] = v[(px + nux * py) * vs];
    if (!X->periodic && (X->bc[0] || X->bc[1]))
        for (size_t py = 0; py < nuy; py++)
            if (!mv_line_bc(E, F, 0, u0y + py, U, nx * (u0y + py), 1, affine)) return false;
    if (E->ns == 2) {
        MvAxis* Yx = &E->ax[1];
        if (!Yx->periodic && (Yx->bc[0] || Yx->bc[1]))
            for (size_t ix = 0; ix < nx; ix++)
                if (!mv_line_bc(E, F, 1, ix, U, ix, nx, affine)) return false;
    }
    return true;
}

/* Derivative (ox, oy) of the full grid U at the unknown nodes -> out (Nu). */
static void mv_deriv(MvEng* E, const int ord[2], const double* U, double* out) {
    MvAxis* X = &E->ax[0];
    size_t nx = X->n, nux = X->nu, u0x = X->u0;
    if (E->ns == 1) {
        MvCsr* D = &X->D[ord[0]];
        for (size_t p = 0; p < nux; p++) {
            size_t r = u0x + p; double s = 0.0;
            for (int64_t q = D->rp[r]; q < D->rp[r + 1]; q++) s += D->w[q] * U[D->ci[q]];
            out[p] = s;
        }
        return;
    }
    MvAxis* Y = &E->ax[1];
    size_t ny = Y->n, nuy = Y->nu, u0y = Y->u0;
    if (ord[1] == 0 || ord[0] == 0) {
        int a = ord[1] == 0 ? 0 : 1;
        MvCsr* D = &E->ax[a].D[ord[a]];
        for (size_t py = 0; py < nuy; py++)
            for (size_t px = 0; px < nux; px++) {
                size_t ix = u0x + px, iy = u0y + py; double s = 0.0;
                if (a == 0) for (int64_t q = D->rp[ix]; q < D->rp[ix + 1]; q++) s += D->w[q] * U[(size_t)D->ci[q] + nx * iy];
                else        for (int64_t q = D->rp[iy]; q < D->rp[iy + 1]; q++) s += D->w[q] * U[ix + nx * (size_t)D->ci[q]];
                out[px + nux * py] = s;
            }
        return;
    }
    /* mixed: y first on every column of the unknown rows, then x */
    MvCsr* Dy = &Y->D[ord[1]]; MvCsr* Dx = &X->D[ord[0]];
    double* T = E->tmp;
    for (size_t py = 0; py < nuy; py++) {
        size_t iy = u0y + py;
        for (size_t ix = 0; ix < nx; ix++) {
            double s = 0.0;
            for (int64_t q = Dy->rp[iy]; q < Dy->rp[iy + 1]; q++) s += Dy->w[q] * U[ix + nx * (size_t)Dy->ci[q]];
            T[ix + nx * py] = s;
        }
    }
    for (size_t py = 0; py < nuy; py++)
        for (size_t px = 0; px < nux; px++) {
            size_t ix = u0x + px; double s = 0.0;
            for (int64_t q = Dx->rp[ix]; q < Dx->rp[ix + 1]; q++) s += Dx->w[q] * T[(size_t)Dx->ci[q] + nx * py];
            out[px + nux * py] = s;
        }
    (void)ny;
}

/* Load every argument buffer at (t, Y). */
static bool mv_load_args(MvEng* E, double t, const double* Y) {
    if (!E->bc_valid || E->tcur != t) if (!mv_bc_values(E, t, false)) return false;
    for (int k = 0; k < E->nf; k++)
        if (E->F[k].differentiated)
            if (!mv_fill(E, k, Y + E->F[k].off, (size_t)E->stride, E->full[k], true)) return false;
    for (int a = 0; a < E->narg; a++) {
        MvArg* A = &E->arg[a];
        if (A->kind == MA_VAL) {
            size_t o = (size_t)(E->F[A->fn].off + A->level);
            for (size_t p = 0; p < E->Nu; p++) A->buf[p] = Y[p * (size_t)E->stride + o];
        } else if (A->kind == MA_DER) {
            mv_deriv(E, A->ord, E->full[A->fn], A->buf);
        }
    }
    return true;
}

static bool mv_rhs(MvEng* E, double t, const double* Y, double* out) {
    g_stats.nrhs++;
    if (!mv_load_args(E, t, Y)) return false;
    size_t st = (size_t)E->stride;
    for (int k = 0; k < E->nf; k++) {
        MvFunc* F = &E->F[k];
        if (!mv_prog_eval(E, &F->g, t, E->gout)) return false;
        size_t top = (size_t)(F->off + F->torder - 1);
        for (size_t p = 0; p < E->Nu; p++) {
            for (int m = 0; m + 1 < F->torder; m++)
                out[p * st + (size_t)(F->off + m)] = Y[p * st + (size_t)(F->off + m + 1)];
            out[p * st + top] = E->gout[p];
        }
    }
    return true;
}

/* ------------------------------------------------------------------ *
 *  Jacobian                                                            *
 * ------------------------------------------------------------------ */
/* colour of unknown node q along axis a, and the number of colours */
static int mv_ncolor(const MvAxis* A, int* C) {
    if (A->dense) { *C = (int)A->nu; return (int)A->nu; }
    int c = 2 * A->reach + 1;
    *C = c;
    if (A->periodic && (A->nu % (size_t)c) != 0) {
        size_t full = (A->nu / (size_t)c) * (size_t)c;
        return c + (int)(A->nu - full);
    }
    return c;
}
static int mv_color_of(const MvAxis* A, int C, size_t q) {
    if (A->dense) return (int)q;
    size_t full = (A->nu / (size_t)C) * (size_t)C;
    if (A->periodic && q >= full) return C + (int)(q - full);
    return (int)(q % (size_t)C);
}
/* the unknown node of colour c within reach of p along A (-1 none) */
static long mv_decode(const MvAxis* A, int C, size_t p, int c) {
    if (A->dense) return c;
    long R = A->reach;
    for (long dq = -R; dq <= R; dq++) {
        long q = (long)p + dq;
        if (A->periodic) q = ((q % (long)A->nu) + (long)A->nu) % (long)A->nu;
        else if (q < 0 || q >= (long)A->nu) continue;
        if (mv_color_of(A, C, (size_t)q) == c) return q;
    }
    return -1;
}

/* Recover E_s (linear part of each derivative argument) by probing. */
static bool mv_build_E(MvEng* E, double t) {
    if (!mv_bc_values(E, t, true)) return false;
    int Cx, Cy = 1, ncx = mv_ncolor(&E->ax[0], &Cx), ncy = 1;
    if (E->ns == 2) ncy = mv_ncolor(&E->ax[1], &Cy);
    size_t Nu = E->Nu, nux = E->ax[0].nu;
    double* v = malloc(sizeof(double) * Nu);
    double* o = malloc(sizeof(double) * Nu);
    /* per derivative argument, accumulate triplets row-wise */
    for (int a = 0; a < E->narg; a++) {
        if (E->arg[a].kind != MA_DER) continue;
        mv_csr_free(&E->E[a]);
        size_t cap = Nu * 8, nnz = 0;
        int* ti = malloc(sizeof(int) * cap); int* tj = malloc(sizeof(int) * cap); double* tw = malloc(sizeof(double) * cap);
        int fn = E->arg[a].fn;
        for (int cy = 0; cy < ncy; cy++)
            for (int cx = 0; cx < ncx; cx++) {
                for (size_t p = 0; p < Nu; p++) {
                    size_t px = p % nux, py = p / nux;
                    bool on = mv_color_of(&E->ax[0], Cx, px) == cx &&
                              (E->ns == 1 || mv_color_of(&E->ax[1], Cy, py) == cy);
                    v[p] = on ? 1.0 : 0.0;
                }
                if (!mv_fill(E, fn, v, 1, E->full[fn], false)) { free(v); free(o); free(ti); free(tj); free(tw); return false; }
                mv_deriv(E, E->arg[a].ord, E->full[fn], o);
                g_stats.nprobe++;
                for (size_t p = 0; p < Nu; p++) {
                    if (o[p] == 0.0) continue;
                    size_t px = p % nux, py = p / nux;
                    long qx = mv_decode(&E->ax[0], Cx, px, cx);
                    long qy = E->ns == 2 ? mv_decode(&E->ax[1], Cy, py, cy) : 0;
                    if (qx < 0 || qy < 0) continue;
                    if (nnz == cap) {
                        cap *= 2;
                        ti = realloc(ti, sizeof(int) * cap); tj = realloc(tj, sizeof(int) * cap);
                        tw = realloc(tw, sizeof(double) * cap);
                    }
                    ti[nnz] = (int)p; tj[nnz] = (int)((size_t)qx + nux * (size_t)qy); tw[nnz] = o[p]; nnz++;
                }
            }
        /* triplets -> CSR (rows) */
        MvCsr* M = &E->E[a];
        M->n = Nu; M->rp = calloc(Nu + 1, sizeof(int64_t));
        M->ci = malloc(sizeof(int) * (nnz ? nnz : 1)); M->w = malloc(sizeof(double) * (nnz ? nnz : 1));
        for (size_t i = 0; i < nnz; i++) M->rp[ti[i] + 1]++;
        for (size_t i = 0; i < Nu; i++) M->rp[i + 1] += M->rp[i];
        int64_t* fill = malloc(sizeof(int64_t) * (Nu + 1));
        memcpy(fill, M->rp, sizeof(int64_t) * (Nu + 1));
        for (size_t i = 0; i < nnz; i++) { int64_t at = fill[ti[i]]++; M->ci[at] = tj[i]; M->w[at] = tw[i]; }
        free(fill); free(ti); free(tj); free(tw);
    }
    free(v); free(o);
    E->E_valid = true;
    E->bc_valid = false;     /* the next fill re-reads the affine data at its own time */
    return true;
}

/* Assemble J at (t, Y) into CSR (rebuilt each time; pattern includes the
 * diagonal). */
static bool mv_jacobian(MvEng* E, double t, const double* Y) {
    g_stats.njac++;
    if (!E->E_valid || E->E_tdep) if (!mv_build_E(E, t)) return false;
    if (!mv_load_args(E, t, Y)) return false;
    size_t Nu = E->Nu, st = (size_t)E->stride, d = E->d;
    /* pointwise partials gk[a][p] of each G_k by central differences */
    double* part[MV_MAXF][MV_MAXARG];
    memset(part, 0, sizeof part);
    for (int k = 0; k < E->nf; k++) {
        MvProg* g = &E->F[k].g;
        for (int di = 0; di < g->ndeps; di++) {
            int a = g->deps[di];
            if (a < 0 || a >= E->narg || E->arg[a].kind == MA_T || E->arg[a].kind == MA_COORD) continue;
            double* buf = E->arg[a].buf;
            double* save = malloc(sizeof(double) * Nu);
            double* dlt = malloc(sizeof(double) * Nu);
            memcpy(save, buf, sizeof(double) * Nu);
            for (size_t p = 0; p < Nu; p++) dlt[p] = 6.0554544523933395e-06 * (fabs(save[p]) + 1.0);
            for (size_t p = 0; p < Nu; p++) buf[p] = save[p] + dlt[p];
            bool ok = mv_prog_eval(E, g, t, E->gp);
            for (size_t p = 0; p < Nu; p++) buf[p] = save[p] - dlt[p];
            ok = ok && mv_prog_eval(E, g, t, E->gm);
            memcpy(buf, save, sizeof(double) * Nu);
            free(save);
            if (!ok) { free(dlt); for (int kk = 0; kk <= k; kk++) for (int aa = 0; aa < E->narg; aa++) free(part[kk][aa]); return false; }
            for (size_t p = 0; p < Nu; p++) dlt[p] = (E->gp[p] - E->gm[p]) / (2.0 * dlt[p]);
            part[k][a] = dlt;
        }
    }
    /* row-wise assembly with a column marker */
    size_t cap = d * 8 + 16, nnz = 0;
    int64_t* rp = malloc(sizeof(int64_t) * (d + 1));
    int64_t* ci = malloc(sizeof(int64_t) * cap); double* x = malloc(sizeof(double) * cap);
    long* mark = malloc(sizeof(long) * d);
    for (size_t i = 0; i < d; i++) mark[i] = -1;
    rp[0] = 0;
    for (size_t p = 0; p < Nu; p++)
        for (int k = 0; k < E->nf; k++) {
            MvFunc* F = &E->F[k];
            for (int m = 0; m < F->torder; m++) {
                size_t row = p * st + (size_t)(F->off + m);
                size_t rstart = nnz;
#define MV_ADD(col_, val_) do { size_t c_ = (col_); \
        if (mark[c_] >= (long)rstart) x[mark[c_]] += (val_); \
        else { if (nnz == cap) { cap *= 2; ci = realloc(ci, sizeof(int64_t) * cap); x = realloc(x, sizeof(double) * cap); } \
               mark[c_] = (long)nnz; ci[nnz] = (int64_t)c_; x[nnz] = (val_); nnz++; } } while (0)
                MV_ADD(row, 0.0);
                if (m + 1 < F->torder) { MV_ADD(row + 1, 1.0); }
                else {
                    for (int a = 0; a < E->narg; a++) {
                        double* g = part[k][a];
                        if (!g || g[p] == 0.0) continue;
                        MvArg* A = &E->arg[a];
                        if (A->kind == MA_VAL) { MV_ADD(p * st + (size_t)(E->F[A->fn].off + A->level), g[p]); }
                        else if (A->kind == MA_DER) {
                            MvCsr* M = &E->E[a];
                            size_t loff = (size_t)E->F[A->fn].off;
                            for (int64_t q = M->rp[p]; q < M->rp[p + 1]; q++)
                                MV_ADD((size_t)M->ci[q] * st + loff, g[p] * M->w[q]);
                        }
                    }
                }
#undef MV_ADD
                rp[row + 1] = (int64_t)nnz;
                (void)rstart;
            }
        }
    /* rows were produced in increasing order (node-major), rp is complete */
    free(mark);
    for (int k = 0; k < E->nf; k++) for (int a = 0; a < E->narg; a++) free(part[k][a]);
    free(E->jrp); free(E->jci); free(E->jx); free(E->mx);
    E->jrp = rp; E->jci = ci; E->jx = x; E->jnnz = nnz;
    E->mx = malloc(sizeof(double) * (nnz ? nnz : 1));
    E->J_valid = true; E->fac_valid = false;
    g_stats.jac_nnz = (int64_t)nnz;
    return true;
}

static bool mv_factor(MvEng* E, double coef) {
    spf_free(E->fac); E->fac = NULL;
    size_t d = E->d;
    for (size_t i = 0; i < d; i++)
        for (int64_t q = E->jrp[i]; q < E->jrp[i + 1]; q++)
            E->mx[q] = ((size_t)E->jci[q] == i ? 1.0 : 0.0) - coef * E->jx[q];
    SpMat M; memset(&M, 0, sizeof M);
    M.m = M.n = (int64_t)d; M.nnz = (int64_t)E->jnnz;
    M.rp = E->jrp; M.ci = E->jci; M.x = E->mx; M.cplx = false;
    SpfStatus st;
    E->fac = spf_factor(&M, SPF_WANT_LU, &st);
    g_stats.nlu++;
    if (!E->fac) return false;
    E->fac_coef = coef; E->fac_valid = true;
    return true;
}

/* ------------------------------------------------------------------ *
 *  NdProblem hooks                                                     *
 * ------------------------------------------------------------------ */
static bool mv_hook_rhs(NdProblem* P, double t, const double* Y, double* out) {
    return mv_rhs((MvEng*)P->hook_ctx, t, Y, out);
}

static bool mv_hook_jac(NdProblem* P, double t, const double* Y, double* J) {
    MvEng* E = (MvEng*)P->hook_ctx;
    if (!mv_jacobian(E, t, Y)) return false;
    size_t d = E->d;
    memset(J, 0, sizeof(double) * d * d);
    for (size_t i = 0; i < d; i++)
        for (int64_t q = E->jrp[i]; q < E->jrp[i + 1]; q++) J[i * d + (size_t)E->jci[q]] = E->jx[q];
    return true;
}

static bool mv_hook_jac_csr(NdProblem* P, double t, const double* Y, const int64_t** rp,
                            const int64_t** ci, const double** x) {
    MvEng* E = (MvEng*)P->hook_ctx;
    if (!mv_jacobian(E, t, Y)) return false;
    *rp = E->jrp; *ci = E->jci; *x = E->jx;
    return true;
}

/* Modified Newton for Z = Ybase + coef f(t1, Z) + rc, with the sparse
 * iteration matrix reused while J and coef are unchanged; a stale J that
 * does not converge is refreshed once (scipy BDF's policy). */
static bool mv_hook_newton(NdProblem* P, double t1, const double* Ybase, double h, double theta,
                           const double* rc, const double* Zguess, double* Ynew, NdTol tol) {
    MvEng* E = (MvEng*)P->hook_ctx;
    size_t d = E->d;
    double coef = h * theta;
    double rt = tol.rtol > 1e-300 ? tol.rtol : 1e-300;
    double ntol = 10.0 * DBL_EPSILON / rt;
    double cap = sqrt(rt) < 0.03 ? sqrt(rt) : 0.03;
    if (ntol < cap) ntol = cap;
    /* The factor of I - c J is kept while c stays within 30% of the
     * coefficient it was built with (CVODE's rule); the residual always uses
     * the true coefficient, so a stale factor only slows the iteration.  A
     * failed iteration refactors at the exact coefficient, then refreshes J. */
    bool fresh = false, exact = false;
    for (int attempt = 0; attempt < 3; attempt++) {
        if (!E->J_valid) { if (!mv_jacobian(E, t1, Zguess ? Zguess : Ybase)) return false; fresh = true; }
        bool reuse = E->fac_valid && !exact && fabs(coef / E->fac_coef - 1.0) <= 0.3;
        if (!reuse) {
            if (!mv_factor(E, coef)) {
                if (fresh) return false;
                E->J_valid = false; continue;
            }
            exact = true;
        }
        memcpy(E->nz, Zguess ? Zguess : Ybase, sizeof(double) * d);
        double prev = 0.0, rate = -1.0;
        bool conv = false;
        for (int it = 0; it < 6; it++) {
            g_stats.nnewton++;
            if (!mv_rhs(E, t1, E->nz, E->nf_)) break;
            for (size_t i = 0; i < d; i++)
                E->ndz[i] = E->nz[i] - Ybase[i] - coef * E->nf_[i] - (rc ? rc[i] : 0.0);
            if (!spf_solve(E->fac, E->ndz, E->ndz, 1, false)) break;
            for (size_t i = 0; i < d; i++) E->nz[i] -= E->ndz[i];
            double dn = nd_wrms_norm(d, E->ndz, E->nz, NULL, tol);
            if (it > 0) rate = prev > 0.0 ? dn / prev : 0.0;
            if (dn == 0.0 || (rate >= 0.0 && rate < 1.0 && rate / (1.0 - rate) * dn < ntol)
                || (rate < 0.0 && dn < 1e-3 * ntol)) { conv = true; break; }
            if (rate >= 1.0) break;
            prev = dn;
        }
        if (conv) { memcpy(Ynew, E->nz, sizeof(double) * d); return true; }
        if (!exact) { exact = true; E->fac_valid = false; continue; }   /* refactor at this c */
        if (fresh) return false;
        E->J_valid = false;          /* stale Jacobian: refresh and retry */
        exact = false;
    }
    return false;
}

/* ------------------------------------------------------------------ *
 *  Equation analysis                                                   *
 * ------------------------------------------------------------------ */
typedef struct {
    int fn;                /* function index                              */
    int ord[3];            /* derivative orders (t, x, y)                 */
    const Expr* args[3];
    const Expr* node;      /* the whole application                       */
} MvApp;

static int mv_fn_index(const MvEng* E, const char* nm) {
    for (int k = 0; k < E->nf; k++) if (E->F[k].name == nm) return k;
    return -1;
}

static bool mv_match_app(const MvEng* E, const Expr* e, MvApp* out) {
    if (!e || e->type != EXPR_FUNCTION || (int)e->data.function.arg_count != E->ns + 1) return false;
    const Expr* h = e->data.function.head;
    int nv = E->ns + 1;
    if (h->type == EXPR_SYMBOL) {
        int k = mv_fn_index(E, h->data.symbol.name);
        if (k < 0) return false;
        out->fn = k; for (int i = 0; i < 3; i++) out->ord[i] = 0;
    } else if (h->type == EXPR_FUNCTION && h->data.function.arg_count == 1
               && h->data.function.args[0]->type == EXPR_SYMBOL) {
        int k = mv_fn_index(E, h->data.function.args[0]->data.symbol.name);
        const Expr* dh = h->data.function.head;
        if (k < 0 || dh->type != EXPR_FUNCTION || !head_is((Expr*)dh, SYM_Derivative)
            || (int)dh->data.function.arg_count != nv) return false;
        out->fn = k;
        for (int i = 0; i < 3; i++) out->ord[i] = 0;
        for (int i = 0; i < nv; i++) {
            const Expr* o = dh->data.function.args[i];
            if (o->type != EXPR_INTEGER || o->data.integer < 0 || o->data.integer > 64) return false;
            out->ord[i] = (int)o->data.integer;
        }
    } else return false;
    for (int i = 0; i < nv; i++) out->args[i] = e->data.function.args[i];
    out->node = e;
    return true;
}

static void mv_collect_apps(const MvEng* E, const Expr* e, MvApp* out, int* n, int max, bool* overflow) {
    if (!e) return;
    MvApp a;
    if (mv_match_app(E, e, &a)) { if (*n < max) out[(*n)++] = a; else *overflow = true; }
    if (e->type == EXPR_FUNCTION) {
        mv_collect_apps(E, e->data.function.head, out, n, max, overflow);
        for (size_t i = 0; i < e->data.function.arg_count; i++)
            mv_collect_apps(E, e->data.function.args[i], out, n, max, overflow);
    }
}

static bool mv_contains_fn(const MvEng* E, const Expr* e) {
    if (!e) return false;
    if (e->type == EXPR_SYMBOL) return mv_fn_index(E, e->data.symbol.name) >= 0;
    if (e->type == EXPR_FUNCTION) {
        if (mv_contains_fn(E, e->data.function.head)) return true;
        for (size_t i = 0; i < e->data.function.arg_count; i++)
            if (mv_contains_fn(E, e->data.function.args[i])) return true;
    }
    return false;
}

static bool mv_contains_sym(const Expr* e, const char* nm) {
    if (!e) return false;
    if (e->type == EXPR_SYMBOL) return e->data.symbol.name == nm;
    if (e->type == EXPR_FUNCTION) {
        if (mv_contains_sym(e->data.function.head, nm)) return true;
        for (size_t i = 0; i < e->data.function.arg_count; i++)
            if (mv_contains_sym(e->data.function.args[i], nm)) return true;
    }
    return false;
}

/* Normalise unevaluated D[...] nodes into Derivative form. */
static Expr* mv_normalize(const Expr* e) {
    if (!e) return NULL;
    if (e->type == EXPR_FUNCTION && head_is((Expr*)e, SYM_D)) return eval_and_free(expr_copy((Expr*)e));
    if (e->type == EXPR_FUNCTION) {
        size_t n = e->data.function.arg_count;
        Expr** args = malloc(sizeof(Expr*) * (n ? n : 1));
        for (size_t i = 0; i < n; i++) args[i] = mv_normalize(e->data.function.args[i]);
        Expr* r = expr_new_function(mv_normalize(e->data.function.head), args, n);
        free(args);
        return r;
    }
    return expr_copy((Expr*)e);
}

static Expr* mv_D(Expr* f, Expr* s) {    /* D[f, s]; borrows both */
    Expr* a[2] = { expr_copy(f), expr_copy(s) };
    return eval_and_free(expr_new_function(expr_new_symbol(SYM_D), a, 2));
}

/* ------------------------------------------------------------------ *
 *  Option parsing                                                      *
 * ------------------------------------------------------------------ */
static const char* mv_key(const Expr* r) {
    if (!r || r->type != EXPR_FUNCTION || r->data.function.arg_count != 2) return NULL;
    if (!head_is((Expr*)r, SYM_Rule) && !head_is((Expr*)r, SYM_RuleDelayed)) return NULL;
    const Expr* l = r->data.function.args[0];
    if (l->type == EXPR_STRING) return l->data.string;
    if (l->type == EXPR_SYMBOL) return l->data.symbol.name;
    return NULL;
}

/* The first Rule anywhere inside `e` with key `name` (its value, borrowed). */
static const Expr* mv_find_opt(const Expr* e, const char* name) {
    if (!e || e->type != EXPR_FUNCTION) return NULL;
    const char* k = mv_key(e);
    if (k && strcmp(k, name) == 0) return e->data.function.args[1];
    for (size_t i = 0; i < e->data.function.arg_count; i++) {
        const Expr* r = mv_find_opt(e->data.function.args[i], name);
        if (r) return r;
    }
    return NULL;
}

/* An integer option value or a per-axis list {n1, n2}. */
static bool mv_int_opt(const Expr* v, int axis, long* out) {
    if (!v) return false;
    Expr* e = eval_and_free(expr_copy((Expr*)v));
    bool ok = false; double d;
    if (head_is(e, SYM_List)) {
        if ((size_t)axis < e->data.function.arg_count && nd_to_double(e->data.function.args[axis], &d) && d > 0)
            { *out = (long)(d + 0.5); ok = true; }
    } else if (e && nd_to_double(e, &d) && d > 0) { *out = (long)(d + 0.5); ok = true; }
    expr_free(e);
    return ok;
}

/* "DifferenceOrder": an integer, "Pseudospectral", or a per-axis list. */
static bool mv_dord_opt(const Expr* v, int axis, long* dord, bool* spectral) {
    if (!v) return false;
    Expr* e = eval_and_free(expr_copy((Expr*)v));
    const Expr* it = e;
    if (head_is(e, SYM_List)) it = (size_t)axis < e->data.function.arg_count ? e->data.function.args[axis] : NULL;
    bool ok = false; double d;
    if (it && it->type == EXPR_STRING && strcmp(it->data.string, "Pseudospectral") == 0) { *spectral = true; ok = true; }
    else if (it && nd_to_double(it, &d) && d >= 1) { *dord = (long)(d + 0.5); ok = true; }
    expr_free(e);
    return ok;
}

/* ------------------------------------------------------------------ *
 *  Initial data sampling                                               *
 * ------------------------------------------------------------------ */
/* Evaluate the initial expression at the nodes (x[i], y[i]) by a compiled
 * program, else point by point. */
static bool mv_sample(Expr* e, const char* xv, const char* yv, const double* xs, const double* ys,
                      size_t n, double* out) {
    const char* nm[2] = { xv, yv ? yv : intern_symbol("NDSolve`mvS") };
    CompileType ty[2] = { CT_REAL, CT_REAL };
    Expr* b = eval_and_free(expr_copy(e));
    double cv;
    if (b && mv_is_number(b, &cv)) { for (size_t i = 0; i < n; i++) out[i] = cv; expr_free(b); return true; }
    CompiledProgram* p = b ? compile_expr(b, nm, ty, 2) : NULL;
    bool ok = true;
    if (p && compiled_result_type(p) == CT_REAL) {
        for (size_t i = 0; i < n && ok; i++) {
            double a[2] = { xs[i], ys ? ys[i] : 0.0 };
            if (!compiled_eval_real(p, a, &out[i]) || !isfinite(out[i])) ok = false;
        }
        if (ok) { compiled_free(p); expr_free(b); return true; }
        ok = true;
    }
    compiled_free(p);
    Expr* lx = expr_new_symbol(xv); Expr* ly = yv ? expr_new_symbol(yv) : NULL;
    for (size_t i = 0; i < n && ok; i++) {
        Expr* lits[2] = { lx, ly }; Expr* subs[2] = { expr_new_real(xs[i]), ys ? expr_new_real(ys[i]) : NULL };
        Expr* r = nd_replace_all(expr_copy(b), lits, subs, yv ? 2 : 1);
        expr_free(subs[0]); expr_free(subs[1]);
        ok = r && nd_eval_to_double(r, numeric_machine_spec(), &out[i]) && isfinite(out[i]);
        expr_free(r);
    }
    expr_free(lx); expr_free(ly); expr_free(b);
    return ok;
}

typedef struct { MvEng* E; const char* yv; double yfix; } MvAutoCtx;
static bool mv_auto_sampler(void* ctx, int which, const double* xs, size_t n, double* out) {
    MvAutoCtx* c = (MvAutoCtx*)ctx;
    int k = which;   /* one initial function per dependent function (level 0) */
    double* ys = NULL;
    if (c->yv) { ys = malloc(sizeof(double) * n); for (size_t i = 0; i < n; i++) ys[i] = c->yfix; }
    bool ok = mv_sample(c->E->F[k].ic[0], c->E->ax[0].var, c->yv, xs, ys, n, out);
    free(ys);
    return ok;
}

/* Chebyshev coefficients of samples at the n CGL nodes: has the tail decayed? */
static double mv_cheb_tail(const double* f, size_t n) {
    size_t N = n - 1; double mx = 0.0, tail = 0.0;
    for (size_t k = 0; k <= N; k++) {
        double s = 0.0;
        for (size_t j = 0; j <= N; j++) {
            double w = (j == 0 || j == N) ? 0.5 : 1.0;
            s += w * f[j] * cos(M_PI * (double)(k * j) / (double)N);
        }
        s *= 2.0 / (double)N; if (k == 0 || k == N) s *= 0.5;
        if (fabs(s) > mx) mx = fabs(s);
        if (k + 4 > N && fabs(s) > tail) tail = fabs(s);
    }
    return mx > 0.0 ? tail / mx : 0.0;
}

/* ------------------------------------------------------------------ *
 *  Result                                                              *
 * ------------------------------------------------------------------ */
static Expr* mv_result(MvEng* E, const NdSolution* sol) {
    size_t n = sol->n, d = sol->d;
    if (n < 2) return NULL;
    size_t nfx = E->ax[0].nfull, nfy = E->ns == 2 ? E->ax[1].nfull : 1;
    size_t nx = E->ax[0].n;
    Expr** rules = malloc(sizeof(Expr*) * (size_t)E->nf);
    int m = E->ns + 1;
    for (int k = 0; k < E->nf; k++) {
        size_t npts = n * nfx * nfy;
        double* buf = malloc(sizeof(double) * (size_t)(m + 1) * npts);
        double* U = E->full[k];
        size_t pp = 0;
        bool ok = true;
        for (size_t i = 0; i < n && ok; i++) {
            double ti = sol->ts[i];
            if (!mv_bc_values(E, ti, false) ||
                !mv_fill(E, k, sol->Ys + i * d + E->F[k].off, (size_t)E->stride, U, true)) { ok = false; break; }
            for (size_t jy = 0; jy < nfy; jy++)
                for (size_t jx = 0; jx < nfx; jx++) {
                    size_t ix = (E->ax[0].periodic && jx == nfx - 1) ? 0 : jx;
                    size_t iy = (E->ns == 2 && E->ax[1].periodic && jy == nfy - 1) ? 0 : jy;
                    double c[3] = { ti, E->ax[0].x[jx], E->ns == 2 ? E->ax[1].x[jy] : 0.0 };
                    nd_mol_coord_d(c, (size_t)m, buf + (size_t)(m + 1) * pp);
                    buf[(size_t)(m + 1) * pp + (size_t)m] = U[ix + nx * iy];
                    pp++;
                }
        }
        Expr* ifun = ok ? interp_from_packed(buf, npts, (size_t)m) : (free(buf), NULL);
        if (!ifun || !head_is(ifun, SYM_InterpolatingFunction)) {
            expr_free(ifun);
            for (int j = 0; j < k; j++) expr_free(rules[j]);
            free(rules);
            return NULL;
        }
        Expr* lhs;
        if (E->F[k].applied) {
            Expr* ar[3]; Expr* ar2[3];
            const char* vs[3] = { E->tvar, E->ax[0].var, E->ns == 2 ? E->ax[1].var : NULL };
            for (int i = 0; i < m; i++) { ar[i] = expr_new_symbol(vs[i]); ar2[i] = expr_new_symbol(vs[i]); }
            Expr* la = nd_mol_coord(ar, (size_t)m);       /* user order */
            Expr* ra = nd_mol_coord(ar2, (size_t)m);
            lhs = expr_new_function(expr_new_symbol(E->F[k].name), la->data.function.args, (size_t)m);
            Expr* ap = expr_new_function(ifun, ra->data.function.args, (size_t)m);
            la->data.function.arg_count = 0; ra->data.function.arg_count = 0;
            expr_free(la); expr_free(ra);
            ifun = ap;
        } else lhs = expr_new_symbol(E->F[k].name);
        rules[k] = nd_call2(SYM_Rule, lhs, ifun);
    }
    Expr* inner = expr_new_function(expr_new_symbol(SYM_List), rules, (size_t)E->nf);
    free(rules);
    return expr_new_function(expr_new_symbol(SYM_List), &inner, 1);
}

/* ------------------------------------------------------------------ *
 *  Teardown                                                            *
 * ------------------------------------------------------------------ */
static void mv_free(MvEng* E) {
    for (int a = 0; a < E->ns; a++) mv_axis_free(&E->ax[a]);
    for (int k = 0; k < E->nf; k++) {
        MvFunc* F = &E->F[k];
        expr_free(F->G); expr_free(F->ic[0]); expr_free(F->ic[1]);
        for (int a = 0; a < 2; a++) for (int e = 0; e < 2; e++) {
            expr_free(F->ba[a][e]); expr_free(F->bb[a][e]); expr_free(F->br[a][e]);
            mv_prog_free(&F->pa[a][e]); mv_prog_free(&F->pb[a][e]); mv_prog_free(&F->pr[a][e]);
            free(F->va[a][e]); free(F->vb[a][e]); free(F->vr[a][e]);
        }
        mv_prog_free(&F->g);
        free(E->full[k]);
    }
    for (int a = 0; a < E->narg; a++) {
        if (E->arg[a].nda) expr_free(E->arg[a].nda); else free(E->arg[a].buf);
        mv_csr_free(&E->E[a]);
    }
    free(E->tmp); free(E->gout); free(E->gp); free(E->gm); free(E->scal_args);
    free(E->jrp); free(E->jci); free(E->jx); free(E->mx);
    spf_free(E->fac);
    free(E->nz); free(E->nf_); free(E->ng); free(E->ndz);
}

/* ------------------------------------------------------------------ *
 *  Entry                                                               *
 * ------------------------------------------------------------------ */
static int g_decline_line = 0;
#define MV_DECLINE(...) do { ok = false; g_decline_line = __LINE__; goto done; } while (0)

static int mv_add_arg(MvEng* E, MvArgKind kind, int axis, int fn, int level, int ox, int oy) {
    for (int a = 0; a < E->narg; a++) {
        MvArg* A = &E->arg[a];
        if (A->kind == kind && A->axis == axis && A->fn == fn && A->level == level
            && A->ord[0] == ox && A->ord[1] == oy) return a;
    }
    if (E->narg >= MV_MAXARG) return -1;
    MvArg* A = &E->arg[E->narg];
    memset(A, 0, sizeof *A);
    A->kind = kind; A->axis = axis; A->fn = fn; A->level = level; A->ord[0] = ox; A->ord[1] = oy;
    char buf[64];
    snprintf(buf, sizeof buf, "NDSolve`mva%d", E->narg);
    A->name = intern_symbol(buf);
    return E->narg++;
}

Expr* nd_molvec_solve(Expr* res, const NdOpts* o0, const char* forced_method, bool* declined) {
    *declined = true;
    if (getenv("MATHILDA_MOLVEC_OFF")) return NULL;
    if (o0->spec.mode != NUMERIC_MODE_MACHINE || o0->eval_monitor) return NULL;
    Expr** A = res->data.function.args;
    size_t argc = res->data.function.arg_count;
    size_t pos_end = 2;
    while (pos_end < argc && !(mv_key(A[pos_end]) && A[pos_end]->data.function.args[0]->type == EXPR_SYMBOL)) pos_end++;
    size_t nr = pos_end - 2;
    if (nr < 2 || nr > 3) return NULL;

    MvEng* E = calloc(1, sizeof(MvEng));
    bool ok = true;
    Expr* result = NULL;
    Expr** eqs = NULL; size_t neq = 0;
    NdProblem P; memset(&P, 0, sizeof P);
    NdSolution sol; nd_solution_init(&sol, 0);
    bool integrated = false;
    E->ns = (int)nr - 1;
    NumericSpec spec = numeric_machine_spec();
    NdOpts o = *o0;
    if (forced_method && strcmp(forced_method, "MethodOfLines") != 0) o.method = intern_symbol(forced_method);
    o.spec = spec; o.wp_bits = 53;

    /* ---- options ---- */
    const Expr* methopt = NULL;
    for (size_t i = pos_end; i < argc; i++) {
        const char* k = mv_key(A[i]);
        if (!k) continue;
        /* several Method options (a MethodOfLines list beside a time
         * integrator name): the spatial one is the list that carries the
         * method of lines' sub-options */
        if (k == SYM_Method && (!methopt || mv_find_opt(A[i]->data.function.args[1], "SpatialDiscretization")))
            methopt = A[i]->data.function.args[1];
        if (strcmp(k, "Compiled") == 0) {
            Expr* v = eval_and_free(expr_copy(A[i]->data.function.args[1]));
            bool off = v && v->type == EXPR_SYMBOL && v->data.symbol.name == intern_symbol("False");
            expr_free(v);
            if (off) MV_DECLINE();
        }
    }
    const Expr* sd = methopt ? mv_find_opt(methopt, "SpatialDiscretization") : NULL;
    const Expr* optsrc = sd ? sd : methopt;
    if (methopt && (mv_find_opt(methopt, "Upwind") || mv_find_opt(methopt, "DonorCell")
                    || mv_find_opt(methopt, "LaxFriedrichs") || mv_find_opt(methopt, "Rusanov")))
        MV_DECLINE();      /* the upwind schemes live in the symbolic front-ends */
    {   /* the time integrator: Method -> {"MethodOfLines", Method -> name} */
        const Expr* inner = methopt ? mv_find_opt(methopt, "Method") : NULL;
        if (inner && inner->type == EXPR_STRING) o.method = intern_symbol(inner->data.string);
        else if (inner && inner->type == EXPR_SYMBOL) o.method = inner->data.symbol.name;
    }

    /* ---- ranges ---- */
    const Expr* rt = A[2];
    if (!head_is((Expr*)rt, SYM_List) || rt->data.function.arg_count != 3 || rt->data.function.args[0]->type != EXPR_SYMBOL) MV_DECLINE();
    E->tvar = rt->data.function.args[0]->data.symbol.name;
    double tmin, tmax;
    if (!nd_eval_to_double(rt->data.function.args[1], spec, &tmin) || !nd_eval_to_double(rt->data.function.args[2], spec, &tmax)) MV_DECLINE();
    for (int a = 0; a < E->ns; a++) {
        const Expr* r = A[3 + a];
        if (!head_is((Expr*)r, SYM_List) || r->data.function.arg_count != 3 || r->data.function.args[0]->type != EXPR_SYMBOL) MV_DECLINE();
        E->ax[a].var = r->data.function.args[0]->data.symbol.name;
        if (!nd_eval_to_double(r->data.function.args[1], spec, &E->ax[a].lo) ||
            !nd_eval_to_double(r->data.function.args[2], spec, &E->ax[a].hi) || !(E->ax[a].hi > E->ax[a].lo)) MV_DECLINE();
    }

    /* ---- dependent functions ---- */
    {
        Expr* fl = A[1];
        size_t nit = head_is(fl, SYM_List) ? fl->data.function.arg_count : 1;
        if (nit < 1 || nit > MV_MAXF) MV_DECLINE();
        for (size_t i = 0; i < nit; i++) {
            const Expr* it = head_is(fl, SYM_List) ? fl->data.function.args[i] : fl;
            MvFunc* F = &E->F[E->nf];
            if (it->type == EXPR_SYMBOL) { F->name = it->data.symbol.name; F->applied = false; }
            else if (it->type == EXPR_FUNCTION && it->data.function.head->type == EXPR_SYMBOL
                     && (int)it->data.function.arg_count == E->ns + 1) {
                F->name = it->data.function.head->data.symbol.name; F->applied = true;
            } else MV_DECLINE();
            E->nf++;
        }
    }

    /* ---- equations ---- */
    {
        Expr* el = A[0];
        neq = head_is(el, SYM_List) ? el->data.function.arg_count : 1;
        eqs = calloc(neq ? neq : 1, sizeof(Expr*));
        for (size_t i = 0; i < neq; i++) eqs[i] = mv_normalize(head_is(el, SYM_List) ? el->data.function.args[i] : el);
    }
    const char* vname[3] = { E->tvar, E->ax[0].var, E->ns == 2 ? E->ax[1].var : NULL };
    int nv = E->ns + 1;
    Expr* evo[MV_MAXF] = { NULL };      /* each function's evolution equation (borrowed) */
    int nevo = 0;
    Expr* evolist[MV_MAXF]; int nevol = 0;
    double t0 = tmin; bool t0_set = false;
    bool any_free = false;
    bool bcgiven[MV_MAXF][2][2]; memset(bcgiven, 0, sizeof bcgiven);
    bool pergiven[MV_MAXF][2]; memset(pergiven, 0, sizeof pergiven);
    for (size_t q = 0; q < neq && ok; q++) {
        Expr* eq = eqs[q];
        if (!head_is(eq, SYM_Equal) || eq->data.function.arg_count != 2) MV_DECLINE();
        MvApp ap[64]; int na = 0; bool over = false;
        mv_collect_apps(E, eq, ap, &na, 64, &over);
        if (over || na == 0) MV_DECLINE();
        /* classify each application */
        int bax[64], bend[64]; double tnum = 0.0;
        bool interior = false, ic = false, bc = false;
        for (int i = 0; i < na && ok; i++) {
            int nsym = 0, numpos = -1; double numval = 0.0;
            for (int v = 0; v < nv; v++) {
                const Expr* g = ap[i].args[v];
                if (g->type == EXPR_SYMBOL && g->data.symbol.name == vname[v]) nsym++;
                else {
                    double z;
                    if (numpos >= 0 || !nd_eval_to_double((Expr*)g, spec, &z)) { ok = false; break; }
                    numpos = v; numval = z;
                }
            }
            if (!ok) break;
            if (nsym == nv) { interior = true; }
            else if (numpos == 0) { ic = true; tnum = numval; }
            else {
                int a = numpos - 1;
                double sc = 1e-9 * (fabs(E->ax[a].lo) + fabs(E->ax[a].hi) + 1.0);
                int e = fabs(numval - E->ax[a].lo) <= sc ? 0 : fabs(numval - E->ax[a].hi) <= sc ? 1 : -1;
                if (e < 0) MV_DECLINE();
                bax[i] = a; bend[i] = e; bc = true;
            }
        }
        if (!ok) break;
        if ((int)interior + (int)ic + (int)bc != 1) MV_DECLINE();
        if (interior) {
            if (nevol >= MV_MAXF) MV_DECLINE();
            evolist[nevol++] = eq;
            continue;
        }
        Expr* L = eq->data.function.args[0]; Expr* R = eq->data.function.args[1];
        if (ic) {
            MvApp a;
            Expr* val = NULL;
            if (mv_match_app(E, L, &a) && !mv_contains_fn(E, R)) val = R;
            else if (mv_match_app(E, R, &a) && !mv_contains_fn(E, L)) val = L;
            if (!val || a.ord[1] || a.ord[2] || a.ord[0] > 1 || E->F[a.fn].ic[a.ord[0]]) MV_DECLINE();
            if (t0_set && fabs(tnum - t0) > 1e-12 * (fabs(t0) + 1.0)) MV_DECLINE();
            t0 = tnum; t0_set = true;
            E->F[a.fn].ic[a.ord[0]] = expr_copy(val);
            continue;
        }
        /* boundary: periodic pair, or a linear condition at one end */
        int fn = ap[0].fn, a0 = bax[0];
        for (int i = 0; i < na; i++) if (ap[i].fn != fn || bax[i] != a0) MV_DECLINE();
        MvApp la, ra;
        if (na == 2 && mv_match_app(E, L, &la) && mv_match_app(E, R, &ra) && bend[0] != bend[1]
            && la.ord[0] == 0 && la.ord[1] == 0 && la.ord[2] == 0
            && ra.ord[0] == 0 && ra.ord[1] == 0 && ra.ord[2] == 0) {
            pergiven[fn][a0] = true;
            continue;
        }
        int e0 = bend[0];
        for (int i = 0; i < na; i++) {
            if (bend[i] != e0 || ap[i].ord[0] != 0) MV_DECLINE();
            for (int v = 1; v < nv; v++) {
                int want = (v - 1 == a0) ? ap[i].ord[v] : 0;
                if (ap[i].ord[v] != want || want > 1) MV_DECLINE();
            }
        }
        if (bcgiven[fn][a0][e0]) MV_DECLINE();
        bcgiven[fn][a0][e0] = true;
        /* a u + b u_n + r == 0 */
        Expr* resid = nd_call2(SYM_Subtract, expr_copy(L), expr_copy(R));
        Expr* Us = expr_new_symbol(intern_symbol("NDSolve`mvU"));
        Expr* Un = expr_new_symbol(intern_symbol("NDSolve`mvUn"));
        Expr* lits[64]; Expr* subs[64]; int nl = 0;
        for (int i = 0; i < na; i++) {
            lits[nl] = expr_copy((Expr*)ap[i].node);
            subs[nl] = expr_copy(ap[i].ord[a0 + 1] ? Un : Us);
            nl++;
        }
        Expr* r2 = nd_replace_all(resid, lits, subs, (size_t)nl);
        for (int i = 0; i < nl; i++) { expr_free(lits[i]); expr_free(subs[i]); }
        Expr* ca = mv_D(r2, Us); Expr* cb = mv_D(r2, Un);
        Expr* zl[2] = { Us, Un }; Expr* z0 = expr_new_integer(0); Expr* zs[2] = { z0, z0 };
        Expr* cr = nd_replace_all(expr_copy(r2), zl, zs, 2);
        expr_free(z0);
        bool lin = ca && cb && cr && !mv_contains_sym(ca, Us->data.symbol.name) && !mv_contains_sym(ca, Un->data.symbol.name)
                   && !mv_contains_sym(cb, Us->data.symbol.name) && !mv_contains_sym(cb, Un->data.symbol.name)
                   && !mv_contains_fn(E, cr);
        expr_free(r2); expr_free(Us); expr_free(Un);
        if (!lin) { expr_free(ca); expr_free(cb); expr_free(cr); MV_DECLINE(); }
        E->F[fn].ba[a0][e0] = ca; E->F[fn].bb[a0][e0] = cb; E->F[fn].br[a0][e0] = cr;
    }
    if (!ok) goto done;

    /* ---- per function: temporal order, the solved top derivative ---- */
    int maxord[2] = { 0, 0 };
    bool has_even[MV_MAXF] = { false };
    for (int k = 0; k < E->nf && ok; k++) {
        int to = 0;
        for (int q = 0; q < nevol; q++) {
            MvApp ap[64]; int na = 0; bool over = false;
            mv_collect_apps(E, evolist[q], ap, &na, 64, &over);
            for (int i = 0; i < na; i++) if (ap[i].fn == k && ap[i].ord[0] > to) to = ap[i].ord[0];
        }
        if (to < 1 || to > 2) MV_DECLINE();
        E->F[k].torder = to;
    }
    if (!ok) goto done;
    for (int q = 0; q < nevol && ok; q++) {
        MvApp ap[64]; int na = 0; bool over = false;
        mv_collect_apps(E, evolist[q], ap, &na, 64, &over);
        int which = -1;
        for (int i = 0; i < na; i++) {
            MvApp* a = &ap[i];
            if (a->ord[0] > 0 && (a->ord[1] || a->ord[2])) MV_DECLINE();   /* mixed space-time */
            if (a->ord[0] == E->F[a->fn].torder) {
                if (which >= 0 && which != a->fn) MV_DECLINE();          /* coupled mass matrix */
                which = a->fn;
            }
        }
        if (!ok) break;
        if (which < 0 || evo[which]) MV_DECLINE();
        evo[which] = evolist[q]; nevo++;
    }
    if (!ok || nevo != E->nf) MV_DECLINE();

    /* ---- boundary layout per axis ---- */
    for (int a = 0; a < E->ns && ok; a++) {
        int np = 0;
        for (int k = 0; k < E->nf; k++) np += pergiven[k][a];
        if (np && np != E->nf) MV_DECLINE();
        E->ax[a].periodic = np > 0;
        if (E->ax[a].periodic) {
            for (int k = 0; k < E->nf; k++) if (bcgiven[k][a][0] || bcgiven[k][a][1]) MV_DECLINE();
            continue;
        }
        for (int e = 0; e < 2; e++) {
            int ng = 0;
            for (int k = 0; k < E->nf; k++) ng += bcgiven[k][a][e];
            if (ng && ng != E->nf) MV_DECLINE();
            E->ax[a].bc[e] = ng > 0;
            if (!ng) any_free = true;
        }
    }
    if (!ok) goto done;
    for (int k = 0; k < E->nf; k++)
        for (int m = 0; m < E->F[k].torder; m++) if (!E->F[k].ic[m]) MV_DECLINE();

    /* ---- the solved top derivatives; argument symbols ---- */
    E->narg = 0;
    mv_add_arg(E, MA_T, 0, -1, 0, 0, 0);
    E->arg[0].name = E->tvar;
    for (int a = 0; a < E->ns; a++) { int i = mv_add_arg(E, MA_COORD, a, -1, 0, 0, 0); E->arg[i].name = E->ax[a].var; }
    for (int k = 0; k < E->nf && ok; k++) {
        MvFunc* F = &E->F[k];
        Expr* eq = evo[k];
        Expr* R0 = nd_call2(SYM_Subtract, expr_copy(eq->data.function.args[0]), expr_copy(eq->data.function.args[1]));
        MvApp ap[64]; int na = 0; bool over = false;
        mv_collect_apps(E, R0, ap, &na, 64, &over);
        Expr* lits[64]; Expr* subs[64]; int nl = 0;
        Expr* Psym = expr_new_symbol(intern_symbol("NDSolve`mvP"));
        for (int i = 0; i < na && ok; i++) {
            MvApp* a = &ap[i];
            bool dup = false;
            for (int j = 0; j < nl; j++) if (expr_eq(lits[j], (Expr*)a->node)) dup = true;
            if (dup) continue;
            Expr* s;
            if (a->fn == k && a->ord[0] == F->torder) s = expr_copy(Psym);
            else if (a->ord[1] == 0 && a->ord[2] == 0) {
                int i2 = mv_add_arg(E, MA_VAL, 0, a->fn, a->ord[0], 0, 0);
                if (i2 < 0 || a->ord[0] >= E->F[a->fn].torder) { ok = false; break; }
                s = expr_new_symbol(E->arg[i2].name);
            } else {
                if (a->ord[1] > MV_MAXORD || a->ord[2] > MV_MAXORD) { ok = false; break; }
                int i2 = mv_add_arg(E, MA_DER, 0, a->fn, 0, a->ord[1], a->ord[2]);
                if (i2 < 0) { ok = false; break; }
                s = expr_new_symbol(E->arg[i2].name);
                E->F[a->fn].differentiated = true;
                for (int v = 0; v < E->ns; v++) if (a->ord[v + 1] > maxord[v]) maxord[v] = a->ord[v + 1];
                if ((a->ord[1] % 2 == 0 && a->ord[1]) || (a->ord[2] % 2 == 0 && a->ord[2])) has_even[k] = true;
            }
            lits[nl] = expr_copy((Expr*)a->node); subs[nl] = s; nl++;
        }
        Expr* Rp = ok ? nd_replace_all(R0, lits, subs, (size_t)nl) : (expr_free(R0), NULL);
        for (int i = 0; i < nl; i++) { expr_free(lits[i]); expr_free(subs[i]); }
        if (!ok || !Rp || mv_contains_fn(E, Rp)) { expr_free(Rp); expr_free(Psym); MV_DECLINE(); }
        Expr* aE = mv_D(Rp, Psym);
        Expr* z0 = expr_new_integer(0);
        Expr* bE = nd_replace_all(expr_copy(Rp), &Psym, &z0, 1);
        expr_free(z0);
        bool linP = aE && !mv_contains_sym(aE, Psym->data.symbol.name);
        Expr* G = NULL;
        if (linP) {
            Expr* g3[3] = { expr_new_integer(-1), bE, nd_call2(SYM_Power, aE, expr_new_integer(-1)) };
            G = eval_and_free(expr_new_function(expr_new_symbol(SYM_Times), g3, 3));
        } else { expr_free(aE); expr_free(bE); }
        expr_free(Rp); expr_free(Psym);
        if (!G || nd_has_imaginary(G)) { expr_free(G); MV_DECLINE(); }
        F->G = G;
    }
    if (!ok) goto done;
    /* every function's boundary needs the first-derivative rows */
    for (int a = 0; a < E->ns; a++) {
        if (maxord[a] < 1) maxord[a] = 1;
        /* a free end is an outflow boundary of a first-order axis only */
        if (!E->ax[a].periodic && (!E->ax[a].bc[0] || !E->ax[a].bc[1]) && maxord[a] > 1) MV_DECLINE();
        E->ax[a].maxord = maxord[a];
    }
    if (!ok) goto done;
    (void)any_free;

    /* ---- grids ---- */
    NdTol tl = nd_resolve_tol(&o);
    double grid_excess = 0.0, msg_excess = 0.0;
    long auto_npts = 0;
    bool auto_grid = false;
    for (int a = 0; a < E->ns && ok; a++) {
        MvAxis* X = &E->ax[a];
        long dord = 4; bool spectral = false;
        mv_dord_opt(optsrc ? mv_find_opt(optsrc, "DifferenceOrder") : NULL, a, &dord, &spectral);
        if (dord == 1 && !spectral) MV_DECLINE();      /* first order = upwinding: symbolic path */
        X->dord = (int)(dord > 16 ? 16 : dord);
        long nmin = 0, nmax = 0;
        bool has_min = mv_int_opt(optsrc ? mv_find_opt(optsrc, "MinPoints") : NULL, a, &nmin);
        bool has_max = mv_int_opt(optsrc ? mv_find_opt(optsrc, "MaxPoints") : NULL, a, &nmax);
        const Expr* coords = optsrc ? mv_find_opt(optsrc, "Coordinates") : NULL;
        if (coords) {
            Expr* cv = eval_and_free(expr_copy((Expr*)coords));
            /* {list} per axis (a packed or a boxed List), or a bare list in 1-D */
            const Expr* lst = NULL;
            bool outer = head_is(cv, SYM_List) && cv->data.function.arg_count > 0;
            if (outer && (size_t)a < cv->data.function.arg_count
                && (head_is(cv->data.function.args[a], SYM_List) || is_ndarray(cv->data.function.args[a])))
                lst = cv->data.function.args[a];
            else if (E->ns == 1 && (is_ndarray(cv) || outer)) lst = cv;
            size_t n = 0;
            if (lst) {
                n = is_ndarray(lst) ? (size_t)ndarray_size(lst) : lst->data.function.arg_count;
                if (is_ndarray(lst) && lst->data.ndarray.rank != 1) n = 0;
            }
            if (n < 3) { expr_free(cv); MV_DECLINE(); }
            X->nfull = n; X->x = malloc(sizeof(double) * n);
            for (size_t i = 0; i < n && ok; i++) {
                bool got;
                if (is_ndarray(lst)) { double im; ndt_get(lst->data.ndarray.data, i, (NDType)lst->data.ndarray.dtype, &X->x[i], &im); got = isfinite(X->x[i]); }
                else got = nd_eval_to_double(lst->data.function.args[i], spec, &X->x[i]);
                if (!got || (i && !(X->x[i] > X->x[i - 1]))) ok = false;
            }
            expr_free(cv);
            if (!ok) MV_DECLINE();
            if (fabs(X->x[0] - X->lo) > 1e-9 * (fabs(X->lo) + 1) || fabs(X->x[n - 1] - X->hi) > 1e-9 * (fabs(X->hi) + 1)) MV_DECLINE();
            X->kind = spectral ? MV_CHEB : MV_FD;
            if (spectral && X->periodic) X->kind = MV_FOURIER;
            if (X->kind != MV_FD) MV_DECLINE();          /* spectral on given nodes: not a CGL/uniform grid */
            X->n = X->periodic ? n - 1 : n;
            continue;
        }
        long n;
        if (spectral) {
            X->kind = X->periodic ? MV_FOURIER : MV_CHEB;
            long cap = has_max ? nmax : (E->ns == 1 ? 257 : 65);
            if (has_min) n = nmin;
            else {
                /* the coarsest 2^k + 1 whose Chebyshev/Fourier tail is below the tolerance */
                n = 17;
                for (;;) {
                    double* xs = malloc(sizeof(double) * (size_t)n); double* f = malloc(sizeof(double) * (size_t)n);
                    for (long j = 0; j < n; j++)
                        xs[j] = X->kind == MV_CHEB ? X->lo + (X->hi - X->lo) * 0.5 * (1.0 - cos(M_PI * (double)j / (double)(n - 1)))
                                                   : X->lo + (X->hi - X->lo) * (double)j / (double)(n - 1);
                    double tail = 0.0; bool sok = true;
                    for (int k = 0; k < E->nf && sok; k++) {
                        double* ys = NULL;
                        if (E->ns == 2) { ys = malloc(sizeof(double) * (size_t)n);
                            for (long j = 0; j < n; j++) ys[j] = 0.5 * (E->ax[1 - a].lo + E->ax[1 - a].hi) + 0.1234 * (E->ax[1 - a].hi - E->ax[1 - a].lo); }
                        const char* xv = E->ax[a].var; const char* yv = E->ns == 2 ? E->ax[1 - a].var : NULL;
                        sok = mv_sample(E->F[k].ic[0], xv, yv, xs, ys, (size_t)n, f);
                        free(ys);
                        if (sok) { double tt = mv_cheb_tail(f, (size_t)n); if (tt > tail) tail = tt; }
                    }
                    free(xs); free(f);
                    if (!sok || tail <= (tl.rtol > 1e-13 ? tl.rtol : 1e-13) || 2 * (n - 1) + 1 > cap) break;
                    n = 2 * (n - 1) + 1;
                }
            }
            if (n > cap) n = cap;
            if (n < 5) n = 5;
            X->nfull = (size_t)n;
            X->x = malloc(sizeof(double) * (size_t)n);
            for (long j = 0; j < n; j++)
                X->x[j] = X->kind == MV_CHEB ? X->lo + (X->hi - X->lo) * 0.5 * (1.0 - cos(M_PI * (double)j / (double)(n - 1)))
                                             : X->lo + (X->hi - X->lo) * (double)j / (double)(n - 1);
            X->x[0] = X->lo; X->x[n - 1] = X->hi;
            X->n = X->periodic ? (size_t)n - 1 : (size_t)n;
            continue;
        }
        X->kind = MV_FD;
        long nm = has_max ? nmax : (E->ns == 1 ? 1537 : 129);
        if (has_min) n = nmin;
        else {
            /* the automatic grid from the initial data (level 0 of each function) */
            MvAutoCtx c = { E, NULL, 0.0 };
            double rtol = tl.rtol > 1e-13 ? tl.rtol : 1e-13, atol = tl.atol > 1e-13 ? tl.atol : 1e-13;
            double exc = 0.0;
            if (E->ns == 1) {
                n = nd_mol_auto_points_sampled(mv_auto_sampler, &c, E->nf, X->lo, X->hi, X->dord,
                                               rtol, atol, 25, nm, &exc);
            } else {
                /* along this axis on a few transverse lines */
                n = 25;
                for (int s = 1; s <= 3; s++) {
                    MvAxis* T = &E->ax[1 - a];
                    double yf = T->lo + (T->hi - T->lo) * (double)s / 4.0 + 1e-3 * (T->hi - T->lo);
                    /* the sampler reads (x, y) in axis order */
                    long ns_ = 25; double ex2 = 0.0;
                    if (a == 0) { c.yv = T->var; c.yfix = yf;
                        ns_ = nd_mol_auto_points_sampled(mv_auto_sampler, &c, E->nf, X->lo, X->hi, X->dord, rtol, atol, 25, nm, &ex2); }
                    else ns_ = 25;   /* the y axis: the default grid unless MinPoints */
                    if (ns_ > n) n = ns_;
                    if (ex2 > exc) exc = ex2;
                }
            }
            /* the message whenever the finest grid allowed misses the data;
             * the solution is withheld only when MaxPoints was not given */
            if (exc > msg_excess) msg_excess = exc;
            if (!has_max) { grid_excess = exc > grid_excess ? exc : grid_excess; }
            auto_grid = true; auto_npts = n;
        }
        if (has_max && n > nmax) n = nmax;
        if (n < 5) n = 5;
        if (n > 20000) n = 20000;
        X->nfull = (size_t)n;
        X->x = malloc(sizeof(double) * (size_t)n);
        for (long j = 0; j < n; j++) X->x[j] = X->lo + (X->hi - X->lo) * (double)j / (double)(n - 1);
        X->x[n - 1] = X->hi;
        X->n = X->periodic ? (size_t)n - 1 : (size_t)n;
        if (X->dord > (int)X->n - 1) X->dord = (int)X->n - 1;
    }
    if (!ok) goto done;

    /* ---- operators, sizes, buffers ---- */
    for (int a = 0; a < E->ns; a++) mv_axis_build(&E->ax[a]);
    E->Ng = E->ax[0].n * (E->ns == 2 ? E->ax[1].n : 1);
    E->Nu = E->ax[0].nu * (E->ns == 2 ? E->ax[1].nu : 1);
    E->stride = 0;
    for (int k = 0; k < E->nf; k++) { E->F[k].off = E->stride; E->stride += E->F[k].torder; }
    E->d = E->Nu * (size_t)E->stride;
    if (E->Nu == 0) MV_DECLINE();
    for (int k = 0; k < E->nf; k++) E->full[k] = calloc(E->Ng, sizeof(double));
    E->tmp = calloc(E->Ng, sizeof(double));
    E->gout = malloc(sizeof(double) * E->Nu); E->gp = malloc(sizeof(double) * E->Nu); E->gm = malloc(sizeof(double) * E->Nu);
    E->scal_args = malloc(sizeof(double) * MV_MAXARG);
    for (int a = 0; a < E->narg; a++) {
        MvArg* Ar = &E->arg[a];
        Ar->buf = malloc(sizeof(double) * E->Nu);
        if (Ar->kind == MA_COORD) {
            for (size_t p = 0; p < E->Nu; p++) {
                size_t px = p % E->ax[0].nu, py = p / E->ax[0].nu;
                Ar->buf[p] = Ar->axis == 0 ? E->ax[0].x[E->ax[0].u0 + px] : E->ax[1].x[E->ax[1].u0 + py];
            }
        }
        if (Ar->kind != MA_T) {
            int64_t dims[1] = { (int64_t)E->Nu };
            Ar->nda = expr_new_ndarray_raw(1, dims, Ar->buf, NDT_FLOAT64);
        }
        E->argnames[a] = Ar->name;
    }
    /* ---- compile G and the boundary data ---- */
    E->use_array = true;
    for (int k = 0; k < E->nf && ok; k++)
        if (!mv_prog_compile(E, E->F[k].G, &E->F[k].g)) MV_DECLINE();
    if (!ok) goto done;
    for (int k = 0; k < E->nf && ok; k++) {
        MvFunc* F = &E->F[k];
        for (int a = 0; a < E->ns && ok; a++) {
            if (E->ax[a].periodic) continue;
            int tr = mv_trans(E, a);
            const char* sv = tr >= 0 ? E->ax[tr].var : NULL;
            size_t nt = tr >= 0 ? E->ax[tr].n : 1;
            for (int e = 0; e < 2 && ok; e++) {
                if (!E->ax[a].bc[e]) continue;
                if (!mv_bc_compile(E->tvar, sv, F->ba[a][e], &F->pa[a][e]) ||
                    !mv_bc_compile(E->tvar, sv, F->bb[a][e], &F->pb[a][e]) ||
                    !mv_bc_compile(E->tvar, sv, F->br[a][e], &F->pr[a][e])) MV_DECLINE();
                F->tdep_ab[a][e] = mv_contains_sym(F->ba[a][e], E->tvar) || mv_contains_sym(F->bb[a][e], E->tvar);
                F->tdep_r[a][e] = mv_contains_sym(F->br[a][e], E->tvar);
                if (F->tdep_ab[a][e]) E->E_tdep = true;
                F->va[a][e] = malloc(sizeof(double) * nt); F->vb[a][e] = malloc(sizeof(double) * nt);
                F->vr[a][e] = malloc(sizeof(double) * nt);
            }
        }
    }
    if (!ok) goto done;
    if (!mv_bc_values(E, t0, true)) MV_DECLINE();
    /* a boundary condition the grid cannot impose (a + b w0 == 0) */
    {
        double* probe = calloc(E->Nu, sizeof(double));
        for (int k = 0; k < E->nf && ok; k++)
            if (!mv_fill(E, k, probe, 1, E->full[k], true)) ok = false;
        free(probe);
        if (!ok) MV_DECLINE();
    }

    /* ======== committed: from here on the problem is ours ======== */
    *declined = false;
    memset(&g_stats, 0, sizeof g_stats);
    g_stats.used = true;
    g_stats.npts[0] = (int64_t)E->ax[0].nfull;
    g_stats.npts[1] = E->ns == 2 ? (int64_t)E->ax[1].nfull : 0;
    g_stats.nunknowns = (int64_t)E->d;
    g_stats.rhs_kind = E->F[0].g.linear ? "linear" : E->F[0].g.arr ? "array" : "scalar";
    if (auto_grid && msg_excess > 10.0)
        nd_mol_eerr(msg_excess, E->tvar, t0, E->ax[0].var, auto_npts);

    /* ---- initial state ---- */
    P.d = E->d; P.spec = spec; P.tvar = E->tvar;
    P.t0 = t0; P.tmin = tmin; P.tmax = tmax;
    P.Y0 = calloc(E->d, sizeof(double));
    P.hook_ctx = E;
    P.rhs_hook = mv_hook_rhs; P.jac_hook = mv_hook_jac;
    P.jac_csr_hook = mv_hook_jac_csr; P.newton_hook = mv_hook_newton;
    {
        size_t Nu = E->Nu, nux = E->ax[0].nu;
        double* xs = malloc(sizeof(double) * Nu); double* ys = malloc(sizeof(double) * Nu);
        double* v = malloc(sizeof(double) * Nu);
        for (size_t p = 0; p < Nu; p++) {
            xs[p] = E->ax[0].x[E->ax[0].u0 + p % nux];
            ys[p] = E->ns == 2 ? E->ax[1].x[E->ax[1].u0 + p / nux] : 0.0;
        }
        bool iok = true;
        for (int k = 0; k < E->nf && iok; k++)
            for (int m = 0; m < E->F[k].torder && iok; m++) {
                iok = mv_sample(E->F[k].ic[m], E->ax[0].var, E->ns == 2 ? E->ax[1].var : NULL,
                                xs, E->ns == 2 ? ys : NULL, Nu, v);
                /* a jump of 1-D initial data: the node's cell mean */
                if (iok && E->ns == 1 && E->ax[0].kind == MV_FD && m < 2) {
                    double* jv = nd_mol_jump_values(E->F[k].ic[m], E->ax[0].var, E->ax[0].lo, E->ax[0].hi,
                                                    (long)E->ax[0].nfull, spec, tl.atol);
                    if (jv) {
                        for (size_t p = 0; p < Nu; p++) if (!isnan(jv[E->ax[0].u0 + p])) v[p] = jv[E->ax[0].u0 + p];
                        free(jv);
                    }
                }
                for (size_t p = 0; p < Nu && iok; p++) P.Y0[p * (size_t)E->stride + (size_t)(E->F[k].off + m)] = v[p];
            }
        /* NDSolve::ibcinc: the initial data against each boundary condition at t0 */
        bool inc = false;
        for (int k = 0; k < E->nf && iok && !inc; k++) {
            MvFunc* F = &E->F[k];
            for (int a = 0; a < E->ns && !inc; a++) {
                if (E->ax[a].periodic) continue;
                int tr = mv_trans(E, a);
                size_t nt = tr >= 0 ? E->ax[tr].nfull : 1;
                Expr* dic = mv_D(F->ic[0], expr_new_symbol(E->ax[a].var));
                for (int e = 0; e < 2 && !inc; e++) {
                    if (!E->ax[a].bc[e]) continue;
                    double* px = malloc(sizeof(double) * nt); double* py = malloc(sizeof(double) * nt);
                    double* u0 = malloc(sizeof(double) * nt); double* un = malloc(sizeof(double) * nt);
                    double xb = e ? E->ax[a].hi : E->ax[a].lo;
                    for (size_t j = 0; j < nt; j++) {
                        double s = tr >= 0 ? E->ax[tr].x[j] : 0.0;
                        px[j] = a == 0 ? xb : s; py[j] = a == 0 ? s : xb;
                    }
                    const char* yv = E->ns == 2 ? E->ax[1].var : NULL;
                    bool sok = mv_sample(F->ic[0], E->ax[0].var, yv, px, E->ns == 2 ? py : NULL, nt, u0);
                    bool need_n = !F->pb[a][e].is_const || F->pb[a][e].cval != 0.0;
                    if (sok && need_n) sok = dic && mv_sample(dic, E->ax[0].var, yv, px, E->ns == 2 ? py : NULL, nt, un);
                    double sc = 0.0;
                    for (size_t j = 0; j < nt && sok; j++) if (fabs(u0[j]) > sc) sc = fabs(u0[j]);
                    for (size_t j = 0; j < nt && sok && !inc; j++) {
                        /* skip a corner of a 2-D edge, where the transverse condition rules */
                        if (tr >= 0 && !E->ax[tr].periodic && (j == 0 || j == nt - 1)) continue;
                        double s = tr >= 0 ? E->ax[tr].x[j] : 0.0, av, bv, rv;
                        if (!mv_bc_eval(&F->pa[a][e], t0, s, &av) || !mv_bc_eval(&F->pb[a][e], t0, s, &bv)
                            || !mv_bc_eval(&F->pr[a][e], t0, s, &rv)) continue;
                        double r = av * u0[j] + (need_n ? bv * un[j] : 0.0) + rv;
                        double scale = fabs(av) * (sc + 1.0) + fabs(rv);
                        if (fabs(r) > 1e-6 * (scale > 0 ? scale : 1.0)) inc = true;
                    }
                    free(px); free(py); free(u0); free(un);
                }
                expr_free(dic);
            }
        }
        if (inc) mth_message("NDSolve", "ibcinc", "Warning: boundary and initial conditions are inconsistent.");
        free(xs); free(ys); free(v);
        if (!iok) {
            mth_message("NDSolve", "ndnum", "Encountered non-numerical value for the initial data.");
            ok = false; goto done;
        }
    }
    E->nz = malloc(sizeof(double) * E->d); E->nf_ = malloc(sizeof(double) * E->d);
    E->ng = malloc(sizeof(double) * E->d); E->ndz = malloc(sizeof(double) * E->d);

    /* ---- integrate ---- */
    {
        bool parabolic = false;
        for (int k = 0; k < E->nf; k++) if (E->F[k].torder == 1 && has_even[k]) parabolic = true;
        const char* tim = o.method;
        if (tim && (strcmp(tim, "MethodOfLines") == 0 || strcmp(tim, "Automatic") == 0)) tim = NULL;
        const NdStepper* S = tim ? nd_lookup_stepper(tim) : (parabolic ? nd_lookup_stepper("BDF") : nd_default_stepper());
        if (!S) S = nd_default_stepper();
        nd_solution_free(&sol); nd_solution_init(&sol, E->d);
        NdStatus st = nd_integrate(&P, S, &o, &sol);
        integrated = true;
        if (st == ND_ERR_MAXSTEPS) mth_message("NDSolve", "mxst", "Maximum number of steps reached; returning the partial solution.");
        else if (st == ND_ERR_STEPSIZE) mth_message("NDSolve", "ndsz", "At %s == %.10g, step size is effectively zero; singularity or stiff system suspected.",
                                                    E->tvar, sol.n ? sol.ts[sol.n - 1] : t0);
        else if (st == ND_ERR_NONCONV) mth_message("NDSolve", "ndcf", "Repeated convergence test failure; the corrector did not converge.");
        else if (st == ND_ERR_SAMPLE) mth_message("NDSolve", "nrnum", "The spatial operator did not evaluate to a number.");
        /* the automatic 1-D grid gave up on the data and diffusion did not
         * smooth the solution onto it either: the answer is the grid's */
        if (auto_grid && E->ns == 1 && grid_excess > 10.0 && parabolic && sol.n > 0) {
            double tolr = tl.rtol > 1e-13 ? tl.rtol : 1e-13;
            const double* Yf = sol.Ys + (sol.n - 1) * E->d;
            double ee = 0.0, sc = 0.0; size_t nu = E->Nu, s = (size_t)E->stride;
            for (size_t q = 0; q < nu; q++) if (fabs(Yf[q * s]) > sc) sc = fabs(Yf[q * s]);
            for (size_t q = 3; q + 3 < nu; q += 2) {
                double pr = (-Yf[(q - 3) * s] + 9 * Yf[(q - 1) * s] + 9 * Yf[(q + 1) * s] - Yf[(q + 3) * s]) / 16.0;
                if (fabs(Yf[q * s] - pr) > ee) ee = fabs(Yf[q * s] - pr);
            }
            ee = sc > 0 ? ee / sc : 0.0;
            if (ee > 1e3 * tolr) {
                nd_mol_eerr(ee / tolr, E->tvar, sol.ts[sol.n - 1], E->ax[0].var, (long)E->ax[0].nfull);
                ok = false; goto done;
            }
        }
        result = mv_result(E, &sol);
    }

done:
    if (getenv("MATHILDA_MOLVEC_STATS") && *declined)
        fprintf(stderr, "molvec: declined at line %d\n", g_decline_line);
    if (getenv("MATHILDA_MOLVEC_STATS") && g_stats.used && !*declined)
        fprintf(stderr, "molvec: pts %lld x %lld d=%lld rhs=%lld jac=%lld lu=%lld newton=%lld probes=%lld nnz=%lld steps=%zu (%s)\n",
                (long long)g_stats.npts[0], (long long)g_stats.npts[1], (long long)g_stats.nunknowns,
                (long long)g_stats.nrhs, (long long)g_stats.njac, (long long)g_stats.nlu,
                (long long)g_stats.nnewton, (long long)g_stats.nprobe, (long long)g_stats.jac_nnz,
                integrated && sol.n ? sol.n - 1 : 0, g_stats.rhs_kind ? g_stats.rhs_kind : "-");
    nd_solution_free(&sol);
    free(P.Y0);
    if (eqs) { for (size_t i = 0; i < neq; i++) expr_free(eqs[i]); free(eqs); }
    mv_free(E);
    free(E);
    (void)ok;
    return result;
}

/* ------------------------------------------------------------------ *
 *  NDSolve`MethodOfLinesStatistics[]                                   *
 * ------------------------------------------------------------------ */
static Expr* mv_rule(const char* k, Expr* v) { return nd_call2(SYM_Rule, expr_new_string(k), v); }

static Expr* builtin_mol_stats(Expr* res) {
    if (res->data.function.arg_count != 0) return NULL;
    const NdMolvecStats* s = &g_stats;
    Expr* r[10];
    r[0] = mv_rule("Vectorized", expr_new_symbol(s->used ? SYM_True : SYM_False));
    r[1] = mv_rule("RHSEvaluations", expr_new_integer(s->nrhs));
    r[2] = mv_rule("JacobianEvaluations", expr_new_integer(s->njac));
    r[3] = mv_rule("Factorizations", expr_new_integer(s->nlu));
    r[4] = mv_rule("NewtonIterations", expr_new_integer(s->nnewton));
    r[5] = mv_rule("Probes", expr_new_integer(s->nprobe));
    r[6] = mv_rule("Points", nd_call2(SYM_List, expr_new_integer(s->npts[0]), expr_new_integer(s->npts[1])));
    r[7] = mv_rule("Unknowns", expr_new_integer(s->nunknowns));
    r[8] = mv_rule("JacobianNonzeros", expr_new_integer(s->jac_nnz));
    r[9] = mv_rule("RHSKind", expr_new_string(s->rhs_kind ? s->rhs_kind : "None"));
    return expr_new_function(expr_new_symbol(SYM_List), r, 10);
}

void nd_molvec_init(void) {
    const char* nm = "NDSolve`MethodOfLinesStatistics";
    symtab_add_builtin(nm, builtin_mol_stats);
    symtab_get_def(nm)->attributes |= ATTR_PROTECTED;
    symtab_set_docstring(nm,
        "NDSolve`MethodOfLinesStatistics[] gives the counters of the most recent vectorised "
        "method-of-lines solve: whether it ran vectorised, the right-hand-side and Jacobian "
        "evaluations, sparse factorisations, Newton iterations, Jacobian probes, grid points per "
        "axis, unknowns, Jacobian nonzeros, and whether G ran as an array or a scalar program.");
}
