/* Mathilda — NDSolve stiff solvers: Jacobian provider, LU factors, the shared
 * context helpers and sub-option parsing (see ndsolve_stiff.h).
 *
 * Jacobian.  The structural sparsity pattern of df/dy is read off the reduced
 * right-hand sides (which state symbols each f_i mentions).  Each structural
 * non-zero is differentiated symbolically (D[f_i, y_j]) and compiled to
 * bytecode, so a Jacobian costs one pass of straight-line code -- exact, and
 * as cheap as a right-hand side.  A system whose pattern is narrow (the
 * method of lines) is stored and factored as a band.  When an entry cannot be
 * differentiated or compiled, the provider falls back to finite differences:
 * band-coloured forward differences (kl + ku + 1 right-hand sides) for a band,
 * the shared nd_jacobian_real (CPR-coloured over the compiled RHS) otherwise.
 *
 * A problem that supplies its own sparse Jacobian (P->jac_csr_hook: the
 * vectorised method of lines, finite elements) is taken as given: the matrix
 * is merged with the diagonal (or with its mass matrix) into one CSR pattern,
 * stored as a band when the pattern is narrow (a 1-D grid) and factored by the
 * sparse LU otherwise (periodic grids, 2-D grids, meshes).
 *
 * LU.  The iteration matrices of every implicit method here have the form
 * (a + i b) I - J: a real shift for BDF, Rosenbrock-type and the real
 * eigenvalue of an implicit Runge-Kutta method, a complex one for each of its
 * complex-conjugate pairs.  The factor is LAPACK's dgetrf/dgbtrf/zgetrf/
 * zgbtrf when present, an in-house partial-pivoting LU otherwise; a sparse
 * pattern goes to spf_factor (UMFPACK, else the RCM band factor).  In the
 * mass-matrix form M y' = g (J = M^-1 G) the matrix factored is (a + i b) M - G
 * and a solve multiplies its right-hand side by M first:
 *   ((a + i b) I - M^-1 G) x = b   <=>   ((a + i b) M - G) x = M b.
 * Engines keep a factor while the shift (h) is unchanged and reuse a Jacobian
 * while Newton converges, so LU factorisations are far fewer than steps. */
#include "ndsolve_stiff.h"
#include "../compile/compile.h"
#include "../sym_names.h"
#include "../sym_intern.h"
#include "../eval.h"
#include "../symtab.h"
#include "../linalg/lapack.h"   /* wrappers; stubs return -1 without LAPACK */
#include "../sparse/sparse_la.h" /* spf_factor: the sparse LU of a hooked Jacobian */
#include "fem_chol.h"               /* nested-dissection Cholesky (planar SPD matrices) */
#include <math.h>
#include <float.h>
#include <string.h>
#include <stdlib.h>
#include <stdio.h>

NdsStats nds_stats;

void nds_stats_reset(void) {
    memset(&nds_stats, 0, sizeof(nds_stats));
}

/* ------------------------------------------------------------------ *
 *  Context helpers                                                    *
 * ------------------------------------------------------------------ */
bool nds_f(NdsCtx* C, double t, const double* y, double* out) {
    nds_stats.nfev++;
    return nd_rhs_real(C->P, t, y, out);
}

double nds_norm(const NdsCtx* C, const double* e, const double* y, const double* ynew) {
    return nd_wrms_norm(C->d, e, y, ynew, C->tol);
}

double nds_hmin(const NdsCtx* C, double t) {
    /* a few ulps of t; near t = 0 a 1e-12 fraction of the interval's ulps (a
     * stiff initial layer legitimately opens with a step far below the
     * interval's own scale: E5 over 10^13 starts with steps of 10^-6) */
    return 16.0 * DBL_EPSILON * (fabs(t) + 1e-12 * C->span);
}

double nds_clamp_step(const NdsCtx* C, double hmag, bool* last) {
    if (C->hmax > 0.0 && hmag > C->hmax) hmag = C->hmax;
    double rem = (C->t_end - C->t) * C->dir;
    bool l = false;
    /* land on the end; stretch a step that would leave a sliver of < 1% */
    if (hmag >= rem * 0.99) { hmag = rem; l = true; }
    if (last) *last = l;
    return l ? (C->t_end - C->t) : C->dir * hmag;
}

double nds_initial_step(NdsCtx* C, int order) {
    if (C->hstart > 0.0) return C->hstart;
    nds_stats.nfev += 1;
    double h = fabs(nd_initial_step(C->P, C->o, C->tol, C->t, C->y, C->f, order, C->dir));
    if (C->hmax > 0.0 && h > C->hmax) h = C->hmax;
    return h;
}

/* ------------------------------------------------------------------ *
 *  Sub-options                                                        *
 * ------------------------------------------------------------------ */
Expr* nds_subopt(const NdsCtx* C, const char* name) {
    Expr* L = C->subopts;
    if (!L || L->type != EXPR_FUNCTION) return NULL;
    for (size_t i = 0; i < L->data.function.arg_count; i++) {
        Expr* r = L->data.function.args[i];
        if (r->type != EXPR_FUNCTION || r->data.function.arg_count != 2) continue;
        Expr* h = r->data.function.head;
        if (h->type != EXPR_SYMBOL || (h->data.symbol.name != SYM_Rule
                                       && h->data.symbol.name != SYM_RuleDelayed)) continue;
        Expr* k = r->data.function.args[0];
        const char* kn = k->type == EXPR_STRING ? k->data.string
                       : k->type == EXPR_SYMBOL ? k->data.symbol.name : NULL;
        if (!kn) continue;
        /* a symbol in a context (NDSolve`Newton) matches its short name */
        const char* tick = strrchr(kn, '`');
        if (strcmp(kn, name) == 0 || (tick && strcmp(tick + 1, name) == 0))
            return r->data.function.args[1];
    }
    return NULL;
}

double nds_subopt_real(const NdsCtx* C, const char* name, double dflt) {
    Expr* v = nds_subopt(C, name);
    if (!v) return dflt;
    Expr* e = eval_and_free(expr_copy(v));
    double x = dflt;
    if (e && e->type == EXPR_SYMBOL && e->data.symbol.name == SYM_Automatic) x = dflt;
    else if (e && e->type == EXPR_SYMBOL && e->data.symbol.name == SYM_Infinity) x = HUGE_VAL;
    else if (!nd_eval_to_double(e, numeric_machine_spec(), &x)) x = dflt;
    expr_free(e);
    return x;
}

int nds_subopt_int(const NdsCtx* C, const char* name, int dflt) {
    double x = nds_subopt_real(C, name, (double)dflt);
    if (x >= 1e9) return 1000000000;
    if (!(x == x)) return dflt;
    return (int)floor(x + 0.5);
}

const char* nds_subopt_str(const NdsCtx* C, const char* name) {
    Expr* v = nds_subopt(C, name);
    if (!v) return NULL;
    if (v->type == EXPR_STRING) return v->data.string;
    if (v->type == EXPR_SYMBOL) {
        const char* s = v->data.symbol.name;
        const char* tick = strrchr(s, '`');
        return tick ? tick + 1 : s;
    }
    /* {"Name", opts...} */
    if (v->type == EXPR_FUNCTION && v->data.function.head->type == EXPR_SYMBOL
        && v->data.function.head->data.symbol.name == SYM_List
        && v->data.function.arg_count >= 1) {
        Expr* a = v->data.function.args[0];
        if (a->type == EXPR_STRING) return a->data.string;
        if (a->type == EXPR_SYMBOL) return a->data.symbol.name;
    }
    return NULL;
}

/* ------------------------------------------------------------------ *
 *  Jacobian: structural pattern                                       *
 * ------------------------------------------------------------------ */
/* A tiny open-addressing map from interned name pointer -> state index. */
typedef struct { const char** key; int* val; size_t cap; } NameMap;

static size_t nm_hash(const char* p, size_t cap) {
    uintptr_t x = (uintptr_t)p;
    x ^= x >> 17; x *= (uintptr_t)0x9E3779B97F4A7C15ull; x ^= x >> 29;
    return (size_t)(x & (cap - 1));
}
static bool nm_init(NameMap* m, size_t n) {
    m->cap = 16; while (m->cap < 2 * n + 2) m->cap <<= 1;
    m->key = calloc(m->cap, sizeof(char*));
    m->val = malloc(sizeof(int) * m->cap);
    return m->key && m->val;
}
static void nm_put(NameMap* m, const char* k, int v) {
    size_t i = nm_hash(k, m->cap);
    while (m->key[i] && m->key[i] != k) i = (i + 1) & (m->cap - 1);
    m->key[i] = k; m->val[i] = v;
}
static int nm_get(const NameMap* m, const char* k) {
    size_t i = nm_hash(k, m->cap);
    while (m->key[i]) { if (m->key[i] == k) return m->val[i]; i = (i + 1) & (m->cap - 1); }
    return -1;
}
static void nm_free(NameMap* m) { free(m->key); free(m->val); }

/* Collect the state indices expression e mentions into mark[] (stamp-based). */
static void collect_deps(const Expr* e, const NameMap* m, int* mark, int stamp,
                         int* list, int* n) {
    if (!e) return;
    if (e->type == EXPR_SYMBOL) {
        int j = nm_get(m, e->data.symbol.name);
        if (j >= 0 && mark[j] != stamp) { mark[j] = stamp; list[(*n)++] = j; }
        return;
    }
    if (e->type != EXPR_FUNCTION) return;
    collect_deps(e->data.function.head, m, mark, stamp, list, n);
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        collect_deps(e->data.function.args[i], m, mark, stamp, list, n);
}

static int cmp_int(const void* a, const void* b) {
    int x = *(const int*)a, y = *(const int*)b;
    return (x > y) - (x < y);
}

/* Evaluate D[f, y] with the state and time symbols temporarily unbound (the
 * sampler leaves them holding the last numeric point). */
static Expr* symbolic_derivative(NdProblem* P, Expr* f, Expr* y) {
    (void)P;
    Expr* args[2] = { expr_copy(f), expr_copy(y) };
    Expr* call = expr_new_function(expr_new_symbol(SYM_D), args, 2);
    return eval_and_free(call);
}

typedef struct { SymbolDef* def; Rule* saved; } SavedOwn;

static SavedOwn* unbind_all(NdProblem* P) {
    size_t d = P->d;
    SavedOwn* s = malloc(sizeof(SavedOwn) * (d + 1));
    if (!s) return NULL;
    for (size_t i = 0; i < d; i++) {
        s[i].def = symtab_get_def(P->ysym[i]->data.symbol.name);
        s[i].saved = s[i].def->own_values; s[i].def->own_values = NULL;
    }
    s[d].def = P->tvar ? symtab_get_def(P->tvar) : NULL;
    s[d].saved = s[d].def ? s[d].def->own_values : NULL;
    if (s[d].def) s[d].def->own_values = NULL;
    eval_clock_bump();
    return s;
}
static void rebind_all(NdProblem* P, SavedOwn* s) {
    if (!s) return;
    for (size_t i = 0; i <= P->d; i++)
        if (s[i].def) s[i].def->own_values = s[i].saved;
    free(s);
    eval_clock_bump();
}

/* Cap on the analytic Jacobian.  Each structural non-zero costs a symbolic
 * derivative (~20 us) and, unless constant, a compiled program (~60 us); past
 * ~1500 entries (a method-of-lines system of several hundred unknowns) that
 * set-up costs more than the whole integration, and a band- or CPR-coloured
 * finite-difference Jacobian over the compiled right-hand side (a handful of
 * RHS evaluations, a few dozen times per solve) is the cheaper choice. */
#define NDS_ANALYTIC_MAX_NNZ 1500

static bool build_analytic(NdsJac* J, NdProblem* P, int** rows, int* nrow) {
    size_t d = P->d, nnz = 0;
    for (size_t i = 0; i < d; i++) nnz += (size_t)nrow[i];
    if (nnz > NDS_ANALYTIC_MAX_NNZ) return false;
    J->nnz = nnz;
    J->ri = malloc(sizeof(int) * (nnz ? nnz : 1));
    J->ci = malloc(sizeof(int) * (nnz ? nnz : 1));
    J->prog = calloc(nnz ? nnz : 1, sizeof(void*));
    J->vals = malloc(sizeof(double) * (nnz ? nnz : 1));
    J->args = malloc(sizeof(double) * (d + 1));
    int* cri = malloc(sizeof(int) * (nnz ? nnz : 1));
    int* cci = malloc(sizeof(int) * (nnz ? nnz : 1));
    double* cv = malloc(sizeof(double) * (nnz ? nnz : 1));
    if (!J->ri || !J->ci || !J->prog || !J->vals || !J->args || !cri || !cci || !cv) {
        free(cri); free(cci); free(cv); return false;
    }
    const char** names = malloc(sizeof(char*) * (d + 1));
    CompileType* types = malloc(sizeof(CompileType) * (d + 1));
    if (!names || !types) { free(names); free(types); free(cri); free(cci); free(cv); return false; }
    for (size_t k = 0; k < d; k++) { names[k] = P->ysym[k]->data.symbol.name; types[k] = CT_REAL; }
    names[d] = P->tvar; types[d] = CT_REAL;
    SavedOwn* sv = unbind_all(P);
    bool ok = sv != NULL;
    size_t k = 0, nc = 0;   /* program entries first, constant entries after */
    for (size_t i = 0; i < d && ok; i++)
        for (int q = 0; q < nrow[i] && ok; q++) {
            int j = rows[i][q];
            Expr* dij = symbolic_derivative(P, P->f[i], P->ysym[j]);
            /* machine-number coefficients (an exact constant entry such as -1
             * would otherwise compile to an integer-typed program) */
            if (dij) dij = eval_and_free(nd_call1(SYM_N, dij));
            double cval;
            if (dij && nd_to_double(dij, &cval) && isfinite(cval)) {
                /* a constant entry (linear coupling): no program */
                cri[nc] = (int)i; cci[nc] = j; cv[nc] = cval; nc++;
                expr_free(dij);
                continue;
            }
            CompiledProgram* pr = dij ? compile_expr(dij, names, types, d + 1) : NULL;
            expr_free(dij);
            if (!pr || compiled_result_type(pr) != CT_REAL) { if (pr) compiled_free(pr); ok = false; break; }
            J->ri[k] = (int)i; J->ci[k] = j; J->prog[k] = pr; k++;
        }
    rebind_all(P, sv);
    free(names); free(types);
    if (!ok) {
        for (size_t q = 0; q < k; q++) compiled_free((CompiledProgram*)J->prog[q]);
        free(J->prog); J->prog = NULL; free(J->ri); J->ri = NULL; free(J->ci); J->ci = NULL;
        free(J->vals); J->vals = NULL; free(J->args); J->args = NULL; J->nnz = 0; J->nprog = 0;
        free(cri); free(cci); free(cv);
        return false;
    }
    J->nprog = k;
    for (size_t q = 0; q < nc; q++) { J->ri[k + q] = cri[q]; J->ci[k + q] = cci[q]; J->vals[k + q] = cv[q]; }
    free(cri); free(cci); free(cv);
    return true;
}

void nds_jac_init(NdsJac* J, NdProblem* P) {
    memset(J, 0, sizeof(*J));
    size_t d = P->d;
    J->d = d;
    J->tj = NAN;
    if (P->jac_csr_hook) {
        /* the problem's own sparse Jacobian: the storage layout is chosen
         * from its pattern at the first evaluation */
        J->kind = NDS_JAC_HOOK;
        J->mass = P->mass_rp != NULL;
        J->mrp = P->mass_rp; J->mci = P->mass_ci; J->mx = P->mass_x;
        J->xy = P->hook_xy;
        J->so_wanted = P->hook_second_order;
        J->kl = J->ku = 0;
        strcpy(nds_stats.jacobian, J->mass ? "SparseMass" : "Sparse");
        return;
    }
    if (P->op) {
        J->kind = NDS_JAC_CONST;
        J->kl = P->op->kl; J->ku = P->op->ku;
    } else {
        J->kind = NDS_JAC_FD;
        J->kl = (int)d - 1; J->ku = (int)d - 1;
        bool have_sym = P->f && P->ysym && P->tvar && !P->eval_monitor;
        for (size_t i = 0; have_sym && i < d; i++)
            if (!P->ysym[i] || P->ysym[i]->type != EXPR_SYMBOL) have_sym = false;
        if (have_sym) {
            NameMap m;
            int* mark = malloc(sizeof(int) * d);
            int* lst = malloc(sizeof(int) * d);
            int** rows = calloc(d, sizeof(int*));
            int* nrow = calloc(d, sizeof(int));
            bool ok = mark && lst && rows && nrow && nm_init(&m, d);
            if (ok) {
                for (size_t i = 0; i < d; i++) { nm_put(&m, P->ysym[i]->data.symbol.name, (int)i); mark[i] = -1; }
                int kl = 0, ku = 0;
                for (size_t i = 0; i < d && ok; i++) {
                    int n = 0;
                    collect_deps(P->f[i], &m, mark, (int)i, lst, &n);
                    qsort(lst, (size_t)n, sizeof(int), cmp_int);
                    rows[i] = malloc(sizeof(int) * (n ? n : 1));
                    if (!rows[i]) { ok = false; break; }
                    memcpy(rows[i], lst, sizeof(int) * (size_t)n);
                    nrow[i] = n;
                    for (int q = 0; q < n; q++) {
                        int j = lst[q];
                        if ((int)i - j > kl) kl = (int)i - j;
                        if (j - (int)i > ku) ku = j - (int)i;
                    }
                }
                if (ok) {
                    J->kl = kl; J->ku = ku;
                    if (build_analytic(J, P, rows, nrow)) J->kind = NDS_JAC_ANALYTIC;
                }
                nm_free(&m);
            }
            if (rows) for (size_t i = 0; i < d; i++) free(rows[i]);
            free(rows); free(nrow); free(mark); free(lst);
        }
    }
    /* band storage when the band is a small fraction of the matrix */
    J->banded = d >= 16 && (size_t)(2 * J->kl + J->ku + 1) * 4 <= d;
    if (J->banded) {
        J->ldj = J->kl + J->ku + 1;
        J->J = calloc((size_t)J->ldj * d, sizeof(double));
    } else {
        J->ldj = 0;
        J->J = calloc(d * d, sizeof(double));
    }
    strcpy(nds_stats.jacobian, J->kind == NDS_JAC_CONST ? "Constant"
                             : J->kind == NDS_JAC_ANALYTIC ? "Analytic" : "FiniteDifference");
}

void nds_jac_free(NdsJac* J) {
    if (J->prog) for (size_t k = 0; k < J->nprog; k++) compiled_free((CompiledProgram*)J->prog[k]);
    free(J->prog); free(J->ri); free(J->ci); free(J->vals); free(J->args);
    free(J->J); free(J->yp); free(J->fp);
    free(J->prp); free(J->pci); free(J->pj); free(J->pm); free(J->pmark);
    free(J->perm); free(J->iperm);
    free(J->frp); free(J->fci); free(J->fc2); free(J->fc1); free(J->fc0);
    free(J->gurp); free(J->guci); free(J->gux);
    memset(J, 0, sizeof(*J));
}

/* ------------------------------------------------------------------ *
 *  The problem's sparse Jacobian (NDS_JAC_HOOK)                       *
 * ------------------------------------------------------------------ *
 * Two patterns.  The MERGED pattern (prp, pci; J values pj, M values pm) is
 * the d x d Jacobian with the diagonal (or M) added: matrix-vector products
 * and norms read it.  The FACTOR pattern (frp, fci, nf rows) is the matrix
 * the LU layer factors, with value  a^2 fc2 + a fc1 + fc0  at the shift a:
 *   first-order form   nf = d,    a M - J        (fc2 = 0, fc1 = M, fc0 = -J);
 *   second-order form  nf = d/2,  the Schur complement of a B - G on the V
 *     block, y = (U, V), U' = V (P->hook_second_order):
 *         a B - G = [[a I, -I], [-Gu, a Bv - Gv]]
 *         S = a^2 Bv - a Gv - Gu                 (fc2 = Bv, fc1 = -Gv, fc0 = -Gu),
 *     so (a B - G)(x, y) = (r, s)  is  S y = a s + Gu r,  x = (r + y) / a:
 *     half the size, and symmetric positive definite for a finite-element
 *     wave equation at a real shift. */
static bool grow_i64(int64_t** p, size_t need) { int64_t* q = realloc(*p, sizeof(int64_t) * (need ? need : 1)); if (!q) return false; *p = q; return true; }
static bool grow_dbl(double** p, size_t need) { double* q = realloc(*p, sizeof(double) * (need ? need : 1)); if (!q) return false; *p = q; return true; }

static bool hook_grow(NdsJac* J, size_t need) {
    if (need <= J->pcap) return true;
    size_t cap = J->pcap ? J->pcap : 64;
    while (cap < need) cap *= 2;
    if (!grow_i64(&J->pci, cap) || !grow_dbl(&J->pj, cap) || !grow_dbl(&J->pm, cap)) return false;
    J->pcap = cap;
    return true;
}

static bool fact_grow(NdsJac* J, size_t need) {
    if (need <= J->fcap) return true;
    size_t cap = J->fcap ? J->fcap : 64;
    while (cap < need) cap *= 2;
    if (!grow_i64(&J->fci, cap) || !grow_dbl(&J->fc2, cap) || !grow_dbl(&J->fc1, cap)
        || !grow_dbl(&J->fc0, cap)) return false;
    J->fcap = cap;
    return true;
}

/* The factor pattern's entry (i, j), or -1 (columns sorted in each row). */
static int64_t fact_find(const NdsJac* J, size_t i, int64_t j) {
    int64_t lo = J->frp[i], hi = J->frp[i + 1] - 1;
    while (lo <= hi) {
        int64_t m = (lo + hi) / 2;
        if (J->fci[m] == j) return m;
        if (J->fci[m] < j) lo = m + 1; else hi = m - 1;
    }
    return -1;
}

/* Is the factored matrix symmetric at every shift: the pattern and each
 * coefficient set symmetric to rounding (assembled stiffness and mass)? */
static bool fact_symmetric(const NdsJac* J) {
    const double* c[3] = { J->fc2, J->fc1, J->fc0 };
    for (int k = 0; k < 3; k++) {
        double sc = 0.0;
        for (size_t q = 0; q < J->fnnz; q++) if (fabs(c[k][q]) > sc) sc = fabs(c[k][q]);
        double tl = 1e-13 * sc;
        for (size_t i = 0; i < J->nf; i++)
            for (int64_t q = J->frp[i]; q < J->frp[i + 1]; q++) {
                int64_t r = fact_find(J, (size_t)J->fci[q], (int64_t)i);
                if (r < 0 || fabs(c[k][q] - c[k][r]) > tl) return false;
            }
    }
    return true;
}

/* Reverse Cuthill-McKee renumbering of the (symmetrised) factor pattern:
 * J->perm (perm[new] = old), J->iperm, and the bandwidth it gives.  rcm_ok
 * when that band is a small fraction of the matrix. */
static void fact_rcm(NdsJac* J) {
    size_t d = J->nf, nnz = J->fnnz;
    J->rcm_ok = false;
    free(J->perm); free(J->iperm);
    J->perm = malloc(sizeof(int) * (d ? d : 1));
    J->iperm = malloc(sizeof(int) * (d ? d : 1));
    int64_t* arp = calloc(d + 1, sizeof(int64_t));
    int* adj = malloc(sizeof(int) * (2 * nnz + 1));
    int* deg = calloc(d ? d : 1, sizeof(int));
    int* queue = malloc(sizeof(int) * (d ? d : 1));
    char* seen = calloc(d ? d : 1, 1);
    int64_t* fill = malloc(sizeof(int64_t) * (d ? d : 1));
    if (!J->perm || !J->iperm || !arp || !adj || !deg || !queue || !seen || !fill) goto out;
    /* symmetric adjacency (duplicates are harmless) */
    for (size_t i = 0; i < d; i++)
        for (int64_t q = J->frp[i]; q < J->frp[i + 1]; q++) {
            size_t j = (size_t)J->fci[q];
            if (j == i) continue;
            arp[i + 1]++; arp[j + 1]++;
        }
    for (size_t i = 0; i < d; i++) arp[i + 1] += arp[i];
    memcpy(fill, arp, sizeof(int64_t) * d);
    for (size_t i = 0; i < d; i++)
        for (int64_t q = J->frp[i]; q < J->frp[i + 1]; q++) {
            size_t j = (size_t)J->fci[q];
            if (j == i) continue;
            adj[fill[i]++] = (int)j; adj[fill[j]++] = (int)i;
        }
    for (size_t i = 0; i < d; i++) deg[i] = (int)(arp[i + 1] - arp[i]);
    size_t nout = 0;
    while (nout < d) {
        /* a pseudo-peripheral start in the next component: the minimum-degree
         * unvisited node, then twice the last node of a breadth-first sweep */
        int start = -1;
        for (size_t i = 0; i < d; i++) if (!seen[i] && (start < 0 || deg[i] < deg[start])) start = (int)i;
        for (int sweep = 0; sweep < 2; sweep++) {
            size_t h = 0, tl = 0;
            queue[tl++] = start; seen[start] = 2;
            while (h < tl) {
                int u = queue[h++];
                for (int64_t q = arp[u]; q < arp[u + 1]; q++)
                    if (seen[adj[q]] == 0) { seen[adj[q]] = 2; queue[tl++] = adj[q]; }
            }
            int last = queue[tl - 1];
            for (size_t k = 0; k < tl; k++) seen[queue[k]] = 0;
            start = last;
        }
        /* Cuthill-McKee from start: the neighbours by increasing degree */
        size_t h = nout, tl = nout;
        J->perm[tl++] = start; seen[start] = 1;
        while (h < tl) {
            int u = J->perm[h++];
            size_t b0 = tl;
            for (int64_t q = arp[u]; q < arp[u + 1]; q++)
                if (!seen[adj[q]]) { seen[adj[q]] = 1; J->perm[tl++] = adj[q]; }
            for (size_t a = b0 + 1; a < tl; a++) {
                int v = J->perm[a]; size_t b = a;
                while (b > b0 && deg[J->perm[b - 1]] > deg[v]) { J->perm[b] = J->perm[b - 1]; b--; }
                J->perm[b] = v;
            }
        }
        nout = tl;
    }
    for (size_t i = 0; i < d / 2; i++) { int t = J->perm[i]; J->perm[i] = J->perm[d - 1 - i]; J->perm[d - 1 - i] = t; }
    for (size_t i = 0; i < d; i++) J->iperm[J->perm[i]] = (int)i;
    {
        int kl = 0, ku = 0;
        for (size_t i = 0; i < d; i++)
            for (int64_t q = J->frp[i]; q < J->frp[i + 1]; q++) {
                int off = J->iperm[J->fci[q]] - J->iperm[i];
                if (-off > kl) kl = -off;
                if (off > ku) ku = off;
            }
        J->rkl = kl; J->rku = ku;
        J->rcm_ok = (size_t)(2 * kl + ku + 1) * 4 <= d;
    }
out:
    free(arp); free(adj); free(deg); free(queue); free(seen); free(fill);
}

/* Build the factor pattern from the merged one (see above). */
static bool fact_build(NdsJac* J) {
    size_t d = J->d, n = J->so ? d / 2 : d, nnz = 0;
    J->nf = n;
    if (!grow_i64(&J->frp, n + 1)) return false;
    J->frp[0] = 0;
    if (!J->so) {
        if (!fact_grow(J, J->pnnz)) return false;
        for (size_t q = 0; q < J->pnnz; q++) {
            J->fci[q] = J->pci[q]; J->fc2[q] = 0.0; J->fc1[q] = J->pm[q]; J->fc0[q] = -J->pj[q];
        }
        memcpy(J->frp, J->prp, sizeof(int64_t) * (d + 1));
        J->fnnz = J->pnnz;
        return true;
    }
    /* second-order form: Gu (rows n.., columns < n) kept as its own CSR for
     * the solve's right-hand side a s + Gu r; S on the V block */
    if (!grow_i64(&J->gurp, n + 1)) return false;
    size_t gn = 0;
    J->gurp[0] = 0;
    for (size_t i = 0; i < n; i++) {
        size_t row = n + i;
        size_t extra = (size_t)(J->prp[row + 1] - J->prp[row]);
        if (!fact_grow(J, nnz + extra)) return false;
        if (!grow_i64(&J->guci, gn + extra) || !grow_dbl(&J->gux, gn + extra)) return false;
        size_t rs = nnz;
        for (int64_t q = J->prp[row]; q < J->prp[row + 1]; q++) {
            size_t c = (size_t)J->pci[q];
            size_t cc = c < n ? c : c - n;
            if (c < n && J->pj[q] != 0.0) { J->guci[gn] = (int64_t)c; J->gux[gn] = J->pj[q]; gn++; }
            long at = J->pmark[cc] >= (long)rs ? J->pmark[cc] : -1;
            if (at < 0) {
                at = (long)nnz; J->pmark[cc] = at;
                J->fci[nnz] = (int64_t)cc; J->fc2[nnz] = J->fc1[nnz] = J->fc0[nnz] = 0.0; nnz++;
            }
            if (c < n) J->fc0[at] -= J->pj[q];
            else { J->fc2[at] += J->pm[q]; J->fc1[at] -= J->pj[q]; }
        }
        for (size_t a = rs + 1; a < nnz; a++) {
            int64_t cc = J->fci[a]; double v2 = J->fc2[a], v1 = J->fc1[a], v0 = J->fc0[a];
            size_t b = a;
            while (b > rs && J->fci[b - 1] > cc) {
                J->fci[b] = J->fci[b - 1]; J->fc2[b] = J->fc2[b - 1]; J->fc1[b] = J->fc1[b - 1]; J->fc0[b] = J->fc0[b - 1]; b--;
            }
            J->fci[b] = cc; J->fc2[b] = v2; J->fc1[b] = v1; J->fc0[b] = v0;
        }
        J->frp[i + 1] = (int64_t)nnz;
        J->gurp[i + 1] = (int64_t)gn;
    }
    J->fnnz = nnz;
    for (size_t i = 0; i < d; i++) J->pmark[i] = -1;
    return true;
}

/* Does the problem's pattern have the second-order structure: the first d/2
 * rows are U' = V (M = I there, J = [0 I])? */
static bool hook_is_second_order(const NdsJac* J) {
    size_t d = J->d, n = d / 2;
    if (d % 2 || n == 0) return false;
    for (size_t i = 0; i < n; i++)
        for (int64_t q = J->prp[i]; q < J->prp[i + 1]; q++) {
            size_t c = (size_t)J->pci[q];
            double em = c == i ? 1.0 : 0.0, ej = c == n + i ? 1.0 : 0.0;
            if (J->pm[q] != em || J->pj[q] != ej) return false;
        }
    return true;
}

/* Evaluate the problem's Jacobian and merge it with the diagonal (or the
 * mass matrix) into the provider's pattern; build the factor pattern and
 * choose its storage layout. */
static bool hook_eval(NdsJac* J, NdProblem* P, double t, const double* y) {
    size_t d = J->d;
    const int64_t *rp = NULL, *ci = NULL; const double* x = NULL;
    if (!P->jac_csr_hook(P, t, y, &rp, &ci, &x) || !rp) return false;
    if (!J->prp) J->prp = malloc(sizeof(int64_t) * (d + 1));
    if (!J->pmark) J->pmark = malloc(sizeof(long) * (d ? d : 1));
    if (!J->prp || !J->pmark) return false;
    for (size_t i = 0; i < d; i++) J->pmark[i] = -1;
    const int64_t* mrp = J->mrp; const int64_t* mci = J->mci; const double* mx = J->mx;
    size_t nnz = 0;
    J->prp[0] = 0;
    for (size_t i = 0; i < d; i++) {
        size_t extra = (size_t)(rp[i + 1] - rp[i]) + (mrp ? (size_t)(mrp[i + 1] - mrp[i]) : 1);
        if (!hook_grow(J, nnz + extra)) return false;
        size_t rs = nnz;
        /* the mass (or identity) part first, then the Jacobian's */
        if (mrp) {
            for (int64_t q = mrp[i]; q < mrp[i + 1]; q++) {
                size_t c = (size_t)mci[q];
                if (J->pmark[c] >= (long)rs) { J->pm[J->pmark[c]] += mx[q]; continue; }
                J->pmark[c] = (long)nnz; J->pci[nnz] = (int64_t)c; J->pm[nnz] = mx[q]; J->pj[nnz] = 0.0; nnz++;
            }
        } else {
            J->pmark[i] = (long)nnz; J->pci[nnz] = (int64_t)i; J->pm[nnz] = 1.0; J->pj[nnz] = 0.0; nnz++;
        }
        for (int64_t q = rp[i]; q < rp[i + 1]; q++) {
            size_t c = (size_t)ci[q];
            if (c >= d) return false;
            if (J->pmark[c] >= (long)rs) { J->pj[J->pmark[c]] += x[q]; continue; }
            J->pmark[c] = (long)nnz; J->pci[nnz] = (int64_t)c; J->pj[nnz] = x[q]; J->pm[nnz] = 0.0; nnz++;
        }
        /* sort the row by column (rows are short: insertion sort) */
        for (size_t a = rs + 1; a < nnz; a++) {
            int64_t cc = J->pci[a]; double vj = J->pj[a], vm = J->pm[a];
            size_t b = a;
            while (b > rs && J->pci[b - 1] > cc) {
                J->pci[b] = J->pci[b - 1]; J->pj[b] = J->pj[b - 1]; J->pm[b] = J->pm[b - 1]; b--;
            }
            J->pci[b] = cc; J->pj[b] = vj; J->pm[b] = vm;
        }
        J->prp[i + 1] = (int64_t)nnz;
    }
    J->pnnz = nnz;
    for (size_t i = 0; i < d; i++) J->pmark[i] = -1;
    J->so = J->so_wanted && hook_is_second_order(J);
    if (!fact_build(J)) return false;
    /* the factor's layout: a band when it is a small fraction of the matrix
     * (a 1-D grid), dense when the system is tiny, else sparse */
    size_t n = J->nf;
    int kl = 0, ku = 0;
    for (size_t i = 0; i < n; i++)
        for (int64_t q = J->frp[i]; q < J->frp[i + 1]; q++) {
            long off = (long)J->fci[q] - (long)i;
            if (-off > kl) kl = (int)-off;
            if (off > ku) ku = (int)off;
        }
    J->kl = kl; J->ku = ku;
    J->banded = n >= 16 && (size_t)(2 * kl + ku + 1) * 4 <= n;
    J->sparse = !J->banded && n >= 16;
    J->ldj = J->banded ? kl + ku + 1 : 0;
    J->sym = false; J->rcm_ok = false;
    if (J->sparse) {
        if (J->xy) J->sym = fact_symmetric(J);
        if (!spla_have_umfpack()) fact_rcm(J);
    }
    return true;
}

static void hook_matvec(const NdsJac* J, const double* v, double* out) {
    for (size_t i = 0; i < J->d; i++) {
        double s = 0.0;
        for (int64_t q = J->prp[i]; q < J->prp[i + 1]; q++) s += J->pj[q] * v[J->pci[q]];
        out[i] = s;
    }
}

/* store J(i,j) = v */
static inline void jset(NdsJac* J, size_t i, size_t j, double v) {
    if (J->banded) {
        long r = (long)J->ku + (long)i - (long)j;
        if (r < 0 || r >= J->ldj) return;        /* outside the declared band */
        J->J[(size_t)r + j * (size_t)J->ldj] = v;
    } else J->J[i * J->d + j] = v;
}

static inline double jget(const NdsJac* J, size_t i, size_t j) {
    if (J->banded) {
        long r = (long)J->ku + (long)i - (long)j;
        if (r < 0 || r >= J->ldj) return 0.0;
        return J->J[(size_t)r + j * (size_t)J->ldj];
    }
    return J->J[i * J->d + j];
}

bool nds_jac_eval(NdsJac* J, NdProblem* P, double t, const double* y, const double* f) {
    size_t d = J->d;
    nds_stats.njev++;
    if (J->kind == NDS_JAC_HOOK) {
        (void)f;
        if (!hook_eval(J, P, t, y)) return false;
        J->valid = true; J->tj = t;
        return true;
    }
    if (J->kind == NDS_JAC_CONST) {
        if (J->valid) return true;              /* constant: evaluated once */
        const double* A = P->op->A;
        for (size_t i = 0; i < d; i++) {
            size_t j0 = J->banded ? ((long)i - J->kl > 0 ? i - (size_t)J->kl : 0) : 0;
            size_t j1 = J->banded ? (i + (size_t)J->ku < d - 1 ? i + (size_t)J->ku : d - 1) : d - 1;
            for (size_t j = j0; j <= j1; j++) jset(J, i, j, A[i * d + j]);
        }
        J->valid = true; J->tj = t;
        return true;
    }
    if (J->kind == NDS_JAC_ANALYTIC) {
        memcpy(J->args, y, sizeof(double) * d);
        J->args[d] = t;
        if (J->nprog && !compiled_eval_real_batch((const CompiledProgram* const*)J->prog, J->nprog,
                                                J->args, d + 1, J->vals)) {
            /* a non-finite entry (a singular point of a derivative): FD this once */
            goto fd;
        }
        if (J->banded) memset(J->J, 0, sizeof(double) * (size_t)J->ldj * d);
        else memset(J->J, 0, sizeof(double) * d * d);
        for (size_t k = 0; k < J->nnz; k++) jset(J, (size_t)J->ri[k], (size_t)J->ci[k], J->vals[k]);
        J->valid = true; J->tj = t;
        return true;
    }
fd:
    if (J->banded) {
        /* forward differences, columns coloured mod (kl + ku + 1) */
        if (!J->yp) { J->yp = malloc(sizeof(double) * d); J->fp = malloc(sizeof(double) * d * 2); }
        if (!J->yp || !J->fp) return false;
        double* f0 = J->fp + d;
        if (f) memcpy(f0, f, sizeof(double) * d);
        else { nds_stats.nfev++; if (!nd_rhs_real(P, t, y, f0)) return false; }
        int w = J->kl + J->ku + 1;
        double* fd = malloc(sizeof(double) * d);
        double* hs = malloc(sizeof(double) * d);
        if (!fd || !hs) { free(fd); free(hs); return false; }
        memset(J->J, 0, sizeof(double) * (size_t)J->ldj * d);
        bool ok = true;
        for (int g = 0; g < w && ok; g++) {
            memcpy(J->yp, y, sizeof(double) * d);
            for (size_t j = (size_t)g; j < d; j += (size_t)w) {
                double hj = sqrt(DBL_EPSILON) * fmax(fabs(y[j]), 1e-8);
                volatile double yt = y[j] + hj;      /* exact representable step */
                hs[j] = yt - y[j];
                J->yp[j] = yt;
            }
            nds_stats.nfev++;
            if (!nd_rhs_real(P, t, J->yp, fd)) { ok = false; break; }
            for (size_t j = (size_t)g; j < d; j += (size_t)w) {
                size_t i0 = j > (size_t)J->ku ? j - (size_t)J->ku : 0;
                size_t i1 = j + (size_t)J->kl < d - 1 ? j + (size_t)J->kl : d - 1;
                for (size_t i = i0; i <= i1; i++) jset(J, i, j, (fd[i] - f0[i]) / hs[j]);
            }
        }
        free(fd); free(hs);
        if (!ok) return false;
        J->valid = true; J->tj = t;
        return true;
    }
    {
        double* Jd = J->J;
        if (!nd_jacobian_real(P, t, y, Jd)) return false;
        J->valid = true; J->tj = t;
        return true;
    }
}

bool nds_jac_can_matvec(const NdsJac* J) {
    return J && J->kind != NDS_JAC_FD && !(J->kind == NDS_JAC_HOOK && J->mass);
}

double nds_jac_wnorm(const NdsJac* J, const double* ewt) {
    size_t d = J->d;
    double mx = 0.0;
    if (J->kind == NDS_JAC_HOOK) {
        if (!J->valid) return 0.0;
        for (size_t i = 0; i < d; i++) {
            double s = 0.0, mii = 1.0;
            for (int64_t q = J->prp[i]; q < J->prp[i + 1]; q++) {
                s += fabs(J->pj[q]) / ewt[J->pci[q]];
                if ((size_t)J->pci[q] == i && J->mass) mii = fabs(J->pm[q]);
            }
            s *= ewt[i];
            if (mii > 0.0) s /= mii;            /* a lumped M^-1 */
            if (s > mx) mx = s;
        }
        return mx;
    }
    for (size_t i = 0; i < d; i++) {
        double s = 0.0;
        size_t j0 = 0, j1 = d - 1;
        if (J->banded) { j0 = (long)i - J->kl > 0 ? i - (size_t)J->kl : 0; j1 = i + (size_t)J->ku < d - 1 ? i + (size_t)J->ku : d - 1; }
        for (size_t j = j0; j <= j1; j++) s += fabs(jget(J, i, j)) / ewt[j];
        s *= ewt[i];
        if (s > mx) mx = s;
    }
    return mx;
}

void nds_jac_matvec(const NdsJac* J, const double* v, double* out) {
    size_t d = J->d;
    if (J->kind == NDS_JAC_HOOK) { hook_matvec(J, v, out); return; }
    for (size_t i = 0; i < d; i++) {
        double s = 0.0;
        if (J->banded) {
            size_t j0 = (long)i - J->kl > 0 ? i - (size_t)J->kl : 0;
            size_t j1 = i + (size_t)J->ku < d - 1 ? i + (size_t)J->ku : d - 1;
            for (size_t j = j0; j <= j1; j++) s += jget(J, i, j) * v[j];
        } else {
            const double* row = &J->J[i * d];
            for (size_t j = 0; j < d; j++) s += row[j] * v[j];
        }
        out[i] = s;
    }
}

/* ------------------------------------------------------------------ *
 *  LU factors of (ar + i ai) I - J                                    *
 * ------------------------------------------------------------------ */
void nds_lu_init(NdsLu* L, size_t d, bool cplx) {
    memset(L, 0, sizeof(*L));
    L->d = d; L->nf = d; L->cplx = cplx;
}

/* The factor pattern's entry q at the shift a = ar + i ai:
 * a^2 fc2 + a fc1 + fc0. */
static inline void fact_val(const NdsJac* J, int64_t q, double ar, double ai, double* re, double* im) {
    double c2 = J->fc2[q], c1 = J->fc1[q];
    *re = (ar * ar - ai * ai) * c2 + ar * c1 + J->fc0[q];
    *im = 2.0 * ar * ai * c2 + ai * c1;
}

void nds_lu_free(NdsLu* L) {
    free(L->a); free(L->ipiv); free(L->mrhs); free(L->perm);
    spf_free((SpFactor*)L->sf);
    fem_chol_free((FemChol*)L->chol);
    L->a = NULL; L->ipiv = NULL; L->mrhs = NULL; L->perm = NULL; L->sf = NULL; L->chol = NULL;
    L->ok = false; L->cap = 0;
}

/* Storage of at least `need` doubles in L->a (and d pivots). */
static bool lu_reserve(NdsLu* L, size_t need) {
    if (need > L->cap) {
        free(L->a);
        L->a = malloc(sizeof(double) * (need ? need : 1));
        L->cap = L->a ? need : 0;
    }
    if (!L->ipiv) L->ipiv = malloc(sizeof(int) * (L->d ? L->d : 1));
    return L->a && L->ipiv;
}

/* In-house dense LU with partial pivoting, column-major (real), in place;
 * ipiv 0-based.  False on an exactly singular pivot. */
static bool lu_dense_real(size_t n, double* a, int* ipiv) {
    for (size_t k = 0; k < n; k++) {
        size_t p = k; double mx = fabs(a[k + k * n]);
        for (size_t i = k + 1; i < n; i++) { double v = fabs(a[i + k * n]); if (v > mx) { mx = v; p = i; } }
        ipiv[k] = (int)p;
        if (mx == 0.0) return false;
        if (p != k) for (size_t j = 0; j < n; j++) { double t = a[k + j * n]; a[k + j * n] = a[p + j * n]; a[p + j * n] = t; }
        double piv = a[k + k * n];
        for (size_t i = k + 1; i < n; i++) a[i + k * n] /= piv;
        for (size_t j = k + 1; j < n; j++) {
            double akj = a[k + j * n];
            if (akj == 0.0) continue;
            double* cj = &a[j * n];
            const double* ck = &a[k * n];
            for (size_t i = k + 1; i < n; i++) cj[i] -= ck[i] * akj;
        }
    }
    return true;
}

/* Complex counterpart, interleaved (re, im), column-major. */
static bool lu_dense_cplx(size_t n, double* a, int* ipiv) {
    #define RE(i, j) a[2 * ((i) + (j) * n)]
    #define IM(i, j) a[2 * ((i) + (j) * n) + 1]
    for (size_t k = 0; k < n; k++) {
        size_t p = k; double mx = fabs(RE(k, k)) + fabs(IM(k, k));
        for (size_t i = k + 1; i < n; i++) { double v = fabs(RE(i, k)) + fabs(IM(i, k)); if (v > mx) { mx = v; p = i; } }
        ipiv[k] = (int)p;
        if (mx == 0.0) return false;
        if (p != k) for (size_t j = 0; j < n; j++) {
            double t = RE(k, j); RE(k, j) = RE(p, j); RE(p, j) = t;
            t = IM(k, j); IM(k, j) = IM(p, j); IM(p, j) = t;
        }
        double pr = RE(k, k), pi = IM(k, k), den = pr * pr + pi * pi;
        double ir = pr / den, ii = -pi / den;            /* 1/pivot */
        for (size_t i = k + 1; i < n; i++) {
            double xr = RE(i, k), xi = IM(i, k);
            RE(i, k) = xr * ir - xi * ii; IM(i, k) = xr * ii + xi * ir;
        }
        for (size_t j = k + 1; j < n; j++) {
            double br = RE(k, j), bi = IM(k, j);
            if (br == 0.0 && bi == 0.0) continue;
            for (size_t i = k + 1; i < n; i++) {
                double lr = RE(i, k), li = IM(i, k);
                RE(i, j) -= lr * br - li * bi; IM(i, j) -= lr * bi + li * br;
            }
        }
    }
    #undef RE
    #undef IM
    return true;
}

/* In-house banded LU with partial pivoting in LAPACK gbtrf layout
 * (ldab = 2kl+ku+1, A(i,j) at ab[kl+ku+i-j + j*ldab]); real. */
static bool lu_band_real(int n, int kl, int ku, double* ab, int ldab, int* ipiv) {
    int kv = ku + kl;
    #define AB(i, j) ab[(size_t)(kv + (i) - (j)) + (size_t)(j) * (size_t)ldab]
    for (int k = 0; k < n; k++) {
        int imax = k + kl < n - 1 ? k + kl : n - 1;
        int p = k; double mx = fabs(AB(k, k));
        for (int i = k + 1; i <= imax; i++) { double v = fabs(AB(i, k)); if (v > mx) { mx = v; p = i; } }
        ipiv[k] = p;
        if (mx == 0.0) return false;
        int jmax = k + kv < n - 1 ? k + kv : n - 1;
        if (p != k) for (int j = k; j <= jmax; j++) { double t = AB(k, j); AB(k, j) = AB(p, j); AB(p, j) = t; }
        double piv = AB(k, k);
        for (int i = k + 1; i <= imax; i++) AB(i, k) /= piv;
        for (int j = k + 1; j <= jmax; j++) {
            double akj = AB(k, j);
            if (akj == 0.0) continue;
            for (int i = k + 1; i <= imax; i++) AB(i, j) -= AB(i, k) * akj;
        }
    }
    #undef AB
    return true;
}

static bool lu_band_cplx(int n, int kl, int ku, double* ab, int ldab, int* ipiv) {
    int kv = ku + kl;
    #define RB(i, j) ab[2 * ((size_t)(kv + (i) - (j)) + (size_t)(j) * (size_t)ldab)]
    #define IB(i, j) ab[2 * ((size_t)(kv + (i) - (j)) + (size_t)(j) * (size_t)ldab) + 1]
    for (int k = 0; k < n; k++) {
        int imax = k + kl < n - 1 ? k + kl : n - 1;
        int p = k; double mx = fabs(RB(k, k)) + fabs(IB(k, k));
        for (int i = k + 1; i <= imax; i++) { double v = fabs(RB(i, k)) + fabs(IB(i, k)); if (v > mx) { mx = v; p = i; } }
        ipiv[k] = p;
        if (mx == 0.0) return false;
        int jmax = k + kv < n - 1 ? k + kv : n - 1;
        if (p != k) for (int j = k; j <= jmax; j++) {
            double t = RB(k, j); RB(k, j) = RB(p, j); RB(p, j) = t;
            t = IB(k, j); IB(k, j) = IB(p, j); IB(p, j) = t;
        }
        double pr = RB(k, k), pi = IB(k, k), den = pr * pr + pi * pi;
        double ir = pr / den, ii = -pi / den;
        for (int i = k + 1; i <= imax; i++) {
            double xr = RB(i, k), xi = IB(i, k);
            RB(i, k) = xr * ir - xi * ii; IB(i, k) = xr * ii + xi * ir;
        }
        for (int j = k + 1; j <= jmax; j++) {
            double br = RB(k, j), bi = IB(k, j);
            if (br == 0.0 && bi == 0.0) continue;
            for (int i = k + 1; i <= imax; i++) {
                double lr = RB(i, k), li = IB(i, k);
                RB(i, j) -= lr * br - li * bi; IB(i, j) -= lr * bi + li * br;
            }
        }
    }
    #undef RB
    #undef IB
    return true;
}

/* The band factor of the matrix in L->a (LAPACK gbtrf layout): LAPACK, else
 * the in-house partial-pivoting band LU. */
static bool lu_band_run(NdsLu* L, int n, int kl, int ku) {
    int info = L->cplx ? mat_lapack_zgbtrf(n, kl, ku, L->a, L->ldab, L->ipiv)
                       : mat_lapack_dgbtrf(n, kl, ku, L->a, L->ldab, L->ipiv);
    L->lapack = 1;
    if (info < 0) {      /* no LAPACK (stub): in-house, 0-based pivots */
        L->lapack = 0;
        bool ok = L->cplx ? lu_band_cplx(n, kl, ku, L->a, L->ldab, L->ipiv)
                          : lu_band_real(n, kl, ku, L->a, L->ldab, L->ipiv);
        info = ok ? 0 : 1;
    }
    L->ok = (info == 0);
    return L->ok;
}

/* (ar + i ai) M - J of the hooked pattern into band storage, row i / column j
 * of the pattern at (map[i], map[j]) (map NULL: the identity). */
static bool lu_band_fill_hook(NdsLu* L, const NdsJac* J, int kl, int ku, const int* map,
                              double ar, double ai) {
    size_t n = L->nf;
    bool cplx = L->cplx;
    L->kl = kl; L->ku = ku; L->ldab = 2 * kl + ku + 1;
    size_t need = (size_t)L->ldab * n * (cplx ? 2 : 1);
    if (!lu_reserve(L, need)) return false;
    memset(L->a, 0, sizeof(double) * need);
    for (size_t i = 0; i < n; i++) {
        long ii = map ? map[i] : (long)i;
        for (int64_t q = J->frp[i]; q < J->frp[i + 1]; q++) {
            long jj = map ? map[J->fci[q]] : (long)J->fci[q];
            size_t pos = (size_t)(kl + ku + ii - jj) + (size_t)jj * (size_t)L->ldab;
            double re, im;
            fact_val(J, q, ar, ai, &re, &im);
            if (cplx) { L->a[2 * pos] = re; L->a[2 * pos + 1] = im; }
            else L->a[pos] = re;
        }
    }
    return true;
}

/* The sparse factor of (ar + i ai) M - J on the hooked pattern:
 *   - a symmetric positive definite matrix whose unknowns sit in the plane
 *     (finite elements at a real shift): the nested-dissection Cholesky;
 *   - UMFPACK when linked;
 *   - else the band LU of the reverse Cuthill-McKee renumbering, when that
 *     band is narrow (a periodic or 2-D grid);
 *   - else spf_factor (its own band or dense fallback). */
static bool lu_factor_sparse(NdsLu* L, const NdsJac* J, double ar, double ai) {
    size_t nnz = J->fnnz, d = L->nf;
    bool cplx = L->cplx;
    spf_free((SpFactor*)L->sf); L->sf = NULL;
    fem_chol_free((FemChol*)L->chol); L->chol = NULL;
    free(L->perm); L->perm = NULL;
    L->banded = false;
    if (!cplx && J->sym && J->xy) {
        double* x = malloc(sizeof(double) * (nnz ? nnz : 1));
        if (x) {
            double im;
            for (size_t q = 0; q < nnz; q++) fact_val(J, (int64_t)q, ar, 0.0, &x[q], &im);
            const char* why = NULL;
            L->chol = fem_chol_factor((int64_t)d, J->frp, J->fci, x, J->xy, &why);
            free(x);
            if (L->chol) { L->ok = true; return true; }
        }
    }
    if (!spla_have_umfpack() && J->rcm_ok) {
        L->perm = malloc(sizeof(int) * (d ? d : 1));
        if (!L->perm) return false;
        memcpy(L->perm, J->perm, sizeof(int) * d);
        if (!lu_band_fill_hook(L, J, J->rkl, J->rku, J->iperm, ar, ai)) return false;
        L->banded = true;
        L->sparse = false;
        return lu_band_run(L, (int)d, J->rkl, J->rku);   /* d = nf here */
    }
    if (!lu_reserve(L, nnz * (cplx ? 2 : 1))) return false;
    for (size_t q = 0; q < nnz; q++) {
        double re, im;
        fact_val(J, (int64_t)q, ar, ai, &re, &im);
        if (cplx) { L->a[2 * q] = re; L->a[2 * q + 1] = im; }
        else L->a[q] = re;
    }
    SpMat A; memset(&A, 0, sizeof A);
    A.m = A.n = (int64_t)d; A.nnz = (int64_t)nnz;
    A.rp = J->frp; A.ci = J->fci; A.x = L->a; A.cplx = cplx;
    SpfStatus st;
    L->sf = spf_factor(&A, cplx ? SPF_WANT_LU : SPF_WANT_AUTO, &st);
    L->ok = L->sf != NULL;
    return L->ok;
}

bool nds_lu_factor(NdsLu* L, const NdsJac* J, double ar, double ai) {
    size_t d = L->d;
    bool cplx = L->cplx;
    int w = cplx ? 2 : 1;
    bool hook = J->kind == NDS_JAC_HOOK;
    L->ok = false; L->ar = ar; L->ai = ai;
    nds_stats.nlu++;
    L->banded = J->banded;
    L->sparse = hook && J->sparse;
    L->jac = J;
    L->nf = hook ? J->nf : d;
    /* scratch for the mass-matrix form (M b), the RCM permutation, the
     * interleaved complex right-hand side of a sparse solve and the
     * second-order form's Schur right-hand side */
    if (hook && !L->mrhs) {
        L->mrhs = malloc(sizeof(double) * 4 * (d ? d : 1));
        if (!L->mrhs) return false;
    }
    if (L->sparse) return lu_factor_sparse(L, J, ar, ai);
    if (L->sf) { spf_free((SpFactor*)L->sf); L->sf = NULL; }
    if (L->chol) { fem_chol_free((FemChol*)L->chol); L->chol = NULL; }
    if (L->perm) { free(L->perm); L->perm = NULL; }
    if (J->banded) {
        int kl = J->kl, ku = J->ku;
        if (hook) {
            /* (ar + i ai) M - J straight from the factor pattern */
            if (!lu_band_fill_hook(L, J, kl, ku, NULL, ar, ai)) return false;
            return lu_band_run(L, (int)L->nf, kl, ku);
        }
        L->kl = kl; L->ku = ku; L->ldab = 2 * kl + ku + 1;
        size_t need = (size_t)L->ldab * d * (size_t)w;
        if (!lu_reserve(L, need)) return false;
        memset(L->a, 0, sizeof(double) * need);
        for (size_t j = 0; j < d; j++) {
            size_t i0 = j > (size_t)ku ? j - (size_t)ku : 0;
            size_t i1 = j + (size_t)kl < d - 1 ? j + (size_t)kl : d - 1;
            for (size_t i = i0; i <= i1; i++) {
                double jv = J->J[(size_t)(ku + (long)i - (long)j) + j * (size_t)J->ldj];
                size_t pos = (size_t)(kl + ku + (long)i - (long)j) + j * (size_t)L->ldab;
                if (cplx) {
                    L->a[2 * pos] = (i == j ? ar : 0.0) - jv;
                    L->a[2 * pos + 1] = (i == j ? ai : 0.0);
                } else L->a[pos] = (i == j ? ar : 0.0) - jv;
            }
        }
        return lu_band_run(L, (int)d, kl, ku);
    }
    if (hook) d = L->nf;
    size_t need = d * d * (size_t)w;
    if (!lu_reserve(L, need)) return false;
    if (hook) {
        memset(L->a, 0, sizeof(double) * need);
        for (size_t i = 0; i < d; i++)
            for (int64_t q = J->frp[i]; q < J->frp[i + 1]; q++) {
                size_t pos = i + (size_t)J->fci[q] * d;
                double re, im;
                fact_val(J, q, ar, ai, &re, &im);
                if (cplx) { L->a[2 * pos] = re; L->a[2 * pos + 1] = im; }
                else L->a[pos] = re;
            }
    } else
    for (size_t j = 0; j < d; j++)
        for (size_t i = 0; i < d; i++) {
            double jv = J->J[i * d + j];
            size_t pos = i + j * d;
            if (cplx) { L->a[2 * pos] = (i == j ? ar : 0.0) - jv; L->a[2 * pos + 1] = (i == j ? ai : 0.0); }
            else L->a[pos] = (i == j ? ar : 0.0) - jv;
        }
    int info = -1;
    if (d >= 24) {   /* LAPACK pays off past tiny systems */
        info = cplx ? mat_lapack_zgetrf((int)d, (int)d, L->a, (int)d, L->ipiv)
                    : mat_lapack_dgetrf((int)d, (int)d, L->a, (int)d, L->ipiv);
        L->lapack = 1;
    }
    if (info < 0) {
        L->lapack = 0;
        bool ok = cplx ? lu_dense_cplx(d, L->a, L->ipiv) : lu_dense_real(d, L->a, L->ipiv);
        info = ok ? 0 : 1;
    }
    L->ok = (info == 0);
    return L->ok;
}

/* Pivot index as 0-based (LAPACK returns 1-based). */
static inline int piv0(const NdsLu* L, size_t k) { return L->lapack ? L->ipiv[k] - 1 : L->ipiv[k]; }

/* The mass-matrix form: b <- M b (the problem's constant M). */
static void lu_apply_mass(const NdsLu* L, double* b) {
    const NdsJac* J = L->jac;
    if (!J || J->kind != NDS_JAC_HOOK || !J->mass) return;
    const int64_t* rp = J->mrp; const int64_t* ci = J->mci; const double* x = J->mx;
    double* t = L->mrhs;
    for (size_t i = 0; i < L->d; i++) {
        double s = 0.0;
        for (int64_t q = rp[i]; q < rp[i + 1]; q++) s += x[q] * b[ci[q]];
        t[i] = s;
    }
    memcpy(b, t, sizeof(double) * L->d);
}

static void lu_solve_band_real(NdsLu* L, double* b);
static void lu_solve_band_cplx(NdsLu* L, double* br, double* bi);

static void lu_core_solve(NdsLu* L, double* b);
static void lu_core_solve_c(NdsLu* L, double* br, double* bi);

/* The second-order form's solve, from the Schur factor on V:
 * S y = a s + Gu r,  x = (r + y) / a  for (r, s) = b (after M b). */
static void lu_so_solve(NdsLu* L, double* br, double* bi) {
    const NdsJac* J = L->jac;
    size_t n = L->nf;
    double ar = L->ar, ai = L->ai;
    double* wr = L->mrhs + 2 * L->d;
    double* wi = wr + n;
    double *rr = br, *sr = br + n;
    double *ri = bi, *si = bi ? bi + n : NULL;
    for (size_t i = 0; i < n; i++) {
        double gr = 0.0, gi = 0.0;
        for (int64_t q = J->gurp[i]; q < J->gurp[i + 1]; q++) {
            gr += J->gux[q] * rr[J->guci[q]];
            if (bi) gi += J->gux[q] * ri[J->guci[q]];
        }
        if (bi) { wr[i] = ar * sr[i] - ai * si[i] + gr; wi[i] = ar * si[i] + ai * sr[i] + gi; }
        else wr[i] = ar * sr[i] + gr;
    }
    if (bi) lu_core_solve_c(L, wr, wi); else lu_core_solve(L, wr);
    if (bi) {
        double den = ar * ar + ai * ai;
        for (size_t i = 0; i < n; i++) {
            double pr = rr[i] + wr[i], pi = ri[i] + wi[i];
            rr[i] = (pr * ar + pi * ai) / den; ri[i] = (pi * ar - pr * ai) / den;
            sr[i] = wr[i]; si[i] = wi[i];
        }
    } else
        for (size_t i = 0; i < n; i++) { rr[i] = (rr[i] + wr[i]) / ar; sr[i] = wr[i]; }
}

void nds_lu_solve(NdsLu* L, double* b) {
    nds_stats.nsolve++;
    lu_apply_mass(L, b);
    if (L->jac && L->jac->kind == NDS_JAC_HOOK && L->nf != L->d) { lu_so_solve(L, b, NULL); return; }
    lu_core_solve(L, b);
}

void nds_lu_solve_c(NdsLu* L, double* br, double* bi) {
    nds_stats.nsolve++;
    lu_apply_mass(L, br);
    lu_apply_mass(L, bi);
    if (L->jac && L->jac->kind == NDS_JAC_HOOK && L->nf != L->d) { lu_so_solve(L, br, bi); return; }
    lu_core_solve_c(L, br, bi);
}

static void lu_core_solve(NdsLu* L, double* b) {
    size_t d = L->nf;
    if (L->chol) { fem_chol_solve((const FemChol*)L->chol, b, b); return; }
    if (L->sf) { spf_solve((const SpFactor*)L->sf, b, b, 1, false); return; }
    if (L->perm) {
        /* the RCM-renumbered band: z = P b, solve, b = P^T z */
        double* z = L->mrhs;
        for (size_t i = 0; i < d; i++) z[i] = b[L->perm[i]];
        lu_solve_band_real(L, z);
        for (size_t i = 0; i < d; i++) b[L->perm[i]] = z[i];
        return;
    }
    if (L->banded) { lu_solve_band_real(L, b); return; }
    const double* a = L->a;
    for (size_t k = 0; k < d; k++) {
        size_t p = (size_t)piv0(L, k);
        if (p != k) { double t = b[k]; b[k] = b[p]; b[p] = t; }
    }
    for (size_t j = 0; j < d; j++) {          /* L, unit diagonal, column sweep */
        double bj = b[j];
        if (bj == 0.0) continue;
        const double* cj = &a[j * d];
        for (size_t i = j + 1; i < d; i++) b[i] -= cj[i] * bj;
    }
    for (size_t j = d; j-- > 0; ) {           /* U */
        const double* cj = &a[j * d];
        b[j] /= cj[j];
        double bj = b[j];
        if (bj == 0.0) continue;
        for (size_t i = 0; i < j; i++) b[i] -= cj[i] * bj;
    }
}

static void lu_solve_band_real(NdsLu* L, double* b) {
    size_t d = L->nf;
    {   /* the factor's own band; for the RCM layout b is already renumbered */
        int kl = L->kl, ku = L->ku, ldab = L->ldab, kv = kl + ku;
        const double* ab = L->a;
        /* forward: apply P and L */
        for (size_t k = 0; k < d; k++) {
            size_t p = (size_t)piv0(L, k);
            if (p != k) { double t = b[k]; b[k] = b[p]; b[p] = t; }
            double bk = b[k];
            if (bk == 0.0) continue;
            size_t imax = k + (size_t)kl < d - 1 ? k + (size_t)kl : d - 1;
            for (size_t i = k + 1; i <= imax; i++)
                b[i] -= ab[(size_t)(kv + (long)i - (long)k) + k * (size_t)ldab] * bk;
        }
        /* back: U has bandwidth kl + ku */
        for (size_t j = d; j-- > 0; ) {
            b[j] /= ab[(size_t)kv + j * (size_t)ldab];
            double bj = b[j];
            if (bj == 0.0) continue;
            size_t i0 = j > (size_t)kv ? j - (size_t)kv : 0;
            for (size_t i = i0; i < j; i++)
                b[i] -= ab[(size_t)(kv + (long)i - (long)j) + j * (size_t)ldab] * bj;
        }
    }
}

static void lu_core_solve_c(NdsLu* L, double* br, double* bi) {
    size_t d = L->nf;
    if (L->sf) {
        double* z = L->mrhs;                     /* interleaved (re, im) */
        for (size_t i = 0; i < d; i++) { z[2 * i] = br[i]; z[2 * i + 1] = bi[i]; }
        spf_solve((const SpFactor*)L->sf, z, z, 1, false);
        for (size_t i = 0; i < d; i++) { br[i] = z[2 * i]; bi[i] = z[2 * i + 1]; }
        return;
    }
    if (L->perm) {
        double* zr = L->mrhs; double* zi = L->mrhs + d;
        for (size_t i = 0; i < d; i++) { zr[i] = br[L->perm[i]]; zi[i] = bi[L->perm[i]]; }
        lu_solve_band_cplx(L, zr, zi);
        for (size_t i = 0; i < d; i++) { br[L->perm[i]] = zr[i]; bi[L->perm[i]] = zi[i]; }
        return;
    }
    if (L->banded) { lu_solve_band_cplx(L, br, bi); return; }
    const double* a = L->a;
    for (size_t k = 0; k < d; k++) {
        size_t p = (size_t)piv0(L, k);
        if (p != k) { double t = br[k]; br[k] = br[p]; br[p] = t; t = bi[k]; bi[k] = bi[p]; bi[p] = t; }
    }
    for (size_t j = 0; j < d; j++) {
        double xr = br[j], xi = bi[j];
        if (xr == 0.0 && xi == 0.0) continue;
        for (size_t i = j + 1; i < d; i++) {
            size_t q = i + j * d;
            double lr = a[2 * q], li = a[2 * q + 1];
            br[i] -= lr * xr - li * xi; bi[i] -= lr * xi + li * xr;
        }
    }
    for (size_t j = d; j-- > 0; ) {
        size_t q = j + j * d;
        double ur = a[2 * q], ui = a[2 * q + 1], den = ur * ur + ui * ui;
        double xr = (br[j] * ur + bi[j] * ui) / den, xi = (bi[j] * ur - br[j] * ui) / den;
        br[j] = xr; bi[j] = xi;
        if (xr == 0.0 && xi == 0.0) continue;
        for (size_t i = 0; i < j; i++) {
            size_t q2 = i + j * d;
            double vr = a[2 * q2], vi = a[2 * q2 + 1];
            br[i] -= vr * xr - vi * xi; bi[i] -= vr * xi + vi * xr;
        }
    }
}

static void lu_solve_band_cplx(NdsLu* L, double* br, double* bi) {
    size_t d = L->nf;
    const double* a = L->a;
    {
        int kl = L->kl, ku = L->ku, ldab = L->ldab, kv = kl + ku;
        #define POS(i, j) ((size_t)(kv + (long)(i) - (long)(j)) + (size_t)(j) * (size_t)ldab)
        for (size_t k = 0; k < d; k++) {
            size_t p = (size_t)piv0(L, k);
            if (p != k) { double t = br[k]; br[k] = br[p]; br[p] = t; t = bi[k]; bi[k] = bi[p]; bi[p] = t; }
            double xr = br[k], xi = bi[k];
            if (xr == 0.0 && xi == 0.0) continue;
            size_t imax = k + (size_t)kl < d - 1 ? k + (size_t)kl : d - 1;
            for (size_t i = k + 1; i <= imax; i++) {
                size_t q = POS(i, k);
                double lr = a[2 * q], li = a[2 * q + 1];
                br[i] -= lr * xr - li * xi; bi[i] -= lr * xi + li * xr;
            }
        }
        for (size_t j = d; j-- > 0; ) {
            size_t q = POS(j, j);
            double ur = a[2 * q], ui = a[2 * q + 1], den = ur * ur + ui * ui;
            double xr = (br[j] * ur + bi[j] * ui) / den, xi = (bi[j] * ur - br[j] * ui) / den;
            br[j] = xr; bi[j] = xi;
            if (xr == 0.0 && xi == 0.0) continue;
            size_t i0 = j > (size_t)kv ? j - (size_t)kv : 0;
            for (size_t i = i0; i < j; i++) {
                size_t q2 = POS(i, j);
                double vr = a[2 * q2], vi = a[2 * q2 + 1];
                br[i] -= vr * xr - vi * xi; bi[i] -= vr * xi + vi * xr;
            }
        }
        #undef POS
    }
}
