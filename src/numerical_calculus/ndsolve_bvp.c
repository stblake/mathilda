/* Mathilda — NDSolve two-point boundary-value methods (see ndsolve_bvp.h). */
#include "ndsolve_bvp.h"
#include "../compile/compile.h"
#include "../eval.h"
#include "../message.h"
#include "../sym_names.h"
#ifdef USE_LAPACK
#include "../linalg/lapack.h"
#endif
#include <math.h>
#include <float.h>
#include <stdlib.h>
#include <string.h>

/* ------------------------------------------------------------------ *
 *  Boundary residuals                                                 *
 * ------------------------------------------------------------------ */
typedef struct {
    size_t d, nbc;
    CompiledProgram** prog;     /* [nbc] or NULL (interpreted)            */
    double* args;               /* [2d]                                   */
    const NdBvpConds* C;
    NdProblem sh;               /* shell: nd_eval_bound                   */
    NdBind* bind;               /* [2d]                                   */
    bool*   uses_a;             /* [nbc] residual reads y(a)              */
    bool*   uses_b;             /* [nbc] residual reads y(b)              */
} BcEval;

static bool bc_init(BcEval* B, const NdBvpConds* C, size_t d) {
    memset(B, 0, sizeof(*B));
    B->d = d; B->nbc = C->nbc; B->C = C;
    B->args = malloc(sizeof(double) * 2 * d);
    const char** names = malloc(sizeof(char*) * 2 * d);
    CompileType* types = malloc(sizeof(CompileType) * 2 * d);
    for (size_t i = 0; i < d; i++) {
        names[i] = C->ya[i]->data.symbol.name; types[i] = CT_REAL;
        names[d + i] = C->yb[i]->data.symbol.name; types[d + i] = CT_REAL;
    }
    B->prog = calloc(C->nbc, sizeof(CompiledProgram*));
    bool ok = true;
    for (size_t r = 0; r < C->nbc && ok; r++) {
        B->prog[r] = compile_expr(C->bc[r], names, types, 2 * d);
        if (!B->prog[r] || compiled_result_type(B->prog[r]) != CT_REAL) ok = false;
    }
    free(names); free(types);
    if (!ok) {
        for (size_t r = 0; r < C->nbc; r++) if (B->prog[r]) compiled_free(B->prog[r]);
        free(B->prog); B->prog = NULL;
        B->sh.d = 0; B->sh.spec = numeric_machine_spec();
        B->bind = malloc(sizeof(NdBind) * 2 * d);
        for (size_t i = 0; i < d; i++) {
            nd_bind_snapshot(&B->bind[i], C->ya[i]->data.symbol.name);
            nd_bind_snapshot(&B->bind[d + i], C->yb[i]->data.symbol.name);
        }
    }
    /* which end each residual reads */
    B->uses_a = calloc(C->nbc, sizeof(bool));
    B->uses_b = calloc(C->nbc, sizeof(bool));
    for (size_t r = 0; r < C->nbc; r++)
        for (size_t i = 0; i < 2 * d; i++) {
            Expr* sym = i < d ? C->ya[i] : C->yb[i - d];
            Expr* fq = eval_and_free(nd_call2(SYM_FreeQ, expr_copy(C->bc[r]), expr_copy(sym)));
            bool free_ = fq && fq->type == EXPR_SYMBOL && fq->data.symbol.name == SYM_True;
            expr_free(fq);
            if (!free_) { if (i < d) B->uses_a[r] = true; else B->uses_b[r] = true; }
        }
    return true;
}

static void bc_free(BcEval* B) {
    if (B->prog) { for (size_t r = 0; r < B->nbc; r++) compiled_free(B->prog[r]); free(B->prog); }
    if (B->bind) { for (size_t i = 0; i < 2 * B->d; i++) nd_bind_restore(&B->bind[i]); free(B->bind); }
    free(B->args); free(B->uses_a); free(B->uses_b);
}

static bool bc_eval(BcEval* B, const double* ya, const double* yb, double* out) {
    size_t d = B->d;
    if (B->prog) {
        memcpy(B->args, ya, sizeof(double) * d);
        memcpy(B->args + d, yb, sizeof(double) * d);
        return compiled_eval_real_batch((const CompiledProgram* const*)B->prog, B->nbc,
                                        B->args, 2 * d, out);
    }
    for (size_t i = 0; i < d; i++) {
        nd_bind_set(&B->bind[i], expr_new_real(ya[i]));
        nd_bind_set(&B->bind[d + i], expr_new_real(yb[i]));
    }
    eval_clock_bump();
    for (size_t r = 0; r < B->nbc; r++)
        if (!nd_eval_bound(&B->sh, B->C->bc[r], &out[r])) return false;
    return true;
}

/* d(bc)/d(ya) and d(bc)/d(yb) by central differences (bc is usually linear). */
static bool bc_jac(BcEval* B, const double* ya, const double* yb, double* Ja, double* Jb) {
    size_t d = B->d, m = B->nbc;
    double* a = malloc(sizeof(double) * d); double* b = malloc(sizeof(double) * d);
    double* rp = malloc(sizeof(double) * m); double* rm = malloc(sizeof(double) * m);
    memcpy(a, ya, sizeof(double) * d); memcpy(b, yb, sizeof(double) * d);
    bool ok = true;
    for (size_t j = 0; j < 2 * d && ok; j++) {
        double* v = j < d ? &a[j] : &b[j - d];
        double sv = *v, h = 1e-6 * fmax(1.0, fabs(sv));
        *v = sv + h; ok = bc_eval(B, a, b, rp);
        *v = sv - h; ok = ok && bc_eval(B, a, b, rm);
        *v = sv;
        for (size_t r = 0; r < m && ok; r++) {
            double g = (rp[r] - rm[r]) / (2 * h);
            if (j < d) Ja[r * d + j] = g; else Jb[r * d + (j - d)] = g;
        }
    }
    free(a); free(b); free(rp); free(rm);
    return ok;
}

/* ------------------------------------------------------------------ *
 *  Linear algebra: banded (LAPACK) or dense LU                        *
 * ------------------------------------------------------------------ */
typedef struct {
    size_t N; int kl, ku; bool banded;
    double* A;      /* banded: LAPACK band (ldab = 2kl+ku+1) col-major; dense: row-major */
    int* ipiv;
    size_t* piv;
} GSys;

static void gsys_init(GSys* G, size_t N, int kl, int ku, bool banded) {
    memset(G, 0, sizeof(*G));
    G->N = N; G->kl = kl; G->ku = ku;
#ifdef USE_LAPACK
    G->banded = banded;
#else
    G->banded = false; (void)banded;
#endif
    if (G->banded) G->A = calloc((size_t)(2 * kl + ku + 1) * N, sizeof(double));
    else G->A = calloc(N * N, sizeof(double));
    G->ipiv = malloc(sizeof(int) * N);
    G->piv = malloc(sizeof(size_t) * N);
}
static void gsys_free(GSys* G) { free(G->A); free(G->ipiv); free(G->piv); }
static void gsys_zero(GSys* G) {
    size_t sz = G->banded ? (size_t)(2 * G->kl + G->ku + 1) * G->N : G->N * G->N;
    memset(G->A, 0, sizeof(double) * sz);
}
static void gsys_set(GSys* G, size_t i, size_t j, double v) {
    if (G->banded) {
        size_t ld = (size_t)(2 * G->kl + G->ku + 1);
        G->A[(size_t)(G->kl + G->ku) + i - j + j * ld] = v;
    } else G->A[i * G->N + j] = v;
}
/* factor and solve in place (b overwritten); false when singular */
static bool gsys_solve(GSys* G, double* b) {
    size_t N = G->N;
#ifdef USE_LAPACK
    if (G->banded) {
        int n = (int)N, kl = G->kl, ku = G->ku, ld = 2 * kl + ku + 1, info = 0, nrhs = 1;
        dgbtrf_(&n, &n, &kl, &ku, G->A, &ld, G->ipiv, &info);
        if (info != 0) return false;
        dgbtrs_("N", &n, &kl, &ku, &nrhs, G->A, &ld, G->ipiv, b, &n, &info MTH_FSTRLEN1);
        return info == 0;
    }
#endif
    double* A = G->A;
    double amax = 0.0;
    for (size_t i = 0; i < N * N; i++) amax = fmax(amax, fabs(A[i]));
    for (size_t c = 0; c < N; c++) {
        size_t p = c; double mv = fabs(A[c * N + c]);
        for (size_t r = c + 1; r < N; r++) if (fabs(A[r * N + c]) > mv) { mv = fabs(A[r * N + c]); p = r; }
        if (!(mv > 1e-14 * amax)) return false;
        if (p != c) {
            for (size_t j = 0; j < N; j++) { double t = A[c*N+j]; A[c*N+j] = A[p*N+j]; A[p*N+j] = t; }
            double t = b[c]; b[c] = b[p]; b[p] = t;
        }
        for (size_t r = c + 1; r < N; r++) {
            double m = A[r * N + c] / A[c * N + c];
            if (m == 0.0) continue;
            for (size_t j = c + 1; j < N; j++) A[r * N + j] -= m * A[c * N + j];
            b[r] -= m * b[c];
        }
    }
    for (size_t i = N; i-- > 0; ) {
        double s = b[i];
        for (size_t j = i + 1; j < N; j++) s -= A[i * N + j] * b[j];
        b[i] = s / A[i * N + i];
    }
    return true;
}

/* ------------------------------------------------------------------ *
 *  Collocation (solve_bvp)                                            *
 * ------------------------------------------------------------------ */
typedef struct {
    NdProblem* P; BcEval* B; size_t d;
    size_t m;                 /* intervals                                */
    double* x;                /* [m+1]                                    */
    double* Y;                /* [(m+1) d]                                */
    double* F;                /* [(m+1) d]                                */
    double* Ym; double* Fm;   /* [m d] midpoint state / slope             */
    size_t* rowbc;            /* row order of the conditions              */
    size_t  nbca;             /* conditions placed first (read y(a) only) */
    bool    separated;
    /* Conditions coupling both ends (periodic): the conditions go below the
     * collocation rows, the banded part B has the identity on y_m there, and
     * the rest, M - B = Sel V^T with V^T = [Ja, 0, ..., Jb - I], is a rank-d
     * Sherman-Morrison-Woodbury correction (d + 1 banded solves). */
    double* Vt;               /* [d x N] when !separated                  */
} Colloc;

/* residual vector R (N = (m+1) d): conditions at a, intervals, conditions at b */
static bool col_residual(Colloc* S, const double* Y, double* R) {
    size_t d = S->d, m = S->m;
    for (size_t i = 0; i <= m; i++)
        if (!nd_rhs_real(S->P, S->x[i], Y + i * d, S->F + i * d)) return false;
    double* bc = malloc(sizeof(double) * d);
    bool ok = bc_eval(S->B, Y, Y + m * d, bc);
    if (ok) {
        for (size_t q = 0; q < S->nbca; q++) R[q] = bc[S->rowbc[q]];
        size_t base = S->nbca + m * d;
        for (size_t q = S->nbca; q < d; q++) R[base + (q - S->nbca)] = bc[S->rowbc[q]];
    }
    free(bc);
    if (!ok) return false;
    for (size_t i = 0; i < m && ok; i++) {
        double h = S->x[i + 1] - S->x[i];
        const double* y0 = Y + i * d; const double* y1 = Y + (i + 1) * d;
        const double* f0 = S->F + i * d; const double* f1 = S->F + (i + 1) * d;
        double* ym = S->Ym + i * d;
        for (size_t c = 0; c < d; c++) ym[c] = 0.5 * (y0[c] + y1[c]) - 0.125 * h * (f1[c] - f0[c]);
        ok = nd_rhs_real(S->P, S->x[i] + 0.5 * h, ym, S->Fm + i * d);
        for (size_t c = 0; c < d && ok; c++)
            R[S->nbca + i * d + c] = y1[c] - y0[c] - h / 6.0 * (f0[c] + 4.0 * S->Fm[i * d + c] + f1[c]);
    }
    return ok;
}

/* the global Jacobian at Y (after col_residual at Y filled F, Ym) */
static bool col_jacobian(Colloc* S, const double* Y, GSys* G) {
    size_t d = S->d, m = S->m;
    gsys_zero(G);
    double* Ja = malloc(sizeof(double) * d * d); double* Jb = malloc(sizeof(double) * d * d);
    double* J0 = malloc(sizeof(double) * d * d); double* J1 = malloc(sizeof(double) * d * d);
    double* Jm = malloc(sizeof(double) * d * d); double* T = malloc(sizeof(double) * d * d);
    bool ok = bc_jac(S->B, Y, Y + m * d, Ja, Jb);
    if (ok && S->separated) {
        size_t base = S->nbca + m * d;
        for (size_t q = 0; q < d; q++) {
            size_t row = q < S->nbca ? q : base + (q - S->nbca);
            size_t r = S->rowbc[q];
            for (size_t j = 0; j < d; j++) {
                if (Ja[r * d + j] != 0.0) gsys_set(G, row, j, Ja[r * d + j]);
                if (Jb[r * d + j] != 0.0) gsys_set(G, row, m * d + j, Jb[r * d + j]);
            }
        }
    } else if (ok) {
        size_t N = (m + 1) * d;
        memset(S->Vt, 0, sizeof(double) * d * N);
        for (size_t q = 0; q < d; q++) {
            size_t r = S->rowbc[q];
            gsys_set(G, m * d + q, m * d + q, 1.0);
            for (size_t j = 0; j < d; j++) {
                S->Vt[q * N + j] = Ja[r * d + j];
                S->Vt[q * N + m * d + j] += Jb[r * d + j] - (j == q ? 1.0 : 0.0);
            }
        }
    }
    ok = ok && nd_jacobian_real(S->P, S->x[0], Y, J1);
    for (size_t i = 0; i < m && ok; i++) {
        double h = S->x[i + 1] - S->x[i];
        memcpy(J0, J1, sizeof(double) * d * d);
        ok = nd_jacobian_real(S->P, S->x[i + 1], Y + (i + 1) * d, J1)
          && nd_jacobian_real(S->P, S->x[i] + 0.5 * h, S->Ym + i * d, Jm);
        if (!ok) break;
        size_t row0 = S->nbca + i * d;
        /* dR/dy_i = -I - h/6 (J0 + 4 Jm (I/2 + h/8 J0)) */
        for (size_t r = 0; r < d; r++)
            for (size_t c = 0; c < d; c++) {
                double s = 0.0;
                for (size_t k = 0; k < d; k++) s += Jm[r * d + k] * ((k == c ? 0.5 : 0.0) + 0.125 * h * J0[k * d + c]);
                T[r * d + c] = (r == c ? -1.0 : 0.0) - h / 6.0 * (J0[r * d + c] + 4.0 * s);
            }
        for (size_t r = 0; r < d; r++) for (size_t c = 0; c < d; c++) gsys_set(G, row0 + r, i * d + c, T[r * d + c]);
        /* dR/dy_{i+1} = I - h/6 (J1 + 4 Jm (I/2 - h/8 J1)) */
        for (size_t r = 0; r < d; r++)
            for (size_t c = 0; c < d; c++) {
                double s = 0.0;
                for (size_t k = 0; k < d; k++) s += Jm[r * d + k] * ((k == c ? 0.5 : 0.0) - 0.125 * h * J1[k * d + c]);
                T[r * d + c] = (r == c ? 1.0 : 0.0) - h / 6.0 * (J1[r * d + c] + 4.0 * s);
            }
        for (size_t r = 0; r < d; r++) for (size_t c = 0; c < d; c++) gsys_set(G, row0 + r, (i + 1) * d + c, T[r * d + c]);
    }
    free(Ja); free(Jb); free(J0); free(J1); free(Jm); free(T);
    return ok;
}

static double vnorm(size_t n, const double* v) {
    double s = 0.0;
    for (size_t i = 0; i < n; i++) s += v[i] * v[i];
    return sqrt(s);
}

/* Solve the Newton system: banded directly, or with the Woodbury correction
 * for conditions that couple the two ends. */
static bool col_solve(Colloc* S, GSys* G, double* b) {
    if (S->separated) return gsys_solve(G, b);
#ifdef USE_LAPACK
    if (G->banded) {
        size_t d = S->d, N = G->N;
        int n = (int)N, kl = G->kl, ku = G->ku, ld = 2 * kl + ku + 1, info = 0;
        dgbtrf_(&n, &n, &kl, &ku, G->A, &ld, G->ipiv, &info);
        if (info != 0) return false;
        /* W = B^{-1} Sel (d columns), z = B^{-1} b */
        double* W = calloc(N * d, sizeof(double));
        for (size_t q = 0; q < d; q++) W[q * N + (N - d + q)] = 1.0;
        int nrhs = (int)d, one = 1;
        dgbtrs_("N", &n, &kl, &ku, &nrhs, G->A, &ld, G->ipiv, W, &n, &info MTH_FSTRLEN1);
        if (info == 0) dgbtrs_("N", &n, &kl, &ku, &one, G->A, &ld, G->ipiv, b, &n, &info MTH_FSTRLEN1);
        bool ok = info == 0;
        if (ok) {
            /* (I + V^T W) c = V^T z ; x = z - W c */
            GSys K; gsys_init(&K, d, 0, 0, false);
            double* c = malloc(sizeof(double) * d);
            for (size_t p = 0; p < d; p++) {
                double s = 0.0;
                for (size_t i = 0; i < N; i++) s += S->Vt[p * N + i] * b[i];
                c[p] = s;
                for (size_t q = 0; q < d; q++) {
                    double t = (p == q) ? 1.0 : 0.0;
                    for (size_t i = 0; i < N; i++) t += S->Vt[p * N + i] * W[q * N + i];
                    K.A[p * d + q] = t;
                }
            }
            ok = gsys_solve(&K, c);
            if (ok) for (size_t i = 0; i < N; i++) {
                double s = 0.0;
                for (size_t q = 0; q < d; q++) s += W[q * N + i] * c[q];
                b[i] -= s;
            }
            free(c); gsys_free(&K);
        }
        free(W);
        return ok;
    }
#endif
    return false;   /* without LAPACK nd_bvp_collocation declines coupled ends */
}

/* damped Newton on the global system; 0 converged, 1 stalled, 2 failed */
static int col_newton(Colloc* S, double tol) {
    size_t d = S->d, m = S->m, N = (m + 1) * d;
    /* band of the ordered system */
    int kl = (int)(S->nbca + d), ku = (int)(2 * d);
    GSys G; gsys_init(&G, N, kl, ku, true);
    if (!S->separated) S->Vt = realloc(S->Vt, sizeof(double) * d * N);
    double* R = malloc(sizeof(double) * N); double* dY = malloc(sizeof(double) * N);
    double* Yt = malloc(sizeof(double) * N); double* Rt = malloc(sizeof(double) * N);
    int rc = 1;
    if (!col_residual(S, S->Y, R)) { rc = 2; goto done; }
    double nr = vnorm(N, R);
    for (int it = 0; it < 12; it++) {
        if (!col_jacobian(S, S->Y, &G)) { rc = 2; break; }
        for (size_t i = 0; i < N; i++) dY[i] = -R[i];
        if (!col_solve(S, &G, dY)) { rc = 2; break; }
        /* col_jacobian overwrote F/Ym at intermediate points: refresh at Y */
        double lam = 1.0; bool acc = false;
        for (int ls = 0; ls < 8; ls++) {
            for (size_t i = 0; i < N; i++) Yt[i] = S->Y[i] + lam * dY[i];
            if (col_residual(S, Yt, Rt)) {
                double nt = vnorm(N, Rt);
                if (nt <= (1.0 - 0.2 * lam) * nr || nt <= 1e-14 * (1.0 + vnorm(N, Yt))) {
                    memcpy(S->Y, Yt, sizeof(double) * N); memcpy(R, Rt, sizeof(double) * N);
                    nr = nt; acc = true; break;
                }
            }
            lam *= 0.5;
        }
        double ymax = 1.0, smax = 0.0;
        for (size_t i = 0; i < N; i++) { ymax = fmax(ymax, fabs(S->Y[i])); smax = fmax(smax, fabs(lam * dY[i])); }
        if (!acc) { rc = (smax <= 1e-6 * ymax) ? 0 : 1; break; }
        if (smax <= 1e-3 * tol * ymax || nr <= 1e-13 * ymax) { rc = 0; break; }
    }
    if (rc != 2) col_residual(S, S->Y, R);   /* leave F, Ym at the solution */
done:
    gsys_free(&G); free(R); free(dY); free(Yt); free(Rt);
    return rc;
}

/* RMS of the relative residual S' - f(x, S) on interval i (5-point Lobatto) */
static bool col_rms(Colloc* S, size_t i, double* rms, double* yq, double* fq) {
    size_t d = S->d;
    double h = S->x[i + 1] - S->x[i];
    const double* y0 = S->Y + i * d; const double* y1 = S->Y + (i + 1) * d;
    const double* f0 = S->F + i * d; const double* f1 = S->F + (i + 1) * d;
    static const double th[3] = { 0.5 - 0.5 * 0.65465367070797714379829245624685835557, 0.5,
                                  0.5 + 0.5 * 0.65465367070797714379829245624685835557 };
    static const double wq[3] = { 49.0 / 90.0, 32.0 / 45.0, 49.0 / 90.0 };
    double acc = 0.0;
    for (int q = 0; q < 3; q++) {
        double t = th[q];
        double h00 = (1 + 2 * t) * (1 - t) * (1 - t), h10 = t * (1 - t) * (1 - t);
        double h01 = t * t * (3 - 2 * t), h11 = t * t * (t - 1);
        double d00 = 6 * t * t - 6 * t, d10 = 3 * t * t - 4 * t + 1;
        double d01 = -6 * t * t + 6 * t, d11 = 3 * t * t - 2 * t;
        for (size_t c = 0; c < d; c++) yq[c] = h00 * y0[c] + h10 * h * f0[c] + h01 * y1[c] + h11 * h * f1[c];
        if (!nd_rhs_real(S->P, S->x[i] + t * h, yq, fq)) return false;
        double ss = 0.0;
        for (size_t c = 0; c < d; c++) {
            double sp = (d00 * y0[c] + d01 * y1[c]) / h + d10 * f0[c] + d11 * f1[c];
            double r = (sp - fq[c]) / (1.0 + fabs(fq[c]));
            ss += r * r;
        }
        acc += wq[q] * ss;
    }
    *rms = sqrt(0.5 * acc);
    return true;
}

int nd_bvp_collocation(NdProblem* P, const NdOpts* o, const NdBvpConds* C,
                       NdSolution* sol, const char* head) {
    size_t d = P->d;
    if (C->nbc != d) {
        mth_message(head, "bvdim", "the number of boundary conditions does not match the order of the system");
        return 2;
    }
    BcEval B; bc_init(&B, C, d);
    NdTol tol = nd_resolve_tol(o);
    double rtol = fmax(tol.rtol, 1e-13);
    Colloc S; memset(&S, 0, sizeof(S));
    S.P = P; S.B = &B; S.d = d;
    /* order the conditions: those reading only y(a) first, only y(b) last */
    S.rowbc = malloc(sizeof(size_t) * d);
    S.separated = true;
    size_t q = 0;
    for (size_t r = 0; r < d; r++) if (!B.uses_b[r]) S.rowbc[q++] = r;
    S.nbca = q;
    for (size_t r = 0; r < d; r++) if (B.uses_b[r]) { S.rowbc[q++] = r; if (B.uses_a[r]) S.separated = false; }
    if (!S.separated) { for (size_t r = 0; r < d; r++) S.rowbc[r] = r; S.nbca = 0; }
#ifndef USE_LAPACK
    if (!S.separated) {
        mth_message(head, "bvfail", "Collocation with conditions coupling both ends needs LAPACK; use \"Shooting\".");
        free(S.rowbc); bc_free(&B); return 2;
    }
#endif
#ifdef USE_LAPACK
    size_t max_nodes = 20000;
#else
    size_t max_nodes = 400;   /* dense LU only */
#endif
    /* initial mesh: 16 intervals, the zero guess */
    S.m = 16;
    S.x = malloc(sizeof(double) * (S.m + 1));
    for (size_t i = 0; i <= S.m; i++) S.x[i] = C->a + (C->b - C->a) * (double)i / (double)S.m;
    S.Y = calloc((S.m + 1) * d, sizeof(double));
    S.F = calloc((S.m + 1) * d, sizeof(double));
    S.Ym = calloc(S.m * d, sizeof(double));
    S.Fm = calloc(S.m * d, sizeof(double));
    double* yq = malloc(sizeof(double) * d); double* fq = malloc(sizeof(double) * d);
    int status = 2;
    for (int round = 0; round < 40; round++) {
        int nr = col_newton(&S, rtol);
        if (eval_unwind_pending()) { status = 2; break; }
        if (nr == 2) { status = 2; break; }
        /* residual control */
        double* rms = malloc(sizeof(double) * S.m);
        bool okr = true; double worst = 0.0;
        for (size_t i = 0; i < S.m && okr; i++) { okr = col_rms(&S, i, &rms[i], yq, fq); worst = fmax(worst, rms[i]); }
        if (!okr) { free(rms); status = 2; break; }
        if (worst <= rtol && nr == 0) { free(rms); status = 0; break; }
        /* insert nodes: one where rms < 100 tol, two above */
        size_t add = 0;
        for (size_t i = 0; i < S.m; i++) if (rms[i] > rtol) add += rms[i] < 100 * rtol ? 1 : 2;
        if (add == 0 || S.m + add + 1 > max_nodes) { free(rms); status = (worst <= 100 * rtol) ? 1 : (nr == 0 ? 1 : 2); break; }
        size_t m2 = S.m + add;
        double* x2 = malloc(sizeof(double) * (m2 + 1));
        double* Y2 = malloc(sizeof(double) * (m2 + 1) * d);
        size_t w = 0;
        for (size_t i = 0; i < S.m; i++) {
            x2[w] = S.x[i]; memcpy(Y2 + w * d, S.Y + i * d, sizeof(double) * d); w++;
            int k = rms[i] > rtol ? (rms[i] < 100 * rtol ? 1 : 2) : 0;
            double h = S.x[i + 1] - S.x[i];
            for (int j = 1; j <= k; j++) {
                double t = (double)j / (double)(k + 1);
                double h00 = (1 + 2 * t) * (1 - t) * (1 - t), h10 = t * (1 - t) * (1 - t);
                double h01 = t * t * (3 - 2 * t), h11 = t * t * (t - 1);
                x2[w] = S.x[i] + t * h;
                for (size_t c = 0; c < d; c++)
                    Y2[w * d + c] = h00 * S.Y[i * d + c] + h10 * h * S.F[i * d + c]
                                  + h01 * S.Y[(i + 1) * d + c] + h11 * h * S.F[(i + 1) * d + c];
                w++;
            }
        }
        x2[w] = S.x[S.m]; memcpy(Y2 + w * d, S.Y + S.m * d, sizeof(double) * d);
        free(rms);
        free(S.x); free(S.Y); free(S.F); free(S.Ym); free(S.Fm);
        S.x = x2; S.Y = Y2; S.m = m2;
        S.F = calloc((S.m + 1) * d, sizeof(double));
        S.Ym = calloc(S.m * d, sizeof(double));
        S.Fm = calloc(S.m * d, sizeof(double));
    }
    if (status != 2) {
        for (size_t i = 0; i <= S.m; i++) nd_solution_push(sol, S.x[i], S.Y + i * d, S.F + i * d);
        if (status == 1)
            mth_message(head, "berr", "The collocation residual did not reach the precision goal "
                        "within %zu mesh points; the returned solution may be inaccurate.", max_nodes);
    } else if (!eval_unwind_pending())
        mth_message(head, "bvfail", "The collocation method for the boundary-value problem failed "
                    "(a singular Jacobian or a residual that did not evaluate to a number).");
    free(S.x); free(S.Y); free(S.F); free(S.Ym); free(S.Fm); free(S.rowbc); free(S.Vt);
    free(yq); free(fq);
    bc_free(&B);
    return status;
}

/* ------------------------------------------------------------------ *
 *  Chasing (transfer of conditions)                                    *
 * ------------------------------------------------------------------ */
typedef struct {
    NdProblem* P; size_t d, k;
    double* A; double* g;         /* [d d], [d] at the current x       */
    double* Y0; double* Fx;       /* scratch                           */
    double* M; double* Sm;        /* [k d], [k k]                      */
} Transfer;

/* A(x) and g(x) of the linear right-hand side, exactly: g = f(x, 0),
 * A e_j = f(x, e_j) - g */
static bool tr_coeffs(Transfer* T, double x) {
    size_t d = T->d;
    memset(T->Y0, 0, sizeof(double) * d);
    if (!nd_rhs_real(T->P, x, T->Y0, T->g)) return false;
    for (size_t j = 0; j < d; j++) {
        T->Y0[j] = 1.0;
        bool ok = nd_rhs_real(T->P, x, T->Y0, T->Fx);
        T->Y0[j] = 0.0;
        if (!ok) return false;
        for (size_t i = 0; i < d; i++) T->A[i * d + j] = T->Fx[i] - T->g[i];
    }
    return true;
}

/* Z = [U (k x d) row-major, v (k)]:  U' = -U A + S U,  v' = U g + S v,
 * S = U A U^T (keeps the rows orthonormal) */
static bool tr_rhs(Transfer* T, double x, const double* Z, double* dZ) {
    size_t d = T->d, k = T->k;
    if (!tr_coeffs(T, x)) return false;
    const double* U = Z; const double* v = Z + k * d;
    for (size_t r = 0; r < k; r++)
        for (size_t c = 0; c < d; c++) {
            double s = 0.0;
            for (size_t q = 0; q < d; q++) s += U[r * d + q] * T->A[q * d + c];
            T->M[r * d + c] = s;
        }
    for (size_t r = 0; r < k; r++)
        for (size_t c = 0; c < k; c++) {
            double s = 0.0;
            for (size_t q = 0; q < d; q++) s += T->M[r * d + q] * U[c * d + q];
            T->Sm[r * k + c] = s;
        }
    for (size_t r = 0; r < k; r++) {
        for (size_t c = 0; c < d; c++) {
            double s = -T->M[r * d + c];
            for (size_t q = 0; q < k; q++) s += T->Sm[r * k + q] * U[q * d + c];
            dZ[r * d + c] = s;
        }
        double s = 0.0;
        for (size_t q = 0; q < d; q++) s += U[r * d + q] * T->g[q];
        for (size_t q = 0; q < k; q++) s += T->Sm[r * k + q] * v[q];
        dZ[k * d + r] = s;
    }
    return true;
}

/* Gram-Schmidt on the rows of [U | v] (U k x d), in place */
static void tr_orthonormalize(size_t k, size_t d, double* U, double* v) {
    for (size_t r = 0; r < k; r++) {
        for (size_t q = 0; q < r; q++) {
            double s = 0.0;
            for (size_t c = 0; c < d; c++) s += U[r * d + c] * U[q * d + c];
            for (size_t c = 0; c < d; c++) U[r * d + c] -= s * U[q * d + c];
            v[r] -= s * v[q];
        }
        double nrm = 0.0;
        for (size_t c = 0; c < d; c++) nrm += U[r * d + c] * U[r * d + c];
        nrm = sqrt(nrm);
        if (nrm > 0.0) { for (size_t c = 0; c < d; c++) U[r * d + c] /= nrm; v[r] /= nrm; }
    }
}

/* Dormand-Prince 5(4), adaptive, from x0 to x1; records every node (x, Z)
 * into xs/Zs (growing arrays).  `stops` (sorted in the direction of
 * integration) are landed on exactly. */
static bool tr_integrate(Transfer* T, double x0, const double* Z0, double x1, double rtol,
                         const double* stops, size_t nstops,
                         double** xs, double** Zs, size_t* nn) {
    static const double c2 = 1.0/5, c3 = 3.0/10, c4 = 4.0/5, c5 = 8.0/9;
    static const double a21 = 1.0/5;
    static const double a31 = 3.0/40, a32 = 9.0/40;
    static const double a41 = 44.0/45, a42 = -56.0/15, a43 = 32.0/9;
    static const double a51 = 19372.0/6561, a52 = -25360.0/2187, a53 = 64448.0/6561, a54 = -212.0/729;
    static const double a61 = 9017.0/3168, a62 = -355.0/33, a63 = 46732.0/5247, a64 = 49.0/176, a65 = -5103.0/18656;
    static const double b1 = 35.0/384, b3 = 500.0/1113, b4 = 125.0/192, b5 = -2187.0/6784, b6 = 11.0/84;
    static const double e1 = 71.0/57600, e3 = -71.0/16695, e4 = 71.0/1920, e5 = -17253.0/339200, e6 = 22.0/525, e7 = -1.0/40;
    size_t n = T->k * (T->d + 1);
    double* K = malloc(sizeof(double) * 7 * n);
    double* Z = malloc(sizeof(double) * n); double* Zt = malloc(sizeof(double) * n);
    double* Zn = malloc(sizeof(double) * n);
    memcpy(Z, Z0, sizeof(double) * n);
    double dir = x1 > x0 ? 1.0 : -1.0, span = fabs(x1 - x0);
    double x = x0, h = dir * 1e-3 * span;
    size_t cap = 256; *nn = 0;
    *xs = malloc(sizeof(double) * cap); *Zs = malloc(sizeof(double) * cap * n);
    (*xs)[0] = x; memcpy(*Zs, Z, sizeof(double) * n); *nn = 1;
    size_t si = 0;
    bool ok = tr_rhs(T, x, Z, K);
    int64_t steps = 0;
    while (ok && (x1 - x) * dir > 1e-14 * (fabs(x) + span)) {
        if (++steps > 2000000) { ok = false; break; }
        while (si < nstops && (stops[si] - x) * dir <= 1e-14 * (fabs(x) + span)) si++;
        if ((x + h - x1) * dir > 0) h = x1 - x;
        if (si < nstops && (x + h - stops[si]) * dir > 0) h = stops[si] - x;
        double* k1 = K; double* k2 = K + n; double* k3 = K + 2*n; double* k4 = K + 3*n;
        double* k5 = K + 4*n; double* k6 = K + 5*n; double* k7 = K + 6*n;
        for (size_t i = 0; i < n; i++) Zt[i] = Z[i] + h * a21 * k1[i];
        ok = tr_rhs(T, x + c2 * h, Zt, k2);
        for (size_t i = 0; ok && i < n; i++) Zt[i] = Z[i] + h * (a31 * k1[i] + a32 * k2[i]);
        ok = ok && tr_rhs(T, x + c3 * h, Zt, k3);
        for (size_t i = 0; ok && i < n; i++) Zt[i] = Z[i] + h * (a41 * k1[i] + a42 * k2[i] + a43 * k3[i]);
        ok = ok && tr_rhs(T, x + c4 * h, Zt, k4);
        for (size_t i = 0; ok && i < n; i++) Zt[i] = Z[i] + h * (a51 * k1[i] + a52 * k2[i] + a53 * k3[i] + a54 * k4[i]);
        ok = ok && tr_rhs(T, x + c5 * h, Zt, k5);
        for (size_t i = 0; ok && i < n; i++) Zt[i] = Z[i] + h * (a61 * k1[i] + a62 * k2[i] + a63 * k3[i] + a64 * k4[i] + a65 * k5[i]);
        ok = ok && tr_rhs(T, x + h, Zt, k6);
        for (size_t i = 0; ok && i < n; i++) Zn[i] = Z[i] + h * (b1 * k1[i] + b3 * k3[i] + b4 * k4[i] + b5 * k5[i] + b6 * k6[i]);
        ok = ok && tr_rhs(T, x + h, Zn, k7);
        if (!ok) break;
        double err = 0.0;
        for (size_t i = 0; i < n; i++) {
            double e = h * (e1 * k1[i] + e3 * k3[i] + e4 * k4[i] + e5 * k5[i] + e6 * k6[i] + e7 * k7[i]);
            double sc = rtol + rtol * fmax(fabs(Z[i]), fabs(Zn[i]));
            err += (e / sc) * (e / sc);
        }
        err = sqrt(err / (double)n);
        if (err <= 1.0) {
            x += h;
            memcpy(Z, Zn, sizeof(double) * n);
            memcpy(k1, k7, sizeof(double) * n);
            if (*nn == cap) { cap *= 2; *xs = realloc(*xs, sizeof(double) * cap); *Zs = realloc(*Zs, sizeof(double) * cap * n); }
            (*xs)[*nn] = x; memcpy(*Zs + *nn * n, Z, sizeof(double) * n); (*nn)++;
        }
        double fac = err > 0 ? 0.9 * pow(err, -0.2) : 5.0;
        h *= fmin(5.0, fmax(0.2, fac));
        if (fabs(h) < 1e-14 * (fabs(x) + span)) { ok = false; break; }
    }
    free(K); free(Z); free(Zt); free(Zn);
    return ok;
}

int nd_bvp_chasing(NdProblem* P, const NdOpts* o, const NdBvpConds* C,
                   NdSolution* sol, const char* head) {
    size_t d = P->d;
    if (C->nbc != d) {
        mth_message(head, "bvdim", "the number of boundary conditions does not match the order of the system");
        return 2;
    }
    /* linear right-hand side? (every D[f_i, y_j] free of the state) */
    for (size_t i = 0; i < d; i++)
        for (size_t j = 0; j < d; j++) {
            Expr* dv = eval_and_free(nd_call2(SYM_D, expr_copy(P->f[i]), expr_copy(P->ysym[j])));
            bool lin = true;
            for (size_t q = 0; q < d && lin; q++) {
                Expr* fq = eval_and_free(nd_call2(SYM_FreeQ, expr_copy(dv), expr_copy(P->ysym[q])));
                lin = fq && fq->type == EXPR_SYMBOL && fq->data.symbol.name == SYM_True;
                expr_free(fq);
            }
            expr_free(dv);
            if (!lin) {
                mth_message(head, "bvlin", "The differential equation(s) are not linear in the "
                            "dependent variables; Method -> Chasing requires linearity. Use "
                            "\"Shooting\" or \"Collocation\".");
                return 2;
            }
        }
    BcEval B; bc_init(&B, C, d);
    int status = 2;
    double* Ja = malloc(sizeof(double) * d * d); double* Jb = malloc(sizeof(double) * d * d);
    double* r0 = malloc(sizeof(double) * d);
    double* zero = calloc(d, sizeof(double));
    size_t ka = 0, kb = 0;
    bool sep = true;
    for (size_t r = 0; r < d; r++) {
        if (B.uses_a[r] && B.uses_b[r]) sep = false;
        if (B.uses_b[r]) kb++; else ka++;
    }
    Transfer Ta, Tb; memset(&Ta, 0, sizeof(Ta)); memset(&Tb, 0, sizeof(Tb));
    double *xa = NULL, *Za = NULL, *xb = NULL, *Zb = NULL; size_t na = 0, nb = 0;
    if (!sep || ka == 0 || kb == 0) {
        mth_message(head, "chsep", "The Chasing method needs separated boundary conditions at both "
                    "ends; use \"Shooting\" or \"Collocation\".");
        goto done;
    }
    if (!bc_jac(&B, zero, zero, Ja, Jb) || !bc_eval(&B, zero, zero, r0)) goto done;
    NdTol tol = nd_resolve_tol(o);
    double rtol = fmax(fmin(tol.rtol, tol.atol > 0 ? fmax(tol.atol, tol.rtol) : tol.rtol), 1e-13) * 0.1;
    for (int side = 0; side < 2; side++) {
        Transfer* T = side ? &Tb : &Ta;
        size_t k = side ? kb : ka;
        T->P = P; T->d = d; T->k = k;
        T->A = malloc(sizeof(double) * d * d); T->g = malloc(sizeof(double) * d);
        T->Y0 = malloc(sizeof(double) * d); T->Fx = malloc(sizeof(double) * d);
        T->M = malloc(sizeof(double) * k * d); T->Sm = malloc(sizeof(double) * k * k);
    }
    {
        /* conditions alpha y(a) = -r0 (rows reading y(a)), gamma y(b) = -r0 */
        size_t n1 = ka * (d + 1), n2 = kb * (d + 1);
        double* Z1 = malloc(sizeof(double) * n1); double* Z2 = malloc(sizeof(double) * n2);
        size_t ia = 0, ib = 0;
        for (size_t r = 0; r < d; r++) {
            if (B.uses_b[r]) { for (size_t c = 0; c < d; c++) Z2[ib * d + c] = Jb[r * d + c]; Z2[kb * d + ib] = -r0[r]; ib++; }
            else { for (size_t c = 0; c < d; c++) Z1[ia * d + c] = Ja[r * d + c]; Z1[ka * d + ia] = -r0[r]; ia++; }
        }
        tr_orthonormalize(ka, d, Z1, Z1 + ka * d);
        tr_orthonormalize(kb, d, Z2, Z2 + kb * d);
        bool ok = tr_integrate(&Ta, C->a, Z1, C->b, rtol, NULL, 0, &xa, &Za, &na);
        /* the backward sweep lands on every node of the forward one */
        double* stops = NULL;
        if (ok) {
            stops = malloc(sizeof(double) * na);
            for (size_t i = 0; i < na; i++) stops[i] = xa[na - 1 - i];
            ok = tr_integrate(&Tb, C->b, Z2, C->a, rtol, stops, na, &xb, &Zb, &nb);
        }
        free(stops); free(Z1); free(Z2);
        if (!ok) {
            mth_message(head, "bvfail", "The transfer of the boundary conditions failed.");
            goto done;
        }
        /* at every forward node: [U_a; U_b] y = [v_a; v_b] */
        double* M = malloc(sizeof(double) * d * d); double* rhs = malloc(sizeof(double) * d);
        double* fy = malloc(sizeof(double) * d);
        size_t jb = nb;   /* walk the backward nodes from the a end */
        bool okn = true;
        for (size_t i = 0; i < na && okn; i++) {
            double x = xa[i];
            const double* Zr = NULL;
            while (jb > 0) {
                double xb_ = xb[jb - 1];
                if (fabs(xb_ - x) <= 1e-12 * (fabs(x) + fabs(C->b - C->a))) { Zr = Zb + (jb - 1) * n2; break; }
                if ((xb_ - x) * (C->b - C->a) > 0) break;
                jb--;
            }
            if (!Zr) { okn = false; break; }
            const double* Zl = Za + i * n1;
            for (size_t r = 0; r < ka; r++) { memcpy(M + r * d, Zl + r * d, sizeof(double) * d); rhs[r] = Zl[ka * d + r]; }
            for (size_t r = 0; r < kb; r++) { memcpy(M + (ka + r) * d, Zr + r * d, sizeof(double) * d); rhs[ka + r] = Zr[kb * d + r]; }
            GSys G; gsys_init(&G, d, 0, 0, false);
            memcpy(G.A, M, sizeof(double) * d * d);
            okn = gsys_solve(&G, rhs);
            gsys_free(&G);
            if (okn) okn = nd_rhs_real(P, x, rhs, fy);
            if (okn) nd_solution_push(sol, x, rhs, fy);
        }
        free(M); free(rhs); free(fy);
        if (!okn) { mth_message(head, "bvfail", "The transferred boundary conditions are singular."); goto done; }
        status = 0;
    }
done:
    for (int side = 0; side < 2; side++) {
        Transfer* T = side ? &Tb : &Ta;
        free(T->A); free(T->g); free(T->Y0); free(T->Fx); free(T->M); free(T->Sm);
    }
    free(xa); free(Za); free(xb); free(Zb);
    free(Ja); free(Jb); free(r0); free(zero);
    bc_free(&B);
    return status;
}
