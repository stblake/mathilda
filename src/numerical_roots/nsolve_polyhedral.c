/*
 * nsolve_polyhedral.c -- polyhedral (BKK) homotopy continuation for square
 * polynomial systems.
 *
 * Bernstein's theorem bounds the number of isolated solutions in the torus
 * (C*)^n of f_1 = ... = f_n = 0 by the mixed volume MV(P_1, ..., P_n) of the
 * Newton polytopes, with equality for generic coefficients.  For sparse or
 * structured systems (eco-n, cyclic-n) MV is far below the Bezout number,
 * and the polyhedral homotopy of Huber and Sturmfels tracks exactly MV paths.
 * The engine has four parts.
 *
 * 1. The root-count bound.  Counting in (C*)^n is enough when no solution
 *    has a zero coordinate: either every f_i has a constant term (then, by Li
 *    and Wang, MV bounds the solutions in C^n as well), or for each variable
 *    x_k some f_i becomes a nonzero constant at x_k = 0.  Otherwise the
 *    origin is added to every support lacking it (the Li-Wang shift: the
 *    target coefficient of the added monomial is 0), and MV of the augmented
 *    supports bounds the isolated solutions in C^n.
 *
 * 2. Mixed cells.  Each support gets an independent random integer lifting
 *    w.  A fine mixed cell is a choice of one edge {p_i, q_i} per support
 *    with a common inner normal (alpha, 1) of the lifted points: <a, alpha> +
 *    w(a) is minimal over support i exactly at p_i and q_i.  MV is the sum of
 *    |det(q_i - p_i)| over the cells.  The cells are enumerated depth first,
 *    one support per level, over the lower edges of each lifted support; a
 *    subtree is pruned when the inequality system of the chosen edges is
 *    infeasible.  Feasibility is decided by a small phase-1 simplex in double
 *    on the Farkas system, and a prune is taken only when the Farkas vector
 *    of its final basis is re-solved and checked EXACTLY in integer
 *    arithmetic (Bareiss, GMP): a floating-point verdict can therefore never
 *    drop a cell, it can only fail to prune.  A leaf (n edges) is decided
 *    exactly: alpha solves an integer linear system and every other lifted
 *    point must lie strictly above.  A point exactly on the cell's face means
 *    the lifting was not generic (a probability-zero event for continuous
 *    lifts, small but real for integer ones): the lifting is discarded and
 *    drawn again.
 *
 * 3. Start systems and tracking.  On a cell the lifted homotopy
 *        H(x, t) = sum_a c_a x^a t^{w(a)}
 *    (random complex c_a of modulus 1, a generic system G at t = 1) becomes,
 *    after x = y t^alpha and division of f_i by t^{beta_i}, a homotopy whose
 *    t = 0 member is the binomial system c_p y^{p_i} + c_q y^{q_i} = 0, i.e.
 *    y^D = b with D the integer matrix of the edges.  It is solved exactly by
 *    a column Hermite normal form D V = L (V unimodular, L lower triangular):
 *    with y = z^V the system is triangular, z_i^{L_ii} = b_i / prod_{j<i}
 *    z_j^{L_ij}, which gives |det D| solutions, computed in logarithms.  The
 *    path is tracked in s = log t (from a start s0 where the non-cell terms
 *    are below 1e-12 to s = 0), which spreads the activation of terms with
 *    very different exponents evenly; the exponents are the cell's exact
 *    slacks.  Stage 2 then tracks the MV roots of G to the target F along the
 *    gamma-trick coefficient homotopy (1 - s) gamma G + s F, s from 0 to 1.
 *    Both stages use an RK4 predictor, a Newton corrector and an adaptive
 *    step; endpoints are polished by Newton on F and verified by their
 *    relative residual.
 *
 * 4. Completeness.  By coefficient-parameter continuation the stage-2
 *    endpoints include every isolated solution of F in the counted domain,
 *    each as often as its multiplicity.  So when the endpoints are MV
 *    pairwise distinct verified solutions, they are all of them (a multiple
 *    solution would make the count exceed the bound).  Endpoints that
 *    collide are tracked again with tighter tolerances, both members of the
 *    collision (either may be the one that jumped), as long as a round adds
 *    distinct solutions.  Anything short -- a path that diverged or failed,
 *    a cluster that stays (a multiple root, a positive-dimensional set), or
 *    MV = 0 -- is NOT accepted: a numerical verdict that a path diverges is
 *    no proof, and the certified Groebner engine decides instead (the caller
 *    falls back).  A path that diverges stops the run at once, since no
 *    retrack can make up for it.
 *
 * Everything is double precision except the exact decisions of part 2 and
 * the normal form of part 3 (GMP); the caller refines the roots to the
 * WorkingPrecision.  Long loops (enumeration, tracking) poll
 * tc_deadline_passed (TimeConstrained, MemoryConstrained, interrupts) and
 * unwind cleanly; the caller holds AbortProtect.  Nothing is capped by size.
 */

#include "nsolve_polyhedral.h"

#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <limits.h>
#include <math.h>
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#include <gmp.h>

#include "core.h"             /* tc_deadline_passed */
#include "checked_int.h"      /* ci_mul_i64 / ci_sub_i64: the int64 Bareiss fast path */
#include "mtime.h"            /* mth_mono_seconds   */

static NsphStats g_stats = { -1, 0, 0, 0, 0, 0, 0, NSPH_NONE, 0.0, 0.0 };

void nsph_last_stats(NsphStats* out) { *out = g_stats; }

/* ================================================================== *
 *  Random stream (the caller's 64-bit LCG state)
 * ================================================================== */

static uint64_t ph_next(uint64_t* st) {
    *st = *st * UINT64_C(6364136223846793005) + UINT64_C(1442695040888963407);
    return *st >> 11;                          /* 53 random bits */
}
static double ph_unif(uint64_t* st) { return (double)ph_next(st) * 0x1p-53; }

/* ================================================================== *
 *  The system: supports, coefficients, lifting
 * ================================================================== */

/* Point j of the concatenated supports belongs to equation i when
 * off[i] <= j < off[i+1].  cf: target coefficient (each equation scaled to
 * max |c| = 1; 0 for a point added by the Li-Wang shift); cg: the random
 * start coefficient (modulus 1).  fs/fv/fe: the factors x_v^e of point j,
 * for products and gradients that stay exact at a zero coordinate. */
typedef struct {
    int n, np, W;
    int* off;
    int* ex;
    double *cfr, *cfi, *cgr, *cgi;
    int64_t* w;
    int *fs, *fv, *fe;
} PhSys;

static void phs_free(PhSys* S) {
    free(S->off); free(S->ex); free(S->cfr); free(S->cfi); free(S->cgr); free(S->cgi);
    free(S->w); free(S->fs); free(S->fv); free(S->fe);
    memset(S, 0, sizeof *S);
}

static bool term_is_const(const int* e, int n) {
    for (int k = 0; k < n; k++) if (e[k]) return false;
    return true;
}

/* Does the bound need the Li-Wang shift?  Not when every polynomial has a
 * constant term, nor when no solution can have a zero coordinate: for each
 * x_k some f_i is a nonzero constant at x_k = 0 (every non-constant term
 * contains x_k). */
static bool ph_need_shift(GBPoly* const* F, int n) {
    bool all_const = true;
    for (int i = 0; i < n && all_const; i++) {
        bool c = false;
        for (size_t t = 0; t < F[i]->n_terms && !c; t++)
            if (term_is_const(F[i]->exps + t * (size_t)n, n)) c = true;
        if (!c) all_const = false;
    }
    if (all_const) return false;
    for (int k = 0; k < n; k++) {
        bool excluded = false;
        for (int i = 0; i < n && !excluded; i++) {
            bool has_c = false, all_k = true;
            for (size_t t = 0; t < F[i]->n_terms; t++) {
                const int* e = F[i]->exps + t * (size_t)n;
                if (term_is_const(e, n)) has_c = true;
                else if (!e[k]) all_k = false;
            }
            if (has_c && all_k) excluded = true;
        }
        if (!excluded) return true;
    }
    return false;
}

/* Build the supports of F (augmented when `shift`), with coefficients when
 * `coefs` (else only exponents).  false on a non-finite coefficient. */
static bool phs_build(GBPoly* const* F, int n, bool shift, bool coefs, uint64_t* st,
                      PhSys* S) {
    memset(S, 0, sizeof *S);
    S->n = n;
    int np = 0;
    for (int i = 0; i < n; i++) np += (int)F[i]->n_terms + (shift ? 1 : 0);
    S->off = (int*)malloc(sizeof(int) * (size_t)(n + 1));
    S->ex = (int*)malloc(sizeof(int) * (size_t)(np ? np : 1) * (size_t)n);
    S->cfr = (double*)calloc((size_t)(np ? np : 1), sizeof(double));
    S->cfi = (double*)calloc((size_t)(np ? np : 1), sizeof(double));
    S->cgr = (double*)calloc((size_t)(np ? np : 1), sizeof(double));
    S->cgi = (double*)calloc((size_t)(np ? np : 1), sizeof(double));
    S->w = (int64_t*)calloc((size_t)(np ? np : 1), sizeof(int64_t));
    int j = 0, maxe = 1;
    for (int i = 0; i < n; i++) {
        S->off[i] = j;
        double big = 0.0;
        bool has_c = false;
        for (size_t t = 0; t < F[i]->n_terms; t++) {
            const int* e = F[i]->exps + t * (size_t)n;
            if (term_is_const(e, n)) has_c = true;
            memcpy(S->ex + (size_t)j * n, e, sizeof(int) * (size_t)n);
            for (int k = 0; k < n; k++) if (e[k] > maxe) maxe = e[k];
            if (coefs) {
                double c = mpq_get_d(F[i]->coefs[t]);
                if (!isfinite(c)) { S->np = j; phs_free(S); return false; }
                S->cfr[j] = c;
                if (fabs(c) > big) big = fabs(c);
            }
            j++;
        }
        if (coefs) {
            if (!(big > 0.0)) { phs_free(S); return false; }
            for (int q = S->off[i]; q < j; q++) {
                S->cfr[q] /= big;
                if (!isfinite(S->cfr[q])) { phs_free(S); return false; }
            }
        }
        if (shift && !has_c) {                       /* the added origin */
            memset(S->ex + (size_t)j * n, 0, sizeof(int) * (size_t)n);
            j++;
        }
    }
    S->off[n] = j;
    S->np = j;
    S->W = maxe + 1;
    /* factor lists */
    int nf = 0;
    for (int q = 0; q < j; q++)
        for (int k = 0; k < n; k++) if (S->ex[(size_t)q * n + k]) nf++;
    S->fs = (int*)malloc(sizeof(int) * (size_t)(j + 1));
    S->fv = (int*)malloc(sizeof(int) * (size_t)(nf ? nf : 1));
    S->fe = (int*)malloc(sizeof(int) * (size_t)(nf ? nf : 1));
    nf = 0;
    for (int q = 0; q < j; q++) {
        S->fs[q] = nf;
        for (int k = 0; k < n; k++) {
            int e = S->ex[(size_t)q * n + k];
            if (e) { S->fv[nf] = k; S->fe[nf] = e; nf++; }
        }
    }
    S->fs[j] = nf;
    if (coefs)
        for (int q = 0; q < j; q++) {
            double a = 2.0 * M_PI * ph_unif(st);
            S->cgr[q] = cos(a); S->cgi[q] = sin(a);
        }
    return true;
}

/* A fresh random lifting in [0, 2^14): small enough to keep the cell
 * exponents moderate, large enough that a degenerate lifting is rare (it is
 * detected and redrawn in any case). */
static void phs_lift(PhSys* S, uint64_t* st) {
    for (int q = 0; q < S->np; q++) S->w[q] = (int64_t)(ph_next(st) >> 39);
}

/* ================================================================== *
 *  Exact integer linear algebra (Bareiss, GMP)
 * ================================================================== */

typedef struct { int cap; mpz_t* a; mpz_t t, u; int64_t* ia; int64_t* ix; int64_t idet; double* da; double* dx; double ddet; } ExWork;

static void ex_init(ExWork* X, int N) {
    X->cap = N;
    X->a = (mpz_t*)malloc(sizeof(mpz_t) * (size_t)N * (size_t)(N + 1));
    for (int i = 0; i < N * (N + 1); i++) mpz_init(X->a[i]);
    mpz_init(X->t); mpz_init(X->u);
    X->ia = (int64_t*)malloc(sizeof(int64_t) * (size_t)N * (size_t)(N + 1));
    X->ix = (int64_t*)malloc(sizeof(int64_t) * (size_t)N);
    X->da = (double*)malloc(sizeof(double) * (size_t)N * (size_t)(N + 1));
    X->dx = (double*)malloc(sizeof(double) * (size_t)N);
}
static void ex_clear(ExWork* X) {
    for (int i = 0; i < X->cap * (X->cap + 1); i++) mpz_clear(X->a[i]);
    free(X->a);
    mpz_clear(X->t); mpz_clear(X->u);
    free(X->ia); free(X->ix); free(X->da); free(X->dx);
}

/* An int64_t into an mpz (mpz_set_si takes a long, 32 bits on LLP64). */
static void mpz_set_i64(mpz_t z, int64_t v) {
    if (v >= LONG_MIN && v <= LONG_MAX) { mpz_set_si(z, (long)v); return; }
    uint64_t u = v < 0 ? (uint64_t)0 - (uint64_t)v : (uint64_t)v;
    mpz_set_ui(z, (unsigned long)(u >> 32));
    mpz_mul_2exp(z, z, 32);
    mpz_add_ui(z, z, (unsigned long)(u & UINT64_C(0xffffffff)));
    if (v < 0) mpz_neg(z, z);
}

/* The Bareiss elimination below in int64_t with every operation checked:
 * the systems are small with small entries (exponent differences, lifting
 * values below 2^14), so the minors almost always fit.  false on overflow
 * or a singular M (*singular set), and the caller redoes it in GMP. */
static bool ex_solve_i64(int64_t* a, int N, const int64_t* M, const int64_t* rhs,
                         int64_t* det, int64_t* x, bool* singular) {
    const int C = N + 1;
    *singular = false;
    for (int i = 0; i < N; i++) {
        for (int j = 0; j < N; j++) a[i * C + j] = M[(size_t)i * N + j];
        a[i * C + N] = rhs[i];
    }
    int64_t prev = 1, t, u;
    for (int k = 0; k < N; k++) {
        int pr = -1;
        for (int r = k; r < N; r++) if (a[r * C + k]) { pr = r; break; }
        if (pr < 0) { *singular = true; return false; }
        if (pr != k)
            for (int j = 0; j < C; j++) { t = a[pr * C + j]; a[pr * C + j] = a[k * C + j]; a[k * C + j] = t; }
        for (int i = k + 1; i < N; i++) {
            for (int j = k + 1; j < C; j++) {
                if (ci_mul_i64(a[i * C + j], a[k * C + k], &t)) return false;
                if (ci_mul_i64(a[i * C + k], a[k * C + j], &u)) return false;
                if (ci_sub_i64(t, u, &t)) return false;
                if (prev == -1 && t == INT64_MIN) return false;
                a[i * C + j] = t / prev;
            }
            a[i * C + k] = 0;
        }
        prev = a[k * C + k];
    }
    *det = a[(N - 1) * C + (N - 1)];
    for (int i = N - 1; i >= 0; i--) {
        if (ci_mul_i64(*det, a[i * C + N], &t)) return false;
        for (int j = i + 1; j < N; j++) {
            if (ci_mul_i64(a[i * C + j], x[j], &u)) return false;
            if (ci_sub_i64(t, u, &t)) return false;
        }
        if (a[i * C + i] == -1 && t == INT64_MIN) return false;
        x[i] = t / a[i * C + i];
    }
    return true;
}

/* The same elimination in doubles, exact as long as every product,
 * difference and quotient stays below 2^53 in magnitude (each is checked;
 * an integer quotient of exact operands is correctly rounded, hence exact).
 * Faster than int64 Bareiss, whose cost is the 64-bit integer division.
 * false on a bound violation or a singular M (*singular). */
static bool ex_solve_dbl(double* a, int N, const int64_t* M, const int64_t* rhs,
                         double* det, double* x, bool* singular) {
    const int C = N + 1;
    const double LIM = 0x1p53;
    *singular = false;
    for (int i = 0; i < N; i++) {
        for (int j = 0; j < N; j++) {
            int64_t v = M[(size_t)i * N + j];
            if (v >= (INT64_C(1) << 53) || v <= -(INT64_C(1) << 53)) return false;
            a[i * C + j] = (double)v;
        }
        if (rhs[i] >= (INT64_C(1) << 53) || rhs[i] <= -(INT64_C(1) << 53)) return false;
        a[i * C + N] = (double)rhs[i];
    }
    double prev = 1.0;
    for (int k = 0; k < N; k++) {
        int pr = -1;
        for (int r = k; r < N; r++) if (a[r * C + k] != 0.0) { pr = r; break; }
        if (pr < 0) { *singular = true; return false; }
        if (pr != k)
            for (int j = 0; j < C; j++) { double t = a[pr * C + j]; a[pr * C + j] = a[k * C + j]; a[k * C + j] = t; }
        const double piv = a[k * C + k];
        for (int i = k + 1; i < N; i++) {
            const double aik = a[i * C + k];
            for (int j = k + 1; j < C; j++) {
                double t = a[i * C + j] * piv, u = aik * a[k * C + j];
                if (fabs(t) >= LIM || fabs(u) >= LIM) return false;
                t -= u;
                if (fabs(t) >= LIM) return false;
                a[i * C + j] = t / prev;
            }
            a[i * C + k] = 0.0;
        }
        prev = piv;
    }
    *det = a[(N - 1) * C + (N - 1)];
    for (int i = N - 1; i >= 0; i--) {
        double t = *det * a[i * C + N];
        if (fabs(t) >= LIM) return false;
        for (int j = i + 1; j < N; j++) {
            double u = a[i * C + j] * x[j];
            if (fabs(u) >= LIM) return false;
            t -= u;
            if (fabs(t) >= LIM) return false;
        }
        x[i] = t / a[i * C + i];
    }
    return true;
}

/* Solve M x = rhs (N x N integers, row-major, N <= cap) fraction free:
 * det = det of the row-permuted M (nonzero) and x[i] = det * x_i, integers
 * (Cramer).  false when M is singular. */
static bool ex_solve(ExWork* X, int N, const int64_t* M, const int64_t* rhs,
                     mpz_t det, mpz_t* x) {
    {
        bool singular;
        if (ex_solve_dbl(X->da, N, M, rhs, &X->ddet, X->dx, &singular)) {
            mpz_set_d(det, X->ddet);
            for (int i = 0; i < N; i++) mpz_set_d(x[i], X->dx[i]);
            return true;
        }
        if (singular) return false;
        if (ex_solve_i64(X->ia, N, M, rhs, &X->idet, X->ix, &singular)) {
            mpz_set_i64(det, X->idet);
            for (int i = 0; i < N; i++) mpz_set_i64(x[i], X->ix[i]);
            return true;
        }
        if (singular) return false;
    }
    const int C = N + 1;
    mpz_t* a = X->a;
    for (int i = 0; i < N; i++) {
        for (int j = 0; j < N; j++) mpz_set_i64(a[i * C + j], M[(size_t)i * N + j]);
        mpz_set_i64(a[i * C + N], rhs[i]);
    }
    mpz_set_ui(X->u, 1);                                   /* previous pivot */
    for (int k = 0; k < N; k++) {
        int pr = -1;
        for (int r = k; r < N; r++) if (mpz_sgn(a[r * C + k])) { pr = r; break; }
        if (pr < 0) return false;
        if (pr != k)
            for (int j = 0; j < C; j++) mpz_swap(a[pr * C + j], a[k * C + j]);
        for (int i = k + 1; i < N; i++) {
            for (int j = k + 1; j < C; j++) {
                mpz_mul(X->t, a[i * C + j], a[k * C + k]);
                mpz_submul(X->t, a[i * C + k], a[k * C + j]);
                mpz_divexact(a[i * C + j], X->t, X->u);
            }
            mpz_set_ui(a[i * C + k], 0);
        }
        mpz_set(X->u, a[k * C + k]);
    }
    mpz_set(det, a[(N - 1) * C + (N - 1)]);
    for (int i = N - 1; i >= 0; i--) {
        mpz_mul(X->t, det, a[i * C + N]);
        for (int j = i + 1; j < N; j++) mpz_submul(X->t, a[i * C + j], x[j]);
        mpz_divexact(x[i], X->t, a[i * C + i]);
    }
    return true;
}

/* ================================================================== *
 *  Feasibility of an inequality system, pruned only on exact proof
 * ================================================================== *
 *
 * Constraints are integer columns (a_r ; b_r) meaning <a_r, alpha> >= b_r
 * (an equality is two of them).  The system is infeasible iff (Farkas)
 * some y >= 0 has sum y_r a_r = 0 and sum y_r b_r = 1: an LP in standard
 * form with n + 1 rows, solved by a phase-1 tableau simplex in double
 * (minimise the sum of n + 1 artificials).  At a zero phase-1 optimum the
 * basis is re-solved exactly and the Farkas vector checked (y >= 0,
 * artificials 0); only then is the system reported infeasible.
 *
 * Warm start.  A child node of the enumeration only ADDS constraints, i.e.
 * columns of the Farkas LP, so the parent's final basis stays feasible: the
 * child copies the parent's tableau, appends its columns transformed by the
 * basis inverse (the artificial columns hold B^-1) and continues pivoting --
 * typically a few pivots instead of a solve from scratch.
 *
 * Tableau layout (row stride N + cap): columns 0..N-1 the artificials,
 * N..N+K-1 the constraints in the order of the constraint stack; the right
 * hand side and the reduced costs are separate. */
typedef struct {
    int K;                     /* constraint columns                       */
    double* T;                 /* N x (N + cap)                            */
    double* rhs;               /* N                                        */
    double* rc;                /* N + cap reduced costs                    */
    int* basis;                /* N                                        */
} LpState;

typedef struct {
    int n, N, cap, depth;
    LpState* st;               /* depth states                             */
    int64_t* MB; int64_t* rhs; /* the exact basis system                   */
    int *rowv, *colv; char* isart;
    mpz_t det; mpz_t* y;
    ExWork X;
} LpWork;

/* The b row is scaled by 2^-14 (the lifting range) to balance the tableau;
 * the Farkas system is unchanged up to the scale of y. */
#define LP_BSCALE 0x1p-14

static void lp_init(LpWork* L, int n, int cap, int depth) {
    L->n = n; L->N = n + 1; L->cap = cap; L->depth = depth;
    const int N = n + 1;
    L->st = (LpState*)malloc(sizeof(LpState) * (size_t)depth);
    for (int d = 0; d < depth; d++) {
        LpState* S = &L->st[d];
        S->T = (double*)malloc(sizeof(double) * (size_t)N * (size_t)(N + cap));
        S->rhs = (double*)malloc(sizeof(double) * (size_t)N);
        S->rc = (double*)malloc(sizeof(double) * (size_t)(N + cap));
        S->basis = (int*)malloc(sizeof(int) * (size_t)N);
    }
    L->MB = (int64_t*)malloc(sizeof(int64_t) * (size_t)N * N);
    L->rhs = (int64_t*)malloc(sizeof(int64_t) * (size_t)N);
    L->rowv = (int*)malloc(sizeof(int) * (size_t)N);
    L->colv = (int*)malloc(sizeof(int) * (size_t)N);
    L->isart = (char*)malloc((size_t)N);
    mpz_init(L->det);
    L->y = (mpz_t*)malloc(sizeof(mpz_t) * (size_t)N);
    for (int i = 0; i < N; i++) mpz_init(L->y[i]);
    ex_init(&L->X, N);
}
static void lp_clear(LpWork* L) {
    for (int d = 0; d < L->depth; d++) {
        free(L->st[d].T); free(L->st[d].rhs); free(L->st[d].rc); free(L->st[d].basis);
    }
    free(L->st);
    free(L->MB); free(L->rhs); free(L->rowv); free(L->colv); free(L->isart);
    mpz_clear(L->det);
    for (int i = 0; i < L->N; i++) mpz_clear(L->y[i]);
    free(L->y);
    ex_clear(&L->X);
}

/* State d: no constraints, the artificial basis. */
static void lp_root(LpWork* L, int d) {
    const int N = L->N, C = N + L->cap;
    LpState* S = &L->st[d];
    S->K = 0;
    for (int i = 0; i < N; i++) {
        for (int j = 0; j < N; j++) S->T[(size_t)i * C + j] = (i == j) ? 1.0 : 0.0;
        S->rhs[i] = (i == N - 1) ? LP_BSCALE : 0.0;
        S->basis[i] = i;
    }
    for (int j = 0; j < N; j++) S->rc[j] = 0.0;
}

/* State dst := state src. */
static void lp_copy(LpWork* L, int dst, int src) {
    const int N = L->N, C = N + L->cap;
    LpState* D = &L->st[dst]; const LpState* S = &L->st[src];
    const int w = N + S->K;
    D->K = S->K;
    for (int i = 0; i < N; i++) memcpy(D->T + (size_t)i * C, S->T + (size_t)i * C, sizeof(double) * (size_t)w);
    memcpy(D->rhs, S->rhs, sizeof(double) * (size_t)N);
    memcpy(D->rc, S->rc, sizeof(double) * (size_t)w);
    memcpy(D->basis, S->basis, sizeof(int) * (size_t)N);
}

/* Append the constraint columns cons[S->K .. K) of the stack to state d:
 * B^-1 v from the artificial columns, reduced cost -pi^T v with the
 * simplex multipliers pi_j = 1 - rc_j of the artificials. */
static void lp_append(LpWork* L, int d, const int64_t* cons, int K) {
    const int N = L->N, n = L->n, C = N + L->cap;
    LpState* S = &L->st[d];
    for (int r = S->K; r < K; r++) {
        const int64_t* v = cons + (size_t)r * N;
        const int col = N + r;
        double rc = 0.0;
        for (int i = 0; i < N; i++) {
            double acc = 0.0;
            const double* Ti = S->T + (size_t)i * C;
            for (int j = 0; j < n; j++) if (v[j]) acc += Ti[j] * (double)v[j];
            acc += Ti[n] * ((double)v[n] * LP_BSCALE);
            S->T[(size_t)i * C + col] = acc;
        }
        for (int j = 0; j < n; j++) if (v[j]) rc -= (1.0 - S->rc[j]) * (double)v[j];
        rc -= (1.0 - S->rc[n]) * ((double)v[n] * LP_BSCALE);
        S->rc[col] = rc;
    }
    S->K = K;
}

/* Phase-1 pivoting from the current basis to optimality: Dantzig's rule,
 * switching to Bland's for good after a run of degenerate pivots, which
 * rules out cycling.  false when the floating-point run had to be stopped
 * (the state is then unusable for a verdict). */
static bool lp_run(LpWork* L, int d) {
    const int N = L->N, C = N + L->cap;
    LpState* S = &L->st[d];
    const int W = N + S->K;
    const double eps = 1e-9;
    int degen = 0;
    bool bland = false;
    /* Bland's rule terminates in exact arithmetic; the guard only stops a
     * floating-point cycle, and then nothing is pruned. */
    long guard = 50L * W + 1000;
    for (long it = 0; it < guard; it++) {
        int ent = -1;
        if (bland) {
            for (int j = 0; j < W; j++) if (S->rc[j] < -eps) { ent = j; break; }
        } else {
            double most = -eps;
            for (int j = 0; j < W; j++) if (S->rc[j] < most) { most = S->rc[j]; ent = j; }
        }
        if (ent < 0) return true;
        int lv = -1; double best = 0.0;
        for (int i = 0; i < N; i++) {
            double a = S->T[(size_t)i * C + ent];
            if (a <= eps) continue;
            double ratio = S->rhs[i] / a;
            if (lv < 0 || ratio < best - 1e-12 ||
                (ratio <= best + 1e-12 && S->basis[i] < S->basis[lv])) { lv = i; best = ratio; }
        }
        if (lv < 0) return false;                    /* unbounded: cannot happen */
        if (best <= 1e-12) { if (++degen > N) bland = true; } else degen = 0;
        double* prow = S->T + (size_t)lv * C;
        const double pv = prow[ent];
        for (int j = 0; j < W; j++) prow[j] /= pv;
        S->rhs[lv] /= pv;
        for (int i = 0; i < N; i++) {
            if (i == lv) continue;
            double* row = S->T + (size_t)i * C;
            const double f = row[ent];
            if (f == 0.0) continue;
            for (int j = 0; j < W; j++) row[j] -= f * prow[j];
            S->rhs[i] -= f * S->rhs[lv];
            if (S->rhs[i] < 0.0 && S->rhs[i] > -1e-13) S->rhs[i] = 0.0;
        }
        const double f = S->rc[ent];
        for (int j = 0; j < W; j++) S->rc[j] -= f * prow[j];
        S->basis[lv] = ent;
    }
    return false;
}

/* After lp_run on state d (constraints cons[0..K)): true only when the
 * Farkas vector of the final basis proves the system infeasible. */
static bool lp_certify(LpWork* L, int d, const int64_t* cons) {
    const int N = L->N, n = L->n;
    LpState* S = &L->st[d];
    double obj = 0.0;
    for (int i = 0; i < N; i++) if (S->basis[i] < N) obj += S->rhs[i];
    if (obj > 1e-9 * LP_BSCALE) return false;        /* feasible system */
    /* Basic artificials are unit columns: drop them with their rows, solve
     * the square system of the real basic columns on the remaining rows,
     * and require the artificials' values (the dropped rows' residuals) to
     * be exactly 0. */
    int nr = 0;
    int* rowv = L->rowv; int* colv = L->colv;
    char* isart = L->isart;
    for (int i = 0; i < N; i++) isart[i] = 0;
    for (int i = 0; i < N; i++) if (S->basis[i] < N) isart[S->basis[i]] = 1;
    for (int i = 0; i < N; i++) if (S->basis[i] >= N) colv[nr++] = S->basis[i] - N;
    int m = 0;
    for (int r = 0; r < N; r++) if (!isart[r]) rowv[m++] = r;
    bool ok = (m == nr);
    if (ok && nr == 0) ok = false;                   /* e_N is not 0 */
    if (ok) {
        for (int a = 0; a < m; a++) {
            for (int c = 0; c < nr; c++) L->MB[(size_t)a * nr + c] = cons[(size_t)colv[c] * N + rowv[a]];
            L->rhs[a] = (rowv[a] == n);
        }
        ok = ex_solve(&L->X, nr, L->MB, L->rhs, L->det, L->y);
    }
    if (ok) {
        int sd = mpz_sgn(L->det);
        for (int c = 0; c < nr && ok; c++) if (mpz_sgn(L->y[c]) * sd < 0) ok = false;
        /* the dropped rows: sum_c y_c v_c[r] == det * [r == n] */
        mpz_t acc; mpz_init(acc);
        for (int r = 0; r < N && ok; r++) {
            if (!isart[r]) continue;
            if (r == n) mpz_set(acc, L->det); else mpz_set_ui(acc, 0);
            for (int c = 0; c < nr; c++) {
                int64_t v = cons[(size_t)colv[c] * N + r];
                if (!v) continue;
                mpz_set_i64(L->X.t, v);
                mpz_submul(acc, L->X.t, L->y[c]);
            }
            if (mpz_sgn(acc)) ok = false;
        }
        mpz_clear(acc);
    }
    return ok;
}

/* Warm-started test: state d := state src plus the constraints
 * cons[st[src].K .. K); true when proved infeasible.  State d then holds
 * the child's optimal basis for its own children. */
static bool lp_child_infeasible(LpWork* L, int d, int src, const int64_t* cons, int K) {
    lp_copy(L, d, src);
    lp_append(L, d, cons, K);
    if (!lp_run(L, d)) {               /* a stopped run: decide from scratch */
        lp_root(L, d);
        lp_append(L, d, cons, K);
        if (!lp_run(L, d)) return false;
    }
    return lp_certify(L, d, cons);
}

/* ================================================================== *
 *  Mixed-cell enumeration
 * ================================================================== */

typedef struct {
    const PhSys* S;
    int n;
    int** edges; int* ne;      /* lower edges of support i: pairs (p, q)  */
    int* order;                /* support processed at each level          */
    int* ebase;                /* global index of edge 0 of support i      */
    int ET;                    /* edges in all                             */
    unsigned char* rel;        /* ET x ET: edges compatible pairwise       */
    char* alive; int maxm;     /* live points, (n + 1) levels x np         */
    char* used;                /* support already given an edge            */
    int* pick;                 /* chosen edge per support                  */
    int64_t* cons; int K;      /* constraint stack                         */
    int* Kat;                  /* stack height before each level           */
    LpWork lp;
    ExWork X;                  /* leaf systems                             */
    int64_t* D; int64_t* r;
    mpz_t det, v, t; mpz_t* x;
    bool store;                /* keep the cells (else only count)         */
    int64_t ncell, capcell;
    int* cpair;                /* 2 n per cell                             */
    int64_t* cvol;
    double* cexp;              /* np per cell: the slack of each point     */
    int64_t mv;
    int64_t lps;
    bool degenerate, timeout, overflow;
} Enum;

/* Push the constraints of edge (p, q) of support i onto the stack. */
static void en_push(Enum* E, int i, int p, int q) {
    const PhSys* S = E->S;
    const int n = E->n, N = n + 1;
    const int* ap = S->ex + (size_t)p * n;
    const int* aq = S->ex + (size_t)q * n;
    int64_t* c = E->cons + (size_t)E->K * N;
    for (int k = 0; k < n; k++) { c[k] = aq[k] - ap[k]; c[N + k] = -(int64_t)(aq[k] - ap[k]); }
    c[n] = S->w[p] - S->w[q];
    c[N + n] = -(S->w[p] - S->w[q]);
    E->K += 2;
    for (int b = S->off[i]; b < S->off[i + 1]; b++) {
        if (b == p || b == q) continue;
        const int* ab = S->ex + (size_t)b * n;
        c = E->cons + (size_t)E->K * N;
        for (int k = 0; k < n; k++) c[k] = ab[k] - ap[k];
        c[n] = S->w[p] - S->w[b];
        E->K++;
    }
}

/* Push "point p is lowest in support i": <a_b - a_p, alpha> >= w_p - w_b. */
static void en_push_point(Enum* E, int i, int p) {
    const PhSys* S = E->S;
    const int n = E->n, N = n + 1;
    const int* ap = S->ex + (size_t)p * n;
    for (int b = S->off[i]; b < S->off[i + 1]; b++) {
        if (b == p) continue;
        const int* ab = S->ex + (size_t)b * n;
        int64_t* c = E->cons + (size_t)E->K * N;
        for (int k = 0; k < n; k++) c[k] = ab[k] - ap[k];
        c[n] = S->w[p] - S->w[b];
        E->K++;
    }
}

/* A complete choice of edges: decide exactly whether it is a mixed cell. */
static void en_leaf(Enum* E) {
    const PhSys* S = E->S;
    const int n = E->n;
    for (int i = 0; i < n; i++) {
        int p = E->edges[i][2 * E->pick[i]], q = E->edges[i][2 * E->pick[i] + 1];
        for (int k = 0; k < n; k++)
            E->D[(size_t)i * n + k] = S->ex[(size_t)q * n + k] - S->ex[(size_t)p * n + k];
        E->r[i] = S->w[p] - S->w[q];
    }
    if (!ex_solve(&E->X, n, E->D, E->r, E->det, E->x)) return;   /* volume 0 */
    const int sd = mpz_sgn(E->det);
    bool zero = false;
    for (int i = 0; i < n; i++) {
        int p = E->edges[i][2 * E->pick[i]], q = E->edges[i][2 * E->pick[i] + 1];
        const int* ap = S->ex + (size_t)p * n;
        for (int b = S->off[i]; b < S->off[i + 1]; b++) {
            if (b == p || b == q) continue;
            const int* ab = S->ex + (size_t)b * n;
            mpz_set_i64(E->v, S->w[b] - S->w[p]);
            mpz_mul(E->v, E->v, E->det);
            for (int k = 0; k < n; k++)
                if (ab[k] != ap[k]) { mpz_set_si(E->t, ab[k] - ap[k]); mpz_addmul(E->v, E->x[k], E->t); }
            int sg = mpz_sgn(E->v) * sd;
            if (sg < 0) return;                         /* not a cell */
            if (sg == 0) zero = true;
        }
    }
    if (zero) { E->degenerate = true; return; }
    /* a fine mixed cell */
    mpz_abs(E->t, E->det);
    if (!mpz_fits_slong_p(E->t) || mpz_sizeinbase(E->t, 2) > 62) { E->overflow = true; return; }
    int64_t vol = (int64_t)mpz_get_si(E->t);
    if (E->mv > INT64_MAX - vol) { E->overflow = true; return; }
    E->mv += vol;
    if (!E->store) { E->ncell++; return; }
    if (E->ncell == E->capcell) {
        E->capcell = E->capcell ? 2 * E->capcell : 64;
        E->cpair = (int*)realloc(E->cpair, sizeof(int) * 2 * (size_t)n * (size_t)E->capcell);
        E->cvol = (int64_t*)realloc(E->cvol, sizeof(int64_t) * (size_t)E->capcell);
        E->cexp = (double*)realloc(E->cexp, sizeof(double) * (size_t)S->np * (size_t)E->capcell);
    }
    int64_t c = E->ncell++;
    E->cvol[c] = vol;
    double* ce = E->cexp + (size_t)c * S->np;
    double dd = mpz_get_d(E->t);
    for (int i = 0; i < n; i++) {
        int p = E->edges[i][2 * E->pick[i]], q = E->edges[i][2 * E->pick[i] + 1];
        E->cpair[(size_t)c * 2 * n + 2 * i] = p;
        E->cpair[(size_t)c * 2 * n + 2 * i + 1] = q;
        const int* ap = S->ex + (size_t)p * n;
        for (int b = S->off[i]; b < S->off[i + 1]; b++) {
            if (b == p || b == q) { ce[b] = 0.0; continue; }
            const int* ab = S->ex + (size_t)b * n;
            mpz_set_i64(E->v, S->w[b] - S->w[p]);
            mpz_mul(E->v, E->v, E->det);
            for (int k = 0; k < n; k++)
                if (ab[k] != ap[k]) { mpz_set_si(E->t, ab[k] - ap[k]); mpz_addmul(E->v, E->x[k], E->t); }
            if (sd < 0) mpz_neg(E->v, E->v);
            ce[b] = mpz_get_d(E->v) / dd;
        }
    }
}

/* Is edge e of support j compatible (relation table) with every edge
 * chosen on levels 0 .. level-1? */
static bool en_compatible(const Enum* E, int j, int e, int level) {
    const unsigned char* rr = E->rel + (size_t)(E->ebase[j] + e) * E->ET;
    for (int l = 0; l < level; l++) {
        int u = E->order[l];
        if (!rr[E->ebase[u] + E->pick[u]]) return false;
    }
    return true;
}

/* One node of the enumeration: the edges chosen on levels 0 .. level-1
 * have a common lower normal (state `level` of the LP stack holds their
 * constraints).
 *
 * Look-ahead (the one-point test of MixedVol, applied to every remaining
 * support): a point that is nowhere the lowest of its support inside the
 * node's region is in no edge of any cell below the node.  The regions only
 * shrink down the tree, so a point dead at the parent stays dead and only
 * the parent's live points are tested.  A remaining support left with no
 * candidate edge (both ends alive, compatible in the relation table)
 * prunes the node; otherwise the support with the fewest candidates is
 * branched on next.  Every "dead" verdict is an exactly certified
 * infeasibility, so no cell is lost. */
static void en_dfs(Enum* E, int level) {
    if (E->degenerate || E->timeout || E->overflow) return;
    if (level == E->n) { en_leaf(E); return; }
    const PhSys* S = E->S;
    const int np = S->np;
    char* alive = E->alive + (size_t)level * np;
    const char* palive = E->alive + (size_t)(level > 0 ? level - 1 : 0) * np;
    E->Kat[level] = E->K;
    const bool test = level > 0 && level < E->n - 1;
    int i = -1, best = INT_MAX;
    for (int j = 0; j < E->n; j++) {
        if (E->used[j]) continue;
        const int a0 = S->off[j], a1 = S->off[j + 1];
        if (level > 0) memcpy(alive + a0, palive + a0, (size_t)(a1 - a0));
        if (test && a1 - a0 > 2) {
            for (int q = a0; q < a1; q++) {
                if (!alive[q]) continue;
                E->K = E->Kat[level];
                en_push_point(E, j, q);
                if ((++E->lps & 63) == 0 && tc_deadline_passed()) { E->timeout = true; E->K = E->Kat[level]; return; }
                if (lp_child_infeasible(&E->lp, E->n + 1, level, E->cons, E->K)) alive[q] = 0;
            }
            E->K = E->Kat[level];
        }
        int cnt = 0;
        for (int e = 0; e < E->ne[j]; e++)
            if (alive[E->edges[j][2 * e]] && alive[E->edges[j][2 * e + 1]] && en_compatible(E, j, e, level))
                cnt++;
        if (cnt == 0) return;                   /* this support has no edge here */
        if (cnt < best) { best = cnt; i = j; }
    }
    E->order[level] = i;
    E->used[i] = 1;
    for (int e = 0; e < E->ne[i]; e++) {
        if (E->degenerate || E->timeout || E->overflow) break;
        if (!alive[E->edges[i][2 * e]] || !alive[E->edges[i][2 * e + 1]]) continue;
        if (!en_compatible(E, i, e, level)) continue;
        E->pick[i] = e;
        if (level == E->n - 1) { en_leaf(E); continue; }    /* exact anyway */
        E->K = E->Kat[level];
        en_push(E, i, E->edges[i][2 * e], E->edges[i][2 * e + 1]);
        if ((++E->lps & 63) == 0 && tc_deadline_passed()) { E->timeout = true; break; }
        if (lp_child_infeasible(&E->lp, level + 1, level, E->cons, E->K)) continue;
        en_dfs(E, level + 1);
    }
    E->K = E->Kat[level];
    E->used[i] = 0;
}

static void en_free(Enum* E) {
    if (E->edges) for (int i = 0; i < E->n; i++) free(E->edges[i]);
    free(E->edges); free(E->ne); free(E->order); free(E->ebase); free(E->rel); free(E->alive); free(E->used); free(E->pick); free(E->cons); free(E->Kat);
    free(E->D); free(E->r);
    if (E->x) {
        for (int k = 0; k < E->n; k++) mpz_clear(E->x[k]);
        free(E->x);
        mpz_clear(E->det); mpz_clear(E->v); mpz_clear(E->t);
        lp_clear(&E->lp);
        ex_clear(&E->X);
    }
    free(E->cpair); free(E->cvol); free(E->cexp);
    memset(E, 0, sizeof *E);
}

/* Enumerate the mixed cells of S under its current lifting.  On return
 * E->mv is the mixed volume unless E->degenerate / timeout / overflow. */
static void en_run(Enum* E, const PhSys* S, bool store) {
    memset(E, 0, sizeof *E);
    const int n = S->n, N = n + 1;
    E->S = S; E->n = n; E->store = store;
    int maxm = 0;
    for (int i = 0; i < n; i++) {
        int m = S->off[i + 1] - S->off[i];
        if (m > maxm) maxm = m;
    }
    int cap = n * (maxm + 1) + 2;
    E->maxm = maxm;
    E->used = (char*)calloc((size_t)n, 1);
    E->alive = (char*)calloc((size_t)(n + 1) * (size_t)(S->np ? S->np : 1), 1);
    E->cons = (int64_t*)malloc(sizeof(int64_t) * (size_t)cap * N);
    E->Kat = (int*)malloc(sizeof(int) * (size_t)N);
    E->edges = (int**)calloc((size_t)n, sizeof(int*));
    E->ne = (int*)calloc((size_t)n, sizeof(int));
    E->order = (int*)malloc(sizeof(int) * (size_t)n);
    E->pick = (int*)calloc((size_t)n, sizeof(int));
    E->D = (int64_t*)malloc(sizeof(int64_t) * (size_t)n * n);
    E->r = (int64_t*)malloc(sizeof(int64_t) * (size_t)n);
    E->x = (mpz_t*)malloc(sizeof(mpz_t) * (size_t)n);
    for (int k = 0; k < n; k++) mpz_init(E->x[k]);
    mpz_init(E->det); mpz_init(E->v); mpz_init(E->t);
    lp_init(&E->lp, n, cap, n + 2);
    lp_root(&E->lp, 0);
    ex_init(&E->X, n);
    /* lower edges of each lifted support */
    for (int i = 0; i < n; i++) {
        int a0 = S->off[i], a1 = S->off[i + 1], m = a1 - a0;
        E->edges[i] = (int*)malloc(sizeof(int) * (size_t)(m * (m - 1) + 2));
        for (int p = a0; p < a1; p++)
            for (int q = p + 1; q < a1; q++) {
                E->K = 0;
                en_push(E, i, p, q);
                if ((++E->lps & 63) == 0 && tc_deadline_passed()) { E->timeout = true; return; }
                if (lp_child_infeasible(&E->lp, n + 1, 0, E->cons, E->K)) continue;
                E->edges[i][2 * E->ne[i]] = p;
                E->edges[i][2 * E->ne[i] + 1] = q;
                E->ne[i]++;
            }
        if (E->ne[i] == 0) return;                         /* MV = 0 */
    }
    /* The relation table (Gao-Li): edges e of support i and f of support j
     * are compatible when the two edges have a common lower inner normal,
     * a necessary condition for both to be in one mixed cell.  A pair is
     * marked incompatible only on an exact infeasibility proof. */
    E->ebase = (int*)malloc(sizeof(int) * (size_t)n);
    E->ET = 0;
    for (int i = 0; i < n; i++) { E->ebase[i] = E->ET; E->ET += E->ne[i]; }
    E->rel = (unsigned char*)malloc((size_t)E->ET * (size_t)E->ET);
    memset(E->rel, 1, (size_t)E->ET * (size_t)E->ET);
    for (int i = 0; i < n; i++)
        for (int j = i + 1; j < n; j++)
            for (int e = 0; e < E->ne[i]; e++)
                for (int f = 0; f < E->ne[j]; f++) {
                    E->K = 0;
                    en_push(E, i, E->edges[i][2 * e], E->edges[i][2 * e + 1]);
                    en_push(E, j, E->edges[j][2 * f], E->edges[j][2 * f + 1]);
                    if ((++E->lps & 63) == 0 && tc_deadline_passed()) { E->timeout = true; return; }
                    if (lp_child_infeasible(&E->lp, n + 1, 0, E->cons, E->K)) {
                        int a = E->ebase[i] + e, b = E->ebase[j] + f;
                        E->rel[(size_t)a * E->ET + b] = 0;
                        E->rel[(size_t)b * E->ET + a] = 0;
                    }
                }
    for (int i = 0; i < n; i++)               /* level 0: the lower-edge ends */
        for (int e = 0; e < E->ne[i]; e++) {
            E->alive[E->edges[i][2 * e]] = 1;
            E->alive[E->edges[i][2 * e + 1]] = 1;
        }
    E->K = 0;
    en_dfs(E, 0);
}

/* Mixed volume with relifting on degeneracy; -1 on timeout or overflow. */
static int64_t ph_mixed_volume_of(PhSys* S, uint64_t* st, bool store, Enum* E, int* relifts) {
    for (;;) {
        phs_lift(S, st);
        en_run(E, S, store);
        if (E->timeout || E->overflow) return -1;
        if (!E->degenerate) return E->mv;
        en_free(E);
        if (relifts) (*relifts)++;
        if (tc_deadline_passed()) { memset(E, 0, sizeof *E); E->timeout = true; return -1; }
    }
}

int64_t nsph_mixed_volume(GBPoly* const* F, int n, int augment, uint64_t seed) {
    if (n < 1) return -1;
    uint64_t st = seed ? seed : 1u;
    PhSys S;
    if (!phs_build(F, n, augment != 0, false, &st, &S)) return -1;
    Enum E;
    int64_t mv = ph_mixed_volume_of(&S, &st, false, &E, NULL);
    en_free(&E);
    phs_free(&S);
    return mv;
}

/* ================================================================== *
 *  Binomial start systems: Hermite normal form
 * ================================================================== */

/* Column operations on L (n x n) and V turning L lower triangular with a
 * positive diagonal and reduced off-diagonal entries (0 <= L_ij < L_ii). */
static void hnf_lower(mpz_t* L, mpz_t* V, int n) {
    mpz_t g, s, t, a, b, u, v;
    mpz_init(g); mpz_init(s); mpz_init(t); mpz_init(a); mpz_init(b); mpz_init(u); mpz_init(v);
    for (int i = 0; i < n; i++) {
        for (int j = i + 1; j < n; j++) {
            if (!mpz_sgn(L[i * n + j])) continue;
            /* (col_i, col_j) <- (s col_i + t col_j, (L_ij/g) col_i - (L_ii/g) col_j) */
            mpz_gcdext(g, s, t, L[i * n + i], L[i * n + j]);
            mpz_divexact(a, L[i * n + j], g);
            mpz_divexact(b, L[i * n + i], g);
            mpz_t* M[2] = { L, V };
            for (int w = 0; w < 2; w++)
                for (int r = 0; r < n; r++) {
                    mpz_t* ci = &M[w][r * n + i]; mpz_t* cj = &M[w][r * n + j];
                    mpz_mul(u, s, *ci); mpz_addmul(u, t, *cj);
                    mpz_mul(v, a, *ci); mpz_submul(v, b, *cj);
                    mpz_set(*ci, u); mpz_set(*cj, v);
                }
        }
        if (mpz_sgn(L[i * n + i]) < 0)
            for (int r = 0; r < n; r++) { mpz_neg(L[r * n + i], L[r * n + i]); mpz_neg(V[r * n + i], V[r * n + i]); }
    }
    for (int i = 1; i < n; i++)
        for (int j = 0; j < i; j++) {
            mpz_fdiv_q(g, L[i * n + j], L[i * n + i]);
            if (!mpz_sgn(g)) continue;
            for (int r = 0; r < n; r++) {
                mpz_submul(L[r * n + j], g, L[r * n + i]);
                mpz_submul(V[r * n + j], g, V[r * n + i]);
            }
        }
    mpz_clear(g); mpz_clear(s); mpz_clear(t); mpz_clear(a); mpz_clear(b); mpz_clear(u); mpz_clear(v);
}

/* The |det D| solutions y of the binomial system of a cell, y^{q_i - p_i} =
 * -c_p / c_q, appended at y (re/im pairs, n per solution). */
static void cell_start(const PhSys* S, const int* pair, int64_t vol, double* yr, double* yi) {
    const int n = S->n;
    mpz_t* L = (mpz_t*)malloc(sizeof(mpz_t) * (size_t)n * n);
    mpz_t* V = (mpz_t*)malloc(sizeof(mpz_t) * (size_t)n * n);
    for (int i = 0; i < n; i++)
        for (int k = 0; k < n; k++) {
            int p = pair[2 * i], q = pair[2 * i + 1];
            mpz_init_set_si(L[i * n + k], S->ex[(size_t)q * n + k] - S->ex[(size_t)p * n + k]);
            mpz_init_set_si(V[i * n + k], i == k);
        }
    hnf_lower(L, V, n);
    double* Ld = (double*)malloc(sizeof(double) * (size_t)n * n);
    double* Vd = (double*)malloc(sizeof(double) * (size_t)n * n);
    for (int i = 0; i < n * n; i++) { Ld[i] = mpz_get_d(L[i]); Vd[i] = mpz_get_d(V[i]); }
    int64_t* diag = (int64_t*)malloc(sizeof(int64_t) * (size_t)n);
    for (int i = 0; i < n; i++) diag[i] = (int64_t)mpz_get_si(L[i * n + i]);
    /* log b_i */
    double* lbr = (double*)malloc(sizeof(double) * (size_t)n * 4);
    double *lbi = lbr + n, *lzr = lbi + n, *lzi = lzr + n;
    for (int i = 0; i < n; i++) {
        int p = pair[2 * i], q = pair[2 * i + 1];
        /* b = -c_p / c_q */
        double den = S->cgr[q] * S->cgr[q] + S->cgi[q] * S->cgi[q];
        double br = -(S->cgr[p] * S->cgr[q] + S->cgi[p] * S->cgi[q]) / den;
        double bi = -(S->cgi[p] * S->cgr[q] - S->cgr[p] * S->cgi[q]) / den;
        lbr[i] = 0.5 * log(br * br + bi * bi);
        lbi[i] = atan2(bi, br);
    }
    int64_t* k = (int64_t*)calloc((size_t)n, sizeof(int64_t));
    for (int64_t s = 0; s < vol; s++) {
        for (int i = 0; i < n; i++) {
            double ar = lbr[i], ai = lbi[i];
            for (int j = 0; j < i; j++) { ar -= Ld[i * n + j] * lzr[j]; ai -= Ld[i * n + j] * lzi[j]; }
            ai += 2.0 * M_PI * (double)k[i];
            lzr[i] = ar / (double)diag[i];
            lzi[i] = fmod(ai / (double)diag[i], 2.0 * M_PI);
        }
        for (int j = 0; j < n; j++) {
            double ar = 0.0, ai = 0.0;
            for (int m = 0; m < n; m++) {
                double v = Vd[j * n + m];
                if (v == 0.0) continue;
                ar += v * lzr[m];
                ai += fmod(v * lzi[m], 2.0 * M_PI);
            }
            double mag = exp(ar);
            yr[(size_t)s * n + j] = mag * cos(ai);
            yi[(size_t)s * n + j] = mag * sin(ai);
        }
        for (int i = n - 1; i >= 0; i--) {             /* mixed-radix counter */
            if (++k[i] < diag[i]) break;
            k[i] = 0;
        }
    }
    free(k); free(lbr); free(diag); free(Ld); free(Vd);
    for (int i = 0; i < n * n; i++) { mpz_clear(L[i]); mpz_clear(V[i]); }
    free(L); free(V);
}

/* ================================================================== *
 *  Evaluation and path tracking (double, complex as re/im pairs)
 * ================================================================== */

typedef struct {
    const PhSys* S;
    int stage;                 /* 1: lifted homotopy in s = log t; 2: G -> F; 0: F */
    const double* e;           /* stage 1: the cell's exponents (np)        */
    double gr, gi;             /* gamma                                     */
    int cstage; const double* ce; double cp;   /* trk_coef's cache key     */
    int n;
    double *kr, *ki, *dkr, *dki;   /* coefficients and d/dp at the current p */
    double *pr, *pi;               /* powers                                 */
    double *Hr, *Hi, *Pr, *Pi, *Jr, *Ji, *sc;
    double *Ar, *Ai, *br, *bi;
    double *k0r, *k0i, *k1r, *k1i, *k2r, *k2i, *k3r, *k3i, *yr, *yi, *qr, *qi;
    double* buf;
} PhTrk;

static void trk_init(PhTrk* T, const PhSys* S) {
    memset(T, 0, sizeof *T);
    T->S = S;
    T->cstage = -1;
    size_t n = (size_t)S->n, np = (size_t)S->np, W = (size_t)S->W;
    T->n = S->n;
    size_t tot = 4 * np + 2 * n * W + 5 * n + 4 * n * n + 2 * n + 10 * n + 2 * (n + 1) + 4 * n;
    T->buf = (double*)malloc(sizeof(double) * tot);
    double* p = T->buf;
    T->kr = p; p += np; T->ki = p; p += np; T->dkr = p; p += np; T->dki = p; p += np;
    T->pr = p; p += n * W; T->pi = p; p += n * W;
    T->Hr = p; p += n; T->Hi = p; p += n; T->Pr = p; p += n; T->Pi = p; p += n; T->sc = p; p += n;
    T->Jr = p; p += n * n; T->Ji = p; p += n * n; T->Ar = p; p += n * n; T->Ai = p; p += n * n;
    T->br = p; p += n; T->bi = p; p += n;
    T->k0r = p; p += n; T->k0i = p; p += n; T->k1r = p; p += n; T->k1i = p; p += n;
    T->k2r = p; p += n; T->k2i = p; p += n; T->k3r = p; p += n; T->k3i = p; p += n;
    T->yr = p; p += n; T->yi = p; p += n;
    T->qr = p; p += n + 1; T->qi = p; p += n + 1;
}

/* Coefficients of every point at parameter p. */
static void trk_coef(PhTrk* T, double p) {
    const PhSys* S = T->S;
    /* RK4 and the corrector ask for the same p repeatedly */
    if (T->cstage == T->stage && T->ce == T->e && T->cp == p) return;
    T->cstage = T->stage; T->ce = T->e; T->cp = p;
    if (T->stage == 1) {
        /* p = v = -log(-s), s = log t: the term t^e = exp(e s) and
         * d/dv = e |s| t^e.  p = +Infinity is t = 1. */
        const double as = exp(-p);
        for (int q = 0; q < S->np; q++) {
            double ex = T->e[q];
            double f = (ex == 0.0) ? 1.0 : exp(-ex * as);
            T->kr[q] = S->cgr[q] * f; T->ki[q] = S->cgi[q] * f;
            T->dkr[q] = ex * as * T->kr[q]; T->dki[q] = ex * as * T->ki[q];
        }
    } else if (T->stage == 2) {
        const double s = 1.0 - p;
        for (int q = 0; q < S->np; q++) {
            double gcr = T->gr * S->cgr[q] - T->gi * S->cgi[q];
            double gci = T->gr * S->cgi[q] + T->gi * S->cgr[q];
            T->kr[q] = s * gcr + p * S->cfr[q]; T->ki[q] = s * gci + p * S->cfi[q];
            T->dkr[q] = S->cfr[q] - gcr; T->dki[q] = S->cfi[q] - gci;
        }
    } else {
        for (int q = 0; q < S->np; q++) {
            T->kr[q] = S->cfr[q]; T->ki[q] = S->cfi[q]; T->dkr[q] = 0.0; T->dki[q] = 0.0;
        }
    }
}

/* H, dH/dp, the Jacobian and the term scale (|x_k| floored at 1) at x for
 * the coefficients last set by trk_coef. */
static void trk_eval(PhTrk* T, const double* xr, const double* xi) {
    const PhSys* S = T->S;
    const bool want_scale = (T->stage == 0);
    const int n = S->n, W = S->W;
    for (int k = 0; k < n; k++) {
        double* pr = T->pr + (size_t)k * W; double* pi = T->pi + (size_t)k * W;
        pr[0] = 1.0; pi[0] = 0.0;
        for (int e = 1; e < W; e++) {
            pr[e] = pr[e - 1] * xr[k] - pi[e - 1] * xi[k];
            pi[e] = pr[e - 1] * xi[k] + pi[e - 1] * xr[k];
        }
    }
    memset(T->Jr, 0, sizeof(double) * (size_t)n * n);
    memset(T->Ji, 0, sizeof(double) * (size_t)n * n);
    for (int i = 0; i < n; i++) {
        double hr = 0.0, hi = 0.0, dr_ = 0.0, di_ = 0.0, sc = 0.0;
        double* Jr = T->Jr + (size_t)i * n; double* Ji = T->Ji + (size_t)i * n;
        for (int q = S->off[i]; q < S->off[i + 1]; q++) {
            const double cr = T->kr[q], ci = T->ki[q];
            const int a = S->fs[q], s = S->fs[q + 1] - a;
            T->qr[0] = 1.0; T->qi[0] = 0.0;
            for (int j = 0; j < s; j++) {
                const int v = S->fv[a + j], e = S->fe[a + j];
                const double fr = T->pr[(size_t)v * W + e], fi = T->pi[(size_t)v * W + e];
                T->qr[j + 1] = T->qr[j] * fr - T->qi[j] * fi;
                T->qi[j + 1] = T->qr[j] * fi + T->qi[j] * fr;
            }
            const double mr = T->qr[s], mi = T->qi[s];
            hr += cr * mr - ci * mi; hi += cr * mi + ci * mr;
            dr_ += T->dkr[q] * mr - T->dki[q] * mi; di_ += T->dkr[q] * mi + T->dki[q] * mr;
            if (want_scale) {
                /* |c| prod max(|x_v|, 1)^e: a coordinate that vanishes at
                 * the solution is measured absolutely */
                double am = hypot(cr, ci);
                for (int j = 0; j < s; j++) {
                    const int v = S->fv[a + j];
                    double ax = hypot(xr[v], xi[v]);
                    if (ax > 1.0) am *= pow(ax, (double)S->fe[a + j]);
                }
                sc += am;
            }
            double ur = cr, ui = ci;                      /* c * suffix product */
            for (int j = s - 1; j >= 0; j--) {
                const int v = S->fv[a + j], e = S->fe[a + j];
                const double dr = e * T->pr[(size_t)v * W + e - 1];
                const double di = e * T->pi[(size_t)v * W + e - 1];
                const double gr = ur * T->qr[j] - ui * T->qi[j];
                const double gi = ur * T->qi[j] + ui * T->qr[j];
                Jr[v] += gr * dr - gi * di;
                Ji[v] += gr * di + gi * dr;
                const double fr = T->pr[(size_t)v * W + e], fi = T->pi[(size_t)v * W + e];
                const double tr = ur * fr - ui * fi;
                ui = ur * fi + ui * fr; ur = tr;
            }
        }
        T->Hr[i] = hr; T->Hi[i] = hi; T->Pr[i] = dr_; T->Pi[i] = di_; T->sc[i] = sc;
    }
}

/* Solve A d = b in place (partial pivoting); false when A is singular. */
static bool csolve(double* Ar, double* Ai, double* br, double* bi, int n) {
    for (int c = 0; c < n; c++) {
        int pr = c;
        double best = fabs(Ar[c * n + c]) + fabs(Ai[c * n + c]);
        for (int r = c + 1; r < n; r++) {
            double a = fabs(Ar[r * n + c]) + fabs(Ai[r * n + c]);
            if (a > best) { best = a; pr = r; }
        }
        if (!(best > 0.0) || !isfinite(best)) return false;
        if (pr != c) {
            for (int k = 0; k < n; k++) {
                double t = Ar[pr * n + k]; Ar[pr * n + k] = Ar[c * n + k]; Ar[c * n + k] = t;
                t = Ai[pr * n + k]; Ai[pr * n + k] = Ai[c * n + k]; Ai[c * n + k] = t;
            }
            double t = br[pr]; br[pr] = br[c]; br[c] = t;
            t = bi[pr]; bi[pr] = bi[c]; bi[c] = t;
        }
        double pr_ = Ar[c * n + c], pi_ = Ai[c * n + c], den = pr_ * pr_ + pi_ * pi_;
        for (int r = c + 1; r < n; r++) {
            double ar = Ar[r * n + c], ai = Ai[r * n + c];
            if (ar == 0.0 && ai == 0.0) continue;
            double qr = (ar * pr_ + ai * pi_) / den, qi = (ai * pr_ - ar * pi_) / den;
            for (int k = c; k < n; k++) {
                double xr = Ar[c * n + k], xi = Ai[c * n + k];
                Ar[r * n + k] -= qr * xr - qi * xi;
                Ai[r * n + k] -= qr * xi + qi * xr;
            }
            br[r] -= qr * br[c] - qi * bi[c];
            bi[r] -= qr * bi[c] + qi * br[c];
        }
    }
    for (int c = n - 1; c >= 0; c--) {
        double sr = br[c], si = bi[c];
        for (int k = c + 1; k < n; k++) {
            sr -= Ar[c * n + k] * br[k] - Ai[c * n + k] * bi[k];
            si -= Ar[c * n + k] * bi[k] + Ai[c * n + k] * br[k];
        }
        double pr_ = Ar[c * n + c], pi_ = Ai[c * n + c], den = pr_ * pr_ + pi_ * pi_;
        br[c] = (sr * pr_ + si * pi_) / den;
        bi[c] = (si * pr_ - sr * pi_) / den;
    }
    return true;
}

/* max_k |z_k|, up to a factor sqrt 2 (max of |re|, |im|): a step and
 * divergence measure, where the factor does not matter. */
static double vnorm(const double* r, const double* i, int n) {
    double m = 0.0;
    for (int k = 0; k < n; k++) {
        double a = fabs(r[k]), b = fabs(i[k]);
        if (a > m) m = a;
        if (b > m) m = b;
        if (a != a || b != b) return NAN;
    }
    return m;
}

/* dx/dp = -H_x^{-1} H_p at (x, p) into (vr, vi). */
static bool trk_velocity(PhTrk* T, const double* xr, const double* xi, double p,
                         double* vr, double* vi) {
    const int n = T->n;
    trk_coef(T, p);
    trk_eval(T, xr, xi);
    memcpy(T->Ar, T->Jr, sizeof(double) * (size_t)n * n);
    memcpy(T->Ai, T->Ji, sizeof(double) * (size_t)n * n);
    for (int i = 0; i < n; i++) { vr[i] = -T->Pr[i]; vi[i] = -T->Pi[i]; }
    return csolve(T->Ar, T->Ai, vr, vi, n);
}

/* Newton on H(., p) (coefficients set for p), at most `iters` steps that
 * must contract; true when the step falls below tol relative. */
static bool trk_correct(PhTrk* T, double* xr, double* xi, int iters, double tol, double* first) {
    const int n = T->n;
    double prev = INFINITY;
    for (int it = 0; it < iters; it++) {
        trk_eval(T, xr, xi);
        memcpy(T->Ar, T->Jr, sizeof(double) * (size_t)n * n);
        memcpy(T->Ai, T->Ji, sizeof(double) * (size_t)n * n);
        memcpy(T->br, T->Hr, sizeof(double) * (size_t)n);
        memcpy(T->bi, T->Hi, sizeof(double) * (size_t)n);
        if (!csolve(T->Ar, T->Ai, T->br, T->bi, n)) return false;
        for (int i = 0; i < n; i++) { xr[i] -= T->br[i]; xi[i] -= T->bi[i]; }
        const double nd = vnorm(T->br, T->bi, n);
        const double xs = 1.0 + vnorm(xr, xi, n);
        if (!(nd == nd)) return false;
        if (it == 0 && first) *first = nd / xs;
        if (it == 0 && nd > 0.1 * xs) return false;       /* predictor far off */
        if (it > 0 && nd > 0.5 * prev) return false;      /* not contracting   */
        /* converged: the step is below tol, or below 100 tol while the
         * iteration contracts quadratically (the point's error is then of
         * the order of the step squared) */
        if (nd <= tol * xs || (it > 0 && nd <= 100.0 * tol * xs && nd <= 0.1 * prev))
            return true;
        prev = nd;
    }
    return false;
}

enum { TRK_TIMEOUT = -1, TRK_FAIL = 0, TRK_OK = 1, TRK_DIVERGED = 2 };

/* Track x from p0 to p1 > p0: RK4 predictor, Newton corrector (three steps
 * at most, contracting to tol), step halved on failure and doubled after
 * three successes up to hmax.  TRK_DIVERGED when |x| passes `big`. */
static int trk_track(PhTrk* T, double* xr, double* xi, double p0, double p1,
                     double h, double hmax, double tol, double big) {
    const int n = T->n;
    double p = p0;
    long steps = 0;
    double *yr = T->yr, *yi = T->yi;
    while (p < p1) {
        if ((++steps & 31) == 0 && tc_deadline_passed()) return TRK_TIMEOUT;
        const bool last = (p + h >= p1);
        const double h1 = last ? p1 - p : h;
        const double q1 = last ? p1 : p + h1;
        bool ok = trk_velocity(T, xr, xi, p, T->k0r, T->k0i);
        if (ok) {
            for (int i = 0; i < n; i++) { yr[i] = xr[i] + 0.5 * h1 * T->k0r[i]; yi[i] = xi[i] + 0.5 * h1 * T->k0i[i]; }
            ok = trk_velocity(T, yr, yi, p + 0.5 * h1, T->k1r, T->k1i);
        }
        if (ok) {
            for (int i = 0; i < n; i++) { yr[i] = xr[i] + 0.5 * h1 * T->k1r[i]; yi[i] = xi[i] + 0.5 * h1 * T->k1i[i]; }
            ok = trk_velocity(T, yr, yi, p + 0.5 * h1, T->k2r, T->k2i);
        }
        if (ok) {
            for (int i = 0; i < n; i++) { yr[i] = xr[i] + h1 * T->k2r[i]; yi[i] = xi[i] + h1 * T->k2i[i]; }
            ok = trk_velocity(T, yr, yi, q1, T->k3r, T->k3i);
        }
        bool conv = false;
        double err = 0.0;
        if (ok) {
            for (int i = 0; i < n; i++) {
                yr[i] = xr[i] + h1 / 6.0 * (T->k0r[i] + 2.0 * T->k1r[i] + 2.0 * T->k2r[i] + T->k3r[i]);
                yi[i] = xi[i] + h1 / 6.0 * (T->k0i[i] + 2.0 * T->k1i[i] + 2.0 * T->k2i[i] + T->k3i[i]);
            }
            trk_coef(T, q1);
            conv = trk_correct(T, yr, yi, 3, tol, &err);
        }
        if (conv) {
            memcpy(xr, yr, sizeof(double) * (size_t)n);
            memcpy(xi, yi, sizeof(double) * (size_t)n);
            p = q1;
            if (vnorm(xr, xi, n) > big) return TRK_DIVERGED;
            /* the first corrector step measures the predictor's error,
             * O(h^5): aim it at 1e-3 relative, growing at most 2x */
            if (!last) {
                double f = (err > 0.0) ? 0.9 * pow(5e-3 / err, 0.2) : 2.0;
                if (f > 2.0) f = 2.0;
                if (f < 0.5) f = 0.5;
                h *= f;
                if (h > hmax) h = hmax;
            }
        } else {
            h *= 0.5;
            if (h < 1e-14 * (fabs(p) > 1.0 ? fabs(p) : 1.0)) return TRK_FAIL;
        }
    }
    return TRK_OK;
}

/* Newton on F from x, in place; the final relative residual max_i |f_i| /
 * sum |c| |x^a| (INFINITY on breakdown). */
static double trk_polish(PhTrk* T, double* xr, double* xi) {
    const int n = T->n;
    int st = T->stage;
    T->stage = 0;
    trk_coef(T, 1.0);
    double rr = INFINITY, prev_step = INFINITY;
    for (int it = 0; it < 16; it++) {
        trk_eval(T, xr, xi);
        rr = 0.0;
        for (int i = 0; i < n; i++) {
            double a = hypot(T->Hr[i], T->Hi[i]);
            double r = T->sc[i] > 0.0 ? a / T->sc[i] : a;
            if (!(r == r)) { rr = INFINITY; break; }
            if (r > rr) rr = r;
        }
        if (rr <= 0x1p-50 || rr == INFINITY) break;
        memcpy(T->Ar, T->Jr, sizeof(double) * (size_t)n * n);
        memcpy(T->Ai, T->Ji, sizeof(double) * (size_t)n * n);
        memcpy(T->br, T->Hr, sizeof(double) * (size_t)n);
        memcpy(T->bi, T->Hi, sizeof(double) * (size_t)n);
        if (!csolve(T->Ar, T->Ai, T->br, T->bi, n)) break;
        double step = vnorm(T->br, T->bi, n);
        for (int i = 0; i < n; i++) { xr[i] -= T->br[i]; xi[i] -= T->bi[i]; }
        double xs = 1.0 + vnorm(xr, xi, n);
        if (!(step == step)) { rr = INFINITY; break; }
        if (step <= 0x1p-50 * xs || (it >= 4 && step >= 0.5 * prev_step)) {
            trk_eval(T, xr, xi);
            rr = 0.0;
            for (int i = 0; i < n; i++) {
                double a = hypot(T->Hr[i], T->Hi[i]);
                double r = T->sc[i] > 0.0 ? a / T->sc[i] : a;
                if (!(r == r)) { rr = INFINITY; break; }
                if (r > rr) rr = r;
            }
            break;
        }
        prev_step = step;
    }
    T->stage = st;
    return rr;
}

/* ================================================================== *
 *  The solver
 * ================================================================== */

static int uf_find(int* par, int a) {
    while (par[a] != a) { par[a] = par[par[a]]; a = par[a]; }
    return a;
}
typedef struct { double key; int p; } PKey;
static int pkey_cmp(const void* a, const void* b) {
    double x = ((const PKey*)a)->key, y = ((const PKey*)b)->key;
    return (x > y) - (x < y);
}

/* Track path p (cell c, start y0) through both stages into (xr, xi). */
static int ph_path(PhTrk* T, const Enum* E, int64_t c, const double* y0r, const double* y0i,
                   double* xr, double* xi, double tol, double hscale, double bigf) {
    const PhSys* S = T->S;
    const int n = S->n;
    memcpy(xr, y0r, sizeof(double) * (size_t)n);
    memcpy(xi, y0i, sizeof(double) * (size_t)n);
    /* Stage 1 in v = -log(-s), s = log t: a term t^e switches on around
     * |s| ~ 1/e, so the activity of the path is spread evenly in v however
     * far apart the exponents are.  From v0, where every non-cell term is
     * below 1e-12, to v1, where every term is within 1e-8 of its t = 1
     * value; Newton at t = 1 finishes. */
    const double* e = E->cexp + (size_t)c * S->np;
    double emin = INFINITY, emax = 0.0;
    for (int q = 0; q < S->np; q++) {
        if (e[q] > 0.0 && e[q] < emin) emin = e[q];
        if (e[q] > emax) emax = e[q];
    }
    int r;
    if (!isfinite(emin)) {
        /* the cell is the whole system (a binomial system): its roots are
         * already the roots of G */
        T->stage = 1; T->e = e;
        trk_coef(T, INFINITY);
        r = trk_correct(T, xr, xi, 6, 1e-12, NULL) ? TRK_OK : TRK_FAIL;
        goto stage2;
    }
    {
    const double v0 = -log(-log(1e-12) / emin);
    const double v1 = log(emax * 1e8);
    T->stage = 1; T->e = e;
    trk_coef(T, v0);
    if (!trk_correct(T, xr, xi, 6, 1e-12, NULL)) return TRK_FAIL;
    double big = 1e16 * (1.0 + vnorm(xr, xi, n));
    r = trk_track(T, xr, xi, v0, v1, 0.5 * hscale, 4.0 * hscale, tol, big);
    if (r == TRK_OK) {
        trk_coef(T, INFINITY);
        if (!trk_correct(T, xr, xi, 6, tol, NULL)) r = TRK_FAIL;
    }
    }
stage2:
    if (r != TRK_OK) return r == TRK_DIVERGED ? TRK_FAIL : r;   /* G's roots are finite */
    /* Stage 2: (1 - s) gamma G + s F.  A path is given up as diverging
     * once |x| exceeds bigf times its start (the equations are scaled to
     * max |c| = 1): 1e8 in the first round, so a path to infinity costs
     * little, and 1e16 when it is tracked again, so a legitimately huge
     * root is still reached.  The verdict never makes an answer: a path
     * given up leaves the count short, and the certified engine decides. */
    T->stage = 2;
    double big = bigf * (1.0 + vnorm(xr, xi, n));
    return trk_track(T, xr, xi, 0.0, 1.0, 0.025 * hscale, 0.1 * hscale, tol, big);
}

int nsph_solve(GBPoly* const* F, int n, uint64_t* st, double same_tol, int64_t bezout,
               double** roots_out, int* nroots_out) {
    *roots_out = NULL; *nroots_out = 0;
    memset(&g_stats, 0, sizeof g_stats);
    g_stats.mixed_volume = -1;
    if (n < 1) { g_stats.outcome = NSPH_DECLINED; return 0; }
    const double t0 = mth_mono_seconds();
    bool shift = ph_need_shift(F, n);
    g_stats.affine = shift;
    PhSys S;
    if (!phs_build(F, n, shift, true, st, &S)) { g_stats.outcome = NSPH_DECLINED; return 0; }
    Enum E;
    int relifts = 0;
    int64_t mv = ph_mixed_volume_of(&S, st, true, &E, &relifts);
    g_stats.relifts = relifts;
    g_stats.lps = E.lps;
    g_stats.t_cells = mth_mono_seconds() - t0;
    if (mv < 0) {
        bool to = E.timeout;
        en_free(&E); phs_free(&S);
        g_stats.outcome = to ? NSPH_TIMEOUT : NSPH_DECLINED;
        return to ? -1 : 0;
    }
    g_stats.mixed_volume = mv;
    g_stats.cells = E.ncell;
    if (mv >= bezout) {                 /* no fewer paths than total degree */
        en_free(&E); phs_free(&S);
        g_stats.outcome = NSPH_NO_GAIN;
        return 0;
    }
    if (mv == 0 || (uint64_t)mv > (uint64_t)INT32_MAX) {
        en_free(&E); phs_free(&S);
        g_stats.outcome = mv == 0 ? NSPH_ZERO_BOUND : NSPH_DECLINED;
        return 0;
    }
    const double t1 = mth_mono_seconds();
    const size_t P = (size_t)mv, nn = (size_t)n;
    double* y0r = (double*)malloc(sizeof(double) * P * nn);
    double* y0i = (double*)malloc(sizeof(double) * P * nn);
    double* er = (double*)malloc(sizeof(double) * P * nn);
    double* ei = (double*)malloc(sizeof(double) * P * nn);
    int64_t* cell = (int64_t*)malloc(sizeof(int64_t) * P);
    char* ok = (char*)calloc(P, 1);
    char* redo = (char*)malloc(P);
    int* par = (int*)malloc(sizeof(int) * P);
    PKey* key = (PKey*)malloc(sizeof(PKey) * P);
    {
        size_t at = 0;
        for (int64_t c = 0; c < E.ncell; c++) {
            cell_start(&S, E.cpair + (size_t)c * 2 * nn, E.cvol[c], y0r + at * nn, y0i + at * nn);
            for (int64_t k = 0; k < E.cvol[c]; k++) cell[at + (size_t)k] = c;
            at += (size_t)E.cvol[c];
        }
    }
    PhTrk T; trk_init(&T, &S);
    {
        double a = 2.0 * M_PI * ph_unif(st);
        T.gr = cos(a); T.gi = sin(a);
    }
    memset(redo, 1, P);
    int status = 0, clusters = 0, prev_clusters = -1;
    double tol = 1e-8, hscale = 1.0;
    for (int round = 0;; round++) {
        for (size_t p = 0; p < P; p++) {
            if (!redo[p]) continue;
            g_stats.paths++;
            int r = ph_path(&T, &E, cell[p], y0r + p * nn, y0i + p * nn, er + p * nn, ei + p * nn,
                            tol, hscale, round == 0 ? 1e8 : 1e16);
            if (r == TRK_TIMEOUT) { status = -1; goto out; }
            ok[p] = 0;
            if (r == TRK_OK) ok[p] = trk_polish(&T, er + p * nn, ei + p * nn) <= 0x1p-40;
        }
        size_t nk = 0;
        for (size_t p = 0; p < P; p++) {
            par[p] = (int)p;
            if (ok[p]) { key[nk].key = er[p * nn]; key[nk].p = (int)p; nk++; }
        }
        qsort(key, nk, sizeof(PKey), pkey_cmp);
        for (size_t a = 0; a < nk; a++) {
            int pa = key[a].p;
            double sa = hypot(er[(size_t)pa * nn], ei[(size_t)pa * nn]);
            double win = 2.0 * same_tol * (sa > 1.0 ? sa : 1.0) + 1e-300;
            for (size_t b = a + 1; b < nk && key[b].key - key[a].key <= win; b++) {
                int pb = key[b].p;
                double worst = 0.0;
                for (int i = 0; i < n && worst <= same_tol; i++) {
                    double dr = er[(size_t)pa * nn + i] - er[(size_t)pb * nn + i];
                    double di = ei[(size_t)pa * nn + i] - ei[(size_t)pb * nn + i];
                    double sy = hypot(er[(size_t)pb * nn + i], ei[(size_t)pb * nn + i]);
                    double rel = hypot(dr, di) / (sy > 1.0 ? sy : 1.0);
                    if (rel > worst) worst = rel;
                }
                if (worst <= same_tol) par[uf_find(par, pa)] = uf_find(par, pb);
            }
        }
        int* size = (int*)calloc(P, sizeof(int));
        for (size_t p = 0; p < P; p++) if (ok[p]) size[uf_find(par, (int)p)]++;
        clusters = 0;
        for (size_t p = 0; p < P; p++) if (ok[p] && uf_find(par, (int)p) == (int)p) clusters++;
        for (size_t p = 0; p < P; p++) redo[p] = !ok[p] || size[uf_find(par, (int)p)] > 1;
        free(size);
        if ((int64_t)clusters == mv) { status = 1; break; }
        if (clusters <= prev_clusters) break;          /* no progress */
        prev_clusters = clusters;
        tol *= 0.01; hscale *= 0.25;                   /* tighter round */
        if (tc_deadline_passed()) { status = -1; goto out; }
    }
    g_stats.distinct = clusters;
    if (status == 1) {
        *roots_out = (double*)malloc(sizeof(double) * 2 * P * nn);
        for (size_t p = 0; p < P; p++)
            for (size_t i = 0; i < nn; i++) {
                (*roots_out)[2 * (p * nn + i)] = er[p * nn + i];
                (*roots_out)[2 * (p * nn + i) + 1] = ei[p * nn + i];
            }
        *nroots_out = (int)P;
    }
out:
    g_stats.outcome = status == 1 ? NSPH_COMPLETE : status < 0 ? NSPH_TIMEOUT : NSPH_SHORT;
    g_stats.t_track = mth_mono_seconds() - t1;
    free(T.buf);
    free(y0r); free(y0i); free(er); free(ei); free(cell); free(ok); free(redo); free(par); free(key);
    en_free(&E);
    phs_free(&S);
    return status;
}
