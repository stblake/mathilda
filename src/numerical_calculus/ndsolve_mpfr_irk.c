/* Mathilda — NDSolve at WorkingPrecision > MachinePrecision: implicit
 * Runge-Kutta methods of every order.
 *
 * Coefficients.  The nodes are the roots of a Legendre combination on
 * [-1, 1] mapped to [0, 1]:
 *
 *   Gauss          P_s                    order 2s    collocation, C(s)
 *   Radau IIA      P_s - P_{s-1}  (c = 1) order 2s-1  collocation, C(s)
 *   Radau IA       P_s + P_{s-1}  (c = 0) order 2s-1  D(s)
 *   Lobatto IIIA   (1 - x^2) P'_{s-1}     order 2s-2  collocation, C(s)
 *   Lobatto IIIB                          order 2s-2  D(s)
 *   Lobatto IIIC                          order 2s-2  a_i1 = b_1 and C(s-1)
 *
 * The Legendre polynomials are built with exact rational coefficients, their
 * roots are bracketed in double and polished by Newton's method in MPFR at
 * the working precision plus guard bits; b solves B(s) and A solves the
 * simplifying assumptions above (Vandermonde systems in MPFR).  No
 * coefficient is a double.
 *
 * Step.  The stage increments Z_i = Y_i - y0 solve
 *     Z - h (A (x) I) F(Z) = 0,  F_i = f(t + c_i h, y0 + Z_i)
 * by simplified Newton with the MPFR matrix I - h A (x) J (J at the step's
 * start, LU once per step size); y1 = y0 + sum d_i Z_i with d = A^-T b when
 * A is invertible (stiffly accurate for Radau IIA, Lobatto IIIC), else
 * y0 + h sum b_i F_i.  The local error is estimated by step doubling: an
 * embedded formula from s stages has order s + 1 at most, which at 50 digits
 * would cost an s-stage Gauss method of order 2s dozens of times its proper
 * step count; the doubled step is estimated to the method's full order for
 * three solves, one Jacobian and two factorisations. */
#include "ndsolve_mpfr_internal.h"

#ifdef USE_MPFR
#include "ndsolve_events.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>

/* ------------------------------------------------------ coefficients */

/* Monomial coefficients (exact) of the node polynomial on [-1, 1]. */
static int irk_node_poly(MpIrkFamily fam, int s, mpq_t** out) {
    int n = s + 1;
    mpq_t* P = malloc(sizeof(mpq_t) * (size_t)(n + 1) * (size_t)(n + 1));   /* P_k, k = 0..n */
    for (int i = 0; i < (n + 1) * (n + 1); i++) mpq_init(P[i]);
#define PK(k, j) P[(size_t)(k) * (size_t)(n + 1) + (size_t)(j)]
    mpq_set_ui(PK(0, 0), 1, 1);
    if (n >= 1) mpq_set_ui(PK(1, 1), 1, 1);
    mpq_t a, b; mpq_init(a); mpq_init(b);
    for (int k = 1; k < n; k++) {
        /* (k+1) P_{k+1} = (2k+1) x P_k - k P_{k-1} */
        for (int j = 0; j <= k + 1; j++) {
            mpq_set_ui(a, 0, 1);
            if (j >= 1) { mpq_set_ui(b, (unsigned long)(2 * k + 1), 1); mpq_mul(a, b, PK(k, j - 1)); }
            mpq_set_ui(b, (unsigned long)k, 1); mpq_mul(b, b, PK(k - 1, j));
            mpq_sub(a, a, b);
            mpq_set_ui(b, 1, (unsigned long)(k + 1));
            mpq_mul(PK(k + 1, j), a, b);
        }
    }
    int deg = s;
    mpq_t* Q = malloc(sizeof(mpq_t) * (size_t)(s + 1));
    for (int j = 0; j <= s; j++) mpq_init(Q[j]);
    switch (fam) {
    case MPI_GAUSS:
        for (int j = 0; j <= s; j++) mpq_set(Q[j], PK(s, j));
        break;
    case MPI_RADAU_IIA:
        for (int j = 0; j <= s; j++) mpq_sub(Q[j], PK(s, j), PK(s - 1, j));
        break;
    case MPI_RADAU_IA:
        for (int j = 0; j <= s; j++) mpq_add(Q[j], PK(s, j), PK(s - 1, j));
        break;
    default: {
        /* (1 - x^2) P'_{s-1} */
        mpq_t* dP = malloc(sizeof(mpq_t) * (size_t)(s + 1));
        for (int j = 0; j <= s; j++) mpq_init(dP[j]);
        for (int j = 1; j <= s - 1; j++) { mpq_set_ui(b, (unsigned long)j, 1); mpq_mul(dP[j - 1], b, PK(s - 1, j)); }
        for (int j = 0; j <= s; j++) {
            if (j <= s - 2) mpq_add(Q[j], Q[j], dP[j]);
            if (j >= 2) mpq_sub(Q[j], Q[j], dP[j - 2]);
        }
        for (int j = 0; j <= s; j++) mpq_clear(dP[j]);
        free(dP);
    }
    }
#undef PK
    mpq_clear(a); mpq_clear(b);
    for (int i = 0; i < (n + 1) * (n + 1); i++) mpq_clear(P[i]);
    free(P);
    *out = Q;
    return deg;
}

static void poly_eval_d(const double* q, int deg, double x, double* v) {
    double r = q[deg];
    for (int j = deg - 1; j >= 0; j--) r = r * x + q[j];
    *v = r;
}

/* The s nodes c_1 < ... < c_s at `bits`. */
static bool irk_nodes(MpIrkFamily fam, int s, mpfr_t* c, long bits) {
    mpq_t* Q;
    int deg = irk_node_poly(fam, s, &Q);
    double* qd = malloc(sizeof(double) * (size_t)(deg + 1));
    mpfr_t* qm = mp_vec((size_t)(deg + 1), bits);
    for (int j = 0; j <= deg; j++) { qd[j] = mpq_get_d(Q[j]); mpfr_set_q(qm[j], Q[j], MPFR_RNDN); }
    /* bracket in double on a theta grid (the roots are near-uniform in
     * theta = arccos x); the endpoint roots of Radau / Lobatto are exact */
    int found = 0;
    int NG = 64 * s + 64;
    double* xs = malloc(sizeof(double) * (size_t)(s + 2));
    double* xv = malloc(sizeof(double) * (size_t)(NG + 1));
    double* fv = malloc(sizeof(double) * (size_t)(NG + 1));
    double scale = 0.0;
    for (int g = 0; g <= NG; g++) {
        xv[g] = g == 0 ? 1.0 : g == NG ? -1.0 : cos(3.14159265358979323846 * (double)g / (double)NG);
        poly_eval_d(qd, deg, xv[g], &fv[g]);
        if (fabs(fv[g]) > scale) scale = fabs(fv[g]);
    }
    bool r1 = fabs(fv[0]) <= 1e-9 * scale, rm1 = fabs(fv[NG]) <= 1e-9 * scale;
    if (r1) { xs[found++] = 1.0; fv[0] = fv[1]; }
    if (rm1) fv[NG] = fv[NG - 1];
    for (int g = 1; g <= NG && found < s; g++) {
        if ((fv[g - 1] < 0.0) == (fv[g] < 0.0)) continue;
        double lo = xv[g], hi = xv[g - 1], flo = fv[g];
        for (int it = 0; it < 80; it++) {
            double m = 0.5 * (lo + hi), fm;
            poly_eval_d(qd, deg, m, &fm);
            if ((fm < 0.0) == (flo < 0.0)) { lo = m; flo = fm; } else hi = m;
        }
        xs[found++] = 0.5 * (lo + hi);
    }
    if (rm1 && found < s) xs[found++] = -1.0;
    free(xv); free(fv);
    bool ok = (found == s);
    mpfr_t x, v, dv, step; mpfr_inits2(bits, x, v, dv, step, (mpfr_ptr)0);
    for (int i = 0; i < found && ok; i++) {
        if (xs[i] == 1.0 || xs[i] == -1.0) { mpfr_set_d(x, xs[i], MPFR_RNDN); }
        else {
            mpfr_set_d(x, xs[i], MPFR_RNDN);
            for (int it = 0; it < 200; it++) {
                mpfr_set(v, qm[deg], MPFR_RNDN); mpfr_set_zero(dv, 1);
                for (int j = deg - 1; j >= 0; j--) {
                    mpfr_fma(dv, dv, x, v, MPFR_RNDN);
                    mpfr_fma(v, v, x, qm[j], MPFR_RNDN);
                }
                if (mpfr_zero_p(dv)) { ok = false; break; }
                mpfr_div(step, v, dv, MPFR_RNDN);
                mpfr_sub(x, x, step, MPFR_RNDN);
                if (mpfr_zero_p(step) || mpfr_get_exp(step) < mpfr_get_exp(x) - (mpfr_exp_t)bits + 2) break;
            }
        }
        /* c = (x + 1)/2, stored ascending (xs is descending) */
        mpfr_add_ui(c[s - 1 - i], x, 1, MPFR_RNDN);
        mpfr_div_2ui(c[s - 1 - i], c[s - 1 - i], 1, MPFR_RNDN);
    }
    mpfr_clears(x, v, dv, step, (mpfr_ptr)0);
    for (int j = 0; j <= deg; j++) mpq_clear(Q[j]);
    free(Q); free(qd); free(xs);
    mp_vec_free(qm, (size_t)(deg + 1));
    return ok;
}

/* Solve the n x n system M x = r (row-major, destroyed) in MPFR. */
static bool mp_solve_small(size_t n, mpfr_t* M, mpfr_t* r, long bits) {
    MpLU F; mp_lu_init(&F, n, bits);
    for (size_t i = 0; i < n * n; i++) mpfr_set(F.a[i], M[i], MPFR_RNDN);
    bool ok = mp_lu_factor(&F);
    if (ok) mp_lu_solve(&F, r);
    mp_lu_clear(&F);
    return ok;
}

typedef struct { int s, order; mpfr_t *c, *a, *b, *dw; bool a_inv; } IrkTab;

static bool irk_tab_init(IrkTab* T, MpIrkFamily fam, int s, long bits) {
    long wb = bits + 4L * s + 32;     /* Vandermonde conditioning */
    size_t S = (size_t)s;
    T->s = s;
    T->order = fam == MPI_GAUSS ? 2 * s : (fam == MPI_RADAU_IIA || fam == MPI_RADAU_IA) ? 2 * s - 1 : 2 * s - 2;
    T->c = mp_vec(S, bits); T->b = mp_vec(S, bits); T->a = mp_vec(S * S, bits); T->dw = mp_vec(S, bits);
    mpfr_t* c = mp_vec(S, wb);
    mpfr_t* b = mp_vec(S, wb);
    mpfr_t* M = mp_vec(S * S, wb);
    mpfr_t* r = mp_vec(S, wb);
    mpfr_t* A = mp_vec(S * S, wb);
    mpfr_t p; mpfr_init2(p, wb);
    bool ok = irk_nodes(fam, s, c, wb);
    /* B(s): sum_j b_j c_j^(k-1) = 1/k */
    if (ok) {
        for (int k = 0; k < s; k++) {
            for (int j = 0; j < s; j++) mpfr_pow_ui(M[k*s + j], c[j], (unsigned long)k, MPFR_RNDN);
            mpfr_set_ui(b[k], 1, MPFR_RNDN); mpfr_div_ui(b[k], b[k], (unsigned long)(k + 1), MPFR_RNDN);
        }
        ok = mp_solve_small(S, M, b, wb);
    }
    if (ok && (fam == MPI_GAUSS || fam == MPI_RADAU_IIA || fam == MPI_LOBATTO_IIIA)) {
        /* C(s): row i: sum_j a_ij c_j^(k-1) = c_i^k / k */
        for (int i = 0; i < s && ok; i++) {
            for (int k = 0; k < s; k++) {
                for (int j = 0; j < s; j++) mpfr_pow_ui(M[k*s + j], c[j], (unsigned long)k, MPFR_RNDN);
                mpfr_pow_ui(r[k], c[i], (unsigned long)(k + 1), MPFR_RNDN);
                mpfr_div_ui(r[k], r[k], (unsigned long)(k + 1), MPFR_RNDN);
            }
            ok = mp_solve_small(S, M, r, wb);
            for (int j = 0; j < s; j++) mpfr_set(A[i*s + j], r[j], MPFR_RNDN);
        }
    } else if (ok && (fam == MPI_RADAU_IA || fam == MPI_LOBATTO_IIIB)) {
        /* D(s): column j: sum_i b_i c_i^(k-1) a_ij = b_j (1 - c_j^k) / k */
        for (int j = 0; j < s && ok; j++) {
            for (int k = 0; k < s; k++) {
                for (int i = 0; i < s; i++) {
                    mpfr_pow_ui(M[k*s + i], c[i], (unsigned long)k, MPFR_RNDN);
                    mpfr_mul(M[k*s + i], M[k*s + i], b[i], MPFR_RNDN);
                }
                mpfr_pow_ui(p, c[j], (unsigned long)(k + 1), MPFR_RNDN);
                mpfr_ui_sub(p, 1, p, MPFR_RNDN);
                mpfr_mul(p, p, b[j], MPFR_RNDN);
                mpfr_div_ui(r[k], p, (unsigned long)(k + 1), MPFR_RNDN);
            }
            ok = mp_solve_small(S, M, r, wb);
            for (int i = 0; i < s; i++) mpfr_set(A[i*s + j], r[i], MPFR_RNDN);
        }
    } else if (ok) {
        /* Lobatto IIIC: a_i1 = b_1, and C(s-1) for a_i2..a_is */
        for (int i = 0; i < s && ok; i++) {
            size_t m = S - 1;
            mpfr_t* Mm = mp_vec(m * m, wb);
            mpfr_t* rm = mp_vec(m, wb);
            for (int k = 0; k < s - 1; k++) {
                for (int j = 1; j < s; j++) mpfr_pow_ui(Mm[(size_t)k*m + (size_t)(j - 1)], c[j], (unsigned long)k, MPFR_RNDN);
                mpfr_pow_ui(rm[k], c[i], (unsigned long)(k + 1), MPFR_RNDN);
                mpfr_div_ui(rm[k], rm[k], (unsigned long)(k + 1), MPFR_RNDN);
                if (k == 0) mpfr_sub(rm[k], rm[k], b[0], MPFR_RNDN);   /* c_1 = 0 */
            }
            ok = mp_solve_small(m, Mm, rm, wb);
            mpfr_set(A[i*s + 0], b[0], MPFR_RNDN);
            for (int j = 1; j < s; j++) mpfr_set(A[i*s + j], rm[j - 1], MPFR_RNDN);
            mp_vec_free(Mm, m * m); mp_vec_free(rm, m);
        }
    }
    /* d = A^-T b (y1 = y0 + d . Z) when A is invertible */
    T->a_inv = false;
    if (ok && fam != MPI_LOBATTO_IIIA && fam != MPI_LOBATTO_IIIB) {
        for (int i = 0; i < s; i++) for (int j = 0; j < s; j++) mpfr_set(M[i*s + j], A[j*s + i], MPFR_RNDN);
        for (int j = 0; j < s; j++) mpfr_set(r[j], b[j], MPFR_RNDN);
        if (mp_solve_small(S, M, r, wb)) {
            T->a_inv = true;
            for (int j = 0; j < s; j++) mpfr_set(T->dw[j], r[j], MPFR_RNDN);
        }
    }
    for (int i = 0; i < s; i++) { mpfr_set(T->c[i], c[i], MPFR_RNDN); mpfr_set(T->b[i], b[i], MPFR_RNDN); }
    for (size_t i = 0; i < S * S; i++) mpfr_set(T->a[i], A[i], MPFR_RNDN);
    mp_vec_free(c, S); mp_vec_free(b, S); mp_vec_free(M, S * S); mp_vec_free(r, S); mp_vec_free(A, S * S);
    mpfr_clear(p);
    return ok;
}

static void irk_tab_clear(IrkTab* T) {
    size_t S = (size_t)T->s;
    mp_vec_free(T->c, S); mp_vec_free(T->b, S); mp_vec_free(T->a, S * S); mp_vec_free(T->dw, S);
}

/* ------------------------------------------------------------- the step */
typedef struct {
    MpCtx* C; IrkTab T;
    size_t n;                  /* s*d */
    mpfr_t *Z, *F, *G, *Ys, *J, *f0, *Ym, *Yf;
    MpLU lu;                   /* I - h A (x) J */
    mpfr_t hlu;                /* the h it was factored for (0: none) */
    bool jac_ok;
    mpfr_t ts, tmp;
    int maxit;
    long nnewt;
} Irk;

static bool irk_factor(Irk* X, const mpfr_t h) {
    if (mpfr_equal_p(X->hlu, h)) return true;
    size_t d = X->C->d, s = (size_t)X->T.s, n = X->n;
    for (size_t I = 0; I < n; I++)
        for (size_t K = 0; K < n; K++) {
            size_t i = I / d, p = I % d, k = K / d, q = K % d;
            mpfr_ptr m = X->lu.a[I*n + K];
            mpfr_mul(m, X->T.a[i*s + k], X->J[p*d + q], MPFR_RNDN);
            mpfr_mul(m, m, h, MPFR_RNDN);
            mpfr_neg(m, m, MPFR_RNDN);
            if (I == K) mpfr_add_ui(m, m, 1, MPFR_RNDN);
        }
    X->C->nlu++;
    if (!mp_lu_factor(&X->lu)) { mpfr_set_zero(X->hlu, 1); return false; }
    mpfr_set(X->hlu, h, MPFR_RNDN);
    return true;
}

/* F_i = f(t + c_i h, Y + Z_i) for all stages */
static bool irk_stages(Irk* X, const mpfr_t t, mpfr_t* Y, const mpfr_t h) {
    size_t d = X->C->d, s = (size_t)X->T.s;
    for (size_t i = 0; i < s; i++) {
        for (size_t p = 0; p < d; p++) mpfr_add(X->Ys[p], Y[p], X->Z[i*d + p], MPFR_RNDN);
        mpfr_fma(X->ts, X->T.c[i], h, t, MPFR_RNDN);
        if (!mpc_rhs(X->C, X->ts, X->Ys, &X->F[i*d])) return false;
    }
    return true;
}

/* One IRK step (t, Y) -> Yn by h; J must be valid (the step's start). */
static bool irk_solve(Irk* X, const mpfr_t t, mpfr_t* Y, const mpfr_t h, mpfr_t* Yn) {
    MpCtx* C = X->C;
    size_t d = C->d, s = (size_t)X->T.s, n = X->n;
    if (!irk_factor(X, h)) return false;
    for (size_t I = 0; I < n; I++) mpfr_set_zero(X->Z[I], 1);
    /* a good start for a non-stiff step: Z_i = h c_i f0 */
    for (size_t i = 0; i < s; i++)
        for (size_t p = 0; p < d; p++) {
            mpfr_mul(X->Z[i*d + p], X->T.c[i], h, MPFR_RNDN);
            mpfr_mul(X->Z[i*d + p], X->Z[i*d + p], X->f0[p], MPFR_RNDN);
        }
    double prev = 0.0;
    bool conv = false;
    for (int it = 0; it < X->maxit; it++) {
        if (!irk_stages(X, t, Y, h)) return false;
        X->nnewt++;
        /* G = -(Z - h (A (x) I) F) */
        for (size_t i = 0; i < s; i++)
            for (size_t p = 0; p < d; p++) {
                mpfr_ptr g = X->G[i*d + p];
                mpfr_set_zero(g, 1);
                for (size_t k = 0; k < s; k++) mpfr_fma(g, X->T.a[i*s + k], X->F[k*d + p], g, MPFR_RNDN);
                mpfr_mul(g, g, h, MPFR_RNDN);
                mpfr_sub(g, g, X->Z[i*d + p], MPFR_RNDN);
            }
        mp_lu_solve(&X->lu, X->G);
        double nrm = 0.0;
        for (size_t i = 0; i < s; i++) {
            double e = mpc_err(C, &X->G[i*d], Y, NULL);
            if (e > nrm) nrm = e;
        }
        for (size_t I = 0; I < n; I++) mpfr_add(X->Z[I], X->Z[I], X->G[I], MPFR_RNDN);
        if (nrm <= 1e-3 || (it > 0 && prev > 0.0 && nrm / prev < 1.0
                            && nrm * (nrm / prev) / (1.0 - nrm / prev) <= 1e-3)) { conv = true; break; }
        if (it > 1 && nrm > prev) break;     /* diverging */
        prev = nrm;
    }
    if (!conv) return false;
    if (X->T.a_inv) {
        for (size_t p = 0; p < d; p++) {
            mpfr_set(Yn[p], Y[p], MPFR_RNDN);
            for (size_t i = 0; i < s; i++) mpfr_fma(Yn[p], X->T.dw[i], X->Z[i*d + p], Yn[p], MPFR_RNDN);
        }
    } else {
        if (!irk_stages(X, t, Y, h)) return false;
        for (size_t p = 0; p < d; p++) {
            mpfr_set_zero(X->tmp, 1);
            for (size_t i = 0; i < s; i++) mpfr_fma(X->tmp, X->T.b[i], X->F[i*d + p], X->tmp, MPFR_RNDN);
            mpfr_fma(Yn[p], X->tmp, h, Y[p], MPFR_RNDN);
        }
    }
    for (size_t p = 0; p < d; p++) if (!mpfr_number_p(Yn[p])) return false;
    return true;
}

typedef struct { Irk* X; mpfr_ptr ta; mpfr_t* Ya; mpfr_ptr h; } IrkAdv;
static bool irk_advance(void* ctx, const mpfr_t s, mpfr_t* Ys) {
    IrkAdv* a = (IrkAdv*)ctx;
    mpfr_sub(a->h, s, a->ta, MPFR_RNDN);
    if (mpfr_zero_p(a->h)) { for (size_t i = 0; i < a->X->C->d; i++) mpfr_set(Ys[i], a->Ya[i], MPFR_RNDN); return true; }
    return irk_solve(a->X, a->ta, a->Ya, a->h, Ys);
}

int mp_irk_default_stages(MpIrkFamily fam, double D) {
    /* Automatic order: about 0.6 times the goal digits, plus 4 */
    int ord = (int)ceil(D * 0.6) + 4;
    if (ord < 6) ord = 6;
    if (ord > 24) ord = 24;
    if (fam == MPI_GAUSS) return (ord + 1) / 2;
    if (fam == MPI_RADAU_IIA || fam == MPI_RADAU_IA) return (ord + 2) / 2;
    return (ord + 3) / 2;
}

int mp_irk_order(MpIrkFamily fam, int s) {
    return fam == MPI_GAUSS ? 2 * s : (fam == MPI_RADAU_IIA || fam == MPI_RADAU_IA) ? 2 * s - 1 : 2 * s - 2;
}

static bool irk_init(Irk* X, MpCtx* C, MpIrkFamily fam, int stages) {
    size_t d = C->d;
    long bits = C->bits;
    int minst = (fam == MPI_GAUSS || fam == MPI_RADAU_IIA || fam == MPI_RADAU_IA) ? 1 : 2;
    if (stages < minst) stages = minst;
    memset(X, 0, sizeof *X);
    X->C = C;
    if (!irk_tab_init(&X->T, fam, stages, bits)) { irk_tab_clear(&X->T); return false; }
    size_t n = (size_t)stages * d;
    X->n = n;
    X->Z = mp_vec(n, bits); X->F = mp_vec(n, bits); X->G = mp_vec(n, bits);
    X->Ys = mp_vec(d, bits); X->J = mp_vec(d * d, bits); X->f0 = mp_vec(d, bits);
    X->Ym = mp_vec(d, bits); X->Yf = mp_vec(d, bits);
    mp_lu_init(&X->lu, n, bits);
    mpfr_inits2(bits, X->hlu, X->ts, X->tmp, (mpfr_ptr)0);
    mpfr_set_zero(X->hlu, 1);
    X->maxit = 10 + (int)(C->tol.digits / 4.0);
    return true;
}

static void irk_clear(Irk* X) {
    size_t d = X->C->d, n = X->n;
    irk_tab_clear(&X->T);
    mp_vec_free(X->Z, n); mp_vec_free(X->F, n); mp_vec_free(X->G, n);
    mp_vec_free(X->Ys, d); mp_vec_free(X->J, d * d); mp_vec_free(X->f0, d);
    mp_vec_free(X->Ym, d); mp_vec_free(X->Yf, d);
    mp_lu_clear(&X->lu);
    mpfr_clears(X->hlu, X->ts, X->tmp, (mpfr_ptr)0);
}

/* Would one doubled step of the method from (t, Y) by H meet the
 * tolerance?  (The automatic driver's stiffness test.) */
bool mp_irk_trial(MpCtx* C, MpIrkFamily fam, int stages, const mpfr_t t, mpfr_t* Y, double H) {
    Irk X;
    if (!irk_init(&X, C, fam, stages)) return false;
    size_t d = C->d;
    long bits = C->bits;
    mpfr_t h, h2, th; mpfr_inits2(bits, h, h2, th, (mpfr_ptr)0);
    mpfr_t* Yn = mp_vec(d, bits);
    mpfr_t* E = mp_vec(d, bits);
    bool ok = mpc_rhs(C, t, Y, X.f0) && mpc_jac(C, t, Y, X.f0, X.J, NULL);
    double err = HUGE_VAL;
    if (ok) {
        mpfr_set_d(h, H, MPFR_RNDN);
        mpfr_div_2ui(h2, h, 1, MPFR_RNDN);
        mpfr_add(th, t, h2, MPFR_RNDN);
        ok = irk_solve(&X, t, Y, h, X.Yf) && irk_solve(&X, t, Y, h2, X.Ym)
          && irk_solve(&X, th, X.Ym, h2, Yn);
    }
    if (ok) {
        double dbl = 1.0 / (ldexp(1.0, X.T.order) - 1.0);
        for (size_t i = 0; i < d; i++) {
            mpfr_sub(E[i], Yn[i], X.Yf[i], MPFR_RNDN);
            mpfr_mul_d(E[i], E[i], dbl, MPFR_RNDN);
        }
        err = mpc_err(C, E, Y, Yn);
    }
    mp_vec_free(Yn, d); mp_vec_free(E, d);
    mpfr_clears(h, h2, th, (mpfr_ptr)0);
    irk_clear(&X);
    return ok && err <= 1.0;
}

NdStatus mp_irk_dir(MpCtx* C, MpSol* sol, MpIrkFamily fam, int stages,
                    const mpfr_t t0, mpfr_t* Y0, const mpfr_t target, int64_t* budget) {
    NdProblem* P = C->P;
    size_t d = C->d;
    long bits = C->bits;
    int cmp0 = mpfr_cmp(target, t0);
    if (cmp0 == 0) return ND_OK;
    double dir = cmp0 > 0 ? 1.0 : -1.0;
    double span = fabs(P->tmax - P->tmin);
    Irk X;
    if (!irk_init(&X, C, fam, stages)) return ND_ERR_SAMPLE;
    size_t n = X.n;

    mpfr_t* Y = mp_vec(d, bits);   mpfr_t* Yn = mp_vec(d, bits);
    mpfr_t* E = mp_vec(d, bits);
    mpfr_t* Yev = mp_vec(d, bits); mpfr_t* Yr = mp_vec(d, bits);
    mpfr_t t, h, h2, th, rem, tb, te, hev;
    mpfr_inits2(bits, t, h, h2, th, rem, tb, te, hev, (mpfr_ptr)0);
    mpfr_set(t, t0, MPFR_RNDN);
    for (size_t i = 0; i < d; i++) mpfr_set(Y[i], Y0[i], MPFR_RNDN);
    NdStatus st = ND_OK;
    int p = X.T.order;
    double dbl = 1.0 / (ldexp(1.0, p) - 1.0);
    if (!mpc_rhs(C, t, Y, X.f0)) { st = ND_ERR_SAMPLE; goto out; }
    double hcur = mpc_initial_step(C, t, Y, X.f0, p, span);
    double hcap = mpc_step_cap(C);
    if (P->events) nd_events_begin_mp(P, t0, Y0, bits);
    int nfail = 0;
    for (;;) {
        mpfr_sub(rem, target, t, MPFR_RNDN);
        double remd = mpfr_get_d(rem, MPFR_RNDN);
        if (mpfr_zero_p(rem) || dir * remd <= 0.0) break;
        remd = fabs(remd);
        double hm = hcur < hcap ? hcur : hcap;
        double tscale = fabs(mpfr_get_d(t, MPFR_RNDN)) + span;
        if (!(hm > tscale * ldexp(1.0, -(int)C->ubits + 8))) { st = nfail > 3 ? ND_ERR_NONCONV : ND_ERR_STEPSIZE; break; }
        if (--(*budget) < 0) { st = ND_ERR_MAXSTEPS; break; }
        bool last = hm >= remd;
        if (last) mpfr_set(h, rem, MPFR_RNDN); else mpfr_set_d(h, dir * hm, MPFR_RNDN);
        double hd = fabs(mpfr_get_d(h, MPFR_RNDN));
        if (!X.jac_ok) {
            if (!mpc_jac(C, t, Y, X.f0, X.J, NULL)) { st = ND_ERR_SAMPLE; break; }
            X.jac_ok = true; mpfr_set_zero(X.hlu, 1);
        }
        /* full step, then two half steps */
        mpfr_div_2ui(h2, h, 1, MPFR_RNDN);
        mpfr_add(th, t, h2, MPFR_RNDN);
        bool ok = irk_solve(&X, t, Y, h, X.Yf)
               && irk_solve(&X, t, Y, h2, X.Ym)
               && irk_solve(&X, th, X.Ym, h2, Yn);
        if (!ok) { hcur = 0.5 * hd; nfail++; C->nrej++; continue; }
        nfail = 0;
        for (size_t i = 0; i < d; i++) {
            mpfr_sub(E[i], Yn[i], X.Yf[i], MPFR_RNDN);
            mpfr_mul_d(E[i], E[i], dbl, MPFR_RNDN);
        }
        double err = mpc_err(C, E, Y, Yn);
        if (err > 1.0) {
            double fac = 0.9 * pow(err, -1.0 / (p + 1));
            if (fac < 0.2) fac = 0.2;
            if (fac > 0.9) fac = 0.9;
            hcur = hd * fac; C->nrej++;
            continue;
        }
        if (last) mpfr_set(tb, target, MPFR_RNDN); else mpfr_add(tb, t, h, MPFR_RNDN);
        int ev = -1;
        if (P->events) {
            IrkAdv a = { &X, t, Y, hev };
            ev = nd_events_locate_mp(P, t, Y, tb, Yn, irk_advance, &a, te, Yev, bits, C->ubits);
            if (ev >= 0) {
                mpfr_set(tb, te, MPFR_RNDN);
                for (size_t i = 0; i < d; i++) mpfr_set(Yn[i], Yev[i], MPFR_RNDN);
            }
        }
        mpfr_set(t, tb, MPFR_RNDN);
        for (size_t i = 0; i < d; i++) mpfr_set(Y[i], Yn[i], MPFR_RNDN);
        X.jac_ok = false;
        if (!mpc_rhs(C, t, Y, X.f0)) { st = ND_ERR_SAMPLE; break; }
        if (!mpc_push(C, sol, t, Y, X.f0)) { st = ND_ERR_SAMPLE; break; }
        mpc_step_monitor(C, t, Y);
        if (ev >= 0) {
            unsigned fl = nd_events_fire_mp(P, ev, t, Y, Yr, bits);
            if (fl & ND_EVF_STOP) break;
            if (fl & ND_EVF_RESET) {
                for (size_t i = 0; i < d; i++) mpfr_set(Y[i], Yr[i], MPFR_RNDN);
                if (!mpc_rhs(C, t, Y, X.f0) || !mpc_push(C, sol, t, Y, X.f0)) { st = ND_ERR_SAMPLE; break; }
                mpsol_order_jump(sol, (int)dir);
            }
            continue;
        }
        double fac = err > 0.0 ? 0.9 * pow(err, -1.0 / (p + 1)) : 4.0;
        if (fac < 0.2) fac = 0.2;
        if (fac > 4.0) fac = 4.0;
        if (!(last && fac * hd < hm)) hcur = fac * hd;
    }
out:
    (void)n;
    irk_clear(&X);
    mp_vec_free(Y, d); mp_vec_free(Yn, d); mp_vec_free(E, d);
    mp_vec_free(Yev, d); mp_vec_free(Yr, d);
    mpfr_clears(t, h, h2, th, rem, tb, te, hev, (mpfr_ptr)0);
    return st;
}

#endif /* USE_MPFR */
