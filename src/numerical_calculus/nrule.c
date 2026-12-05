/*
 * nrule.c — Gauss–Kronrod, Lobatto–Kronrod, Clenshaw–Curtis and Newton–Cotes
 *           panel rules of any order (see nrule.h for the construction).
 */
#include "nrule.h"

#include <math.h>
#include <stdlib.h>
#include <string.h>

#ifdef MATHILDA_THREADS
#  include <pthread.h>
#endif

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ------------------------------------------------------------------ *
 *  Scalar arithmetic: MPFR at the build precision, else double        *
 * ------------------------------------------------------------------ *
 * The construction is written once against this small interface.  Without
 * MPFR it runs in double, which is accurate to a few ulps for the node counts
 * accepted (the weight systems are Legendre-Vandermonde systems, well
 * conditioned at Gauss-type and Chebyshev nodes). */
#ifdef USE_MPFR
typedef struct { mpfr_t v; } NrS;
#define R_ MPFR_RNDN
static void s_init(NrS* a, long p)                   { mpfr_init2(a->v, (mpfr_prec_t)p); mpfr_set_zero(a->v, 1); }
static void s_clear(NrS* a)                          { mpfr_clear(a->v); }
static void s_set(NrS* r, const NrS* a)              { mpfr_set(r->v, a->v, R_); }
static void s_set_d(NrS* r, double d)                { mpfr_set_d(r->v, d, R_); }
static void s_set_si(NrS* r, long i)                 { mpfr_set_si(r->v, i, R_); }
static void s_add(NrS* r, const NrS* a, const NrS* b) { mpfr_add(r->v, a->v, b->v, R_); }
static void s_sub(NrS* r, const NrS* a, const NrS* b) { mpfr_sub(r->v, a->v, b->v, R_); }
static void s_mul(NrS* r, const NrS* a, const NrS* b) { mpfr_mul(r->v, a->v, b->v, R_); }
static void s_div(NrS* r, const NrS* a, const NrS* b) { mpfr_div(r->v, a->v, b->v, R_); }
static void s_mul_si(NrS* r, const NrS* a, long k)   { mpfr_mul_si(r->v, a->v, k, R_); }
static void s_div_si(NrS* r, const NrS* a, long k)   { mpfr_div_si(r->v, a->v, k, R_); }
static void s_neg(NrS* r, const NrS* a)              { mpfr_neg(r->v, a->v, R_); }
static double s_get_d(const NrS* a)                  { return mpfr_get_d(a->v, R_); }
static int  s_sgn(const NrS* a)                      { return mpfr_sgn(a->v); }
static int  s_cmpabs(const NrS* a, const NrS* b)     { return mpfr_cmpabs(a->v, b->v); }
/* cos(k pi / N) */
static void s_cospi(NrS* r, long k, long N) {
    mpfr_const_pi(r->v, R_);
    mpfr_mul_si(r->v, r->v, k, R_);
    mpfr_div_si(r->v, r->v, N, R_);
    mpfr_cos(r->v, r->v, R_);
}
/* |a| <= 2^-e (a tolerance test for Newton steps) */
static bool s_tiny(const NrS* a, long e) {
    return mpfr_zero_p(a->v) || (long)mpfr_get_exp(a->v) <= -e;
}
#else
typedef struct { double v; } NrS;
static void s_init(NrS* a, long p)                   { (void)p; a->v = 0.0; }
static void s_clear(NrS* a)                          { (void)a; }
static void s_set(NrS* r, const NrS* a)              { r->v = a->v; }
static void s_set_d(NrS* r, double d)                { r->v = d; }
static void s_set_si(NrS* r, long i)                 { r->v = (double)i; }
static void s_add(NrS* r, const NrS* a, const NrS* b) { r->v = a->v + b->v; }
static void s_sub(NrS* r, const NrS* a, const NrS* b) { r->v = a->v - b->v; }
static void s_mul(NrS* r, const NrS* a, const NrS* b) { r->v = a->v * b->v; }
static void s_div(NrS* r, const NrS* a, const NrS* b) { r->v = a->v / b->v; }
static void s_mul_si(NrS* r, const NrS* a, long k)   { r->v = a->v * (double)k; }
static void s_div_si(NrS* r, const NrS* a, long k)   { r->v = a->v / (double)k; }
static void s_neg(NrS* r, const NrS* a)              { r->v = -a->v; }
static double s_get_d(const NrS* a)                  { return a->v; }
static int  s_sgn(const NrS* a)                      { return (a->v > 0) - (a->v < 0); }
static int  s_cmpabs(const NrS* a, const NrS* b)     { double x = fabs(a->v), y = fabs(b->v); return (x > y) - (x < y); }
static void s_cospi(NrS* r, long k, long N)          { r->v = cos(M_PI * (double)k / (double)N); }
static bool s_tiny(const NrS* a, long e)             { (void)e; return fabs(a->v) <= 4.0 * 2.220446049250313e-16; }
#endif

static NrS* s_vec(int n, long p) {
    NrS* v = malloc(sizeof(NrS) * (size_t)(n > 0 ? n : 1));
    for (int i = 0; i < n; i++) s_init(&v[i], p);
    return v;
}

static void s_vec_free(NrS* v, int n) {
    if (!v) return;
    for (int i = 0; i < n; i++) s_clear(&v[i]);
    free(v);
}

/* ------------------------------------------------------------------ *
 *  Legendre series                                                    *
 * ------------------------------------------------------------------ */

/* P_0..P_N (and, when dP != NULL, P'_0..P'_N) at x, by the three-term
 * recurrence and P'_{k+1} = P'_{k-1} + (2k+1) P_k.  t is scratch. */
static void leg_eval(const NrS* x, int N, NrS* P, NrS* dP, NrS* t) {
    s_set_si(&P[0], 1);
    if (dP) s_set_si(&dP[0], 0);
    if (N == 0) return;
    s_set(&P[1], x);
    if (dP) s_set_si(&dP[1], 1);
    for (int k = 1; k < N; k++) {
        /* P_{k+1} = ((2k+1) x P_k - k P_{k-1}) / (k+1) */
        s_mul(t, x, &P[k]);
        s_mul_si(t, t, 2 * k + 1);
        s_mul_si(&P[k + 1], &P[k - 1], k);
        s_sub(&P[k + 1], t, &P[k + 1]);
        s_div_si(&P[k + 1], &P[k + 1], k + 1);
        if (dP) {
            s_mul_si(t, &P[k], 2 * k + 1);
            s_add(&dP[k + 1], &dP[k - 1], t);
        }
    }
}

/* S = sum c_j P_j(x), dS = sum c_j P'_j(x), j = 0..N, in double. */
static void ser_d(const double* c, int N, double x, double* S, double* dS) {
    double p0 = 1.0, p1 = x, d0 = 0.0, d1 = 1.0;
    double s = c[0], ds = 0.0;
    if (N >= 1) { s += c[1] * p1; ds += c[1] * d1; }
    for (int k = 1; k < N; k++) {
        double p2 = ((2.0 * k + 1.0) * x * p1 - k * p0) / (k + 1.0);
        double d2 = d0 + (2.0 * k + 1.0) * p1;
        s += c[k + 1] * p2;
        ds += c[k + 1] * d2;
        p0 = p1; p1 = p2; d0 = d1; d1 = d2;
    }
    *S = s;
    if (dS) *dS = ds;
}

/* Newton's method at precision p on the series c (degree N) from x0 (an
 * approximation already within the root's basin), into root. */
static void ser_newton(const NrS* c, int N, double x0, long p, NrS* root) {
    NrS* P = s_vec(N + 1, p);
    NrS* dP = s_vec(N + 1, p);
    NrS t, S, dS, dx;
    s_init(&t, p); s_init(&S, p); s_init(&dS, p); s_init(&dx, p);
    s_set_d(root, x0);
    for (int it = 0; it < 64; it++) {
        leg_eval(root, N, P, dP, &t);
        s_set_si(&S, 0); s_set_si(&dS, 0);
        for (int j = 0; j <= N; j++) {
            if (s_sgn(&c[j]) == 0) continue;
            s_mul(&t, &c[j], &P[j]);  s_add(&S, &S, &t);
            s_mul(&t, &c[j], &dP[j]); s_add(&dS, &dS, &t);
        }
        if (s_sgn(&dS) == 0) break;
        s_div(&dx, &S, &dS);
        s_sub(root, root, &dx);
        if (s_tiny(&dx, p - 4)) break;
    }
    s_clear(&t); s_clear(&S); s_clear(&dS); s_clear(&dx);
    s_vec_free(P, N + 1);
    s_vec_free(dP, N + 1);
}

/* The zero of the double series cd (degree N) in (lo, hi), where it changes
 * sign, by bisection to the double's resolution.  false: no sign change. */
static bool ser_bracket(const double* cd, int N, double lo, double hi, double* out) {
    double flo, fhi;
    ser_d(cd, N, lo, &flo, NULL);
    ser_d(cd, N, hi, &fhi, NULL);
    if (flo == 0.0) { *out = lo; return true; }
    if (fhi == 0.0) { *out = hi; return true; }
    if ((flo > 0) == (fhi > 0)) return false;
    for (int it = 0; it < 200; it++) {
        double mid = 0.5 * (lo + hi);
        if (mid <= lo || mid >= hi) break;
        double fm;
        ser_d(cd, N, mid, &fm, NULL);
        if (fm == 0.0) { lo = hi = mid; break; }
        if ((fm > 0) == (flo > 0)) { lo = mid; flo = fm; } else hi = mid;
    }
    *out = 0.5 * (lo + hi);
    return true;
}

/* A(m) = binom(2m, m) / 4^m for m = 0..M. */
static NrS* tri_table(int M, long p) {
    NrS* A = s_vec(M + 1, p);
    s_set_si(&A[0], 1);
    for (int m = 1; m <= M; m++) {
        s_mul_si(&A[m], &A[m - 1], 2 * m - 1);
        s_div_si(&A[m], &A[m], 2 * m);
    }
    return A;
}

/* integral of P_a P_b P_c over [-1, 1] (Adams' formula). */
static void tri(const NrS* A, int a, int b, int c, NrS* out, NrS* t) {
    int sum = a + b + c;
    if ((sum & 1) || c < abs(a - b) || c > a + b) { s_set_si(out, 0); return; }
    int s = sum / 2;
    s_mul(out, &A[s - a], &A[s - b]);
    s_mul(out, out, &A[s - c]);
    s_div(out, out, &A[s]);
    s_set_si(t, 2);
    s_mul(out, out, t);
    s_div_si(out, out, 2 * s + 1);
}

/* Zeros of P_n in double (Newton from Tricomi's estimate), ascending. */
static void gauss_d(int n, double* g) {
    for (int i = 0; i < n; i++) {
        double x = cos(M_PI * (i + 0.75) / (n + 0.5));
        for (int it = 0; it < 100; it++) {
            double p0 = 1.0, p1 = x;
            for (int k = 1; k < n; k++) {
                double p2 = ((2.0 * k + 1.0) * x * p1 - k * p0) / (k + 1.0);
                p0 = p1; p1 = p2;
            }
            if (n == 1) { p1 = x; p0 = 1.0; }
            double dp = n * (x * p1 - p0) / (x * x - 1.0);
            double dx = p1 / dp;
            x -= dx;
            if (fabs(dx) < 1e-16) break;
        }
        g[n - 1 - i] = x;
    }
}

/* Interpolatory weights of the nodes x[0..m-1]: sum_i w_i P_k(x_i) = 2 d_k0,
 * k < m, by Gaussian elimination with partial pivoting at precision p.
 * false when singular. */
static bool interp_weights(const NrS* x, int m, long p, NrS* w) {
    NrS* V = s_vec(m * m, p);       /* V[k*m + i] = P_k(x_i) */
    NrS* b = s_vec(m, p);
    NrS* P = s_vec(m, p);
    NrS t, f;
    s_init(&t, p); s_init(&f, p);
    for (int i = 0; i < m; i++) {
        leg_eval(&x[i], m - 1, P, NULL, &t);
        for (int k = 0; k < m; k++) s_set(&V[k * m + i], &P[k]);
    }
    s_set_si(&b[0], 2);
    bool ok = true;
    for (int col = 0; col < m && ok; col++) {
        int piv = col;
        for (int r = col + 1; r < m; r++)
            if (s_cmpabs(&V[r * m + col], &V[piv * m + col]) > 0) piv = r;
        if (s_sgn(&V[piv * m + col]) == 0) { ok = false; break; }
        if (piv != col) {
            for (int c = 0; c < m; c++) {
                s_set(&t, &V[col * m + c]);
                s_set(&V[col * m + c], &V[piv * m + c]);
                s_set(&V[piv * m + c], &t);
            }
            s_set(&t, &b[col]); s_set(&b[col], &b[piv]); s_set(&b[piv], &t);
        }
        for (int r = col + 1; r < m; r++) {
            if (s_sgn(&V[r * m + col]) == 0) continue;
            s_div(&f, &V[r * m + col], &V[col * m + col]);
            for (int c = col; c < m; c++) {
                s_mul(&t, &f, &V[col * m + c]);
                s_sub(&V[r * m + c], &V[r * m + c], &t);
            }
            s_mul(&t, &f, &b[col]);
            s_sub(&b[r], &b[r], &t);
        }
    }
    for (int r = m - 1; r >= 0 && ok; r--) {
        s_set(&f, &b[r]);
        for (int c = r + 1; c < m; c++) {
            s_mul(&t, &V[r * m + c], &w[c]);
            s_sub(&f, &f, &t);
        }
        s_div(&w[r], &f, &V[r * m + r]);
    }
    s_clear(&t); s_clear(&f);
    s_vec_free(V, m * m);
    s_vec_free(b, m);
    s_vec_free(P, m);
    return ok;
}

/* Clenshaw–Curtis weights on the N + 1 points -cos(i pi/N), N even:
 * w_i = (c_i/N) (1 - sum_{j=1}^{N/2} b_j/(4j^2 - 1) cos(2 j i pi/N)),
 * c_0 = c_N = 1, else 2; b_{N/2} = 1, else 2. */
static void cc_weights(int N, long p, NrS* w) {
    NrS* cs = s_vec(N, p);           /* cos(2 pi r / N), r = 0..N-1 */
    for (int r = 0; r < N; r++) s_cospi(&cs[r], 2 * r, N);
    NrS sum, t;
    s_init(&sum, p); s_init(&t, p);
    for (int i = 0; i <= N; i++) {
        s_set_si(&sum, 1);
        for (int j = 1; j <= N / 2; j++) {
            long bj = (2 * j == N) ? 1 : 2;
            s_mul_si(&t, &cs[(int)(((long)j * i) % N)], bj);
            s_div_si(&t, &t, 4L * j * j - 1);
            s_sub(&sum, &sum, &t);
        }
        s_mul_si(&w[i], &sum, (i == 0 || i == N) ? 1 : 2);
        s_div_si(&w[i], &w[i], N);
    }
    s_clear(&sum); s_clear(&t);
    s_vec_free(cs, N);
}

/* Enforce the symmetry x[m-1-i] = -x[i], w[m-1-i] = w[i] (averaging the two
 * computed halves), with the middle node exactly 0. */
static void symmetrise(NrS* x, NrS* w, NrS* we, int m, NrS* t) {
    for (int i = 0; i < m / 2; i++) {
        int j = m - 1 - i;
        s_sub(t, &x[j], &x[i]); s_div_si(&x[j], t, 2); s_neg(&x[i], &x[j]);
        s_add(t, &w[i], &w[j]); s_div_si(&w[i], t, 2); s_set(&w[j], &w[i]);
        s_add(t, &we[i], &we[j]); s_div_si(&we[i], t, 2); s_set(&we[j], &we[i]);
    }
    if (m & 1) s_set_si(&x[m / 2], 0);
}

/* ------------------------------------------------------------------ *
 *  Construction                                                       *
 * ------------------------------------------------------------------ */

int nr_points_min(NrKind kind) {
    switch (kind) {
    case NR_GAUSS_KRONROD:   return 1;
    case NR_LOBATTO_KRONROD: return 2;
    case NR_CLENSHAW_CURTIS: return 3;
    case NR_NEWTON_COTES:    return 3;
    }
    return 1;
}

int nr_points_max(NrKind kind) {
    switch (kind) {
    case NR_GAUSS_KRONROD:   return NR_GK_MAX_POINTS;
    case NR_LOBATTO_KRONROD: return NR_LK_MAX_POINTS;
    case NR_CLENSHAW_CURTIS: return NR_CC_MAX_POINTS;
    case NR_NEWTON_COTES:    return NR_NC_MAX_POINTS;
    }
    return 1;
}

int nr_points_normalise(NrKind kind, int points) {
    if ((kind == NR_CLENSHAW_CURTIS || kind == NR_NEWTON_COTES) && !(points & 1))
        return points + 1;
    return points;
}

/* Nodes x[0..m-1] (ascending) and the flags of the embedded rule's nodes, at
 * precision p.  Returns m, or 0 on failure.  x / emb are allocated here. */
static int build_nodes(NrKind kind, int n, long p, NrS** xo, bool** embo) {
    NrS t, u;
    s_init(&t, p); s_init(&u, p);
    int m = 0;
    NrS* x = NULL;
    bool* emb = NULL;
    bool ok = true;
    if (kind == NR_GAUSS_KRONROD) {
        m = 2 * n + 1;
        x = s_vec(m, p);
        emb = calloc((size_t)m, sizeof(bool));
        double* g = malloc(sizeof(double) * (size_t)n);
        gauss_d(n, g);
        /* Gauss nodes: zeros of P_n, polished */
        NrS* cg = s_vec(n + 1, p);
        s_set_si(&cg[n], 1);
        for (int i = 0; i < n; i++) {
            ser_newton(cg, n, g[i], p, &x[2 * i + 1]);
            emb[2 * i + 1] = true;
        }
        /* Kronrod polynomial E_{n+1} = sum c_j P_j, c_{n+1} = 1, from
         * integral(P_n P_k E) = 0 for odd k <= n (even k vanish by parity). */
        NrS* A = tri_table(2 * n + 4, p);
        NrS* c = s_vec(n + 2, p);
        s_set_si(&c[n + 1], 1);
        for (int k = 1; k <= n; k += 2) {
            int j0 = n - k;
            NrS sum, d;
            s_init(&sum, p); s_init(&d, p);
            for (int j = j0 + 2; j <= n + 1; j += 2) {
                tri(A, n, k, j, &u, &t);
                s_mul(&u, &u, &c[j]);
                s_add(&sum, &sum, &u);
            }
            tri(A, n, k, j0, &d, &t);
            s_div(&c[j0], &sum, &d);
            s_neg(&c[j0], &c[j0]);
            s_clear(&sum); s_clear(&d);
        }
        double* cd = malloc(sizeof(double) * (size_t)(n + 2));
        for (int j = 0; j <= n + 1; j++) cd[j] = s_get_d(&c[j]);
        for (int i = 0; i <= n && ok; i++) {
            double lo = (i == 0) ? -1.0 : g[i - 1];
            double hi = (i == n) ? 1.0 : g[i];
            double r;
            if (!ser_bracket(cd, n + 1, lo, hi, &r)) { ok = false; break; }
            ser_newton(c, n + 1, r, p, &x[2 * i]);
        }
        free(cd);
        s_vec_free(c, n + 2);
        s_vec_free(A, 2 * n + 5);
        s_vec_free(cg, n + 1);
        free(g);
    } else if (kind == NR_LOBATTO_KRONROD) {
        m = 2 * n - 1;
        x = s_vec(m, p);
        emb = calloc((size_t)m, sizeof(bool));
        /* Lobatto nodes: +-1 and the zeros of P'_{n-1} = sum (2j+1) P_j over
         * j = n-2, n-4, ..., each between consecutive zeros of P_{n-1}. */
        double* l = malloc(sizeof(double) * (size_t)n);
        l[0] = -1.0; l[n - 1] = 1.0;
        int mm = n - 1;                           /* the derivative's order */
        NrS* cl = s_vec(mm + 1, p);
        double* cld = calloc((size_t)(mm + 1), sizeof(double));
        for (int j = mm - 1; j >= 0; j -= 2) { s_set_si(&cl[j], 2 * j + 1); cld[j] = 2.0 * j + 1.0; }
        double* gm = malloc(sizeof(double) * (size_t)(mm > 0 ? mm : 1));
        if (mm > 0) gauss_d(mm, gm);
        s_set_si(&x[0], -1); s_set_si(&x[m - 1], 1);
        emb[0] = emb[m - 1] = true;
        for (int i = 1; i < n - 1 && ok; i++) {
            double r;
            if (!ser_bracket(cld, mm, gm[i - 1], gm[i], &r)) { ok = false; break; }
            l[i] = r;
            ser_newton(cl, mm, r, p, &x[2 * i]);
            emb[2 * i] = true;
        }
        /* Kronrod polynomial E of degree n-1 = sum c_j P_j, c_{n-1} = 1, from
         * integral((1 - x^2) P'_{n-1} E P_k) = 0 for odd k <= n-2, with
         * (1 - x^2) P'_{n-1} proportional to P_{n-2} - P_n. */
        if (ok && n >= 2) {
            NrS* A = tri_table(2 * n + 4, p);
            NrS* c = s_vec(n, p);
            s_set_si(&c[n - 1], 1);
            for (int k = 1; k <= n - 2; k += 2) {
                int j0 = n - 2 - k;
                NrS sum, d, v;
                s_init(&sum, p); s_init(&d, p); s_init(&v, p);
                for (int j = j0 + 2; j <= n - 1; j += 2) {
                    tri(A, n - 2, k, j, &u, &t);
                    tri(A, n, k, j, &v, &t);
                    s_sub(&u, &u, &v);
                    s_mul(&u, &u, &c[j]);
                    s_add(&sum, &sum, &u);
                }
                tri(A, n - 2, k, j0, &d, &t);
                tri(A, n, k, j0, &v, &t);
                s_sub(&d, &d, &v);
                s_div(&c[j0], &sum, &d);
                s_neg(&c[j0], &c[j0]);
                s_clear(&sum); s_clear(&d); s_clear(&v);
            }
            double* cd = malloc(sizeof(double) * (size_t)n);
            for (int j = 0; j < n; j++) cd[j] = s_get_d(&c[j]);
            for (int i = 0; i < n - 1 && ok; i++) {
                double r;
                if (!ser_bracket(cd, n - 1, l[i], l[i + 1], &r)) { ok = false; break; }
                ser_newton(c, n - 1, r, p, &x[2 * i + 1]);
            }
            free(cd);
            s_vec_free(c, n);
            s_vec_free(A, 2 * n + 5);
        }
        free(gm);
        free(cld);
        s_vec_free(cl, mm + 1);
        free(l);
    } else {
        /* Clenshaw–Curtis / Newton–Cotes: n (odd) nodes, every other one the
         * embedded rule's */
        m = n;
        int N = n - 1;
        x = s_vec(m, p);
        emb = calloc((size_t)m, sizeof(bool));
        for (int i = 0; i < m; i++) {
            if (kind == NR_CLENSHAW_CURTIS) {
                s_cospi(&x[i], i, N);
                s_neg(&x[i], &x[i]);
            } else {
                s_set_si(&x[i], 2 * i - N);
                s_div_si(&x[i], &x[i], N);
            }
            emb[i] = (i % 2) == 0;
        }
    }
    s_clear(&t); s_clear(&u);
    if (!ok) {
        s_vec_free(x, m);
        free(emb);
        return 0;
    }
    *xo = x;
    *embo = emb;
    return m;
}

/* The full and embedded weights of the node set, at precision p. */
static bool build_weights(NrKind kind, const NrS* x, const bool* emb, int m, long p,
                          NrS* w, NrS* we) {
    int me = 0;
    for (int i = 0; i < m; i++) if (emb[i]) me++;
    NrS* xe = s_vec(me, p);
    NrS* wsub = s_vec(me, p);
    for (int i = 0, k = 0; i < m; i++) if (emb[i]) s_set(&xe[k++], &x[i]);
    bool ok;
    if (kind == NR_CLENSHAW_CURTIS) {
        cc_weights(m - 1, p, w);
        if (me >= 2) cc_weights(me - 1, p, wsub);
        else s_set_si(&wsub[0], 2);
        ok = true;
    } else {
        ok = interp_weights(x, m, p, w) && interp_weights(xe, me, p, wsub);
    }
    for (int i = 0, k = 0; i < m; i++) {
        if (emb[i]) s_set(&we[i], &wsub[k++]);
        else s_set_si(&we[i], 0);
    }
    s_vec_free(xe, me);
    s_vec_free(wsub, me);
    return ok;
}

static NrRule* rule_build(NrKind kind, int n, long bits) {
    long p = (bits > 0 ? bits : 96) + 32;
    NrS* x = NULL;
    bool* emb = NULL;
    int m = build_nodes(kind, n, p, &x, &emb);
    if (m <= 0) return NULL;
    NrS* w = s_vec(m, p);
    NrS* we = s_vec(m, p);
    bool ok = build_weights(kind, x, emb, m, p, w, we);
    NrRule* R = NULL;
    if (ok) {
        NrS t;
        s_init(&t, p);
        symmetrise(x, w, we, m, &t);
        s_clear(&t);
        R = calloc(1, sizeof(NrRule));
        R->kind = kind; R->points = n; R->bits = bits; R->m = m;
        R->x = malloc(sizeof(double) * (size_t)m);
        R->w = malloc(sizeof(double) * (size_t)m);
        R->we = malloc(sizeof(double) * (size_t)m);
        for (int i = 0; i < m; i++) {
            R->x[i] = s_get_d(&x[i]);
            R->w[i] = s_get_d(&w[i]);
            R->we[i] = s_get_d(&we[i]);
        }
#ifdef USE_MPFR
        if (bits > 0) {
            R->mx = malloc(sizeof(mpfr_t) * (size_t)m);
            R->mw = malloc(sizeof(mpfr_t) * (size_t)m);
            R->mwe = malloc(sizeof(mpfr_t) * (size_t)m);
            for (int i = 0; i < m; i++) {
                mpfr_init2(R->mx[i], (mpfr_prec_t)bits);
                mpfr_init2(R->mw[i], (mpfr_prec_t)bits);
                mpfr_init2(R->mwe[i], (mpfr_prec_t)bits);
                mpfr_set(R->mx[i], x[i].v, MPFR_RNDN);
                mpfr_set(R->mw[i], w[i].v, MPFR_RNDN);
                mpfr_set(R->mwe[i], we[i].v, MPFR_RNDN);
            }
        }
#endif
    }
    s_vec_free(x, m);
    s_vec_free(w, m);
    s_vec_free(we, m);
    free(emb);
    return R;
}

/* ------------------------------------------------------------------ *
 *  Cache                                                              *
 * ------------------------------------------------------------------ */

#ifdef MATHILDA_THREADS
static pthread_mutex_t g_nr_lock = PTHREAD_MUTEX_INITIALIZER;
#define NR_LOCK()   pthread_mutex_lock(&g_nr_lock)
#define NR_UNLOCK() pthread_mutex_unlock(&g_nr_lock)
#else
#define NR_LOCK()   ((void)0)
#define NR_UNLOCK() ((void)0)
#endif
static NrRule* g_nr_rules;

const NrRule* nr_rule_get(NrKind kind, int points, long bits) {
    if (points < nr_points_min(kind) || points > nr_points_max(kind)) return NULL;
    points = nr_points_normalise(kind, points);
#ifndef USE_MPFR
    bits = 0;
#endif
    if (bits < 0) bits = 0;
    NR_LOCK();
    NrRule* hit = NULL;
    for (NrRule* r = g_nr_rules; r; r = r->next)
        if (r->kind == kind && r->points == points && r->bits == bits) { hit = r; break; }
    if (!hit) {
        hit = rule_build(kind, points, bits);
        if (hit) { hit->next = g_nr_rules; g_nr_rules = hit; }
    }
    NR_UNLOCK();
    return hit;
}
