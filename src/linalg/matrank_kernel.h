/*
 * matrank_kernel.h -- the certified machine-rank elimination, instantiated
 * once for real (double) and once for complex (cplx_t) entries by
 * matrank.c.  Not a public header: include it only from matrank.c, after
 * defining
 *
 *   MK_T              element type
 *   MK_SFX            name suffix of the generated functions
 *   MK_ABS(x)         |x|                      (double)
 *   MK_ABS2(x)        |x|^2                    (double)
 *   MK_DIV(a, b)      a / b
 *   MK_MUL(a, b)      a * b
 *   MK_SUB(a, b)      a - b
 *   MK_NEG(x)         -x
 *   MK_ONE            1
 *   MK_ISZERO(x)      x == 0
 *
 * The generated function
 *
 *   int mr_certified_rank_<sfx>(const MK_T* A, int r, int c, double tol)
 *
 * returns the rank of the r x c row-major matrix A under the rule "the
 * number of singular values s_i > 0 with s_i >= tol * s_1" when it can PROVE
 * that number from a Gaussian elimination, -1 when it cannot (the caller then
 * computes the singular values), -2 for a non-finite entry and -3 on an
 * allocation failure.
 *
 * Method.  Elimination P A Q + E = L U (partial pivoting, a column swapped
 * in near a deficiency; |l_ij| <= 1), stopped after k
 * steps, leaves the (r-k) x (c-k) Schur complement S.  Then
 *
 *   s_{k+1}(A) <= ||S||_2 + ||E||_2 <= sqrt((r-k)(c-k)) max|S| + ||E||_2
 *       (A + E minus a rank-k matrix is S, placed by P and Q), and
 *   s_k(A)     >= s_min(L11 U11) - ||E||_2
 *       (L11 U11 is the leading k x k block of P A Q + E, and a submatrix's
 *       singular values do not exceed the matrix's), with
 *   s_min(L11 U11) >= 1 / (||L11^-1||_2 ||U11^-1||_2),
 *   ||E||_2 <= gamma_n ||L||_F ||U~||_F  (U~: U11, U12 and S; Higham, Thm 9.3),
 *   max|a_ij|, ||A||_F / sqrt(min(r, c))  <=  s_1(A)  <=  ||A||_F.
 *
 * The elimination stops at the first k whose S bound is under half the
 * smallest possible cut (S is examined only once its pivot column is small).  The rank is k when s_{k+1} is provably below the
 * cut and s_k provably at or above it.  The triangular inverse norms come
 * first from the comparison matrices (one O(k^2) solve each, a sum of
 * positive terms, no cancellation); when that bound is too weak (it grows
 * with k on random multipliers), from the explicit inverses X, O(k^3/3), made
 * rigorous by ||T^-1||_2 <= ||X||_F / (1 - gamma_k ||T||_F ||X||_F) (T X =
 * I + R, |R| <= gamma_k |T| |X|; Higham, Thm 8.5).
 */

#include <float.h>
#include <math.h>
#include <stdbool.h>
#include <stddef.h>
#include <stdlib.h>
#include <string.h>

#define MK_CAT2(a, b) a##b
#define MK_CAT(a, b) MK_CAT2(a, b)
#define MK_FN(name) MK_CAT(name, MK_SFX)

/* Reductions with four independent accumulators: a single running sum is
 * a serial chain of dependent adds (no reordering it without -ffast-math),
 * which made these O(n^2) passes cost as much as the elimination. */
static double MK_FN(mrk_sumsq_)(const MK_T* v, size_t n) {
    double s0 = 0.0, s1 = 0.0, s2 = 0.0, s3 = 0.0;
    size_t i = 0;
    for (; i + 3 < n; i += 4) {
        s0 += MK_ABS2(v[i]); s1 += MK_ABS2(v[i + 1]);
        s2 += MK_ABS2(v[i + 2]); s3 += MK_ABS2(v[i + 3]);
    }
    for (; i < n; i++) s0 += MK_ABS2(v[i]);
    return (s0 + s1) + (s2 + s3);
}

/* sum_j |v_j| w_j over n terms */
static double MK_FN(mrk_absdot_)(const MK_T* v, const double* w, int n) {
    double s0 = 0.0, s1 = 0.0, s2 = 0.0, s3 = 0.0;
    int i = 0;
    for (; i + 3 < n; i += 4) {
        s0 += MK_ABS(v[i]) * w[i]; s1 += MK_ABS(v[i + 1]) * w[i + 1];
        s2 += MK_ABS(v[i + 2]) * w[i + 2]; s3 += MK_ABS(v[i + 3]) * w[i + 3];
    }
    for (; i < n; i++) s0 += MK_ABS(v[i]) * w[i];
    return (s0 + s1) + (s2 + s3);
}

/* sqrt(||M(T)^-1||_1 ||M(T)^-1||_inf): the comparison-matrix bound on
 * ||T^-1||_2 for the k x k triangle of B (leading dimension ld), unit lower
 * when `lower`, else upper.  y, z: k doubles of scratch. */
static double MK_FN(mrk_cmp_bound_)(const MK_T* B, int ld, int k, bool lower,
                                    double* y, double* z) {
    double ninf = 0.0, n1 = 0.0;
    if (lower) {
        for (int i = 0; i < k; i++) {
            const MK_T* row = B + (size_t)i * ld;
            double acc = 1.0 + MK_FN(mrk_absdot_)(row, y, i);
            y[i] = acc; if (acc > ninf) ninf = acc;
        }
        for (int j = 0; j < k; j++) z[j] = 1.0;
        for (int i = k - 1; i >= 0; i--) {
            double zi = z[i]; if (zi > n1) n1 = zi;
            const MK_T* row = B + (size_t)i * ld;
            for (int j = 0; j < i; j++) z[j] += MK_ABS(row[j]) * zi;
        }
    } else {
        for (int i = k - 1; i >= 0; i--) {
            const MK_T* row = B + (size_t)i * ld;
            double acc = 1.0 + MK_FN(mrk_absdot_)(row + i + 1, y + i + 1, k - i - 1);
            y[i] = acc / MK_ABS(row[i]);
            if (y[i] > ninf) ninf = y[i];
        }
        for (int j = 0; j < k; j++) z[j] = 1.0;
        for (int i = 0; i < k; i++) {
            const MK_T* row = B + (size_t)i * ld;
            double zi = z[i] / MK_ABS(row[i]);
            z[i] = zi; if (zi > n1) n1 = zi;
            for (int j = i + 1; j < k; j++) z[j] += MK_ABS(row[j]) * zi;
        }
    }
    return sqrt(n1) * sqrt(ninf);
}

/* A rigorous bound on ||T^-1||_2 from the explicit inverse (see the header
 * comment); INFINITY when the correction does not apply.  X: k*k scratch.
 * Row i of X is formed as an axpy of the rows already done (contiguous, so
 * the inner loop vectorises): lower, X[i] = e_i - sum_{m<i} t_im X[m];
 * upper, X[i] = (e_i - sum_{m>i} t_im X[m]) / t_ii, from the bottom. */
static double MK_FN(mrk_inv_bound_)(const MK_T* B, int ld, int k, bool lower, MK_T* X) {
    double fx = 0.0, ft = 0.0;                    /* ||X||_F^2, ||T||_F^2 */
    for (size_t q = 0; q < (size_t)k * (size_t)k; q++) X[q] = MK_NEG(MK_SUB(MK_ONE, MK_ONE));
    if (lower) {
        for (int i = 0; i < k; i++) {
            const MK_T* row = B + (size_t)i * ld;
            MK_T* xi = X + (size_t)i * k;
            xi[i] = MK_ONE;
            ft += 1.0;
            for (int m = 0; m < i; m++) {
                MK_T t = row[m];
                ft += MK_ABS2(t);
                if (MK_ISZERO(t)) continue;
                const MK_T* xm = X + (size_t)m * k;
                for (int j = 0; j <= m; j++) xi[j] = MK_SUB(xi[j], MK_MUL(t, xm[j]));
            }
            for (int j = 0; j <= i; j++) fx += MK_ABS2(xi[j]);
        }
    } else {
        for (int i = k - 1; i >= 0; i--) {
            const MK_T* row = B + (size_t)i * ld;
            MK_T* xi = X + (size_t)i * k;
            xi[i] = MK_ONE;
            ft += MK_ABS2(row[i]);
            for (int m = i + 1; m < k; m++) {
                MK_T t = row[m];
                ft += MK_ABS2(t);
                if (MK_ISZERO(t)) continue;
                const MK_T* xm = X + (size_t)m * k;
                for (int j = m; j < k; j++) xi[j] = MK_SUB(xi[j], MK_MUL(t, xm[j]));
            }
            MK_T d = row[i];
            for (int j = i; j < k; j++) { xi[j] = MK_DIV(xi[j], d); fx += MK_ABS2(xi[j]); }
        }
    }
    if (!isfinite(fx)) return INFINITY;
    double nx = sqrt(fx), corr = mr_gamma(k) * sqrt(ft) * nx;
    return corr < 0.5 ? nx / (1.0 - corr) : INFINITY;
}

static int MK_FN(mr_certified_rank_)(const MK_T* A, int r, int c, double tol) {
    size_t rc = (size_t)r * (size_t)c;
    int ns = r < c ? r : c;
    /* ||A||_F scaled against overflow, max|a_ij| */
    double mx = 0.0;
    for (size_t i = 0; i < rc; i++) {
        double a = MK_ABS(A[i]);
        if (!isfinite(a)) return -2;
        if (a > mx) mx = a;
    }
    if (mx == 0.0) return 0;
    double ss = 0.0, frob;
    if (mx > 1e-140 && mx < 1e140) {             /* no overflow: plain sum */
        ss = MK_FN(mrk_sumsq_)(A, rc);
        frob = sqrt(ss);
    } else {
        for (size_t i = 0; i < rc; i++) { double t = MK_ABS(A[i]) / mx; ss += t * t; }
        frob = mx * sqrt(ss);
    }
    double s1_lo = frob / sqrt((double)ns);
    if (mx > s1_lo) s1_lo = mx;
    double s1_hi = frob * (1.0 + 4.0 * (double)(r + c) * DBL_EPSILON);
    double cut_lo = tol * s1_lo, cut_hi = tol * s1_hi;

    /* small matrices (the common call) work on the stack */
    MK_T Bs[256];
    MK_T* B = rc <= 256 ? Bs : malloc(sizeof(MK_T) * rc);
    if (!B) return -3;
    memcpy(B, A, sizeof(MK_T) * rc);

    /* Partial pivoting, with the Schur complement S scanned only when the
     * column's largest entry falls under 1e-3 max|a_ij|: near a rank
     * deficiency, where the stopping test needs max|S| and a better pivot
     * may sit in another column (swapped in).  A well-conditioned matrix
     * never pays for the scan; maintaining max|S| at every step instead
     * cost twice the elimination (a running max does not vectorise). */
    double scan_below = 1e-3 * mx;
    if (scan_below < cut_lo) scan_below = cut_lo;
    double smax = 0.0;
    int k = 0;
    while (k < ns) {
        int ci = k; double cm = MK_ABS(B[(size_t)k * c + k]);
        for (int i = k + 1; i < r; i++) {
            double a = MK_ABS(B[(size_t)i * c + k]);
            if (a > cm) { cm = a; ci = i; }
        }
        int pi = ci;
        if (cm <= scan_below) {
            int si = k, sj = k;
            smax = 0.0;
            for (int i = k; i < r; i++) {
                const MK_T* ri = B + (size_t)i * c;
                for (int j = k; j < c; j++) {
                    double a = MK_ABS(ri[j]);
                    if (a > smax) { smax = a; si = i; sj = j; }
                }
            }
            if (smax == 0.0 || sqrt((double)(r - k) * (double)(c - k)) * smax <= 0.5 * cut_lo)
                break;                            /* the rest is under the cut */
            if (cm < 0.5 * smax) {                /* a better pivot elsewhere */
                pi = si;
                if (sj != k)
                    for (int i = 0; i < r; i++) {
                        MK_T t = B[(size_t)i * c + k];
                        B[(size_t)i * c + k] = B[(size_t)i * c + sj];
                        B[(size_t)i * c + sj] = t;
                    }
            }
        }
        if (pi != k)
            for (int j = 0; j < c; j++) {
                MK_T t = B[(size_t)k * c + j];
                B[(size_t)k * c + j] = B[(size_t)pi * c + j];
                B[(size_t)pi * c + j] = t;
            }
        const MK_T* rk = B + (size_t)k * c;
        MK_T p = rk[k];
        for (int i = k + 1; i < r; i++) {
            MK_T* ri = B + (size_t)i * c;
            MK_T l = MK_DIV(ri[k], p);
            ri[k] = l;
            if (!MK_ISZERO(l))
                for (int j = k + 1; j < c; j++) ri[j] = MK_SUB(ri[j], MK_MUL(l, rk[j]));
        }
        k++;
        smax = 0.0;
    }

    /* ||E||_2 bound: gamma_n ||L||_F ||U~||_F over the factors as they stand */
    double fl = (double)k, fu = 0.0;
    for (int i = 0; i < r; i++) {
        const MK_T* row = B + (size_t)i * c;
        int lim = i < k ? i : k;                  /* multipliers: columns < min(i, k) */
        fl += MK_FN(mrk_sumsq_)(row, (size_t)lim);
        fu += MK_FN(mrk_sumsq_)(row + lim, (size_t)(c - lim));
    }
    double E = mr_gamma(ns) * sqrt(fl) * sqrt(fu);

    int ans = -1;
    double bL = -1.0, bU = -1.0;                  /* the pivot block's bounds, once */
    for (int pass = 0; pass < 2 && ans < 0; pass++) {
        if (pass == 1) {
            /* The norm-product bound is worst case; on a small matrix the
             * componentwise one (Higham, Thm 9.3) is affordable and often
             * orders of magnitude tighter: |E_ij| <= gamma_{k+1} G_ij with
             * G_ij = sum_{m < min(i,j,k)} |l_im| |u_mj| plus the entry's own
             * term (|u_ij|, |l_ij| |u_jj|, or |s_ij| in the Schur block). */
            if ((double)r * (double)c * (double)(k + 1) > 32768.0) break;
            double g2 = 0.0;
            for (int i = 0; i < r; i++) {
                const MK_T* ri = B + (size_t)i * c;
                for (int j = 0; j < c; j++) {
                    int t = i < j ? i : j;
                    if (t > k) t = k;
                    double g = 0.0;
                    for (int m = 0; m < t; m++) g += MK_ABS(ri[m]) * MK_ABS(B[(size_t)m * c + j]);
                    if (i > j && j < k) g += MK_ABS(ri[j]) * MK_ABS(B[(size_t)j * c + j]);
                    else g += MK_ABS(ri[j]);
                    g2 += g * g;
                }
            }
            double Ef = mr_gamma(k + 1) * sqrt(g2);
            if (!(Ef < E)) break;                 /* no tighter: nothing to retry */
            E = Ef;
        }
        /* s_{k+1} below the cut */
        bool upper_ok = (k == ns) || (sqrt((double)(r - k) * (double)(c - k)) * smax + E < cut_lo);
        if (!upper_ok) continue;
        if (k == 0) { ans = 0; break; }
        /* s_k at or above the cut */
        double need = cut_hi * (1.0 + 1e-10);
        if (bL < 0.0) {
            double yzs[64];
            double* yz = k <= 32 ? yzs : malloc(sizeof(double) * (size_t)k * 2);
            if (!yz) { if (B != Bs) free(B); return -3; }
            bL = MK_FN(mrk_cmp_bound_)(B, c, k, true, yz, yz + k);
            bU = MK_FN(mrk_cmp_bound_)(B, c, k, false, yz, yz + k);
            if (yz != yzs) free(yz);
            double lb = 1.0 / (bL * bU) - E;
            if (!(lb > 0.0 && lb >= need)) {
                /* the explicit inverse of the worse triangle first: often
                 * enough on its own, at half the cost of both */
                MK_T* x = malloc(sizeof(MK_T) * (size_t)k * (size_t)k);
                if (!x) { if (B != Bs) free(B); return -3; }
                bool lower_first = bL >= bU;
                for (int side = 0; side < 2; side++) {
                    bool lower = side == 0 ? lower_first : !lower_first;
                    double t = MK_FN(mrk_inv_bound_)(B, c, k, lower, x);
                    if (lower) { if (t < bL) bL = t; } else if (t < bU) bU = t;
                    lb = 1.0 / (bL * bU) - E;
                    if (lb > 0.0 && lb >= need) break;
                }
                free(x);
            }
        }
        double lb = 1.0 / (bL * bU) - E;
        if (lb > 0.0 && lb >= need) ans = k;
    }
    if (B != Bs) free(B);
    return ans;
}

#undef MK_FN
#undef MK_CAT
#undef MK_CAT2
