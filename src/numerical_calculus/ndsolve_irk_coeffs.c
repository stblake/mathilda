/* Mathilda — implicit Runge-Kutta coefficient families (see ndsolve_stiff.h).
 *
 * The six collocation-based families of the reference's "ImplicitRungeKutta"
 * method, for any number of stages s:
 *
 *   family        nodes c (roots in [0,1], u = 2x - 1)      A from        order
 *   Gauss         P_s(u)                                    C(s)          2s
 *   RadauIA       P_s(u) + P_{s-1}(u)       (c_1 = 0)       D(s)          2s-1
 *   RadauIIA      P_s(u) - P_{s-1}(u)       (c_s = 1)       C(s)          2s-1
 *   LobattoIIIA   (u^2 - 1) P'_{s-1}(u)     (0 and 1)       C(s)          2s-2
 *   LobattoIIIB   (u^2 - 1) P'_{s-1}(u)                     D(s)          2s-2
 *   LobattoIIIC   (u^2 - 1) P'_{s-1}(u)                     a_i1 = b_1,   2s-2
 *                                                           C(s-1)
 *
 * with P_n the Legendre polynomials, b the interpolatory quadrature weights
 * (B(s): sum_j b_j c_j^(k-1) = 1/k), C(q): sum_j a_ij c_j^(k-1) = c_i^k / k for
 * k <= q, and D(s): sum_i b_i c_i^(k-1) a_ij = b_j (1 - c_j^k) / k.
 *
 * The interior nodes are bracketed in double precision and polished by
 * Newton's method at the working precision (the Legendre three-term
 * recurrence, with P' from P'_{k+1} = P'_{k-1} + (2k+1) P_k and P'' from the
 * Legendre equation); the conditions are then solved by Gaussian elimination
 * with partial pivoting at the same precision.  So the MPFR entry point
 * delivers each tableau correct to any requested number of bits, and the
 * machine entry point rounds a 128-bit computation (cached per (family, s)). */
#include "ndsolve_stiff.h"
#include <math.h>
#include <float.h>
#include <string.h>
#include <stdlib.h>
#ifdef USE_MPFR
#include <mpfr.h>
#endif

#define NDS_PI 3.14159265358979323846

static const char* const FAMILY_NAMES[NDS_IRK_NFAMILIES] = {
    "ImplicitRungeKuttaGaussCoefficients",
    "ImplicitRungeKuttaRadauIACoefficients",
    "ImplicitRungeKuttaRadauIIACoefficients",
    "ImplicitRungeKuttaLobattoIIIACoefficients",
    "ImplicitRungeKuttaLobattoIIIBCoefficients",
    "ImplicitRungeKuttaLobattoIIICCoefficients",
};

const char* nds_irk_family_name(int family) {
    return (family >= 0 && family < NDS_IRK_NFAMILIES) ? FAMILY_NAMES[family] : NULL;
}

int nds_irk_family_lookup(const char* name) {
    if (!name) return -1;
    const char* tick = strrchr(name, '`');
    if (tick) name = tick + 1;
    for (int f = 0; f < NDS_IRK_NFAMILIES; f++)
        if (strcmp(name, FAMILY_NAMES[f]) == 0) return f;
    /* short spellings */
    static const char* const SHORT[NDS_IRK_NFAMILIES] = {
        "Gauss", "RadauIA", "RadauIIA", "LobattoIIIA", "LobattoIIIB", "LobattoIIIC" };
    for (int f = 0; f < NDS_IRK_NFAMILIES; f++)
        if (strcmp(name, SHORT[f]) == 0) return f;
    return -1;
}

int nds_irk_order(int family, int s) {
    switch (family) {
        case NDS_IRK_GAUSS:     return 2 * s;
        case NDS_IRK_RADAU_IA:
        case NDS_IRK_RADAU_IIA: return 2 * s - 1;
        default:                return 2 * s - 2;
    }
}

int nds_irk_stages_for_order(int family, int order) {
    if (order < 1) order = 1;
    int s;
    switch (family) {
        case NDS_IRK_GAUSS:     s = (order + 1) / 2; break;       /* ceil(p/2)      */
        case NDS_IRK_RADAU_IA:
        case NDS_IRK_RADAU_IIA: s = (order + 1) / 2; break;       /* ceil(p/2), as the reference */
        default:                s = (order + 3) / 2; if (s < 2) s = 2; break; /* ceil(p/2)+1 */
    }
    if (s < 1) s = 1;
    return s;
}

/* Number of interior nodes (roots strictly inside (0,1)) and the fixed end
 * nodes of a family. */
static int interior_count(int fam, int s, bool* has0, bool* has1) {
    *has0 = false; *has1 = false;
    switch (fam) {
        case NDS_IRK_GAUSS:     return s;
        case NDS_IRK_RADAU_IA:  *has0 = true; return s - 1;
        case NDS_IRK_RADAU_IIA: *has1 = true; return s - 1;
        default:                *has0 = true; *has1 = true; return s - 2;
    }
}

/* Node polynomial q(u) and q'(u) in double, for the bracketing pass. */
static void legendre_d(int n, double u, double* P, double* dP) {
    /* P[k], dP[k] for k = 0..n */
    P[0] = 1.0; dP[0] = 0.0;
    if (n >= 1) { P[1] = u; dP[1] = 1.0; }
    for (int k = 1; k < n; k++) {
        P[k + 1] = ((2.0 * k + 1.0) * u * P[k] - k * P[k - 1]) / (k + 1.0);
        dP[k + 1] = dP[k - 1] + (2.0 * k + 1.0) * P[k];
    }
}

static double nodepoly_d(int fam, int s, double u) {
    double P[NDS_IRK_MAXSTAGES + 2], dP[NDS_IRK_MAXSTAGES + 2];
    legendre_d(s, u, P, dP);
    switch (fam) {
        case NDS_IRK_GAUSS:     return P[s];
        case NDS_IRK_RADAU_IA:  return P[s] + P[s - 1];
        case NDS_IRK_RADAU_IIA: return P[s] - P[s - 1];
        default:                return dP[s - 1];       /* interior Lobatto nodes */
    }
}

/* Bracket and bisect the interior roots in u in (-1, 1) to double accuracy.
 * Returns the number found (ascending). */
static int interior_roots_d(int fam, int s, int want, double* u) {
    int found = 0;
    int N = 200 * (s + 2);
    double eps = 1e-12;
    double a = -1.0 + eps, fa = nodepoly_d(fam, s, a);
    for (int k = 1; k <= N && found < want; k++) {
        /* cosine spacing clusters points at the ends, where roots crowd */
        double b = -cos(NDS_PI * (double)k / (double)N);
        if (k == N) b = 1.0 - eps;
        double fb = nodepoly_d(fam, s, b);
        if (fa == 0.0) { u[found++] = a; }
        else if ((fa < 0.0) != (fb < 0.0)) {
            double lo = a, hi = b, flo = fa;
            for (int it = 0; it < 200 && hi - lo > 1e-17; it++) {
                double mid = 0.5 * (lo + hi), fm = nodepoly_d(fam, s, mid);
                if ((fm < 0.0) == (flo < 0.0)) { lo = mid; flo = fm; } else hi = mid;
            }
            u[found++] = 0.5 * (lo + hi);
        }
        a = b; fa = fb;
    }
    return found;
}


#ifdef USE_MPFR
/* ----------------------- arbitrary precision ----------------------- */

/* q(u), q'(u) at the working precision.  For Lobatto the node polynomial is
 * P'_{s-1}, whose derivative comes from the Legendre equation
 * (1 - u^2) P'' = 2 u P' - n (n+1) P. */
static void nodepoly_mp(int fam, int s, const mpfr_t u, mpfr_t q, mpfr_t dq, long bits) {
    mpfr_t p0, p1, p2, d0, d1, d2, t;
    mpfr_inits2(bits, p0, p1, p2, d0, d1, d2, t, (mpfr_ptr)0);
    /* p0 = P_{k-1}, p1 = P_k; d0, d1 their derivatives */
    mpfr_set_ui(p0, 1, MPFR_RNDN); mpfr_set_ui(d0, 0, MPFR_RNDN);
    mpfr_set(p1, u, MPFR_RNDN); mpfr_set_ui(d1, 1, MPFR_RNDN);
    /* want P_{s-1}, P_s and their derivatives */
    mpfr_t Ps, Psm1, dPs, dPsm1;
    mpfr_inits2(bits, Ps, Psm1, dPs, dPsm1, (mpfr_ptr)0);
    if (s == 1) {
        mpfr_set(Ps, p1, MPFR_RNDN); mpfr_set(Psm1, p0, MPFR_RNDN);
        mpfr_set(dPs, d1, MPFR_RNDN); mpfr_set(dPsm1, d0, MPFR_RNDN);
    } else {
        for (int k = 1; k < s; k++) {
            /* p2 = ((2k+1) u p1 - k p0) / (k+1) */
            mpfr_mul(t, u, p1, MPFR_RNDN); mpfr_mul_ui(t, t, (unsigned long)(2 * k + 1), MPFR_RNDN);
            mpfr_mul_ui(p2, p0, (unsigned long)k, MPFR_RNDN);
            mpfr_sub(p2, t, p2, MPFR_RNDN); mpfr_div_ui(p2, p2, (unsigned long)(k + 1), MPFR_RNDN);
            /* d2 = d0 + (2k+1) p1 */
            mpfr_mul_ui(t, p1, (unsigned long)(2 * k + 1), MPFR_RNDN);
            mpfr_add(d2, d0, t, MPFR_RNDN);
            mpfr_swap(p0, p1); mpfr_swap(p1, p2);
            mpfr_swap(d0, d1); mpfr_swap(d1, d2);
        }
        mpfr_set(Ps, p1, MPFR_RNDN); mpfr_set(Psm1, p0, MPFR_RNDN);
        mpfr_set(dPs, d1, MPFR_RNDN); mpfr_set(dPsm1, d0, MPFR_RNDN);
    }
    switch (fam) {
        case NDS_IRK_GAUSS:
            mpfr_set(q, Ps, MPFR_RNDN); mpfr_set(dq, dPs, MPFR_RNDN); break;
        case NDS_IRK_RADAU_IA:
            mpfr_add(q, Ps, Psm1, MPFR_RNDN); mpfr_add(dq, dPs, dPsm1, MPFR_RNDN); break;
        case NDS_IRK_RADAU_IIA:
            mpfr_sub(q, Ps, Psm1, MPFR_RNDN); mpfr_sub(dq, dPs, dPsm1, MPFR_RNDN); break;
        default: {
            /* q = P'_{n}, n = s-1; q' = (2u P'_n - n(n+1) P_n) / (1 - u^2) */
            int n = s - 1;
            mpfr_set(q, dPsm1, MPFR_RNDN);
            mpfr_mul(t, u, dPsm1, MPFR_RNDN); mpfr_mul_2ui(t, t, 1, MPFR_RNDN);
            mpfr_mul_ui(p2, Psm1, (unsigned long)(n * (n + 1)), MPFR_RNDN);
            mpfr_sub(t, t, p2, MPFR_RNDN);
            mpfr_sqr(p2, u, MPFR_RNDN); mpfr_ui_sub(p2, 1, p2, MPFR_RNDN);
            mpfr_div(dq, t, p2, MPFR_RNDN);
            break;
        }
    }
    mpfr_clears(p0, p1, p2, d0, d1, d2, t, Ps, Psm1, dPs, dPsm1, (mpfr_ptr)0);
}

/* Solve M X = R (n x n, nrhs columns; row-major M[i*n+j], R[i*nrhs+k]) in
 * place by Gaussian elimination with partial pivoting.  X overwrites R. */
static bool gauss_mp(int n, int nrhs, mpfr_t* M, mpfr_t* R, long bits) {
    mpfr_t f, t;
    mpfr_inits2(bits, f, t, (mpfr_ptr)0);
    bool ok = true;
    for (int k = 0; k < n && ok; k++) {
        int p = k;
        for (int i = k + 1; i < n; i++)
            if (mpfr_cmpabs(M[i * n + k], M[p * n + k]) > 0) p = i;
        if (mpfr_zero_p(M[p * n + k])) { ok = false; break; }
        if (p != k) {
            for (int j = 0; j < n; j++) mpfr_swap(M[k * n + j], M[p * n + j]);
            for (int j = 0; j < nrhs; j++) mpfr_swap(R[k * nrhs + j], R[p * nrhs + j]);
        }
        for (int i = k + 1; i < n; i++) {
            mpfr_div(f, M[i * n + k], M[k * n + k], MPFR_RNDN);
            for (int j = k; j < n; j++) { mpfr_mul(t, f, M[k * n + j], MPFR_RNDN); mpfr_sub(M[i * n + j], M[i * n + j], t, MPFR_RNDN); }
            for (int j = 0; j < nrhs; j++) { mpfr_mul(t, f, R[k * nrhs + j], MPFR_RNDN); mpfr_sub(R[i * nrhs + j], R[i * nrhs + j], t, MPFR_RNDN); }
        }
    }
    for (int k = n - 1; k >= 0 && ok; k--)
        for (int j = 0; j < nrhs; j++) {
            for (int i = k + 1; i < n; i++) { mpfr_mul(t, M[k * n + i], R[i * nrhs + j], MPFR_RNDN); mpfr_sub(R[k * nrhs + j], R[k * nrhs + j], t, MPFR_RNDN); }
            mpfr_div(R[k * nrhs + j], R[k * nrhs + j], M[k * n + k], MPFR_RNDN);
        }
    mpfr_clears(f, t, (mpfr_ptr)0);
    return ok;
}

static mpfr_t* mpvec(int n, long bits) {
    mpfr_t* v = malloc(sizeof(mpfr_t) * (size_t)(n > 0 ? n : 1));
    for (int i = 0; i < n; i++) { mpfr_init2(v[i], bits); mpfr_set_ui(v[i], 0, MPFR_RNDN); }
    return v;
}
static void mpvec_free(mpfr_t* v, int n) { for (int i = 0; i < n; i++) mpfr_clear(v[i]); free(v); }

bool nds_irk_tableau_mpfr(int fam, int s, long obits, mpfr_t* Aout, mpfr_t* bout, mpfr_t* cout) {
    if (fam < 0 || fam >= NDS_IRK_NFAMILIES || s < 1 || s > NDS_IRK_MAXSTAGES) return false;
    if ((fam == NDS_IRK_LOBATTO_IIIA || fam == NDS_IRK_LOBATTO_IIIB || fam == NDS_IRK_LOBATTO_IIIC) && s < 2)
        return false;
    long bits = obits + 32 + 4 * s;              /* guard bits for the solves */
    bool has0, has1;
    int ni = interior_count(fam, s, &has0, &has1);
    double ud[NDS_IRK_MAXSTAGES + 2];
    if (ni > 0 && interior_roots_d(fam, s, ni, ud) != ni) return false;
    mpfr_t* c = mpvec(s, bits);
    mpfr_t u, q, dq, du;
    mpfr_inits2(bits, u, q, dq, du, (mpfr_ptr)0);
    int pos = 0;
    if (has0) mpfr_set_ui(c[pos++], 0, MPFR_RNDN);
    for (int r = 0; r < ni; r++) {
        mpfr_set_d(u, ud[r], MPFR_RNDN);
        /* Newton at the working precision: quadratic, ~log2(bits/50) + 2 steps */
        for (int it = 0; it < 64; it++) {
            nodepoly_mp(fam, s, u, q, dq, bits);
            if (mpfr_zero_p(dq)) break;
            mpfr_div(du, q, dq, MPFR_RNDN);
            mpfr_sub(u, u, du, MPFR_RNDN);
            if (mpfr_zero_p(du) || (mpfr_get_exp(du) < mpfr_get_exp(u) - bits + 4)) break;
        }
        /* x = (u + 1) / 2 */
        mpfr_add_ui(c[pos], u, 1, MPFR_RNDN); mpfr_div_2ui(c[pos], c[pos], 1, MPFR_RNDN);
        pos++;
    }
    if (has1) mpfr_set_ui(c[pos++], 1, MPFR_RNDN);
    mpfr_clears(u, q, dq, du, (mpfr_ptr)0);

    /* V^T: M[k][j] = c_j^k  (k = 0..s-1) */
    mpfr_t* M = mpvec(s * s, bits);
    mpfr_t* R = mpvec(s * s, bits);
    mpfr_t* b = mpvec(s, bits);
    mpfr_t* A = mpvec(s * s, bits);
    mpfr_t t;
    mpfr_init2(t, bits);
    bool ok = true;
    #define FILL_VT() do { for (int k = 0; k < s; k++) for (int j = 0; j < s; j++) \
        mpfr_pow_ui(M[k * s + j], c[j], (unsigned long)k, MPFR_RNDN); } while (0)
    /* b: sum_j b_j c_j^k = 1/(k+1) */
    FILL_VT();
    for (int k = 0; k < s; k++) { mpfr_set_ui(b[k], 1, MPFR_RNDN); mpfr_div_ui(b[k], b[k], (unsigned long)(k + 1), MPFR_RNDN); }
    ok = gauss_mp(s, 1, M, b, bits);
    if (ok) {
        if (fam == NDS_IRK_GAUSS || fam == NDS_IRK_RADAU_IIA || fam == NDS_IRK_LOBATTO_IIIA) {
            /* C(s): for each row i, sum_j a_ij c_j^k = c_i^(k+1)/(k+1): V^T a_i = r_i;
             * all rows at once as the columns of R */
            FILL_VT();
            for (int k = 0; k < s; k++)
                for (int i = 0; i < s; i++) {
                    mpfr_pow_ui(R[k * s + i], c[i], (unsigned long)(k + 1), MPFR_RNDN);
                    mpfr_div_ui(R[k * s + i], R[k * s + i], (unsigned long)(k + 1), MPFR_RNDN);
                }
            ok = gauss_mp(s, s, M, R, bits);
            /* R[j][i] = a_ij */
            for (int i = 0; ok && i < s; i++) for (int j = 0; j < s; j++) mpfr_set(A[i * s + j], R[j * s + i], MPFR_RNDN);
        } else if (fam == NDS_IRK_RADAU_IA || fam == NDS_IRK_LOBATTO_IIIB) {
            /* D(s): for each column j, sum_i b_i c_i^k a_ij = b_j (1 - c_j^(k+1))/(k+1) */
            for (int k = 0; k < s; k++)
                for (int i = 0; i < s; i++) {
                    mpfr_pow_ui(M[k * s + i], c[i], (unsigned long)k, MPFR_RNDN);
                    mpfr_mul(M[k * s + i], M[k * s + i], b[i], MPFR_RNDN);
                }
            for (int k = 0; k < s; k++)
                for (int j = 0; j < s; j++) {
                    mpfr_pow_ui(t, c[j], (unsigned long)(k + 1), MPFR_RNDN);
                    mpfr_ui_sub(t, 1, t, MPFR_RNDN);
                    mpfr_mul(t, t, b[j], MPFR_RNDN);
                    mpfr_div_ui(R[k * s + j], t, (unsigned long)(k + 1), MPFR_RNDN);
                }
            ok = gauss_mp(s, s, M, R, bits);
            for (int i = 0; ok && i < s; i++) for (int j = 0; j < s; j++) mpfr_set(A[i * s + j], R[i * s + j], MPFR_RNDN);
        } else {
            /* LobattoIIIC: a_i1 = b_1; sum_{j>=2} a_ij c_j^k = c_i^(k+1)/(k+1) - b_1 [k = 0]
             * for k = 0..s-2 (c_1 = 0) */
            int n = s - 1;
            mpfr_t* M2 = mpvec(n * n, bits);
            mpfr_t* R2 = mpvec(n * s, bits);
            for (int k = 0; k < n; k++)
                for (int j = 0; j < n; j++) mpfr_pow_ui(M2[k * n + j], c[j + 1], (unsigned long)k, MPFR_RNDN);
            for (int k = 0; k < n; k++)
                for (int i = 0; i < s; i++) {
                    mpfr_pow_ui(t, c[i], (unsigned long)(k + 1), MPFR_RNDN);
                    mpfr_div_ui(R2[k * s + i], t, (unsigned long)(k + 1), MPFR_RNDN);
                    if (k == 0) mpfr_sub(R2[k * s + i], R2[k * s + i], b[0], MPFR_RNDN);
                }
            ok = gauss_mp(n, s, M2, R2, bits);
            for (int i = 0; ok && i < s; i++) {
                mpfr_set(A[i * s + 0], b[0], MPFR_RNDN);
                for (int j = 1; j < s; j++) mpfr_set(A[i * s + j], R2[(j - 1) * s + i], MPFR_RNDN);
            }
            mpvec_free(M2, n * n); mpvec_free(R2, n * s);
        }
    }
    #undef FILL_VT
    if (ok) {
        for (int i = 0; i < s * s; i++) mpfr_set(Aout[i], A[i], MPFR_RNDN);
        for (int i = 0; i < s; i++) { mpfr_set(bout[i], b[i], MPFR_RNDN); mpfr_set(cout[i], c[i], MPFR_RNDN); }
        /* exact zeros of the structure (Lobatto IIIA first row, IIIB last column) */
        if (fam == NDS_IRK_LOBATTO_IIIA) for (int j = 0; j < s; j++) mpfr_set_ui(Aout[j], 0, MPFR_RNDN);
        if (fam == NDS_IRK_LOBATTO_IIIB) for (int i = 0; i < s; i++) mpfr_set_ui(Aout[i * s + s - 1], 0, MPFR_RNDN);
    }
    mpfr_clear(t);
    mpvec_free(c, s); mpvec_free(M, s * s); mpvec_free(R, s * s); mpvec_free(b, s); mpvec_free(A, s * s);
    return ok;
}
#endif /* USE_MPFR */

/* ------------------------ machine (cached) ------------------------ */
typedef struct { bool done, ok; double* A; double* b; double* c; } TabCache;
static TabCache tab_cache[NDS_IRK_NFAMILIES][NDS_IRK_MAXSTAGES + 1];

#ifndef USE_MPFR
/* Without MPFR: the same algorithm in long double. */
static bool gauss_ld(int n, int nrhs, long double* M, long double* R) {
    for (int k = 0; k < n; k++) {
        int p = k;
        for (int i = k + 1; i < n; i++) if (fabsl(M[i * n + k]) > fabsl(M[p * n + k])) p = i;
        if (M[p * n + k] == 0.0L) return false;
        if (p != k) {
            for (int j = 0; j < n; j++) { long double x = M[k * n + j]; M[k * n + j] = M[p * n + j]; M[p * n + j] = x; }
            for (int j = 0; j < nrhs; j++) { long double x = R[k * nrhs + j]; R[k * nrhs + j] = R[p * nrhs + j]; R[p * nrhs + j] = x; }
        }
        for (int i = k + 1; i < n; i++) {
            long double f = M[i * n + k] / M[k * n + k];
            for (int j = k; j < n; j++) M[i * n + j] -= f * M[k * n + j];
            for (int j = 0; j < nrhs; j++) R[i * nrhs + j] -= f * R[k * nrhs + j];
        }
    }
    for (int k = n - 1; k >= 0; k--)
        for (int j = 0; j < nrhs; j++) {
            for (int i = k + 1; i < n; i++) R[k * nrhs + j] -= M[k * n + i] * R[i * nrhs + j];
            R[k * nrhs + j] /= M[k * n + k];
        }
    return true;
}

static long double powl_i(long double x, int k) { long double r = 1.0L; while (k-- > 0) r *= x; return r; }

static bool tableau_ld(int fam, int s, double* Ad, double* bd, double* cd) {
    bool has0, has1;
    int ni = interior_count(fam, s, &has0, &has1);
    double ud[NDS_IRK_MAXSTAGES + 2];
    if (ni > 0 && interior_roots_d(fam, s, ni, ud) != ni) return false;
    long double c[NDS_IRK_MAXSTAGES], b[NDS_IRK_MAXSTAGES];
    long double M[NDS_IRK_MAXSTAGES * NDS_IRK_MAXSTAGES], R[NDS_IRK_MAXSTAGES * NDS_IRK_MAXSTAGES];
    long double A[NDS_IRK_MAXSTAGES * NDS_IRK_MAXSTAGES];
    int pos = 0;
    if (has0) c[pos++] = 0.0L;
    for (int r = 0; r < ni; r++) c[pos++] = ((long double)ud[r] + 1.0L) / 2.0L;
    if (has1) c[pos++] = 1.0L;
    for (int k = 0; k < s; k++) { for (int j = 0; j < s; j++) M[k * s + j] = powl_i(c[j], k); b[k] = 1.0L / (k + 1); }
    if (!gauss_ld(s, 1, M, b)) return false;
    if (fam == NDS_IRK_GAUSS || fam == NDS_IRK_RADAU_IIA || fam == NDS_IRK_LOBATTO_IIIA) {
        for (int k = 0; k < s; k++) for (int j = 0; j < s; j++) M[k * s + j] = powl_i(c[j], k);
        for (int k = 0; k < s; k++) for (int i = 0; i < s; i++) R[k * s + i] = powl_i(c[i], k + 1) / (k + 1);
        if (!gauss_ld(s, s, M, R)) return false;
        for (int i = 0; i < s; i++) for (int j = 0; j < s; j++) A[i * s + j] = R[j * s + i];
    } else if (fam == NDS_IRK_RADAU_IA || fam == NDS_IRK_LOBATTO_IIIB) {
        for (int k = 0; k < s; k++) for (int i = 0; i < s; i++) M[k * s + i] = b[i] * powl_i(c[i], k);
        for (int k = 0; k < s; k++) for (int j = 0; j < s; j++) R[k * s + j] = b[j] * (1.0L - powl_i(c[j], k + 1)) / (k + 1);
        if (!gauss_ld(s, s, M, R)) return false;
        for (int i = 0; i < s * s; i++) A[i] = R[i];
    } else {
        int n = s - 1;
        for (int k = 0; k < n; k++) for (int j = 0; j < n; j++) M[k * n + j] = powl_i(c[j + 1], k);
        for (int k = 0; k < n; k++) for (int i = 0; i < s; i++) R[k * s + i] = powl_i(c[i], k + 1) / (k + 1) - (k == 0 ? b[0] : 0.0L);
        if (!gauss_ld(n, s, M, R)) return false;
        for (int i = 0; i < s; i++) { A[i * s] = b[0]; for (int j = 1; j < s; j++) A[i * s + j] = R[(j - 1) * s + i]; }
    }
    for (int i = 0; i < s * s; i++) Ad[i] = (double)A[i];
    for (int i = 0; i < s; i++) { bd[i] = (double)b[i]; cd[i] = (double)c[i]; }
    if (fam == NDS_IRK_LOBATTO_IIIA) for (int j = 0; j < s; j++) Ad[j] = 0.0;
    if (fam == NDS_IRK_LOBATTO_IIIB) for (int i = 0; i < s; i++) Ad[i * s + s - 1] = 0.0;
    return true;
}
#endif

bool nds_irk_tableau(int fam, int s, double* A, double* b, double* c) {
    if (fam < 0 || fam >= NDS_IRK_NFAMILIES || s < 1 || s > NDS_IRK_MAXSTAGES) return false;
    TabCache* tc = &tab_cache[fam][s];
    if (!tc->done) {
        tc->done = true;
        tc->A = malloc(sizeof(double) * (size_t)(s * s));
        tc->b = malloc(sizeof(double) * (size_t)s);
        tc->c = malloc(sizeof(double) * (size_t)s);
        if (!tc->A || !tc->b || !tc->c) { tc->ok = false; return false; }
#ifdef USE_MPFR
        mpfr_t* Am = mpvec(s * s, 128);
        mpfr_t* bm = mpvec(s, 128);
        mpfr_t* cm = mpvec(s, 128);
        tc->ok = nds_irk_tableau_mpfr(fam, s, 128, Am, bm, cm);
        if (tc->ok) {
            for (int i = 0; i < s * s; i++) tc->A[i] = mpfr_get_d(Am[i], MPFR_RNDN);
            for (int i = 0; i < s; i++) { tc->b[i] = mpfr_get_d(bm[i], MPFR_RNDN); tc->c[i] = mpfr_get_d(cm[i], MPFR_RNDN); }
        }
        mpvec_free(Am, s * s); mpvec_free(bm, s); mpvec_free(cm, s);
#else
        tc->ok = tableau_ld(fam, s, tc->A, tc->b, tc->c);
#endif
    }
    if (!tc->ok) return false;
    memcpy(A, tc->A, sizeof(double) * (size_t)(s * s));
    memcpy(b, tc->b, sizeof(double) * (size_t)s);
    memcpy(c, tc->c, sizeof(double) * (size_t)s);
    return true;
}
