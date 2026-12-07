/*
 * gb_fglm_sparse.c -- sparse FGLM mod p in shape position (G3.7).
 *
 * See gb_fglm_sparse.h for what is computed and why it is exact.  The steps:
 *
 *  1. The sequence.  u_0 = r (pseudo-random, from seed and p), u_{j+1} =
 *     T^t u_j, so that u_j . v = r . T^j v.  Then a_j = u_j[one_idx] for
 *     j < 2D and b_ij = u_j . NF(x_i) for j < D.  (T^t u)[c] is u[src[c]] for
 *     a shift column and a dot product with the dense column otherwise:
 *     O(D + nd D) per step.  For p < 2^32 the vectors and dense columns are
 *     held as 32-bit residues and the dot products split each 64-bit
 *     product into halves summed separately (vectorisable, one reduction).
 *  2. Berlekamp-Massey, incrementally, on a_0, a_1, ...: the connection
 *     polynomial C (C_0 = 1) and the linear complexity L.  For a sequence of
 *     linear complexity D the complexity profile follows N / 2 within a few
 *     terms (a gap of 2k terms has probability about p^-k); when N - 2L
 *     reaches the gap (sfglm_gap) the complexity is almost surely below D -- the
 *     ideal is not in shape position -- and the sequence stops there, so a
 *     non-shape ideal costs about 2 deg(h) steps rather than 2D.  The stop is
 *     a decline, so it can only cost speed (the dense run), never a result.
 *  3. h(z) = z^D C(1/z), monic of degree D when L = D.
 *  4. The generating series sum_j a_j z^-(j+1) = N_0 / h, and likewise N_i
 *     for b_ij: N = the polynomial part of h(z) sum_{j<D} s_j z^-(j+1), i.e.
 *     the top D coefficients of h(z) S(z), S(z) = sum_{j<D} s_j z^(D-1-j).
 *     With l(f) = r . NF(f), N_i(z) = l(g_i(w) (h(z) - h(w)) / (z - w)), and
 *     (g_i(z) - g_i(w)) / (z - w) times h(w) = 0 in the quotient gives
 *     N_i = g_i N_0 mod h.  N_0 is a unit mod h exactly when L = D (the
 *     series is then in lowest terms), so g_i = N_i N_0^-1 mod h.
 *
 * TimeConstrained: tc_deadline_passed is polled every 32 steps of the
 * sequence; on expiry everything is freed and -1 returned (the caller
 * unwinds as for the dense run).
 */
#include "gb_fglm_sparse.h"

#ifdef USE_FLINT
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <flint/longlong.h>
#include <flint/ulong_extras.h>
#include <flint/nmod_poly.h>

#include "core.h"            /* tc_deadline_passed */

/* N - 2L at which the sequence is judged to have complexity below D: a gap
 * of 2k terms in a sequence of complexity D has probability about p^-k, so
 * the gap is chosen for p^-(gap/2) < 2^-48, between 8 and 48 terms. */
static slong sfglm_gap(ulong p) {
    slong bits = (slong)FLINT_BIT_COUNT(p) - 1;          /* log2 p, rounded down */
    slong k = bits > 0 ? (48 + bits - 1) / bits : 48;
    slong g = 2 * k;
    return g < 8 ? 8 : (g > 48 ? 48 : g);
}

/* The kernel also runs on mp_parallel_for workers (the per-prime images of
 * the Q lifts), so it keeps no state there but the test counters: the switch
 * is the environment (getenv, read per call; nothing sets it concurrently) or
 * the tests' override, set between calls, and the counters are bumped
 * atomically where the compiler offers it. */
static int sfglm_force = -1;        /* tests: -1 the environment, 0 off, 1 on */
static long sfglm_hits = 0, sfglm_declines = 0;

#if defined(__GNUC__) || defined(__clang__)
#define SFGLM_COUNT(c) ((void)__atomic_fetch_add(&(c), 1L, __ATOMIC_RELAXED))
#else
#define SFGLM_COUNT(c) ((void)((c)++))
#endif

int gb_fglm_sparse_enabled(void) {
    if (sfglm_force >= 0) return sfglm_force;
    const char* e = getenv("MATHILDA_GB_SPARSEFGLM");
    return !(e && (strcmp(e, "off") == 0 || strcmp(e, "0") == 0));
}

long gb_fglm_sparse_set(int on) {
    sfglm_force = on < 0 ? -1 : (on ? 1 : 0);
    return sfglm_hits;
}

long gb_fglm_sparse_declines(void) { return sfglm_declines; }

/* splitmix64: the vector r, reproducible from (seed, p). */
static ulong sfglm_next(ulong* s) {
    ulong z = (*s += UWORD(0x9E3779B97F4A7C15));
    z = (z ^ (z >> 30)) * UWORD(0xBF58476D1CE4E5B9);
    z = (z ^ (z >> 27)) * UWORD(0x94D049BB133111EB);
    return z ^ (z >> 31);
}

/* a . b mod p over n entries (residues < p).  Products are summed exactly in
 * three words and reduced once. */
static ulong sfglm_dot(const ulong* a, const ulong* b, slong n, nmod_t mod) {
    ulong t2 = 0, t1 = 0, t0 = 0;
    if (mod.n < (UWORD(1) << 32)) {               /* products fit one word */
        for (slong k = 0; k < n; k++) {
            ulong pr = a[k] * b[k];
            add_ssaaaa(t1, t0, t1, t0, UWORD(0), pr);
        }
        if (t1 >= mod.n) t1 = n_mod2_preinv(t1, mod.n, mod.ninv);
        return n_ll_mod_preinv(t1, t0, mod.n, mod.ninv);
    }
    for (slong k = 0; k < n; k++) {
        ulong hi, lo;
        umul_ppmm(hi, lo, a[k], b[k]);
        add_sssaaaaaa(t2, t1, t0, t2, t1, t0, UWORD(0), hi, lo);
    }
    return n_lll_mod_preinv(t2, t1, t0, mod.n, mod.ninv);
}

/* The same for p < 2^32 on 32-bit residues: each product < 2^64 is split
 * into its two halves, summed in two 64-bit words (exact for n < 2^32), so
 * the loop is the vector unit's 32 x 32 -> 64 multiply and two adds. */
static ulong sfglm_dot32(const uint32_t* a, const uint32_t* b, slong n, nmod_t mod) {
    uint64_t lo = 0, hi = 0;
    for (slong k = 0; k < n; k++) {
        uint64_t pr = (uint64_t)a[k] * b[k];
        lo += pr & UINT64_C(0xFFFFFFFF);
        hi += pr >> 32;
    }
    /* hi 2^32 + lo as two words */
    ulong w1 = (ulong)(hi >> 32), w0 = (ulong)(hi << 32);
    ulong s0 = w0 + (ulong)lo;
    w1 += s0 < w0;
    if (w1 >= mod.n) w1 = n_mod2_preinv(w1, mod.n, mod.ninv);
    return n_ll_mod_preinv(w1, s0, mod.n, mod.ninv);
}

/* N = the top D coefficients of h(z) S(z), S(z) = sum_{j<D} s_j z^(D-1-j). */
static void sfglm_numerator(nmod_poly_t N, const nmod_poly_t h, const ulong* s, slong D, nmod_poly_t tmp) {
    nmod_poly_zero(tmp);
    for (slong j = 0; j < D; j++) if (s[j]) nmod_poly_set_coeff_ui(tmp, D - 1 - j, s[j]);
    nmod_poly_mul(N, h, tmp);
    nmod_poly_shift_right(N, N, D);
}

int gb_fglm_sparse_shape(const GbSparseMul* T, slong one_idx, slong nx, const slong* xs,
                         const ulong* xv, nmod_t mod, ulong seed, ulong* hc, ulong* gc) {
    slong D = T->D, nd = T->nd;
    if (D < 1 || one_idx < 0 || one_idx >= D) { SFGLM_COUNT(sfglm_declines); return 0; }
    slong N2 = 2 * D, gap = sfglm_gap(mod.n);
    /* p < 2^32: the vectors and the dense columns as 32-bit residues */
    int w32 = mod.n < (UWORD(1) << 32);
    ulong* u = NULL; ulong* u2 = NULL;
    uint32_t* v = NULL; uint32_t* v2 = NULL; uint32_t* d32 = NULL; uint32_t* x32 = NULL;
    if (w32) {
        v = flint_malloc((size_t)D * sizeof(uint32_t));
        v2 = flint_malloc((size_t)D * sizeof(uint32_t));
        d32 = flint_malloc((size_t)((nd ? nd : 1) * D) * sizeof(uint32_t));
        for (slong k = 0; k < nd * D; k++) d32[k] = (uint32_t)T->dense[k];
        x32 = flint_malloc((size_t)((nx ? nx : 1) * D) * sizeof(uint32_t));
        for (slong i = 0; i < nx; i++)
            if (xs[i] < 0) for (slong k = 0; k < D; k++) x32[i * D + k] = (uint32_t)xv[i * D + k];
    } else {
        u = flint_malloc((size_t)D * sizeof(ulong));
        u2 = flint_malloc((size_t)D * sizeof(ulong));
    }
    ulong* a = flint_malloc((size_t)N2 * sizeof(ulong));
    ulong* b = flint_calloc((size_t)((nx ? nx : 1) * D), sizeof(ulong));
    /* Berlekamp-Massey state: C current, B the copy before the last length
     * change, both of degree <= L <= D */
    ulong* C = flint_calloc((size_t)(D + 1), sizeof(ulong));
    ulong* B = flint_calloc((size_t)(D + 1), sizeof(ulong));
    ulong* Tm = flint_malloc((size_t)(D + 1) * sizeof(ulong));
    slong L = 0, m = 1;
    ulong bd = 1;                       /* the discrepancy at the last change */
    C[0] = 1; B[0] = 1;
    int res = 1;

    ulong st = seed ^ (mod.n * UWORD(0x2545F4914F6CDD1D));
    for (slong c = 0; c < D; c++) {
        ulong r = n_mod2_preinv(sfglm_next(&st), mod.n, mod.ninv);
        if (w32) v[c] = (uint32_t)r; else u[c] = r;
    }

    slong N = 0;
    for (slong j = 0; j < N2; j++) {
        if ((j & 31) == 31 && tc_deadline_passed()) { res = -1; break; }
        a[j] = w32 ? v[one_idx] : u[one_idx];
        if (j < D)
            for (slong i = 0; i < nx; i++) {
                if (xs[i] >= 0) b[i * D + j] = w32 ? v[xs[i]] : u[xs[i]];
                else b[i * D + j] = w32 ? sfglm_dot32(v, x32 + i * D, D, mod) : sfglm_dot(u, xv + i * D, D, mod);
            }
        /* Berlekamp-Massey with a_j: the discrepancy, then the update */
        {
            ulong d = a[j];
            for (slong i = 1; i <= L; i++)
                if (C[i]) d = nmod_add(d, nmod_mul(C[i], a[j - i], mod), mod);
            N = j + 1;
            if (d == 0) m++;
            else {
                ulong coef = nmod_mul(d, n_invmod(bd, mod.n), mod);   /* C -= coef z^m B */
                int grow = 2 * L <= j;
                slong Lnew = grow ? j + 1 - L : L;
                if (Lnew > D) { res = 0; break; }      /* impossible: T is D x D */
                if (grow) memcpy(Tm, C, (size_t)(D + 1) * sizeof(ulong));
                for (slong i = 0; i + m <= D; i++)
                    if (B[i]) C[i + m] = nmod_sub(C[i + m], nmod_mul(coef, B[i], mod), mod);
                if (grow) {
                    L = Lnew;
                    memcpy(B, Tm, (size_t)(D + 1) * sizeof(ulong));
                    bd = d; m = 1;
                } else m++;
            }
        }
        if (N - 2 * L >= gap) { res = 0; break; }      /* complexity < D: decline */
        if (j + 1 == N2) break;
        /* u <- T^t u */
        if (w32) {
            for (slong c = 0; c < D; c++) {
                slong s = T->src[c];
                v2[c] = (uint32_t)(s >= 0 ? v[s] : sfglm_dot32(d32 + (-1 - s) * D, v, D, mod));
            }
            { uint32_t* t = v; v = v2; v2 = t; }
        } else {
            for (slong c = 0; c < D; c++) {
                slong s = T->src[c];
                u2[c] = s >= 0 ? u[s] : sfglm_dot(T->dense + (-1 - s) * D, u, D, mod);
            }
            { ulong* t = u; u = u2; u2 = t; }
        }
    }
    if (res == 1 && L != D) res = 0;
    if (res == 1) {
        nmod_poly_t h, N0, Ni, inv, tmp;
        nmod_poly_init_preinv(h, mod.n, mod.ninv);
        nmod_poly_init_preinv(N0, mod.n, mod.ninv);
        nmod_poly_init_preinv(Ni, mod.n, mod.ninv);
        nmod_poly_init_preinv(inv, mod.n, mod.ninv);
        nmod_poly_init_preinv(tmp, mod.n, mod.ninv);
        for (slong k = 0; k <= D; k++) nmod_poly_set_coeff_ui(h, k, C[D - k]);
        /* h monic of degree D: C_0 = 1 */
        sfglm_numerator(N0, h, a, D, tmp);
        if (!nmod_poly_invmod(inv, N0, h)) res = 0;    /* cannot happen when L = D */
        if (res == 1) {
            for (slong k = 0; k < D; k++) hc[k] = nmod_neg(nmod_poly_get_coeff_ui(h, k), mod);
            for (slong i = 0; i < nx; i++) {
                sfglm_numerator(Ni, h, b + i * D, D, tmp);
                nmod_poly_mulmod(Ni, Ni, inv, h);
                for (slong k = 0; k < D; k++) gc[i * D + k] = nmod_poly_get_coeff_ui(Ni, k);
            }
        }
        nmod_poly_clear(h); nmod_poly_clear(N0); nmod_poly_clear(Ni);
        nmod_poly_clear(inv); nmod_poly_clear(tmp);
    }
    flint_free(u); flint_free(u2); flint_free(v); flint_free(v2); flint_free(d32); flint_free(x32);
    flint_free(a); flint_free(b);
    flint_free(C); flint_free(B); flint_free(Tm);
    if (res == 1) SFGLM_COUNT(sfglm_hits);
    else if (res == 0) SFGLM_COUNT(sfglm_declines);
    return res;
}

#endif /* USE_FLINT */
