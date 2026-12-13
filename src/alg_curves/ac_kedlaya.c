/*
 * ac_kedlaya.c
 * ------------
 * The L-polynomial of a superelliptic curve y^m = F(x) over GF(p) by p-adic
 * cohomology: Kedlaya's algorithm (m = 2) and its generalisation by Gaudry
 * and Guerel (m >= 3).  c["LPolynomial", Modulus -> p] for a curve of degree
 * 2 in y, or of the binomial form a_m(x) y^m + a_0(x).  It is {a_0 = 1, a_1,
 * ..., a_2g}, L(T) = Prod_i (1 - alpha_i T) the numerator of the zeta
 * function of the smooth model of the curve mod p, so #Jac(GF(p)) = L(1) and
 * N_1 = p + 1 + a_1.
 *
 * WHY.  The place counts N_1..N_g (ac_zeta.c) cost about p^g: Trager's
 * general torsion (src/internal/trager/TorsionGeneral.m) could take a first
 * prime only while p^genus <= 4*10^7, so genus >= 14 at p = 5 had none.
 * These algorithms cost polynomial time in g and log p (linear in p).
 *
 * THE MODEL.  m = 2: F(z, y) = a2 y^2 + a1 y + a0 is birational over GF(p)
 * (p odd, a2 != 0 mod p) to w^2 = D(z), D = a1^2 - 4 a0 a2 (w = 2 a2 y + a1).
 * m >= 3: a_m y^m + a_0 is birational to w^m = D(z), D = -a_0 a_m^(m-1)
 * (w = a_m y).  D mod p = c Prod f_i^e_i (squarefree decomposition); w / Prod
 * f_i^(e_i quo m) satisfies w^m = c Prod f_i^(e_i mod m), and the model is
 * w^m = F(z) when every e_i mod m is 0 or 1 (otherwise no answer).  For m = 2
 * any degree d >= 3 of F is taken (an even d has two points at infinity, see
 * below); for m >= 3 gcd(m, d) = 1 is needed (one point at infinity), and a
 * d divisible by m is first reduced to d - 1 by z = z0 + 1/u at a root z0 of
 * F in GF(p).  The genus is (m - 1)(d - 1)/2 (d odd or m >= 3), (d - 2)/2
 * (m = 2, d even).
 *
 * THE ALGORITHM.  Lift F to Z_p (the same integer coefficients; the
 * Frobenius lift fixes them):
 *   sigma(x) = x^p,  sigma(y) = y^p (1 + E y^(-m p))^(1/m),  E = F(x^p) - F(x)^p,
 * E = 0 mod p, so the binomial series converges p-adically.  The basis of
 * H^1 is w_(i,j) = x^i y^(-j) dx, 0 <= i <= d - 2, 1 <= j <= m - 1 (for m = 2
 * and d even one more class, x^g dx/y, see below).  Then
 *   sigma(w_(i,j)) = p x^(p(i+1)-1) Sum_k c_(j,k) E^k y^(-p j - m p k) dx,
 *   c_(j,k) = binomial(-j/m, k)  (p-integral: p does not divide m),
 * truncated at k = K and written over ONE power of y:
 *   = p x^(p(i+1)-1) H_j y^(-s0) dx,   H_j = Sum_k c_(j,k) E^k F^(p(K-k)),
 *   s0 = p j + m p K.
 * The polynomial is expanded F-adically (divide and conquer), Sum_l r_l F^l
 * with deg r_l < d, so the form is Sum_l r_l y^(m l - s0) dx: a vector of
 * degree < d at each exponent s = s0 - m l, all congruent to j' = p j mod m.
 *   - y-reduction: for s > m, v y^(-s) dx with v = A F + B F' (deg v < d, the
 *     d x d matrices of v -> A and v -> B' precomputed from F'^(-1) mod F)
 *     is cohomologous to (A + m B'/(s - m)) y^(-(s-m)) dx, since
 *     d(B y^(-t)) = B' y^(-t) dx - (t/m) B F' y^(-t-m) dx;
 *   - the exponents s <= 0 are positive powers, y^(m q - j') = F^q y^(-j'),
 *     and join the polynomial T at s = j';
 *   - x-reduction of T y^(-j') dx: d(x^k y^(m - j')) = (m k x^(k-1) F +
 *     (m - j') x^k F') y^(-j') dx / m removes x^(k+d-1) (leading coefficient
 *     (m k + (m - j') d) lc(F)), down to the basis.
 * The column of w_(i,j) lands in the block of j' = p j mod m.
 * EXACTNESS.  Every step is exact arithmetic modulo p^W except the
 * truncation at K: a division by p^a u is made exact by scaling the state by
 * p^a and inverting only the unit u, the scale being tracked; the matrix of
 * Frobenius is F = G / p^S.  W is chosen so that F is known to the absolute
 * precision P = W - S.
 * PRECISION.  The characteristic polynomial of F is computed exactly from G
 * (fmpz_mat_charpoly) and divided by p^(iS).  Its coefficients are
 * conjugation invariant: written on the integral (crystalline) lattice M, on
 * which Frobenius is integral, an error of valuation P in F on the basis
 * lattice M0 (p^e M <= M0 <= M) changes them by valuation >= P - e only (not
 * i e: the minors are taken in M).  So each c_i(F) must come out p-integral
 * (a check) and is right modulo p^(P - e).  Truncating at K costs valuation
 * >= K + 2 - log_p(m p (K + 2)) - (the x-reduction's log term).  P and K are
 * chosen with generous margins over these logarithmic losses; the target
 * precision Nt makes p^Nt > 2 binomial(2g, i) p^(i/2) >= 2 |a_i| (Weil) for
 * i <= g, and a_(2g-i) = p^(g-i) a_i.
 * EVEN DEGREE (m = 2).  The (2g+1)-dimensional space adds the class of
 * x^g dx/y, whose image in the residues at the two points at infinity (sum
 * zero) is multiplied by eps p, eps = (lc(F)/p) (the points are swapped by
 * Frobenius when lc(F) is not a square): the characteristic polynomial is
 * P(T) (T - eps p), and P is recovered by c_i = e_i + eps p c_(i-1).
 * CHECKS (any failure: no answer, the caller declines).  Each c_i(F)
 * p-integral; the coefficients above g agree with the functional equation
 * (c_(2g-i) = p^(g-i) c_i) to the precision they are known; the Weil bound on
 * every a_i; N_1 = p + 1 + a_1 against a direct count of the points of
 * w^m = F(z).  The CALLER's soundness does not rest on these: the general
 * torsion asserts h cl = 0 (Lagrange) before reading an order off h = L(1),
 * and the order it reads is exact for ANY multiple h of it.
 */
#include "ac_internal.h"
#include "alg_curves.h"

#include "sym_names.h"
#ifdef USE_FLINT

#include <math.h>
#include <stdlib.h>
#include <string.h>

#include <flint/fmpz.h>
#include <flint/fmpz_vec.h>
#include <flint/fmpz_poly.h>
#include <flint/fmpz_mat.h>
#include <flint/fmpz_mod.h>
#include <flint/fmpz_mod_poly.h>
#include <flint/nmod_poly.h>
#include <flint/nmod_poly_factor.h>
#include <flint/ulong_extras.h>

#include "eval.h"
#include "core.h"
#include "checked_alloc.h"   /* mth_x*alloc: internal buffers never NULL */

/* a failed step or check: no answer (the line is kept for a debugger) */
static int kd_fail(int line) { (void)line; return 0; }

/* ceil(log_p(v)) for v >= 1 */
static slong kd_clog(double v, ulong p) {
    if (v <= 1.0) return 0;
    slong k = (slong)ceil(log(v) / log((double)p) - 1e-12);
    return k < 0 ? 0 : k;
}

/* v_p(m) for m >= 1 */
static slong kd_val(ulong m, ulong p) {
    slong v = 0;
    while (m % p == 0) { m /= p; v++; }
    return v;
}

/* the F-adic digits of R (deg R < 2^e d): out[off .. off + 2^e - 1];
 * qinv[e] is the inverse series of the reversal of qpow[e] (kd_qadic_top) */
static void kd_qadic(fmpz_mod_poly_struct* out, slong off, const fmpz_mod_poly_t R, slong e,
                     const fmpz_mod_poly_struct* qpow, const fmpz_mod_poly_struct* qinv,
                     const fmpz_mod_ctx_t ctx) {
    if (e == 0) {
        fmpz_mod_poly_set(out + off, R, ctx);
        return;
    }
    if (fmpz_mod_poly_degree(R, ctx) < fmpz_mod_poly_degree(qpow + (e - 1), ctx)) {
        /* every digit from 2^(e-1) up is zero */
        kd_qadic(out, off, R, e - 1, qpow, qinv, ctx);
        return;
    }
    fmpz_mod_poly_t hi, lo;
    fmpz_mod_poly_init(hi, ctx);
    fmpz_mod_poly_init(lo, ctx);
    /* len R <= 2 len(qpow[e-1]) - 2: the preinverted Newton division */
    fmpz_mod_poly_divrem_newton_n_preinv(hi, lo, R, qpow + (e - 1), qinv + (e - 1), ctx);
    kd_qadic(out, off, lo, e - 1, qpow, qinv, ctx);
    kd_qadic(out, off + ((slong)1 << (e - 1)), hi, e - 1, qpow, qinv, ctx);
    fmpz_mod_poly_clear(hi, ctx);
    fmpz_mod_poly_clear(lo, ctx);
}

/* kd_qadic with the inverses of the divisors computed once per level (WHY:
 * fmpz_mod_poly_divrem inverts its divisor on every call, 2^(ebits-e) times
 * per level) */
static void kd_qadic_top(fmpz_mod_poly_struct* out, const fmpz_mod_poly_t R, slong ebits,
                         const fmpz_mod_poly_struct* qpow, const fmpz_mod_ctx_t ctx) {
    fmpz_mod_poly_struct* qinv = flint_malloc(sizeof(fmpz_mod_poly_struct) * (size_t)(ebits + 1));
    fmpz_mod_poly_t rev;
    fmpz_mod_poly_init(rev, ctx);
    for (slong e = 0; e <= ebits; e++) {
        fmpz_mod_poly_init(qinv + e, ctx);
        if (e < ebits) {
            slong len = fmpz_mod_poly_length(qpow + e, ctx);
            fmpz_mod_poly_reverse(rev, qpow + e, len, ctx);
            fmpz_mod_poly_inv_series(qinv + e, rev, len, ctx);
        }
    }
    kd_qadic(out, 0, R, ebits, qpow, qinv, ctx);
    for (slong e = 0; e <= ebits; e++) fmpz_mod_poly_clear(qinv + e, ctx);
    fmpz_mod_poly_clear(rev, ctx);
    flint_free(qinv);
}

/* The digits of x^p R from those of R = Sum_l r_l Q^l (deg r_l < deg Q), in
 * place: x^p r_l + carry = c Q + r'_l, low to high (deg carry < p).  One
 * division of degree < deg Q + p per digit, where expanding x^p R afresh
 * costs a divide and conquer over its full length (WHY: the basis columns
 * x^(p(i+1)-1) H differ by x^p; expanding each one was ~90% of the kernel's
 * time).  Returns 0 when the digits overflow ndig (no answer). */
static int kd_shift_digits(fmpz_mod_poly_struct* dig, slong ndig, const fmpz_mod_poly_t Q, ulong p,
                           const fmpz_mod_ctx_t ctx) {
    fmpz_mod_poly_t carry, t, q;
    fmpz_mod_poly_init(carry, ctx); fmpz_mod_poly_init(t, ctx); fmpz_mod_poly_init(q, ctx);
    for (slong l = 0; l < ndig; l++) {
        if (fmpz_mod_poly_is_zero(dig + l, ctx) && fmpz_mod_poly_is_zero(carry, ctx)) continue;
        fmpz_mod_poly_shift_left(t, dig + l, (slong)p, ctx);
        fmpz_mod_poly_add(t, t, carry, ctx);
        fmpz_mod_poly_divrem(q, dig + l, t, Q, ctx);
        fmpz_mod_poly_swap(carry, q, ctx);
    }
    int ok = fmpz_mod_poly_is_zero(carry, ctx);
    fmpz_mod_poly_clear(carry, ctx); fmpz_mod_poly_clear(t, ctx); fmpz_mod_poly_clear(q, ctx);
    return ok;
}

/* the number of points of the smooth model of w^m = F(z) over GF(p) (one
 * point at infinity, or for m = 2 and even degree 1 + (lc/p)) */
static slong kd_count_points(const nmod_poly_t Fp, slong m, ulong p) {
    slong d = nmod_poly_degree(Fp);
    ulong gm = n_gcd((ulong)m, p - 1);
    slong N = 0;
    for (ulong z = 0; z < p; z++) {
        ulong v = nmod_poly_evaluate_nmod(Fp, z);
        if (v == 0) N += 1;
        else if (n_powmod2(v, (p - 1) / gm, p) == 1) N += (slong)gm;
    }
    if (m == 2 && d % 2 == 0) N += 1 + n_jacobi((slong)nmod_poly_get_coeff_ui(Fp, d), p);
    else N += 1;
    return N;
}

/* binomial(-j/m, k) mod p^W (p does not divide m): (-1)^k Prod_(r<k) (j + m r)
 * / (m^k k!), p-integral, formed exactly and reduced */
static void kd_binom(fmpz_t out, slong j, slong m, slong k, ulong p, const fmpz_t pw) {
    fmpz_t num, den, t;
    fmpz_init(num); fmpz_init(den); fmpz_init(t);
    fmpz_one(num);
    for (slong r = 0; r < k; r++) fmpz_mul_ui(num, num, (ulong)(j + m * r));
    fmpz_fac_ui(den, (ulong)k);
    fmpz_set_ui(t, (ulong)m);
    fmpz_pow_ui(t, t, (ulong)k);
    fmpz_mul(den, den, t);
    /* strip p from both: the quotient is p-integral */
    fmpz_set_ui(t, p);
    while (fmpz_divisible(den, t)) { fmpz_divexact(den, den, t); fmpz_divexact(num, num, t); }
    fmpz_invmod(den, den, pw);
    fmpz_mul(out, num, den);
    if (k % 2 == 1) fmpz_neg(out, out);
    fmpz_mod(out, out, pw);
    fmpz_clear(num); fmpz_clear(den); fmpz_clear(t);
}

/* LEAN PRECISION.  The state of a reduction is stored as p^s times its true
 * value, exact mod p^W, s the sum of the valuations divided out so far.  The
 * true value of a partial reduction of an integral form of pole order s0 has
 * denominators at most p^floor(log_p(m s0)) (Kedlaya 2001, Lemmas 2-3;
 * Gaudry-Guerel for m >= 3), so the stored value is divisible by p^(s - lam)
 * and that content can be divided out (kd_content), keeping s near lam
 * instead of letting it grow to the sum over the whole chain (sy + sx, about
 * 60 of W = 90 digits at genus 14, p = 59).  Dividing the stored value by p^v
 * leaves it known mod p^(W - v): the padding is an error of p^(W - s) in the
 * true value at that stage, an integral form there, whose further reduction
 * loses at most lam_y + lam_x more.  So W = P + lam_y + lam_x + sbud covers
 * every scale up to the budget sbud, and a scale above it fails the run (the
 * caller then repeats it with the full scale, lean = 0).  The checks of
 * kd_finish apply to both runs. */
static slong kd_content(fmpz* v, slong n, ulong p, slong maxv) {
    slong c = maxv;
    fmpz_t t;
    fmpz_init(t);
    for (slong i = 0; i < n && c > 0; i++) {
        if (fmpz_is_zero(v + i)) continue;
        slong k = 0;
        fmpz_set(t, v + i);
        while (k < c && fmpz_divisible_si(t, (slong)p)) { fmpz_divexact_ui(t, t, p); k++; }
        c = k;
    }
    if (c > 0) {
        fmpz_set_ui(t, p);
        fmpz_pow_ui(t, t, (ulong)c);
        for (slong i = 0; i < n; i++) if (!fmpz_is_zero(v + i)) fmpz_divexact(v + i, v + i, t);
    }
    fmpz_clear(t);
    return c;
}

/*
 * The common tail: the matrix of Frobenius F = G / p^S (column i scaled by
 * p^(S - scol[i])), its characteristic polynomial, the coefficients a_0..a_2g
 * and the checks (p-integrality, the even-degree factor, Weil, the functional
 * equation, N_1 against a direct count of w^m = F(z)).  Fp is the model, of
 * degree d; nb the basis size.  Returns 1 with L filled, or 0.
 */
static int kd_finish(fmpz_mat_t G, const slong* scol, slong nb, slong g, slong W, slong Nt, int even,
                     const nmod_poly_t Fp, slong m, ulong p, fmpz* L) {
    slong d = nmod_poly_degree(Fp);
    int ok = 1;
    fmpz_t pw, tmp, tmp2, pa;
    fmpz_init(pw); fmpz_init(tmp); fmpz_init(tmp2); fmpz_init(pa);
    fmpz_set_ui(pw, p);
    fmpz_pow_ui(pw, pw, (ulong)W);
    {
    slong S = 0;
    for (slong i = 0; i < nb; i++) if (scol[i] > S) S = scol[i];
    if (W - S < Nt + 1) ok = kd_fail(__LINE__);
    for (slong i = 0; ok && i < nb; i++) {
        fmpz_set_ui(pa, p);
        fmpz_pow_ui(pa, pa, (ulong)(S - scol[i]));
        fmpz_fdiv_q_2exp(tmp, pw, 1);
        for (slong r = 0; r < nb; r++) {
            fmpz_mul(fmpz_mat_entry(G, r, i), fmpz_mat_entry(G, r, i), pa);
            fmpz_mod(fmpz_mat_entry(G, r, i), fmpz_mat_entry(G, r, i), pw);
            /* symmetric representative: smaller charpoly entries */
            if (fmpz_cmp(fmpz_mat_entry(G, r, i), tmp) > 0)
                fmpz_sub(fmpz_mat_entry(G, r, i), fmpz_mat_entry(G, r, i), pw);
        }
    }
    fmpz_poly_t cp;
    fmpz_poly_init(cp);
    if (ok) fmpz_mat_charpoly(cp, G);
    /* e_i: coefficient of T^(nb - i), divided by p^(i S), mod p^Nt */
    fmpz_t pn, pnh, ps;
    fmpz_init(pn); fmpz_init(pnh); fmpz_init(ps);
    fmpz_set_ui(pn, p);
    fmpz_pow_ui(pn, pn, (ulong)Nt);
    fmpz_fdiv_q_2exp(pnh, pn, 1);
    fmpz* e = _fmpz_vec_init(nb + 1);
    for (slong i = 0; ok && i <= nb; i++) {
        fmpz_poly_get_coeff_fmpz(tmp, cp, nb - i);
        fmpz_set_ui(ps, p);
        fmpz_pow_ui(ps, ps, (ulong)(i * S));
        fmpz_fdiv_qr(tmp, tmp2, tmp, ps);
        if (!fmpz_is_zero(tmp2)) { ok = kd_fail(__LINE__); break; }   /* not p-integral */
        fmpz_mod(e + i, tmp, pn);
    }
    /* c = e; for m = 2 and even degree c_i = e_i + eps p c_(i-1) */
    fmpz* c = _fmpz_vec_init(2 * g + 1);
    if (ok) {
        int eps = even ? n_jacobi((slong)nmod_poly_get_coeff_ui(Fp, d), p) : 0;
        for (slong i = 0; i <= 2 * g; i++) {
            fmpz_set(c + i, e + i);
            if (even && i > 0) {
                fmpz_mul_si(tmp, c + i - 1, (slong)eps * (slong)p);
                fmpz_add(c + i, c + i, tmp);
            }
            fmpz_mod(c + i, c + i, pn);
        }
        if (even) {
            /* the remainder of the division by (T - eps p): e_(2g+1) + eps p c_(2g) = 0 */
            fmpz_mul_si(tmp, c + 2 * g, (slong)eps * (slong)p);
            fmpz_add(tmp, tmp, e + 2 * g + 1);
            fmpz_mod(tmp, tmp, pn);
            if (!fmpz_is_zero(tmp)) ok = kd_fail(__LINE__);
        }
    }
    /* a_i, i <= g: symmetric residues; Weil; the functional equation */
    for (slong i = 0; ok && i <= g; i++) {
        fmpz_set(L + i, c + i);
        if (fmpz_cmp(L + i, pnh) > 0) fmpz_sub(L + i, L + i, pn);
        double lb = lgamma(2.0 * g + 1) - lgamma(i + 1.0) - lgamma(2.0 * g - i + 1) + (i / 2.0) * log((double)p);
        double av2 = fmpz_get_d(L + i);
        if (av2 < 0) av2 = -av2;
        if (av2 > 0 && log(av2) > lb + 1e-9) ok = kd_fail(__LINE__);
    }
    if (ok && !fmpz_is_one(L + 0)) ok = kd_fail(__LINE__);
    for (slong i = 1; ok && i <= g; i++) {
        /* a_(2g-i) = p^(g-i) a_i; the computed c_(2g-i) must agree mod p^Nt */
        fmpz_set_ui(ps, p);
        fmpz_pow_ui(ps, ps, (ulong)(g - i));
        fmpz_mul(L + 2 * g - i, L + i, ps);
        fmpz_mod(tmp, L + 2 * g - i, pn);
        if (!fmpz_equal(tmp, c + 2 * g - i)) ok = kd_fail(__LINE__);
    }
    if (ok) {
        fmpz_set_ui(ps, p);
        fmpz_pow_ui(ps, ps, (ulong)g);
        fmpz_set(L + 2 * g, ps);
        fmpz_mod(tmp, L + 2 * g, pn);
        if (!fmpz_equal(tmp, c + 2 * g)) ok = kd_fail(__LINE__);
    }
    /* N_1 = p + 1 + a_1 against a direct count */
    if (ok) {
        slong N1 = kd_count_points(Fp, m, p);
        if (fmpz_cmp_si(L + 1, N1 - (slong)p - 1) != 0) ok = kd_fail(__LINE__);
    }
    _fmpz_vec_clear(c, 2 * g + 1);
    _fmpz_vec_clear(e, nb + 1);
    fmpz_clear(pn); fmpz_clear(pnh); fmpz_clear(ps);
    fmpz_poly_clear(cp);
    }
    fmpz_clear(pw); fmpz_clear(tmp); fmpz_clear(tmp2); fmpz_clear(pa);
    return ok;
}

/*
 * The L-polynomial of w^m = F(z) over GF(p): F squarefree mod p of degree
 * d >= 3 (m = 2) or d >= 2 with gcd(m, d) = 1 (m >= 3); p prime, p odd, p
 * not dividing m.  L[0..2g] (fmpz, initialised by the caller).  Returns 1 on
 * success, 0 when a check failed (or on an abort).
 */
static int kd_lpoly(const nmod_poly_t Fp, slong m, ulong p, fmpz* L, slong* genus_out, int lean) {
    slong d = nmod_poly_degree(Fp);
    if (m < 2 || p < 3 || !n_is_prime(p) || (ulong)m % p == 0) return 0;
    int even = (m == 2 && d % 2 == 0);
    if (m == 2 ? d < 3 : (d < 2 || n_gcd((ulong)m, (ulong)d) != 1)) return 0;
    slong g = even ? (d - 2) / 2 : (m - 1) * (d - 1) / 2;
    if (g < 1) return 0;
    slong nb = (m - 1) * (d - 1);            /* basis size: 2g, or 2g + 1 */
    *genus_out = g;

    /* ---- precision ---------------------------------------------------- */
    slong Nt = 1;
    for (slong i = 1; i <= g; i++) {
        double lb = lgamma(2.0 * g + 1) - lgamma(i + 1.0) - lgamma(2.0 * g - i + 1) + log(2.0);
        slong ni = (slong)ceil(lb / log((double)p) + i / 2.0) + 1;
        if (ni > Nt) Nt = ni;
    }
    slong emarg = 2 * kd_clog(4.0 * m * d, p) + 2 * kd_clog(2.0 * m * p * (Nt + 10), p) + 4;
    slong P = Nt + emarg;
    slong K = P;
    while (K + 2 - kd_clog((double)m * p * (K + 2.0), p) - kd_clog(8.0 * m * d * p * (K + 1), p) < P) K++;
    /* the scale: y-reduction from s0 = p j + m p K down by m (divisions by
     * s - m), the x-reduction (divisions by m k + (m - j') d); bounds over j */
    slong sy = 0;
    for (slong j = 1; j < m; j++) {
        slong s0 = (slong)p * j + m * (slong)p * K, jp = (slong)(((ulong)j * p) % (ulong)m), v = 0;
        for (slong s = s0; s > jp; s -= m) v += kd_val((ulong)(s - m), p);
        if (v > sy) sy = v;
    }
    slong degRmax = (slong)p * (d - 1) - 1 + (slong)p * d * K;
    slong Lmax = degRmax / d;
    slong lmin = (slong)p * K;               /* the levels l with s <= 0 start above p K */
    slong Dx = d - 1 + (Lmax > lmin ? (Lmax - lmin + 1) * d : 0);
    slong sx = 0;
    for (slong jp = 1; jp < m; jp++) {
        slong v = 0;
        for (slong k = 0; k + d - 1 <= Dx; k++) v += kd_val((ulong)(m * k + (m - jp) * d), p);
        if (v > sx) sx = v;
    }
    /* lean precision (see kd_content): the scale budget and W */
    slong lam_y = kd_clog((double)m * ((double)p * (m - 1) + (double)m * p * K), p);
    slong lam_x = kd_clog((double)m * (Dx + 1.0) + (double)m * d, p);
    slong sbud = lam_y + lam_x + 4;
    slong W = P + sy + sx + 2;
    if (lean && P + lam_y + lam_x + sbud + 2 < W) W = P + lam_y + lam_x + sbud + 2;
    else lean = 0;

    fmpz_t pw, tmp, tmp2, pa;
    fmpz_init(pw); fmpz_init(tmp); fmpz_init(tmp2); fmpz_init(pa);
    fmpz_set_ui(pw, p);
    fmpz_pow_ui(pw, pw, (ulong)W);
    fmpz_mod_ctx_t ctx;
    fmpz_mod_ctx_init(ctx, pw);

    int ok = 1;
    fmpz_mod_poly_t Q, Qd, t, H, E, Pp, Ppow, R, X;
    fmpz_mod_poly_init(Q, ctx); fmpz_mod_poly_init(Qd, ctx); fmpz_mod_poly_init(t, ctx);
    fmpz_mod_poly_init(H, ctx); fmpz_mod_poly_init(E, ctx); fmpz_mod_poly_init(Pp, ctx);
    fmpz_mod_poly_init(Ppow, ctx); fmpz_mod_poly_init(R, ctx); fmpz_mod_poly_init(X, ctx);
    for (slong i = 0; i <= d; i++) {
        fmpz_set_ui(tmp, nmod_poly_get_coeff_ui(Fp, i));
        fmpz_mod_poly_set_coeff_fmpz(Q, i, tmp, ctx);
    }
    fmpz_mod_poly_derivative(Qd, Q, ctx);
    fmpz_t lcQ;
    fmpz_init(lcQ);
    fmpz_mod_poly_get_coeff_fmpz(lcQ, Q, d, ctx);

    /* ---- t = F'^(-1) mod F over Z/p^W: mod p, then Newton ---------------- */
    {
        nmod_poly_t qd, ti;
        nmod_poly_init(qd, p); nmod_poly_init(ti, p);
        nmod_poly_derivative(qd, Fp);
        if (!nmod_poly_invmod(ti, qd, Fp)) ok = kd_fail(__LINE__);
        for (slong i = 0; ok && i <= nmod_poly_degree(ti); i++) {
            fmpz_set_ui(tmp, nmod_poly_get_coeff_ui(ti, i));
            fmpz_mod_poly_set_coeff_fmpz(t, i, tmp, ctx);
        }
        nmod_poly_clear(qd); nmod_poly_clear(ti);
        fmpz_mod_poly_t u, two;
        fmpz_mod_poly_init(u, ctx); fmpz_mod_poly_init(two, ctx);
        fmpz_set_ui(tmp, 2);
        fmpz_mod_poly_set_coeff_fmpz(two, 0, tmp, ctx);
        for (slong prec = 1; ok && prec < W; prec *= 2) {
            fmpz_mod_poly_mulmod(u, t, Qd, Q, ctx);       /* t F' mod F */
            fmpz_mod_poly_sub(u, two, u, ctx);
            fmpz_mod_poly_mulmod(t, t, u, Q, ctx);
        }
        if (ok) {
            fmpz_mod_poly_mulmod(u, t, Qd, Q, ctx);
            if (fmpz_mod_poly_degree(u, ctx) != 0) ok = kd_fail(__LINE__);
            else {
                fmpz_mod_poly_get_coeff_fmpz(tmp, u, 0, ctx);
                if (!fmpz_is_one(tmp)) ok = kd_fail(__LINE__);
            }
        }
        fmpz_mod_poly_clear(u, ctx); fmpz_mod_poly_clear(two, ctx);
    }

    /* ---- the matrices of v -> A and v -> m B' on degree < d -------------- */
    fmpz* MA = _fmpz_vec_init(d * d);     /* MA[r*d + j]: coeff x^r of A_j */
    fmpz* MB = _fmpz_vec_init(d * d);     /* MB[r*d + j]: coeff x^r of m B_j' */
    {
        fmpz_mod_poly_t xj, Bj, Aj, rr, tq;
        fmpz_mod_poly_init(xj, ctx); fmpz_mod_poly_init(Bj, ctx); fmpz_mod_poly_init(Aj, ctx);
        fmpz_mod_poly_init(rr, ctx); fmpz_mod_poly_init(tq, ctx);
        for (slong j = 0; ok && j < d; j++) {
            fmpz_mod_poly_zero(xj, ctx);
            fmpz_one(tmp);
            fmpz_mod_poly_set_coeff_fmpz(xj, j, tmp, ctx);
            fmpz_mod_poly_mulmod(Bj, xj, t, Q, ctx);
            fmpz_mod_poly_mul(tq, Bj, Qd, ctx);
            fmpz_mod_poly_sub(tq, xj, tq, ctx);
            fmpz_mod_poly_divrem(Aj, rr, tq, Q, ctx);
            if (!fmpz_mod_poly_is_zero(rr, ctx)) { ok = kd_fail(__LINE__); break; }
            for (slong r = 0; r < d; r++) {
                fmpz_mod_poly_get_coeff_fmpz(MA + r * d + j, Aj, r, ctx);
                /* m B_j': coefficient of x^r is m (r + 1) b_(r+1) */
                fmpz_mod_poly_get_coeff_fmpz(tmp, Bj, r + 1, ctx);
                fmpz_mul_ui(tmp, tmp, (ulong)(m * (r + 1)));
                fmpz_mod(MB + r * d + j, tmp, pw);
            }
        }
        fmpz_mod_poly_clear(xj, ctx); fmpz_mod_poly_clear(Bj, ctx); fmpz_mod_poly_clear(Aj, ctx);
        fmpz_mod_poly_clear(rr, ctx); fmpz_mod_poly_clear(tq, ctx);
    }

    /* ---- E = F(x^p) - F^p, and the powers F^(2^e) ------------------------ */
    if (ok) {
        for (slong i = 0; i <= d; i++) {
            fmpz_mod_poly_get_coeff_fmpz(tmp, Q, i, ctx);
            fmpz_mod_poly_set_coeff_fmpz(E, i * (slong)p, tmp, ctx);   /* F(x^p) */
        }
        fmpz_mod_poly_pow(Pp, Q, p, ctx);                              /* F^p */
        fmpz_mod_poly_sub(E, E, Pp, ctx);
    }
    slong degRm = (slong)p * d * K + (slong)p * (d - 1);
    slong ndig = degRm / d + 1;
    slong ebits = 0;
    while (((slong)1 << ebits) < ndig) ebits++;
    fmpz_mod_poly_struct* qpow = flint_malloc(sizeof(fmpz_mod_poly_struct) * (size_t)(ebits + 1));
    for (slong e = 0; e <= ebits; e++) fmpz_mod_poly_init(qpow + e, ctx);
    fmpz_mod_poly_set(qpow + 0, Q, ctx);
    for (slong e = 1; ok && e <= ebits; e++) fmpz_mod_poly_mul(qpow + e, qpow + e - 1, qpow + e - 1, ctx);
    slong ndigits = (slong)1 << ebits;
    fmpz_mod_poly_struct* dig = flint_malloc(sizeof(fmpz_mod_poly_struct) * (size_t)ndigits);
    for (slong l = 0; l < ndigits; l++) fmpz_mod_poly_init(dig + l, ctx);

    fmpz_mat_t G;
    fmpz_mat_init(G, nb, nb);
    slong* scol = flint_calloc((size_t)nb, sizeof(slong));
    fmpz* w = _fmpz_vec_init(d);
    fmpz* wn = _fmpz_vec_init(d);
    fmpz* av = _fmpz_vec_init(d);
    fmpz* bv = _fmpz_vec_init(d);
    fmpz* ck = _fmpz_vec_init(K + 1);

    for (slong j = 1; ok && j < m; j++) {
        /* H_j = Sum_k c_(j,k) E^k F^(p(K-k)): Horner in the pair (E, F^p) */
        for (slong k = 0; k <= K; k++) kd_binom(ck + k, j, m, k, p, pw);
        fmpz_mod_poly_set_fmpz(H, ck + K, ctx);
        fmpz_mod_poly_one(Ppow, ctx);
        for (slong k = 1; k <= K; k++) {
            if (tc_deadline_passed()) { ok = kd_fail(__LINE__); break; }
            fmpz_mod_poly_mul(H, H, E, ctx);
            fmpz_mod_poly_mul(Ppow, Ppow, Pp, ctx);
            fmpz_mod_poly_scalar_mul_fmpz(R, Ppow, ck + K - k, ctx);
            fmpz_mod_poly_add(H, H, R, ctx);
        }
        slong s0 = (slong)p * j + m * (slong)p * K;
        slong jp = (slong)(((ulong)j * p) % (ulong)m);
        for (slong i = 0; ok && i <= d - 2; i++) {
            if (tc_deadline_passed()) { ok = kd_fail(__LINE__); break; }
            slong col = (j - 1) * (d - 1) + i;
            /* R = p x^(p(i+1)-1) H_j, its F-adic digits: expanded for i = 0,
             * then shifted by x^p (kd_shift_digits) */
            if (i == 0) {
                fmpz_mod_poly_shift_left(R, H, (slong)p - 1, ctx);
                fmpz_set_ui(tmp, p);
                fmpz_mod_poly_scalar_mul_fmpz(R, R, tmp, ctx);
                for (slong l = 0; l < ndigits; l++) fmpz_mod_poly_zero(dig + l, ctx);
                if (fmpz_mod_poly_degree(R, ctx) >= ndigits * d) { ok = kd_fail(__LINE__); break; }
                kd_qadic_top(dig, R, ebits, qpow, ctx);
            } else if (!kd_shift_digits(dig, ndigits, Q, p, ctx)) { ok = kd_fail(__LINE__); break; }
            /* y-reduction: exponent s = s0 - m l, from s0 down to jp */
            _fmpz_vec_zero(w, d);
            slong s = 0;
            for (slong l = 0; ; l++) {
                slong ss = s0 - m * l;
                if (l < ndigits && !fmpz_mod_poly_is_zero(dig + l, ctx)) {
                    fmpz_set_ui(pa, p);
                    fmpz_pow_ui(pa, pa, (ulong)s);
                    for (slong r = 0; r < d; r++) {
                        fmpz_mod_poly_get_coeff_fmpz(tmp, dig + l, r, ctx);
                        fmpz_addmul(w + r, tmp, pa);
                        fmpz_mod(w + r, w + r, pw);
                    }
                }
                if (ss == jp) break;
                /* (s - m) = p^a u */
                ulong mm = (ulong)(ss - m);
                slong a = kd_val(mm, p);
                ulong u = mm;
                for (slong q = 0; q < a; q++) u /= p;
                fmpz_set_ui(tmp2, u);
                fmpz_invmod(tmp2, tmp2, pw);
                fmpz_set_ui(pa, p);
                fmpz_pow_ui(pa, pa, (ulong)a);
                for (slong r = 0; r < d; r++) {
                    fmpz_zero(av + r); fmpz_zero(bv + r);
                    for (slong c = 0; c < d; c++) {
                        if (fmpz_is_zero(w + c)) continue;
                        fmpz_addmul(av + r, MA + r * d + c, w + c);
                        fmpz_addmul(bv + r, MB + r * d + c, w + c);
                    }
                    fmpz_mul(av + r, av + r, pa);
                    fmpz_mul(bv + r, bv + r, tmp2);
                    fmpz_add(wn + r, av + r, bv + r);
                    fmpz_mod(wn + r, wn + r, pw);
                }
                _fmpz_vec_swap(w, wn, d);
                s += a;
                if (lean && s > 0) {
                    s -= kd_content(w, d, p, s);
                    if (s > sbud) { ok = kd_fail(__LINE__); break; }
                }
            }
            /* the level-jp polynomial T: w + p^s Sum_(s(l) < jp) r_l F^q,
             * s(l) = s0 - m l = jp - m q */
            fmpz_mod_poly_zero(X, ctx);
            for (slong r = 0; r < d; r++) fmpz_mod_poly_set_coeff_fmpz(X, r, w + r, ctx);
            {
                slong lj = (s0 - jp) / m;      /* the level of jp */
                fmpz_mod_poly_t acc;
                fmpz_mod_poly_init(acc, ctx);
                for (slong l = ndigits - 1; l > lj; l--) {
                    /* Horner in F: acc = (acc + r_l) F, a factor F per level */
                    fmpz_mod_poly_add(acc, acc, dig + l, ctx);
                    fmpz_mod_poly_mul(acc, acc, Q, ctx);
                }
                fmpz_set_ui(pa, p);
                fmpz_pow_ui(pa, pa, (ulong)s);
                fmpz_mod_poly_scalar_mul_fmpz(acc, acc, pa, ctx);
                fmpz_mod_poly_add(X, X, acc, ctx);
                fmpz_mod_poly_clear(acc, ctx);
            }
            /* x-reduction from the top down to degree d - 2: S_k = m k
             * x^(k-1) F + (m - jp) x^k F', leading (m k + (m - jp) d) lc(F) */
            slong degX = fmpz_mod_poly_degree(X, ctx);
            if (degX > Dx) { ok = kd_fail(__LINE__); break; }
            slong lenT = degX + 1 > d ? degX + 1 : d;
            fmpz* T = _fmpz_vec_init(lenT);
            for (slong k = 0; k <= degX; k++) fmpz_mod_poly_get_coeff_fmpz(T + k, X, k, ctx);
            for (slong top = degX; ok && top >= d - 1; top--) {
                if (fmpz_is_zero(T + top)) continue;
                slong k = top - d + 1;
                ulong mm = (ulong)(m * k + (m - jp) * d);
                slong a = kd_val(mm, p);
                ulong u = mm;
                for (slong q = 0; q < a; q++) u /= p;
                /* coef = T[top]/(u lc), from T[top] BEFORE the scaling: then
                 * p^a T[top] - coef (m k + (m - jp) d) lc = 0 */
                fmpz_set_ui(tmp2, u);
                fmpz_mul(tmp2, tmp2, lcQ);
                fmpz_invmod(tmp2, tmp2, pw);
                fmpz_mul(tmp2, tmp2, T + top);
                fmpz_mod(tmp2, tmp2, pw);
                if (a > 0) {
                    fmpz_set_ui(pa, p);
                    fmpz_pow_ui(pa, pa, (ulong)a);
                    for (slong r = 0; r <= top; r++) {
                        fmpz_mul(T + r, T + r, pa);
                        fmpz_mod(T + r, T + r, pw);
                    }
                    s += a;
                }
                for (slong r = 0; r <= d; r++) {
                    fmpz_mod_poly_get_coeff_fmpz(tmp, Q, r, ctx);
                    if (k > 0 && !fmpz_is_zero(tmp)) {
                        fmpz_mul_ui(tmp, tmp, (ulong)(m * k));
                        fmpz_submul(T + k - 1 + r, tmp2, tmp);
                        fmpz_mod(T + k - 1 + r, T + k - 1 + r, pw);
                    }
                    if (r < d) {
                        fmpz_mod_poly_get_coeff_fmpz(tmp, Qd, r, ctx);
                        if (!fmpz_is_zero(tmp)) {
                            fmpz_mul_ui(tmp, tmp, (ulong)(m - jp));
                            fmpz_submul(T + k + r, tmp2, tmp);
                            fmpz_mod(T + k + r, T + k + r, pw);
                        }
                    }
                }
                if (!fmpz_is_zero(T + top)) ok = kd_fail(__LINE__);
                if (lean && ok && a > 0 && s > 0) {
                    s -= kd_content(T, top, p, s);
                    if (s > sbud) ok = kd_fail(__LINE__);
                }
            }
            for (slong r = 0; ok && r < d - 1; r++)
                fmpz_set(fmpz_mat_entry(G, (jp - 1) * (d - 1) + r, col), T + r);
            scol[col] = s;
            _fmpz_vec_clear(T, lenT);
        }
    }

    /* ---- F = G / p^S, the characteristic polynomial, the checks ---------- */
    if (ok) ok = kd_finish(G, scol, nb, g, W, Nt, even, Fp, m, p, L);

    _fmpz_vec_clear(ck, K + 1);
    _fmpz_vec_clear(w, d); _fmpz_vec_clear(wn, d); _fmpz_vec_clear(av, d); _fmpz_vec_clear(bv, d);
    flint_free(scol);
    fmpz_mat_clear(G);
    for (slong l = 0; l < ndigits; l++) fmpz_mod_poly_clear(dig + l, ctx);
    flint_free(dig);
    for (slong e = 0; e <= ebits; e++) fmpz_mod_poly_clear(qpow + e, ctx);
    flint_free(qpow);
    _fmpz_vec_clear(MA, d * d); _fmpz_vec_clear(MB, d * d);
    fmpz_clear(lcQ);
    fmpz_mod_poly_clear(Q, ctx); fmpz_mod_poly_clear(Qd, ctx); fmpz_mod_poly_clear(t, ctx);
    fmpz_mod_poly_clear(H, ctx); fmpz_mod_poly_clear(E, ctx); fmpz_mod_poly_clear(Pp, ctx);
    fmpz_mod_poly_clear(Ppow, ctx); fmpz_mod_poly_clear(R, ctx); fmpz_mod_poly_clear(X, ctx);
    fmpz_mod_ctx_clear(ctx);
    fmpz_clear(pw); fmpz_clear(tmp); fmpz_clear(tmp2); fmpz_clear(pa);
    return ok;
}

/*
 * MIXED MULTIPLICITIES.  w^m = F(z), F = c Prod_e R_e^e mod p (R_e squarefree,
 * pairwise coprime, monic, e = 1..m-1 the exponent mod m), m >= 3, every e
 * prime to m and gcd(m, D) = 1 for D = deg F.  Then every branch point
 * (the roots of R = Prod_e R_e and infinity) is totally ramified, and the
 * curve has genus g = (m - 1)(r - 1)/2, r = deg R (Riemann-Hurwitz).
 * Gaudry-Guerel's y-reduction needs F squarefree (v = A F + B F'); here the
 * poles are measured in R instead.  On the affine curve U (the points over
 * the roots of R and infinity removed) w is a unit, and the chi_j-eigenspace
 * (w -> zeta w acts on w^(-j) by zeta^(-j)) of H^1(U) is that of the smooth
 * complete curve: every removed point is fixed by mu_m, so the residue of a
 * form in a non-trivial eigenspace vanishes there.  That eigenspace is the
 * de Rham cohomology of the rank-one connection d - (j/m) F'/F dz on P^1
 * minus r + 1 points, of dimension r - 1, with basis z^i w^(-j) dz,
 * 0 <= i <= r - 2.
 *   - Frobenius: sigma(z^i w^(-j) dz) = p z^(p(i+1)-1) H_j F^(-N) w^(-j') dz,
 *     j' = p j mod m, N = p K + (p j - j')/m, H_j as for squarefree F (the
 *     same series, F^(-p k) brought over the one power F^(-N)).  With
 *     Z = Prod_e R_e^(emax - e), F Z = c R^emax, so F^(-N) = Z^N c^(-N)
 *     R^(-N emax): a pole of order S0 = N emax in R, expanded R-adically.
 *   - R-reduction: d(B R^(-s) w^(-j')) = (B' R - B G_s) R^(-s-1) w^(-j') dz,
 *     G_s = s R' + (j'/m) G, G = R F'/F = Sum_e e R_e' R/R_e.  Modulo R_e,
 *     G = e R', so G_s = R' (m s + j' e)/m, and v = A R + B G_s is solved by
 *     B = Sum_e (m/(m s + j' e)) (t I_e v mod R), t = R'^(-1) mod R and I_e
 *     the idempotent of R_e.  Then v R^(-s-1) w^(-j') dz is cohomologous to
 *     (A + B') R^(-s) w^(-j') dz, a linear map from precomputed r x r
 *     matrices (beta_e' , quo(beta_e R', R), quo(beta_e G, R)).  Divisions by
 *     p^a (a the largest valuation of m s + j' e over the classes) scale the
 *     state, as for squarefree F.
 *   - z-reduction of the polynomial T: d(z^k R w^(-j')) = (k z^(k-1) R +
 *     z^k (R' - (j'/m) G)) w^(-j') dz, leading (m k + m r - j' D)/m at
 *     z^(k+r-1), nonzero since m does not divide j' D; down to degree r - 2.
 * For F squarefree (one class, e = 1) this is Gaudry-Guerel's reduction
 * again; the squarefree route keeps the former code.  The tail (charpoly,
 * the checks, N_1 against a direct count) is kd_finish, unchanged.
 */
static int kd_lpoly_mixed(const nmod_poly_t Fp, slong m, ulong p, fmpz* L, slong* genus_out, int lean) {
    slong D = nmod_poly_degree(Fp);
    if (m < 3 || p < 3 || !n_is_prime(p) || (ulong)m % p == 0) return 0;
    if (D < 2 || n_gcd((ulong)m, (ulong)D) != 1) return 0;
    /* the classes R_e (monic) from the squarefree factorisation */
    nmod_poly_struct* Rc = flint_malloc(sizeof(nmod_poly_struct) * (size_t)m);
    for (slong e = 0; e < m; e++) { nmod_poly_init(Rc + e, p); nmod_poly_one(Rc + e); }
    int ok = 1;
    {
        nmod_poly_factor_t fac;
        nmod_poly_factor_init(fac);
        nmod_poly_factor_squarefree(fac, Fp);
        for (slong i = 0; i < fac->num; i++) {
            slong e = fac->exp[i];
            if (e >= m || n_gcd((ulong)e, (ulong)m) != 1) ok = 0;   /* not totally ramified */
            else nmod_poly_mul(Rc + e, Rc + e, fac->p + i);
        }
        nmod_poly_factor_clear(fac);
    }
    slong emax = 0, ncls = 0;
    slong cls[64];
    for (slong e = 1; ok && e < m; e++)
        if (nmod_poly_degree(Rc + e) > 0) { emax = e; if (ncls < 64) cls[ncls++] = e; else ok = 0; }
    nmod_poly_t Rp, Zp;
    nmod_poly_init(Rp, p); nmod_poly_init(Zp, p);
    nmod_poly_one(Rp); nmod_poly_one(Zp);
    for (slong c = 0; ok && c < ncls; c++) {
        slong e = cls[c];
        nmod_poly_mul(Rp, Rp, Rc + e);
        nmod_poly_t t;
        nmod_poly_init(t, p);
        nmod_poly_pow(t, Rc + e, (ulong)(emax - e));
        nmod_poly_mul(Zp, Zp, t);
        nmod_poly_clear(t);
    }
    slong r = nmod_poly_degree(Rp);
    slong g = (m - 1) * (r - 1) / 2;
    if (!ok || r < 2 || g < 1 || (m - 1) * (r - 1) != 2 * g) {
        for (slong e = 0; e < m; e++) nmod_poly_clear(Rc + e);
        flint_free(Rc);
        nmod_poly_clear(Rp); nmod_poly_clear(Zp);
        return 0;
    }
    slong nb = 2 * g;
    slong degZ = nmod_poly_degree(Zp);
    *genus_out = g;

    /* ---- precision (as kd_lpoly, the pole orders larger by emax) ------- */
    slong Nt = 1;
    for (slong i = 1; i <= g; i++) {
        double lb = lgamma(2.0 * g + 1) - lgamma(i + 1.0) - lgamma(2.0 * g - i + 1) + log(2.0);
        slong ni = (slong)ceil(lb / log((double)p) + i / 2.0) + 1;
        if (ni > Nt) Nt = ni;
    }
    slong emarg = 2 * kd_clog(4.0 * m * D * emax, p) + 2 * kd_clog(2.0 * m * emax * p * (Nt + 10), p) + 4;
    slong P = Nt + emarg;
    slong K = P;
    while (K + 2 - kd_clog((double)m * emax * p * (K + 2.0), p) - kd_clog(8.0 * m * D * emax * p * (K + 1), p) < P) K++;
    /* scale bounds over the target blocks j' */
    slong sy = 0, sx = 0, Dx = 0;
    for (slong j = 1; j < m; j++) {
        slong jp = (slong)(((ulong)j * p) % (ulong)m);
        slong N = (slong)p * K + ((slong)p * j - jp) / m;
        slong S0 = N * emax, v = 0;
        for (slong s = S0 - 1; s >= 0; s--) {
            slong a = 0;
            for (slong c = 0; c < ncls; c++) {
                slong b = kd_val((ulong)(m * s + jp * cls[c]), p);
                if (b > a) a = b;
            }
            v += a;
        }
        if (v > sy) sy = v;
        slong degNum = (slong)p * (r - 1) - 1 + (slong)p * D * K + N * degZ;
        slong Lmax = degNum / r;
        slong dx = r - 1 + (Lmax > S0 ? (Lmax - S0 + 1) * r : 0);
        if (dx > Dx) Dx = dx;
    }
    for (slong jp = 1; jp < m; jp++) {
        slong v = 0;
        for (slong k = 0; k + r - 1 <= Dx; k++) {
            slong mk = m * k + m * r - jp * D;    /* never 0: m does not divide j' D */
            v += kd_val((ulong)(mk < 0 ? -mk : mk), p);
        }
        if (v > sx) sx = v;
    }
    /* lean precision (see kd_content): the scale budget and W */
    slong lam_y = 0;
    for (slong j = 1; j < m; j++) {
        slong jp = (slong)(((ulong)j * p) % (ulong)m);
        slong N = (slong)p * K + ((slong)p * j - jp) / m;
        slong l = kd_clog((double)m * (double)N * emax + (double)m * m, p);
        if (l > lam_y) lam_y = l;
    }
    slong lam_x = kd_clog((double)m * (Dx + 1.0) + (double)m * (r + D), p);
    slong sbud = lam_y + lam_x + 4;
    slong W = P + sy + sx + 2;
    if (lean && P + lam_y + lam_x + sbud + 2 < W) W = P + lam_y + lam_x + sbud + 2;
    else lean = 0;

    fmpz_t pw, tmp, tmp2, pa;
    fmpz_init(pw); fmpz_init(tmp); fmpz_init(tmp2); fmpz_init(pa);
    fmpz_set_ui(pw, p);
    fmpz_pow_ui(pw, pw, (ulong)W);
    fmpz_mod_ctx_t ctx;
    fmpz_mod_ctx_init(ctx, pw);

    fmpz_mod_poly_t Q, Rq, Rd, Gq, Zq, t, H, E, Pp, Ppow, Rt, X, HZ, ZN, u;
    fmpz_mod_poly_init(Q, ctx); fmpz_mod_poly_init(Rq, ctx); fmpz_mod_poly_init(Rd, ctx);
    fmpz_mod_poly_init(Gq, ctx); fmpz_mod_poly_init(Zq, ctx); fmpz_mod_poly_init(t, ctx);
    fmpz_mod_poly_init(H, ctx); fmpz_mod_poly_init(E, ctx); fmpz_mod_poly_init(Pp, ctx);
    fmpz_mod_poly_init(Ppow, ctx); fmpz_mod_poly_init(Rt, ctx); fmpz_mod_poly_init(X, ctx);
    fmpz_mod_poly_init(HZ, ctx); fmpz_mod_poly_init(ZN, ctx); fmpz_mod_poly_init(u, ctx);
#define KD_LIFT(dst, src) do { fmpz_mod_poly_zero(dst, ctx); \
        for (slong i_ = 0; i_ <= nmod_poly_degree(src); i_++) { \
            fmpz_set_ui(tmp, nmod_poly_get_coeff_ui(src, i_)); \
            fmpz_mod_poly_set_coeff_fmpz(dst, i_, tmp, ctx); } } while (0)
    /* the Z_p lift: F = lc Prod_e R_e^e exactly (the R_e lifted as integer
     * polynomials, monic), so that F Z = lc R^emax holds over Z/p^W */
    fmpz_mod_poly_struct* Rl = flint_malloc(sizeof(fmpz_mod_poly_struct) * (size_t)ncls);
    for (slong c = 0; c < ncls; c++) { fmpz_mod_poly_init(Rl + c, ctx); KD_LIFT(Rl + c, Rc + cls[c]); }
    fmpz_t lcF, lcFinv;
    fmpz_init(lcF); fmpz_init(lcFinv);
    fmpz_set_ui(lcF, nmod_poly_get_coeff_ui(Fp, D));
    fmpz_invmod(lcFinv, lcF, pw);
    fmpz_mod_poly_one(Rq, ctx);
    fmpz_mod_poly_set_fmpz(Q, lcF, ctx);
    fmpz_mod_poly_one(Zq, ctx);
    fmpz_mod_poly_zero(Gq, ctx);
    for (slong c = 0; c < ncls; c++) {
        fmpz_mod_poly_mul(Rq, Rq, Rl + c, ctx);
        fmpz_mod_poly_pow(u, Rl + c, (ulong)cls[c], ctx);
        fmpz_mod_poly_mul(Q, Q, u, ctx);
        fmpz_mod_poly_pow(u, Rl + c, (ulong)(emax - cls[c]), ctx);
        fmpz_mod_poly_mul(Zq, Zq, u, ctx);
    }
    for (slong c = 0; c < ncls; c++) {
        /* G += e R_e' R/R_e */
        fmpz_mod_poly_t q, rr;
        fmpz_mod_poly_init(q, ctx); fmpz_mod_poly_init(rr, ctx);
        fmpz_mod_poly_divrem(q, rr, Rq, Rl + c, ctx);
        fmpz_mod_poly_derivative(u, Rl + c, ctx);
        fmpz_mod_poly_mul(q, q, u, ctx);
        fmpz_set_ui(tmp, (ulong)cls[c]);
        fmpz_mod_poly_scalar_mul_fmpz(q, q, tmp, ctx);
        fmpz_mod_poly_add(Gq, Gq, q, ctx);
        fmpz_mod_poly_clear(q, ctx); fmpz_mod_poly_clear(rr, ctx);
    }
    fmpz_mod_poly_derivative(Rd, Rq, ctx);
    if (fmpz_mod_poly_degree(Q, ctx) != D) ok = kd_fail(__LINE__);

    /* ---- t = R'^(-1) mod R, the idempotents I_e: mod p, then Newton ------ */
    fmpz_mod_poly_struct* TE = flint_malloc(sizeof(fmpz_mod_poly_struct) * (size_t)ncls);  /* t I_e mod R */
    for (slong c = 0; c < ncls; c++) fmpz_mod_poly_init(TE + c, ctx);
    if (ok) {
        nmod_poly_t rd, ti;
        nmod_poly_init(rd, p); nmod_poly_init(ti, p);
        nmod_poly_derivative(rd, Rp);
        if (!nmod_poly_invmod(ti, rd, Rp)) ok = kd_fail(__LINE__);
        else KD_LIFT(t, ti);
        nmod_poly_clear(rd); nmod_poly_clear(ti);
        fmpz_mod_poly_t two;
        fmpz_mod_poly_init(two, ctx);
        fmpz_set_ui(tmp, 2);
        fmpz_mod_poly_set_coeff_fmpz(two, 0, tmp, ctx);
        for (slong prec = 1; ok && prec < W; prec *= 2) {
            fmpz_mod_poly_mulmod(u, t, Rd, Rq, ctx);
            fmpz_mod_poly_sub(u, two, u, ctx);
            fmpz_mod_poly_mulmod(t, t, u, Rq, ctx);
        }
        for (slong c = 0; ok && c < ncls; c++) {
            /* I_e mod p by CRT (1 mod R_e, 0 mod R/R_e), lifted by e <- 3e^2 - 2e^3 */
            nmod_poly_t co, inv, Ie;
            nmod_poly_init(co, p); nmod_poly_init(inv, p); nmod_poly_init(Ie, p);
            nmod_poly_div(co, Rp, Rc + cls[c]);
            if (nmod_poly_degree(Rc + cls[c]) == 0) nmod_poly_one(inv);
            else if (!nmod_poly_invmod(inv, co, Rc + cls[c])) ok = kd_fail(__LINE__);
            nmod_poly_mulmod(Ie, co, inv, Rp);
            fmpz_mod_poly_t I, I2, I3;
            fmpz_mod_poly_init(I, ctx); fmpz_mod_poly_init(I2, ctx); fmpz_mod_poly_init(I3, ctx);
            KD_LIFT(I, Ie);
            for (slong prec = 1; ok && prec < W; prec *= 2) {
                fmpz_mod_poly_mulmod(I2, I, I, Rq, ctx);
                fmpz_mod_poly_mulmod(I3, I2, I, Rq, ctx);
                fmpz_set_ui(tmp, 3);
                fmpz_mod_poly_scalar_mul_fmpz(I2, I2, tmp, ctx);
                fmpz_set_ui(tmp, 2);
                fmpz_mod_poly_scalar_mul_fmpz(I3, I3, tmp, ctx);
                fmpz_mod_poly_sub(I, I2, I3, ctx);
            }
            /* a check: I^2 = I mod R */
            fmpz_mod_poly_mulmod(I2, I, I, Rq, ctx);
            if (!fmpz_mod_poly_equal(I2, I, ctx)) ok = kd_fail(__LINE__);
            fmpz_mod_poly_mulmod(TE + c, t, I, Rq, ctx);
            fmpz_mod_poly_clear(I, ctx); fmpz_mod_poly_clear(I2, ctx); fmpz_mod_poly_clear(I3, ctx);
            nmod_poly_clear(co); nmod_poly_clear(inv); nmod_poly_clear(Ie);
        }
        fmpz_mod_poly_clear(two, ctx);
    }

    /* ---- per class: DB (beta'), QR (quo(beta R', R)), QG (quo(beta G, R)) */
    fmpz* MDB = _fmpz_vec_init(ncls * r * r);
    fmpz* MQR = _fmpz_vec_init(ncls * r * r);
    fmpz* MQG = _fmpz_vec_init(ncls * r * r);
    {
        fmpz_mod_poly_t xc, be, q, rr, pr;
        fmpz_mod_poly_init(xc, ctx); fmpz_mod_poly_init(be, ctx); fmpz_mod_poly_init(q, ctx);
        fmpz_mod_poly_init(rr, ctx); fmpz_mod_poly_init(pr, ctx);
        for (slong c = 0; ok && c < ncls; c++) {
            for (slong cc = 0; cc < r; cc++) {
                fmpz_mod_poly_zero(xc, ctx);
                fmpz_one(tmp);
                fmpz_mod_poly_set_coeff_fmpz(xc, cc, tmp, ctx);
                fmpz_mod_poly_mulmod(be, xc, TE + c, Rq, ctx);
                fmpz_mod_poly_mul(pr, be, Rd, ctx);
                fmpz_mod_poly_divrem(q, rr, pr, Rq, ctx);
                for (slong i = 0; i < r; i++) fmpz_mod_poly_get_coeff_fmpz(MQR + (c * r + i) * r + cc, q, i, ctx);
                fmpz_mod_poly_mul(pr, be, Gq, ctx);
                fmpz_mod_poly_divrem(q, rr, pr, Rq, ctx);
                for (slong i = 0; i < r; i++) fmpz_mod_poly_get_coeff_fmpz(MQG + (c * r + i) * r + cc, q, i, ctx);
                fmpz_mod_poly_derivative(q, be, ctx);
                for (slong i = 0; i < r; i++) fmpz_mod_poly_get_coeff_fmpz(MDB + (c * r + i) * r + cc, q, i, ctx);
            }
        }
        fmpz_mod_poly_clear(xc, ctx); fmpz_mod_poly_clear(be, ctx); fmpz_mod_poly_clear(q, ctx);
        fmpz_mod_poly_clear(rr, ctx); fmpz_mod_poly_clear(pr, ctx);
    }

    /* ---- E = F(x^p) - F^p ------------------------------------------------ */
    if (ok) {
        for (slong i = 0; i <= D; i++) {
            fmpz_mod_poly_get_coeff_fmpz(tmp, Q, i, ctx);
            fmpz_mod_poly_set_coeff_fmpz(E, i * (slong)p, tmp, ctx);
        }
        fmpz_mod_poly_pow(Pp, Q, p, ctx);
        fmpz_mod_poly_sub(E, E, Pp, ctx);
    }
    fmpz_t minv;
    fmpz_init(minv);
    fmpz_set_ui(minv, (ulong)m);
    fmpz_invmod(minv, minv, pw);

    fmpz_mat_t G;
    fmpz_mat_init(G, nb, nb);
    slong* scol = flint_calloc((size_t)nb, sizeof(slong));
    fmpz* w = _fmpz_vec_init(r);
    fmpz* wn = _fmpz_vec_init(r);
    fmpz* xv = _fmpz_vec_init(r);
    fmpz* ck = _fmpz_vec_init(K + 1);
    fmpz* coef = _fmpz_vec_init(ncls);
    /* the X_e = DB_e - (j'/m) QG_e matrices for the current j' */
    fmpz* MX = _fmpz_vec_init(ncls * r * r);

    for (slong j = 1; ok && j < m; j++) {
        slong jp = (slong)(((ulong)j * p) % (ulong)m);
        slong N = (slong)p * K + ((slong)p * j - jp) / m;
        slong S0 = N * emax;
        /* X_e for j' */
        fmpz_mul_ui(tmp2, minv, (ulong)jp);
        fmpz_mod(tmp2, tmp2, pw);
        for (slong z = 0; z < ncls * r * r; z++) {
            fmpz_mul(tmp, MQG + z, tmp2);
            fmpz_sub(MX + z, MDB + z, tmp);
            fmpz_mod(MX + z, MX + z, pw);
        }
        /* H_j, as in kd_lpoly */
        for (slong k = 0; k <= K; k++) kd_binom(ck + k, j, m, k, p, pw);
        fmpz_mod_poly_set_fmpz(H, ck + K, ctx);
        fmpz_mod_poly_one(Ppow, ctx);
        for (slong k = 1; k <= K; k++) {
            if (tc_deadline_passed()) { ok = kd_fail(__LINE__); break; }
            fmpz_mod_poly_mul(H, H, E, ctx);
            fmpz_mod_poly_mul(Ppow, Ppow, Pp, ctx);
            fmpz_mod_poly_scalar_mul_fmpz(Rt, Ppow, ck + K - k, ctx);
            fmpz_mod_poly_add(H, H, Rt, ctx);
        }
        if (!ok) break;
        /* HZ = p H_j Z^N lc^(-N) */
        fmpz_mod_poly_pow(ZN, Zq, (ulong)N, ctx);
        fmpz_mod_poly_mul(HZ, H, ZN, ctx);
        fmpz_powm_ui(tmp, lcFinv, (ulong)N, pw);
        fmpz_mul_ui(tmp, tmp, p);
        fmpz_mod(tmp, tmp, pw);
        fmpz_mod_poly_scalar_mul_fmpz(HZ, HZ, tmp, ctx);
        /* the R-adic digits of x^(p-1) HZ, once; the later columns by
         * shifting them by x^p (kd_shift_digits) */
        slong degmax = fmpz_mod_poly_degree(HZ, ctx) + (slong)p * (r - 1);
        slong ndig = degmax / r + 1;
        slong ebits = 0;
        while (((slong)1 << ebits) < ndig) ebits++;
        fmpz_mod_poly_struct* rpow = flint_malloc(sizeof(fmpz_mod_poly_struct) * (size_t)(ebits + 1));
        for (slong e = 0; e <= ebits; e++) fmpz_mod_poly_init(rpow + e, ctx);
        fmpz_mod_poly_set(rpow + 0, Rq, ctx);
        for (slong e = 1; e <= ebits; e++) fmpz_mod_poly_mul(rpow + e, rpow + e - 1, rpow + e - 1, ctx);
        slong ndigits = (slong)1 << ebits;
        fmpz_mod_poly_struct* dig = flint_malloc(sizeof(fmpz_mod_poly_struct) * (size_t)ndigits);
        for (slong l = 0; l < ndigits; l++) fmpz_mod_poly_init(dig + l, ctx);

        for (slong i = 0; ok && i <= r - 2; i++) {
            if (tc_deadline_passed()) { ok = kd_fail(__LINE__); break; }
            slong col = (j - 1) * (r - 1) + i;
            if (i == 0) {
                fmpz_mod_poly_shift_left(Rt, HZ, (slong)p - 1, ctx);
                for (slong l = 0; l < ndigits; l++) fmpz_mod_poly_zero(dig + l, ctx);
                if (fmpz_mod_poly_degree(Rt, ctx) >= ndigits * r) { ok = kd_fail(__LINE__); break; }
                kd_qadic_top(dig, Rt, ebits, rpow, ctx);
            } else if (!kd_shift_digits(dig, ndigits, Rq, p, ctx)) { ok = kd_fail(__LINE__); break; }
            /* the pole of order sp = S0 - l carries digit l; reduce to 0 */
            _fmpz_vec_zero(w, r);
            slong s = 0;
            for (slong sp = S0; ; sp--) {
                slong l = S0 - sp;
                if (l < ndigits && !fmpz_mod_poly_is_zero(dig + l, ctx)) {
                    fmpz_set_ui(pa, p);
                    fmpz_pow_ui(pa, pa, (ulong)s);
                    for (slong k = 0; k < r; k++) {
                        fmpz_mod_poly_get_coeff_fmpz(tmp, dig + l, k, ctx);
                        fmpz_addmul(w + k, tmp, pa);
                        fmpz_mod(w + k, w + k, pw);
                    }
                }
                if (sp == 0) break;
                slong so = sp - 1;              /* G_so: from R^(-sp) to R^(-so) */
                slong a = 0;
                for (slong c = 0; c < ncls; c++) {
                    slong b = kd_val((ulong)(m * so + jp * cls[c]), p);
                    if (b > a) a = b;
                }
                for (slong c = 0; c < ncls; c++) {
                    /* coef_e = m p^a/(m so + j' e) */
                    ulong mm = (ulong)(m * so + jp * cls[c]);
                    slong b = kd_val(mm, p);
                    ulong uu = mm;
                    for (slong q = 0; q < b; q++) uu /= p;
                    fmpz_set_ui(tmp, uu);
                    fmpz_invmod(tmp, tmp, pw);
                    fmpz_mul_ui(tmp, tmp, (ulong)m);
                    fmpz_set_ui(pa, p);
                    fmpz_pow_ui(pa, pa, (ulong)(a - b));
                    fmpz_mul(tmp, tmp, pa);
                    fmpz_mod(coef + c, tmp, pw);
                }
                _fmpz_vec_zero(wn, r);
                for (slong c = 0; c < ncls; c++) {
                    const fmpz* MXc = MX + c * r * r;
                    const fmpz* MRc = MQR + c * r * r;
                    for (slong k = 0; k < r; k++) {
                        fmpz_zero(xv + k);
                        fmpz_zero(tmp2);
                        for (slong cc = 0; cc < r; cc++) {
                            if (fmpz_is_zero(w + cc)) continue;
                            fmpz_addmul(xv + k, MXc + k * r + cc, w + cc);
                            fmpz_addmul(tmp2, MRc + k * r + cc, w + cc);
                        }
                        fmpz_submul_ui(xv + k, tmp2, (ulong)so);
                        fmpz_mod(xv + k, xv + k, pw);
                        fmpz_addmul(wn + k, coef + c, xv + k);
                    }
                }
                for (slong k = 0; k < r; k++) fmpz_mod(w + k, wn + k, pw);
                s += a;
                if (lean && s > 0) {
                    s -= kd_content(w, r, p, s);
                    if (s > sbud) { ok = kd_fail(__LINE__); break; }
                }
            }
            /* the polynomial part: w + p^s Sum_(l > S0) r_l R^(l - S0) */
            fmpz_mod_poly_zero(X, ctx);
            for (slong k = 0; k < r; k++) fmpz_mod_poly_set_coeff_fmpz(X, k, w + k, ctx);
            {
                fmpz_mod_poly_t acc;
                fmpz_mod_poly_init(acc, ctx);
                for (slong l = ndigits - 1; l > S0; l--) {
                    fmpz_mod_poly_add(acc, acc, dig + l, ctx);
                    fmpz_mod_poly_mul(acc, acc, Rq, ctx);
                }
                fmpz_set_ui(pa, p);
                fmpz_pow_ui(pa, pa, (ulong)s);
                fmpz_mod_poly_scalar_mul_fmpz(acc, acc, pa, ctx);
                fmpz_mod_poly_add(X, X, acc, ctx);
                fmpz_mod_poly_clear(acc, ctx);
            }
            /* z-reduction: S_k = m k z^(k-1) R + z^k (m R' - j' G), leading
             * (m k + m r - j' D) (R monic) at z^(k+r-1) */
            slong degX = fmpz_mod_poly_degree(X, ctx);
            if (degX > Dx) { ok = kd_fail(__LINE__); break; }
            fmpz_mod_poly_t Sx;
            fmpz_mod_poly_init(Sx, ctx);
            fmpz_mod_poly_scalar_mul_ui(Sx, Rd, (ulong)m, ctx);
            fmpz_set_ui(tmp, (ulong)jp);
            fmpz_mod_poly_scalar_mul_fmpz(u, Gq, tmp, ctx);
            fmpz_mod_poly_sub(Sx, Sx, u, ctx);          /* m R' - j' G, degree r - 1 */
            slong lenT = degX + 1 > r ? degX + 1 : r;
            fmpz* T = _fmpz_vec_init(lenT);
            for (slong k = 0; k <= degX; k++) fmpz_mod_poly_get_coeff_fmpz(T + k, X, k, ctx);
            for (slong top = degX; ok && top >= r - 1; top--) {
                if (fmpz_is_zero(T + top)) continue;
                slong k = top - r + 1;
                slong mk = m * k + m * r - jp * D;
                ulong mm = (ulong)(mk < 0 ? -mk : mk);
                slong a = kd_val(mm, p);
                ulong uu = mm;
                for (slong q = 0; q < a; q++) uu /= p;
                fmpz_set_ui(tmp2, uu);
                if (mk < 0) fmpz_neg(tmp2, tmp2);
                fmpz_mod(tmp2, tmp2, pw);
                fmpz_invmod(tmp2, tmp2, pw);
                fmpz_mul(tmp2, tmp2, T + top);
                fmpz_mod(tmp2, tmp2, pw);
                if (a > 0) {
                    fmpz_set_ui(pa, p);
                    fmpz_pow_ui(pa, pa, (ulong)a);
                    for (slong q = 0; q <= top; q++) {
                        fmpz_mul(T + q, T + q, pa);
                        fmpz_mod(T + q, T + q, pw);
                    }
                    s += a;
                }
                for (slong q = 0; q <= r; q++) {
                    fmpz_mod_poly_get_coeff_fmpz(tmp, Rq, q, ctx);
                    if (k > 0 && !fmpz_is_zero(tmp)) {
                        fmpz_mul_ui(tmp, tmp, (ulong)(m * k));
                        fmpz_submul(T + k - 1 + q, tmp2, tmp);
                        fmpz_mod(T + k - 1 + q, T + k - 1 + q, pw);
                    }
                    if (q < r) {
                        fmpz_mod_poly_get_coeff_fmpz(tmp, Sx, q, ctx);
                        if (!fmpz_is_zero(tmp)) {
                            fmpz_submul(T + k + q, tmp2, tmp);
                            fmpz_mod(T + k + q, T + k + q, pw);
                        }
                    }
                }
                if (!fmpz_is_zero(T + top)) ok = kd_fail(__LINE__);
                if (lean && ok && a > 0 && s > 0) {
                    s -= kd_content(T, top, p, s);
                    if (s > sbud) ok = kd_fail(__LINE__);
                }
            }
            for (slong q = 0; ok && q < r - 1; q++)
                fmpz_set(fmpz_mat_entry(G, (jp - 1) * (r - 1) + q, col), T + q);
            scol[col] = s;
            _fmpz_vec_clear(T, lenT);
            fmpz_mod_poly_clear(Sx, ctx);
        }
        for (slong l = 0; l < ndigits; l++) fmpz_mod_poly_clear(dig + l, ctx);
        flint_free(dig);
        for (slong e = 0; e <= ebits; e++) fmpz_mod_poly_clear(rpow + e, ctx);
        flint_free(rpow);
    }

    if (ok) ok = kd_finish(G, scol, nb, g, W, Nt, 0, Fp, m, p, L);

    _fmpz_vec_clear(MX, ncls * r * r);
    _fmpz_vec_clear(coef, ncls);
    _fmpz_vec_clear(ck, K + 1);
    _fmpz_vec_clear(w, r); _fmpz_vec_clear(wn, r); _fmpz_vec_clear(xv, r);
    flint_free(scol);
    fmpz_mat_clear(G);
    fmpz_clear(minv);
    _fmpz_vec_clear(MDB, ncls * r * r); _fmpz_vec_clear(MQR, ncls * r * r); _fmpz_vec_clear(MQG, ncls * r * r);
    for (slong c = 0; c < ncls; c++) { fmpz_mod_poly_clear(TE + c, ctx); fmpz_mod_poly_clear(Rl + c, ctx); }
    flint_free(TE); flint_free(Rl);
    fmpz_clear(lcF); fmpz_clear(lcFinv);
    fmpz_mod_poly_clear(Q, ctx); fmpz_mod_poly_clear(Rq, ctx); fmpz_mod_poly_clear(Rd, ctx);
    fmpz_mod_poly_clear(Gq, ctx); fmpz_mod_poly_clear(Zq, ctx); fmpz_mod_poly_clear(t, ctx);
    fmpz_mod_poly_clear(H, ctx); fmpz_mod_poly_clear(E, ctx); fmpz_mod_poly_clear(Pp, ctx);
    fmpz_mod_poly_clear(Ppow, ctx); fmpz_mod_poly_clear(Rt, ctx); fmpz_mod_poly_clear(X, ctx);
    fmpz_mod_poly_clear(HZ, ctx); fmpz_mod_poly_clear(ZN, ctx); fmpz_mod_poly_clear(u, ctx);
#undef KD_LIFT
    fmpz_mod_ctx_clear(ctx);
    fmpz_clear(pw); fmpz_clear(tmp); fmpz_clear(tmp2); fmpz_clear(pa);
    for (slong e = 0; e < m; e++) nmod_poly_clear(Rc + e);
    flint_free(Rc);
    nmod_poly_clear(Rp); nmod_poly_clear(Zp);
    return ok;
}

/* The model w^m = F(z) of the curve mod p (see THE MODEL): 1 and F, or 0.
 * With allow_mixed, exponents 1 < e < m are kept (F = c Prod f_i^(e_i mod m),
 * *mixed set: the R-pole kernel kd_lpoly_mixed); when every exponent equals
 * one e prime to m, F^k with k e = 1 mod m is the same curve
 * (w' = w^k / Prod f_i^((k e) quo m)) with every exponent 1, the squarefree
 * kernel. */
static int kd_model(nmod_poly_t Fp, slong* m_out, const ac_bpoly_t f, ulong p, int allow_mixed, int* mixed) {
    *mixed = 0;
    slong m = ac_bpoly_deg_y(f);
    if (m < 2) return 0;
    fmpz_poly_t D, t;
    fmpz_poly_init(D); fmpz_poly_init(t);
    int ok = 1;
    if (m == 2) {
        fmpz_poly_mul(D, f->c + 1, f->c + 1);
        fmpz_poly_mul(t, f->c + 0, f->c + 2);
        fmpz_poly_scalar_mul_ui(t, t, 4);
        fmpz_poly_sub(D, D, t);
    } else {
        /* binomial in y only: a_m y^m + a_0 */
        for (slong i = 1; i < m; i++) if (!fmpz_poly_is_zero(f->c + i)) ok = 0;
        if (ok) {
            fmpz_poly_pow(t, f->c + m, (ulong)(m - 1));
            fmpz_poly_mul(D, t, f->c + 0);
            fmpz_poly_neg(D, D);
        }
    }
    nmod_poly_t Dp, am;
    nmod_poly_init(Dp, p); nmod_poly_init(am, p);
    if (ok) {
        fmpz_poly_get_nmod_poly(Dp, D);
        fmpz_poly_get_nmod_poly(am, f->c + m);
        ok = !nmod_poly_is_zero(Dp) && !nmod_poly_is_zero(am) && (ulong)m % p != 0;
    }
    if (ok) {
        nmod_poly_factor_t fac;
        nmod_poly_factor_init(fac);
        nmod_poly_factor_squarefree(fac, Dp);
        nmod_poly_one(Fp);
        /* one common exponent e prime to m: raise to k = e^(-1) mod m */
        slong ecommon = 0, kpow = 1;
        for (slong i = 0; i < fac->num; i++) {
            slong r = fac->exp[i] % m;
            if (r == 0) continue;
            if (ecommon == 0) ecommon = r;
            else if (ecommon != r) ecommon = -1;
        }
        if (allow_mixed && ecommon > 1 && n_gcd((ulong)ecommon, (ulong)m) == 1) {
            for (kpow = 1; kpow < m; kpow++) if ((kpow * ecommon) % m == 1) break;
        }
        for (slong i = 0; i < fac->num; i++) {
            slong r = (fac->exp[i] * kpow) % m;
            if (r == 1) nmod_poly_mul(Fp, Fp, fac->p + i);
            else if (r != 0) {
                if (!allow_mixed) ok = 0;         /* w^m = ... f^r, 1 < r < m: not this model */
                else {
                    nmod_poly_t fr;
                    nmod_poly_init(fr, p);
                    nmod_poly_pow(fr, fac->p + i, (ulong)r);
                    nmod_poly_mul(Fp, Fp, fr);
                    nmod_poly_clear(fr);
                    *mixed = 1;
                }
            }
        }
        /* the squarefree factors are monic: restore the leading coefficient */
        {
            ulong lc = nmod_poly_get_coeff_ui(Dp, nmod_poly_degree(Dp));
            nmod_poly_scalar_mul_nmod(Fp, Fp, n_powmod2(lc, (ulong)kpow, p));
        }
        nmod_poly_factor_clear(fac);
    }
    /* m >= 3 and m | deg F: z = z0 + 1/u at a root z0 of F in GF(p), so that
     * u^d F(z0 + 1/u) has degree d - 1, prime to m (w -> w u^(d/m)) */
    if (ok && m >= 3 && nmod_poly_degree(Fp) % m == 0) {
        slong d = nmod_poly_degree(Fp);
        ulong z0 = 0;
        int found = 0;
        for (ulong z = 0; z < p && !found; z++)
            if (nmod_poly_evaluate_nmod(Fp, z) == 0) { z0 = z; found = 1; }
        if (!found) ok = 0;
        else {
            /* G(u) = u^d F(z0 + 1/u) = Sum_k F_k(z0 + .) ... : the reversal of F(z0 + v) */
            nmod_poly_t sh, xp;
            nmod_poly_init(sh, p); nmod_poly_init(xp, p);
            nmod_poly_set_coeff_ui(xp, 1, 1);
            nmod_poly_set_coeff_ui(xp, 0, z0);
            nmod_poly_compose(sh, Fp, xp);              /* F(z0 + v) */
            nmod_poly_reverse(Fp, sh, d + 1);           /* v^d F(z0 + 1/v) */
            nmod_poly_clear(sh); nmod_poly_clear(xp);
        }
    }
    nmod_poly_clear(Dp); nmod_poly_clear(am);
    fmpz_poly_clear(D); fmpz_poly_clear(t);
    *m_out = m;
    return ok;
}

/* the List of the integers L[0..len-1] */
static Expr* kd_list(const fmpz* L, slong len) {
    Expr** items = mth_xmalloc((size_t)len * sizeof(Expr*));
    for (slong i = 0; i < len; i++) {
        if (fmpz_fits_si(L + i)) items[i] = expr_new_integer((int64_t)fmpz_get_si(L + i));
        else {
            mpz_t z;
            mpz_init(z);
            fmpz_get_mpz(z, L + i);
            items[i] = expr_new_bigint_from_mpz(z);
            mpz_clear(z);
        }
    }
    Expr* out = ac_list(items, (size_t)len);
    free(items);
    return out;
}

/* rest[k] is Rule[sym, ...] */
static int kd_is_rule(Expr* e, const char* sym) {
    return ac_is_head(e, SYM_Rule) && e->data.function.arg_count == 2 &&
           e->data.function.args[0]->type == EXPR_SYMBOL &&
           e->data.function.args[0]->data.symbol.name == sym;
}

/* c["LPolynomial", Modulus -> p] and c["LPolynomial", Modulus -> p, kernel]:
 * kernel = "Automatic" (default: squarefree models by kd_lpoly, mixed multiplicities
 * by kd_lpoly_mixed, every other curve -- a general plane curve, or a binomial
 * with an exponent not prime to m -- by Tuitman's algorithm, ac_tuitman.c),
 * "Squarefree" (the former scope: a model of mixed multiplicities is declined),
 * "RPole" (kd_lpoly_mixed for every model with m >= 3, the cross-check of the
 * two kernels) or "Tuitman" (Tuitman's algorithm for any curve, the cross-check
 * against Kedlaya's). */
static Expr* prop_lpolynomial(AcCurve* c, Expr* const* r, size_t n) {
    const char* H = ac_call_head(SYM_AlgebraicCurve);
    Expr* modr = NULL;
    const char* method = "Automatic";
    for (size_t k = 0; k < n; k++) {
        if (kd_is_rule(r[k], SYM_Modulus) && r[k]->data.function.args[1]->type == EXPR_INTEGER) modr = r[k];
        else if (r[k]->type == EXPR_STRING) method = r[k]->data.string;
        else { modr = NULL; break; }
    }
    int allow_mixed = strcmp(method, "Squarefree") != 0, force_rpole = strcmp(method, "RPole") == 0;
    int force_tm = strcmp(method, "Tuitman") == 0;
    if (!modr || (strcmp(method, "Automatic") != 0 && allow_mixed && !force_rpole && !force_tm)) {
        ac_msg(H, "lpoly", "%s", "LPolynomial takes Modulus -> p, and optionally a kernel \"Automatic\", \"Squarefree\", \"RPole\" or \"Tuitman\".");
        return NULL;
    }
    int64_t pp = modr->data.function.args[1]->data.integer;
    if (pp < 3 || pp >= ((int64_t)1 << 31) || !n_is_prime((ulong)pp)) {
        ac_msg(H, "modp", "The modulus %lld must be an odd prime.", (long long)pp);
        return NULL;
    }
    ulong p = (ulong)pp;
    nmod_poly_t Fp;
    nmod_poly_init(Fp, p);
    Expr* out = NULL;
    slong m = 0;
    int mixed = 0;
    int superell = !force_tm && kd_model(Fp, &m, c->f, p, allow_mixed, &mixed);
    if (!superell && (force_tm || strcmp(method, "Automatic") == 0)) {
        /* a general plane curve (or any curve, forced): Tuitman's algorithm */
        slong g = 0;
        fmpz* L = ac_tuitman_lpoly(c, p, &g);
        if (L) {
            out = kd_list(L, 2 * g + 1);
            _fmpz_vec_clear(L, 2 * g + 1);
        } else if (!tc_deadline_passed()) {
            ac_msg(H, "lpoly", "LPolynomial: Tuitman's algorithm does not apply modulo %lld, or failed its checks there (p must exceed the degree in %s, the curve must have good reduction with an unramified fibre over a point of GF(p), and the removed points must stay distinct).",
                   (long long)pp, c->y->data.symbol.name);
        }
    } else if (!superell) {
        ac_msg(H, "lpoly", "LPolynomial: the curve is not of the form y^m = F(%s) modulo %lld (a binomial in %s, or degree 2, with F of exponents prime to m).",
               c->x->data.symbol.name, (long long)pp, c->y->data.symbol.name);
    } else {
        slong d = nmod_poly_degree(Fp);
        slong rr = d;                         /* the number of finite branch points */
        if (mixed) {
            nmod_poly_t sq, dd, gg;
            nmod_poly_init(sq, p); nmod_poly_init(dd, p); nmod_poly_init(gg, p);
            nmod_poly_derivative(dd, Fp);
            nmod_poly_gcd(gg, Fp, dd);
            nmod_poly_div(sq, Fp, gg);
            rr = nmod_poly_degree(sq);
            nmod_poly_clear(sq); nmod_poly_clear(dd); nmod_poly_clear(gg);
        }
        slong g = (m == 2) ? (d % 2 == 1 ? (d - 1) / 2 : (d - 2) / 2) : (m - 1) * (rr - 1) / 2;
        if (g < 1 || d < 2) {
            Expr* one = expr_new_integer(1);
            out = ac_list(&one, 1);
        } else {
            fmpz* L = _fmpz_vec_init(2 * g + 1);
            slong gg = 0;
            /* the lean working precision first, the full scale on a failure */
            int usemixed = mixed || (force_rpole && m >= 3), done = 0;
            for (int lean = 1; lean >= 0 && !done; lean--) {
                if (lean == 0 && tc_deadline_passed()) break;
                done = usemixed ? kd_lpoly_mixed(Fp, m, p, L, &gg, lean) : kd_lpoly(Fp, m, p, L, &gg, lean);
            }
            if (done && gg != g) done = 0;
            if (done) {
                out = kd_list(L, 2 * g + 1);
            } else if (!tc_deadline_passed() && strcmp(method, "Automatic") == 0) {
                /* a model the superelliptic kernels decline (an exponent not
                 * prime to m: w^4 = f^2 g) or a failed check: Tuitman's
                 * algorithm on the curve itself */
                slong gt = 0;
                fmpz* Lt = ac_tuitman_lpoly(c, p, &gt);
                if (Lt) {
                    out = kd_list(Lt, 2 * gt + 1);
                    _fmpz_vec_clear(Lt, 2 * gt + 1);
                } else if (!tc_deadline_passed()) {
                    ac_msg(H, "lpoly", "LPolynomial: the p-adic algorithms failed their checks modulo %lld.", (long long)pp);
                }
            } else if (!tc_deadline_passed()) {
                ac_msg(H, "lpoly", "LPolynomial: the p-adic algorithm failed its checks modulo %lld.", (long long)pp);
            }
            _fmpz_vec_clear(L, 2 * g + 1);
        }
    }
    nmod_poly_clear(Fp);
    return out;
}

void ac_kedlaya_register(void) {
    ac_register_property("LPolynomial", NULL, prop_lpolynomial, 1, 2, NULL);
}

#else

void ac_kedlaya_register(void) {}

#endif /* USE_FLINT */
