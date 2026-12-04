/* ec_count.c -- Experimental`EllipticCurve`: point counting and CM curves.
 *
 *   ECOrder[{a, b, p}]   #E(F_p), the number of points of y^2 = x^3 + a x + b
 *                        over F_p, the point at infinity included
 *   ECCMCurves[D, p]     the curves over F_p with complex multiplication by the
 *                        order of discriminant D < 0, each with its order:
 *                        {{{a, b, p}, n}, ...}
 *
 * ECOrder picks by size and shape:
 *
 *   - p < 2^14: the character sum  #E = p + 1 + sum_x ((x^3 + a x + b) / p).
 *   - a = 0 (j = 0) or b = 0 (j = 1728), any size: the curve has CM by
 *     Z[(1 + sqrt(-3))/2] or Z[i], so its trace is one of the six (four)
 *     numbers given by writing p = x^2 + 3 y^2 (x^2 + y^2) with Cornacchia's
 *     algorithm; the right one is the candidate N with N P = O for random
 *     points P.  secp256k1 and the BN curves are j = 0.
 *   - p < 2^64: baby-step giant-step over the Hasse interval for N with
 *     N P = O, O(p^(1/4)) group operations, on random points of the curve and
 *     of its quadratic twist until one N remains (Mestre).
 *   - otherwise Schoof's algorithm: t mod l for small primes l from the action
 *     of Frobenius on the l-torsion, computed in F_p[x]/(psi_l) with FLINT;
 *     once the product of the l is large enough the remaining candidates in
 *     the Hasse interval are separated by baby-step giant-step.  No Elkies
 *     primes (SEA), so 256-bit curves take minutes, 128-bit ones seconds.
 *
 * Every answer is the group order itself, so results are checked by the
 * group law: the returned N satisfies N P = O for the random points tried,
 * and N lies in the Hasse interval.
 *
 * ECCMCurves: Cornacchia gives 4p = t^2 + |D| v^2 (no solution: {}); the roots
 * of the Hilbert class polynomial H_D (FLINT acb_modular_hilbert_class_poly)
 * mod p are the j-invariants; each gives a curve and its quadratic twist,
 * with orders p + 1 - t and p + 1 + t, told apart by a random point.  D = -3
 * and D = -4 (j = 0, 1728) give all six (four) twists. */

#include "ec_internal.h"
#include "eval.h"
#include "symtab.h"
#include "attr.h"
#include "message.h"
#include "print.h"
#include "sym_names.h"
#include <gmp.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#ifdef USE_FLINT
#include <flint/flint.h>
#include <flint/fmpz.h>
#include <flint/fmpz_poly.h>
#include <flint/fmpz_mod.h>
#include <flint/fmpz_mod_poly.h>
#include <flint/fmpz_mod_poly_factor.h>
#include <flint/acb_modular.h>
#endif

#define EC_ORDER EC_CTX "ECOrder"
#define EC_CM    EC_CTX "ECCMCurves"

/* --------------------------------------------------------------- helpers -- */

typedef struct { uint64_t s; } Rng;
static uint64_t rng_next(Rng* r) {
    r->s = r->s * UINT64_C(6364136223846793005) + UINT64_C(1442695040888963407);
    uint64_t x = r->s;
    x ^= x >> 33; x *= UINT64_C(0xff51afd7ed558ccd); x ^= x >> 33;
    return x;
}
static void rng_mpz(mpz_t out, const mpz_t below, Rng* r) {
    mpz_set_ui(out, 0);
    size_t limbs = mpz_size(below) + 1;
    for (size_t i = 0; i < limbs; i++) {
        mpz_mul_2exp(out, out, 32);
        mpz_add_ui(out, out, (unsigned long)(rng_next(r) >> 32));
        mpz_mul_2exp(out, out, 32);
        mpz_add_ui(out, out, (unsigned long)(rng_next(r) >> 32));
    }
    mpz_mod(out, out, below);
}

static Expr* mpz_expr(const mpz_t z) { return expr_bigint_normalize(expr_new_bigint_from_mpz(z)); }

/* sqrt(a) mod p, p an odd prime (Tonelli-Shanks); false when a is a non-residue. */
static bool sqrt_mod(mpz_t r, const mpz_t a_in, const mpz_t p) {
    mpz_t a; mpz_init(a); mpz_mod(a, a_in, p);
    if (mpz_sgn(a) == 0) { mpz_set_ui(r, 0); mpz_clear(a); return true; }
    if (mpz_legendre(a, p) != 1) { mpz_clear(a); return false; }
    mpz_t q, z, c, t, b, e;
    mpz_inits(q, z, c, t, b, e, NULL);
    mpz_sub_ui(q, p, 1);
    unsigned long s = mpz_scan1(q, 0);
    mpz_tdiv_q_2exp(q, q, s);
    mpz_set_ui(z, 2);
    while (mpz_legendre(z, p) != -1) mpz_add_ui(z, z, 1);
    mpz_powm(c, z, q, p);
    mpz_add_ui(e, q, 1); mpz_tdiv_q_2exp(e, e, 1);
    mpz_powm(r, a, e, p);
    mpz_powm(t, a, q, p);
    unsigned long m = s;
    while (mpz_cmp_ui(t, 1) != 0) {
        unsigned long i = 0;
        mpz_set(b, t);
        while (mpz_cmp_ui(b, 1) != 0) { mpz_mul(b, b, b); mpz_mod(b, b, p); i++; }
        mpz_set(b, c);
        for (unsigned long k = 0; k + i + 1 < m; k++) { mpz_mul(b, b, b); mpz_mod(b, b, p); }
        mpz_mul(r, r, b); mpz_mod(r, r, p);
        mpz_mul(c, b, b); mpz_mod(c, c, p);
        mpz_mul(t, t, c); mpz_mod(t, t, p);
        m = i;
    }
    mpz_clears(q, z, c, t, b, e, a, NULL);
    return true;
}

/* A random affine point of C (as Jacobian with Z = 1). */
static void random_point(JPt* P, Curve* C, Rng* r) {
    mpz_t x, rhs;
    mpz_inits(x, rhs, NULL);
    for (;;) {
        rng_mpz(x, C->p, r);
        mpz_mul(rhs, x, x); mpz_add(rhs, rhs, C->a); mpz_mul(rhs, rhs, x); mpz_add(rhs, rhs, C->b);
        mpz_mod(rhs, rhs, C->p);
        if (sqrt_mod(P->Y, rhs, C->p) && mpz_sgn(P->Y) != 0) break;
    }
    mpz_set(P->X, x);
    mpz_set_ui(P->Z, 1);
    mpz_clears(x, rhs, NULL);
}

static bool kills(Curve* C, const mpz_t n, const JPt* P) {
    JPt R; ec_jpt_init(&R);
    mpz_t k; mpz_init_set(k, n);
    ec_multi_mul(&R, &k, P, 1, C);
    bool z = ec_jpt_inf(&R);
    mpz_clear(k); ec_jpt_clear(&R);
    return z;
}

/* Of the candidate orders cand[0..n), the one that every random point is
 * killed by, when exactly one is; false otherwise. */
static bool pick_order(Curve* C, mpz_t* cand, int n, mpz_t out, Rng* r) {
    bool alive[8];
    for (int i = 0; i < n; i++) alive[i] = mpz_sgn(cand[i]) > 0;
    JPt P; ec_jpt_init(&P);
    for (int round = 0; round < 24; round++) {
        int left = 0;
        for (int i = 0; i < n; i++) left += alive[i];
        if (left <= 1) break;
        random_point(&P, C, r);
        for (int i = 0; i < n; i++)
            if (alive[i] && !kills(C, cand[i], &P)) alive[i] = false;
    }
    ec_jpt_clear(&P);
    int k = -1, cnt = 0;
    for (int i = 0; i < n; i++) if (alive[i]) { cnt++; k = i; }
    if (cnt != 1) {
        /* two candidates no point separates have equal group structure
         * exponents; the trace candidates for j = 0 / 1728 never do */
        return false;
    }
    mpz_set(out, cand[k]);
    return true;
}

/* Cornacchia: x^2 + d y^2 = p (p prime, d > 0); false when there is none. */
static bool cornacchia(mpz_t x, mpz_t y, unsigned long d, const mpz_t p) {
    mpz_t r0, a, b, t, m;
    mpz_inits(r0, a, b, t, m, NULL);
    bool ok = false;
    mpz_set_ui(t, d); mpz_neg(t, t);
    if (sqrt_mod(r0, t, p)) {
        mpz_tdiv_q_2exp(t, p, 1);
        if (mpz_cmp(r0, t) <= 0) mpz_sub(r0, p, r0);   /* p/2 < r0 < p */
        mpz_set(a, p); mpz_set(b, r0);
        mpz_sqrt(m, p);
        while (mpz_cmp(b, m) > 0) { mpz_mod(t, a, b); mpz_set(a, b); mpz_set(b, t); }
        mpz_mul(t, b, b); mpz_sub(t, p, t);
        if (mpz_divisible_ui_p(t, d)) {
            mpz_divexact_ui(t, t, d);
            if (mpz_perfect_square_p(t)) { mpz_sqrt(y, t); mpz_set(x, b); ok = true; }
        }
    }
    mpz_clears(r0, a, b, t, m, NULL);
    return ok;
}

/* ----------------------------------------------------- small: char. sum -- */

static void order_small(mpz_t out, const Curve* C) {
    unsigned long p = mpz_get_ui(C->p), a = mpz_get_ui(C->a), b = mpz_get_ui(C->b);
    long s = 0;
    mpz_t v, pp; mpz_inits(v, pp, NULL); mpz_set_ui(pp, p);
    for (unsigned long x = 0; x < p; x++) {
        unsigned long r = ((x * x % p + a) % p * x + b) % p;
        mpz_set_ui(v, r);
        s += mpz_legendre(v, pp);
    }
    mpz_clears(v, pp, NULL);
    mpz_set_ui(out, p + 1);
    if (s >= 0) mpz_add_ui(out, out, (unsigned long)s); else mpz_sub_ui(out, out, (unsigned long)(-s));
}

/* ------------------------------------------------------ j = 0 and 1728 -- */

/* #E for a = 0 or b = 0 (not both: singular).  false: no unique candidate. */
static bool order_cm_special(mpz_t out, Curve* C, Rng* r) {
    mpz_t x, y, c[6];
    mpz_inits(x, y, NULL);
    for (int i = 0; i < 6; i++) mpz_init(c[i]);
    int n = 0;
    bool ok = false;
    if (C->a0) {                                          /* j = 0 */
        if (mpz_fdiv_ui(C->p, 3) == 2) { mpz_add_ui(out, C->p, 1); ok = true; }
        else if (cornacchia(x, y, 3, C->p)) {
            /* t in {+-2x, +-(x + 3y), +-(x - 3y)} */
            mpz_t t; mpz_init(t);
            for (int k = 0; k < 3; k++) {
                if (k == 0) mpz_mul_ui(t, x, 2);
                else { mpz_mul_ui(t, y, 3); if (k == 1) mpz_add(t, x, t); else mpz_sub(t, x, t); }
                mpz_add_ui(c[n], C->p, 1); mpz_sub(c[n], c[n], t); n++;
                mpz_add_ui(c[n], C->p, 1); mpz_add(c[n], c[n], t); n++;
            }
            mpz_clear(t);
        }
    } else {                                              /* b = 0: j = 1728 */
        if (mpz_fdiv_ui(C->p, 4) == 3) { mpz_add_ui(out, C->p, 1); ok = true; }
        else if (cornacchia(x, y, 1, C->p)) {
            mpz_t t; mpz_init(t);
            for (int k = 0; k < 2; k++) {
                mpz_mul_ui(t, k ? y : x, 2);
                mpz_add_ui(c[n], C->p, 1); mpz_sub(c[n], c[n], t); n++;
                mpz_add_ui(c[n], C->p, 1); mpz_add(c[n], c[n], t); n++;
            }
            mpz_clear(t);
        }
    }
    if (!ok && n) ok = pick_order(C, c, n, out, r);
    mpz_clears(x, y, NULL);
    for (int i = 0; i < 6; i++) mpz_clear(c[i]);
    return ok;
}

/* ------------------------------------------------- baby-step giant-step -- */

/* Affine arithmetic (with an inversion per operation) for the BSGS tables:
 * the baby steps must be stored in normal form to be looked up. */
static void affine_norm(mpz_t x, const JPt* P, Curve* C) {
    mpz_t zi; mpz_init(zi);
    mpz_invert(zi, P->Z, C->p);
    mpz_mul(zi, zi, zi); mpz_mod(zi, zi, C->p);
    mpz_mul(x, P->X, zi); mpz_mod(x, x, C->p);
    mpz_clear(zi);
}

typedef struct { uint64_t key; int64_t j; } Slot;

static uint64_t xkey(const mpz_t x) { return mpz_size(x) ? (uint64_t)mpz_getlimbn(x, 0) * UINT64_C(0x9E3779B97F4A7C15) : 1; }

/* The n in [lo, lo + step (K - 1)] stepping by `step` (n = lo + k step) with
 * n P = O, at most `cap` of them, into found[]; returns the count (-1: too
 * many points to search). */
static int bsgs(Curve* C, const JPt* P, const mpz_t lo, const mpz_t step, uint64_t K,
                mpz_t* found, int cap) {
    if (K == 0) return 0;
    uint64_t m = (uint64_t)ceil(sqrt((double)K));
    if (m > (UINT64_C(1) << 24)) return -1;
    size_t tsize = 1;
    while (tsize < 2 * m) tsize <<= 1;
    Slot* tab = calloc(tsize, sizeof(Slot));
    if (!tab) return -1;
    /* baby steps: j (step P), j = 0 .. m - 1, keyed by x (so +-j collide) */
    JPt S, B, G, R, T;
    ec_jpt_init(&S); ec_jpt_init(&B); ec_jpt_init(&G); ec_jpt_init(&R); ec_jpt_init(&T);
    mpz_t k, x;
    mpz_inits(k, x, NULL);
    mpz_set(k, step);
    ec_multi_mul(&S, &k, P, 1, C);                     /* S = step P */
    mpz_set_ui(B.X, 1); mpz_set_ui(B.Y, 1); mpz_set_ui(B.Z, 0);
    for (uint64_t j = 0; j < m; j++) {
        if (!ec_jpt_inf(&B)) {
            affine_norm(x, &B, C);
            uint64_t h = xkey(x), pos = h & (tsize - 1);
            while (tab[pos].key) pos = (pos + 1) & (tsize - 1);
            tab[pos].key = h; tab[pos].j = (int64_t)j;
        }
        ec_jadd(&B, &B, &S, C);
    }
    /* giant steps: R_i = lo P + i m S; R_i = -(+-j S)  <=>  n = lo + (i m -+ j) step */
    mpz_set_ui(k, m); mpz_mul(k, k, step);
    ec_multi_mul(&G, &k, P, 1, C);                     /* G = m S */
    mpz_set(k, lo);
    ec_multi_mul(&R, &k, P, 1, C);
    int nf = 0;
    mpz_t cand; mpz_init(cand);
    for (uint64_t i = 0; i <= m && nf >= 0; i++) {
        /* R itself zero: n = lo + i m step */
        mpz_t dk; mpz_init(dk);
        if (ec_jpt_inf(&R)) {
            mpz_set_ui(dk, i * m);
            mpz_mul(cand, dk, step); mpz_add(cand, cand, lo);
            if (i * m < K && nf < cap) mpz_set(found[nf++], cand);
            else if (i * m < K) nf = -1;
        } else {
            affine_norm(x, &R, C);
            uint64_t h = xkey(x), pos = h & (tsize - 1);
            while (tab[pos].key) {
                if (tab[pos].key == h) {
                    int64_t j = tab[pos].j;
                    for (int sgn = -1; sgn <= 1; sgn += 2) {
                        int64_t off = (int64_t)(i * m) + sgn * j;
                        if (off < 0 || (uint64_t)off >= K) continue;
                        mpz_set_si(dk, (long)off);
                        mpz_mul(cand, dk, step); mpz_add(cand, cand, lo);
                        if (!kills(C, cand, P)) continue;
                        bool dup = false;
                        for (int q = 0; q < nf; q++) if (mpz_cmp(found[q], cand) == 0) dup = true;
                        if (dup) continue;
                        if (nf < cap) mpz_set(found[nf++], cand); else { nf = -1; break; }
                    }
                }
                pos = (pos + 1) & (tsize - 1);
            }
        }
        mpz_clear(dk);
        ec_jadd(&R, &R, &G, C);
    }
    mpz_clears(k, x, cand, NULL);
    ec_jpt_clear(&S); ec_jpt_clear(&B); ec_jpt_clear(&G); ec_jpt_clear(&R); ec_jpt_clear(&T);
    free(tab);
    return nf;
}

/* The quadratic twist of C (by a non-residue d): y^2 = x^3 + a d^2 x + b d^3. */
static void twist_of(Curve* T, Curve* C) {
    mpz_t d, a, b;
    mpz_inits(d, a, b, NULL);
    mpz_set_ui(d, 2);
    while (mpz_legendre(d, C->p) != -1) mpz_add_ui(d, d, 1);
    mpz_mul(a, d, d); mpz_mul(a, a, C->a);
    mpz_powm_ui(b, d, 3, C->p); mpz_mul(b, b, C->b);
    ec_curve_init(T, a, b, C->p);
    mpz_clears(d, a, b, NULL);
}

/* #E among the candidates lo + k step (k < K): random points of E, and of the
 * twist (whose order is 2p + 2 - #E), cut the set down to one. */
static bool order_bsgs_range(mpz_t out, Curve* C, const mpz_t lo, const mpz_t step, uint64_t K, Rng* r) {
    enum { CAP = 64 };
    mpz_t live[CAP], f[CAP];
    int nl = -1;
    for (int i = 0; i < CAP; i++) { mpz_init(live[i]); mpz_init(f[i]); }
    Curve Tw;
    twist_of(&Tw, C);
    mpz_t tlo, tstep, s2;
    mpz_inits(tlo, tstep, s2, NULL);
    /* twist candidates: n' = 2p + 2 - n, n = lo + k step  ->  n' = (2p + 2 - lo) - k step */
    mpz_mul_ui(s2, C->p, 2); mpz_add_ui(s2, s2, 2);
    JPt P; ec_jpt_init(&P);
    bool ok = false;
    for (int round = 0; round < 40 && !ok; round++) {
        bool on_twist = round % 2 == 1;
        int nf;
        if (!on_twist) {
            random_point(&P, C, r);
            nf = bsgs(C, &P, lo, step, K, f, CAP);
        } else {
            /* the same progression, read on the twist: n' = s2 - lo - k step,
             * i.e. lo' = s2 - lo - (K - 1) step, step' = step, k' = K - 1 - k */
            random_point(&P, &Tw, r);
            mpz_set_ui(tstep, K - 1); mpz_mul(tstep, tstep, step);
            mpz_sub(tlo, s2, lo); mpz_sub(tlo, tlo, tstep);
            nf = bsgs(&Tw, &P, tlo, step, K, f, CAP);
            for (int i = 0; i < nf; i++) mpz_sub(f[i], s2, f[i]);   /* back to #E */
        }
        if (nf < 0) continue;
        if (nl < 0) { nl = nf; for (int i = 0; i < nf; i++) mpz_set(live[i], f[i]); }
        else {
            int w = 0;
            for (int i = 0; i < nl; i++) {
                bool keep = false;
                for (int j = 0; j < nf; j++) if (mpz_cmp(live[i], f[j]) == 0) keep = true;
                if (keep) mpz_set(live[w++], live[i]);
            }
            nl = w;
        }
        if (nl == 1) { mpz_set(out, live[0]); ok = true; }
        if (nl == 0) break;
    }
    ec_jpt_clear(&P);
    ec_curve_clear(&Tw);
    mpz_clears(tlo, tstep, s2, NULL);
    for (int i = 0; i < CAP; i++) { mpz_clear(live[i]); mpz_clear(f[i]); }
    return ok;
}

/* The Hasse interval [p + 1 - 2 sqrt p, p + 1 + 2 sqrt p]. */
static void hasse(mpz_t lo, mpz_t hi, const mpz_t p) {
    mpz_t s; mpz_init(s);
    mpz_mul_ui(s, p, 4); mpz_sqrt(s, s);          /* floor(2 sqrt p) */
    mpz_add_ui(lo, p, 1); mpz_sub(lo, lo, s);
    mpz_add_ui(hi, p, 1); mpz_add(hi, hi, s);
    mpz_clear(s);
}

#ifdef USE_FLINT
/* ------------------------------------------------------------- Schoof -- */

typedef struct {
    fmpz_mod_ctx_t ctx;
    fmpz_t a, b, p;
    fmpz_mod_poly_t f;                 /* x^3 + a x + b */
    fmpz_mod_poly_t* psi;              /* Psi_0 .. Psi_{npsi - 1}, unreduced */
    slong npsi;
} Sch;

/* The y-free division polynomials: psi_n = Psi_n (n odd), 2 y Psi_n (n even). */
static void psi_table(Sch* S, slong nmax) {
    S->npsi = nmax + 1;
    S->psi = malloc((size_t)S->npsi * sizeof(fmpz_mod_poly_t));
    for (slong i = 0; i < S->npsi; i++) fmpz_mod_poly_init(S->psi[i], S->ctx);
    fmpz_mod_poly_struct* P = (fmpz_mod_poly_struct*)S->psi;
    fmpz_t c; fmpz_init(c);
    fmpz_mod_poly_zero(&P[0], S->ctx);
    if (nmax >= 1) fmpz_mod_poly_one(&P[1], S->ctx);
    if (nmax >= 2) fmpz_mod_poly_one(&P[2], S->ctx);
    if (nmax >= 3) {   /* 3x^4 + 6a x^2 + 12 b x - a^2 */
        fmpz_mod_poly_set_coeff_ui(&P[3], 4, 3, S->ctx);
        fmpz_mul_ui(c, S->a, 6); fmpz_mod_poly_set_coeff_fmpz(&P[3], 2, c, S->ctx);
        fmpz_mul_ui(c, S->b, 12); fmpz_mod_poly_set_coeff_fmpz(&P[3], 1, c, S->ctx);
        fmpz_mul(c, S->a, S->a); fmpz_neg(c, c); fmpz_mod_poly_set_coeff_fmpz(&P[3], 0, c, S->ctx);
    }
    if (nmax >= 4) {   /* 2 (x^6 + 5a x^4 + 20b x^3 - 5a^2 x^2 - 4ab x - 8b^2 - a^3) */
        fmpz_mod_poly_set_coeff_ui(&P[4], 6, 2, S->ctx);
        fmpz_mul_ui(c, S->a, 10); fmpz_mod_poly_set_coeff_fmpz(&P[4], 4, c, S->ctx);
        fmpz_mul_ui(c, S->b, 40); fmpz_mod_poly_set_coeff_fmpz(&P[4], 3, c, S->ctx);
        fmpz_mul(c, S->a, S->a); fmpz_mul_si(c, c, -10); fmpz_mod_poly_set_coeff_fmpz(&P[4], 2, c, S->ctx);
        fmpz_mul(c, S->a, S->b); fmpz_mul_si(c, c, -8); fmpz_mod_poly_set_coeff_fmpz(&P[4], 1, c, S->ctx);
        fmpz_t d; fmpz_init(d);
        fmpz_mul(c, S->b, S->b); fmpz_mul_si(c, c, -16);
        fmpz_mul(d, S->a, S->a); fmpz_mul(d, d, S->a); fmpz_mul_si(d, d, -2);
        fmpz_add(c, c, d);
        fmpz_mod_poly_set_coeff_fmpz(&P[4], 0, c, S->ctx);
        fmpz_clear(d);
    }
    fmpz_mod_poly_t F2, t1, t2, t3;           /* F2 = 16 f^2 */
    fmpz_mod_poly_init(F2, S->ctx); fmpz_mod_poly_init(t1, S->ctx);
    fmpz_mod_poly_init(t2, S->ctx); fmpz_mod_poly_init(t3, S->ctx);
    fmpz_mod_poly_mul(F2, S->f, S->f, S->ctx);
    fmpz_mod_poly_scalar_mul_ui(F2, F2, 16, S->ctx);
    for (slong n = 5; n <= nmax; n++) {
        slong m = n / 2;
        if (n & 1) {   /* n = 2m + 1 */
            fmpz_mod_poly_pow(t1, &P[m], 3, S->ctx);
            fmpz_mod_poly_mul(t1, t1, &P[m + 2], S->ctx);
            fmpz_mod_poly_pow(t2, &P[m + 1], 3, S->ctx);
            fmpz_mod_poly_mul(t2, t2, &P[m - 1], S->ctx);
            if (m & 1) fmpz_mod_poly_mul(t2, t2, F2, S->ctx);
            else fmpz_mod_poly_mul(t1, t1, F2, S->ctx);
            fmpz_mod_poly_sub(&P[n], t1, t2, S->ctx);
        } else {       /* n = 2m */
            fmpz_mod_poly_mul(t1, &P[m - 1], &P[m - 1], S->ctx);
            fmpz_mod_poly_mul(t1, t1, &P[m + 2], S->ctx);
            fmpz_mod_poly_mul(t2, &P[m + 1], &P[m + 1], S->ctx);
            fmpz_mod_poly_mul(t2, t2, &P[m - 2], S->ctx);
            fmpz_mod_poly_sub(t3, t1, t2, S->ctx);
            fmpz_mod_poly_mul(&P[n], t3, &P[m], S->ctx);
        }
    }
    fmpz_mod_poly_clear(F2, S->ctx); fmpz_mod_poly_clear(t1, S->ctx);
    fmpz_mod_poly_clear(t2, S->ctx); fmpz_mod_poly_clear(t3, S->ctx);
    fmpz_clear(c);
}

/* Arithmetic on points (X, Y y) of E over R = F_p[x]/(h). */
typedef struct {
    Sch* S;
    fmpz_mod_poly_t h, hinv, fr;       /* modulus, its inverse series, f mod h */
    bool fail;                         /* an inversion failed */
} Ring;

static void r_mul(fmpz_mod_poly_t r, const fmpz_mod_poly_t a, const fmpz_mod_poly_t b, Ring* R) {
    fmpz_mod_poly_mulmod_preinv(r, a, b, R->h, R->hinv, R->S->ctx);
}
static bool r_inv(fmpz_mod_poly_t r, const fmpz_mod_poly_t a, Ring* R) {
    if (fmpz_mod_poly_is_zero(a, R->S->ctx)) { R->fail = true; return false; }
    if (!fmpz_mod_poly_invmod(r, a, R->h, R->S->ctx)) { R->fail = true; return false; }
    return true;
}

/* (X3, Y3) = (X1, Y1) + (X2, Y2), the x-coordinates differing. */
static void r_add(fmpz_mod_poly_t X3, fmpz_mod_poly_t Y3,
                  const fmpz_mod_poly_t X1, const fmpz_mod_poly_t Y1,
                  const fmpz_mod_poly_t X2, const fmpz_mod_poly_t Y2, Ring* R) {
    const fmpz_mod_ctx_struct* ctx = R->S->ctx;
    fmpz_mod_poly_t L, t, u;
    fmpz_mod_poly_init(L, ctx); fmpz_mod_poly_init(t, ctx); fmpz_mod_poly_init(u, ctx);
    fmpz_mod_poly_sub(t, X2, X1, ctx);
    if (r_inv(t, t, R)) {
        fmpz_mod_poly_sub(u, Y2, Y1, ctx);
        r_mul(L, u, t, R);                            /* Lambda */
        r_mul(t, L, L, R); r_mul(t, t, R->fr, R);     /* Lambda^2 f */
        fmpz_mod_poly_sub(t, t, X1, ctx); fmpz_mod_poly_sub(t, t, X2, ctx);
        fmpz_mod_poly_sub(u, X1, t, ctx);
        r_mul(u, L, u, R);
        fmpz_mod_poly_sub(Y3, u, Y1, ctx);
        fmpz_mod_poly_set(X3, t, ctx);
    }
    fmpz_mod_poly_clear(L, ctx); fmpz_mod_poly_clear(t, ctx); fmpz_mod_poly_clear(u, ctx);
}

/* (X3, Y3) = 2 (X1, Y1). */
static void r_dbl(fmpz_mod_poly_t X3, fmpz_mod_poly_t Y3,
                  const fmpz_mod_poly_t X1, const fmpz_mod_poly_t Y1, Ring* R) {
    const fmpz_mod_ctx_struct* ctx = R->S->ctx;
    fmpz_mod_poly_t L, t, u;
    fmpz_mod_poly_init(L, ctx); fmpz_mod_poly_init(t, ctx); fmpz_mod_poly_init(u, ctx);
    r_mul(t, Y1, R->fr, R);
    fmpz_mod_poly_scalar_mul_ui(t, t, 2, ctx);        /* 2 Y f */
    if (r_inv(t, t, R)) {
        r_mul(u, X1, X1, R);
        fmpz_mod_poly_scalar_mul_ui(u, u, 3, ctx);
        fmpz_t a; fmpz_init_set(a, R->S->a);
        fmpz_mod_poly_t ca; fmpz_mod_poly_init(ca, ctx);
        fmpz_mod_poly_set_fmpz(ca, a, ctx);
        fmpz_mod_poly_add(u, u, ca, ctx);
        fmpz_mod_poly_clear(ca, ctx); fmpz_clear(a);
        r_mul(L, u, t, R);
        r_mul(t, L, L, R); r_mul(t, t, R->fr, R);
        fmpz_mod_poly_sub(t, t, X1, ctx); fmpz_mod_poly_sub(t, t, X1, ctx);
        fmpz_mod_poly_sub(u, X1, t, ctx);
        r_mul(u, L, u, R);
        fmpz_mod_poly_sub(Y3, u, Y1, ctx);
        fmpz_mod_poly_set(X3, t, ctx);
    }
    fmpz_mod_poly_clear(L, ctx); fmpz_mod_poly_clear(t, ctx); fmpz_mod_poly_clear(u, ctx);
}

/* [n](x, y) for 1 <= n < l, from the division polynomials T[] (mod h). */
static void r_mulx(fmpz_mod_poly_t Xn, fmpz_mod_poly_t Yn, slong n,
                   fmpz_mod_poly_struct* T, Ring* R) {
    const fmpz_mod_ctx_struct* ctx = R->S->ctx;
    if (n == 1) {
        fmpz_mod_poly_zero(Xn, ctx); fmpz_mod_poly_set_coeff_ui(Xn, 1, 1, ctx);
        fmpz_mod_poly_one(Yn, ctx);
        return;
    }
    fmpz_mod_poly_t num, den, t, P2n;
    fmpz_mod_poly_init(num, ctx); fmpz_mod_poly_init(den, ctx);
    fmpz_mod_poly_init(t, ctx); fmpz_mod_poly_init(P2n, ctx);
    /* Psi_{2n} = (Psi_{n+2} Psi_{n-1}^2 - Psi_{n-2} Psi_{n+1}^2) Psi_n  (n >= 2;
     * n = 2 gives Psi_4) */
    if (n == 2) fmpz_mod_poly_set(P2n, &T[4], ctx);
    else {
        r_mul(num, &T[n - 1], &T[n - 1], R); r_mul(num, num, &T[n + 2], R);
        r_mul(t, &T[n + 1], &T[n + 1], R); r_mul(t, t, &T[n - 2], R);
        fmpz_mod_poly_sub(num, num, t, ctx);
        r_mul(P2n, num, &T[n], R);
    }
    /* x-part */
    r_mul(num, &T[n - 1], &T[n + 1], R);
    r_mul(den, &T[n], &T[n], R);
    if (n & 1) { r_mul(num, num, R->fr, R); fmpz_mod_poly_scalar_mul_ui(num, num, 4, ctx); }
    else { r_mul(den, den, R->fr, R); fmpz_mod_poly_scalar_mul_ui(den, den, 4, ctx); }
    if (r_inv(den, den, R)) {
        r_mul(num, num, den, R);
        fmpz_mod_poly_zero(t, ctx); fmpz_mod_poly_set_coeff_ui(t, 1, 1, ctx);
        fmpz_mod_poly_sub(Xn, t, num, ctx);
        /* y-part: Psi_{2n} / Psi_n^4, times 1 / (16 f^2) for even n */
        r_mul(den, &T[n], &T[n], R); r_mul(den, den, den, R);
        if (!(n & 1)) {
            r_mul(t, R->fr, R->fr, R); fmpz_mod_poly_scalar_mul_ui(t, t, 16, ctx);
            r_mul(den, den, t, R);
        }
        if (r_inv(den, den, R)) r_mul(Yn, P2n, den, R);
    }
    fmpz_mod_poly_clear(num, ctx); fmpz_mod_poly_clear(den, ctx);
    fmpz_mod_poly_clear(t, ctx); fmpz_mod_poly_clear(P2n, ctx);
}

/* t mod l, or -1 when it could not be determined (an inversion failed). */
static long schoof_l(Sch* S, slong l) {
    const fmpz_mod_ctx_struct* ctx = S->ctx;
    Ring R; R.S = S; R.fail = false;
    fmpz_mod_poly_init(R.h, ctx); fmpz_mod_poly_init(R.hinv, ctx); fmpz_mod_poly_init(R.fr, ctx);
    fmpz_mod_poly_make_monic(R.h, S->psi[l], ctx);
    slong dh = fmpz_mod_poly_degree(R.h, ctx);
    fmpz_mod_poly_reverse(R.hinv, R.h, dh + 1, ctx);
    fmpz_mod_poly_inv_series(R.hinv, R.hinv, dh + 1, ctx);
    fmpz_mod_poly_rem(R.fr, S->f, R.h, ctx);
    /* T[k] = Psi_k mod h, k <= l + 2 */
    fmpz_mod_poly_struct* T = malloc((size_t)(l + 3) * sizeof(fmpz_mod_poly_struct));
    for (slong k = 0; k <= l + 2; k++) {
        fmpz_mod_poly_init(&T[k], ctx);
        fmpz_mod_poly_rem(&T[k], S->psi[k], R.h, ctx);
    }
    fmpz_mod_poly_t Xp, Yp, X2, Y2, Xq, Yq, Xs, Ys, XT, YT, g, t;
    fmpz_mod_poly_struct* all[] = { Xp, Yp, X2, Y2, Xq, Yq, Xs, Ys, XT, YT, g, t };
    for (size_t i = 0; i < sizeof all / sizeof all[0]; i++) fmpz_mod_poly_init(all[i], ctx);
    fmpz_t e; fmpz_init(e);
    long res = -1;

    fmpz_mod_poly_powmod_x_fmpz_preinv(Xp, S->p, R.h, R.hinv, ctx);           /* x^p */
    fmpz_sub_ui(e, S->p, 1); fmpz_fdiv_q_2exp(e, e, 1);
    fmpz_mod_poly_powmod_fmpz_binexp_preinv(Yp, R.fr, e, R.h, R.hinv, ctx);   /* f^((p-1)/2) */
    fmpz_mod_poly_compose_mod(X2, Xp, Xp, R.h, ctx);                         /* x^(p^2) */
    fmpz_mod_poly_compose_mod(Y2, Yp, Xp, R.h, ctx);
    r_mul(Y2, Y2, Yp, &R);
    slong q = (slong)fmpz_fdiv_ui(S->p, (ulong)l);
    r_mulx(Xq, Yq, q, T, &R);
    if (R.fail) goto done;
    fmpz_mod_poly_sub(t, X2, Xq, ctx);
    fmpz_mod_poly_gcd(g, t, R.h, ctx);
    if (fmpz_mod_poly_degree(g, ctx) == 0) {
        r_add(Xs, Ys, X2, Y2, Xq, Yq, &R);
        if (R.fail) goto done;
        fmpz_mod_poly_set(XT, Xp, ctx); fmpz_mod_poly_set(YT, Yp, ctx);
        for (slong tau = 1; tau <= (l - 1) / 2; tau++) {
            if (tau == 2) r_dbl(XT, YT, Xp, Yp, &R);
            else if (tau > 2) r_add(XT, YT, XT, YT, Xp, Yp, &R);
            if (R.fail) goto done;
            if (fmpz_mod_poly_equal(XT, Xs, ctx)) {
                res = fmpz_mod_poly_equal(YT, Ys, ctx) ? tau : l - tau;
                break;
            }
        }
    } else {
        /* pi^2 = +-[q] on some l-torsion point */
        long w = -1;
        for (long z = 1; z < l; z++) if ((z * z) % l == q) { w = z; break; }
        if (w < 0) res = 0;
        else {
            fmpz_mod_poly_t Xw, Yw;
            fmpz_mod_poly_init(Xw, ctx); fmpz_mod_poly_init(Yw, ctx);
            r_mulx(Xw, Yw, w, T, &R);
            if (!R.fail) {
                fmpz_mod_poly_sub(t, Xp, Xw, ctx);
                fmpz_mod_poly_gcd(g, t, R.h, ctx);
                if (fmpz_mod_poly_degree(g, ctx) == 0) res = 0;
                else {
                    fmpz_mod_poly_sub(t, Yp, Yw, ctx);
                    fmpz_mod_poly_gcd(g, t, R.h, ctx);
                    res = fmpz_mod_poly_degree(g, ctx) > 0 ? (2 * w) % l : (l - (2 * w) % l) % l;
                }
            }
            fmpz_mod_poly_clear(Xw, ctx); fmpz_mod_poly_clear(Yw, ctx);
        }
    }
done:
    for (size_t i = 0; i < sizeof all / sizeof all[0]; i++) fmpz_mod_poly_clear(all[i], ctx);
    for (slong k = 0; k <= l + 2; k++) fmpz_mod_poly_clear(&T[k], ctx);
    free(T);
    fmpz_mod_poly_clear(R.h, ctx); fmpz_mod_poly_clear(R.hinv, ctx); fmpz_mod_poly_clear(R.fr, ctx);
    fmpz_clear(e);
    return res;
}

/* t mod 2: 0 exactly when E has a point of order 2 (f has a root). */
static long schoof_2(Sch* S) {
    const fmpz_mod_ctx_struct* ctx = S->ctx;
    fmpz_mod_poly_t xp, finv, g, x;
    fmpz_mod_poly_init(xp, ctx); fmpz_mod_poly_init(finv, ctx);
    fmpz_mod_poly_init(g, ctx); fmpz_mod_poly_init(x, ctx);
    fmpz_mod_poly_reverse(finv, S->f, 4, ctx);
    fmpz_mod_poly_inv_series(finv, finv, 4, ctx);
    fmpz_mod_poly_powmod_x_fmpz_preinv(xp, S->p, S->f, finv, ctx);
    fmpz_mod_poly_set_coeff_ui(x, 1, 1, ctx);
    fmpz_mod_poly_sub(xp, xp, x, ctx);
    fmpz_mod_poly_gcd(g, xp, S->f, ctx);
    long r = fmpz_mod_poly_degree(g, ctx) > 0 ? 0 : 1;
    fmpz_mod_poly_clear(xp, ctx); fmpz_mod_poly_clear(finv, ctx);
    fmpz_mod_poly_clear(g, ctx); fmpz_mod_poly_clear(x, ctx);
    return r;
}

/* #E by Schoof, finished by BSGS over the residue class. */
static bool order_schoof(mpz_t out, Curve* C, Rng* rg) {
    Sch S;
    fmpz_init(S.a); fmpz_init(S.b); fmpz_init(S.p);
    fmpz_set_mpz(S.a, C->a); fmpz_set_mpz(S.b, C->b); fmpz_set_mpz(S.p, C->p);
    fmpz_mod_ctx_init(S.ctx, S.p);
    fmpz_mod_poly_init(S.f, S.ctx);
    fmpz_mod_poly_set_coeff_ui(S.f, 3, 1, S.ctx);
    fmpz_mod_poly_set_coeff_fmpz(S.f, 1, S.a, S.ctx);
    fmpz_mod_poly_set_coeff_fmpz(S.f, 0, S.b, S.ctx);
    /* primes l until  M = prod l > 4 sqrt(p) / 2^22  (BSGS covers the rest) */
    mpz_t M, target, tr, lo, hi, step, base, tmp;
    mpz_inits(M, target, tr, lo, hi, step, base, tmp, NULL);
    mpz_mul_ui(target, C->p, 16); mpz_sqrt(target, target);
    mpz_tdiv_q_2exp(target, target, 22);
    slong ls[64]; int nl = 0;
    mpz_set_ui(M, 2);
    for (slong l = 3; mpz_cmp(M, target) <= 0 && nl < 64; l += 2) {
        bool prime = true;
        for (slong d = 3; d * d <= l; d += 2) if (l % d == 0) prime = false;
        if (!prime || mpz_divisible_ui_p(C->p, (unsigned long)l)) continue;
        ls[nl++] = l;
        mpz_mul_ui(M, M, (unsigned long)l);
    }
    S.psi = NULL; S.npsi = 0;
    if (nl > 0) psi_table(&S, ls[nl - 1] + 2);   /* small p: t mod 2 is enough */
    /* CRT over t mod 2 and t mod l */
    long r2 = schoof_2(&S);
    mpz_set_si(tr, r2); mpz_set_ui(M, 2);
    bool ok = true;
    for (int i = 0; i < nl && ok; i++) {
        long rl = schoof_l(&S, ls[i]);
        if (rl < 0) { ok = false; break; }
        /* tr = tr mod M, rl mod l  ->  mod M l */
        mpz_t inv, ll; mpz_inits(inv, ll, NULL);
        mpz_set_ui(ll, (unsigned long)ls[i]);
        mpz_invert(inv, M, ll);
        mpz_set_si(tmp, rl); mpz_sub(tmp, tmp, tr);
        mpz_mul(tmp, tmp, inv); mpz_mod(tmp, tmp, ll);
        mpz_mul(tmp, tmp, M); mpz_add(tr, tr, tmp);
        mpz_mul(M, M, ll);
        mpz_clears(inv, ll, NULL);
    }
    if (ok) {
        /* N = p + 1 - t, t = tr (mod M): candidates in the Hasse interval form
         * the progression lo + k M */
        hasse(lo, hi, C->p);
        mpz_add_ui(base, C->p, 1); mpz_sub(base, base, tr);      /* N = base (mod M) */
        mpz_sub(tmp, base, lo); mpz_fdiv_r(tmp, tmp, M);
        mpz_add(lo, lo, tmp);                                     /* first candidate >= lo */
        if (mpz_cmp(lo, hi) > 0) ok = false;
        else {
            mpz_sub(tmp, hi, lo); mpz_fdiv_q(tmp, tmp, M);
            uint64_t K = mpz_get_ui(tmp) + 1;
            ok = order_bsgs_range(out, C, lo, M, K, rg);
        }
    }
    for (slong i = 0; i < S.npsi; i++) fmpz_mod_poly_clear(S.psi[i], S.ctx);
    free(S.psi);
    fmpz_mod_poly_clear(S.f, S.ctx);
    fmpz_mod_ctx_clear(S.ctx);
    fmpz_clear(S.a); fmpz_clear(S.b); fmpz_clear(S.p);
    mpz_clears(M, target, tr, lo, hi, step, base, tmp, NULL);
    return ok;
}
#endif /* USE_FLINT */

enum { M_AUTO, M_SUM, M_CM, M_BSGS, M_SCHOOF };

/* #E(F_p); false when the method could not settle it. */
static bool ec_order_m(mpz_t out, Curve* C, int method) {
    Rng r; r.s = (uint64_t)mpz_fdiv_ui(C->p, 0xFFFFFFFBu) * 2654435761u + 12345;
    size_t bits = mpz_sizeinbase(C->p, 2);
    if (method == M_SUM) { if (bits > 24) return false; order_small(out, C); return true; }
    if (method == M_CM) return (C->a0 || mpz_sgn(C->b) == 0) && order_cm_special(out, C, &r);
    if (method == M_AUTO && bits <= 14) { order_small(out, C); return true; }
    if (method == M_AUTO && (C->a0 || mpz_sgn(C->b) == 0) && order_cm_special(out, C, &r)) return true;
    mpz_t lo, hi, one, tmp;
    mpz_inits(lo, hi, one, tmp, NULL);
    bool ok = false;
    if ((method == M_AUTO && bits <= 64) || (method == M_BSGS && bits <= 80)) {
        hasse(lo, hi, C->p);
        mpz_set_ui(one, 1);
        mpz_sub(tmp, hi, lo);
        ok = order_bsgs_range(out, C, lo, one, mpz_get_ui(tmp) + 1, &r);
    }
#ifdef USE_FLINT
    else if (method == M_AUTO || method == M_SCHOOF) ok = order_schoof(out, C, &r);
#endif
    mpz_clears(lo, hi, one, tmp, NULL);
    return ok;
}

static bool ec_order(mpz_t out, Curve* C) { return ec_order_m(out, C, M_AUTO); }

static Expr* builtin_ec_order(Expr* res) {
    size_t na = res->data.function.arg_count;
    if (na != 1 && na != 2) return NULL;
    int method = M_AUTO;
    if (na == 2) {
        const Expr* o = res->data.function.args[1];
        const char* m = NULL;
        if (o->type == EXPR_FUNCTION && o->data.function.arg_count == 2 &&
            o->data.function.head->type == EXPR_SYMBOL && o->data.function.head->data.symbol.name == SYM_Rule &&
            o->data.function.args[0]->type == EXPR_SYMBOL &&
            o->data.function.args[0]->data.symbol.name == SYM_Method) {
            const Expr* v = o->data.function.args[1];
            if (v->type == EXPR_STRING) m = v->data.string;
            else if (v->type == EXPR_SYMBOL && v->data.symbol.name == SYM_Automatic) m = "Automatic";
        }
        if (m && !strcmp(m, "Automatic")) method = M_AUTO;
        else if (m && !strcmp(m, "CharacterSum")) method = M_SUM;
        else if (m && !strcmp(m, "ComplexMultiplication")) method = M_CM;
        else if (m && !strcmp(m, "BabyStepGiantStep")) method = M_BSGS;
        else if (m && !strcmp(m, "Schoof")) method = M_SCHOOF;
        else {
            ec_msg_with(EC_ORDER, "method", "`%s` is not Method -> Automatic, \"CharacterSum\", "
                        "\"ComplexMultiplication\", \"BabyStepGiantStep\" or \"Schoof\".", o);
            return NULL;
        }
    }
    Curve C;
    if (!ec_read_curve(EC_ORDER, res->data.function.args[0], &C)) return NULL;
    if (!mpz_probab_prime_p(C.p, 25)) {
        ec_msg_with(EC_ORDER, "prime", "The modulus of `%s` is not prime.", res->data.function.args[0]);
        ec_curve_clear(&C);
        return NULL;
    }
    mpz_t n; mpz_init(n);
    Expr* out = NULL;
    if (ec_order_m(n, &C, method)) out = mpz_expr(n);
    else if (method != M_AUTO) {
        mth_message(EC_ORDER, "meth", "The method does not apply to this curve or size.");
    } else {
#ifndef USE_FLINT
        mth_message(EC_ORDER, "flint", "Counting points on curves over primes above 2^64 needs FLINT.");
#else
        mth_message(EC_ORDER, "fail", "The point count could not be determined.");
#endif
    }
    mpz_clear(n);
    ec_curve_clear(&C);
    return out;
}

/* ---------------------------------------------------------- CM curves -- */

static Expr* curve_row(const mpz_t a, const mpz_t b, const mpz_t p, const mpz_t n) {
    Expr* c3[3] = { mpz_expr(a), mpz_expr(b), mpz_expr(p) };
    Expr* row[2] = { expr_new_function(expr_new_symbol(SYM_List), c3, 3), mpz_expr(n) };
    return expr_new_function(expr_new_symbol(SYM_List), row, 2);
}

static Expr* builtin_ec_cm(Expr* res) {
    if (res->data.function.arg_count != 2) return NULL;
    const Expr* De = res->data.function.args[0];
    const Expr* pe = res->data.function.args[1];
    if (De->type != EXPR_INTEGER || De->data.integer >= 0 || De->data.integer < -1000000 ||
        ((-De->data.integer) % 4 != 0 && (-De->data.integer) % 4 != 3)) {
        ec_msg_with(EC_CM, "disc", "`%s` is not a negative discriminant (D < 0, D == 0 or 1 mod 4, |D| <= 10^6).", De);
        return NULL;
    }
    mpz_t p; mpz_init(p);
    if (!ec_get_int(pe, p) || mpz_cmp_ui(p, 3) <= 0 || !mpz_probab_prime_p(p, 25)) {
        ec_msg_with(EC_CM, "prime", "`%s` is not a prime above 3.", pe);
        mpz_clear(p);
        return NULL;
    }
    long D = (long)De->data.integer;
    Rng r; r.s = (uint64_t)mpz_fdiv_ui(p, 0xFFFFFFFBu) * 2654435761u + (uint64_t)(-D);
    Expr** rows = NULL;
    size_t nrows = 0, cap = 0;
    mpz_t a, b, n, zero;
    mpz_inits(a, b, n, zero, NULL);
#define PUSH_ROW(e) do { if (nrows == cap) { cap = cap ? 2 * cap : 8; rows = realloc(rows, cap * sizeof(Expr*)); } rows[nrows++] = (e); } while (0)
    if (D == -3 || D == -4) {
        /* CM by Z[(1 + sqrt -3)/2] (Z[i]) needs p == 1 mod 3 (mod 4); then the
         * six (four) twists y^2 = x^3 + b (x^3 + a x) have distinct orders:
         * try b (a) = 1, 2, 3, ... until every order is seen. */
        unsigned long need = D == -3 ? 6 : 4;
        if (mpz_fdiv_ui(p, D == -3 ? 3 : 4) == 1) {
            mpz_t seen[6]; unsigned long ns = 0;
            for (int i = 0; i < 6; i++) mpz_init(seen[i]);
            for (unsigned long c = 1; c < 1000 && ns < need; c++) {
                if (D == -3) { mpz_set_ui(a, 0); mpz_set_ui(b, c); } else { mpz_set_ui(a, c); mpz_set_ui(b, 0); }
                Curve C;
                ec_curve_init(&C, a, b, p);
                bool ok = mpz_sgn(C.a) || mpz_sgn(C.b) ? ec_order(n, &C) : false;
                ec_curve_clear(&C);
                if (!ok) continue;
                bool dup = false;
                for (unsigned long i = 0; i < ns; i++) if (mpz_cmp(seen[i], n) == 0) dup = true;
                if (dup) continue;
                mpz_set(seen[ns++], n);
                PUSH_ROW(curve_row(a, b, p, n));
            }
            for (int i = 0; i < 6; i++) mpz_clear(seen[i]);
        }
    }
#ifdef USE_FLINT
    else {
        /* 4p = t^2 + |D| v^2 */
        mpz_t t, v, p4; mpz_inits(t, v, p4, NULL);
        bool rep = false;
        mpz_mul_ui(p4, p, 4);
        /* Cornacchia for 4p = t^2 + |D| v^2 (Cohen, Algorithm 1.5.3) */
        {
            mpz_t x0, A, B, l, w, dd;
            mpz_inits(x0, A, B, l, w, dd, NULL);
            mpz_set_si(dd, D);
            if (sqrt_mod(x0, dd, p)) {
                if ((int)mpz_odd_p(x0) != (int)(D & 1)) mpz_sub(x0, p, x0);
                mpz_mul_ui(A, p, 2);
                mpz_set(B, x0);
                mpz_sqrt(l, p4);                               /* floor(2 sqrt p) */
                while (mpz_cmp(B, l) > 0) { mpz_mod(w, A, B); mpz_set(A, B); mpz_set(B, w); }
                mpz_mul(w, B, B); mpz_sub(w, p4, w);
                if (mpz_sgn(w) >= 0 && mpz_divisible_ui_p(w, (unsigned long)(-D))) {
                    mpz_divexact_ui(w, w, (unsigned long)(-D));
                    if (mpz_perfect_square_p(w)) { mpz_sqrt(v, w); mpz_set(t, B); rep = true; }
                }
            }
            mpz_clears(x0, A, B, l, w, dd, NULL);
        }
        if (rep) {
            fmpz_poly_t H; fmpz_poly_init(H);
            acb_modular_hilbert_class_poly(H, D);
            fmpz_t fp; fmpz_init(fp); fmpz_set_mpz(fp, p);
            fmpz_mod_ctx_t ctx; fmpz_mod_ctx_init(ctx, fp);
            fmpz_mod_poly_t Hp; fmpz_mod_poly_init(Hp, ctx);
            fmpz_mod_poly_set_fmpz_poly(Hp, H, ctx);
            fmpz_mod_poly_factor_t rts; fmpz_mod_poly_factor_init(rts, ctx);
            if (fmpz_mod_poly_degree(Hp, ctx) > 0) fmpz_mod_poly_roots(rts, Hp, 0, ctx);
            mpz_t j, k, c, n1, n2, cand[2];
            mpz_inits(j, k, c, n1, n2, cand[0], cand[1], NULL);
            mpz_add_ui(n1, p, 1); mpz_sub(n1, n1, t);
            mpz_add_ui(n2, p, 1); mpz_add(n2, n2, t);
            for (slong i = 0; i < rts->num; i++) {
                fmpz_t r0; fmpz_init(r0);
                fmpz_mod_poly_get_coeff_fmpz(r0, rts->poly + i, 0, ctx);   /* x - j */
                fmpz_neg(r0, r0); fmpz_mod(r0, r0, fp);
                fmpz_get_mpz(j, r0);
                fmpz_clear(r0);
                /* k = j / (1728 - j);  y^2 = x^3 + 3k x + 2k has j-invariant j */
                mpz_set_ui(c, 1728); mpz_sub(c, c, j); mpz_mod(c, c, p);
                if (mpz_sgn(c) == 0 || mpz_sgn(j) == 0) continue;
                mpz_invert(c, c, p);
                mpz_mul(k, j, c); mpz_mod(k, k, p);
                mpz_mul_ui(a, k, 3); mpz_mod(a, a, p);
                mpz_mul_ui(b, k, 2); mpz_mod(b, b, p);
                for (int tw = 0; tw < 2; tw++) {
                    Curve C;
                    if (tw) {
                        Curve C0; ec_curve_init(&C0, a, b, p);
                        twist_of(&C, &C0);
                        ec_curve_clear(&C0);
                    } else ec_curve_init(&C, a, b, p);
                    mpz_set(cand[0], n1); mpz_set(cand[1], n2);
                    if (pick_order(&C, cand, 2, n, &r)) PUSH_ROW(curve_row(C.a, C.b, p, n));
                    ec_curve_clear(&C);
                }
            }
            mpz_clears(j, k, c, n1, n2, cand[0], cand[1], NULL);
            fmpz_mod_poly_factor_clear(rts, ctx);
            fmpz_mod_poly_clear(Hp, ctx);
            fmpz_mod_ctx_clear(ctx);
            fmpz_clear(fp);
            fmpz_poly_clear(H);
        }
        mpz_clears(t, v, p4, NULL);
    }
#endif
#undef PUSH_ROW
    mpz_clears(a, b, n, zero, p, NULL);
    Expr* out = expr_new_function(expr_new_symbol(SYM_List), rows, nrows);
    free(rows);
    return out;
}

static void reg(const char* name, BuiltinFunc f, const char* doc) {
    symtab_add_builtin(name, f);
    symtab_get_def(name)->attributes |= ATTR_PROTECTED;
    symtab_set_docstring(name, doc);
}

void experimental_ec_count_init(void) {
    reg(EC_ORDER, builtin_ec_order,
        "Experimental`EllipticCurve`ECOrder[{a, b, p}] is the number of points of "
        "y^2 = x^3 + a x + b over F_p (p prime), the point at infinity included: a "
        "character sum for small p, Cornacchia for a = 0 or b = 0, baby-step giant-step "
        "to 64 bits, Schoof's algorithm beyond. Method -> \"CharacterSum\", "
        "\"ComplexMultiplication\", \"BabyStepGiantStep\" or \"Schoof\" forces one.");
    reg(EC_CM, builtin_ec_cm,
        "Experimental`EllipticCurve`ECCMCurves[D, p] gives the curves over F_p with "
        "complex multiplication by the order of discriminant D < 0, each with its "
        "number of points, as {{{a, b, p}, n}, ...}; {} when 4p is not t^2 + |D| v^2. "
        "The j-invariants are the roots of the Hilbert class polynomial of D mod p.");
}
