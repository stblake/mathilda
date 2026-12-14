/*
 * ac_zeta.c
 * ---------
 * Rational places of a curve over finite fields: c["PlaceCounts", r, Modulus -> p]
 * is {N_1, ..., N_r}, N_k the number of places of degree 1 of the function field
 * GF(p^k)(x)[y]/(f mod p) -- the points of the smooth projective model over
 * GF(p^k).  From N_1..N_g the L-polynomial of the zeta function follows by
 * Newton's identities, and h = L(1) is the order of the degree-0 class group
 * Jac(C)(GF(p)) (Weil); Trager's torsion test (src/internal/trager,
 * TorsionModP.m) reads the order of a residue divisor off h.
 *
 * COUNTING.  ac_place_counts counts the ordinary fibres by closed points
 * (one distinct-degree factorisation per Frobenius orbit, over Zech-logarithm
 * fields when small; see the comment above it) and the other fibres as
 * below.  ac_place_counts_enum, the reference (Method -> "Enumerate"), visits
 * the places over each x0 in P^1(GF(q)), q = p^k, for every k:
 *   - an ORDINARY fibre (x0 finite, lc_y f(x0) != 0, disc_y f(x0) != 0) has one
 *     place per simple root of f(x0, y), and the degree-1 places are the roots
 *     in GF(q) (fq_nmod_poly_roots);
 *   - every other fibre -- the finitely many roots of lc * disc, and x0 = oo
 *     (the fibre over 0 of x^dx f(1/x, y)) -- goes through Duval's rational
 *     Puiseux expansions over GF(q) (ac_branches_at_point with an
 *     AC_NF_KIND_FQ field): at each root y0 in GF(q) of f(x0, y), and at y = oo
 *     when deg_y f(x0, y) < deg_y f.  A rational branch class whose expansion
 *     needs no extension of GF(q) is exactly one place of degree 1; a class
 *     that extends the field is a place of higher degree (not counted).
 * p > deg_y f keeps every ramification tame, where Duval's algorithm holds as
 * in characteristic 0.  The curve should be absolutely irreducible mod p (the
 * caller's good-prime test); otherwise the counts are those of the
 * normalisation of a reducible curve.
 */
#include "ac_internal.h"
#include "ac_local.h"
#include "alg_curves.h"

#include "sym_names.h"
#ifdef USE_FLINT

#include <stdlib.h>
#include <string.h>

#include <flint/nmod_poly.h>
#include <flint/fq_nmod.h>
#include <flint/fq_nmod_poly.h>
#include <flint/fq_nmod_poly_factor.h>
#include <flint/fq_zech.h>
#include <flint/fq_zech_poly.h>
#include <flint/ulong_extras.h>

#include "eval.h"
#include "core.h"
#include "checked_alloc.h"   /* mth_x*alloc: internal buffers never NULL */

typedef struct { slong n; slong kdeg; } ZCount;

static int zc_branch(void* ud, const AcBranchData* b) {
    ZCount* Z = ud;
    if (b->F->deg == Z->kdeg) Z->n++;
    return 1;
}

/* The element of GF(q) (q = p^k) with base-p digits of i. */
static void fq_from_index(gr_ptr a, ulong i, AcNF* K) {
    nmod_poly_struct* e = (nmod_poly_struct*)a;
    nmod_poly_zero(e);
    for (slong t = 0; i > 0; t++, i /= K->p) nmod_poly_set_coeff_ui(e, t, i % K->p);
}

/* Degree-1 places over x0 at a non-ordinary fibre of f (x0 in K). */
static int bad_fibre_count(const ac_bpoly_t f, AcNF* K, gr_srcptr x0, slong* out) {
    gr_ctx_struct* R = K->K;
    slong n = f->len - 1;
    int st = GR_SUCCESS;
    gr_poly_t c, fa;
    gr_poly_init(c, R);
    gr_poly_init(fa, R);
    gr_ptr v = ac_nf_elem_new(K);
    for (slong j = 0; j <= n; j++) {
        st |= gr_poly_set_fmpz_poly(c, f->c + j, R);
        st |= gr_poly_evaluate(v, c, x0, R);
        st |= gr_poly_set_coeff_scalar(fa, j, v, R);
    }
    int ok = st == GR_SUCCESS;
    ZCount Z = {0, K->deg};
    if (ok && fa->length >= 2) {
        /* the distinct roots y0 in GF(q) */
        fq_nmod_poly_t P;
        fq_nmod_poly_init(P, K->fq);
        for (slong j = 0; j < fa->length; j++)
            fq_nmod_poly_set_coeff(P, j, (const fq_nmod_struct*)mth_gr_poly_coeff_srcptr(fa, j, R), K->fq);
        fq_nmod_poly_factor_t rt;
        fq_nmod_poly_factor_init(rt, K->fq);
        fq_nmod_poly_roots(rt, P, 0, K->fq);
        gr_ptr y0 = ac_nf_elem_new(K);
        for (slong i = 0; ok && i < rt->num; i++) {
            /* rt->poly + i = y - y0, monic */
            fq_nmod_poly_get_coeff((fq_nmod_struct*)y0, rt->poly + i, 0, K->fq);
            fq_nmod_neg((fq_nmod_struct*)y0, (fq_nmod_struct*)y0, K->fq);
            ok = ac_branches_at_point(f, K, x0, y0, NULL, 0, 2, 0, zc_branch, &Z);
        }
        ac_nf_elem_free(y0, K);
        fq_nmod_poly_factor_clear(rt, K->fq);
        fq_nmod_poly_clear(P, K->fq);
    }
    /* y = infinity over x0 */
    if (ok && fa->length - 1 < n) {
        gr_ptr zero = ac_nf_elem_new(K);
        ok = gr_zero(zero, R) == GR_SUCCESS &&
             ac_branches_at_point(f, K, x0, zero, NULL, 0, 2, 1, zc_branch, &Z);
        ac_nf_elem_free(zero, K);
    }
    ac_nf_elem_free(v, K);
    gr_poly_clear(c, R);
    gr_poly_clear(fa, R);
    *out = Z.n;
    return ok;
}

/* x^dx f(1/x, y): the chart of x = oo (its fibre over x = 0). */
static void reverse_x(ac_bpoly_t R, const ac_bpoly_t f) {
    slong dx = ac_bpoly_deg_x(f);
    ac_bpoly_set(R, f);
    for (slong j = 0; j < f->len; j++) {
        fmpz_poly_t t;
        fmpz_poly_init(t);
        fmpz_poly_set(t, f->c + j);
        fmpz_poly_reverse(R->c + j, t, dx + 1);
        fmpz_poly_clear(t);
    }
}

/* The reference enumeration (Method -> "Enumerate"): every x0 in GF(p^k)
 * for every k, the roots of every ordinary fibre found one by one.  Kept as
 * the independent check of ac_place_counts below (tests/test_alg_curves_modp.c). */
int ac_place_counts_enum(const ac_bpoly_t f, ulong p, slong rmax, slong* N) {
    slong n = f->len - 1;
    fmpz_poly_t discz;
    fmpz_poly_init(discz);
    int ok = ac_bpoly_disc_y(discz, f);
    nmod_poly_t bad, lc;
    nmod_poly_init(bad, p);
    nmod_poly_init(lc, p);
    if (ok) {
        fmpz_poly_get_nmod_poly(bad, discz);
        fmpz_poly_get_nmod_poly(lc, f->c + n);
        nmod_poly_mul(bad, bad, lc);
        if (nmod_poly_is_zero(bad)) ok = 0;   /* not squarefree mod p */
    }
    fmpz_poly_clear(discz);
    ac_bpoly_t finv;
    ac_bpoly_init(finv);
    reverse_x(finv, f);
    for (slong k = 1; ok && k <= rmax; k++) {
        AcNF* K;
        {
            fq_nmod_ctx_t tmp;
            mth_fq_nmod_ctx_init_ui(tmp, p, k, "t");
            K = ac_nf_new_fq(p, fq_nmod_ctx_modulus(tmp));
            fq_nmod_ctx_clear(tmp);
        }
        gr_ctx_struct* R = K->K;
        ulong q = n_pow(p, (ulong)k);
        slong count = 0;
        gr_ptr x0 = ac_nf_elem_new(K), v = ac_nf_elem_new(K);
        gr_poly_t c;
        gr_poly_init(c, R);
        fq_nmod_poly_t P;
        fq_nmod_poly_init(P, K->fq);
        fq_nmod_poly_factor_t rt;
        fq_nmod_poly_factor_init(rt, K->fq);
        for (ulong i = 0; ok && i < q; i++) {
            if ((i & 255) == 255 && tc_deadline_passed()) { tc_note_deadline(); ok = 0; break; }
            fq_from_index(x0, i, K);
            /* ordinary? lc * disc at x0 */
            int st = GR_SUCCESS;
            {
                gr_poly_t bq;
                gr_poly_init(bq, R);
                for (slong t = 0; t <= nmod_poly_degree(bad); t++)
                    st |= gr_poly_set_coeff_ui(bq, t, nmod_poly_get_coeff_ui(bad, t), R);
                st |= gr_poly_evaluate(v, bq, x0, R);
                gr_poly_clear(bq, R);
            }
            if (st != GR_SUCCESS) { ok = 0; break; }
            if (gr_is_zero(v, R) == T_TRUE) {
                slong m;
                ok = bad_fibre_count(f, K, x0, &m);
                count += m;
                continue;
            }
            fq_nmod_poly_zero(P, K->fq);
            for (slong j = 0; j <= n; j++) {
                st |= gr_poly_set_fmpz_poly(c, f->c + j, R);
                st |= gr_poly_evaluate(v, c, x0, R);
                fq_nmod_poly_set_coeff(P, j, (const fq_nmod_struct*)v, K->fq);
            }
            if (st != GR_SUCCESS) { ok = 0; break; }
            fq_nmod_poly_roots(rt, P, 0, K->fq);
            count += rt->num;
            /* reset the root list for the next fibre */
            fq_nmod_poly_factor_clear(rt, K->fq);
            fq_nmod_poly_factor_init(rt, K->fq);
        }
        /* x = infinity */
        if (ok) {
            slong m;
            ok = gr_zero(x0, R) == GR_SUCCESS && bad_fibre_count(finv, K, x0, &m);
            count += m;
        }
        fq_nmod_poly_factor_clear(rt, K->fq);
        fq_nmod_poly_clear(P, K->fq);
        gr_poly_clear(c, R);
        ac_nf_elem_free(x0, K);
        ac_nf_elem_free(v, K);
        ac_nf_free(K);
        N[k - 1] = count;
    }
    ac_bpoly_clear(finv);
    nmod_poly_clear(bad);
    nmod_poly_clear(lc);
    return ok;
}

/* ------------------------------------------------------------------ */
/*  Place counts by closed points                                      */
/* ------------------------------------------------------------------ */

/* The base-p digits of an element of GF(p^e) (the inverse of fq_set_index). */
static ulong fq_get_index(const fq_nmod_t a, ulong p) {
    ulong i = 0;
    for (slong t = nmod_poly_degree(a); t >= 0; t--) i = i * p + nmod_poly_get_coeff_ui(a, t);
    return i;
}

static void fq_set_index(fq_nmod_t a, ulong i, ulong p) {
    nmod_poly_zero(a);
    for (slong t = 0; i > 0; t++, i /= p) nmod_poly_set_coeff_ui(a, t, i % p);
}

/* r = c(x0), c over GF(p), x0 in GF(p^e) (Horner). */
static void fq_eval_nmod_poly(fq_nmod_t r, const nmod_poly_t c, const fq_nmod_t x0,
                              fq_nmod_t tmp, const fq_nmod_ctx_t ctx) {
    fq_nmod_zero(r, ctx);
    for (slong t = nmod_poly_degree(c); t >= 0; t--) {
        fq_nmod_mul(r, r, x0, ctx);
        fq_nmod_set_ui(tmp, nmod_poly_get_coeff_ui(c, t), ctx);
        fq_nmod_add(r, r, tmp, ctx);
    }
}

/* The distinct-degree pattern of the monic squarefree P over GF(Q), up to
 * degree J: cnt[j] += the number of irreducible factors of degree j, j <= J.
 * P is consumed.  The standard distinct-degree factorisation (after the
 * factors of degree < j are removed, gcd(P, y^(Q^j) - y) is the product of
 * those of degree j), cut off at J; once deg P < 2j what is left is one
 * irreducible factor. */
/* The p-power table of P over fq_nmod (as zech_frob_table below): pw[i] =
 * A^i mod P, A = y^p mod P, for i < d = deg P >= 2.  Built with the
 * template-based mulmod (fq_nmod_poly_powmod goes through the generic gr_poly
 * layer, most of the former cost). */
static void nm_frob_table(fq_nmod_poly_struct* pw, const fq_nmod_poly_t P, slong d,
                          const fq_nmod_ctx_t ctx) {
    ulong p = mth_fq_nmod_ctx_prime(ctx);
    fq_nmod_poly_struct* A = pw + 1;
    fq_nmod_poly_one(pw + 0, ctx);
    fq_nmod_poly_gen(A, ctx);
    for (slong i = FLINT_BIT_COUNT(p) - 2; i >= 0; i--) {
        fq_nmod_poly_mulmod(A, A, A, P, ctx);
        if ((p >> i) & 1) {
            fq_nmod_poly_shift_left(A, A, 1, ctx);
            fq_nmod_poly_rem(A, A, P, ctx);
        }
    }
    for (slong i = 2; i < d; i++) fq_nmod_poly_mulmod(pw + i, pw + i - 1, A, P, ctx);
}

/* out = u^p mod P = Sum sigma(u_i) A^i (out must not alias u) */
static void nm_frob_apply(fq_nmod_poly_t out, const fq_nmod_poly_t u, const fq_nmod_poly_struct* pw,
                          fq_nmod_t c, const fq_nmod_ctx_t ctx) {
    fq_nmod_poly_zero(out, ctx);
    for (slong i = 0; i < u->length; i++) {
        fq_nmod_poly_get_coeff(c, u, i, ctx);
        if (fq_nmod_is_zero(c, ctx)) continue;
        fq_nmod_frobenius(c, c, 1, ctx);
        fq_nmod_poly_scalar_addmul_fq_nmod(out, pw + i, c, ctx);
    }
}

static void ddf_counts(fq_nmod_poly_t P, slong J, const fmpz_t Q, slong* cnt,
                       const fq_nmod_ctx_t ctx) {
    fq_nmod_poly_t h, g, y, r;
    fq_nmod_poly_init(h, ctx); fq_nmod_poly_init(g, ctx);
    fq_nmod_poly_init(y, ctx); fq_nmod_poly_init(r, ctx);
    fq_nmod_poly_gen(y, ctx);
    fq_nmod_poly_set(h, y, ctx);
    (void)Q;   /* Q = p^e: the powering goes through the p-power map below */
    for (slong j = 1; j <= J; j++) {
        slong d = fq_nmod_poly_degree(P, ctx);
        if (d <= 0) break;
        if (d < 2 * j) { if (d <= J) cnt[d]++; break; }
        /* h = y^(Q^j) mod P: h^Q by the p-power map e times (Q = p^e) */
        {
            slong e = fq_nmod_ctx_degree(ctx);
            fq_nmod_poly_struct* pw = flint_malloc((size_t)d * sizeof(fq_nmod_poly_struct));
            for (slong i = 0; i < d; i++) fq_nmod_poly_init(pw + i, ctx);
            fq_nmod_t c;
            fq_nmod_init(c, ctx);
            nm_frob_table(pw, P, d, ctx);
            for (slong i = 0; i < e; i++) {
                nm_frob_apply(r, h, pw, c, ctx);
                fq_nmod_poly_swap(h, r, ctx);
            }
            fq_nmod_clear(c, ctx);
            for (slong i = 0; i < d; i++) fq_nmod_poly_clear(pw + i, ctx);
            flint_free(pw);
        }
        fq_nmod_poly_sub(g, h, y, ctx);
        fq_nmod_poly_gcd(g, g, P, ctx);
        slong dg = fq_nmod_poly_degree(g, ctx);
        if (dg > 0) {
            cnt[j] += dg / j;
            fq_nmod_poly_divrem(P, r, P, g, ctx);
            /* P_new | P_old, so h stays y^(Q^j) modulo P_new */
            if (fq_nmod_poly_degree(P, ctx) > 0) fq_nmod_poly_rem(h, h, P, ctx);
        }
    }
    fq_nmod_poly_clear(h, ctx); fq_nmod_poly_clear(g, ctx);
    fq_nmod_poly_clear(y, ctx); fq_nmod_poly_clear(r, ctx);
}

/* Small-degree arithmetic modulo a monic P of degree d over a Zech field, on
 * plain coefficient arrays: the fibre polynomials have the curve's degree in
 * y (a handful of coefficients), where the generic gr_poly layer under
 * fq_zech_poly_powmod spends most of its time in dispatch and allocation.
 * t is scratch of length 2d - 1. */
static void zech_reduce(fq_zech_struct* t, slong len, const fq_zech_struct* P, slong d,
                        const fq_zech_ctx_t ctx) {
    fq_zech_t c;
    for (slong k = len - 1; k >= d; k--) {
        if (fq_zech_is_zero(t + k, ctx)) continue;
        for (slong j = 0; j < d; j++) {
            fq_zech_mul(c, t + k, P + j, ctx);
            fq_zech_sub(t + k - d + j, t + k - d + j, c, ctx);
        }
        fq_zech_zero(t + k, ctx);
    }
}

/* r = a b mod P (a, b, r of length d; r may alias a or b) */
static void zech_mulmod(fq_zech_struct* r, const fq_zech_struct* a, const fq_zech_struct* b,
                        const fq_zech_struct* P, slong d, fq_zech_struct* t, const fq_zech_ctx_t ctx) {
    fq_zech_t c;
    for (slong k = 0; k < 2 * d - 1; k++) fq_zech_zero(t + k, ctx);
    for (slong i = 0; i < d; i++) {
        if (fq_zech_is_zero(a + i, ctx)) continue;
        for (slong j = 0; j < d; j++) {
            if (fq_zech_is_zero(b + j, ctx)) continue;
            fq_zech_mul(c, a + i, b + j, ctx);
            fq_zech_add(t + i + j, t + i + j, c, ctx);
        }
    }
    zech_reduce(t, 2 * d - 1, P, d, ctx);
    for (slong k = 0; k < d; k++) r[k] = t[k];
}

/* h = b^Q mod P by left-to-right square-and-multiply; b = y (b == NULL) is
 * multiplied in by a shift.  h, b of length d. */
static void zech_powmod(fq_zech_struct* h, const fq_zech_struct* b, const fmpz_t Q,
                        const fq_zech_struct* P, slong d, fq_zech_struct* t,
                        fq_zech_struct* base, const fq_zech_ctx_t ctx) {
    /* base = b (or y mod P) */
    for (slong k = 0; k < d; k++) {
        if (b) base[k] = b[k];
        else if (k == 1) fq_zech_one(base + k, ctx);
        else fq_zech_zero(base + k, ctx);
    }
    if (!b && d == 1) {                    /* y mod (y + P_0) = -P_0 */
        fq_zech_neg(base + 0, P + 0, ctx);
        b = base;
    }
    for (slong k = 0; k < d; k++) h[k] = base[k];
    for (slong i = fmpz_bits(Q) - 2; i >= 0; i--) {
        zech_mulmod(h, h, h, P, d, t, ctx);
        if (fmpz_tstbit(Q, i)) {
            if (b) zech_mulmod(h, h, base, P, d, t, ctx);
            else {
                /* h y: shift up, reduce the top coefficient */
                for (slong k = 0; k < d; k++) t[k + 1] = h[k];
                fq_zech_zero(t + 0, ctx);
                zech_reduce(t, d + 1, P, d, ctx);
                for (slong k = 0; k < d; k++) h[k] = t[k];
            }
        }
    }
}

/* The p-power map u -> u^p on GF(q)[y]/(P) (q = p^e, P over GF(q)) is
 * semilinear over Frobenius: (Sum u_i y^i)^p = Sum sigma(u_i) A^i with
 * A = y^p mod P and sigma(c) = c^p.  pw (d x d, row i = A^i mod P) is built
 * once per P from one powering by p; then each p-power costs d^2 products and
 * no reduction, and y^Q = the map applied e times -- against log2 Q modular
 * squarings for the direct powering (3x on q = p^4).  t: 2d - 1 scratch,
 * base: d scratch. */
static void zech_frob_table(fq_zech_struct* pw, const fq_zech_struct* P, slong d,
                            fq_zech_struct* t, fq_zech_struct* base, const fq_zech_ctx_t ctx) {
    fmpz_t pz;
    fmpz_init_set_ui(pz, ctx->p);
    for (slong k = 0; k < d; k++) {
        if (k == 0) fq_zech_one(pw + k, ctx); else fq_zech_zero(pw + k, ctx);
    }
    if (d > 1) zech_powmod(pw + d, NULL, pz, P, d, t, base, ctx);
    for (slong i = 2; i < d; i++) zech_mulmod(pw + i * d, pw + (i - 1) * d, pw + d, P, d, t, ctx);
    fmpz_clear(pz);
}

/* out = u^p mod P from the table (out must not alias u) */
static void zech_frob_apply(fq_zech_struct* out, const fq_zech_struct* u, const fq_zech_struct* pw,
                            slong d, const fq_zech_ctx_t ctx) {
    fq_zech_t sc, c;
    for (slong k = 0; k < d; k++) fq_zech_zero(out + k, ctx);
    for (slong i = 0; i < d; i++) {
        if (fq_zech_is_zero(u + i, ctx)) continue;
        fq_zech_frobenius(sc, u + i, 1, ctx);
        for (slong k = 0; k < d; k++) {
            if (fq_zech_is_zero(pw + i * d + k, ctx)) continue;
            fq_zech_mul(c, sc, pw + i * d + k, ctx);
            fq_zech_add(out + k, out + k, c, ctx);
        }
    }
}

/* ddf_counts over a Zech-logarithm field (fq_zech: GF(Q) with the elements
 * stored as discrete logarithms, so a product is an addition and a sum a
 * table lookup -- 10-40x the speed of fq_nmod's packed polynomials on the
 * small extensions the place counts run over). */
static void ddf_counts_zech(fq_zech_poly_t P, slong J, const fmpz_t Q, slong* cnt,
                            const fq_zech_ctx_t ctx) {
    fq_zech_poly_t h, g, y, r;
    fq_zech_poly_init(h, ctx); fq_zech_poly_init(g, ctx);
    fq_zech_poly_init(y, ctx); fq_zech_poly_init(r, ctx);
    fq_zech_poly_gen(y, ctx);
    fq_zech_poly_set(h, y, ctx);
    (void)Q;   /* Q = p^e: the powering goes through the p-power map below */
    for (slong j = 1; j <= J; j++) {
        slong d = fq_zech_poly_degree(P, ctx);
        if (d <= 0) break;
        if (d < 2 * j) { if (d <= J) cnt[d]++; break; }
        /* h = h^Q mod P, Q = p^e: the p-power map e times on coefficient
         * arrays (y^Q at j = 1) */
        {
            slong e = fq_zech_ctx_degree(ctx);
            fq_zech_struct* hb = flint_malloc((size_t)(d * d + 6 * d) * sizeof(fq_zech_struct));
            fq_zech_struct *hc = hb, *hn = hb + d, *t = hb + 2 * d, *base = hb + 4 * d,
                           *pw = hb + 6 * d;   /* t: 2d - 1 (of 2d), base: d, pw: d x d */
            for (slong k = 0; k < d; k++) {
                if (k < h->length) hc[k] = h->coeffs[k]; else fq_zech_zero(hc + k, ctx);
            }
            zech_frob_table(pw, P->coeffs, d, t, base, ctx);
            for (slong i = 0; i < e; i++) {
                zech_frob_apply(hn, hc, pw, d, ctx);
                for (slong k = 0; k < d; k++) hc[k] = hn[k];
            }
            fq_zech_poly_zero(h, ctx);
            for (slong k = 0; k < d; k++) fq_zech_poly_set_coeff(h, k, hc + k, ctx);
            flint_free(hb);
        }
        fq_zech_poly_sub(g, h, y, ctx);
        fq_zech_poly_gcd(g, g, P, ctx);
        slong dg = fq_zech_poly_degree(g, ctx);
        if (dg > 0) {
            cnt[j] += dg / j;
            fq_zech_poly_divrem(P, r, P, g, ctx);
            if (fq_zech_poly_degree(P, ctx) > 0) fq_zech_poly_rem(h, h, P, ctx);
        }
    }
    fq_zech_poly_clear(h, ctx); fq_zech_poly_clear(g, ctx);
    fq_zech_poly_clear(y, ctx); fq_zech_poly_clear(r, ctx);
}

/* r = c(x0) over a Zech field, c given by its coefficients cz[0..len-1]. */
static void zech_eval(fq_zech_t r, const fq_zech_struct* cz, slong len, const fq_zech_t x0,
                      const fq_zech_ctx_t ctx) {
    fq_zech_zero(r, ctx);
    for (slong t = len - 1; t >= 0; t--) {
        fq_zech_mul(r, r, x0, ctx);
        fq_zech_add(r, r, cz + t, ctx);
    }
}

/* Zech tables cost 2 words per field element (zech_log_table, eval_table):
 * used up to this order (256 MB; 61^4 at genus 4 peaked at 354 MB RSS), the
 * fq_nmod route above it. */
#define AC_ZECH_MAX_ORDER (UWORD(1) << 24)

/* The ordinary-fibre part of ac_place_counts over the closed points of
 * degree e (q = p^e <= AC_ZECH_MAX_ORDER): A[e j] += the places of degree e j,
 * j <= rmax/e.  The field is GF(p)[t]/(a primitive polynomial), an element
 * x0 != 0 is g^l, and Frobenius is l -> p l mod (q - 1): x0 has degree exactly
 * e and is the least of its orbit iff l p^s mod (q - 1) > l for 0 < s < e.
 * 0 on a timeout. */
static int ordinary_counts_zech(const nmod_poly_struct* cf, slong n, const nmod_poly_t bad,
                                ulong p, slong e, slong rmax, slong* A, slong* cnt) {
    fq_zech_ctx_t ctx;
    mth_fq_zech_ctx_init_ui(ctx, p, e, "t");
    ulong q = n_pow(p, (ulong)e), qm1 = q - 1;
    slong J = rmax / e, ok = 1;
    fmpz_t Q;
    fmpz_init_set_ui(Q, q);
    /* the coefficient polynomials (and lc * disc) over the field, once */
    slong nb = nmod_poly_length(bad);
    fq_zech_struct* bz = flint_malloc((size_t)FLINT_MAX(nb, 1) * sizeof(fq_zech_struct));
    for (slong t = 0; t < nb; t++) fq_zech_set_ui(bz + t, nmod_poly_get_coeff_ui(bad, t), ctx);
    fq_zech_struct** cz = flint_malloc((size_t)(n + 1) * sizeof(fq_zech_struct*));
    for (slong j = 0; j <= n; j++) {
        slong len = nmod_poly_length(cf + j);
        cz[j] = flint_malloc((size_t)FLINT_MAX(len, 1) * sizeof(fq_zech_struct));
        for (slong t = 0; t < len; t++) fq_zech_set_ui(cz[j] + t, nmod_poly_get_coeff_ui(cf + j, t), ctx);
    }
    fq_zech_t x0, v;
    fq_zech_init(x0, ctx); fq_zech_init(v, ctx);
    fq_zech_poly_t P;
    fq_zech_poly_init(P, ctx);
    /* l = qm1 stands for x0 = 0 (degree 1: e = 1 only) */
    for (ulong l = 0; l <= qm1; l++) {
        if ((l & 255) == 255 && tc_deadline_passed()) { tc_note_deadline(); ok = 0; break; }
        if (l == qm1) {
            if (e > 1) continue;
            fq_zech_zero(x0, ctx);
        } else {
            if (e > 1) {
                int keep = 1;
                ulong c = l;
                for (slong s = 1; s < e && keep; s++) {
                    c = (c * p) % qm1;             /* < 2^48: q <= 2^24 */
                    if (c <= l) keep = 0;
                }
                if (!keep) continue;
            }
            x0->value = l;
        }
        zech_eval(v, bz, nb, x0, ctx);
        if (fq_zech_is_zero(v, ctx)) continue;            /* a bad fibre */
        fq_zech_poly_zero(P, ctx);
        for (slong j = 0; j <= n; j++) {
            zech_eval(v, cz[j], nmod_poly_length(cf + j), x0, ctx);
            fq_zech_poly_set_coeff(P, j, v, ctx);
        }
        fq_zech_poly_make_monic(P, P, ctx);
        for (slong j = 0; j <= J; j++) cnt[j] = 0;
        ddf_counts_zech(P, J, Q, cnt, ctx);
        for (slong j = 1; j <= J; j++) A[e * j] += cnt[j];
    }
    fq_zech_poly_clear(P, ctx);
    fq_zech_clear(x0, ctx); fq_zech_clear(v, ctx);
    for (slong j = 0; j <= n; j++) flint_free(cz[j]);
    flint_free(cz);
    flint_free(bz);
    fmpz_clear(Q);
    fq_zech_ctx_clear(ctx);
    return (int)ok;
}

/* N[k-1], k = 1..rmax, as ac_place_counts_enum, by closed points.
 *
 * ORDINARY FIBRES.  A closed point of P^1 of degree e over GF(p) is a
 * Frobenius orbit of e elements x0 of GF(p^e) of degree exactly e; take the
 * one of least index.  Over it (x0 ordinary: lc * disc (x0) != 0) the places
 * are the irreducible factors of f(x0, y) over GF(p^e), a factor of degree j
 * giving a place of degree e j over GF(p).  So one distinct-degree
 * factorisation per orbit (cut off at degree rmax/e) gives A_d, the number of
 * places of degree d <= rmax over the ordinary fibres; a place of degree d
 * splits into d places of degree 1 over GF(p^k) when d | k and has none
 * otherwise, so N_k(ordinary) = Sum_{d | k} d A_d.  The enumeration visits
 * p^k fibres for every k and finds their roots one by one; this visits p^e/e
 * fibres per degree e, each factorised once for every k at the same time, and
 * at the top degree e = rmax only gcd(f, y^Q - y) is needed.
 *
 * OTHER FIBRES.  The roots of lc * disc in GF(p^k) and x = oo are counted per
 * k by the Puiseux branches, as in the enumeration (bad_fibre_count). */
static int place_counts_closed(const ac_bpoly_t f, ulong p, slong rmax, slong* N, int zech) {
    slong n = f->len - 1;
    fmpz_poly_t discz;
    fmpz_poly_init(discz);
    int ok = ac_bpoly_disc_y(discz, f);
    nmod_poly_t bad, lc;
    nmod_poly_init(bad, p);
    nmod_poly_init(lc, p);
    if (ok) {
        fmpz_poly_get_nmod_poly(bad, discz);
        fmpz_poly_get_nmod_poly(lc, f->c + n);
        nmod_poly_mul(bad, bad, lc);
        if (nmod_poly_is_zero(bad)) ok = 0;   /* not squarefree mod p */
    }
    fmpz_poly_clear(discz);
    /* the coefficients of f in y, reduced mod p */
    nmod_poly_struct* cf = flint_malloc((size_t)(n + 1) * sizeof(nmod_poly_struct));
    for (slong j = 0; j <= n; j++) {
        nmod_poly_init(cf + j, p);
        fmpz_poly_get_nmod_poly(cf + j, f->c + j);
    }
    slong* A = flint_calloc((size_t)(rmax + 1), sizeof(slong));
    slong* cnt = flint_calloc((size_t)(rmax + 1), sizeof(slong));

    /* ordinary places of degree <= rmax, by closed points of degree e */
    for (slong e = 1; ok && e <= rmax; e++) {
        if (zech && n_pow(p, (ulong)e) <= AC_ZECH_MAX_ORDER) {
            ok = ordinary_counts_zech(cf, n, bad, p, e, rmax, A, cnt);
            continue;
        }
        fq_nmod_ctx_t ctx;
        mth_fq_nmod_ctx_init_ui(ctx, p, e, "t");
        ulong q = n_pow(p, (ulong)e);
        slong J = rmax / e;
        fmpz_t Q;
        fmpz_init_set_ui(Q, q);
        fq_nmod_t x0, cj, v, tmp;
        fq_nmod_init(x0, ctx); fq_nmod_init(cj, ctx); fq_nmod_init(v, ctx); fq_nmod_init(tmp, ctx);
        fq_nmod_poly_t P;
        fq_nmod_poly_init(P, ctx);
        for (ulong i = 0; i < q; i++) {
            if ((i & 255) == 255 && tc_deadline_passed()) { tc_note_deadline(); ok = 0; break; }
            fq_set_index(x0, i, p);
            if (e > 1) {
                /* degree exactly e, least index in its Frobenius orbit */
                int keep = 1;
                fq_nmod_set(cj, x0, ctx);
                for (slong s = 1; s < e && keep; s++) {
                    fq_nmod_frobenius(cj, cj, 1, ctx);
                    if (fq_nmod_equal(cj, x0, ctx) || fq_get_index(cj, p) < i) keep = 0;
                }
                if (!keep) continue;
            }
            fq_eval_nmod_poly(v, bad, x0, tmp, ctx);
            if (fq_nmod_is_zero(v, ctx)) continue;       /* a bad fibre: below */
            fq_nmod_poly_zero(P, ctx);
            for (slong j = 0; j <= n; j++) {
                fq_eval_nmod_poly(v, cf + j, x0, tmp, ctx);
                fq_nmod_poly_set_coeff(P, j, v, ctx);
            }
            fq_nmod_poly_make_monic(P, P, ctx);
            for (slong j = 0; j <= J; j++) cnt[j] = 0;
            ddf_counts(P, J, Q, cnt, ctx);
            for (slong j = 1; j <= J; j++) A[e * j] += cnt[j];
        }
        fq_nmod_poly_clear(P, ctx);
        fq_nmod_clear(x0, ctx); fq_nmod_clear(cj, ctx); fq_nmod_clear(v, ctx); fq_nmod_clear(tmp, ctx);
        fmpz_clear(Q);
        fq_nmod_ctx_clear(ctx);
    }

    /* the bad fibres and x = infinity, per k */
    ac_bpoly_t finv;
    ac_bpoly_init(finv);
    reverse_x(finv, f);
    for (slong k = 1; ok && k <= rmax; k++) {
        AcNF* K;
        {
            fq_nmod_ctx_t tmpc;
            mth_fq_nmod_ctx_init_ui(tmpc, p, k, "t");
            K = ac_nf_new_fq(p, fq_nmod_ctx_modulus(tmpc));
            fq_nmod_ctx_clear(tmpc);
        }
        slong count = 0, m = 0;
        for (slong d = 1; d <= k; d++)
            if (k % d == 0) count += d * A[d];
        if (nmod_poly_degree(bad) >= 1) {
            fq_nmod_poly_t B;
            fq_nmod_poly_init(B, K->fq);
            fq_nmod_t c0;
            fq_nmod_init(c0, K->fq);
            for (slong t = 0; t <= nmod_poly_degree(bad); t++) {
                fq_nmod_set_ui(c0, nmod_poly_get_coeff_ui(bad, t), K->fq);
                fq_nmod_poly_set_coeff(B, t, c0, K->fq);
            }
            fq_nmod_poly_factor_t rt;
            fq_nmod_poly_factor_init(rt, K->fq);
            fq_nmod_poly_roots(rt, B, 0, K->fq);
            gr_ptr x0 = ac_nf_elem_new(K);
            for (slong i = 0; ok && i < rt->num; i++) {
                /* rt->poly + i = x - x0, monic */
                fq_nmod_poly_get_coeff((fq_nmod_struct*)x0, rt->poly + i, 0, K->fq);
                fq_nmod_neg((fq_nmod_struct*)x0, (fq_nmod_struct*)x0, K->fq);
                ok = bad_fibre_count(f, K, x0, &m);
                count += m;
            }
            ac_nf_elem_free(x0, K);
            fq_nmod_poly_factor_clear(rt, K->fq);
            fq_nmod_clear(c0, K->fq);
            fq_nmod_poly_clear(B, K->fq);
        }
        if (ok) {
            gr_ptr z0 = ac_nf_elem_new(K);
            ok = gr_zero(z0, K->K) == GR_SUCCESS && bad_fibre_count(finv, K, z0, &m);
            count += m;
            ac_nf_elem_free(z0, K);
        }
        ac_nf_free(K);
        N[k - 1] = count;
    }
    ac_bpoly_clear(finv);
    for (slong j = 0; j <= n; j++) nmod_poly_clear(cf + j);
    flint_free(cf);
    flint_free(A);
    flint_free(cnt);
    nmod_poly_clear(bad);
    nmod_poly_clear(lc);
    return ok;
}

int ac_place_counts(const ac_bpoly_t f, ulong p, slong rmax, slong* N) {
    return place_counts_closed(f, p, rmax, N, 1);
}

/* c["PlaceCounts", r, Modulus -> p] */
/* mode: 0 the default (closed points, Zech fields when small), 1 the
 * reference enumeration, 2 closed points over fq_nmod only (tests) */
static Expr* place_counts_prop(AcCurve* c, Expr* const* r, size_t n, int mode) {
    const char* H = ac_call_head(SYM_AlgebraicCurve);
    /* the count r is bounded by the work bound p^r <= 4*10^7 below; the
     * former cap r <= 12 kept genus >= 13 curves out of Trager's general
     * torsion even at p = 3 (3^13 ~ 1.6*10^6) */
    if (n != 2 || r[0]->type != EXPR_INTEGER || r[0]->data.integer < 1 || r[0]->data.integer > 40 ||
        !(ac_is_head(r[1], SYM_Rule) && r[1]->data.function.arg_count == 2 &&
          r[1]->data.function.args[0]->type == EXPR_SYMBOL &&
          r[1]->data.function.args[0]->data.symbol.name == SYM_Modulus &&
          r[1]->data.function.args[1]->type == EXPR_INTEGER)) {
        ac_msg(H, "pcnt", "%s", "PlaceCounts takes a count 1 <= r <= 40 and Modulus -> p.");
        return NULL;
    }
    slong rmax = (slong)r[0]->data.integer;
    int64_t pp = r[1]->data.function.args[1]->data.integer;
    slong deg = c->f->len - 1;
    if (pp < 2 || pp >= ((int64_t)1 << 31) || !n_is_prime((ulong)pp) || pp <= deg) {
        ac_msg(H, "modp", "The modulus %lld must be a prime exceeding the degree %ld in %s.",
               (long long)pp, (long)deg, c->y->data.symbol.name);
        return NULL;
    }
    /* q^rmax fibres: keep it bounded */
    double work = 1.0;
    for (slong k = 0; k < rmax; k++) work *= (double)pp;
    if (work > 4.0e7) {
        ac_msg(H, "pcnt", "%s", "PlaceCounts: p^r exceeds the enumeration bound 4*10^7.");
        return NULL;
    }
    slong* N = flint_calloc((size_t)rmax, sizeof(slong));
    int ok = mode == 1 ? ac_place_counts_enum(c->f, (ulong)pp, rmax, N)
                       : place_counts_closed(c->f, (ulong)pp, rmax, N, mode == 0);
    Expr* out = NULL;
    if (ok) {
        Expr** items = mth_xmalloc((size_t)rmax * sizeof(Expr*));
        for (slong k = 0; k < rmax; k++) items[k] = expr_new_integer((int64_t)N[k]);
        out = ac_list(items, (size_t)rmax);
        free(items);
    } else if (!tc_deadline_passed()) {
        ac_msg(H, "modp", "The curve is not squarefree in %s mod %lld, or the place count failed.",
               c->y->data.symbol.name, (long long)pp);
    }
    flint_free(N);
    return out;
}

static Expr* prop_place_counts(AcCurve* c, Expr* const* r, size_t n) {
    return place_counts_prop(c, r, n, 0);
}

/* Method -> "Enumerate": the reference enumeration (ac_place_counts_enum) */
static Expr* prop_place_counts_enum(AcCurve* c, Expr* const* r, size_t n) {
    return place_counts_prop(c, r, n, 1);
}

/* Method -> "ClosedPoints": the closed-point count without Zech tables (the
 * route taken above AC_ZECH_MAX_ORDER), for tests */
static Expr* prop_place_counts_closed(AcCurve* c, Expr* const* r, size_t n) {
    return place_counts_prop(c, r, n, 2);
}

void ac_zeta_register(void) {
    ac_register_property("PlaceCounts", NULL, prop_place_counts, 2, 2, NULL);
    ac_register_method("PlaceCounts", NULL, "Enumerate", prop_place_counts_enum, NULL);
    ac_register_method("PlaceCounts", NULL, "ClosedPoints", prop_place_counts_closed, NULL);
}

#else

void ac_zeta_register(void) {}

#endif /* USE_FLINT */
