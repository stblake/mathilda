/* gb_ratfun.c -- Gröbner bases over Q(params): CoefficientDomain ->
 * RationalFunctions (see gb_ratfun.h for the interface and normal form).
 *
 * Two pieces:
 *  - the arithmetic of polynomials with coefficients in Q(params) (RfPoly:
 *    FLINT fmpz_mpoly_q coefficients, reduced fractions throughout), which
 *    autoreduces a ring basis into the field basis (the fallback route) and
 *    checks the certificate of the modular route;
 *  - the modular route itself: the basis read off specialisations of the
 *    parameters mod word-size primes, interpolated, lifted and certified.
 */

#include "gb_ratfun.h"
#include "groebner.h"
#include "gb_flint.h"
#include "core.h"           /* tc_deadline_passed, tc_note_deadline */

#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#ifdef USE_FLINT
#include <flint/flint.h>
#include <flint/ulong_extras.h>
#include <flint/fmpz.h>
#include <flint/fmpq.h>
#include <flint/fmpz_mpoly.h>
#include <flint/fmpz_mpoly_q.h>
#include <flint/nmod.h>
#include <flint/nmod_poly.h>
#include <flint/nmod_mpoly.h>
#include "gb_f4.h"
#include "gb_f5.h"

/* ------------------------------------------------------------------ *
 *  The same autoreduction with coefficients in Q(params) proper.       *
 *                                                                     *
 *  A field polynomial is a list of (main monomial, coefficient) terms  *
 *  in descending main order, each coefficient a canonical FLINT        *
 *  fmpz_mpoly_q over the parameters, and every generator is kept       *
 *  monic.  The fraction-free pseudo-reduction below multiplies both    *
 *  halves of a polynomial by a parameter polynomial at every step and  *
 *  can only strip INTEGER content, so on a parametric system the       *
 *  coefficients grow without bound (a 5-equation momentum-routing      *
 *  system in 4 unknowns and 4 parameters never finished); here each    *
 *  coefficient is a reduced fraction throughout.  The main order is    *
 *  lex on the main exponents: both orders the RationalFunctions path   *
 *  uses (lex on everything, and the main >> params block order) put    *
 *  the main variables first, lexicographically.                        *
 * ------------------------------------------------------------------ */

typedef struct {
    int* mexp;                 /* n * n_main main exponents              */
    fmpz_mpoly_q_struct* c;    /* n coefficients                         */
    size_t n, cap;
} RfPoly;

static int rf_cmp(const int* a, const int* b, int nm) {     /* lex; > 0: a > b */
    for (int v = 0; v < nm; v++) if (a[v] != b[v]) return a[v] > b[v] ? 1 : -1;
    return 0;
}

/* The monomial order of a field polynomial: Lex (drl = 0) or degree-reverse-
 * lex (drl = 1) on the main exponents; > 0 when a > b. */
static int rf_mcmp(const int* a, const int* b, int nm, int drl) {
    if (!drl) return rf_cmp(a, b, nm);
    int64_t da = 0, db = 0;
    for (int v = 0; v < nm; v++) { da += a[v]; db += b[v]; }
    if (da != db) return da > db ? 1 : -1;
    for (int v = nm - 1; v >= 0; v--) if (a[v] != b[v]) return a[v] < b[v] ? 1 : -1;
    return 0;
}

static void rf_init(RfPoly* p) { p->mexp = NULL; p->c = NULL; p->n = p->cap = 0; }

static void rf_clear(RfPoly* p, const fmpz_mpoly_ctx_t ctx) {
    for (size_t i = 0; i < p->n; i++) fmpz_mpoly_q_clear(p->c + i, ctx);
    free(p->mexp);
    free(p->c);
    rf_init(p);
}

/* Append a term (copies the coefficient). */
static void rf_push(RfPoly* p, const int* e, const fmpz_mpoly_q_t c, int nm,
                    const fmpz_mpoly_ctx_t ctx) {
    if (p->n == p->cap) {
        p->cap = p->cap ? 2 * p->cap : 8;
        p->mexp = (int*)realloc(p->mexp, p->cap * (size_t)(nm ? nm : 1) * sizeof(int));
        p->c = (fmpz_mpoly_q_struct*)realloc(p->c, p->cap * sizeof(fmpz_mpoly_q_struct));
    }
    memcpy(p->mexp + p->n * (size_t)nm, e, (size_t)nm * sizeof(int));
    fmpz_mpoly_q_init(p->c + p->n, ctx);
    fmpz_mpoly_q_set(p->c + p->n, c, ctx);
    p->n++;
}

/* GBPoly (the terms of one main monomial contiguous) -> RfPoly. */
static void rf_from_gbpoly(RfPoly* out, const GBPoly* g, int nm,
                           const fmpz_mpoly_ctx_t ctx) {
    int np = g->n_vars - nm;
    ulong* ex = (ulong*)malloc(sizeof(ulong) * (size_t)(np ? np : 1));
    fmpz_t k;
    fmpz_init(k);
    mpz_t L, t;
    mpz_init(L);
    mpz_init(t);
    fmpz_mpoly_q_t c;
    fmpz_mpoly_q_init(c, ctx);
    rf_init(out);
    size_t i = 0;
    while (i < g->n_terms) {
        const int* lead = gb_exp_at(g, i);
        size_t j = i;
        mpz_set_ui(L, 1);
        while (j < g->n_terms && rf_cmp(gb_exp_at(g, j), lead, nm) == 0) {
            mpz_lcm(L, L, mpq_denref(g->coefs[j]));
            j++;
        }
        fmpz_mpoly_zero(fmpz_mpoly_q_numref(c), ctx);
        for (size_t u = i; u < j; u++) {
            const int* e = gb_exp_at(g, u);
            for (int v = 0; v < np; v++) ex[v] = (ulong)e[nm + v];
            mpz_divexact(t, L, mpq_denref(g->coefs[u]));
            mpz_mul(t, t, mpq_numref(g->coefs[u]));
            fmpz_set_mpz(k, t);
            fmpz_mpoly_push_term_fmpz_ui(fmpz_mpoly_q_numref(c), k, ex, ctx);
        }
        fmpz_mpoly_sort_terms(fmpz_mpoly_q_numref(c), ctx);
        fmpz_mpoly_combine_like_terms(fmpz_mpoly_q_numref(c), ctx);
        fmpz_set_mpz(k, L);
        fmpz_mpoly_set_fmpz(fmpz_mpoly_q_denref(c), k, ctx);
        fmpz_mpoly_q_canonicalise(c, ctx);
        if (!fmpz_mpoly_q_is_zero(c, ctx)) rf_push(out, lead, c, nm, ctx);
        i = j;
    }
    fmpz_mpoly_q_clear(c, ctx);
    mpz_clear(L);
    mpz_clear(t);
    fmpz_clear(k);
    free(ex);
}

static void rf_make_monic(RfPoly* p, const fmpz_mpoly_ctx_t ctx) {
    if (p->n == 0) return;
    fmpz_mpoly_q_t inv;
    fmpz_mpoly_q_init(inv, ctx);
    fmpz_mpoly_q_inv(inv, p->c + 0, ctx);
    for (size_t i = 0; i < p->n; i++) fmpz_mpoly_q_mul(p->c + i, p->c + i, inv, ctx);
    fmpz_mpoly_q_clear(inv, ctx);
}

/* r := r - q x^s g, cancelling r's term at index `at`: r's terms before
 * `at` are larger than anything the product contributes and are kept. */
static void rf_sub_mul(RfPoly* r, size_t at, const fmpz_mpoly_q_t q, const int* s,
                       const RfPoly* g, int nm, int drl, const fmpz_mpoly_ctx_t ctx) {
    RfPoly out;
    rf_init(&out);
    int* e = (int*)malloc(sizeof(int) * (size_t)(nm ? nm : 1));
    fmpz_mpoly_q_t t;
    fmpz_mpoly_q_init(t, ctx);
    for (size_t i = 0; i < at; i++) rf_push(&out, r->mexp + i * (size_t)nm, r->c + i, nm, ctx);
    size_t a = at, b = 0;
    while (a < r->n || b < g->n) {
        int cmp;
        if (b < g->n)
            for (int v = 0; v < nm; v++) e[v] = gb_exp_add(g->mexp[b * (size_t)nm + v], s[v]);
        if (a >= r->n) cmp = -1;
        else if (b >= g->n) cmp = 1;
        else cmp = rf_mcmp(r->mexp + a * (size_t)nm, e, nm, drl);
        if (cmp > 0) {
            rf_push(&out, r->mexp + a * (size_t)nm, r->c + a, nm, ctx);
            a++;
        } else {
            fmpz_mpoly_q_mul(t, q, g->c + b, ctx);
            fmpz_mpoly_q_neg(t, t, ctx);
            if (cmp == 0) { fmpz_mpoly_q_add(t, t, r->c + a, ctx); a++; }
            if (!fmpz_mpoly_q_is_zero(t, ctx)) rf_push(&out, e, t, nm, ctx);
            b++;
        }
    }
    fmpz_mpoly_q_clear(t, ctx);
    free(e);
    rf_clear(r, ctx);
    *r = out;
}

/* Fully reduce `r` modulo the non-empty members of B other than B[skip]
 * (all monic), in place.  True iff a reduction step was taken. */
static bool rf_reduce(RfPoly* r, RfPoly* B, size_t nB, size_t skip, int nm, int drl,
                      const fmpz_mpoly_ctx_t ctx) {
    bool changed = false;
    int* s = (int*)malloc(sizeof(int) * (size_t)(nm ? nm : 1));
    fmpz_mpoly_q_t q;
    fmpz_mpoly_q_init(q, ctx);
    size_t i = 0, steps = 0;
    while (i < r->n) {
        /* past the deadline the partial remainder is returned: every caller
         * polls on return and discards it */
        if ((++steps & 31) == 0 && tc_deadline_passed()) break;
        const int* m = r->mexp + i * (size_t)nm;
        size_t gi = nB;
        for (size_t k = 0; k < nB && gi == nB; k++) {
            if (k == skip || B[k].n == 0) continue;
            bool div = true;
            for (int v = 0; v < nm && div; v++) if (B[k].mexp[v] > m[v]) div = false;
            if (div) gi = k;
        }
        if (gi == nB) { i++; continue; }
        for (int v = 0; v < nm; v++) s[v] = m[v] - B[gi].mexp[v];
        fmpz_mpoly_q_set(q, r->c + i, ctx);              /* B[gi] is monic */
        rf_sub_mul(r, i, q, s, B + gi, nm, drl, ctx);
        changed = true;
    }
    fmpz_mpoly_q_clear(q, ctx);
    free(s);
    return changed;
}

/* RfPoly -> GBPoly with integer coefficients, primitive over Z[params]. */
static GBPoly* rf_to_gbpoly(const RfPoly* p, const GBPoly* like, int nm,
                            const fmpz_mpoly_ctx_t ctx) {
    int nv = like->n_vars, np = nv - nm;
    fmpz_mpoly_t D, g, tmp, cnt;
    fmpz_mpoly_init(D, ctx);
    fmpz_mpoly_init(g, ctx);
    fmpz_mpoly_init(tmp, ctx);
    fmpz_mpoly_init(cnt, ctx);
    fmpz_mpoly_one(D, ctx);
    for (size_t i = 0; i < p->n; i++) {                  /* D = lcm of the dens */
        const fmpz_mpoly_struct* d = fmpz_mpoly_q_denref(p->c + i);
        fmpz_mpoly_gcd(g, D, d, ctx);
        fmpz_mpoly_mul(tmp, D, d, ctx);
        fmpz_mpoly_divides(D, tmp, g, ctx);
    }
    fmpz_mpoly_struct* nums = (fmpz_mpoly_struct*)malloc(sizeof(fmpz_mpoly_struct) * (p->n ? p->n : 1));
    fmpz_mpoly_zero(cnt, ctx);
    for (size_t i = 0; i < p->n; i++) {
        fmpz_mpoly_init(nums + i, ctx);
        fmpz_mpoly_divides(tmp, D, fmpz_mpoly_q_denref(p->c + i), ctx);
        fmpz_mpoly_mul(nums + i, fmpz_mpoly_q_numref(p->c + i), tmp, ctx);
        fmpz_mpoly_gcd(cnt, cnt, nums + i, ctx);         /* content in Z[params] */
    }
    GBPoly* r = gb_poly_new(nv, like->order, like->elim_pivot);
    if (like->wmat) gb_poly_set_wmat(r, like->wmat);
    int* ie = (int*)malloc(sizeof(int) * (size_t)nv);
    ulong* ex = (ulong*)malloc(sizeof(ulong) * (size_t)(np ? np : 1));
    fmpz_t cf;
    fmpz_init(cf);
    mpq_t c;
    mpq_init(c);
    for (size_t i = 0; i < p->n; i++) {
        if (!fmpz_mpoly_is_zero(cnt, ctx)) fmpz_mpoly_divides(nums + i, nums + i, cnt, ctx);
        for (int v = 0; v < nm; v++) ie[v] = p->mexp[i * (size_t)nm + v];
        slong len = fmpz_mpoly_length(nums + i, ctx);
        for (slong t = 0; t < len; t++) {
            fmpz_mpoly_get_term_exp_ui(ex, nums + i, t, ctx);
            fmpz_mpoly_get_term_coeff_fmpz(cf, nums + i, t, ctx);
            for (int v = 0; v < np; v++) ie[nm + v] = (int)ex[v];
            fmpz_get_mpz(mpq_numref(c), cf);
            mpz_set_ui(mpq_denref(c), 1);
            gb_poly_push_term(r, ie, c);
        }
        fmpz_mpoly_clear(nums + i, ctx);
    }
    free(nums);
    mpq_clear(c);
    fmpz_clear(cf);
    free(ie);
    free(ex);
    fmpz_mpoly_clear(D, ctx);
    fmpz_mpoly_clear(g, ctx);
    fmpz_mpoly_clear(tmp, ctx);
    fmpz_mpoly_clear(cnt, ctx);
    gb_poly_normalize(r);
    gb_poly_make_primitive_z(r);
    return r;
}

int gb_ratfun_autoreduce(GBPoly** G, size_t* nG, int n_main) {
    if (*nG == 0) return 1;
    int nv = G[0]->n_vars, np = nv - n_main;
    if (np <= 0) return 0;
    fmpz_mpoly_ctx_t ctx;
    fmpz_mpoly_ctx_init(ctx, np, ORD_LEX);
    size_t n = *nG;
    RfPoly* B = (RfPoly*)malloc(sizeof(RfPoly) * n);
    for (size_t i = 0; i < n; i++) {
        rf_from_gbpoly(B + i, G[i], n_main, ctx);
        rf_make_monic(B + i, ctx);
    }
    /* Interreduce to a fixed point: each generator modulo the others.  A
     * generator reduced to zero drops out (its main leading monomial was
     * a multiple of another's). */
    bool changed = true;
    while (changed) {
        changed = false;
        for (size_t i = 0; i < n; i++) {
            if (B[i].n == 0) continue;
            if (rf_reduce(B + i, B, n, i, n_main, 0, ctx)) {
                rf_make_monic(B + i, ctx);
                changed = true;
            }
            if (tc_deadline_passed()) {
                /* G stays as it was; the tripped TimeConstrained discards it */
                for (size_t k = 0; k < n; k++) rf_clear(B + k, ctx);
                free(B);
                fmpz_mpoly_ctx_clear(ctx);
                tc_note_deadline();
                return 1;
            }
        }
    }
    GBPoly* like = G[0];
    GBPoly** out = (GBPoly**)malloc(sizeof(GBPoly*) * n);
    size_t k = 0;
    for (size_t i = 0; i < n; i++)
        if (B[i].n) out[k++] = rf_to_gbpoly(B + i, like, n_main, ctx);
    for (size_t i = 0; i < n; i++) rf_clear(B + i, ctx);
    free(B);
    for (size_t i = 0; i < n; i++) gb_poly_free(G[i]);
    for (size_t i = 0; i < k; i++) G[i] = out[i];
    free(out);
    *nG = k;
    fmpz_mpoly_ctx_clear(ctx);
    return 1;
}

/* ------------------------------------------------------------------ *
 *  The modular route: evaluation, interpolation, certificate           *
 * ------------------------------------------------------------------ *
 *
 * The ring basis over Q[params][main] that the fallback computes is a far
 * larger object than the answer: it is a basis of the ideal in all the
 * variables, under an order that eliminates the main variables, while the
 * reduced basis over Q(params) only needs the generic fibre.  A system from
 * the algebraic integrator (Kauers' heuristic: a quartic, a degree-10
 * polynomial and a resultant in x, y and one parameter) has a 4-element
 * answer and did not finish in minutes that way; specialised at a = 3 it
 * takes milliseconds.  So the answer is read off specialisations:
 *
 *  1. IMAGES.  For a 62-bit prime p and a point a in GF(p)^k the inputs are
 *     evaluated at a and the reduced Lex basis of the image is computed by
 *     the GF(p) engine (F4, learning its trace once and replaying it at every
 *     later point and prime).  A point at which an input loses its leading
 *     term is skipped; an image whose leading monomials differ from the
 *     reference's (the majority of the first images) is unlucky and dropped.
 *     Every coefficient of the monic reduced basis over Q(params) is a
 *     rational function c(a) = N(a) / D(a); away from finitely many
 *     hypersurfaces the image at a is the specialisation of that basis.
 *
 *  2. INTERPOLATION mod p (Cuyt-Lee).  With a random shift s and direction
 *     z = (1, z_2, ..., z_k), c(s + t z) is a univariate rational function of
 *     t, read off images at random t by Euclid's algorithm with maximal-
 *     quotient rational reconstruction, accepted once it predicts one more
 *     point, and normalised by den(0) = 1.  Its t^i coefficients are then
 *     N_i(z) / D(s): homogeneous of degree i in z, so with z_1 = 1 they are
 *     dense polynomials in z_2..z_k, interpolated over a grid of directions.
 *     Homogenising, summing over i and substituting z = a - s gives
 *     N(a) / D(s) and D(a) / D(s); both are divided by the leading
 *     coefficient of the denominator (Lex), a normal form independent of p
 *     and of the random choices.  One parameter needs one line.
 *
 *  3. LIFTING over Q.  The images of the normalised numerators and
 *     denominators are combined by CRT over successive primes (a prime whose
 *     degrees or supports differ from the others' is dropped) and every
 *     coefficient is rationally reconstructed; a candidate that two
 *     consecutive primes reconstruct identically goes to the certificate.
 *
 *  4. CERTIFIED exactly, over Q(params) (I = <F>, J = <G>, G the candidate):
 *     (a) G is a Groebner basis: every S-pair whose leading monomials are not
 *         coprime reduces to 0 by G (arithmetic in Q(params), FLINT
 *         fmpz_mpoly_q);
 *     (b) F lies in J: every input reduces to 0 by G.  So I is in J and
 *         dim Q(params)[X]/I >= dim Q(params)[X]/J = D, the number of
 *         standard monomials of LM(G);
 *     (c) dim Q(params)[X]/I <= D: clear the denominators of F (integer
 *         polynomial coefficients in the parameters) and homogenise it by a
 *         new variable t.  The Hilbert function of Q(params)[X,t]/<F^h> bounds
 *         the affine one of I, and in each degree it is at most that of the
 *         image of F^h under any ring map Z[params] -> GF(p) (a parameter
 *         point a0 mod p; a Macaulay matrix's rank can only drop under a ring
 *         map), as long as no input loses its total degree there so that the
 *         image of F^h is the homogenisation of the image of F.  The DRL basis
 *         of that image (gb_flint_homog_count) gives the bound D_p when it has
 *         no solutions at infinity; D_p = D is required.
 *     Then I lies in J and both quotients have dimension D: I = J, and G is
 *     THE reduced Lex basis over Q(params) -- the basis the ring route
 *     autoreduces to, normalised identically.  No probabilistic step: random
 *     choices only decide how fast the candidate appears.
 *
 *  5. SOLUTIONS AT INFINITY.  When the top-degree forms of F have common
 *     zeros, (c) gives no bound (two circles; {x^2 - a, x y - 1}).  Then the
 *     dimension comes from the homogeneous ideal K = <F^h> (t the smallest
 *     variable): its DRL basis over Q(params) is lifted the same way and
 *     certified by (a) and (b) alone -- for a homogeneous ideal (c) holds by
 *     construction, since the Hilbert function of K is at most that of its
 *     image at the reference point mod p, which has the candidate's leading
 *     monomials.  A DRL basis of K with t last dehomogenises to one of I, so
 *     dim Q(params)[X]/I is the number of standard monomials of its leading
 *     monomials at t = 1 (rf_homog_dimension).
 *
 * The unit ideal needs (c) alone: D_p = 0 proves 1 in I.  Declines (the ring
 * route runs) when the images are positive-dimensional, the degrees in the
 * parameters or the number of primes outgrow their budgets, or the GF(p)
 * engine declines.  A reference that fails is replaced once: an unlucky one
 * (the first images happened to share it) shows the same way. */

#define RF_PRIMES       400     /* primes for the lift */
#define RF_LINE_CAP     4000    /* points on one line (degree budget) */
#define RF_GRID_CAP     200000  /* lines in the direction grid (k >= 2) */
#define RF_CERT_TRIES   3       /* certificate attempts before declining */
#define RF_COUNT_CAP    (WORD(1) << 17)   /* standard monomials counted in (c) */

static int rf_route_enabled = 1;
/* MATHILDA_GB_RATFUN_DEBUG: a line per reference, prime and candidate */
static int rf_dbg = -1;
#define RF_DBG(...) do { if (rf_dbg > 0) fprintf(stderr, __VA_ARGS__); } while (0)
static long rf_route_hits = 0;

long gb_ratfun_modular_route(int on) {
    rf_route_enabled = on ? 1 : 0;
    return rf_route_hits;
}

/* forced parameter points (tests: unlucky specialisations) */
static int64_t* rf_forced = NULL;
static int rf_forced_np = 0, rf_forced_skip = 0, rf_forced_left = 0;

void gb_ratfun_force_points(const int64_t* point, int np, int skip, int count) {
    free(rf_forced);
    rf_forced = NULL;
    rf_forced_np = 0;
    rf_forced_skip = 0;
    rf_forced_left = 0;
    if (count <= 0 || np <= 0 || !point) return;
    rf_forced = (int64_t*)malloc(sizeof(int64_t) * (size_t)np);
    memcpy(rf_forced, point, sizeof(int64_t) * (size_t)np);
    rf_forced_np = np;
    rf_forced_skip = skip > 0 ? skip : 0;
    rf_forced_left = count;
}

/* A fixed-seed generator (xorshift64*): the route is deterministic. */
static ulong rf_rand(uint64_t* st, ulong p) {
    uint64_t x = *st;
    x ^= x >> 12; x ^= x << 25; x ^= x >> 27;
    *st = x;
    return (ulong)(1 + (x * UINT64_C(2685821657736338717)) % (uint64_t)(p - 1));
}

/* ------------------------------------------------------------------ */
/*  The inputs, term by term                                           */
/* ------------------------------------------------------------------ */

typedef struct {
    slong nm, np, n, nt;        /* nm: the main variables (and t, homogenised) */
    int drl;                    /* the order of mexp: Lex (0) or DRL (1) */
    slong* off;                 /* n + 1: input i is terms [off[i], off[i+1]) */
    ulong* mexp;                /* nt * nm */
    ulong* pexp;                /* nt * np */
    fmpq* c;                    /* nt */
    ulong* lm;                  /* n * nm: each input's leading main monomial */
    slong* tdeg;                /* n: each input's total degree in the main variables */
    ulong maxe;                 /* the largest parameter exponent */
    ulong* cm;                  /* nt: the coefficients mod the current prime */
    ulong* pw;                  /* np * (maxe + 1): powers of the point */
} RfIn;

static int rf_umcmp(const ulong* a, const ulong* b, slong nm, int drl) {
    if (drl) {
        ulong da = 0, db = 0;
        for (slong v = 0; v < nm; v++) { da += a[v]; db += b[v]; }
        if (da != db) return da > db ? 1 : -1;
        for (slong v = nm - 1; v >= 0; v--) if (a[v] != b[v]) return a[v] < b[v] ? 1 : -1;
        return 0;
    }
    for (slong v = 0; v < nm; v++) if (a[v] != b[v]) return a[v] > b[v] ? 1 : -1;
    return 0;
}

/* The inputs F (main variables in the first nm slots).  homog: each input
 * homogenised by a new last main variable t (to its total degree in the
 * main variables), in DRL with t smallest; else as they are, in Lex. */
static void rf_in_init(RfIn* I, GBPoly* const* F, size_t n, int nm0, int homog) {
    memset(I, 0, sizeof *I);
    int nv = F[0]->n_vars;
    slong nm = nm0 + (homog ? 1 : 0);
    I->nm = nm; I->np = nv - nm0; I->drl = homog;
    slong nt = 0;
    for (size_t i = 0; i < n; i++) nt += (slong)F[i]->n_terms;
    I->nt = nt;
    I->off = (slong*)malloc(sizeof(slong) * (n + 1));
    I->mexp = (ulong*)malloc(sizeof(ulong) * (size_t)(nt * nm + 1));
    I->pexp = (ulong*)malloc(sizeof(ulong) * (size_t)(nt * I->np + 1));
    I->c = (fmpq*)malloc(sizeof(fmpq) * (size_t)(nt + 1));
    I->lm = (ulong*)calloc((size_t)(n * nm + 1), sizeof(ulong));
    I->tdeg = (slong*)calloc(n + 1, sizeof(slong));
    I->cm = (ulong*)malloc(sizeof(ulong) * (size_t)(nt + 1));
    slong k = 0, m = 0;
    for (size_t i = 0; i < n; i++) {
        if (F[i]->n_terms == 0) continue;
        I->off[m] = k;
        for (size_t t = 0; t < F[i]->n_terms; t++, k++) {
            const int* e = gb_exp_at(F[i], t);
            slong d = 0;
            for (int v = 0; v < nm0; v++) { I->mexp[k * nm + v] = (ulong)e[v]; d += e[v]; }
            for (slong v = 0; v < I->np; v++) {
                I->pexp[k * I->np + v] = (ulong)e[nm0 + v];
                if ((ulong)e[nm0 + v] > I->maxe) I->maxe = (ulong)e[nm0 + v];
            }
            if (d > I->tdeg[m]) I->tdeg[m] = d;
            fmpq_init(I->c + k);
            fmpz_set_mpz(fmpq_numref(I->c + k), mpq_numref(F[i]->coefs[t]));
            fmpz_set_mpz(fmpq_denref(I->c + k), mpq_denref(F[i]->coefs[t]));
        }
        if (homog)
            for (slong u = I->off[m]; u < k; u++) {
                ulong d = 0;
                for (int v = 0; v < nm0; v++) d += I->mexp[u * nm + v];
                I->mexp[u * nm + nm0] = (ulong)I->tdeg[m] - d;
            }
        /* the leading main monomial in the order */
        slong best = I->off[m];
        for (slong u = I->off[m] + 1; u < k; u++)
            if (rf_umcmp(I->mexp + u * nm, I->mexp + best * nm, nm, I->drl) > 0) best = u;
        for (slong v = 0; v < nm; v++) I->lm[m * nm + v] = I->mexp[best * nm + v];
        m++;
    }
    I->off[m] = k;
    I->n = m;
    I->pw = (ulong*)malloc(sizeof(ulong) * (size_t)(I->np * (slong)(I->maxe + 1) + 1));
}

static void rf_in_clear(RfIn* I) {
    for (slong k = 0; k < I->nt; k++) fmpq_clear(I->c + k);
    free(I->off); free(I->mexp); free(I->pexp); free(I->c);
    free(I->lm); free(I->tdeg); free(I->cm); free(I->pw);
}

/* The coefficients mod p; 0 when p divides a denominator. */
static int rf_in_prime(RfIn* I, nmod_t mod) {
    for (slong k = 0; k < I->nt; k++) {
        ulong d = fmpz_fdiv_ui(fmpq_denref(I->c + k), mod.n);
        if (d == 0) return 0;
        I->cm[k] = nmod_mul(fmpz_fdiv_ui(fmpq_numref(I->c + k), mod.n), n_invmod(d, mod.n), mod);
    }
    return 1;
}

/* The inputs at the point a (mod p) into E[0..n) (initialised in M).
 * Returns 0 when an input loses its leading main monomial there (for
 * keep_deg != 0: its total degree in the main variables). */
static int rf_in_eval(RfIn* I, const ulong* a, nmod_t mod, const nmod_mpoly_ctx_t M,
                      nmod_mpoly_struct* E, int keep_deg) {
    slong np = I->np, w = (slong)I->maxe + 1, nm = I->nm;
    for (slong v = 0; v < np; v++) {
        I->pw[v * w] = 1;
        for (slong e = 1; e < w; e++) I->pw[v * w + e] = nmod_mul(I->pw[v * w + e - 1], a[v], mod);
    }
    ulong ex[64];
    ulong* exb = nm <= 64 ? ex : (ulong*)malloc(sizeof(ulong) * (size_t)nm);
    int ok = 1;
    for (slong i = 0; i < I->n && ok; i++) {
        nmod_mpoly_zero(E + i, M);
        for (slong k = I->off[i]; k < I->off[i + 1]; k++) {
            ulong c = I->cm[k];
            for (slong v = 0; v < np && c; v++) c = nmod_mul(c, I->pw[v * w + I->pexp[k * np + v]], mod);
            if (!c) continue;
            nmod_mpoly_push_term_ui_ui(E + i, c, I->mexp + k * nm, M);
        }
        nmod_mpoly_sort_terms(E + i, M);
        nmod_mpoly_combine_like_terms(E + i, M);
        if (nmod_mpoly_is_zero(E + i, M)) { ok = 0; break; }
        if (keep_deg) {
            ok = nmod_mpoly_total_degree_si(E + i, M) == I->tdeg[i];
        } else {
            nmod_mpoly_get_term_exp_ui(exb, E + i, 0, M);
            ok = memcmp(exb, I->lm + i * nm, sizeof(ulong) * (size_t)nm) == 0;
        }
    }
    if (exb != ex) free(exb);
    return ok;
}

/* ------------------------------------------------------------------ */
/*  The shape of a basis and the coefficient vector of an image        */
/* ------------------------------------------------------------------ */

typedef struct {
    slong ne, nt, nm;
    slong* eoff;                /* ne + 1 */
    ulong* ex;                  /* nt * nm, each element's terms descending */
} RfShape;

static void rf_shape_clear(RfShape* S) {
    free(S->eoff); free(S->ex);
    memset(S, 0, sizeof *S);
}

static void rf_shape_set(RfShape* S, const nmod_mpoly_struct* B, slong nb, const nmod_mpoly_ctx_t M) {
    slong nm = M->minfo->nvars, nt = 0;
    rf_shape_clear(S);
    for (slong i = 0; i < nb; i++) nt += B[i].length;
    S->ne = nb; S->nt = nt; S->nm = nm;
    S->eoff = (slong*)malloc(sizeof(slong) * (size_t)(nb + 1));
    S->ex = (ulong*)malloc(sizeof(ulong) * (size_t)(nt * nm + 1));
    slong k = 0;
    for (slong i = 0; i < nb; i++) {
        S->eoff[i] = k;
        for (slong t = 0; t < B[i].length; t++, k++)
            nmod_mpoly_get_term_exp_ui(S->ex + k * nm, B + i, t, M);
    }
    S->eoff[nb] = k;
}

/* Same leading monomials (and as many elements)? */
static int rf_shape_lms_match(const RfShape* S, const nmod_mpoly_struct* B, slong nb,
                              const nmod_mpoly_ctx_t M, ulong* ex) {
    if (nb != S->ne) return 0;
    for (slong i = 0; i < nb; i++) {
        nmod_mpoly_get_term_exp_ui(ex, B + i, 0, M);
        if (memcmp(ex, S->ex + S->eoff[i] * S->nm, sizeof(ulong) * (size_t)S->nm)) return 0;
    }
    return 1;
}

/* The coefficient vector of B in S's support (the non-leading terms in
 * order; a missing term is 0): 1, or 0 when B has a term outside it. */
static int rf_shape_values(const RfShape* S, const nmod_mpoly_struct* B, const nmod_mpoly_ctx_t M,
                           ulong* row, ulong* ex, int drl) {
    slong nm = S->nm, c = 0;
    for (slong i = 0; i < S->ne; i++) {
        slong t = S->eoff[i] + 1, j = 1, len = B[i].length;
        for (; t < S->eoff[i + 1]; t++, c++) {
            row[c] = 0;
            if (j < len) {
                nmod_mpoly_get_term_exp_ui(ex, B + i, j, M);
                int cmp = rf_umcmp(ex, S->ex + t * nm, nm, drl);
                if (cmp > 0) return 0;                    /* not in the support */
                if (cmp == 0) row[c] = B[i].coeffs[j++];
            }
        }
        if (j < len) return 0;
    }
    return 1;
}

/* ------------------------------------------------------------------ */
/*  One run: the GF(p) images                                          */
/* ------------------------------------------------------------------ */

typedef struct {
    RfIn in;
    RfShape ref;
    slong nc;                   /* coefficients to interpolate */
    /* the current prime, and the last one tried */
    ulong p, plast;
    nmod_t mod;
    nmod_mpoly_ctx_t M;         /* main variables, Lex, mod p */
    int have_ctx;
    nmod_mpoly_struct* E;       /* the evaluated inputs (n, in M) */
    /* the GF(p) engine */
    GbF4Trace* T;
    int engine;                 /* 0: F4 with trace, 1: gb_flint_nmod_basis */
    int replay_fails;
    uint64_t rng;
    int timed_out, failed;
    ulong* ex;                  /* nm scratch */
} RfRun;

static void rf_run_set_prime(RfRun* R, ulong p) {
    if (R->have_ctx) {
        for (slong i = 0; i < R->in.n; i++) nmod_mpoly_clear(R->E + i, R->M);
        nmod_mpoly_ctx_clear(R->M);
    }
    R->p = p;
    nmod_init(&R->mod, p);
    nmod_mpoly_ctx_init(R->M, R->in.nm, R->in.drl ? ORD_DEGREVLEX : ORD_LEX, p);
    for (slong i = 0; i < R->in.n; i++) nmod_mpoly_init(R->E + i, R->M);
    R->have_ctx = 1;
}

/* The point to evaluate at: forced (tests) or a = s + t z. */
static void rf_point(RfRun* R, const ulong* s, const ulong* z, ulong t, ulong* a) {
    slong np = R->in.np;
    if (rf_forced_left > 0 && rf_forced_np == np && rf_forced_skip-- <= 0) {
        rf_forced_skip = 0;
        rf_forced_left--;
        for (slong v = 0; v < np; v++) {
            int64_t x = rf_forced[v] % (int64_t)R->p;
            a[v] = (ulong)(x < 0 ? x + (int64_t)R->p : x);
        }
        return;
    }
    for (slong v = 0; v < np; v++)
        a[v] = nmod_add(s[v], nmod_mul(t, z[v], R->mod), R->mod);
}

static void rf_basis_free(nmod_mpoly_struct* B, slong nb, const nmod_mpoly_ctx_t M) {
    for (slong i = 0; i < nb; i++) nmod_mpoly_clear(B + i, M);
    flint_free(B);
}

/* The reduced basis of the inputs at a.  1 with *B; -1 when an input loses
 * its leading term at a (skip the point); 0 on the deadline or when the
 * engine declines (R->timed_out / R->failed). */
static int rf_solve(RfRun* R, const ulong* a, nmod_mpoly_struct** B, slong* nb) {
    *B = NULL; *nb = 0;
    if (tc_deadline_passed()) { R->timed_out = 1; return 0; }
    if (!rf_in_eval(&R->in, a, R->mod, R->M, R->E, 0)) return -1;
    int expired = 0;
    if (R->engine == 0 && (*gb_f5_counter() > 0 || !gb_f4_active())) R->engine = 1;
    if (R->engine == 0 && R->T) {
        int r = gb_f4_nmod_replay(R->T, R->E, R->in.n, R->M, B, nb, &expired);
        if (r == 1) { R->replay_fails = 0; return 1; }
        if (r == 0) { R->timed_out = 1; return 0; }
        /* a failed prediction: from scratch, and after two in a row the
         * trace (learnt at an unlucky point, perhaps) is learnt again */
        if (++R->replay_fails >= 2) { gb_f4_trace_free(R->T); R->T = NULL; R->replay_fails = 0; }
        else {
            if (gb_f4_nmod(R->E, R->in.n, R->M, B, nb, &expired)) return 1;
            if (expired) { R->timed_out = 1; return 0; }
            R->engine = 1;
        }
    }
    if (R->engine == 0) {
        GbF4Trace* T = NULL;
        if (gb_f4_nmod_learn(R->E, R->in.n, R->M, B, nb, &expired, &T)) {
            R->T = T;
            return 1;
        }
        if (T) gb_f4_trace_free(T);
        if (expired) { R->timed_out = 1; return 0; }
        R->engine = 1;                                   /* F4 declined */
    }
    int to = 0;
    if (gb_flint_nmod_basis(R->E, R->in.n, R->M, B, nb, &to)) return 1;
    if (to) R->timed_out = 1; else R->failed = 1;
    return 0;
}

/* The coefficient vector at a: 1 with row[0..nc); -1 for a point to skip
 * (degenerate, or an image unlike the reference: *unlucky); 0 to stop. */
static int rf_image(RfRun* R, const ulong* a, ulong* row, int* unlucky) {
    nmod_mpoly_struct* B; slong nb;
    *unlucky = 0;
    int r = rf_solve(R, a, &B, &nb);
    if (r <= 0) return r;
    int ok = rf_shape_lms_match(&R->ref, B, nb, R->M, R->ex)
             && rf_shape_values(&R->ref, B, R->M, row, R->ex, R->in.drl);
    rf_basis_free(B, nb, R->M);
    if (!ok) { *unlucky = 1; return -1; }
    return 1;
}

/* The reference shape: the leading monomials a strict majority of the
 * first images share (at least two of them; seven images at most, at the
 * current prime), with the largest support seen among them (a coefficient
 * can vanish at one point).  1, or 0 (no majority, or stop). */
static int rf_pick_reference(RfRun* R) {
    enum { RF_REF_MAX = 7 };
    RfShape S[RF_REF_MAX];
    int votes[RF_REF_MAX];
    slong ns = 0, np = R->in.np, total = 0;
    ulong* a = (ulong*)malloc(sizeof(ulong) * (size_t)(np + 1));
    ulong* s = (ulong*)malloc(sizeof(ulong) * (size_t)(np + 1));
    ulong* z = (ulong*)calloc((size_t)(np + 1), sizeof(ulong));
    int found = -1;
    memset(S, 0, sizeof S);
    for (int tries = 0; found < 0 && total < RF_REF_MAX && tries < 4 * RF_REF_MAX; tries++) {
        for (slong v = 0; v < np; v++) s[v] = rf_rand(&R->rng, R->p);
        rf_point(R, s, z, 0, a);
        nmod_mpoly_struct* B; slong nb;
        int r = rf_solve(R, a, &B, &nb);
        if (r == 0) break;
        if (r < 0) continue;
        total++;
        slong k = 0;
        while (k < ns && !rf_shape_lms_match(S + k, B, nb, R->M, R->ex)) k++;
        if (k == ns) {
            rf_shape_set(S + ns, B, nb, R->M);
            votes[ns++] = 1;
        } else {
            RfShape T; memset(&T, 0, sizeof T);
            rf_shape_set(&T, B, nb, R->M);
            if (T.nt > S[k].nt) { rf_shape_clear(S + k); S[k] = T; }
            else rf_shape_clear(&T);
            votes[k]++;
        }
        rf_basis_free(B, nb, R->M);
        for (slong q = 0; q < ns && found < 0; q++)
            if (votes[q] >= 2 && 2 * votes[q] > total) found = (int)q;
    }
    if (found >= 0) {
        rf_shape_clear(&R->ref);
        R->ref = S[found];
        memset(S + found, 0, sizeof(RfShape));
        R->nc = R->ref.nt - R->ref.ne;
    }
    for (slong k = 0; k < ns; k++) rf_shape_clear(S + k);
    free(a); free(s); free(z);
    return found >= 0;
}

/* ------------------------------------------------------------------ */
/*  Univariate rational reconstruction mod p                           */
/* ------------------------------------------------------------------ */

/* The rational function of smallest degrees through (x[j], y[j]), j < N, by
 * Euclid on (prod (t - x_j), the interpolating polynomial), choosing the
 * remainder before the quotient of largest degree (at least 2: one point to
 * spare).  1 with num/den, den(0) = 1; 0 when there is no such quotient yet;
 * 2 when den(0) = 0 (the shift sits on a pole: the line is useless). */
static int rf_ratrec(nmod_poly_t num, nmod_poly_t den, const ulong* x, const ulong* y, slong N,
                     ulong p) {
    nmod_poly_t r0, r1, s0, s1, q, r2, s2, tmp;
    nmod_poly_init(r0, p); nmod_poly_init(r1, p); nmod_poly_init(s0, p); nmod_poly_init(s1, p);
    nmod_poly_init(q, p); nmod_poly_init(r2, p); nmod_poly_init(s2, p); nmod_poly_init(tmp, p);
    nmod_poly_product_roots_nmod_vec(r0, x, N);
    nmod_poly_interpolate_nmod_vec(r1, x, y, N);
    nmod_poly_zero(s0);
    nmod_poly_one(s1);
    slong best = 1;
    int found = 0;
    while (!nmod_poly_is_zero(r1)) {
        nmod_poly_divrem(q, r2, r0, r1);
        slong dq = nmod_poly_degree(q);
        if (dq > best) {
            best = dq; found = 1;
            nmod_poly_set(num, r1);
            nmod_poly_set(den, s1);
        }
        nmod_poly_mul(tmp, q, s1);
        nmod_poly_sub(s2, s0, tmp);
        nmod_poly_swap(r0, r1); nmod_poly_swap(r1, r2);
        nmod_poly_swap(s0, s1); nmod_poly_swap(s1, s2);
    }
    int res = 0;
    if (found) {
        ulong d0 = nmod_poly_get_coeff_ui(den, 0);
        if (d0 == 0) res = 2;
        else {
            ulong inv = n_invmod(d0, p);
            nmod_poly_scalar_mul_nmod(num, num, inv);
            nmod_poly_scalar_mul_nmod(den, den, inv);
            res = 1;
        }
    }
    nmod_poly_clear(r0); nmod_poly_clear(r1); nmod_poly_clear(s0); nmod_poly_clear(s1);
    nmod_poly_clear(q); nmod_poly_clear(r2); nmod_poly_clear(s2); nmod_poly_clear(tmp);
    return res;
}

/* ------------------------------------------------------------------ */
/*  A line: c(s + t z) for every coefficient c                         */
/* ------------------------------------------------------------------ */

/* Fills num[c], den[c] (den(0) = 1).  edn/edd: the expected degrees (NULL on
 * the first line, which finds them; then they are written to dn/dd).
 * 1: done; -1: the line failed (a pole at the shift, degrees unlike the
 * expected ones, the point budget); -2: the images keep disagreeing with the
 * reference; 0: stop (deadline, engine). */
static int rf_line(RfRun* R, const ulong* s, const ulong* z, const slong* edn, const slong* edd,
                   slong* dn, slong* dd, nmod_poly_struct* num, nmod_poly_struct* den) {
    slong nc = R->nc, np = R->in.np;
    slong cap = RF_LINE_CAP;
    if (edn) {
        slong m = 0;
        for (slong c = 0; c < nc; c++) if (edn[c] + edd[c] > m) m = edn[c] + edd[c];
        cap = m + 8;
    }
    slong N = 0, alloc = 16;
    ulong* t = (ulong*)malloc(sizeof(ulong) * (size_t)alloc);
    ulong* v = (ulong*)malloc(sizeof(ulong) * (size_t)(alloc * (nc ? nc : 1)));   /* v[c * alloc + j] */
    ulong* row = (ulong*)malloc(sizeof(ulong) * (size_t)(nc ? nc : 1));
    ulong* a = (ulong*)malloc(sizeof(ulong) * (size_t)(np + 1));
    char* has = (char*)calloc((size_t)(nc ? nc : 1), 1);
    char* closed = (char*)calloc((size_t)(nc ? nc : 1), 1);
    slong open = nc, bad = 0, unl = 0;
    int res = -1;
    while (open > 0) {
        if (N >= cap) { res = -1; break; }
        ulong tv = rf_rand(&R->rng, R->p);
        int dup = 0;
        for (slong j = 0; j < N && !dup; j++) dup = t[j] == tv;
        if (dup) continue;
        rf_point(R, s, z, tv, a);
        int unlucky = 0;
        int r = rf_image(R, a, row, &unlucky);
        if (r == 0) { res = 0; break; }
        if (r < 0) {
            bad++; unl += unlucky;
            if (unl > 8 && unl > N) { res = -2; break; }
            if (bad > 32 + 2 * N) { res = -1; break; }
            continue;
        }
        if (N == alloc) {
            slong na = 2 * alloc;
            ulong* nv = (ulong*)malloc(sizeof(ulong) * (size_t)(na * (nc ? nc : 1)));
            for (slong c = 0; c < nc; c++) memcpy(nv + c * na, v + c * alloc, sizeof(ulong) * (size_t)N);
            free(v); v = nv;
            t = (ulong*)realloc(t, sizeof(ulong) * (size_t)na);
            alloc = na;
        }
        t[N] = tv;
        for (slong c = 0; c < nc; c++) v[c * alloc + N] = row[c];
        N++;
        int stop = 0;
        for (slong c = 0; c < nc && !stop; c++) {
            if (closed[c]) continue;
            if (edn) {
                /* the degrees are known: one reconstruction from exactly
                 * enough points (a quotient of degree 2 at the solution) */
                if (N < edn[c] + edd[c] + 2) continue;
                int q = rf_ratrec(num + c, den + c, t, v + c * alloc, N, R->p);
                if (q != 1) { stop = 1; break; }
                closed[c] = 1; open--;
                continue;
            }
            if (has[c]) {
                ulong dv = nmod_poly_evaluate_nmod(den + c, tv);
                if (dv && nmod_mul(nmod_poly_evaluate_nmod(num + c, tv), n_invmod(dv, R->p), R->mod) == row[c]) {
                    closed[c] = 1; open--;
                    continue;
                }
            }
            has[c] = 0;
            if (N >= 2) {
                int q = rf_ratrec(num + c, den + c, t, v + c * alloc, N, R->p);
                if (q == 2) { stop = 1; break; }
                has[c] = q == 1;
            }
        }
        if (stop) { res = -1; break; }
        if (open == 0) res = 1;
    }
    if (nc == 0) res = 1;
    if (res == 1) {
        for (slong c = 0; c < nc; c++) {
            slong a1 = nmod_poly_degree(num + c), b1 = nmod_poly_degree(den + c);
            if (a1 < 0) a1 = 0;
            if (edn && (a1 != edn[c] || b1 != edd[c])) { res = -1; break; }
            if (!edn) { dn[c] = a1; dd[c] = b1; }
        }
    }
    free(t); free(v); free(row); free(a); free(has); free(closed);
    return res;
}

/* ------------------------------------------------------------------ */
/*  One prime: the normalised numerators and denominators mod p        */
/* ------------------------------------------------------------------ */

/* In place: m^d values on the grid U^d (index sum_l j_l m^(d-1-l)) into the
 * coefficients of the polynomial of degree < m in each variable through
 * them (the same layout, j_l the exponent). */
static void rf_tensor_interp(ulong* val, slong m, slong d, const ulong* U, ulong p) {
    slong G = 1;
    for (slong l = 0; l < d; l++) G *= m;
    ulong* fib = (ulong*)malloc(sizeof(ulong) * (size_t)m);
    nmod_poly_t P; nmod_poly_init(P, p);
    slong stride = G;
    for (slong l = 0; l < d; l++) {
        stride /= m;
        for (slong idx = 0; idx < G; idx++) {
            if ((idx / stride) % m != 0) continue;
            for (slong j = 0; j < m; j++) fib[j] = val[idx + j * stride];
            nmod_poly_interpolate_nmod_vec(P, U, fib, m);
            for (slong j = 0; j < m; j++) val[idx + j * stride] = nmod_poly_get_coeff_ui(P, j);
        }
    }
    nmod_poly_clear(P);
    free(fib);
}

typedef struct {
    nmod_mpoly_ctx_t P;         /* parameters, Lex, mod p */
    nmod_mpoly_struct* num;     /* nc */
    nmod_mpoly_struct* den;     /* nc, monic (Lex) */
    slong nc;
} RfImage;

static void rf_image_clear(RfImage* I) {
    for (slong c = 0; c < I->nc; c++) {
        nmod_mpoly_clear(I->num + c, I->P);
        nmod_mpoly_clear(I->den + c, I->P);
    }
    free(I->num); free(I->den);
    nmod_mpoly_ctx_clear(I->P);
}

/* The image at the current prime.  gdn/gdd: the degrees on the first line
 * of the reference prime (*have_deg = 0: none yet; found here and stored).
 * 1: *img set; 3: the degrees are larger than gdn/gdd -- stored, the caller
 * restarts its lift -- and *img set; -1: try again (a bad shift or line);
 * -2: the reference is suspect; -3: the degrees are smaller (an unlucky
 * prime); 0: stop. */
static int rf_prime_image(RfRun* R, slong* gdn, slong* gdd, int* have_deg, RfImage* img) {
    slong nc = R->nc, np = R->in.np;
    ulong p = R->p;
    ulong* s = (ulong*)malloc(sizeof(ulong) * (size_t)(np + 1));
    ulong* z = (ulong*)malloc(sizeof(ulong) * (size_t)(np + 1));
    slong* dn = (slong*)malloc(sizeof(slong) * (size_t)(nc + 1));
    slong* dd = (slong*)malloc(sizeof(slong) * (size_t)(nc + 1));
    nmod_poly_struct* num = (nmod_poly_struct*)malloc(sizeof(nmod_poly_struct) * (size_t)(nc + 1));
    nmod_poly_struct* den = (nmod_poly_struct*)malloc(sizeof(nmod_poly_struct) * (size_t)(nc + 1));
    for (slong c = 0; c < nc; c++) { nmod_poly_init(num + c, p); nmod_poly_init(den + c, p); }
    ulong* tab = NULL;
    slong* toff = NULL;
    ulong* U = NULL;
    int res = 1;
    for (slong v = 0; v < np; v++) s[v] = rf_rand(&R->rng, p);
    z[0] = 1;
    for (slong v = 1; v < np; v++) z[v] = rf_rand(&R->rng, p);

    /* line 0: the degrees */
    int r = rf_line(R, s, z, NULL, NULL, dn, dd, num, den);
    if (r != 1) { res = r; goto done; }
    if (!*have_deg) {
        memcpy(gdn, dn, sizeof(slong) * (size_t)nc);
        memcpy(gdd, dd, sizeof(slong) * (size_t)nc);
        *have_deg = 1;
    } else {
        int bigger = 0, smaller = 0;
        for (slong c = 0; c < nc; c++) {
            if (dn[c] > gdn[c] || dd[c] > gdd[c]) bigger = 1;
            if (dn[c] < gdn[c] || dd[c] < gdd[c]) smaller = 1;
        }
        if (bigger) {
            memcpy(gdn, dn, sizeof(slong) * (size_t)nc);
            memcpy(gdd, dd, sizeof(slong) * (size_t)nc);
            res = 3;
        } else if (smaller) { res = -3; goto done; }
    }

    {
        /* the grid of directions (z_1 = 1): m^(np-1) lines, m = Dmax + 1 */
        slong Dmax = 0;
        for (slong c = 0; c < nc; c++) {
            if (dn[c] > Dmax) Dmax = dn[c];
            if (dd[c] > Dmax) Dmax = dd[c];
        }
        slong m = Dmax + 1, d = np - 1, G = 1;
        for (slong l = 0; l < d; l++) {
            if (G > RF_GRID_CAP / m) { res = 0; R->failed = 1; goto done; }
            G *= m;
        }
        /* the table: per coefficient, the numerator's dn+1 and the
         * denominator's dd coefficients (t^1..t^dd), each at the G lines */
        toff = (slong*)malloc(sizeof(slong) * (size_t)(nc + 1));
        slong tot = 0;
        for (slong c = 0; c < nc; c++) { toff[c] = tot; tot += (dn[c] + 1 + dd[c]) * G; }
        toff[nc] = tot;
        tab = (ulong*)malloc(sizeof(ulong) * (size_t)(tot + 1));
        U = (ulong*)malloc(sizeof(ulong) * (size_t)m);
        for (slong j = 0; j < m; j++) {
            int dup;
            do {
                U[j] = rf_rand(&R->rng, p);
                dup = 0;
                for (slong q = 0; q < j; q++) dup |= U[q] == U[j];
            } while (dup);
        }
        for (slong J = 0; J < G; J++) {
            if (d > 0) {
                slong rem = J;
                for (slong l = d - 1; l >= 0; l--) { z[1 + l] = U[rem % m]; rem /= m; }
                r = rf_line(R, s, z, dn, dd, NULL, NULL, num, den);
                if (r != 1) { res = r; goto done; }
            }
            for (slong c = 0; c < nc; c++) {
                ulong* T = tab + toff[c];
                for (slong i = 0; i <= dn[c]; i++) T[i * G + J] = nmod_poly_get_coeff_ui(num + c, i);
                for (slong i = 1; i <= dd[c]; i++) T[(dn[c] + i) * G + J] = nmod_poly_get_coeff_ui(den + c, i);
            }
        }
        /* interpolate in z_2..z_k, homogenise, sum, substitute z = a - s */
        nmod_mpoly_ctx_init(img->P, np, ORD_LEX, p);
        img->nc = nc;
        img->num = (nmod_mpoly_struct*)malloc(sizeof(nmod_mpoly_struct) * (size_t)(nc + 1));
        img->den = (nmod_mpoly_struct*)malloc(sizeof(nmod_mpoly_struct) * (size_t)(nc + 1));
        nmod_mpoly_struct* C = (nmod_mpoly_struct*)malloc(sizeof(nmod_mpoly_struct) * (size_t)np);
        nmod_mpoly_struct** Cp = (nmod_mpoly_struct**)malloc(sizeof(nmod_mpoly_struct*) * (size_t)np);
        for (slong v = 0; v < np; v++) {
            nmod_mpoly_init(C + v, img->P);
            nmod_mpoly_gen(C + v, v, img->P);
            nmod_mpoly_sub_ui(C + v, C + v, s[v], img->P);
            Cp[v] = C + v;
        }
        nmod_mpoly_t H; nmod_mpoly_init(H, img->P);
        ulong* ex = (ulong*)malloc(sizeof(ulong) * (size_t)np);
        int okc = 1;
        for (slong c = 0; c < nc; c++) {
            nmod_mpoly_init(img->num + c, img->P);
            nmod_mpoly_init(img->den + c, img->P);
        }
        for (slong c = 0; c < nc && okc; c++) {
            for (int part = 0; part < 2 && okc; part++) {
                nmod_mpoly_zero(H, img->P);
                slong lo = part ? 1 : 0, hi = part ? dd[c] : dn[c];
                if (part) {                                   /* den(0) = 1 */
                    memset(ex, 0, sizeof(ulong) * (size_t)np);
                    nmod_mpoly_push_term_ui_ui(H, 1, ex, img->P);
                }
                for (slong i = lo; i <= hi && okc; i++) {
                    ulong* T = tab + toff[c] + (part ? dn[c] + i : i) * G;
                    rf_tensor_interp(T, m, d, U, p);
                    for (slong J = 0; J < G; J++) {
                        if (!T[J]) continue;
                        slong rem = J, E = 0;
                        for (slong l = d - 1; l >= 0; l--) { ex[1 + l] = (ulong)(rem % m); E += rem % m; rem /= m; }
                        if (E > i) { okc = 0; break; }     /* not homogeneous of degree i */
                        ex[0] = (ulong)(i - E);
                        nmod_mpoly_push_term_ui_ui(H, T[J], ex, img->P);
                    }
                }
                if (!okc) break;
                nmod_mpoly_sort_terms(H, img->P);
                nmod_mpoly_combine_like_terms(H, img->P);
                nmod_mpoly_struct* dst = part ? img->den + c : img->num + c;
                if (!nmod_mpoly_compose_nmod_mpoly(dst, H, Cp, img->P, img->P)) okc = 0;
            }
            /* the normal form: the denominator monic (Lex) */
            if (okc && nmod_mpoly_is_zero(img->den + c, img->P)) okc = 0;
            if (okc) {
                ulong inv = n_invmod(img->den[c].coeffs[0], p);
                nmod_mpoly_scalar_mul_ui(img->num + c, img->num + c, inv, img->P);
                nmod_mpoly_scalar_mul_ui(img->den + c, img->den + c, inv, img->P);
            }
        }
        if (!okc)
            for (slong c = 0; c < nc; c++) {
                nmod_mpoly_clear(img->num + c, img->P);
                nmod_mpoly_clear(img->den + c, img->P);
            }
        free(ex);
        nmod_mpoly_clear(H, img->P);
        for (slong v = 0; v < np; v++) nmod_mpoly_clear(C + v, img->P);
        free(C); free(Cp);
        if (!okc) {
            free(img->num); free(img->den);
            nmod_mpoly_ctx_clear(img->P);
            img->num = img->den = NULL;
            res = -1;
        }
    }
done:
    for (slong c = 0; c < nc; c++) { nmod_poly_clear(num + c); nmod_poly_clear(den + c); }
    free(num); free(den); free(s); free(z); free(dn); free(dd);
    free(tab); free(toff); free(U);
    return res;
}

/* ------------------------------------------------------------------ */
/*  The lift over Q                                                    */
/* ------------------------------------------------------------------ */

typedef struct {
    const fmpz_mpoly_ctx_struct* Z;   /* parameters, Lex (borrowed) */
    fmpz_mpoly_struct* num;     /* nc: symmetric CRT residues */
    fmpz_mpoly_struct* den;
    fmpz_t mod;
    slong nc;
    int started;
    fmpq* cand;                 /* the last reconstruction (ncand values) */
    slong ncand;
} RfLift;

static void rf_lift_init(RfLift* L, const fmpz_mpoly_ctx_t Z, slong nc) {
    memset(L, 0, sizeof *L);
    L->Z = Z;
    L->nc = nc;
    L->num = (fmpz_mpoly_struct*)malloc(sizeof(fmpz_mpoly_struct) * (size_t)(nc + 1));
    L->den = (fmpz_mpoly_struct*)malloc(sizeof(fmpz_mpoly_struct) * (size_t)(nc + 1));
    for (slong c = 0; c < nc; c++) { fmpz_mpoly_init(L->num + c, L->Z); fmpz_mpoly_init(L->den + c, L->Z); }
    fmpz_init(L->mod);
}

static void rf_lift_drop_cand(RfLift* L) {
    for (slong k = 0; k < L->ncand; k++) fmpq_clear(L->cand + k);
    free(L->cand);
    L->cand = NULL; L->ncand = 0;
}

static void rf_lift_clear(RfLift* L) {
    for (slong c = 0; c < L->nc; c++) { fmpz_mpoly_clear(L->num + c, L->Z); fmpz_mpoly_clear(L->den + c, L->Z); }
    free(L->num); free(L->den);
    fmpz_clear(L->mod);
    rf_lift_drop_cand(L);
}

/* An image into an integer polynomial (residues as they are). */
static void rf_lift_set1(fmpz_mpoly_struct* A, const fmpz_mpoly_ctx_t Z, const nmod_mpoly_struct* B,
                         const nmod_mpoly_ctx_t P, ulong* ex) {
    fmpz_mpoly_zero(A, Z);
    for (slong t = 0; t < B->length; t++) {
        nmod_mpoly_get_term_exp_ui(ex, B, t, P);
        fmpz_mpoly_push_term_ui_ui(A, B->coeffs[t], ex, Z);
    }
    fmpz_mpoly_sort_terms(A, Z);
    fmpz_mpoly_combine_like_terms(A, Z);
}

/* Same support (exponents term by term)? */
static int rf_lift_same_support(const fmpz_mpoly_struct* A, const fmpz_mpoly_ctx_t Z,
                                const nmod_mpoly_struct* B, const nmod_mpoly_ctx_t P,
                                ulong* e1, ulong* e2) {
    if (A->length != B->length) return 0;
    slong np = Z->minfo->nvars;
    for (slong t = 0; t < A->length; t++) {
        fmpz_mpoly_get_term_exp_ui(e1, A, t, Z);
        nmod_mpoly_get_term_exp_ui(e2, B, t, P);
        if (memcmp(e1, e2, sizeof(ulong) * (size_t)np)) return 0;
    }
    return 1;
}

/* Restart the lift from img (the first prime, or a reset). */
static void rf_lift_start(RfLift* L, const RfImage* img, ulong p) {
    slong np = L->Z->minfo->nvars;
    ulong* ex = (ulong*)malloc(sizeof(ulong) * (size_t)(np + 1));
    for (slong c = 0; c < L->nc; c++) {
        rf_lift_set1(L->num + c, L->Z, img->num + c, img->P, ex);
        rf_lift_set1(L->den + c, L->Z, img->den + c, img->P, ex);
    }
    fmpz_set_ui(L->mod, p);
    L->started = 1;
    rf_lift_drop_cand(L);
    free(ex);
}

/* CRT with img: 1, or 0 when the supports differ (nothing changed). */
static int rf_lift_add(RfLift* L, const RfImage* img, ulong p) {
    slong np = L->Z->minfo->nvars;
    ulong* e1 = (ulong*)malloc(sizeof(ulong) * (size_t)(np + 1));
    ulong* e2 = (ulong*)malloc(sizeof(ulong) * (size_t)(np + 1));
    int ok = 1;
    for (slong c = 0; c < L->nc && ok; c++)
        ok = rf_lift_same_support(L->num + c, L->Z, img->num + c, img->P, e1, e2)
             && rf_lift_same_support(L->den + c, L->Z, img->den + c, img->P, e1, e2);
    if (ok) {
        for (slong c = 0; c < L->nc; c++)
            for (int part = 0; part < 2; part++) {
                fmpz_mpoly_struct* A = part ? L->den + c : L->num + c;
                const nmod_mpoly_struct* B = part ? img->den + c : img->num + c;
                for (slong t = 0; t < A->length; t++)
                    fmpz_CRT_ui(A->coeffs + t, A->coeffs + t, L->mod, B->coeffs[t], p, 1);
            }
        fmpz_mul_ui(L->mod, L->mod, p);
    }
    free(e1); free(e2);
    return ok;
}

/* Rational reconstruction of every coefficient: 1 when all succeed and
 * agree with the previous reconstruction (the candidate is then in
 * L->cand), else 0 (the new reconstruction, if complete, is kept). */
static int rf_lift_reconstruct(RfLift* L) {
    slong tot = 0;
    for (slong c = 0; c < L->nc; c++) tot += L->num[c].length + L->den[c].length;
    fmpq* q = (fmpq*)malloc(sizeof(fmpq) * (size_t)(tot + 1));
    slong k = 0;
    int ok = 1;
    fmpz_t r; fmpz_init(r);
    for (slong c = 0; c < L->nc && ok; c++)
        for (int part = 0; part < 2 && ok; part++) {
            const fmpz_mpoly_struct* A = part ? L->den + c : L->num + c;
            for (slong t = 0; t < A->length; t++) {
                fmpq_init(q + k);
                fmpz_mod(r, A->coeffs + t, L->mod);      /* the residues are symmetric */
                if (!fmpq_reconstruct_fmpz(q + k, r, L->mod)) { k++; ok = 0; break; }
                k++;
            }
        }
    fmpz_clear(r);
    int stable = 0;
    if (ok) {
        stable = L->cand && L->ncand == tot;
        for (slong j = 0; j < tot && stable; j++) stable = fmpq_equal(q + j, L->cand + j);
        if (!stable && !L->cand) {
            /* the first reconstruction, far inside the bound (at least 32
             * bits to spare on every coefficient): tried at once -- a
             * spurious one is that unlikely, and the certificate decides */
            slong mb = (slong)fmpz_bits(L->mod);
            stable = 1;
            for (slong j = 0; j < tot && stable; j++)
                stable = (slong)(fmpz_bits(fmpq_numref(q + j)) + fmpz_bits(fmpq_denref(q + j))) + 32 < mb;
        }
        rf_lift_drop_cand(L);
        L->cand = q; L->ncand = tot;
    } else {
        for (slong j = 0; j < k; j++) fmpq_clear(q + j);
        free(q);
    }
    return stable;
}

/* ------------------------------------------------------------------ */
/*  The candidate over Q(params) and its certificate                   */
/* ------------------------------------------------------------------ */

/* An integer polynomial from the reconstructed coefficients of A (rationals
 * in order), times the lcm D of their denominators: *out = A' with A = A'/D. */
static void rf_cand_poly(fmpz_mpoly_t out, fmpz_t D, const fmpz_mpoly_struct* A, const fmpq* q,
                         const fmpz_mpoly_ctx_t Z) {
    fmpz_one(D);
    for (slong t = 0; t < A->length; t++) fmpz_lcm(D, D, fmpq_denref(q + t));
    fmpz_mpoly_set(out, A, Z);
    fmpz_t k; fmpz_init(k);
    for (slong t = 0; t < A->length; t++) {
        fmpz_divexact(k, D, fmpq_denref(q + t));
        fmpz_mul(out->coeffs + t, k, fmpq_numref(q + t));
    }
    fmpz_clear(k);
}

/* The candidate basis as monic RfPolys B[0..ne). */
static void rf_cand_build(const RfRun* R, const RfLift* L, RfPoly* B) {
    const RfShape* S = &R->ref;
    slong nm = S->nm, c = 0, k = 0;
    int* e = (int*)malloc(sizeof(int) * (size_t)(nm ? nm : 1));
    fmpz_mpoly_q_t q; fmpz_mpoly_q_init(q, L->Z);
    fmpz_mpoly_t n1, d1; fmpz_mpoly_init(n1, L->Z); fmpz_mpoly_init(d1, L->Z);
    fmpz_t Dn, Dd; fmpz_init(Dn); fmpz_init(Dd);
    for (slong i = 0; i < S->ne; i++) {
        rf_init(B + i);
        for (slong t = S->eoff[i]; t < S->eoff[i + 1]; t++) {
            for (slong v = 0; v < nm; v++) e[v] = (int)S->ex[t * nm + v];
            if (t == S->eoff[i]) {
                fmpz_mpoly_q_one(q, L->Z);
            } else {
                const fmpq* qn = L->cand + k;
                k += L->num[c].length;
                const fmpq* qd = L->cand + k;
                k += L->den[c].length;
                rf_cand_poly(n1, Dn, L->num + c, qn, L->Z);
                rf_cand_poly(d1, Dd, L->den + c, qd, L->Z);
                /* (n1 / Dn) / (d1 / Dd) = (n1 Dd) / (d1 Dn) */
                fmpz_mpoly_scalar_mul_fmpz(fmpz_mpoly_q_numref(q), n1, Dd, L->Z);
                fmpz_mpoly_scalar_mul_fmpz(fmpz_mpoly_q_denref(q), d1, Dn, L->Z);
                fmpz_mpoly_q_canonicalise(q, L->Z);
                c++;
            }
            if (!fmpz_mpoly_q_is_zero(q, L->Z)) rf_push(B + i, e, q, (int)nm, L->Z);
        }
    }
    fmpz_clear(Dn); fmpz_clear(Dd);
    fmpz_mpoly_clear(n1, L->Z); fmpz_mpoly_clear(d1, L->Z);
    fmpz_mpoly_q_clear(q, L->Z);
    free(e);
}

/* Input i of I over Q(params) as an RfPoly in I's order. */
static void rf_from_input(RfPoly* out, const RfIn* I, slong i, const fmpz_mpoly_ctx_t Z) {
    slong nm = I->nm, np = I->np, lo = I->off[i], len = I->off[i + 1] - lo;
    slong* ord = (slong*)malloc(sizeof(slong) * (size_t)(len ? len : 1));
    for (slong u = 0; u < len; u++) ord[u] = lo + u;
    /* insertion sort, descending (inputs are short) */
    for (slong u = 1; u < len; u++) {
        slong x = ord[u], j = u;
        while (j > 0 && rf_umcmp(I->mexp + ord[j - 1] * nm, I->mexp + x * nm, nm, I->drl) < 0) {
            ord[j] = ord[j - 1]; j--;
        }
        ord[j] = x;
    }
    int* e = (int*)malloc(sizeof(int) * (size_t)(nm ? nm : 1));
    ulong* ex = (ulong*)malloc(sizeof(ulong) * (size_t)(np ? np : 1));
    fmpz_t L, k; fmpz_init(L); fmpz_init(k);
    fmpz_mpoly_q_t c; fmpz_mpoly_q_init(c, Z);
    rf_init(out);
    slong u = 0;
    while (u < len) {
        slong w = u;
        fmpz_one(L);
        while (w < len && rf_umcmp(I->mexp + ord[w] * nm, I->mexp + ord[u] * nm, nm, I->drl) == 0) {
            fmpz_lcm(L, L, fmpq_denref(I->c + ord[w]));
            w++;
        }
        fmpz_mpoly_zero(fmpz_mpoly_q_numref(c), Z);
        for (slong q = u; q < w; q++) {
            slong t = ord[q];
            for (slong v = 0; v < np; v++) ex[v] = I->pexp[t * np + v];
            fmpz_divexact(k, L, fmpq_denref(I->c + t));
            fmpz_mul(k, k, fmpq_numref(I->c + t));
            fmpz_mpoly_push_term_fmpz_ui(fmpz_mpoly_q_numref(c), k, ex, Z);
        }
        fmpz_mpoly_sort_terms(fmpz_mpoly_q_numref(c), Z);
        fmpz_mpoly_combine_like_terms(fmpz_mpoly_q_numref(c), Z);
        fmpz_mpoly_set_fmpz(fmpz_mpoly_q_denref(c), L, Z);
        fmpz_mpoly_q_canonicalise(c, Z);
        for (slong v = 0; v < nm; v++) e[v] = (int)I->mexp[ord[u] * nm + v];
        if (!fmpz_mpoly_q_is_zero(c, Z)) rf_push(out, e, c, (int)nm, Z);
        u = w;
    }
    fmpz_mpoly_q_clear(c, Z);
    fmpz_clear(L); fmpz_clear(k);
    free(e); free(ex); free(ord);
}

/* Certificates (a) and (b) over Q(params) for the monic B[0..ne) in R's
 * order: 1 when both hold, 0 when one fails, -1 on the deadline. */
static int rf_certify_ab(const RfRun* R, RfPoly* B, slong ne, const fmpz_mpoly_ctx_t Z) {
    int nm = (int)R->in.nm, drl = R->in.drl, ok = 1;
    int* s1 = (int*)malloc(sizeof(int) * (size_t)(nm ? nm : 1));
    int* s2 = (int*)malloc(sizeof(int) * (size_t)(nm ? nm : 1));
    fmpz_mpoly_q_t one, mone;
    fmpz_mpoly_q_init(one, Z); fmpz_mpoly_q_one(one, Z);
    fmpz_mpoly_q_init(mone, Z); fmpz_mpoly_q_neg(mone, one, Z);
    /* (a): S-pairs (Buchberger's first criterion skips coprime leaders) */
    for (slong i = 0; i < ne && ok == 1; i++)
        for (slong j = i + 1; j < ne && ok == 1; j++) {
            if (tc_deadline_passed()) { ok = -1; break; }
            const int* a = B[i].mexp;
            const int* b = B[j].mexp;
            int coprime = 1;
            for (int v = 0; v < nm; v++) {
                int l = a[v] > b[v] ? a[v] : b[v];
                s1[v] = l - a[v]; s2[v] = l - b[v];
                if (a[v] && b[v]) coprime = 0;
            }
            if (coprime) continue;
            RfPoly S; rf_init(&S);
            rf_sub_mul(&S, 0, one, s1, B + i, nm, drl, Z);    /* S = -x^s1 B_i */
            rf_sub_mul(&S, 0, mone, s2, B + j, nm, drl, Z);   /*   + x^s2 B_j  */
            rf_reduce(&S, B, (size_t)ne, (size_t)ne, nm, drl, Z);
            if (S.n != 0) ok = tc_deadline_passed() ? -1 : 0;
            rf_clear(&S, Z);
        }
    /* (b): the inputs */
    for (slong i = 0; i < R->in.n && ok == 1; i++) {
        if (tc_deadline_passed()) { ok = -1; break; }
        RfPoly f; rf_from_input(&f, &R->in, i, Z);
        rf_reduce(&f, B, (size_t)ne, (size_t)ne, nm, drl, Z);
        if (f.n != 0) ok = tc_deadline_passed() ? -1 : 0;
        rf_clear(&f, Z);
    }
    fmpz_mpoly_q_clear(one, Z);
    fmpz_mpoly_q_clear(mone, Z);
    free(s1); free(s2);
    return ok;
}

/* Certificate (c): an upper bound on dim Q(params)[X]/<F> from a
 * specialisation mod the prime p (gb_flint_homog_count), at a point where no
 * input loses its total degree.  -1: none (solutions at infinity, or no
 * such point); -2: the deadline.  R's inputs are not homogenised; their
 * residues are left mod p (the caller restores its own prime's). */
static slong rf_certify_c(RfRun* R, ulong p, slong maxd) {
    RfIn* I = &R->in;
    slong nm = I->nm, np = I->np, res = -1;
    nmod_t mod; nmod_init(&mod, p);
    if (!rf_in_prime(I, mod)) return -1;
    nmod_mpoly_ctx_t M; nmod_mpoly_ctx_init(M, nm, ORD_LEX, p);
    nmod_mpoly_struct* E = (nmod_mpoly_struct*)malloc(sizeof(nmod_mpoly_struct) * (size_t)(I->n + 1));
    for (slong i = 0; i < I->n; i++) nmod_mpoly_init(E + i, M);
    ulong* a = (ulong*)malloc(sizeof(ulong) * (size_t)(np + 1));
    int found = 0;
    for (int tries = 0; tries < 8 && !found; tries++) {
        for (slong v = 0; v < np; v++) a[v] = rf_rand(&R->rng, p);
        found = rf_in_eval(I, a, mod, M, E, 1);
    }
    if (found) {
        fmpz_mpoly_ctx_t Zc; fmpz_mpoly_ctx_init(Zc, nm, ORD_DEGREVLEX);
        fmpz_mpoly_struct* Fz = (fmpz_mpoly_struct*)malloc(sizeof(fmpz_mpoly_struct) * (size_t)(I->n + 1));
        ulong* ex = (ulong*)malloc(sizeof(ulong) * (size_t)(nm + 1));
        for (slong i = 0; i < I->n; i++) {
            fmpz_mpoly_init(Fz + i, Zc);
            for (slong t = 0; t < E[i].length; t++) {
                nmod_mpoly_get_term_exp_ui(ex, E + i, t, M);
                fmpz_mpoly_push_term_ui_ui(Fz + i, E[i].coeffs[t], ex, Zc);
            }
            fmpz_mpoly_sort_terms(Fz + i, Zc);
            fmpz_mpoly_combine_like_terms(Fz + i, Zc);
        }
        int to = 0;
        res = gb_flint_homog_count(Fz, I->n, Zc, p, maxd, &to);
        if (to) { R->timed_out = 1; res = -2; }
        for (slong i = 0; i < I->n; i++) fmpz_mpoly_clear(Fz + i, Zc);
        free(Fz); free(ex);
        fmpz_mpoly_ctx_clear(Zc);
    }
    for (slong i = 0; i < I->n; i++) nmod_mpoly_clear(E + i, M);
    free(E); free(a);
    nmod_mpoly_ctx_clear(M);
    return res;
}

/* (c) at up to two points / primes.  1: the bound equals D; 0: a finite
 * bound unlike D (the reference may be unlucky); 2: no bound (solutions at
 * infinity); -1: the deadline. */
static int rf_certify_c_eq(RfRun* R, slong D, ulong* pc) {
    int finite = 0;
    for (int k = 0; k < 2; k++) {
        *pc = n_nextprime(*pc, 1);
        slong Dp = rf_certify_c(R, *pc, D > RF_COUNT_CAP ? D : RF_COUNT_CAP);
        if (Dp == -2) return -1;
        if (Dp == D) return 1;
        if (Dp >= 0) finite = 1;
    }
    return finite ? 0 : 2;
}

/* ------------------------------------------------------------------ */
/*  The driver                                                         */
/* ------------------------------------------------------------------ */

static void rf_run_init(RfRun* R, GBPoly* const* F, size_t n, int n_main, int homog, uint64_t seed) {
    memset(R, 0, sizeof *R);
    rf_in_init(&R->in, F, n, n_main, homog);
    R->E = (nmod_mpoly_struct*)malloc(sizeof(nmod_mpoly_struct) * (size_t)(R->in.n + 1));
    R->ex = (ulong*)malloc(sizeof(ulong) * (size_t)(R->in.nm + 1));
    R->rng = seed;
    R->plast = UWORD(1) << 62;
}

static void rf_run_clear(RfRun* R) {
    if (R->T) gb_f4_trace_free(R->T);
    if (R->have_ctx) {
        for (slong i = 0; i < R->in.n; i++) nmod_mpoly_clear(R->E + i, R->M);
        nmod_mpoly_ctx_clear(R->M);
    }
    free(R->E); free(R->ex);
    rf_shape_clear(&R->ref);
    rf_in_clear(&R->in);
}

/* The next usable prime after R->plast into R (its context and residues). */
static int rf_next_prime(RfRun* R) {
    for (int k = 0; k < 64; k++) {
        ulong p = n_nextprime(R->plast, 1);
        R->plast = p;
        nmod_t mod; nmod_init(&mod, p);
        if (!rf_in_prime(&R->in, mod)) continue;
        rf_run_set_prime(R, p);
        return 1;
    }
    return 0;
}

/* The reference at a fresh prime: 1, or 0 (no majority, stop). */
static int rf_new_reference(RfRun* R) {
    return rf_next_prime(R) && rf_pick_reference(R);
}

/* The number of standard monomials of the reference's leading monomials in
 * the first nv variables (the homogenising t, if any, set to 1). */
static slong rf_ref_count(const RfRun* R, slong nv) {
    slong nl = R->ref.ne, nm = R->ref.nm;
    ulong* lms = (ulong*)malloc(sizeof(ulong) * (size_t)(nl * nv + 1));
    for (slong i = 0; i < nl; i++)
        memcpy(lms + i * nv, R->ref.ex + R->ref.eoff[i] * nm, sizeof(ulong) * (size_t)nv);
    slong D = gb_flint_count_standard(lms, nl, nv, WORD(1) << 20);
    free(lms);
    return D;
}

/* The lift with R's reference over the primes after the current one, until a
 * candidate passes (a) and (b).  1 with *Bout (R->ref.ne monic RfPolys in
 * Z); 0 to decline or stop; -2 when the images keep disagreeing with the
 * reference. */
static int rf_lift_basis(RfRun* R, const fmpz_mpoly_ctx_t Z, RfPoly** Bout) {
    slong nc = R->nc, ne = R->ref.ne;
    *Bout = NULL;
    slong* gdn = (slong*)calloc((size_t)(nc + 1), sizeof(slong));
    slong* gdd = (slong*)calloc((size_t)(nc + 1), sizeof(slong));
    int have_deg = 0, mism = 0, cert_tries = 0, res = 0;
    RfLift L;
    rf_lift_init(&L, Z, nc);
    for (int pi = 0; pi < RF_PRIMES && res == 0; pi++) {
        if (R->timed_out || R->failed) break;
        if (pi > 0 && !rf_next_prime(R)) break;
        RfImage img;
        int st = -1;
        for (int attempt = 0; attempt < 3 && st == -1; attempt++) {
            st = rf_prime_image(R, gdn, gdd, &have_deg, &img);
            RF_DBG("[rf] %s prime %d attempt %d: %d\n", R->in.drl ? "homog" : "lex", pi, attempt, st);
        }
        if (st == 0) break;
        if (st == -2) { res = -2; break; }
        if (st < 0) continue;                            /* an unlucky prime */
        if (st == 3 || !L.started) {
            rf_lift_start(&L, &img, R->p);
            mism = 0;
        } else if (!rf_lift_add(&L, &img, R->p)) {
            /* supports differ: this prime, or the lift's, is unlucky; two in
             * a row restart the lift from the newest */
            if (++mism >= 2) { rf_lift_start(&L, &img, R->p); mism = 0; }
            rf_image_clear(&img);
            continue;
        } else mism = 0;
        rf_image_clear(&img);
        if (!rf_lift_reconstruct(&L)) continue;
        RfPoly* B = (RfPoly*)malloc(sizeof(RfPoly) * (size_t)(ne ? ne : 1));
        rf_cand_build(R, &L, B);
        int ab = rf_certify_ab(R, B, ne, Z);
        RF_DBG("[rf] %s candidate at prime %d: certificate %d\n", R->in.drl ? "homog" : "lex", pi, ab);
        if (ab == 1) { *Bout = B; res = 1; break; }
        for (slong i = 0; i < ne; i++) rf_clear(B + i, Z);
        free(B);
        if (ab < 0) { R->timed_out = 1; break; }
        if (++cert_tries >= RF_CERT_TRIES) break;
    }
    rf_lift_clear(&L);
    free(gdn); free(gdd);
    return res;
}

/* The DRL basis of I = <F> over Q(params), CERTIFIED, from the homogeneous
 * ideal K = <F^h> (t the smallest variable): K's DRL basis over Q(params)
 * is lifted the same way and certified by (a) and (b) alone -- for a
 * homogeneous ideal (c) holds by construction: the Hilbert function of K is
 * at most that of its image at the reference point mod p, which has the
 * candidate's leading monomials, and K lies in the candidate's ideal by (b).
 * A DRL basis of K with t last dehomogenises (t = 1) to a DRL basis of I,
 * term order included.  1 with *Hd (*nh monic RfPolys in DRL on the n_main
 * variables, in Z); 0: no answer; -2: the deadline. */
static int rf_homog_basis(GBPoly* const* F, size_t n, int n_main, const fmpz_mpoly_ctx_t Z,
                          RfPoly** Hd, slong* nh) {
    RfRun H;
    rf_run_init(&H, F, n, n_main, 1, UINT64_C(0xD1B54A32D192ED03));
    int res = 0;
    *Hd = NULL; *nh = 0;
    for (int picks = 0; picks < 2 && res == 0; picks++) {
        if (!rf_new_reference(&H)) break;
        RF_DBG("[rf] homog reference: %ld elements, %ld coefficients\n", (long)H.ref.ne, (long)H.nc);
        RfPoly* B = NULL;
        int r = rf_lift_basis(&H, Z, &B);
        if (r == 1) {
            slong ne = H.ref.ne, nm = H.in.nm;
            RfPoly* D = (RfPoly*)malloc(sizeof(RfPoly) * (size_t)(ne ? ne : 1));
            for (slong i = 0; i < ne; i++) {
                rf_init(D + i);
                for (size_t t = 0; t < B[i].n; t++)               /* drop t */
                    rf_push(D + i, B[i].mexp + t * (size_t)nm, B[i].c + t, (int)nm - 1, Z);
                rf_clear(B + i, Z);
            }
            free(B);
            *Hd = D; *nh = ne;
            res = 1;
        }
        if (r != -2) break;
    }
    if (H.timed_out) res = -2;
    rf_run_clear(&H);
    return res;
}

/* Certificate (c') for a candidate B[0..ne) (Lex) of a positive-dimensional
 * ideal: every element reduces to 0 by the certified DRL basis Hd of I, so
 * <B> lies in I.  1, 0, or -1 on the deadline. */
static int rf_certify_in_ideal(const RfPoly* B, slong ne, RfPoly* Hd, slong nh, int nm,
                               const fmpz_mpoly_ctx_t Z) {
    int ok = 1;
    for (slong i = 0; i < ne && ok == 1; i++) {
        if (tc_deadline_passed()) { ok = -1; break; }
        /* B[i] in DRL order: sort its terms */
        size_t n = B[i].n;
        size_t* ord = (size_t*)malloc(sizeof(size_t) * (n ? n : 1));
        for (size_t u = 0; u < n; u++) ord[u] = u;
        for (size_t u = 1; u < n; u++) {
            size_t x = ord[u], j = u;
            while (j > 0 && rf_mcmp(B[i].mexp + ord[j - 1] * (size_t)nm, B[i].mexp + x * (size_t)nm, nm, 1) < 0) {
                ord[j] = ord[j - 1]; j--;
            }
            ord[j] = x;
        }
        RfPoly g; rf_init(&g);
        for (size_t u = 0; u < n; u++) rf_push(&g, B[i].mexp + ord[u] * (size_t)nm, B[i].c + ord[u], nm, Z);
        free(ord);
        rf_reduce(&g, Hd, (size_t)nh, (size_t)nh, nm, 1, Z);
        if (g.n != 0) ok = tc_deadline_passed() ? -1 : 0;
        rf_clear(&g, Z);
    }
    return ok;
}

static GBPoly* rf_one_like(const GBPoly* like) {
    GBPoly* r = gb_poly_new(like->n_vars, like->order, like->elim_pivot);
    if (like->wmat) gb_poly_set_wmat(r, like->wmat);
    int* z = (int*)calloc((size_t)like->n_vars, sizeof(int));
    gb_poly_push_term_si(r, z, 1, 1);
    free(z);
    gb_poly_normalize(r);
    return r;
}

int gb_ratfun_modular(GBPoly* const* F, size_t n, int n_main,
                      GBPoly*** out, size_t* out_n, int* timed_out) {
    *out = NULL; *out_n = 0; *timed_out = 0;
    if (!rf_route_enabled) return 0;
    {
        const char* e = getenv("MATHILDA_GB_RATFUN_MODULAR");
        if (e && strcmp(e, "off") == 0) return 0;
    }
    if (rf_dbg < 0) rf_dbg = getenv("MATHILDA_GB_RATFUN_DEBUG") != NULL;
    const GBPoly* like = NULL;
    for (size_t i = 0; i < n; i++) if (F[i]->n_terms) { like = F[i]; break; }
    if (!like || n_main < 1 || like->n_vars - n_main < 1) return 0;
    for (size_t i = 0; i < n; i++)
        for (size_t t = 0; t < F[i]->n_terms * (size_t)F[i]->n_vars; t++)
            if (F[i]->exps[t] < 0) return 0;

    RfRun R;
    rf_run_init(&R, F, n, n_main, 0, UINT64_C(0x9E3779B97F4A7C15));
    fmpz_mpoly_ctx_t Z;                          /* the parameters, Lex */
    fmpz_mpoly_ctx_init(Z, R.in.np, ORD_LEX);
    ulong pc = (UWORD(1) << 61) + (UWORD(1) << 59);
    GBPoly** G = NULL;
    size_t nG = 0;
    int done = 0, stop = 0;
    /* the certified DRL basis of I, from <F^h>: computed when needed */
    RfPoly* Hd = NULL;
    slong nh = 0;
    int hstat = 0;                               /* 0 not yet, 1 have, -1 none */
    for (int picks = 0; picks < 3 && !done && !stop; picks++) {
        /* the reference shape, its dimension and certificate (c), before
         * any lifting: an ideal it cannot certify costs a few images.  A
         * failure is retried with another reference, since an unlucky one
         * (at points the first images happened to share) shows the same way */
        if (!rf_new_reference(&R)) break;
        slong D = rf_ref_count(&R, n_main);
        RF_DBG("[rf] reference: %ld elements, %ld coefficients, D %ld\n", (long)R.ref.ne, (long)R.nc, (long)D);
        int posdim = D < 0, c = 1;
        if (posdim && picks == 0) continue;      /* a second reference first */
        if (!posdim) {
            c = rf_certify_c_eq(&R, D, &pc);
            rf_in_prime(&R.in, R.mod);           /* (c) used other primes */
            if (c < 0) break;
        }
        if (posdim || c == 2) {
            /* positive-dimensional, or solutions at infinity ((c) has no
             * bound): the certified DRL basis of I from <F^h> instead */
            if (hstat == 0) {
                int h = rf_homog_basis(F, n, n_main, Z, &Hd, &nh);
                if (h == -2) { R.timed_out = 1; break; }
                hstat = h == 1 ? 1 : -1;
            }
            if (hstat != 1) break;
            if (!posdim) {
                /* the dimension: standard monomials of LM(Hd) */
                ulong* lms = (ulong*)malloc(sizeof(ulong) * (size_t)(nh * n_main + 1));
                for (slong i = 0; i < nh; i++)
                    for (int v = 0; v < n_main; v++) lms[i * n_main + v] = (ulong)Hd[i].mexp[v];
                slong Dh = gb_flint_count_standard(lms, nh, n_main, WORD(1) << 20);
                free(lms);
                RF_DBG("[rf] dimension by the homogenised ideal: %ld\n", (long)Dh);
                c = Dh == D;
            }
        }
        if (c != 1) continue;
        if (D == 0) {                            /* the unit ideal, proven */
            G = (GBPoly**)malloc(sizeof(GBPoly*));
            G[0] = rf_one_like(like);
            nG = 1; done = 1;
            break;
        }
        RfPoly* B = NULL;
        int r = rf_lift_basis(&R, Z, &B);
        if (r == 1 && posdim) {
            /* (c'): the candidate lies in I */
            int m = rf_certify_in_ideal(B, R.ref.ne, Hd, nh, n_main, Z);
            RF_DBG("[rf] candidate in the ideal: %d\n", m);
            if (m < 0) R.timed_out = 1;
            if (m != 1) {
                for (slong i = 0; i < R.ref.ne; i++) rf_clear(B + i, Z);
                free(B);
                r = 0;
            }
        }
        if (r == 1) {
            G = (GBPoly**)malloc(sizeof(GBPoly*) * (size_t)R.ref.ne);
            for (slong i = 0; i < R.ref.ne; i++) {
                G[i] = rf_to_gbpoly(B + i, like, n_main, Z);
                rf_clear(B + i, Z);
            }
            free(B);
            nG = (size_t)R.ref.ne;
            done = 1;
        } else if (r != -2) stop = 1;
    }
    for (slong i = 0; i < nh; i++) rf_clear(Hd + i, Z);
    free(Hd);
    *timed_out = R.timed_out || tc_deadline_passed();
    rf_run_clear(&R);
    fmpz_mpoly_ctx_clear(Z);
    if (*timed_out && done) { gb_basis_free(G, nG); done = 0; }
    if (!done) return 0;
    rf_route_hits++;
    *out = G;
    *out_n = nG;
    return 1;
}

#else  /* !USE_FLINT */

int gb_ratfun_autoreduce(GBPoly** G, size_t* nG, int n_main) {
    (void)G; (void)nG; (void)n_main; return 0;
}
int gb_ratfun_modular(GBPoly* const* F, size_t n, int n_main,
                      GBPoly*** out, size_t* out_n, int* timed_out) {
    (void)F; (void)n; (void)n_main; *out = NULL; *out_n = 0; *timed_out = 0; return 0;
}
long gb_ratfun_modular_route(int on) { (void)on; return 0; }
void gb_ratfun_force_points(const int64_t* point, int np, int skip, int count) {
    (void)point; (void)np; (void)skip; (void)count;
}

#endif /* USE_FLINT */
