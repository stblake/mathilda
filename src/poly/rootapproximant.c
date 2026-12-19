/* Mathilda — RootApproximant: recognise an approximate number as an algebraic
 * number.
 *
 *   RootApproximant[x]      the "simplest" algebraic number close to x
 *   RootApproximant[x, n]   the same, restricted to degree at most n
 *   Method -> {"DegreeCost" -> c}   add c bits of cost per unit of degree
 *
 * ALGORITHM
 *
 * Let p be the precision of x in bits (53 for a machine number, the nominal
 * precision of an MPFR number) and tol = 2^-(p - 4 - p/8) the relative
 * tolerance a candidate must meet to be considered at all.
 *
 *   1. Normalise.  w = x, or w = 1/x when |x| < 1 (the reversed polynomial has
 *      the same coefficients, so recognising 1/x costs nothing extra and keeps
 *      every power of w at least 1).  When |w| >= 32 it is scaled by an exact
 *      power of two into [1, 2).  Relative error is preserved by both maps.
 *   2. Degree 1 (real x only): every continued-fraction convergent of x that
 *      lies in the tolerance ball (the convergents are the best rational
 *      approximations, so the most significant rational is among them).
 *   3. Degree D = 2, 3, ..., then a geometric schedule up to the limit:
 *      FLINT's L^2 lattice reduction (fmpz_lll) on the rows
 *          e_i | round(2^s Re w^i) | round(2^s Im w^i),   i = 0..D,
 *      with s = W - 2 - D log2|w| (so the rounding noise of the scaled powers
 *      stays below one unit).  The first reduced row is a polynomial P with
 *      P(w) ~ 0.  P is factored, and an irreducible factor whose root lies in
 *      the tolerance ball around w is certified (existence and uniqueness, by
 *      FLINT's Krawczyk test) and becomes an exact qqbar; the normalisation of
 *      step 1 is undone exactly (qqbar_mul_2exp_si, qqbar_inv).
 *   4. Every candidate is scored for significance (below), and the most
 *      significant acceptable one is returned, the lower degree on a tie.  When
 *      none is acceptable the answer is the plain rational: the simplest
 *      rational (Gaussian rational for complex x) within |x| 2^-p of x, which
 *      reproduces x to its full precision.
 *
 * A degree-D search also finds every algebraic number of lower degree (the
 * factor step isolates it), which is what makes the geometric degree schedule
 * (1..8, 10, 12, 16, 20, 24, 32, 40, 48, 64, ...) sound: the work across
 * degrees is bounded by a constant times the final LLL instead of growing
 * quadratically with the degree limit.  The scan stops early once no candidate
 * of the next degree could outscore the accepted one (its score is bounded by
 * dims p - 2 - dc D - T(D), which falls with D).
 *
 * SELECTION: SIGNIFICANCE, NOT DEGREE ORDER
 *
 * For a candidate a of degree D with minimal polynomial sum c_i t^i:
 *     agreement    A = -log2(|a - x| / |x|), capped at p (bits beyond the
 *                      input's precision are not information);
 *     description  B = sum_i log2(1 + |c_i|);
 *     score          = dims A - B - dc D - T(D),
 * with dims = 1 for real x and 2 for complex x (a complex coincidence has to
 * match two real coordinates, so its chance falls as eps^2), dc the DegreeCost
 * option (default 0), and T(D) the threshold below.  A candidate is acceptable
 * when score >= 0.
 *
 * Why the excess dims A - B is the right statistic.  There are about 2^B
 * integer polynomials of description B, so by pigeonhole (Dirichlet) some of
 * them have a root within 2^-B of any x: a coincidental candidate has
 * A ~ B, and a candidate with A >> B is a relation the data supports.  For
 * rationals this is exact: a convergent h/k has |x - h/k| ~ 1/(k^2 a_{k+1}),
 * so its excess is log2 of the next partial quotient, whose distribution
 * (Gauss-Kuzmin, P(a >= 2^e) ~ 1.44 2^-e) is the null.  For a lattice vector
 * the excess is the log-deficit of its D + 1 coefficients below the vector
 * norm -- each coefficient of a short vector falls short of the norm by a
 * roughly constant number of bits -- so the chance level grows linearly in D
 * and its spread like sqrt(D + 1).
 *
 * The threshold is that chance level, plus its spread, plus a margin:
 *     T(1) = 1.5 + log2(#convergents in the ball) + 2 sqrt(2) + 4
 *     T(D) = slope D + 2 sqrt(D + 1) + 4,   slope 3 (real), 3.5 (complex).
 * 1.5 bits is the mean of log2 a_k (log2 of Khinchin's constant 2.69), and the
 * log2 term pays for looking at several convergents.  The slopes are measured:
 * over 400 random machine reals the median excess of the reduced vector is
 * 5.9, 8.5, 11.5, 13.6, 15.9, 17.7, 19.6 bits at D = 2..8 (~2.5 D + 1), over
 * 300 random complex numbers ~2.9 D; the slope is set half a bit above that
 * because the tail widens with D.  With these constants about 3.5% of random
 * machine reals, 1.3% at 30 digits, 2.5% at 100 digits and 2% of random
 * complex numbers are (spuriously) given a non-rational answer, while every
 * quadratic with coefficients of up to 4 digits and every cubic with 2-digit
 * coefficients is recognised at machine precision (3-digit cubics about two
 * times in three).  A 5- or 6-digit quadratic, or a 4-digit cubic, has a
 * description of 47-60 bits: at 53 bits it is indistinguishable from the
 * coincidences every machine number has (a random double has quadratics of
 * height 2^17.7 within an ulp), so it is not recognised there; at 30 digits it
 * is.
 *
 * The answer is the canonical form flint_qqbar_get_expr gives (the same form
 * RootReduce produces): a rational, a quadratic radical expression, or
 * Root[Function[minpoly], k] with the kernel's root order.
 *
 * INPUT CLASSES
 *   - Integer, Rational and exact Gaussian rationals: returned unchanged.
 *   - Other exact numeric input (Pi, Sqrt[2], Root[...], AlgebraicNumber[...]):
 *     a machine-precision approximation is recognised, as the reference does.
 *   - Machine and arbitrary-precision reals and complex numbers: recognised.
 *   - Non-numeric input: unevaluated.  Listable, so lists (packed or not)
 *     thread.  A degree bound that is not a positive integer raises
 *     RootApproximant::intpm.
 *
 * The result is exact and symbolic, so RootApproximant has no machine kernel,
 * no packed fast path and no Compile[] lowering (deliberate; see the audit
 * EXEMPT lists).  Ownership follows the builtin contract.
 */

#include "expr.h"
#include "eval.h"
#include "symtab.h"
#include "sym_names.h"
#include "attr.h"
#include "common.h"
#include "message.h"
#include "numeric.h"
#include "print.h"
#include "flint_qqbar.h"

#include <math.h>
#include <stdlib.h>
#include <string.h>

#ifdef USE_FLINT
#include <flint/flint.h>
#include <flint/fmpz.h>
#include <flint/fmpq.h>
#include <flint/fmpz_mat.h>
#include <flint/fmpz_lll.h>
#include <flint/fmpz_poly.h>
#include <flint/fmpz_poly_factor.h>
#include <flint/arb.h>
#include <flint/acb.h>
#include <flint/qqbar.h>
#include "ac_numeric.h"
#endif

static int ra_head_is(const Expr* e, const char* name) {
    return e && e->type == EXPR_FUNCTION && e->data.function.head &&
           e->data.function.head->type == EXPR_SYMBOL &&
           e->data.function.head->data.symbol.name == name;
}

/* Integer, BigInt or Rational. */
static int ra_is_exact_rational(const Expr* e) {
    return e->type == EXPR_INTEGER || e->type == EXPR_BIGINT ||
           (ra_head_is(e, SYM_Rational) && e->data.function.arg_count == 2);
}

/* An option rule Method -> ... (the only option). */
static int ra_is_option(const Expr* e) {
    return (ra_head_is(e, SYM_Rule) || ra_head_is(e, SYM_RuleDelayed)) &&
           e->data.function.arg_count == 2 &&
           e->data.function.args[0]->type == EXPR_SYMBOL &&
           e->data.function.args[0]->data.symbol.name == SYM_Method;
}

/* Method -> {"DegreeCost" -> c}: the per-degree cost in bits (0 otherwise). */
static double ra_degree_cost(const Expr* opt) {
    const Expr* v = opt->data.function.args[1];
    if (!ra_head_is(v, SYM_List)) return 0.0;
    for (size_t i = 0; i < v->data.function.arg_count; i++) {
        const Expr* r = v->data.function.args[i];
        if (!(ra_head_is(r, SYM_Rule) || ra_head_is(r, SYM_RuleDelayed)) ||
            r->data.function.arg_count != 2) continue;
        const Expr* k = r->data.function.args[0];
        if (k->type != EXPR_STRING || strcmp(k->data.string, "DegreeCost") != 0) continue;
        const Expr* c = r->data.function.args[1];
        if (c->type == EXPR_INTEGER) return (double)c->data.integer;
        if (c->type == EXPR_REAL) return c->data.real;
        if (ra_head_is(c, SYM_Rational) &&
            c->data.function.args[0]->type == EXPR_INTEGER &&
            c->data.function.args[1]->type == EXPR_INTEGER)
            return (double)c->data.function.args[0]->data.integer /
                   (double)c->data.function.args[1]->data.integer;
    }
    return 0.0;
}

#ifdef USE_FLINT

/* The selection constants (bits); see SELECTION in the header. */
#define RA_SLOPE      3.0   /* chance excess per degree, real lattice candidate */
#define RA_SLOPE_C    3.5   /* the same, complex (two residual coordinates) */
#define RA_CF_MEAN    1.5   /* chance excess of one continued-fraction convergent */
#define RA_SPREAD     2.0   /* spread of the chance excess, per sqrt(D + 1) */
#define RA_MARGIN     4.0   /* required margin above the chance level */

/* log2(1 + |c|), accurate enough for a cost (no overflow for huge c). */
static double ra_coeff_bits(const fmpz_t c) {
    if (fmpz_is_zero(c)) return 0.0;
    if (fmpz_bits(c) <= 52) return log2(1.0 + fabs(fmpz_get_d(c)));
    slong e;
    double m = fmpz_get_d_2exp(&e, c);
    return (double)e + log2(fabs(m));
}

/* Description length of an algebraic number: the size of its minimal
 * polynomial in bits, sum_i log2(1 + |c_i|). */
static double ra_desc_bits(const qqbar_t a) {
    const fmpz_poly_struct* P = QQBAR_POLY(a);
    double s = 0.0;
    for (slong i = 0; i < fmpz_poly_length(P); i++) s += ra_coeff_bits(P->coeffs + i);
    return s;
}

/* log2|u| for a nonzero arf, without overflow or underflow of a double. */
static double ra_arf_log2(const arf_t u) {
    arf_t t;
    arf_init(t);
    slong ex = arf_abs_bound_lt_2exp_si(u);          /* |u| < 2^ex */
    arf_mul_2exp_si(t, u, -ex);                      /* |t| in [1/2, 1) */
    double m = fabs(arf_get_d(t, ARF_RND_NEAR));
    arf_clear(t);
    return (double)ex + log2(m);
}

/* Bits of agreement of the candidate a with z: -log2(|a - z| / |z|), from a
 * rigorous upper bound on the relative error, capped at `cap` (the input's
 * precision: agreement beyond it is not information). */
static double ra_agreement(const qqbar_t a, const acb_t z, double cap, slong prec) {
    acb_t t;
    arb_t r, m;
    arf_t u;
    acb_init(t); arb_init(r); arb_init(m); arf_init(u);
    qqbar_get_acb(t, a, prec);
    acb_sub(t, t, z, prec);
    acb_abs(r, t, prec);
    acb_abs(m, z, prec);
    arb_div(r, r, m, prec);
    arb_get_ubound_arf(u, r, prec);
    double A = cap;                                  /* exact agreement */
    if (!arf_is_finite(u)) {
        A = 0.0;                                     /* no usable bound */
    } else if (!arf_is_zero(u)) {
        A = -ra_arf_log2(u);
        if (A > cap) A = cap;
    }
    acb_clear(t); arb_clear(r); arb_clear(m); arf_clear(u);
    return A;
}

/* The acceptance threshold for a candidate of degree D: the chance level
 * (the excess a coincidental candidate reaches, see SELECTION) plus its spread
 * and the margin.  `lookelse` is log2 of the number of candidates of that kind
 * that were examined (the convergents in the ball; 0 for a lattice vector). */
static double ra_threshold(slong D, double lookelse, int dims) {
    double mu = D <= 1 ? RA_CF_MEAN + lookelse
                       : (dims == 1 ? RA_SLOPE : RA_SLOPE_C) * (double)D;
    return mu + RA_SPREAD * sqrt((double)(D + 1)) + RA_MARGIN;
}

/* The best (most significant) candidate seen so far. */
typedef struct {
    qqbar_t val;
    double score;
    slong deg;
    int have;
} RABest;

/* Score a valid candidate a (in the input's coordinates):
 *     score = dims A - B - dc D - threshold(D),
 * and keep it when it is acceptable (score >= 0) and beats the best so far;
 * a tie goes to the lower degree. */
static void ra_offer(RABest* b, const qqbar_t a, const acb_t z, double cap,
                     int dims, double dc, double lookelse, slong prec) {
    slong D = qqbar_degree(a);
    double rest = ra_desc_bits(a) + dc * (double)D + ra_threshold(D, lookelse, dims);
    if ((double)dims * cap - rest < 0.0) return;    /* cannot be acceptable */
    if (b->have && (double)dims * cap - rest < b->score - 1e-9) return;   /* cannot win */
    double score = (double)dims * ra_agreement(a, z, cap, prec) - rest;
    if (score < 0.0) return;
    if (!b->have || score > b->score + 1e-9 ||
        (score >= b->score - 1e-9 && D < b->deg)) {
        qqbar_set(b->val, a);
        b->score = score;
        b->deg = D;
        b->have = 1;
    }
}

/* Undo the normalisation: a = (2^shift b)^(inv ? -1 : 1). */
static void ra_unmap(qqbar_t a, const qqbar_t b, slong shift, int inv) {
    qqbar_mul_2exp_si(a, b, shift);
    if (inv) qqbar_inv(a, a);
}

/* Certify that the irreducible primitive f has exactly one root in `ball`
 * and make it an exact qqbar in `out`.  Returns 1 on success. */
static int ra_root_in_ball(qqbar_t out, const fmpz_poly_t f, const acb_t ball,
                           int real, slong prec) {
    acb_t enc;
    acb_init(enc);
    int ok = _qqbar_validate_existence_uniqueness(enc, f, ball, prec);
    if (ok) {
        if (real) arb_zero(acb_imagref(enc));
        if (real || !arb_contains_zero(acb_imagref(enc))) {
            /* the enclosure isolates the root: build the qqbar directly */
            fmpz_poly_set(QQBAR_POLY(out), f);
            acb_set(QQBAR_ENCLOSURE(out), enc);
        } else {
            /* a root on or near the real axis from a complex ball: let qqbar
             * isolate every root and take the one inside the enclosure */
            slong d = fmpz_poly_degree(f);
            qqbar_ptr rts = _qqbar_vec_init(d);
            qqbar_roots_fmpz_poly(rts, f, QQBAR_ROOTS_IRREDUCIBLE);
            ok = 0;
            for (slong i = 0; i < d && !ok; i++) {
                if (acb_overlaps(QQBAR_ENCLOSURE(rts + i), enc)) {
                    qqbar_set(out, rts + i);
                    ok = 1;
                }
            }
            _qqbar_vec_clear(rts, d);
        }
    }
    acb_clear(enc);
    return ok;
}

/* The next degree of the schedule after D. */
static slong ra_next_degree(slong D) {
    if (D < 8) return D + 1;
    if (D < 12) return D + 2;
    if (D < 24) return D + 4;
    if (D < 48) return D + 8;
    return D + D / 4;
}

/* The simplest rational within the absolute radius 2^rexp of the point x
 * (FLINT's fmpq_simplest_between).  With fix_ends, the two degenerate ends of
 * a real input are made faithful: past 2^p every number in the interval is an
 * integer and they all cost the same, the simplest merely being the smallest,
 * so the input's own integer value is taken instead (1.*^20 is 10^20, not
 * 10^20 - 113682); likewise below 2^-p every 1/k costs the same, and
 * k = Round[1/x] is taken rather than the smallest k. */
static void ra_simplest_rational(fmpq_t q, const arf_t x, slong rexp, int fix_ends,
                                 slong p, slong wp) {
    arf_t lo, hi, d;
    fmpq_t ql, qh;
    arf_init(lo); arf_init(hi); arf_init(d);
    fmpq_init(ql); fmpq_init(qh);
    arf_one(d);
    arf_mul_2exp_si(d, d, rexp);
    arf_sub(lo, x, d, ARF_PREC_EXACT, ARF_RND_DOWN);
    arf_add(hi, x, d, ARF_PREC_EXACT, ARF_RND_DOWN);
    arf_get_fmpq(ql, lo);
    arf_get_fmpq(qh, hi);
    fmpq_simplest_between(q, ql, qh);
    if (fix_ends && fmpz_is_one(fmpq_denref(q)) && arf_is_int(x)) {
        arf_get_fmpq(q, x);
    } else if (fix_ends && fmpz_is_pm1(fmpq_numref(q)) &&
               fmpz_bits(fmpq_denref(q)) > (flint_bitcnt_t)p) {
        arf_t inv;
        arf_init(inv);
        arf_ui_div(inv, 1, x, wp, ARF_RND_NEAR);
        arf_get_fmpz(fmpq_denref(q), inv, ARF_RND_NEAR);
        if (fmpz_sgn(fmpq_denref(q)) < 0) fmpz_neg(fmpq_denref(q), fmpq_denref(q));
        arf_clear(inv);
    }
    arf_clear(lo); arf_clear(hi); arf_clear(d);
    fmpq_clear(ql); fmpq_clear(qh);
}

/* The plain answer, when no candidate is significant: the simplest rational
 * (Gaussian rational for complex z) within |z| 2^-p of z, i.e. agreeing with
 * z to its full precision. */
static void ra_plain_rational(qqbar_t out, const acb_t z, int real, slong p, slong wp) {
    arb_t m;
    fmpq_t q;
    arb_init(m);
    fmpq_init(q);
    acb_abs(m, z, wp);
    slong rexp = arf_abs_bound_lt_2exp_si(arb_midref(m)) - 1 - p;   /* <= |z| 2^-p */
    ra_simplest_rational(q, arb_midref(acb_realref(z)), rexp, real, p, wp);
    qqbar_set_fmpq(out, q);
    if (!real) {
        qqbar_t im;
        qqbar_init(im);
        ra_simplest_rational(q, arb_midref(acb_imagref(z)), rexp, 0, p, wp);
        qqbar_t iu;
        qqbar_init(iu);
        qqbar_i(iu);
        qqbar_set_fmpq(im, q);
        qqbar_mul(im, im, iu);
        qqbar_add(out, out, im);
        qqbar_clear(im); qqbar_clear(iu);
    }
    arb_clear(m);
    fmpq_clear(q);
}

/* Degree 1: the continued-fraction convergents h/k of the real x that lie in
 * the tolerance ball.  The convergents are the best rational approximations,
 * so the most significant rational is among them.  The walk stops once the
 * description exceeds `cap` bits (no rational past that can be significant).
 * The first pass counts the convergents in the ball (the look-elsewhere term
 * of their threshold); the second offers them. */
static void ra_offer_convergents(RABest* best, const acb_t z, const acb_t ballz,
                                 double cap, double dc, slong wp) {
    fmpq_t y, c;
    fmpz_t a, h0, h1, k0, k1, t;
    qqbar_t cand;
    acb_t v;
    fmpq_init(y); fmpq_init(c);
    fmpz_init(a); fmpz_init(h0); fmpz_init(h1); fmpz_init(k0); fmpz_init(k1); fmpz_init(t);
    qqbar_init(cand);
    acb_init(v);
    slong count = 0;
    for (int pass = 0; pass < 2; pass++) {
        double lookelse = count > 1 ? log2((double)count) : 0.0;
        arf_get_fmpq(y, arb_midref(acb_realref(z)));
        fmpz_zero(h0); fmpz_one(h1);                /* h_{-2} = 0, h_{-1} = 1 */
        fmpz_one(k0); fmpz_zero(k1);                /* k_{-2} = 1, k_{-1} = 0 */
        for (;;) {
            fmpz_fdiv_q(a, fmpq_numref(y), fmpq_denref(y));
            fmpz_mul(t, a, h1); fmpz_add(t, t, h0); fmpz_swap(h0, h1); fmpz_swap(h1, t);
            fmpz_mul(t, a, k1); fmpz_add(t, t, k0); fmpz_swap(k0, k1); fmpz_swap(k1, t);
            if (ra_coeff_bits(h1) + ra_coeff_bits(k1) > cap) break;
            fmpz_set(fmpq_numref(c), h1);
            fmpz_set(fmpq_denref(c), k1);
            acb_set_fmpq(v, c, wp);
            if (acb_overlaps(v, ballz)) {
                if (pass == 0) {
                    count++;
                } else {
                    qqbar_set_fmpq(cand, c);
                    ra_offer(best, cand, z, cap, 1, dc, lookelse, wp);
                }
            }
            fmpz_mul(t, a, fmpq_denref(y));
            fmpz_sub(fmpq_numref(y), fmpq_numref(y), t);   /* y <- y - a */
            if (fmpz_is_zero(fmpq_numref(y))) break;
            fmpq_inv(y, y);
        }
        if (count == 0) break;
    }
    fmpq_clear(y); fmpq_clear(c);
    fmpz_clear(a); fmpz_clear(h0); fmpz_clear(h1); fmpz_clear(k0); fmpz_clear(k1); fmpz_clear(t);
    qqbar_clear(cand);
    acb_clear(v);
}

/* Recognise the (point) number z of nominal precision p bits, stored in a
 * mantissa of W >= p bits.  The tolerance and the agreement cap are set by p;
 * the lattice scale by W, because the guard bits of an MPFR value computed by
 * N are accurate and every extra bit lets the reduction see a relation of
 * larger height.  maxdeg is the degree limit, dc the per-degree cost.
 * Returns an Expr, or NULL. */
static Expr* ra_recognise(const acb_t z, slong p, slong W, slong maxdeg, double dc) {
    if (acb_is_zero(z)) return expr_new_integer(0);

    const int real = arb_is_zero(acb_imagref(z));
    if (!real && maxdeg < 2) return NULL;           /* no rational is close */
    const int dims = real ? 1 : 2;                  /* real dimensions matched */
    const slong tolbits = p - 4 - p / 8;            /* relative tolerance */
    const slong wp = W + 64;                        /* working precision  */
    const double cap = (double)p;                   /* agreement cap      */

    acb_t w, ball, ballz, pw, t;
    arb_t a;
    acb_init(w); acb_init(ball); acb_init(ballz); acb_init(pw); acb_init(t);
    arb_init(a);

    RABest best;
    qqbar_init(best.val);
    best.have = 0;
    best.score = 0.0;
    best.deg = 0;
    qqbar_t cand, mapped;
    qqbar_init(cand); qqbar_init(mapped);

    /* the tolerance ball around z: relative radius 2^-tolbits */
    {
        mag_t r;
        mag_init(r);
        acb_get_mag(r, z);
        mag_mul_2exp_si(r, r, -tolbits);
        acb_set(ballz, z);
        arb_add_error_mag(acb_realref(ballz), r);
        if (!real) arb_add_error_mag(acb_imagref(ballz), r);
        mag_clear(r);
    }

    /* ---- 1. normalise ---- */
    acb_abs(a, z, wp);
    int inv = arf_cmpabs_2exp_si(arb_midref(a), 0) < 0;    /* |z| < 1 */
    if (inv) acb_inv(w, z, wp); else acb_set(w, z);
    acb_abs(a, w, wp);
    slong e = arf_abs_bound_lt_2exp_si(arb_midref(a));      /* |w| < 2^e */
    slong shift = 0;
    if (e > 5) {                                            /* |w| >= 32 */
        shift = e - 1;
        acb_mul_2exp_si(w, w, -shift);
        acb_abs(a, w, wp);
    }
    double lg = arf_get_d(arb_midref(a), ARF_RND_NEAR);
    lg = lg > 1.0 ? log2(lg) : 0.0;

    /* the same ball around w */
    {
        mag_t r;
        mag_init(r);
        arb_get_mag(r, a);
        mag_mul_2exp_si(r, r, -tolbits);
        acb_set(ball, w);
        arb_add_error_mag(acb_realref(ball), r);
        if (!real) arb_add_error_mag(acb_imagref(ball), r);
        mag_clear(r);
    }

    /* ---- 2. degree 1: the continued-fraction convergents ---- */
    if (real) ra_offer_convergents(&best, z, ballz, cap, dc, wp);

    /* ---- 3. lattice reduction at degree 2, 3, ..., maxdeg ---- */
    if (maxdeg >= 2) {
        fmpz_lll_t fl;
        fmpz_lll_context_init(fl, 0.99, 0.51, Z_BASIS, APPROX);
        fmpz_poly_t P, f;
        fmpz_poly_factor_t fac;
        fmpz_poly_init(P); fmpz_poly_init(f);
        slong D = 2;
        for (;;) {
            if (D > maxdeg) D = maxdeg;
            /* Stop once no candidate of degree >= D can beat the accepted one:
             * its score is at most dims cap - 2 - dc D - threshold(D) (a
             * minimal polynomial of degree >= 2 has description >= 2 bits),
             * which only falls as D grows (for dc >= 0).  A significant
             * relation of lower degree was already found by its own, smaller
             * reduction, so the later lattices only repeat it. */
            if (best.have && dc >= 0.0 &&
                (double)dims * cap - 2.0 - dc * (double)D - ra_threshold(D, 0.0, dims) <= best.score)
                break;
            slong s = W - 2 - (slong)ceil((double)D * lg);
            if (s < 2 * (D + 1)) break;
            slong ncol = D + 1 + (real ? 1 : 2);
            fmpz_mat_t M;
            fmpz_mat_init(M, D + 1, ncol);
            acb_one(pw);
            slong pwp = wp + (slong)ceil((double)D * lg);
            for (slong i = 0; i <= D; i++) {
                fmpz_one(fmpz_mat_entry(M, i, i));
                acb_mul_2exp_si(t, pw, s);
                arf_get_fmpz(fmpz_mat_entry(M, i, D + 1),
                             arb_midref(acb_realref(t)), ARF_RND_NEAR);
                if (!real)
                    arf_get_fmpz(fmpz_mat_entry(M, i, D + 2),
                                 arb_midref(acb_imagref(t)), ARF_RND_NEAR);
                acb_mul(pw, pw, w, pwp);
            }
            fmpz_lll(M, NULL, fl);

            fmpz_poly_zero(P);
            for (slong i = 0; i <= D; i++)
                fmpz_poly_set_coeff_fmpz(P, i, fmpz_mat_entry(M, 0, i));
            fmpz_mat_clear(M);

            if (fmpz_poly_degree(P) >= 1) {
                fmpz_poly_factor_init(fac);
                fmpz_poly_factor(fac, P);
                for (slong k = 0; k < fac->num; k++) {
                    fmpz_poly_struct* g = fac->p + k;
                    if (fmpz_poly_degree(g) < 1) continue;
                    fmpz_poly_primitive_part(f, g);
                    if (fmpz_sgn(fmpz_poly_lead(f)) < 0) fmpz_poly_neg(f, f);
                    if (!ra_root_in_ball(cand, f, ball, real, wp)) continue;
                    ra_unmap(mapped, cand, shift, inv);
                    ra_offer(&best, mapped, z, cap, dims, dc, 0.0, wp);
                }
                fmpz_poly_factor_clear(fac);
            }
            if (D >= maxdeg) break;
            D = ra_next_degree(D);
        }
        fmpz_poly_clear(P); fmpz_poly_clear(f);
    }

    /* ---- 4. select: the most significant candidate, else the plain rational ---- */
    if (!best.have) ra_plain_rational(best.val, z, real, p, wp);
    Expr* out = flint_qqbar_get_expr(best.val);

    qqbar_clear(cand); qqbar_clear(mapped); qqbar_clear(best.val);
    acb_clear(w); acb_clear(ball); acb_clear(ballz); acb_clear(pw); acb_clear(t);
    arb_clear(a);
    return out;
}

#endif /* USE_FLINT */

/* RootApproximant[x], RootApproximant[x, n], with Method -> {...}. */
static Expr* builtin_rootapproximant(Expr* res) {
    size_t argc = res->data.function.arg_count;
    size_t npos = argc;
    double dc = 0.0;
    while (npos > 0 && ra_is_option(res->data.function.args[npos - 1])) {
        dc = ra_degree_cost(res->data.function.args[npos - 1]);
        npos--;
    }
    if (npos < 1 || npos > 2) return builtin_arg_error("RootApproximant", npos, 1, 2);

    const Expr* x = res->data.function.args[0];
    int64_t nmax = 0;                         /* 0 = the precision-driven default */
    if (npos == 2) {
        const Expr* n = res->data.function.args[1];
        if (n->type == EXPR_INTEGER && n->data.integer >= 1) {
            nmax = n->data.integer;
        } else if (n->type == EXPR_BIGINT && mpz_sgn(n->data.bigint) > 0) {
            nmax = INT64_MAX;
        } else {
            char* s = expr_to_string(res);
            mth_message("RootApproximant", "intpm",
                        "Positive integer expected at position 2 in %s.", s);
            free(s);
            return NULL;
        }
    }

    /* Exact rationals (and exact Gaussian rationals) are their own answer. */
    if (ra_is_exact_rational(x) ||
        (ra_head_is(x, SYM_Complex) && x->data.function.arg_count == 2 &&
         ra_is_exact_rational(x->data.function.args[0]) &&
         ra_is_exact_rational(x->data.function.args[1]))) {
        Expr* r = res->data.function.args[0];
        res->data.function.args[0] = NULL;
        return r;
    }

#ifdef USE_FLINT
    /* Other exact numeric input is approximated at machine precision. */
    Expr* num = NULL;
    const Expr* v = x;
    if (!arg_is_inexact(x)) {
        num = numericalize_machine_unplanned(x);
        v = num;
    }

    acb_t z;
    acb_init(z);
    slong width = 0;
    Expr* out = NULL;
    if (ac_expr_to_acb(z, v, 128, &width) && width > 0 && acb_is_finite(z)) {
        slong p = (slong)numeric_width_precision_bits((long)width);
        if (p < 16) p = 16;
        slong W = width > p ? (slong)width : p;
        slong maxdeg;
        if (nmax > 0) maxdeg = nmax > 100000 ? 100000 : (slong)nmax;
        else {
            maxdeg = W / 6;
            if (maxdeg < 2) maxdeg = 2;
            if (maxdeg > 64) maxdeg = 64;
        }
        out = ra_recognise(z, p, W, maxdeg, dc);
    }
    acb_clear(z);
    if (num) expr_free(num);
    return out ? eval_and_free(out) : NULL;
#else
    (void)nmax; (void)dc;
    return NULL;
#endif
}

void rootapproximant_init(void) {
    symtab_add_builtin("RootApproximant", builtin_rootapproximant);
    symtab_get_def("RootApproximant")->attributes |= ATTR_LISTABLE | ATTR_PROTECTED;

    /* Options[RootApproximant] = {Method -> Automatic}. */
    Expr* rule = expr_new_function(expr_new_symbol(SYM_Rule),
        (Expr*[]){ expr_new_symbol(SYM_Method), expr_new_symbol(SYM_Automatic) }, 2);
    symtab_set_options("RootApproximant",
        expr_new_function(expr_new_symbol(SYM_List), (Expr*[]){ rule }, 1));

    symtab_set_docstring("RootApproximant",
        "RootApproximant[x] gives an algebraic number -- a rational, a quadratic "
        "radical or a Root object -- whose value matches the approximate number x "
        "to its precision, choosing the candidate whose agreement with x most "
        "exceeds the size of its minimal polynomial (lower degree on a tie); when "
        "no candidate beats coincidence, the simplest rational that reproduces x "
        "to its full precision. RootApproximant[x, n] restricts the degree to at "
        "most n. Higher input precision recovers higher-degree numbers. Exact "
        "rationals are returned unchanged; other exact numeric input is "
        "approximated at machine precision. Works for real and complex x; "
        "Listable. Option: Method -> {\"DegreeCost\" -> c} adds c bits of cost "
        "per degree, favouring lower-degree answers.");
}
