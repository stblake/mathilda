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
 * tolerance a candidate must meet.
 *
 *   1. Normalise.  w = x, or w = 1/x when |x| < 1 (the reversed polynomial has
 *      the same coefficients, so recognising 1/x costs nothing extra and keeps
 *      every power of w at least 1).  When |w| >= 32 it is scaled by an exact
 *      power of two into [1, 2).  Relative error is preserved by both maps.
 *   2. Degree 1 (real x only): the simplest rational in the interval
 *      x (1 +- tol) (FLINT's fmpq_simplest_between; continued fractions).
 *   3. Degree D = 2, 3, ..., then a geometric schedule up to the limit:
 *      FLINT's L^2 lattice reduction (fmpz_lll) on the rows
 *          e_i | round(2^s Re w^i) | round(2^s Im w^i),   i = 0..D,
 *      with s = p - 2 - D log2|w| (so the rounding noise of the scaled powers
 *      stays below one unit).  The first reduced row is a polynomial P with
 *      P(w) ~ 0.  P is factored, and an irreducible factor whose root lies in
 *      the tolerance ball around w is certified (existence and uniqueness, by
 *      FLINT's Krawczyk test) and becomes an exact qqbar; the normalisation of
 *      step 1 is undone exactly (qqbar_mul_2exp_si, qqbar_inv).
 *   4. Each candidate's cost is the size of its minimal polynomial,
 *      sum_i log2(1 + |c_i|), plus DegreeCost * degree.  A generic (non-
 *      algebraic) number gives a lattice vector whose cost is about s; a
 *      genuine low-height algebraic number costs far less.  The first candidate
 *      (in degree order) whose cost is at most min(0.6 s, s - 10) is returned
 *      -- "the first whose description has a small number of bits".  When none
 *      qualifies, the cheapest valid candidate seen is returned, so the
 *      function always answers for a finite number.
 *
 * A degree-D search also finds every algebraic number of lower degree (the
 * factor step isolates it), which is what makes the geometric degree schedule
 * (1..8, 10, 12, 16, 20, 24, 32, 40, 48, 64, ...) sound: the work across
 * degrees is bounded by a constant times the final LLL instead of growing
 * quadratically with the degree limit.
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

/* log2(1 + |c|), accurate enough for a cost (no overflow for huge c). */
static double ra_coeff_bits(const fmpz_t c) {
    if (fmpz_is_zero(c)) return 0.0;
    if (fmpz_bits(c) <= 52) return log2(1.0 + fabs(fmpz_get_d(c)));
    slong e;
    double m = fmpz_get_d_2exp(&e, c);
    return (double)e + log2(fabs(m));
}

/* Cost of an algebraic number: the size of its minimal polynomial in bits,
 * plus dc bits per unit of degree. */
static double ra_cost(const qqbar_t a, double dc) {
    const fmpz_poly_struct* P = QQBAR_POLY(a);
    double s = 0.0;
    for (slong i = 0; i < fmpz_poly_length(P); i++) s += ra_coeff_bits(P->coeffs + i);
    return s + dc * (double)qqbar_degree(a);
}

/* The best candidate seen so far. */
typedef struct {
    qqbar_t val;
    double cost;
    int have;
} RABest;

static void ra_offer(RABest* b, const qqbar_t a, double cost) {
    if (!b->have || cost < b->cost) {
        qqbar_set(b->val, a);
        b->cost = cost;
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

/* Recognise the (point) number z of nominal precision p bits, stored in a
 * mantissa of W >= p bits.  The tolerance is set by p; the lattice scale by W,
 * because the guard bits of an MPFR value computed by N are accurate and every
 * extra bit lets the reduction see a relation of larger height (a spurious
 * vector is still rejected by the p-bit tolerance).  maxdeg is the degree
 * limit, dc the per-degree cost.  Returns an Expr, or NULL. */
static Expr* ra_recognise(const acb_t z, slong p, slong W, slong maxdeg, double dc) {
    if (acb_is_zero(z)) return expr_new_integer(0);

    const int real = arb_is_zero(acb_imagref(z));
    const slong tolbits = p - 4 - p / 8;            /* relative tolerance */
    const slong wp = W + 64;                        /* working precision  */
    Expr* out = NULL;

    acb_t w, ball, pw, t;
    arb_t a;
    acb_init(w); acb_init(ball); acb_init(pw); acb_init(t);
    arb_init(a);

    RABest best;
    qqbar_init(best.val);
    best.have = 0;
    best.cost = 0.0;
    qqbar_t cand, mapped;
    qqbar_init(cand); qqbar_init(mapped);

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

    /* the tolerance ball around w: relative radius 2^-tolbits */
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

    /* ---- 2. degree 1: the simplest rational in z (1 +- tol) ---- */
    if (real) {
        arf_t lo, hi, d;
        fmpq_t ql, qh, q;
        arf_init(lo); arf_init(hi); arf_init(d);
        fmpq_init(ql); fmpq_init(qh); fmpq_init(q);
        arf_abs(d, arb_midref(acb_realref(z)));
        arf_mul_2exp_si(d, d, -tolbits);
        arf_sub(lo, arb_midref(acb_realref(z)), d, ARF_PREC_EXACT, ARF_RND_DOWN);
        arf_add(hi, arb_midref(acb_realref(z)), d, ARF_PREC_EXACT, ARF_RND_DOWN);
        arf_get_fmpq(ql, lo);
        arf_get_fmpq(qh, hi);
        fmpq_simplest_between(q, ql, qh);
        /* Past 2^p every number in the interval is an integer and they all cost
         * the same; the simplest one is merely the smallest.  Take the input's
         * own (integer) value instead: 1.*^20 is 10^20, not 10^20 - 113682. */
        if (fmpz_is_one(fmpq_denref(q)) && arf_is_int(arb_midref(acb_realref(z))))
            arf_get_fmpq(q, arb_midref(acb_realref(z)));
        /* Likewise below 2^-p: every 1/k in the interval costs the same, so
         * take k = Round[1/x] rather than the smallest k. */
        else if (fmpz_is_pm1(fmpq_numref(q)) && fmpz_bits(fmpq_denref(q)) > (flint_bitcnt_t)p) {
            arb_t inv;
            arb_init(inv);
            arb_inv(inv, acb_realref(z), wp);
            arf_get_fmpz(fmpq_denref(q), arb_midref(inv), ARF_RND_NEAR);
            if (fmpz_sgn(fmpq_denref(q)) < 0) fmpz_neg(fmpq_denref(q), fmpq_denref(q));
            arb_clear(inv);
        }
        qqbar_set_fmpq(cand, q);
        double c = ra_cost(cand, dc);
        ra_offer(&best, cand, c);
        double s1 = (double)tolbits;
        int accept = c <= fmin(0.6 * s1, s1 - 10.0);
        arf_clear(lo); arf_clear(hi); arf_clear(d);
        fmpq_clear(ql); fmpq_clear(qh); fmpq_clear(q);
        if (accept || maxdeg <= 1) goto done;
    }

    /* ---- 3. lattice reduction at degree 2, 3, ... ---- */
    {
        fmpz_lll_t fl;
        fmpz_lll_context_init(fl, 0.99, 0.51, Z_BASIS, APPROX);
        fmpz_poly_t P, f;
        fmpz_poly_factor_t fac;
        fmpz_poly_init(P); fmpz_poly_init(f);
        slong D = 2;
        for (;;) {
            if (D > maxdeg) D = maxdeg;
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

            int accept = 0;
            if (fmpz_poly_degree(P) >= 1) {
                fmpz_poly_factor_init(fac);
                fmpz_poly_factor(fac, P);
                double thr = fmin(0.6 * (double)s, (double)s - 10.0);
                for (slong k = 0; k < fac->num; k++) {
                    fmpz_poly_struct* g = fac->p + k;
                    if (fmpz_poly_degree(g) < 1) continue;
                    fmpz_poly_primitive_part(f, g);
                    if (fmpz_sgn(fmpz_poly_lead(f)) < 0) fmpz_poly_neg(f, f);
                    if (!ra_root_in_ball(cand, f, ball, real, wp)) continue;
                    ra_unmap(mapped, cand, shift, inv);
                    double c = ra_cost(mapped, dc);
                    ra_offer(&best, mapped, c);
                    if (c <= thr) accept = 1;
                }
                fmpz_poly_factor_clear(fac);
            }
            if (accept) {
                /* the cheapest of the accepted candidates is in best */
                break;
            }
            if (D >= maxdeg) break;
            D = ra_next_degree(D);
        }
        fmpz_poly_clear(P); fmpz_poly_clear(f);
    }

done:
    if (best.have) out = flint_qqbar_get_expr(best.val);
    qqbar_clear(cand); qqbar_clear(mapped); qqbar_clear(best.val);
    acb_clear(w); acb_clear(ball); acb_clear(pw); acb_clear(t);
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
        "to its precision, taking the first (lowest-degree) one whose minimal "
        "polynomial is small. RootApproximant[x, n] restricts the degree to at "
        "most n. Higher input precision recovers higher-degree numbers. Exact "
        "rationals are returned unchanged; other exact numeric input is "
        "approximated at machine precision. Works for real and complex x; "
        "Listable. Option: Method -> {\"DegreeCost\" -> c} adds c bits of cost "
        "per degree, favouring lower-degree answers.");
}
