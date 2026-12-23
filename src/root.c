/* root.c
 *
 * Mathematica-style symbolic Root and RootSum.  See root.h for the
 * representation contract.  Both heads are held forms — the C
 * builtins below intentionally return NULL for every input so the
 * evaluator leaves the call exactly as the caller wrote it.  The
 * useful work happens elsewhere:
 *
 *   - src/deriv.c   — D[RootSum[f1, f2], x] threads through the body.
 *   - src/intrat.c  — NaiveLogPart constructs RootSum nodes when the
 *                     LRT log part has no closed-form real expression.
 *
 * Splitting this module out of intrat.c keeps the held-symbolic
 * machinery available to any future caller (e.g. Solve, Reduce,
 * factorisation over algebraic extensions) that needs to name the
 * roots of a polynomial without committing to a radical form.
 */

#include "root.h"
#include "common.h"
#include "expr.h"
#include "symtab.h"
#include "attr.h"
#include "eval.h"
#include "sym_names.h"
#include "internal.h"
#include "poly.h"    /* get_degree_poly */
#include "root_trans.h"
#include "arithmetic.h"   /* is_rational_like: the radical form of a quadratic Root */
#include "root_numeric.h" /* root_numericalize: selects a rational root by value */
#include <math.h>
#include "message.h"
#include "print.h"
#include "nfrat.h"           /* nfrat_radical_normal_form_in */
#include "simp_constfield.h" /* the constant field as a tower */

#include <stdlib.h>
#include <string.h>

#ifdef USE_FLINT
#include <gmp.h>
#include <flint/flint.h>
#include <flint/fmpz.h>
#include <flint/fmpq.h>
#include <flint/fmpz_poly.h>
#include <flint/fmpz_poly_factor.h>
#include <flint/arb.h>
#include <flint/acb.h>
#include <flint/arb_fmpz_poly.h>
#endif

static Expr* rootsum_radical_field_form(const Expr* q);

/* Held builtin: the evaluator already left the call unevaluated by the time
 * we get here.  Only canonical forms are computed (the transcendental x0, the
 * sign of the polynomial form); NULL preserves the input verbatim. */
static Expr* subst_slot1(const Expr* e, const Expr* replacement);   /* fwd */
static Expr* rootsum_slot_form(const Expr* f);                      /* fwd */

/* True when Variables[body] is {t}: a polynomial in t with numeric
 * coefficients, whose degree is the number of its roots. */
static bool root_only_variable(const Expr* body, const Expr* t) {
    Expr* v = eval_and_free(expr_new_function(expr_new_symbol(SYM_Variables),
                  (Expr*[]){ expr_copy((Expr*)body) }, 1));
    bool ok = v && head_is(v, SYM_List) && v->data.function.arg_count == 1 &&
              expr_eq(v->data.function.args[0], t);
    if (v) expr_free(v);
    return ok;
}

#ifdef USE_FLINT
/* Is the rational q (an exact root of the integer polynomial p) the k-th root
 * of p in Root's order -- the real roots ascending, counted with
 * multiplicity, before every non-real root?  Decided exactly:
 *     below(q) < k <= below(q) + mult(q)
 * with below(q) the number of real roots strictly below q, with multiplicity.
 * p is factored over Z; mult(q) is the exponent of the linear factor
 * vanishing at q, and each other irreducible factor f (squarefree, q not a
 * root of it) has its roots isolated by arb_fmpz_poly_complex_roots -- real
 * roots come with an exactly zero imaginary part -- and each real root ball
 * compared with q, raising the precision until every comparison is decided.
 * Returns 1 (q is Root[p, k]), 0 (it is not) or -1 (undecided at the
 * 16384-bit cap: the caller must not accept q). */
static int root_rational_index_exact(const fmpz_poly_t p, const fmpq_t q, int64_t k) {
    fmpz_poly_factor_t fac;
    fmpz_poly_factor_init(fac);
    fmpz_poly_factor(fac, p);
    int64_t below = 0, mult = 0;
    int verdict = 1;
    fmpz_t v; fmpz_init(v);
    for (slong i = 0; i < fac->num && verdict == 1; i++) {
        const fmpz_poly_struct* f = fac->p + i;
        int64_t e = (int64_t)fac->exp[i];
        slong d = fmpz_poly_degree(f);
        if (d < 1) continue;
        if (d == 1) {
            /* a t + b vanishes at qn/qd iff a qn + b qd == 0 */
            fmpz_mul(v, f->coeffs + 1, fmpq_numref(q));
            fmpz_addmul(v, f->coeffs + 0, fmpq_denref(q));
            if (fmpz_is_zero(v)) { mult += e; continue; }
        }
        acb_ptr roots = _acb_vec_init(d);
        arb_t qb; arb_init(qb);
        int64_t n_below = -1;
        for (slong prec = 128; prec <= 16384 && n_below < 0; prec *= 2) {
            arb_fmpz_poly_complex_roots(roots, f, 0, prec);
            arb_set_fmpq(qb, q, prec + 32);
            int64_t cnt = 0;
            bool decided = true;
            for (slong j = 0; j < d && decided; j++) {
                if (!arb_is_zero(acb_imagref(roots + j))) continue;   /* non-real */
                if (arb_lt(acb_realref(roots + j), qb)) cnt++;
                else if (!arb_gt(acb_realref(roots + j), qb)) decided = false;
            }
            if (decided) n_below = cnt;
        }
        arb_clear(qb);
        _acb_vec_clear(roots, d);
        if (n_below < 0) verdict = -1;
        else below += e * n_below;
    }
    fmpz_clear(v);
    fmpz_poly_factor_clear(fac);
    if (verdict < 0) return -1;
    return (mult >= 1 && below < k && k <= below + mult) ? 1 : 0;
}
#endif

static Expr* builtin_root(Expr* res) {
    /* Transcendental form Root[{f, x0}]: certify that f has a unique simple
     * root next to x0 and canonicalise x0 to the nearest machine number of
     * that root (Mathematica refines x0 the same way); an x0 that is not at a
     * root is Root::invrt and stays unevaluated.  The polynomial form is held
     * verbatim. */
    if (res->data.function.arg_count == 1) {
        bool invalid = false;
        Expr* canon = root_trans_canonicalize(res, &invalid);
        if (invalid) {
            Expr* l = res->data.function.args[0];
            char* x0 = expr_to_string(l->data.function.args[1]);
            char* fn = expr_to_string(l->data.function.args[0]);
            mth_message("Root", "invrt", "%s is not equal to a root of %s.",
                        x0 ? x0 : "?", fn ? fn : "?");
            free(x0); free(fn);
        }
        return canon;
    }
    /* Polynomial form Root[f, k (, 0)]: the reference keeps f with a positive
     * leading coefficient -- Root[-#^3 - 2 # + 1 &, 1] is
     * Root[-1 + 2 #1 + #1^3 &, 1] -- which leaves the roots and their index
     * unchanged. A non-numeric leading coefficient is left alone. */
    if (res->data.function.arg_count >= 2) {
        Expr* fn = res->data.function.args[0];
        /* Root[Function[v, p(v)], k] and Root[Function[{v}, p(v)], k] are the
         * slot form Root[p(#1) &, k]: the parameter's name is immaterial.  Kept
         * named, no reader of Root (its numerics, the index check below) saw a
         * polynomial, so the object never numericalised and PossibleZeroQ could
         * not sample it. */
        Expr* slot_fn = rootsum_slot_form(fn);
        if (slot_fn) {
            size_t n = res->data.function.arg_count;
            Expr** a = malloc(sizeof(Expr*) * n);
            a[0] = slot_fn;
            for (size_t i = 1; i < n; i++) a[i] = expr_copy(res->data.function.args[i]);
            Expr* out = expr_new_function(expr_new_symbol(SYM_Root), a, n);
            free(a);
            return out;
        }
        if (fn->type != EXPR_FUNCTION || fn->data.function.head->type != EXPR_SYMBOL ||
            fn->data.function.head->data.symbol.name != SYM_Function ||
            fn->data.function.arg_count != 1)
            return NULL;
        Expr* t = expr_new_symbol("Root`Private`t");
        Expr* body = subst_slot1(fn->data.function.args[0], t);
        Expr* deg = eval_and_free(expr_new_function(expr_new_symbol(SYM_Exponent),
                        (Expr*[]){ expr_copy(body), expr_copy(t) }, 2));
        Expr* lc = (deg && deg->type == EXPR_INTEGER && deg->data.integer >= 1)
            ? eval_and_free(expr_new_function(expr_new_symbol(SYM_Coefficient),
                  (Expr*[]){ expr_copy(body), expr_copy(t), expr_copy(deg) }, 3))
            : NULL;
        /* Root#3: the index of Root[f, k] must be an integer in 1..deg f.  It
         * is checked once, here, where Root is formed: the numeric paths that
         * used to report it ran several times per evaluation. */
        if (lc && deg && deg->type == EXPR_INTEGER && res->data.function.arg_count == 2) {
            Expr* kx = res->data.function.args[1];
            bool numeric_k = kx->type == EXPR_INTEGER || kx->type == EXPR_BIGINT ||
                             kx->type == EXPR_REAL || head_is(kx, SYM_Rational);
            bool ok = kx->type == EXPR_INTEGER && kx->data.integer >= 1 &&
                      kx->data.integer <= deg->data.integer;
            if (numeric_k && !ok && root_only_variable(body, t)) {
                char* ks = expr_to_string(kx);
                mth_message("Root", "indx", "Index %s should be a machine-size integer "
                            "between 1 and %lld.", ks ? ks : "?", (long long)deg->data.integer);
                free(ks);
                expr_free(lc); expr_free(deg); expr_free(body); expr_free(t);
                return NULL;
            }
        }
        /* A linear or quadratic polynomial with rational coefficients: the
         * root in radicals, as the reference gives it (audit Root#2):
         * Root[# - 3 &, 1] is 3, Root[#^2 - 2 &, 1] is -Sqrt[2],
         * Root[#^2 + 1 &, 1] is -I.  Roots are ordered as Root orders them:
         * the real roots ascending, a conjugate pair with the negative
         * imaginary part first. */
        if (lc && deg && deg->type == EXPR_INTEGER &&
            (deg->data.integer == 1 || deg->data.integer == 2) &&
            res->data.function.arg_count == 2 &&
            res->data.function.args[1]->type == EXPR_INTEGER) {
            int64_t d = deg->data.integer, k = res->data.function.args[1]->data.integer;
            Expr* c[3] = { NULL, NULL, NULL };
            bool rat = true;
            for (int64_t j = 0; j <= d; j++) {
                c[j] = eval_and_free(expr_new_function(expr_new_symbol(SYM_Coefficient),
                           (Expr*[]){ expr_copy(body), expr_copy(t), expr_new_integer(j) }, 3));
                if (!c[j] || !is_rational_like(c[j])) rat = false;
            }
            Expr* out = NULL;
            if (rat && k >= 1 && k <= d) {
                if (d == 1) {
                    out = eval_and_free(expr_new_function(expr_new_symbol(SYM_Times),
                              (Expr*[]){ expr_new_integer(-1), expr_copy(c[0]),
                                         expr_new_function(expr_new_symbol(SYM_Power),
                                             (Expr*[]){ expr_copy(c[1]), expr_new_integer(-1) }, 2) }, 3));
                } else {
                    /* disc = c1^2 - 4 c2 c0; roots (-c1 -+ Sqrt[disc]) / (2 c2) */
                    Expr* disc = eval_and_free(expr_new_function(expr_new_symbol(SYM_Plus),
                        (Expr*[]){ expr_new_function(expr_new_symbol(SYM_Power),
                                       (Expr*[]){ expr_copy(c[1]), expr_new_integer(2) }, 2),
                                   expr_new_function(expr_new_symbol(SYM_Times),
                                       (Expr*[]){ expr_new_integer(-4), expr_copy(c[2]),
                                                  expr_copy(c[0]) }, 3) }, 2));
                    int sgn_lc = 1;
                    if ((c[2]->type == EXPR_INTEGER && c[2]->data.integer < 0) ||
                        (c[2]->type == EXPR_BIGINT && mpz_sgn(c[2]->data.bigint) < 0) ||
                        (c[2]->type == EXPR_FUNCTION && expr_is_integer_like(c[2]->data.function.args[0]) &&
                         ((c[2]->data.function.args[0]->type == EXPR_INTEGER &&
                           c[2]->data.function.args[0]->data.integer < 0) ||
                          (c[2]->data.function.args[0]->type == EXPR_BIGINT &&
                           mpz_sgn(c[2]->data.function.args[0]->data.bigint) < 0))))
                        sgn_lc = -1;
                    /* With c2 > 0, -Sqrt[disc] gives the smaller real root and,
                     * for disc < 0, the root with negative imaginary part
                     * (Sqrt of a negative rational is I times a positive
                     * real).  A negative c2 swaps them. */
                    int64_t s = ((k == 1) ? -1 : 1) * sgn_lc;
                    out = eval_and_free(expr_new_function(expr_new_symbol(SYM_Times),
                        (Expr*[]){ expr_new_function(expr_new_symbol(SYM_Plus),
                                       (Expr*[]){ expr_new_function(expr_new_symbol(SYM_Times),
                                                      (Expr*[]){ expr_new_integer(-1), expr_copy(c[1]) }, 2),
                                                  expr_new_function(expr_new_symbol(SYM_Times),
                                                      (Expr*[]){ expr_new_integer(s),
                                                                 expr_new_function(expr_new_symbol(SYM_Power),
                                                                     (Expr*[]){ disc, expr_new_function(expr_new_symbol(SYM_Rational),
                                                                         (Expr*[]){ expr_new_integer(1), expr_new_integer(2) }, 2) }, 2) }, 2) }, 2),
                                   expr_new_function(expr_new_symbol(SYM_Power),
                                       (Expr*[]){ expr_new_function(expr_new_symbol(SYM_Times),
                                                      (Expr*[]){ expr_new_integer(2), expr_copy(c[2]) }, 2),
                                                  expr_new_integer(-1) }, 2) }, 2));
                }
            }
            for (int j = 0; j < 3; j++) if (c[j]) expr_free(c[j]);
            if (out) {
                expr_free(lc); expr_free(deg); expr_free(body); expr_free(t);
                return out;
            }
        }
        /* Degree 3 and up, integer coefficients: a root that is rational is
         * that rational number (Root[#^3 - 8 &, 1] is 2).  A rational root
         * p/q of an integer polynomial has q | lc, so the candidate is the
         * machine value of the indexed root scaled by lc and rounded.  The
         * numeric value only SELECTS it; it is accepted only when it is an
         * exact root (the polynomial vanishes there identically) AND exactly
         * the k-th root (root_rational_index_exact): a rounding can land on a
         * different, nearby rational root -- Root[#^4 - 3 #^2 + 2 &, 1] is
         * -Sqrt[2] = -1.414, and rounding gave the root -1, once returned. */
        if (lc && deg && deg->type == EXPR_INTEGER && deg->data.integer >= 3 &&
            deg->data.integer <= 64 && lc->type == EXPR_INTEGER && lc->data.integer != 0 &&
            res->data.function.arg_count == 2 &&
            res->data.function.args[1]->type == EXPR_INTEGER) {
            int64_t dg = deg->data.integer;
            Expr** cs = (Expr**)calloc((size_t)dg + 1, sizeof(Expr*));
            bool ints = true;
            for (int64_t j = 0; j <= dg && ints; j++) {
                cs[j] = eval_and_free(expr_new_function(expr_new_symbol(SYM_Coefficient),
                            (Expr*[]){ expr_copy(body), expr_copy(t), expr_new_integer(j) }, 3));
                ints = cs[j] && expr_is_integer_like(cs[j]);
            }
            Expr* out = NULL;
            if (ints) {
                NumericSpec sp; sp.mode = NUMERIC_MODE_MACHINE; sp.bits = 53;
                Expr* v = root_numericalize(res, sp);
                double L = (double)(lc->data.integer < 0 ? -lc->data.integer : lc->data.integer);
                if (v && v->type == EXPR_REAL && isfinite(v->data.real) &&
                    fabs(L * v->data.real) < 4.0e15) {
                    double num = floor(L * v->data.real + 0.5);
                    Expr* r = eval_and_free(expr_new_function(expr_new_symbol(SYM_Times),
                        (Expr*[]){ expr_new_integer((int64_t)num),
                                   expr_new_function(expr_new_symbol(SYM_Power),
                                       (Expr*[]){ expr_new_integer((int64_t)L), expr_new_integer(-1) }, 2) }, 2));
                    Expr* at = eval_and_free(expr_new_function(expr_new_symbol(SYM_ReplaceAll),
                        (Expr*[]){ expr_copy(body), expr_new_function(expr_new_symbol(SYM_Rule),
                                       (Expr*[]){ expr_copy(t), expr_copy(r) }, 2) }, 2));
                    bool is_root = at && at->type == EXPR_INTEGER && at->data.integer == 0;
                    bool indexed = false;
                    if (is_root) {
#ifdef USE_FLINT
                        fmpz_poly_t fp; fmpz_poly_init(fp);
                        fmpz_t c; fmpz_init(c);
                        for (int64_t j = 0; j <= dg; j++) {
                            if (cs[j]->type == EXPR_BIGINT) fmpz_set_mpz(c, cs[j]->data.bigint);
                            else fmpz_set_si(c, (slong)cs[j]->data.integer);
                            fmpz_poly_set_coeff_fmpz(fp, (slong)j, c);
                        }
                        fmpq_t q; fmpq_init(q);
                        fmpz_set_si(fmpq_numref(q), (slong)num);
                        fmpz_set_si(fmpq_denref(q), (slong)L);
                        fmpq_canonicalise(q);
                        indexed = root_rational_index_exact(fp, q,
                                      res->data.function.args[1]->data.integer) == 1;
                        fmpq_clear(q); fmpz_clear(c); fmpz_poly_clear(fp);
#else
                        /* No exact isolation without FLINT: accept only a
                         * candidate the machine value pins tightly. */
                        indexed = fabs(L * v->data.real - num) <= 1e-9 * fmax(1.0, fabs(num));
#endif
                    }
                    if (is_root && indexed) out = r;
                    else expr_free(r);
                    if (at) expr_free(at);
                }
                if (v) expr_free(v);
            }
            for (int64_t j = 0; j <= dg; j++) if (cs[j]) expr_free(cs[j]);
            free(cs);
            if (out) {
                expr_free(lc); expr_free(deg); expr_free(body); expr_free(t);
                return out;
            }
        }
        bool negative = lc && ((lc->type == EXPR_INTEGER && lc->data.integer < 0) ||
                               (lc->type == EXPR_BIGINT && mpz_sgn(lc->data.bigint) < 0) ||
                               (lc->type == EXPR_FUNCTION && lc->data.function.head->type == EXPR_SYMBOL &&
                                lc->data.function.head->data.symbol.name == SYM_Rational &&
                                lc->data.function.args[0]->type == EXPR_INTEGER &&
                                lc->data.function.args[0]->data.integer < 0));
        if (lc) expr_free(lc);
        if (deg) expr_free(deg);
        if (!negative) { expr_free(body); expr_free(t); return NULL; }
        /* Negate term by term, keeping the polynomial's term order (Function
         * holds its body, so nothing re-sorts it); a non-sum is expanded. */
        expr_free(body);
        expr_free(t);
        Expr* old = fn->data.function.args[0];
        Expr* neg;
        if (old->type == EXPR_FUNCTION && old->data.function.head->type == EXPR_SYMBOL &&
            old->data.function.head->data.symbol.name == SYM_Plus) {
            size_t m = old->data.function.arg_count;
            Expr** terms = malloc(sizeof(Expr*) * (m ? m : 1));
            for (size_t i = 0; i < m; i++)
                terms[i] = eval_and_free(expr_new_function(expr_new_symbol(SYM_Times),
                    (Expr*[]){ expr_new_integer(-1), expr_copy(old->data.function.args[i]) }, 2));
            neg = expr_new_function(expr_new_symbol(SYM_Plus), terms, m);
            free(terms);
        } else {
            neg = eval_and_free(expr_new_function(expr_new_symbol(SYM_Expand),
                      (Expr*[]){ expr_new_function(expr_new_symbol(SYM_Times),
                          (Expr*[]){ expr_new_integer(-1), expr_copy(old) }, 2) }, 1));
        }
        Expr* nf = expr_new_function(expr_new_symbol(SYM_Function), &neg, 1);
        size_t n = res->data.function.arg_count;
        Expr** a = malloc(sizeof(Expr*) * n);
        a[0] = nf;
        for (size_t i = 1; i < n; i++) a[i] = expr_copy(res->data.function.args[i]);
        Expr* out = expr_new_function(expr_new_symbol(SYM_Root), a, n);
        free(a);
        return out;
    }
    return NULL;
}

/* ------------------------------------------------------------------
 * RootSum simplifier: Lagrange-interpolation closed form.
 *
 * For a squarefree polynomial d(t) with roots α_i and any polynomial
 * a(t) with deg(a) < deg(d), the Hermite/Lagrange interpolation
 * identity
 *
 *     Σ_i  a(α_i) / (d'(α_i) (x − α_i))  ==  a(x) / d(x)
 *
 * collapses any RootSum whose body matches the shape
 *     Function[ a(#) / (d'(#) (x − #)) ]
 * to the closed rational function a(x) / d(x).
 *
 * This is the post-D form produced by D[RootSum[Function[d],
 * Function[a Log[x − #]/d'(#)]], x] and is the identity Mathematica
 * uses to recognise that D[RootSum[1+#+#^6&, Log[x−#]/(1+6 #^5)&], x]
 * == 1/(1 + x + x^6).
 * ------------------------------------------------------------------ */

/* True iff e contains no subexpression structurally equal to target. */
static bool expr_free_of(const Expr* e, const Expr* target) {
    if (expr_eq(e, target)) return false;
    if (e->type == EXPR_FUNCTION) {
        if (!expr_free_of(e->data.function.head, target)) return false;
        for (size_t i = 0; i < e->data.function.arg_count; i++) {
            if (!expr_free_of(e->data.function.args[i], target)) return false;
        }
    }
    return true;
}

/* Is `e` a slot-form pure function -- Function[body] or Function[Null, body,
 * attrs] -- whose body binds its own #1?  A named-parameter Function[{x}, body]
 * does not bind slots, so a #1 inside it still belongs to the outer function. */
static bool is_slot_function(const Expr* e) {
    if (!head_is(e, SYM_Function)) return false;
    size_t n = e->data.function.arg_count;
    if (n == 1) return true;
    return n == 3 && e->data.function.args[0]->type == EXPR_SYMBOL
        && e->data.function.args[0]->data.symbol.name == SYM_Null;
}

/* Substitute every Slot[1] in `e` with a deep copy of `replacement`, not
 * descending into a nested slot-form Function (whose slots are its own): the
 * summand of RootSum[p, (c Root[#^3 - 4 # - 1 &, 1] + #) &] applied at a root
 * r must not rewrite the Root's own #1 into r. */
static Expr* subst_slot1(const Expr* e, const Expr* replacement) {
    if (!e) return NULL;
    if (head_is(e, SYM_Slot)
        && e->data.function.arg_count == 1
        && e->data.function.args[0]->type == EXPR_INTEGER
        && e->data.function.args[0]->data.integer == 1) {
        return expr_copy((Expr*)replacement);
    }
    if (e->type != EXPR_FUNCTION || is_slot_function(e)) return expr_copy((Expr*)e);
    size_t n = e->data.function.arg_count;
    Expr** new_args = (Expr**)malloc(sizeof(Expr*) * (n ? n : 1));
    for (size_t i = 0; i < n; i++) {
        new_args[i] = subst_slot1(e->data.function.args[i], replacement);
    }
    Expr* new_head = subst_slot1(e->data.function.head, replacement);
    Expr* out = expr_new_function(new_head, new_args, n);
    free(new_args);
    return out;
}

/* Walk `e` looking for the literal subexpression Plus[x, Times[-1,
 * Slot[1]]] (i.e. `x - #1`) for some `x` free of Slot[1].  On match,
 * returns a fresh copy of `x`; otherwise NULL.  Picks the first
 * match found. */
static Expr* find_x_minus_slot1(const Expr* e) {
    if (!e || e->type != EXPR_FUNCTION) return NULL;
    if (e->data.function.head->type == EXPR_SYMBOL
        && e->data.function.head->data.symbol.name == SYM_Plus
        && e->data.function.arg_count == 2) {
        /* Look for one arg = -Slot[1] (i.e. Times[-1, Slot[1]]) and
         * the other free of Slot[1]. */
        Expr* a = e->data.function.args[0];
        Expr* b = e->data.function.args[1];
        Expr* slot = expr_new_function(expr_new_symbol(SYM_Slot),
            (Expr*[]){ expr_new_integer(1) }, 1);
        Expr* neg_slot = expr_new_function(expr_new_symbol(SYM_Times),
            (Expr*[]){ expr_new_integer(-1), expr_copy(slot) }, 2);
        Expr* x_candidate = NULL;
        if (expr_eq(a, neg_slot) && expr_free_of(b, slot)) {
            x_candidate = expr_copy(b);
        } else if (expr_eq(b, neg_slot) && expr_free_of(a, slot)) {
            x_candidate = expr_copy(a);
        }
        expr_free(slot); expr_free(neg_slot);
        if (x_candidate) return x_candidate;
    }
    /* Recurse. */
    Expr* found = find_x_minus_slot1(e->data.function.head);
    if (found) return found;
    for (size_t i = 0; i < e->data.function.arg_count; i++) {
        found = find_x_minus_slot1(e->data.function.args[i]);
        if (found) return found;
    }
    return NULL;
}

/* Compute Cancel[Together[e]]. */
static Expr* simplify_rational(Expr* e) {
    Expr* tg = internal_together((Expr*[]){ expr_copy(e) }, 1);
    Expr* tg_e = evaluate(tg); expr_free(tg);
    Expr* ca = internal_cancel((Expr*[]){ tg_e }, 1);
    return ca;
}

/* Return a RootSum Function argument's body in Slot[1] form (owned),
 * accepting BOTH the 1-arg Slot form `Function[expr]` ((...&) syntax) and
 * the 2-arg named form `Function[t, expr]`.  Returns NULL when `fn` is not a
 * Function of one or two arguments (with a symbol bound variable). */
static Expr* substitute_bvar_with_slot(Expr* e, const char* bvar_name);   /* fwd */
static Expr* subst_symbol(Expr* e, const char* name, Expr* repl);         /* fwd */
static bool  rootsum_poly_squarefree(Expr* poly_var, Expr* var);          /* fwd */
/* Does the symbol `name` occur inside a nested slot-form Function in `e`?
 * Such an occurrence cannot be rewritten as #1: the nested function would
 * capture it.  RootSum then keeps the named form. */
static bool bvar_in_slot_function(const Expr* e, const char* name, bool inside) {
    if (!e) return false;
    if (e->type == EXPR_SYMBOL) return inside && strcmp(e->data.symbol.name, name) == 0;
    if (e->type != EXPR_FUNCTION) return false;
    bool in = inside || is_slot_function(e);
    if (bvar_in_slot_function(e->data.function.head, name, in)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (bvar_in_slot_function(e->data.function.args[i], name, in)) return true;
    return false;
}

/* The named parameter of a Function[t, body] / Function[{t}, body], or NULL. */
static const Expr* named_fn_param(const Expr* fn) {
    if (!head_is(fn, SYM_Function) || fn->data.function.arg_count != 2) return NULL;
    const Expr* p = fn->data.function.args[0];
    if (p->type == EXPR_SYMBOL) return p;
    if (head_is(p, SYM_List) && p->data.function.arg_count == 1 &&
        p->data.function.args[0]->type == EXPR_SYMBOL) return p->data.function.args[0];
    return NULL;
}

static Expr* rootsum_fn_body_slot(Expr* fn) {
    if (fn->type != EXPR_FUNCTION
        || fn->data.function.head->type != EXPR_SYMBOL
        || fn->data.function.head->data.symbol.name != SYM_Function) return NULL;
    if (fn->data.function.arg_count == 1)
        return expr_copy(fn->data.function.args[0]);
    const Expr* v = named_fn_param(fn);
    if (v && !bvar_in_slot_function(fn->data.function.args[1], v->data.symbol.name, false))
        return substitute_bvar_with_slot(fn->data.function.args[1], v->data.symbol.name);
    return NULL;
}

/* Try the Lagrange closed-form simplification.  Returns the
 * simplified Expr* on success, NULL otherwise.  Does not consume
 * its inputs. */
/* Is `e` rational in the root: does Slot[1] occur only under Plus, Times and
 * integer Powers?  The Lagrange identity needs N(#)/L(#) rational in #, and a
 * log part's body (Log[u - #] c(#)) is not.  One linear pass, before any
 * algebra: RootSum is HoldAll and re-evaluated whenever the expression around
 * it is, and the Denominator below put a 1500-leaf log-part body over
 * Q(Sqrt[6], Sqrt[25 - 120 I Sqrt[6]]) through Together on every
 * re-evaluation (3.5 s each; a GeneralisedGoursat tidy that changed nothing
 * paid it twice, 36 s of a 107 s case). */
static bool rootsum_contains_slot(const Expr* e) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    const Expr* h = e->data.function.head;
    if (h->type == EXPR_SYMBOL && h->data.symbol.name == SYM_Slot) return true;
    if (rootsum_contains_slot(h)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (rootsum_contains_slot(e->data.function.args[i])) return true;
    return false;
}

static bool rootsum_slot_rational(const Expr* e) {
    if (!e || e->type != EXPR_FUNCTION) return true;
    const Expr* h = e->data.function.head;
    if (h->type != EXPR_SYMBOL) return !rootsum_contains_slot(e);
    const char* hn = h->data.symbol.name;
    if (hn == SYM_Slot) return true;
    bool arith = hn == SYM_Plus || hn == SYM_Times ||
                 (hn == SYM_Power && e->data.function.arg_count == 2 &&
                  e->data.function.args[1]->type == EXPR_INTEGER);
    if (!arith) return !rootsum_contains_slot(e);
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (!rootsum_slot_rational(e->data.function.args[i])) return false;
    return true;
}

static Expr* rootsum_try_lagrange(Expr* poly_fn, Expr* body_fn) {
    /* Normalize both Function arguments to Slot[1] form (owned copies). */
    Expr* poly = rootsum_fn_body_slot(poly_fn);
    Expr* body = rootsum_fn_body_slot(body_fn);
    if (!poly || !body || !rootsum_slot_rational(body)) {
        if (poly) expr_free(poly);
        if (body) expr_free(body);
        return NULL;
    }

    Expr* slot = expr_new_function(expr_new_symbol(SYM_Slot),
        (Expr*[]){ expr_new_integer(1) }, 1);

    /* Factors of the body free of the root are constants of the sum:
     * Sum_alpha K N(alpha) = K Sum_alpha N(alpha).  Keep them out of the
     * algebra below.  D of a log part c(#) Log[g - #] gives the body
     * c(#) g'/(g - #) with g' a large expression in x: left in, Together
     * spread it over every coefficient of a = N d' (a degree-62 polynomial
     * in the root for a degree-32 RootSum), and the remainder mod d took
     * 11.8 s on 150k-leaf coefficients instead of 0.25 s (benchmark 265,
     * sqrt-klein-022).  The result is K times the closed form of the rest. */
    Expr* kconst = NULL;
    if (head_is(body, SYM_Times)) {
        size_t nb = body->data.function.arg_count, nk = 0;
        for (size_t i = 0; i < nb; i++)
            if (expr_free_of(body->data.function.args[i], slot)) nk++;
        if (nk > 0 && nk < nb) {
            Expr** ka = (Expr**)malloc(sizeof(Expr*) * nk);
            Expr** ra = (Expr**)malloc(sizeof(Expr*) * (nb - nk));
            size_t ik = 0, ir = 0;
            for (size_t i = 0; i < nb; i++) {
                Expr* a = expr_copy(body->data.function.args[i]);
                if (expr_free_of(a, slot)) ka[ik++] = a; else ra[ir++] = a;
            }
            kconst = eval_and_free(expr_new_function(expr_new_symbol(SYM_Times), ka, nk));
            Expr* rest = eval_and_free(expr_new_function(expr_new_symbol(SYM_Times), ra, nb - nk));
            free(ka); free(ra);
            expr_free(body);
            body = rest;
        }
    }

    /* Determine the linear denominator factor L(#) of the body and the pole rho
     * where L(rho) = 0.  For L(#) = c1 # + c0 the general Lagrange identity is
     *   Σ_α N(α)/L(α) = -(1/c1) A(rho)/d(rho),   A = N d' mod d,  rho = -c0/c1.
     * The classic body N(#)/(x - #) is the special case c1 = -1, rho = x,
     * multiplier 1 (kept byte-for-byte via mult == NULL).  The general branch
     * (fired only when the (x - #) match declines) handles e.g. an (x + #)
     * denominator. */
    Expr* x = find_x_minus_slot1(body);
    Expr* lin_factor = NULL;   /* L(#), in Slot form */
    Expr* pole = NULL;         /* rho, free of Slot */
    Expr* mult = NULL;         /* -1/c1, or NULL meaning 1 (the x - # case) */

    if (x) {
        lin_factor = expr_new_function(expr_new_symbol(SYM_Plus),
            (Expr*[]){ expr_copy(x),
                       expr_new_function(expr_new_symbol(SYM_Times),
                           (Expr*[]){ expr_new_integer(-1), expr_copy(slot) }, 2) }, 2);
        pole = x; x = NULL;    /* take ownership; multiplier stays 1 (NULL) */
    } else {
        Expr* den = internal_denominator((Expr*[]){ expr_copy(body) }, 1);
        Expr* rv0 = expr_new_symbol("RootSum$sv");
        Expr* den_rv = subst_slot1(den, rv0);
        int den_deg = get_degree_poly(den_rv, rv0);
        expr_free(den_rv); expr_free(rv0);
        if (den_deg == 1) {
            /* c0 = L(0),  c1 = L(1) - L(0);  rho = -c0/c1;  mult = -1/c1. */
            Expr* zero = expr_new_integer(0);
            Expr* one  = expr_new_integer(1);
            Expr* c0 = eval_and_free(subst_slot1(den, zero));
            Expr* L1 = eval_and_free(subst_slot1(den, one));
            expr_free(zero); expr_free(one);
            Expr* c1 = eval_and_free(expr_new_function(expr_new_symbol(SYM_Plus),
                (Expr*[]){ L1, expr_new_function(expr_new_symbol(SYM_Times),
                    (Expr*[]){ expr_new_integer(-1), expr_copy(c0) }, 2) }, 2));
            Expr* inv_c1 = eval_and_free(expr_new_function(expr_new_symbol(SYM_Power),
                (Expr*[]){ expr_copy(c1), expr_new_integer(-1) }, 2));
            pole = eval_and_free(expr_new_function(expr_new_symbol(SYM_Times),
                (Expr*[]){ expr_new_integer(-1), expr_copy(c0), expr_copy(inv_c1) }, 3));
            mult = eval_and_free(expr_new_function(expr_new_symbol(SYM_Times),
                (Expr*[]){ expr_new_integer(-1), inv_c1 }, 2));
            lin_factor = den; den = NULL;
            expr_free(c0); expr_free(c1);
        }
        if (den) expr_free(den);
    }

    if (!lin_factor) {
        expr_free(slot); expr_free(poly); expr_free(body);
        if (pole) expr_free(pole);
        if (mult) expr_free(mult);
        if (kconst) expr_free(kconst);
        return NULL;
    }

    /* d_prime = D[poly, Slot[1]]. */
    Expr* d_call = expr_new_function(expr_new_symbol(SYM_D),
        (Expr*[]){ expr_copy(poly), expr_copy(slot) }, 2);
    Expr* d_prime = evaluate(d_call); expr_free(d_call);

    /* a(#1) = body * L(#1) * d'(#1). */
    Expr* prod_raw = expr_new_function(expr_new_symbol(SYM_Times),
        (Expr*[]){ expr_copy(body), expr_copy(lin_factor), d_prime }, 3);
    Expr* prod_eval = evaluate(prod_raw); expr_free(prod_raw);
    /* a(#) over the radical function field when its constants are nested
     * radicals beside a radical of x (see rootsum_radical_field_form): the
     * root variable is one more indeterminate.  Together then Cancel of the
     * assembled product combined it over the free ring first (klein-022:
     * 1.9 s of 2.2). */
    Expr* a_of_slot = NULL;
    {
        Expr* rv0 = expr_new_symbol("RootSum$av");
        Expr* p_rv = subst_slot1(prod_eval, rv0);
        Expr* nf = rootsum_radical_field_form(p_rv);
        if (nf) a_of_slot = subst_symbol(nf, "RootSum$av", slot);
        if (nf) expr_free(nf);
        expr_free(p_rv); expr_free(rv0);
    }
    if (!a_of_slot) a_of_slot = simplify_rational(prod_eval);
    expr_free(prod_eval);

    /* The body fits the Lagrange shape iff a(#) is a POLYNOMIAL in the root
     * variable of degree < deg(d).  Crucially a(#) MAY depend on the external
     * variable x: its coefficients are constants with respect to the root sum,
     * and the identity above holds for ANY such a, whatever its x-dependence.
     * (The earlier "a must be free of x" guard was too strict — it rejected
     * every transcendental residue, e.g. the RootSum that D produces from the
     * antiderivative of a rational function of E^x.)  Check the two structural
     * conditions against a fresh root-variable symbol. */
    Expr* rv = expr_new_symbol("RootSum$sv");
    Expr* a_rv = subst_slot1(a_of_slot, rv);
    Expr* poly_rv = subst_slot1(poly, rv);
    Expr* pq = internal_polynomialq(
        (Expr*[]){ expr_copy(a_rv), expr_copy(rv) }, 2);
    bool a_is_poly = pq && pq->type == EXPR_SYMBOL && pq->data.symbol.name == SYM_True;
    int deg_a = a_is_poly ? get_degree_poly(a_rv, rv) : -1;
    int deg_d = get_degree_poly(poly_rv, rv);
    if (pq) expr_free(pq);

    /* Rothstein-Trager reduction: only the VALUES a(alpha) at roots of d matter,
     * so a(#) may be reduced modulo d(#).  When a is a polynomial of degree >=
     * deg d, reduce it to the residue A = a mod d (degree < deg d); then the
     * Lagrange identity gives A(x)/d(x).  This evaluates the general rational
     * body R(#)/(x-#) (rational-constant or parametric numerators, and bodies
     * not pre-divided by d'), matching Mathematica.  Valid only for squarefree
     * d, so guard on it. */
    if (a_is_poly && deg_d >= 1 && deg_a >= deg_d
        && rootsum_poly_squarefree(poly_rv, rv)) {
        Expr* rem = internal_polynomialremainder(
            (Expr*[]){ expr_copy(a_rv), expr_copy(poly_rv), expr_copy(rv) }, 3);
        if (rem) {
            expr_free(a_rv);
            a_rv = rem;
            deg_a = get_degree_poly(a_rv, rv);
        }
    }

    bool shape_ok = a_is_poly && deg_a >= 0 && deg_d >= 1 && deg_a < deg_d;

    if (!shape_ok) {
        expr_free(a_rv); expr_free(poly_rv); expr_free(rv);
        expr_free(a_of_slot); expr_free(slot); expr_free(lin_factor);
        expr_free(pole); if (mult) expr_free(mult);
        if (kconst) expr_free(kconst);
        expr_free(poly); expr_free(body);
        return NULL;
    }

    /* A(rho) = a_rv[RootSum$sv -> rho],  d(rho) = poly[Slot[1] -> rho].  a_rv is
     * the (possibly reduced) numerator polynomial in the root variable. */
    Expr* a_at_p = subst_symbol(a_rv, "RootSum$sv", pole);
    Expr* d_at_p = subst_slot1(poly, pole);
    expr_free(a_rv); expr_free(poly_rv); expr_free(rv);
    expr_free(a_of_slot); expr_free(slot); expr_free(lin_factor); expr_free(pole);

    /* result = mult * A(rho)/d(rho)  (mult == NULL means 1, the x - # case).
     * Run Together so the rational form prints canonically. */
    Expr* quotient_raw = expr_new_function(expr_new_symbol(SYM_Times),
        (Expr*[]){ a_at_p,
                   expr_new_function(expr_new_symbol(SYM_Power),
                       (Expr*[]){ d_at_p, expr_new_integer(-1) }, 2) }, 2);
    if (mult) {
        quotient_raw = expr_new_function(expr_new_symbol(SYM_Times),
            (Expr*[]){ mult, quotient_raw }, 2);
    }
    if (kconst) {
        quotient_raw = expr_new_function(expr_new_symbol(SYM_Times),
            (Expr*[]){ kconst, quotient_raw }, 2);
    }
    Expr* quotient_eval = evaluate(quotient_raw); expr_free(quotient_raw);
    /* Nested-radical constants beside a radical of x (the residue of a Trager
     * or GeneralisedGoursat answer): the canonical form in the radical function
     * field over the exact constant field is the answer.  Together on the
     * assembled expression combined it over the free ring before applying any
     * relation (klein-022: 12-15 s of a 15 s D); the normal form applies them
     * as it goes (0.2 s) and is already one fraction in the caller's radicals. */
    {
        Expr* nf = rootsum_radical_field_form(quotient_eval);
        if (nf) {
            expr_free(quotient_eval);
            expr_free(poly); expr_free(body);
            return nf;
        }
    }
    Expr* tg = internal_together((Expr*[]){ quotient_eval }, 1);
    Expr* result = evaluate(tg); expr_free(tg);
    expr_free(poly); expr_free(body);
    return result;
}

/* A rational expression of the Lagrange engine whose constants are nested
 * radicals (the residue of a Trager / GeneralisedGoursat answer), in canonical
 * form over K, the field of those constants built exactly as a tower
 * (simp_constfield): with a radical of a non-constant radicand h, its value in
 * the radical function field L = K(x)[h]/(h^Q - R) (nfrat's normal form), else
 * its canonical form over K(x, ...) -- the relations of the constants (and of
 * h) applied as it is assembled, never a combine over the free ring first.
 * NULL to decline: the caller's Together / Cancel then runs as before. */
static Expr* rootsum_radical_field_form(const Expr* q) {
    if (!q) return NULL;
    /* nested constants; or algebraic constants beside a radical of x (cube
     * roots 17^(1/3), Sqrt[3] beside (x^3 - 2)^(1/3): Together's radical-kernel
     * reading spent 10 of a 13 s D in modular gcds over the free kernel) */
    bool symrad = nfrat_has_symbolic_radical(q);
    if (!cf_has_nested_constant(q) && !(symrad && nfrat_has_algebraic(q))) return NULL;
    CfField* F = cf_field_build(q);
    if (!F) return NULL;
    Expr* nf = NULL;
    if (symrad) {
        Expr* cin = cf_field_canon_radicands(F, q);
        nf = cin ? nfrat_radical_normal_form_in(cin, cf_field_nfrat(F), NULL) : NULL;
        if (cin) expr_free(cin);
    } else {
        /* no radical of a variable: a rational function over K */
        nf = nfrat_canonical_in(q, cf_field_nfrat(F));
    }
    cf_field_free(F);
    return nf;
}

/* Does e contain an inexact number (machine or MPFR real, or a Complex with
 * an inexact part)? */
static bool rootsum_has_inexact(const Expr* e) {
    if (!e) return false;
    if (e->type == EXPR_REAL) return true;
#ifdef USE_MPFR
    if (e->type == EXPR_MPFR) return true;
#endif
    if (e->type != EXPR_FUNCTION) return false;
    if (rootsum_has_inexact(e->data.function.head)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (rootsum_has_inexact(e->data.function.args[i])) return true;
    return false;
}

static bool rootsum_is_number(const Expr* e) {
    if (!e) return false;
    if (e->type == EXPR_INTEGER || e->type == EXPR_BIGINT || e->type == EXPR_REAL) return true;
#ifdef USE_MPFR
    if (e->type == EXPR_MPFR) return true;
#endif
    if (e->type == EXPR_FUNCTION && e->data.function.head->type == EXPR_SYMBOL) {
        const char* h = e->data.function.head->data.symbol.name;
        if ((h == SYM_Complex || h == SYM_Rational) && e->data.function.arg_count == 2)
            return rootsum_is_number(e->data.function.args[0]) &&
                   rootsum_is_number(e->data.function.args[1]);
    }
    return false;
}

/* RootSum[f, form] with inexact numeric coefficients in f, or an inexact
 * number in form (RootSum[#^3 - # - 1 &, Exp[0.7 #] &]: MatrixExp[m t] /. t ->
 * 0.7 for an exact 3 x 3 m, issue #230): the sum of form over the roots of f
 * (with multiplicity), computed numerically -- as the reference language does.
 * The roots come from NRoots at the inputs' precision; the form is applied
 * to each and the results added.  NULL (stay
 * unevaluated) unless the polynomial is numeric and every term evaluates to a
 * number.  Without this a RootSum whose parameters a sampler had replaced by
 * machine numbers stayed unevaluated, and PossibleZeroQ read a correct
 * parametric antiderivative as nonzero (Phase 4.4). */
static Expr* rootsum_try_numeric(Expr* poly_fn, Expr* body_fn) {
    Expr* poly = rootsum_fn_body_slot(poly_fn);
    if (!poly) return NULL;
    bool body_inexact = !rootsum_has_inexact(poly) && rootsum_has_inexact(body_fn);
    if (!rootsum_has_inexact(poly) && !body_inexact) { expr_free(poly); return NULL; }
    Expr* v = expr_new_symbol("RootSum$nv");
    Expr* pv = subst_slot1(poly, v);
    expr_free(poly);
    /* the coefficients must be numbers */
    Expr* cl = eval_and_free(expr_new_function(expr_new_symbol(SYM_CoefficientList),
        (Expr*[]){ expr_copy(pv), expr_copy(v) }, 2));
    bool numeric = cl && cl->type == EXPR_FUNCTION && cl->data.function.arg_count >= 2;
    for (size_t i = 0; numeric && i < cl->data.function.arg_count; i++)
        numeric = rootsum_is_number(cl->data.function.args[i]);
    if (cl) expr_free(cl);
    if (!numeric) { expr_free(pv); expr_free(v); return NULL; }
    /* the roots at the coefficients' own precision: NRoots defaults to machine
     * precision, and the zero test's high-precision confirmation then saw a
     * machine-accurate result (-6.7e-18 where it asked for 40 digits).  Asked
     * through PrecisionGoal: NRoots lists WorkingPrecision but leaves a call
     * with it unevaluated (a gap of NRoots, tasks/todo.md) */
    Expr* prec = eval_and_free(expr_new_function(expr_new_symbol("Precision"),
        (Expr*[]){ expr_copy(body_inexact ? body_fn : pv) }, 1));
    bool arbitrary = prec && (prec->type == EXPR_REAL || prec->type == EXPR_INTEGER);
    Expr* eq = expr_new_function(expr_new_symbol(SYM_Equal),
        (Expr*[]){ pv, expr_new_integer(0) }, 2);
    Expr* nr = arbitrary
        ? eval_and_free(expr_new_function(expr_new_symbol(SYM_NRoots),
              (Expr*[]){ eq, expr_copy(v),
                         expr_new_function(expr_new_symbol(SYM_Rule),
                             (Expr*[]){ expr_new_symbol(SYM_PrecisionGoal), expr_copy(prec) }, 2) }, 3))
        : eval_and_free(expr_new_function(expr_new_symbol(SYM_NRoots),
              (Expr*[]){ eq, expr_copy(v) }, 2));
    if (prec) expr_free(prec);
    expr_free(v);
    if (!nr) return NULL;
    /* z == r1 || z == r2 || ... (a single root: z == r1) */
    size_t nroots = 0;
    const Expr* const* items = NULL;
    const Expr* one = nr;
    if (nr->type == EXPR_FUNCTION && nr->data.function.head->type == EXPR_SYMBOL &&
        nr->data.function.head->data.symbol.name == SYM_Or) {
        nroots = nr->data.function.arg_count;
        items = (const Expr* const*)nr->data.function.args;
    } else {
        nroots = 1;
        items = &one;
    }
    Expr* sum = expr_new_integer(0);
    bool ok = true;
    for (size_t i = 0; i < nroots && ok; i++) {
        const Expr* q = items[i];
        if (!(q->type == EXPR_FUNCTION && q->data.function.head->type == EXPR_SYMBOL &&
              q->data.function.head->data.symbol.name == SYM_Equal && q->data.function.arg_count == 2 &&
              rootsum_is_number(q->data.function.args[1]))) { ok = false; break; }
        Expr* term = eval_and_free(expr_new_function(expr_copy(body_fn),
            (Expr*[]){ expr_copy(q->data.function.args[1]) }, 1));
        if (!term || !rootsum_is_number(term)) { if (term) expr_free(term); ok = false; break; }
        sum = eval_and_free(expr_new_function(expr_new_symbol(SYM_Plus), (Expr*[]){ sum, term }, 2));
    }
    expr_free(nr);
    if (!ok) { expr_free(sum); return NULL; }
    return sum;
}

/* Evaluate head[a] / head[a, b] / head[a, b, c] (adopts the arguments). */
static Expr* rs_ev(const char* head, Expr** args, size_t n) {
    Expr* call = expr_new_function(expr_new_symbol(head), args, n);
    Expr* r = evaluate(call);
    expr_free(call);
    return r;
}
static bool rs_is_true(Expr* e) {
    return e && e->type == EXPR_SYMBOL && e->data.symbol.name == SYM_True;
}

/* RootSum[p, R] for a body R RATIONAL in the root (FriCAS comparison C2.2).
 * The Lagrange path above needs a denominator linear in the root; a log part
 * differentiated in a tower -- D_tower of RootSum[p, z Log[S(z, t)]] -- gives
 * N(z)/D(z) with D of any degree in z, and left unevaluated it stopped the
 * Risch integrator's exponential top (x E^(x^2)/(1 + E^(x^2) + E^(3 x^2)) was
 * undecided).  With p squarefree of degree n and gcd(D, p) = 1:
 *   D^(-1) = u mod p  (u from the linear system of multiplication by D mod p),
 *   R = N u mod p = Sum_{k<n} c_k z^k,  RootSum[p, R] = Sum c_k s_k,
 * s_k the power sums of the roots, from Newton's identities on the monic p:
 *   s_0 = n,  s_k = -(k a_{n-k} + Sum_{i=1}^{k-1} a_{n-i} s_{k-i})  (k < n).
 * Exact for any coefficients free of the root.  NULL when R is not rational
 * in the root, p is not squarefree, or D shares a factor with p. */
/* Nodes of e, charged against *budget; false once it runs out. */
static bool rootsum_charge_nodes(const Expr* e, long* budget) {
    if (--*budget < 0) return false;
    if (!e || e->type != EXPR_FUNCTION) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (!rootsum_charge_nodes(e->data.function.args[i], budget)) return false;
    return true;
}

/* Structural pre-check, one pass: the body is a rational function of the
 * slot -- arithmetic (Plus, Times, an integer Power) over slots and
 * coefficients -- of at most `budget` nodes.  RootSum is held and re-evaluated
 * whenever the expression around it is: the algebra below must not run on
 * every Log-bodied log part (Trager's log terms slowed from 9 s to over 120 s
 * before this gate), and a Log[... # ...] is not arithmetic in the slot.
 *
 * A coefficient is any subtree FREE of the slot, whatever its heads: the sum
 * over the roots is the trace of the body over the coefficient field, and the
 * algebra below (a linear solve and remainders in the slot, Newton power sums)
 * only ever multiplies and divides coefficients.  D of a RootSum log part over
 * a radical of x gives exactly such a body, (# g'(x, #))/g(x, #) with
 * Sqrt[3 + x] among the coefficients; refusing it left every such derivative
 * an unevaluated RootSum that Simplify could not reduce (benchmark 267: 36 % of
 * the RootSum residuals of correct antiderivatives).  A coefficient subtree is
 * still charged its node count, so the budget bounds the algebra as before. */
static bool rootsum_body_arith(const Expr* e, long* budget) {
    if (!e || e->type != EXPR_FUNCTION) return --*budget >= 0;
    if (!rootsum_contains_slot(e)) return rootsum_charge_nodes(e, budget);
    if (--*budget < 0) return false;
    const Expr* h = e->data.function.head;
    if (h->type != EXPR_SYMBOL) return false;
    const char* hn = h->data.symbol.name;
    if (hn == SYM_Slot || hn == SYM_Rational || hn == SYM_Complex) return true;
    if (hn == SYM_Power) {
        if (e->data.function.arg_count != 2 || e->data.function.args[1]->type != EXPR_INTEGER) return false;
        return rootsum_body_arith(e->data.function.args[0], budget);
    }
    if (hn != SYM_Plus && hn != SYM_Times) return false;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (!rootsum_body_arith(e->data.function.args[i], budget)) return false;
    return true;
}

/* The coefficient abstraction of the trace below.  The sum of a rational body
 * over the roots is a rational function of the coefficients that holds as an
 * identity in them, so it is computed over independent symbols standing for
 * the maximal slot-free subtrees that are not plain numbers (E^x, Sqrt[1 +
 * E^(2 x)], ...) and the subtrees are put back afterwards.  Left in place,
 * every Together and gcd below reads a radical or exponential coefficient as
 * an algebraic kernel over the extension machinery: the trace of a degree-4
 * body over Q(E^x, Sqrt[1 + E^(2 x)]) did not finish in 20 s, and over the
 * symbols it is milliseconds.  It is sound exactly as a symbolic coefficient
 * already was: the identity specialises wherever its denominator, the
 * resultant of D and p, does not vanish. */
typedef struct { Expr** key; Expr** sym; size_t n, cap; } RsAbstract;

static bool rs_plain_number(const Expr* e) {
    if (e->type == EXPR_INTEGER || e->type == EXPR_BIGINT || e->type == EXPR_REAL) return true;
    if (e->type != EXPR_FUNCTION || e->data.function.head->type != EXPR_SYMBOL) return false;
    const char* h = e->data.function.head->data.symbol.name;
    if (h != SYM_Rational && h != SYM_Complex) return false;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (!rs_plain_number(e->data.function.args[i])) return false;
    return true;
}

static bool rs_has(const Expr* e, const Expr* z) {
    if (expr_eq(e, z)) return true;
    if (e->type != EXPR_FUNCTION) return false;
    if (rs_has(e->data.function.head, z)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (rs_has(e->data.function.args[i], z)) return true;
    return false;
}

/* e (evaluated, in the root z) with each non-arithmetic node -- not a number,
 * a symbol, Plus, Times or an integer Power -- replaced by its symbol; *ok
 * turns false on a non-arithmetic node that holds z. */
static Expr* rs_abstract(const Expr* e, const Expr* z, RsAbstract* A, bool* ok) {
    if (e->type != EXPR_FUNCTION || rs_plain_number(e)) return expr_copy((Expr*)e);
    const Expr* h = e->data.function.head;
    const char* hn = h->type == EXPR_SYMBOL ? h->data.symbol.name : NULL;
    bool arith = hn == SYM_Plus || hn == SYM_Times
        || (hn == SYM_Power && e->data.function.arg_count == 2
            && e->data.function.args[1]->type == EXPR_INTEGER);
    if (!arith) {
        if (rs_has(e, z)) { *ok = false; return expr_copy((Expr*)e); }
        for (size_t i = 0; i < A->n; i++)
            if (expr_eq(A->key[i], e)) return expr_copy(A->sym[i]);
        if (A->n == A->cap) {
            A->cap = A->cap ? 2 * A->cap : 8;
            A->key = realloc(A->key, A->cap * sizeof(Expr*));
            A->sym = realloc(A->sym, A->cap * sizeof(Expr*));
        }
        char nm[32];
        snprintf(nm, sizeof nm, "RootSum$c%zu", A->n + 1);
        A->key[A->n] = expr_copy((Expr*)e);
        A->sym[A->n] = expr_new_symbol(nm);
        return expr_copy(A->sym[A->n++]);
    }
    size_t na = e->data.function.arg_count;
    Expr** args = malloc((na ? na : 1) * sizeof(Expr*));
    for (size_t i = 0; i < na; i++) args[i] = rs_abstract(e->data.function.args[i], z, A, ok);
    Expr* out = expr_new_function(expr_copy((Expr*)h), args, na);
    free(args);
    return eval_and_free(out);
}

/* out with the abstracted subtrees put back (consumes out). */
static Expr* rs_unabstract(Expr* out, RsAbstract* A) {
    if (!out || A->n == 0) return out;
    Expr** rules = malloc(A->n * sizeof(Expr*));
    for (size_t i = 0; i < A->n; i++)
        rules[i] = expr_new_function(expr_new_symbol(SYM_Rule),
            (Expr*[]){ expr_copy(A->sym[i]), expr_copy(A->key[i]) }, 2);
    Expr* lst = expr_new_function(expr_new_symbol(SYM_List), rules, A->n);
    free(rules);
    return rs_ev("ReplaceAll", (Expr*[]){ out, lst }, 2);
}

static void rs_abstract_free(RsAbstract* A) {
    for (size_t i = 0; i < A->n; i++) { expr_free(A->key[i]); expr_free(A->sym[i]); }
    free(A->key); free(A->sym);
}

/* The size of a trace before it is computed.  The trace of N/D over the roots
 * of p is a rational function of the k coefficient parameters (the symbols of
 * N, D and p other than the root z) of degree up to about n td, td the total
 * degree of N and D in them -- Res_z(p, t D - N) is homogeneous of degree n in
 * the coefficients of t D - N.  Its dense size is then Binomial[n td + k, k]
 * terms, and the algebra below costs at least that much.  Past
 * RS_TRACE_MAX_TERMS the RootSum is left unevaluated, as it was before the
 * trace took parametric coefficients: RootSum is held and re-evaluated with its
 * container, so a trace that runs for seconds runs for seconds every time.
 * The bound overestimates (cancellation, sparsity) at about 10^-5 s per
 * counted term: a degree-8 p over E^x^2 and (3 + E^x^2)^(1/4), (1/2, 3/4)
 * powers counts 10^6 and took 6-11 s for each re-evaluation; the quartic
 * traces over E^x and Sqrt[1 + E^(2 x)] that D of benchmark 265's log parts
 * produces count 10^2 to 7.5 10^4 and take well under 0.1 s. */
#define RS_TRACE_MAX_TERMS 100000.0
static double rs_trace_size(const Expr* N, const Expr* D, const Expr* p, const Expr* z, int n) {
    Expr* vars = rs_ev("Variables", (Expr*[]){ expr_new_function(expr_new_symbol(SYM_List),
        (Expr*[]){ expr_copy((Expr*)N), expr_copy((Expr*)D), expr_copy((Expr*)p) }, 3) }, 1);
    if (!vars || vars->type != EXPR_FUNCTION) { if (vars) expr_free(vars); return 1e300; }
    size_t nv = vars->data.function.arg_count, k = 0;
    Expr* T = expr_new_symbol("RootSum$deg");
    Expr** rules = malloc((nv ? nv : 1) * sizeof(Expr*));
    for (size_t i = 0; i < nv; i++) {
        const Expr* v = vars->data.function.args[i];
        if (expr_eq(v, z)) continue;
        rules[k++] = expr_new_function(expr_new_symbol(SYM_Rule), (Expr*[]){ expr_copy((Expr*)v),
            expr_new_function(expr_new_symbol(SYM_Times), (Expr*[]){ expr_copy((Expr*)v), expr_copy(T) }, 2) }, 2);
    }
    expr_free(vars);
    double td = 0.0;
    if (k > 0) {
        Expr* lst = expr_new_function(expr_new_symbol(SYM_List), rules, k);
        for (int i = 0; i < 2; i++) {
            Expr* sub = rs_ev("ReplaceAll", (Expr*[]){ expr_copy((Expr*)(i ? D : N)), expr_copy(lst) }, 2);
            Expr* ex = rs_ev("Exponent", (Expr*[]){ rs_ev("Expand", (Expr*[]){ sub }, 1), expr_copy(T) }, 2);
            if (!ex || ex->type != EXPR_INTEGER) { if (ex) expr_free(ex); td = 1e300; break; }
            if ((double)ex->data.integer > td) td = (double)ex->data.integer;
            expr_free(ex);
        }
        expr_free(lst);
    }
    free(rules);
    expr_free(T);
    if (td >= 1e300) return 1e300;
    double m = (double)n * td, size = 1.0;
    for (size_t i = 1; i <= k; i++) size *= (m + (double)i) / (double)i;
    return size;
}

/* The trace of one rational term B(z) over the roots of p (squarefree, degree
 * n): N u mod p with u = D^-1 mod p (a linear solve), then Newton's power sums.
 * NULL when B is not rational in z or D shares a factor with p. */
static Expr* rs_trace_term(Expr* B, Expr* p, Expr* z, int n) {
    Expr* out = NULL;
    Expr* tg = rs_ev("Together", (Expr*[]){ expr_copy(B) }, 1);
    Expr* N = tg ? rs_ev("Numerator", (Expr*[]){ expr_copy(tg) }, 1) : NULL;
    Expr* D = tg ? rs_ev("Denominator", (Expr*[]){ expr_copy(tg) }, 1) : NULL;
    if (tg) expr_free(tg);
    Expr* pn = N ? rs_ev("PolynomialQ", (Expr*[]){ expr_copy(N), expr_copy(z) }, 2) : NULL;
    Expr* pd = D ? rs_ev("PolynomialQ", (Expr*[]){ expr_copy(D), expr_copy(z) }, 2) : NULL;
    bool rat = rs_is_true(pn) && rs_is_true(pd);
    if (pn) expr_free(pn);
    if (pd) expr_free(pd);
    if (rat && rs_trace_size(N, D, p, z, n) > RS_TRACE_MAX_TERMS) rat = false;
    /* u = D^-1 mod p, from the linear system of multiplication by D on the basis
     * 1, z, ..., z^(n-1) of Q(coefficients)[z]/(p): column j is D z^j mod p.  The
     * extended gcd gives the same unique u, but over parametric coefficients its
     * remainder sequence swells: D = (s - x - z) q(z) against a sextic p took
     * over 30 s, the 6 x 6 solve 2 ms.  A singular system is a D sharing a
     * factor with p. */
    Expr* g = NULL; Expr* u = NULL;
    if (rat) {
        Expr** col = malloc((size_t)n * sizeof(Expr*));
        Expr* r = expr_copy(D);
        for (int j = 0; j < n; j++) {
            if (j > 0) r = expr_new_function(expr_new_symbol(SYM_Times), (Expr*[]){ r, expr_copy(z) }, 2);
            r = rs_ev("PolynomialRemainder", (Expr*[]){ rs_ev("Expand", (Expr*[]){ r }, 1),
                expr_copy(p), expr_copy(z) }, 3);
            Expr* cl0 = rs_ev("CoefficientList", (Expr*[]){ expr_copy(r), expr_copy(z) }, 2);
            col[j] = rs_ev("PadRight", (Expr*[]){ cl0, expr_new_integer(n) }, 2);
        }
        expr_free(r);
        Expr* M = rs_ev("Transpose", (Expr*[]){ expr_new_function(expr_new_symbol(SYM_List), col, (size_t)n) }, 1);
        free(col);
        Expr* e1 = rs_ev("UnitVector", (Expr*[]){ expr_new_integer(n), expr_new_integer(1) }, 2);
        Expr* sol = rs_ev("Quiet", (Expr*[]){ expr_new_function(expr_new_symbol(SYM_LinearSolve),
            (Expr*[]){ M, e1 }, 2) }, 1);
        if (sol && sol->type == EXPR_FUNCTION && sol->data.function.head->type == EXPR_SYMBOL
            && sol->data.function.head->data.symbol.name == SYM_List
            && sol->data.function.arg_count == (size_t)n) {
            Expr** tt = malloc((size_t)n * sizeof(Expr*));
            for (int k = 0; k < n; k++)
                tt[k] = expr_new_function(expr_new_symbol(SYM_Times), (Expr*[]){
                    rs_ev("Together", (Expr*[]){ expr_copy(sol->data.function.args[k]) }, 1),
                    expr_new_function(expr_new_symbol(SYM_Power), (Expr*[]){ expr_copy(z), expr_new_integer(k) }, 2) }, 2);
            u = eval_and_free(expr_new_function(expr_new_symbol(SYM_Plus), tt, (size_t)n));
            free(tt);
            g = expr_new_integer(1);
        }
        if (sol) expr_free(sol);
    }
    if (g && u) {
        Expr* Nu = rs_ev("Expand", (Expr*[]){ expr_new_function(expr_new_symbol(SYM_Times),
            (Expr*[]){ expr_copy(N), u }, 2) }, 1);
        u = NULL;
        Expr* R = Nu ? rs_ev("PolynomialRemainder", (Expr*[]){ Nu, expr_copy(p), expr_copy(z) }, 3) : NULL;
        Expr* cl = R ? rs_ev("CoefficientList", (Expr*[]){ R, expr_copy(z) }, 2) : NULL;
        Expr* pl = rs_ev("CoefficientList", (Expr*[]){ expr_copy(p), expr_copy(z) }, 2);
        if (cl && pl && cl->type == EXPR_FUNCTION && pl->type == EXPR_FUNCTION
            && pl->data.function.arg_count == (size_t)n + 1
            && cl->data.function.arg_count <= (size_t)n) {
            /* monic coefficients a_i = p_i / p_n */
            Expr* lc = pl->data.function.args[n];
            Expr** a = malloc((size_t)(n + 1) * sizeof(Expr*));
            for (int i = 0; i <= n; i++)
                a[i] = eval_and_free(expr_new_function(expr_new_symbol(SYM_Times), (Expr*[]){
                    expr_copy(pl->data.function.args[i]),
                    expr_new_function(expr_new_symbol(SYM_Power), (Expr*[]){ expr_copy(lc), expr_new_integer(-1) }, 2) }, 2));
            size_t m = cl->data.function.arg_count;
            Expr** sp = malloc((m ? m : 1) * sizeof(Expr*));
            for (size_t k = 0; k < m; k++) {
                if (k == 0) { sp[0] = expr_new_integer(n); continue; }
                size_t nt = k;   /* k a_{n-k} and a_{n-i} s_{k-i}, i = 1..k-1 */
                Expr** tt = malloc(nt * sizeof(Expr*));
                tt[0] = expr_new_function(expr_new_symbol(SYM_Times),
                    (Expr*[]){ expr_new_integer((int64_t)k), expr_copy(a[n - (int)k]) }, 2);
                for (size_t i = 1; i < k; i++)
                    tt[i] = expr_new_function(expr_new_symbol(SYM_Times),
                        (Expr*[]){ expr_copy(a[n - (int)i]), expr_copy(sp[k - i]) }, 2);
                Expr* sum = expr_new_function(expr_new_symbol(SYM_Plus), tt, nt);
                free(tt);
                sp[k] = eval_and_free(expr_new_function(expr_new_symbol(SYM_Times),
                    (Expr*[]){ expr_new_integer(-1), sum }, 2));
            }
            Expr** terms = malloc((m ? m : 1) * sizeof(Expr*));
            for (size_t k = 0; k < m; k++)
                terms[k] = expr_new_function(expr_new_symbol(SYM_Times),
                    (Expr*[]){ expr_copy(cl->data.function.args[k]), sp[k] }, 2);
            Expr* tot = expr_new_function(expr_new_symbol(SYM_Plus), terms, m);
            free(terms); free(sp);
            for (int i = 0; i <= n; i++) expr_free(a[i]);
            free(a);
            Expr* val = expr_new_function(expr_new_symbol(SYM_Times), (Expr*[]){ tot,
                expr_new_function(expr_new_symbol(SYM_Power), (Expr*[]){ expr_copy(g), expr_new_integer(-1) }, 2) }, 2);
            out = rs_ev("Together", (Expr*[]){ val }, 1);
        }
        if (cl) expr_free(cl);
        if (pl) expr_free(pl);
    }
    if (u) expr_free(u);
    if (g) expr_free(g);
    if (N) expr_free(N);
    if (D) expr_free(D);
    return out;
}

/* Declined traces, remembered.  RootSum is held and re-evaluated with its
 * container, so a body the trace below refuses after its algebra has started
 * (size bound, D sharing a factor with p) would pay for that algebra again on
 * every re-evaluation: a degree-8 RootSum over E^-x and (1 + E^-x)^(1/4)
 * spends 0.19 s per refusal and was re-evaluated 70 times by one Simplify
 * (0.1 s -> 12 s).  The decline depends only on (poly, body), so a small ring
 * of them, confirmed by expr_eq, answers the repeats. */
#define RS_DECLINE_MEMO 32
static struct { uint64_t h; Expr* poly; Expr* body; } g_rs_decline[RS_DECLINE_MEMO];
static int g_rs_decline_next = 0;

static uint64_t rs_pair_hash(const Expr* poly, const Expr* body) {
    return (uint64_t)expr_hash((Expr*)poly) * UINT64_C(1000003) ^ (uint64_t)expr_hash((Expr*)body);
}
static bool rs_declined(const Expr* poly, const Expr* body, uint64_t h) {
    for (int i = 0; i < RS_DECLINE_MEMO; i++)
        if (g_rs_decline[i].poly && g_rs_decline[i].h == h
            && expr_eq(g_rs_decline[i].poly, poly) && expr_eq(g_rs_decline[i].body, body)) return true;
    return false;
}
static void rs_note_decline(const Expr* poly, const Expr* body, uint64_t h) {
    int i = g_rs_decline_next;
    g_rs_decline_next = (i + 1) % RS_DECLINE_MEMO;
    if (g_rs_decline[i].poly) { expr_free(g_rs_decline[i].poly); expr_free(g_rs_decline[i].body); }
    g_rs_decline[i].h = h;
    g_rs_decline[i].poly = expr_copy((Expr*)poly);
    g_rs_decline[i].body = expr_copy((Expr*)body);
}

static Expr* rootsum_try_rational(Expr* poly_fn, Expr* body_fn) {
    Expr* poly = rootsum_fn_body_slot(poly_fn);
    Expr* body = rootsum_fn_body_slot(body_fn);
    if (!poly || !body) { if (poly) expr_free(poly); if (body) expr_free(body); return NULL; }
    long budget = 400;
    if (!rootsum_body_arith(body, &budget)) { expr_free(poly); expr_free(body); return NULL; }
    uint64_t memo_h = rs_pair_hash(poly, body);
    if (rs_declined(poly, body, memo_h)) { expr_free(poly); expr_free(body); return NULL; }
    Expr* poly_key = expr_copy(poly);
    Expr* body_key = expr_copy(body);
    Expr* z = expr_new_symbol("RootSum$rz");
    Expr* p = eval_and_free(subst_slot1(poly, z));
    Expr* B = eval_and_free(subst_slot1(body, z));
    expr_free(poly); expr_free(body);
    Expr* out = NULL;
    RsAbstract A = { NULL, NULL, 0, 0 };
    bool abs_ok = true;
    if (p && B) {
        Expr* pa = rs_abstract(p, z, &A, &abs_ok);
        Expr* Ba = rs_abstract(B, z, &A, &abs_ok);
        expr_free(p); expr_free(B);
        p = pa; B = Ba;
    }
    if (!abs_ok) goto done;
    int n = p ? get_degree_poly(p, z) : -1;
    if (n < 1 || n > 12 || !B || !rootsum_poly_squarefree(p, z)) goto done;
    {
        /* The trace is linear: the terms of the expanded body are taken one
         * denominator at a time.  Together over the whole body multiplies the
         * denominators, and inverting that product mod p carries the
         * coefficients of every factor into every entry. */
        Expr* Bx = rs_ev("Expand", (Expr*[]){ expr_copy(B) }, 1);
        size_t nt = 1;
        Expr** tm = NULL;
        if (Bx && Bx->type == EXPR_FUNCTION && Bx->data.function.head->type == EXPR_SYMBOL
            && Bx->data.function.head->data.symbol.name == SYM_Plus) {
            nt = Bx->data.function.arg_count;
            tm = Bx->data.function.args;
        }
        /* group the terms by denominator */
        Expr** den = malloc(nt * sizeof(Expr*));
        Expr** num = malloc(nt * sizeof(Expr*));
        size_t ng = 0;
        for (size_t t = 0; t < nt; t++) {
            Expr* term = tm ? tm[t] : (Bx ? Bx : B);
            /* the key is the part of the denominator that holds z */
            Expr* dn = rs_ev("Denominator", (Expr*[]){ expr_copy(term) }, 1);
            if (dn && dn->type == EXPR_FUNCTION && dn->data.function.head->type == EXPR_SYMBOL
                && dn->data.function.head->data.symbol.name == SYM_Times) {
                size_t na = dn->data.function.arg_count, m = 0;
                Expr** kf = malloc(na * sizeof(Expr*));
                for (size_t i = 0; i < na; i++)
                    if (rs_has(dn->data.function.args[i], z)) kf[m++] = expr_copy(dn->data.function.args[i]);
                Expr* key = eval_and_free(expr_new_function(expr_new_symbol(SYM_Times), kf, m));
                free(kf);
                expr_free(dn);
                dn = key;
            } else if (dn && !rs_has(dn, z)) {
                expr_free(dn);
                dn = expr_new_integer(1);
            }
            Expr* nm = expr_copy(term);
            size_t g = 0;
            while (g < ng && !expr_eq(den[g], dn)) g++;
            if (g == ng) { den[ng] = dn; num[ng] = nm; ng++; }
            else {
                num[g] = eval_and_free(expr_new_function(expr_new_symbol(SYM_Plus),
                    (Expr*[]){ num[g], nm }, 2));
                expr_free(dn);
            }
        }
        Expr** tr = malloc((ng ? ng : 1) * sizeof(Expr*));
        bool ok = true;
        for (size_t g = 0; g < ng; g++) {
            /* num[g] is the sum of the group's terms */
            tr[g] = ok ? rs_trace_term(num[g], p, z, n) : NULL;
            if (!tr[g]) ok = false;
            expr_free(num[g]);
            expr_free(den[g]);
        }
        if (ok)
            out = rs_ev("Together", (Expr*[]){ expr_new_function(expr_new_symbol(SYM_Plus), tr, ng) }, 1);
        else
            for (size_t g = 0; g < ng; g++) if (tr[g]) expr_free(tr[g]);
        free(tr); free(den); free(num);
        if (Bx) expr_free(Bx);
    }
done:
    if (p) expr_free(p);
    if (B) expr_free(B);
    expr_free(z);
    out = rs_unabstract(out, &A);
    rs_abstract_free(&A);
    if (!out && !eval_abort_raised()) rs_note_decline(poly_key, body_key, memo_h);   /* an abort is not a decline */
    expr_free(poly_key);
    expr_free(body_key);
    return out;
}

static Expr* substitute_bvar_with_slot(Expr* e, const char* bvar_name);

/* RootSum#3: Function[{t}, body] and Function[t, body] as the slot form
 * Function[body /. t -> #1] the RootSum engines read; NULL for any other
 * shape (a slot-form Function is used as given). */
static Expr* rootsum_slot_form(const Expr* f) {
    const Expr* v = named_fn_param(f);
    if (!v || bvar_in_slot_function(f->data.function.args[1], v->data.symbol.name, false))
        return NULL;
    Expr* body = substitute_bvar_with_slot(f->data.function.args[1], v->data.symbol.name);
    return expr_new_function(expr_new_symbol(SYM_Function), (Expr*[]){ body }, 1);
}

/* Is `f` a literal Function with an Evaluate[...] argument (Function[Evaluate[
 * body]], Function[t, Evaluate[body]])? */
static bool rootsum_fn_has_evaluate(const Expr* f) {
    if (f->type != EXPR_FUNCTION || f->data.function.head->type != EXPR_SYMBOL ||
        f->data.function.head->data.symbol.name != SYM_Function) return false;
    for (size_t i = 0; i < f->data.function.arg_count; i++) {
        const Expr* a = f->data.function.args[i];
        if (a->type == EXPR_FUNCTION && a->data.function.head->type == EXPR_SYMBOL &&
            a->data.function.head->data.symbol.name == SYM_Evaluate) return true;
    }
    return false;
}

/* Does the body of the Function `f` hold an unevaluated operator call --
 * D[...], Dt[...], ReplaceAll or ReplaceRepeated?  RootSum is HoldAll and
 * Function holds its body, so RootSum[p, (# D[Log[x - #], x]) &] keeps the D
 * as a call.  Every reader of the body then misreads it as a function of its
 * arguments, exactly as with Evaluate above: D threaded through it as
 * Derivative[0, 1][D][...], and PossibleZeroQ's sampler, substituting x -> 3,
 * built D[Log[3 - #], 3] and called the sum zero -- so Integrate returned 0 for
 * the nonzero integrand 4/(x^2 - 2) (R6-D01).  The value of the body at a root
 * is what the sum means, so the body is evaluated once (in slot form, so the
 * bound variable cannot be captured by a global value). */
static bool rootsum_body_operator(const Expr* e) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    const Expr* h = e->data.function.head;
    if (h->type == EXPR_SYMBOL) {
        const char* n = h->data.symbol.name;
        if (n == SYM_D || n == SYM_Dt || n == SYM_ReplaceAll || n == SYM_ReplaceRepeated) return true;
    } else if (rootsum_body_operator(h)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (rootsum_body_operator(e->data.function.args[i])) return true;
    return false;
}

static Expr* builtin_rootsum(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count != 2) return NULL;
    /* RootSum is HoldAll, so a literal Function argument is never evaluated,
     * and an Evaluate in its body was never honoured: the idiom that builds a
     * summand from a computed expression, With[{v = ...}, RootSum[p,
     * Function[Evaluate[# Log[v /. t -> #]]]]], kept Evaluate[...] and the
     * ReplaceAll inside the body.  Every reader of the body then saw them as
     * calls: D threaded through them as Derivative[1][Evaluate][...] and
     * Derivative[1, 0][ReplaceAll][...], so the derivative of such a RootSum
     * was garbage (PossibleZeroQ, once it wrote a RootSum with an opaque
     * summand out over its roots, rightly refused it, and Bronstein's verifier
     * lost every RootSum log part built this way).  Evaluating the Function is
     * exactly what an unheld argument would get: Function is itself HoldAll,
     * so only the Evaluate-wrapped part is evaluated. */
    if (rootsum_fn_has_evaluate(res->data.function.args[0]) ||
        rootsum_fn_has_evaluate(res->data.function.args[1])) {
        Expr* a[2];
        for (int i = 0; i < 2; i++) {
            Expr* f = res->data.function.args[i];
            a[i] = rootsum_fn_has_evaluate(f) ? evaluate(f) : expr_copy(f);
        }
        return expr_new_function(expr_new_symbol(SYM_RootSum), a, 2);
    }
    Expr* fn1 = res->data.function.args[0];
    Expr* fn2 = res->data.function.args[1];
    /* A body holding an operator call (rootsum_body_operator): evaluate it once
     * in slot form.  The evaluated body holds no such call, so the rewrite
     * cannot repeat; when evaluation leaves the call in place (D of an unknown
     * variable form), keep the input rather than loop. */
    if (fn2->type == EXPR_FUNCTION && fn2->data.function.head->type == EXPR_SYMBOL &&
        fn2->data.function.head->data.symbol.name == SYM_Function &&
        rootsum_body_operator(fn2->data.function.args[fn2->data.function.arg_count - 1])) {
        Expr* sf = (fn2->data.function.arg_count == 1) ? expr_copy(fn2) : rootsum_slot_form(fn2);
        if (sf && sf->data.function.arg_count == 1) {
            Expr* body = evaluate(sf->data.function.args[0]);
            if (body && !rootsum_body_operator(body) && !eval_abort_raised()) {
                expr_free(sf);
                Expr* nf = expr_new_function(expr_new_symbol(SYM_Function), (Expr*[]){ body }, 1);
                return expr_new_function(expr_new_symbol(SYM_RootSum),
                    (Expr*[]){ expr_copy(fn1), nf }, 2);
            }
            if (body) expr_free(body);
        }
        if (sf) expr_free(sf);
    }
    /* RootSum is HoldAll, so a Function-valued symbol (pf = Function[...];
     * RootSum[pf, ...]) reaches here unevaluated.  Resolve such a symbol to its
     * value so the Lagrange path sees a literal Function. */
    Expr* ev1 = (fn1->type == EXPR_SYMBOL) ? evaluate(fn1) : rootsum_slot_form(fn1);
    Expr* ev2 = (fn2->type == EXPR_SYMBOL) ? evaluate(fn2) : rootsum_slot_form(fn2);
    Expr* simplified = rootsum_try_lagrange(ev1 ? ev1 : fn1, ev2 ? ev2 : fn2);
    if (!simplified) simplified = rootsum_try_rational(ev1 ? ev1 : fn1, ev2 ? ev2 : fn2);
    if (!simplified) simplified = rootsum_try_numeric(ev1 ? ev1 : fn1, ev2 ? ev2 : fn2);
    if (ev1) expr_free(ev1);
    if (ev2) expr_free(ev2);
    if (simplified) return simplified;
    return NULL;
}

/* Replace every occurrence of `bvar` (a symbol) in `e` with Slot[1].
 * Walks the tree in place, returning a freshly allocated copy. */
static Expr* substitute_bvar_with_slot(Expr* e, const char* bvar_name) {
    if (!e) return NULL;
    if (e->type == EXPR_SYMBOL && strcmp(e->data.symbol.name, bvar_name) == 0) {
        return expr_new_function(expr_new_symbol(SYM_Slot),
            (Expr*[]){ expr_new_integer(1) }, 1);
    }
    if (e->type != EXPR_FUNCTION) return expr_copy(e);
    Expr* head = substitute_bvar_with_slot(e->data.function.head, bvar_name);
    size_t n = e->data.function.arg_count;
    Expr** args = malloc(sizeof(Expr*) * (n ? n : 1));
    for (size_t i = 0; i < n; i++) {
        args[i] = substitute_bvar_with_slot(e->data.function.args[i], bvar_name);
    }
    Expr* out = expr_new_function(head, args, n);
    free(args);
    return out;
}

/* Replace every occurrence of the symbol named `name` in `e` with a copy of
 * `repl` (used to turn the reduced root-variable polynomial back into a
 * function of the external variable x). Returns a fresh copy. */
static Expr* subst_symbol(Expr* e, const char* name, Expr* repl) {
    if (!e) return NULL;
    if (e->type == EXPR_SYMBOL && strcmp(e->data.symbol.name, name) == 0)
        return expr_copy(repl);
    if (e->type != EXPR_FUNCTION) return expr_copy(e);
    Expr* head = subst_symbol(e->data.function.head, name, repl);
    size_t n = e->data.function.arg_count;
    Expr** args = malloc(sizeof(Expr*) * (n ? n : 1));
    for (size_t i = 0; i < n; i++)
        args[i] = subst_symbol(e->data.function.args[i], name, repl);
    Expr* out = expr_new_function(head, args, n);
    free(args);
    return out;
}

/* True if the univariate polynomial `poly_var` (in variable `var`) is squarefree
 * over Q -- required for the Rothstein-Trager reduction below to be valid. */
static bool rootsum_poly_squarefree(Expr* poly_var, Expr* var) {
    Expr* q = expr_new_function(expr_new_symbol(SYM_SquareFreeQ),
        (Expr*[]){ expr_copy(poly_var), expr_copy(var) }, 2);
    Expr* r = eval_and_free(q);
    bool sf = r && r->type == EXPR_SYMBOL && r->data.symbol.name == SYM_True;
    if (r) expr_free(r);
    return sf;
}

Expr* root_make_rootsum(Expr* bvar, Expr* poly, Expr* body) {
    /* Convert to the Mathematica-canonical Slot form:
     *   RootSum[Function[poly_in_slot1], Function[body_in_slot1]]
     * where every occurrence of `bvar` in `poly` and `body` becomes
     * `Slot[1]`.  This matches `(... &)` syntax (1-arg Function) and
     * keeps the held output free of internal context-qualified
     * symbols like Integrate`Private`t.  The 2-arg `Function[t, expr]`
     * form is also accepted by D[RootSum, x] in src/deriv.c for back-
     * compat, but the Slot form is what we emit going forward. */
    if (bvar && bvar->type == EXPR_SYMBOL) {
        const char* name = bvar->data.symbol.name;
        Expr* poly_s = substitute_bvar_with_slot(poly, name);
        Expr* body_s = substitute_bvar_with_slot(body, name);
        expr_free(bvar); expr_free(poly); expr_free(body);

        Expr* fn1 = expr_new_function(expr_new_symbol(SYM_Function),
            (Expr*[]){ poly_s }, 1);
        Expr* fn2 = expr_new_function(expr_new_symbol(SYM_Function),
            (Expr*[]){ body_s }, 1);
        return expr_new_function(expr_new_symbol(SYM_RootSum),
            (Expr*[]){ fn1, fn2 }, 2);
    }

    /* Defensive fallback for non-symbol bvar: original 2-arg form. */
    Expr* fn1_args[2] = { bvar, poly };
    Expr* fn1 = expr_new_function(expr_new_symbol(SYM_Function), fn1_args, 2);

    Expr* fn2_args[2] = { expr_copy(bvar), body };
    Expr* fn2 = expr_new_function(expr_new_symbol(SYM_Function), fn2_args, 2);

    Expr* rs_args[2] = { fn1, fn2 };
    return expr_new_function(expr_new_symbol(SYM_RootSum), rs_args, 2);
}

/* Expand RootSum[Function[p], Function[body]] into the explicit Plus of
 * body[Slot[1] -> Root[Function[p], k]] for k = 1..deg(p).  Returns NULL if
 * `rs` is not a two-Function RootSum or the degree can't be read.  Used by N to
 * sum a RootSum over its (numericalised) roots -- this is what makes
 * N[RootSum[Function[z, z^3+z+1], Function[z, z Log[x-z]]] /. x->1/3, 30]
 * evaluate (docs/notes/MATHILDA_DIVERGENCES.md A12, numeric path).  Caller owns the
 * result. */
Expr* rootsum_expand_over_roots(const Expr* rs) {
    return rootsum_expand_over_roots_map(rs, NULL, NULL);
}

/* rootsum_expand_over_roots with each Root[Function[p], k] passed through
 * `map` (when non-NULL) before it is substituted into the body.  `map` borrows
 * the Root and returns a freshly owned replacement, or NULL to abandon the
 * whole expansion (this function then returns NULL: the sum is expanded over
 * every root or not at all).  ToRadicals uses it to write each root in
 * radicals. */
Expr* rootsum_expand_over_roots_map(const Expr* rs,
                                    Expr* (*map)(const Expr* root, void* ctx),
                                    void* ctx) {
    if (!rs || rs->type != EXPR_FUNCTION
        || rs->data.function.head->type != EXPR_SYMBOL
        || rs->data.function.head->data.symbol.name != SYM_RootSum
        || rs->data.function.arg_count != 2) return NULL;
    Expr* poly = rootsum_fn_body_slot(rs->data.function.args[0]);   /* Slot[1] form */
    Expr* body = rootsum_fn_body_slot(rs->data.function.args[1]);
    /* A named body whose parameter occurs inside a nested slot function stays
     * named: it is instantiated by symbol substitution below. */
    const Expr* bv = body ? NULL : named_fn_param(rs->data.function.args[1]);
    if (!poly || (!body && !bv)) { if (poly) expr_free(poly); if (body) expr_free(body); return NULL; }

    Expr* rv = expr_new_symbol("RootSum$sv");
    Expr* poly_rv = subst_slot1(poly, rv);
    int deg = get_degree_poly(poly_rv, rv);
    expr_free(poly_rv); expr_free(rv);
    if (deg < 1) { expr_free(poly); expr_free(body); return NULL; }

    Expr** terms = malloc(sizeof(Expr*) * (size_t)deg);
    for (int k = 1; k <= deg; k++) {
        Expr* fn = expr_new_function(expr_new_symbol(SYM_Function),
            (Expr*[]){ expr_copy(poly) }, 1);
        Expr* rootk = expr_new_function(expr_new_symbol(SYM_Root),
            (Expr*[]){ fn, expr_new_integer(k) }, 2);
        if (map) {
            Expr* mapped = map(rootk, ctx);
            expr_free(rootk);
            if (!mapped) {
                for (int j = 0; j < k - 1; j++) expr_free(terms[j]);
                free(terms);
                expr_free(poly); if (body) expr_free(body);
                return NULL;
            }
            rootk = mapped;
        }
        terms[k - 1] = body ? subst_slot1(body, rootk)
                            : subst_symbol(rs->data.function.args[1]->data.function.args[1],
                                           bv->data.symbol.name, rootk);
        expr_free(rootk);
    }
    expr_free(poly); if (body) expr_free(body);
    Expr* out = (deg == 1) ? terms[0]
              : expr_new_function(expr_new_symbol(SYM_Plus), terms, (size_t)deg);
    free(terms);
    return out;
}

void root_init(void) {
    symtab_add_builtin("Root", builtin_root);
    /* NHoldAll, as in the reference: k must evaluate (Table[Root[f, k], {k, 3}],
     * k = 2; Root[f, k]), while the Function argument holds its own body. */
    symtab_get_def("Root")->attributes |= ATTR_PROTECTED | ATTR_NHOLDALL;
    symtab_set_docstring("Root",
        "Root[Function[t, p[t]], k]\n"
        "\tRepresents the k-th root of the univariate polynomial p in the\n"
        "\tvariable t. k is canonical: real roots first ascending, then\n"
        "\tcomplex roots ordered by Re ascending, |Im| ascending, with the\n"
        "\tnegative-Im member of each conjugate pair first. N[Root[..]]\n"
        "\tand N[Root[..], prec] return a numerical approximation via a\n"
        "\tcompanion-matrix + Sturm + Newton pipeline.\n"
        "Root[{f, x0}]\n"
        "\tRepresents the real root of the (transcendental) function f, a pure\n"
        "\tfunction of #1, lying at the approximation x0, e.g.\n"
        "\tRoot[{-2 Sin[#1] + #1 &, 1.89549}].  The root is certified simple and\n"
        "\tunique near x0 by interval Newton; N refines it to any precision.\n"
        "\tReduce returns such objects for exp-trig-polynomial breakpoints.");

    symtab_add_builtin("RootSum", builtin_rootsum);
    /* {Protected}, as in the reference: the arguments evaluate (Function holds
     * its own body), so a Function-valued symbol is its Function.  HoldAll kept
     * RootSum[p, g] with g = Function[t, c Log[x - t]] as the bare symbol g,
     * and D[RootSum[p, g], x] was 0. */
    symtab_get_def("RootSum")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("RootSum",
        "RootSum[Function[t, p[t]], Function[t, body[t]]]\n"
        "\tThe formal sum of body[\\[Alpha]] over the roots \\[Alpha] of\n"
        "\tp[\\[Alpha]] == 0.  Held symbolic form, used by the rational\n"
        "\tintegrator's NaiveLogPart fallback when the logarithmic part\n"
        "\tcannot be expressed in closed-form real elementary functions.\n"
        "\tDifferentiation threads through the body Function:\n"
        "\t  D[RootSum[f1, Function[t, body]], x]\n"
        "\t    == RootSum[f1, Function[t, D[body, x]]].");
}
