/* integrate_newton_leibniz.c
 *
 * Definite integration by the Newton-Leibniz rule (the fundamental theorem
 * of calculus).  See integrate_newton_leibniz.h for the overview.
 *
 * Pipeline for Integrate[f, {x, a, b}]:
 *
 *   1. F = Integrate[f, x]            -- reuse the indefinite cascade.
 *      If F still contains an unevaluated Integrate, or is not finite (holds
 *      Indeterminate / ComplexInfinity), bail (NULL) silently: we never
 *      fabricate a value -- nor a divergence -- for an integrand we cannot
 *      antidifferentiate.
 *
 *   2. Locate the real singular points of f and F strictly inside (a, b)
 *      (poles of the rational part -- denominator roots).  If any pole's
 *      position is undecidable (symbolic coefficients / bounds), bail (NULL)
 *      rather than risk a wrong answer.
 *
 *   3. Split [a, b] at the interior poles into segments [p_i, p_{i+1}] and
 *      form the telescoping sum
 *          Sum_i ( F(p_{i+1}^-) - F(p_i^+) ).
 *      Each boundary is evaluated with the Limit engine: a plain limit at
 *      infinite endpoints, a one-sided limit ("FromBelow"/"FromAbove") at
 *      interior poles, and direct substitution at ordinary finite endpoints
 *      (falling back to a one-sided limit when substitution is singular).
 *      This is where improper integrals acquire their correct finite value;
 *      a genuinely divergent one surfaces a divergence sentinel, which is
 *      reported as Integrate::idiv (the integral stays unevaluated).
 *
 * Branch-form antiderivatives.  Many continuous integrands (e.g. 1/(2+Cos[x]))
 * antidifferentiate to an ALREADY-CONTINUOUS branch form: the Weierstrass
 * integrator emits F = ArcTan[Tan[x/2]...] + K Floor[(x-b)/(2Pi)], where the
 * Floor step exactly cancels the ArcTan jump so F is continuous on (a, b).  For
 * such F, F(b)-F(a) by plain substitution is already the correct value; there
 * is no interior discontinuity to split at (and the Limit engine could not take
 * a one-sided limit through Floor anyway).  We therefore (i) detect poles on the
 * integrand f ONLY -- a continuous f has an antiderivative with no poles of its
 * own -- and (ii) guard the result: antiderivatives that could carry a genuine
 * UNCORRECTED branch jump (step heads, or an inverse-trig node sitting over a
 * pole-bearing trig head) are cross-checked against NIntegrate and bail rather
 * than return a wrong number.  A genuinely divergent integral emits
 * Integrate::idiv and is left unevaluated (Mathematica-faithful).
 */

#include "integrate_newton_leibniz.h"
#include "integrate.h"   /* integrate_display_form */
#include "expr.h"
#include "eval.h"
#include "symtab.h"
#include "attr.h"
#include "arithmetic.h"
#include "sym_names.h"
#include "print.h"
#include "parse.h"     /* the RootSum expansion rule of nl_jump_corrected */
#include "message.h"   /* mth_message: Quiet/Check funnel */
#include "limit.h"     /* limit_head_has_finite_cut_at_infinity */
#include "numeric.h"
#include "integrate_sample.h"   /* integrate_sample_region_point, the numeric probe */
#include "integrate_converge.h"  /* integrate_conv_point: the shared certificate */
#include "poly/flint_qqbar.h"     /* flint_qqbar_is_constant_algebraic */
#include "simp.h"             /* AssumeCtx: the numeric ranges of nl_param_range */

#include <stdbool.h>
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* -------------------------------------------------------------------------
 * Small expression-construction / evaluation helpers.
 * ---------------------------------------------------------------------- */

static Expr* mk_sym(const char* s) { return expr_new_symbol(s); }

static Expr* mk_fn1(const char* head, Expr* a) {
    return expr_new_function(mk_sym(head), (Expr*[]){ a }, 1);
}
static Expr* mk_fn2(const char* head, Expr* a, Expr* b) {
    return expr_new_function(mk_sym(head), (Expr*[]){ a, b }, 2);
}
static Expr* mk_fn3(const char* head, Expr* a, Expr* b, Expr* c) {
    return expr_new_function(mk_sym(head), (Expr*[]){ a, b, c }, 3);
}
static Expr* mk_fn4(const char* head, Expr* a, Expr* b, Expr* c, Expr* d) {
    return expr_new_function(mk_sym(head), (Expr*[]){ a, b, c, d }, 4);
}

/* Evaluate `call`, free the call expression, return the result. */
static Expr* eval_take(Expr* call) {
    Expr* r = evaluate(call);
    expr_free(call);
    return r;
}

/* True iff `e` is the compound `name[...]` (by head name, not interned ptr). */
static bool head_name_is(const Expr* e, const char* name) {
    return e && e->type == EXPR_FUNCTION &&
           e->data.function.head->type == EXPR_SYMBOL &&
           strcmp(e->data.function.head->data.symbol.name, name) == 0;
}

/* True iff any subexpression of `e` is a call with head `name`. */
static bool contains_head(const Expr* e, const char* name) {
    if (!e) return false;
    if (head_name_is(e, name)) return true;
    if (e->type != EXPR_FUNCTION) return false;
    if (contains_head(e->data.function.head, name)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (contains_head(e->data.function.args[i], name)) return true;
    return false;
}

/* True iff the symbol `x` occurs anywhere in `e`. */
static bool contains_symbol(const Expr* e, const Expr* x) {
    if (!e) return false;
    if (e->type == EXPR_SYMBOL)
        return e->data.symbol.name == x->data.symbol.name;
    if (e->type != EXPR_FUNCTION) return false;
    if (contains_symbol(e->data.function.head, x)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (contains_symbol(e->data.function.args[i], x)) return true;
    return false;
}

/* True iff some subexpression is `heads[i][...]` (any i) AND contains `x`. */
static bool contains_any_head_over_x(const Expr* e, const Expr* x,
                                     const char* const* heads, size_t nh) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    for (size_t i = 0; i < nh; i++)
        if (head_name_is(e, heads[i]) && contains_symbol(e, x)) return true;
    if (contains_any_head_over_x(e->data.function.head, x, heads, nh)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (contains_any_head_over_x(e->data.function.args[i], x, heads, nh))
            return true;
    return false;
}

/* Step / piecewise heads over x: the pieces the Floor continuity-correction is
 * built from, and what the Limit engine cannot see through. */
static bool nl_has_step_head(const Expr* F, const Expr* x) {
    static const char* const H[] = { "Floor", "Ceiling", "Round", "Sign",
                                     "UnitStep", "Piecewise", "Mod", "Quotient" };
    return contains_any_head_over_x(F, x, H, sizeof H / sizeof *H);
}

/* An incomplete elliptic integral over x.  Its amplitude is typically
 * ArcSin[g(x)], real only where |g| <= 1, and the antiderivative is written for
 * one branch of the radical: on another interval it is an antiderivative of
 * -f, or complex.  Integrate[Sqrt[(5/4 - x)(x - 5/8)/(7/4 - x)], x] has
 * ArcSin[Sqrt[9/(8 (x - 5/8))]], and on [5/6, 5/4] (argument > 1) it telescoped
 * to -0.12793 for an integral of +0.12793 (Mathar M6771). */
static bool nl_has_elliptic_head(const Expr* F, const Expr* x) {
    static const char* const H[] = { "EllipticF", "EllipticE", "EllipticPi" };
    return contains_any_head_over_x(F, x, H, sizeof H / sizeof *H);
}

/* An inverse-circular/hyperbolic node whose subtree contains a pole-bearing
 * trig head over x (e.g. ArcTan[Tan[x/2]/Sqrt[3]]).  This is the fingerprint of
 * a branch antiderivative whose jump may be uncorrected (no accompanying step
 * term), so it must be validated before we trust F(b)-F(a). */
static bool nl_has_arctrig_over_pole(const Expr* e, const Expr* x) {
    static const char* const INV[]  = { "ArcTan", "ArcCot", "ArcTanh", "ArcCoth" };
    static const char* const POLE[] = { "Tan", "Cot", "Sec", "Csc" };
    if (!e || e->type != EXPR_FUNCTION) return false;
    for (size_t i = 0; i < sizeof INV / sizeof *INV; i++)
        if (head_name_is(e, INV[i]) &&
            contains_any_head_over_x(e, x, POLE, sizeof POLE / sizeof *POLE))
            return true;
    if (nl_has_arctrig_over_pole(e->data.function.head, x)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (nl_has_arctrig_over_pole(e->data.function.args[i], x)) return true;
    return false;
}

/* True iff `e` contains a Power with a negative exponent whose base depends on
 * x: a denominator that can vanish on the real line. */
static bool nl_has_x_denominator(const Expr* e, const Expr* x) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    if (head_name_is(e, "Power") && e->data.function.arg_count == 2) {
        const Expr* ex = e->data.function.args[1];
        bool neg = (ex->type == EXPR_INTEGER && ex->data.integer < 0) ||
                   (head_name_is(ex, "Rational") && ex->data.function.arg_count == 2 &&
                    ex->data.function.args[0]->type == EXPR_INTEGER &&
                    ex->data.function.args[0]->data.integer < 0);
        if (neg && contains_symbol(e->data.function.args[0], x)) return true;
    }
    if (nl_has_x_denominator(e->data.function.head, x)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (nl_has_x_denominator(e->data.function.args[i], x)) return true;
    return false;
}

/* An ArcTan / ArcCot of a quotient over x, e.g. -ArcTan[Sqrt[1 - x^2]/x]: the
 * form a complex logarithm takes in real form.  It jumps by Pi wherever the
 * quotient's denominator crosses zero, so F(b) - F(a) is wrong when that
 * happens inside (a, b) -- the antiderivative is only piecewise continuous.
 * Same fingerprint class as nl_has_arctrig_over_pole: validate before trusting
 * -- unless its poles are proved absent from (a, b), nl_arctan_quotient_hazard
 * below. */

/* ---- the ArcTan-of-a-quotient hazard, decided exactly (issue #273) --------
 *
 * ArcTan[u] (one argument) is continuous wherever u is finite, so it can jump
 * only at a pole of u; for u algebraic in x (Plus, Times, rational powers, and
 * x-free factors) a pole is a zero of the base of a negative power.  When every
 * such base is PROVED nonvanishing on the open interval (a, b) -- Reduce of
 * base == 0 && a < x < b && assumptions, over every variable it names, is
 * False -- the kernel is continuous there and no numeric cross-check is
 * needed.  That cross-check cannot run on a symbolic parameter, so the
 * semicircle Integrate[Sqrt[1 + a - y^2], {y, -Sqrt[1 + a], Sqrt[1 + a]},
 * Assumptions -> a > 0] (and the same on {-1, 1}) stayed unevaluated: its
 * antiderivative's ArcTan[y/Sqrt[1 + a - y^2]] has its poles at the endpoints,
 * which the one-sided endpoint limits handle. */
static bool nl_is_algebraic_in(const Expr* e, const Expr* x) {
    if (!contains_symbol(e, x)) return true;
    if (e->type == EXPR_SYMBOL) return true;
    if (e->type != EXPR_FUNCTION) return true;
    if (head_name_is(e, "Plus") || head_name_is(e, "Times")) {
        for (size_t i = 0; i < e->data.function.arg_count; i++)
            if (!nl_is_algebraic_in(e->data.function.args[i], x)) return false;
        return true;
    }
    if (head_name_is(e, "Power") && e->data.function.arg_count == 2) {
        const Expr* ex = e->data.function.args[1];
        bool rat = ex->type == EXPR_INTEGER ||
                   (head_name_is(ex, "Rational") && ex->data.function.arg_count == 2);
        return rat && nl_is_algebraic_in(e->data.function.args[0], x);
    }
    return false;
}

/* The bases of the negative powers in `e` that depend on x, appended. */
static void nl_neg_power_bases(const Expr* e, const Expr* x, Expr*** v, size_t* n) {
    if (!e || e->type != EXPR_FUNCTION) return;
    if (head_name_is(e, "Power") && e->data.function.arg_count == 2) {
        const Expr* ex = e->data.function.args[1];
        bool neg = (ex->type == EXPR_INTEGER && ex->data.integer < 0) ||
                   (head_name_is(ex, "Rational") && ex->data.function.arg_count == 2 &&
                    ex->data.function.args[0]->type == EXPR_INTEGER &&
                    ex->data.function.args[0]->data.integer < 0);
        if (neg && contains_symbol(e->data.function.args[0], x)) {
            *v = realloc(*v, (*n + 1) * sizeof(Expr*));
            (*v)[(*n)++] = expr_copy(e->data.function.args[0]);
        }
    }
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        nl_neg_power_bases(e->data.function.args[i], x, v, n);
}

/* The distinct non-numeric symbol leaves of `e` (not heads), appended: the
 * variables a Reduce certificate quantifies over. */
static void nl_collect_param_syms(const Expr* e, Expr*** v, size_t* n) {
    if (!e) return;
    if (e->type == EXPR_SYMBOL) {
        if (expr_is_numeric_quantity((Expr*)e)) return;
        const char* nm = e->data.symbol.name;
        if (!strcmp(nm, "True") || !strcmp(nm, "False") || !strcmp(nm, "Infinity")) return;
        for (size_t i = 0; i < *n; i++) if ((*v)[i]->data.symbol.name == nm) return;
        *v = realloc(*v, (*n + 1) * sizeof(Expr*));
        (*v)[(*n)++] = expr_copy((Expr*)e);
        return;
    }
    if (e->type != EXPR_FUNCTION) return;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        nl_collect_param_syms(e->data.function.args[i], v, n);
}

/* g (x-dependent, algebraic) proved to have no zero with x in (a, b). */
static bool nl_proved_nonvanishing(const Expr* g, const Expr* x, Expr* a, Expr* b,
                                   Expr* assumptions) {
    /* A radical vanishes where its radicand does: reduce to the radicand. */
    while (head_name_is(g, "Power") && g->data.function.arg_count == 2)
        g = g->data.function.args[0];
    Expr* conds = mk_fn2("Equal", expr_copy((Expr*)g), expr_new_integer(0));
    if (!is_neg_infinity_form(a))
        conds = mk_fn2("And", conds, mk_fn2("Less", expr_copy(a), expr_copy((Expr*)x)));
    if (!is_infinity_sym(b))
        conds = mk_fn2("And", conds, mk_fn2("Less", expr_copy((Expr*)x), expr_copy(b)));
    if (assumptions) conds = mk_fn2("And", conds, expr_copy(assumptions));
    /* every variable: x and the parameters (non-numeric symbol leaves) */
    Expr** syms = NULL; size_t ns = 0;
    nl_collect_param_syms(conds, &syms, &ns);
    Expr* vs = expr_new_function(mk_sym("List"), syms, ns);
    free(syms);
    mth_msg_suppress_push();
    unsigned long fired = mth_msg_fired_count();
    Expr* r = eval_take(mk_fn3("Reduce", conds, vs, mk_sym("Reals")));
    mth_msg_fired_restore(fired);
    mth_msg_suppress_pop();
    bool ok = r && r->type == EXPR_SYMBOL && strcmp(r->data.symbol.name, "False") == 0;
    if (r) expr_free(r);
    return ok;
}

/* nl_has_arctan_of_quotient, with each candidate's poles tested: true unless
 * every ArcTan / ArcCot of an x-quotient in F is proved continuous on (a, b). */
/* a < b proved (numerically for numeric bounds, else by Refine under the
 * assumptions): the open interval (a, b) of the certificate is the range, and
 * the endpoint limits approach a from above and b from below.  Without it
 * the range may be reversed -- Integrate[Sqrt[s^2 - x^2], {x, 0, s}] for an
 * unconstrained s -- where (a, b) is empty and the certificate vacuous. */
static bool nl_forward_range(Expr* a, Expr* b, Expr* assumptions) {
    if (is_neg_infinity_form(a) || is_infinity_sym(b)) return true;
    Expr* call = assumptions ? mk_fn2("Refine", mk_fn2("Less", expr_copy(a), expr_copy(b)),
                                      expr_copy(assumptions))
                             : mk_fn1("Refine", mk_fn2("Less", expr_copy(a), expr_copy(b)));
    Expr* r = eval_take(call);
    bool ok = r && r->type == EXPR_SYMBOL && strcmp(r->data.symbol.name, "True") == 0;
    if (r) expr_free(r);
    return ok;
}

static bool nl_arctan_quotient_hazard(const Expr* e, const Expr* x, Expr* a, Expr* b,
                                      Expr* assumptions);

/* Entry: the per-kernel certificate needs a proved forward range. */
static bool nl_arctan_quotient_hazard_top(const Expr* F, const Expr* x, Expr* a, Expr* b,
                                          Expr* assumptions) {
    if (!nl_has_x_denominator(F, x)) return false;
    bool fwd = nl_forward_range(a, b, assumptions);
    return nl_arctan_quotient_hazard(F, x, fwd ? a : NULL, fwd ? b : NULL, assumptions);
}

static bool nl_arctan_quotient_hazard(const Expr* e, const Expr* x, Expr* a, Expr* b,
                                      Expr* assumptions) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    if ((head_name_is(e, "ArcTan") || head_name_is(e, "ArcCot")) &&
        e->data.function.arg_count == 1 &&
        nl_has_x_denominator(e->data.function.args[0], x)) {
        const Expr* u = e->data.function.args[0];
        if (!a || !b || !nl_is_algebraic_in(u, x)) return true;   /* no certificate */
        Expr** bs = NULL; size_t nb = 0;
        nl_neg_power_bases(u, x, &bs, &nb);
        bool hazard = nb == 0;
        for (size_t i = 0; i < nb; i++) {
            if (!hazard && !nl_proved_nonvanishing(bs[i], x, a, b, assumptions)) hazard = true;
            expr_free(bs[i]);
        }
        free(bs);
        if (hazard) return true;
    }
    if (nl_arctan_quotient_hazard(e->data.function.head, x, a, b, assumptions)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (nl_arctan_quotient_hazard(e->data.function.args[i], x, a, b, assumptions)) return true;
    return false;
}

/* -------------------------------------------------------------------------
 * Numeric classification of bounds / roots.
 * ---------------------------------------------------------------------- */

/* Extract a machine double from an already-numeric leaf.  Returns false for
 * anything that is not a concrete real number. */
static bool nl_real_double(const Expr* e, double* out) {
    switch (e->type) {
        case EXPR_INTEGER: *out = (double)e->data.integer; return true;
        case EXPR_REAL:    *out = e->data.real;            return true;
        case EXPR_BIGINT:  *out = numeric_mpz_to_double(e->data.bigint); return true;
#ifdef USE_MPFR
        case EXPR_MPFR:    *out = mpfr_get_d(e->data.mpfr, MPFR_RNDN); return true;
#endif
        default: break;
    }
    int64_t n, d;
    if (is_rational((Expr*)e, &n, &d) && d != 0) {
        *out = (double)n / (double)d;
        return true;
    }
    return false;
}

/* Classify `e` numerically via N[e].
 *   0 = not a real number (symbolic, or genuinely complex);
 *   1 = finite real  (value in *val);
 *   2 = +Infinity;
 *   3 = -Infinity.                                                        */
static int nl_numeric(Expr* e, double* val) {
    if (is_infinity_sym(e))      return 2;
    if (is_neg_infinity_form(e)) return 3;

    Expr* n = eval_take(mk_fn1("N", expr_copy(e)));
    if (!n) return 0;

    int r = 0;
    if (is_infinity_sym(n))           r = 2;
    else if (is_neg_infinity_form(n)) r = 3;
    else {
        Expr* re = NULL; Expr* im = NULL;
        if (is_complex(n, &re, &im)) {
            /* On the real axis only when the imaginary part vanishes. */
            if (expr_numeric_sign(im) == 0 && nl_real_double(re, val)) r = 1;
        } else if (nl_real_double(n, val)) {
            r = 1;
        }
    }
    expr_free(n);
    return r;
}

/* Interval classification of a finite real root `rv` against [a, b]. */
typedef enum { NL_EXTERIOR = 0, NL_INTERIOR = 1, NL_UNKNOWN = 2 } NLClass;

/* Small relative tolerance for endpoint coincidence. */
static bool nl_close(double u, double v) {
    double s = fabs(u) + fabs(v) + 1.0;
    return fabs(u - v) <= 1e-12 * s;
}

/* Is finite `rv` strictly greater than the bound classified by (kind, val)?
 * kind: 1 finite (value in val), 2 +Infinity, 3 -Infinity.  A finite rv is
 * always above -Infinity and never above +Infinity. */
static bool nl_rv_above(double rv, int kind, double val) {
    if (kind == 3) return true;     /* rv > -Infinity */
    if (kind == 2) return false;    /* rv > +Infinity is impossible */
    return (rv > val) && !nl_close(rv, val);
}

/* Is finite `rv` strictly less than the bound (kind, val)? */
static bool nl_rv_below(double rv, int kind, double val) {
    if (kind == 3) return false;    /* rv < -Infinity is impossible */
    if (kind == 2) return true;     /* rv < +Infinity */
    return (rv < val) && !nl_close(rv, val);
}

/* Classify a finite real root `rv` against the integration endpoints a, b.
 * Order-INDEPENDENT: the pole is interior iff it lies strictly between a and b
 * regardless of whether a < b or a > b (reversed limits), so a divergent
 * integral is caught for both orientations rather than silently producing a
 * wrong (branch-form) value for the reversed case. */
static NLClass nl_classify(double rv, Expr* a, Expr* b) {
    double av, bv;
    int ak = nl_numeric(a, &av);
    int bk = nl_numeric(b, &bv);
    if (ak == 0 || bk == 0) return NL_UNKNOWN;   /* symbolic bound */

    /* Strictly between a and b in either orientation. */
    bool between = (nl_rv_above(rv, ak, av) && nl_rv_below(rv, bk, bv)) ||
                   (nl_rv_below(rv, ak, av) && nl_rv_above(rv, bk, bv));
    return between ? NL_INTERIOR : NL_EXTERIOR;
}

/* True iff Refine[pred, as] proves `pred` to the symbol True.  Consumes pred.
 * Quiet: an internal classification probe; a Solve::nongen note from a
 * parametric inequality must not surface from Integrate. */
static bool nl_refine_true(Expr* pred, Expr* as) {
    Expr* inner = as ? mk_fn2("Refine", pred, expr_copy(as)) : mk_fn1("Refine", pred);
    Expr* r = eval_take(mk_fn1("Quiet", inner));
    bool t = r && r->type == EXPR_SYMBOL && r->data.symbol.name == SYM_True;
    if (r) expr_free(r);
    return t;
}

/* Assumption-aware classification of a (possibly symbolic) root EXPRESSION `val`
 * against the endpoints a, b, used when a numeric decision is impossible (a
 * symbolic root like x = a, or a symbolic bound) and Assumptions are supplied.
 * INTERIOR iff provably strictly between a and b (either orientation); EXTERIOR
 * iff provably at-or-outside an endpoint (so an integration endpoint x = a is
 * EXTERIOR, not a split point); otherwise UNKNOWN. */
static NLClass nl_classify_symbolic(Expr* val, Expr* a, Expr* b, Expr* as) {
    if (!as) return NL_UNKNOWN;
    Expr* in = mk_fn2("Or",
        mk_fn2("And", mk_fn2("Less", expr_copy(a), expr_copy(val)),
                      mk_fn2("Less", expr_copy(val), expr_copy(b))),
        mk_fn2("And", mk_fn2("Less", expr_copy(b), expr_copy(val)),
                      mk_fn2("Less", expr_copy(val), expr_copy(a))));
    if (nl_refine_true(in, as)) return NL_INTERIOR;
    Expr* ext = mk_fn2("Or",
        mk_fn2("And", mk_fn2("LessEqual", expr_copy(val), expr_copy(a)),
                      mk_fn2("LessEqual", expr_copy(val), expr_copy(b))),
        mk_fn2("And", mk_fn2("GreaterEqual", expr_copy(val), expr_copy(a)),
                      mk_fn2("GreaterEqual", expr_copy(val), expr_copy(b))));
    if (nl_refine_true(ext, as)) return NL_EXTERIOR;
    return NL_UNKNOWN;
}

/* -------------------------------------------------------------------------
 * Interior-pole detection.
 * ---------------------------------------------------------------------- */

typedef struct {
    Expr** pts;   /* owned copies of the interior pole expressions           */
    double* vals; /* their numeric values, used for ordering / dedup         */
    size_t n, cap;
    bool undecidable; /* a pole exists whose interior-ness we cannot decide  */
    /* The set holds SYMBOLIC interior poles (x = a, proved interior under the
     * assumptions): their vals[] entries are NaN.  They are kept in ascending
     * order as the assumptions decide it (poleset_insert_symbolic); a pole the
     * assumptions cannot order against the others, or any numeric pole
     * alongside them, is undecidable. */
    bool symbolic;
} PoleSet;

static void poleset_init(PoleSet* s) {
    s->pts = NULL; s->vals = NULL; s->n = 0; s->cap = 0; s->undecidable = false;
    s->symbolic = false;
}

static void poleset_free(PoleSet* s) {
    for (size_t i = 0; i < s->n; i++) expr_free(s->pts[i]);
    free(s->pts); free(s->vals);
    poleset_init(s);
}

/* Insert `val` (an owned Expr, numeric value `v`) keeping the array sorted
 * ascending and free of duplicates.  Consumes `val` (frees it on dedup). */
static void poleset_insert(PoleSet* s, Expr* val, double v) {
    if (s->symbolic) {                  /* cannot order against a symbolic pole */
        expr_free(val); s->undecidable = true; return;
    }
    for (size_t i = 0; i < s->n; i++) {
        if (nl_close(s->vals[i], v)) { expr_free(val); return; }
    }
    if (s->n == s->cap) {
        size_t nc = s->cap ? s->cap * 2 : 4;
        s->pts  = realloc(s->pts,  nc * sizeof(*s->pts));
        s->vals = realloc(s->vals, nc * sizeof(*s->vals));
        s->cap = nc;
    }
    /* Find sorted insertion point. */
    size_t k = s->n;
    while (k > 0 && s->vals[k - 1] > v) {
        s->pts[k]  = s->pts[k - 1];
        s->vals[k] = s->vals[k - 1];
        k--;
    }
    s->pts[k]  = val;
    s->vals[k] = v;
    s->n++;
}

/* Insert the symbolic interior pole `val` (owned) into a set of symbolic
 * poles, at its place in the ascending order the assumptions `as` prove
 * (-1 < a < b < 1 orders x = a before x = b).  A pole equal to one already
 * held is dropped; one the assumptions cannot order strictly against every
 * pole held (a and b with no relation between them, which may coincide)
 * makes the set undecidable.  Consumes `val`. */
static void poleset_insert_symbolic(PoleSet* s, Expr* val, Expr* as) {
    if (s->n > 0 && !s->symbolic) { expr_free(val); s->undecidable = true; return; }
    size_t k = 0;
    for (size_t i = 0; i < s->n; i++) {
        if (expr_eq(s->pts[i], val)) { expr_free(val); return; }
        if (nl_refine_true(mk_fn2("Less", expr_copy(s->pts[i]), expr_copy(val)), as))
            k = i + 1;
        else if (!nl_refine_true(mk_fn2("Less", expr_copy(val), expr_copy(s->pts[i])), as)) {
            expr_free(val); s->undecidable = true; return;
        }
    }
    if (s->n == s->cap) {
        size_t nc = s->cap ? s->cap * 2 : 4;
        s->pts  = realloc(s->pts,  nc * sizeof(*s->pts));
        s->vals = realloc(s->vals, nc * sizeof(*s->vals));
        s->cap = nc;
    }
    for (size_t i = s->n; i > k; i--) { s->pts[i] = s->pts[i - 1]; s->vals[i] = s->vals[i - 1]; }
    s->pts[k] = val;
    s->vals[k] = NAN;
    s->n++;
    s->symbolic = true;
}

/* The RHS of the (single) `Rule[x, val]` inside a Solve solution element,
 * or NULL if `el` is not of that shape.  Returns a borrowed pointer. */
static Expr* nl_rule_rhs_for(Expr* el, const Expr* x) {
    /* el may be `List[Rule[x, val], ...]` (univariate Solve) or a bare Rule. */
    if (head_name_is(el, "Rule") && el->data.function.arg_count == 2) {
        Expr* lhs = el->data.function.args[0];
        if (lhs->type == EXPR_SYMBOL && lhs->data.symbol.name == x->data.symbol.name)
            return el->data.function.args[1];
        return NULL;
    }
    if (head_name_is(el, "List")) {
        for (size_t i = 0; i < el->data.function.arg_count; i++) {
            Expr* rr = nl_rule_rhs_for(el->data.function.args[i], x);
            if (rr) return rr;
        }
    }
    return NULL;
}

/* The integer-constrained parameter of a Solve condition, e.g. C[1] in
 * Element[C[1], Integers] (recursing through And/Or).  Borrowed; NULL if none. */
static const Expr* nl_integer_param_of(const Expr* cond) {
    if (!cond || cond->type != EXPR_FUNCTION) return NULL;
    if (head_name_is(cond, "Element") && cond->data.function.arg_count == 2) {
        Expr* dom = cond->data.function.args[1];
        if (dom->type == EXPR_SYMBOL && dom->data.symbol.name == SYM_Integers)
            return cond->data.function.args[0];
    }
    for (size_t i = 0; i < cond->data.function.arg_count; i++) {
        const Expr* p = nl_integer_param_of(cond->data.function.args[i]);
        if (p) return p;
    }
    return NULL;
}

/* ReplaceAll[body, param -> val], evaluated.  Consumes val. */
static Expr* nl_subst_param(const Expr* body, const Expr* param, Expr* val) {
    return eval_take(mk_fn2("ReplaceAll", expr_copy((Expr*)body),
                            mk_fn2("Rule", expr_copy((Expr*)param), val)));
}

/* A trig pole solves as a periodic family ConditionalExpression[body(C),
 * Element[C, Integers]] that nl_numeric cannot localize.  Enumerate its concrete
 * members strictly inside (a, b) -- needs numeric bounds and a numeric period --
 * and insert each as an interior pole.  Sets undecidable when it cannot. */
static void nl_enum_periodic_pole_symbolic(const Expr* body, const Expr* param,
                                           Expr* a, Expr* b, PoleSet* s, Expr* as);

static void nl_enum_periodic_pole(const Expr* body, const Expr* param,
                                  Expr* a, Expr* b, PoleSet* s, Expr* as) {
    double av, bv;
    if (nl_numeric(a, &av) != 1 || nl_numeric(b, &bv) != 1) {
        nl_enum_periodic_pole_symbolic(body, param, a, b, s, as);
        return;
    }
    if (bv < av) { double t = av; av = bv; bv = t; }

    Expr* base = nl_subst_param(body, param, expr_new_integer(0));
    Expr* b1   = nl_subst_param(body, param, expr_new_integer(1));
    double basev, b1v;
    bool okb = base && nl_numeric(base, &basev) == 1;
    bool ok1 = b1   && nl_numeric(b1, &b1v) == 1;
    if (base) expr_free(base);
    if (b1) expr_free(b1);
    if (!okb || !ok1) { s->undecidable = true; return; }

    double period = b1v - basev;
    if (fabs(period) < 1e-12) return;
    double k0 = (av - basev) / period, k1 = (bv - basev) / period;
    double klo = floor(fmin(k0, k1)) - 1.0, khi = ceil(fmax(k0, k1)) + 1.0;
    if (khi - klo > 100000.0) { s->undecidable = true; return; }
    for (long k = (long)klo; k <= (long)khi; k++) {
        double pt = basev + period * (double)k;
        if (pt <= av + 1e-9 || pt >= bv - 1e-9) continue;        /* strict interior */
        Expr* member = nl_subst_param(body, param, expr_new_integer((int64_t)k));
        double mv;
        if (member && nl_numeric(member, &mv) == 1) poleset_insert(s, member, mv);
        else if (member) expr_free(member);
    }
}

/* The root val (not a real number) is proved non-real: a numeric complex
 * number with a nonzero imaginary part, or a symbolic one in parameters the
 * assumptions prove real whose Im, refined under them, is proved nonzero. */
static bool nl_root_nonreal(Expr* val, Expr* as) {
    if (expr_is_numeric_quantity(val)) {
        Expr* nv = eval_take(mk_fn1("Quiet", mk_fn1("N", expr_copy(val))));
        Expr *re = NULL, *im = NULL;
        double rv, iv;
        bool nonreal = nv && is_complex(nv, &re, &im) && nl_real_double(re, &rv) &&
                       nl_real_double(im, &iv) && fabs(iv) > 1e-12 * (1.0 + fabs(rv));
        if (nv) expr_free(nv);
        return nonreal;
    }
    if (!as) return false;
    /* Only with real parameters: the cut analysis of the stage reads every
     * parameter as real (ComplexExpand), so with Im[a] > 0 the root x = 1/a
     * of a x - 1 is no pole, yet Log[a x - 1] still crosses its cut at x = 0
     * -- dropping the root there would drop the jump with it. */
    Expr** ps = NULL; size_t np = 0;
    nl_collect_param_syms(val, &ps, &np);
    bool real = true;
    for (size_t i = 0; i < np; i++) {
        if (real && !nl_refine_true(mk_fn2("Element", expr_copy(ps[i]), mk_sym("Reals")), as))
            real = false;
        expr_free(ps[i]);
    }
    free(ps);
    if (!real) return false;
    Expr* im = eval_take(mk_fn1("Quiet", mk_fn2("Refine", mk_fn1("Im", expr_copy(val)),
                                                  expr_copy(as))));
    if (!im) return false;
    return nl_refine_true(mk_fn2("Unequal", im, expr_new_integer(0)), as);
}

/* A periodic pole family against a symbolic finite bound (Tan[x] on {0, b}
 * under 0 < b < Pi/2, review E238): the members k = -16..16 bracket the
 * range when the assumptions prove both bounds strictly between the window's
 * end members; each member inside the window is then placed against a and b
 * by Refine (nl_classify_symbolic).  Anything the assumptions do not decide
 * leaves the set undecidable, as before. */
static void nl_enum_periodic_pole_symbolic(const Expr* body, const Expr* param,
                                           Expr* a, Expr* b, PoleSet* s, Expr* as) {
    const int K = 16;
    if (!as || is_infinity_sym(a) || is_neg_infinity_form(a) || is_complex_infinity_sym(a) ||
        is_infinity_sym(b) || is_neg_infinity_form(b) || is_complex_infinity_sym(b)) {
        s->undecidable = true;
        return;
    }
    Expr* lo = nl_subst_param(body, param, expr_new_integer(-K));
    Expr* hi = nl_subst_param(body, param, expr_new_integer(K));
    double lv, hv;
    bool ok = lo && hi && nl_numeric(lo, &lv) == 1 && nl_numeric(hi, &hv) == 1 && lv != hv;
    if (ok && lv > hv) { Expr* t = lo; lo = hi; hi = t; }
    if (ok) {
        Expr* inside = mk_fn2("And",
            mk_fn2("And", mk_fn2("Less", expr_copy(lo), expr_copy(a)),
                          mk_fn2("Less", expr_copy(a), expr_copy(hi))),
            mk_fn2("And", mk_fn2("Less", expr_copy(lo), expr_copy(b)),
                          mk_fn2("Less", expr_copy(b), expr_copy(hi))));
        ok = nl_refine_true(inside, as);
    }
    if (lo) expr_free(lo);
    if (hi) expr_free(hi);
    if (!ok) { s->undecidable = true; return; }
    for (int k = -K; k <= K && !s->undecidable; k++) {
        Expr* m = nl_subst_param(body, param, expr_new_integer(k));
        double mv;
        if (!m || nl_numeric(m, &mv) != 1) { if (m) expr_free(m); s->undecidable = true; break; }
        NLClass c = nl_classify_symbolic(m, a, b, as);
        if (c == NL_INTERIOR) poleset_insert(s, m, mv);
        else {
            expr_free(m);
            if (c == NL_UNKNOWN) s->undecidable = true;
        }
    }
}

/* Solve[g == 0, x, Reals] and add every real root strictly interior to (a, b)
 * to `s` (a concrete root directly, a periodic ConditionalExpression family via
 * nl_enum_periodic_pole).  `g` is borrowed. */
static void nl_add_zero_roots(Expr* g, Expr* x, Expr* a, Expr* b, PoleSet* s, Expr* as) {
    if (!g || !contains_symbol(g, x)) return;
    /* A product vanishes exactly where one of its factors does, so solve each
     * x-dependent factor on its own.  This keeps a never-zero factor from
     * poisoning the whole denominator: Together[E^-t/t^2] has the denominator
     * t^2 E^t, which Solve cannot treat as a unit, so the pole set went
     * undecidable and every improper e^{-t}/t^n integral declined. */
    if (head_name_is(g, "Times")) {
        for (size_t i = 0; i < g->data.function.arg_count; i++)
            nl_add_zero_roots(g->data.function.args[i], x, a, b, s, as);
        return;
    }
    /* E^u is never zero for any finite u: it contributes no pole. */
    if (head_name_is(g, "Power") && g->data.function.arg_count == 2 &&
        g->data.function.args[0]->type == EXPR_SYMBOL &&
        g->data.function.args[0]->data.symbol.name == SYM_E)
        return;
    Expr* eq   = mk_fn2("Equal", expr_copy(g), expr_new_integer(0));
    /* Quiet: Solve is an internal pole probe; its Solve::ifun note on a
     * transcendental denominator (Cos[x] == 0) must not surface from Integrate. */
    /* The assumptions decide Solve's parametric Reals conditions: under
     * a > 0 the roots +-Sqrt[a] of x^2 - a come back plain, not as
     * ConditionalExpression[+-Sqrt[a], a >= 0]. */
    Expr* scall = mk_fn3("Solve", eq, expr_copy(x), mk_sym("Reals"));
    if (as && !(as->type == EXPR_SYMBOL && as->data.symbol.name == SYM_True)) {
        Expr* sa[4] = { scall->data.function.args[0], scall->data.function.args[1],
                        scall->data.function.args[2],
                        mk_fn2("Rule", mk_sym("Assumptions"), expr_copy(as)) };
        scall->data.function.arg_count = 0;
        expr_free(scall);
        scall = expr_new_function(mk_sym("Solve"), sa, 4);
    }
    Expr* sols = eval_take(mk_fn1("Quiet", scall));
    if (!sols) { s->undecidable = true; return; }
    if (!head_name_is(sols, "List")) {
        /* Solve could not handle it (e.g. x^b == 0 for symbolic b).  A Power
         * denominator base^exp vanishes exactly where its base does, so solve
         * the base instead rather than failing undecidable. */
        if (head_name_is(g, "Power") && g->data.function.arg_count == 2 &&
            contains_symbol(g->data.function.args[0], x)) {
            expr_free(sols);
            nl_add_zero_roots(g->data.function.args[0], x, a, b, s, as);
            return;
        }
        s->undecidable = true; expr_free(sols); return;
    }

    for (size_t i = 0; i < sols->data.function.arg_count; i++) {
        Expr* val = nl_rule_rhs_for(sols->data.function.args[i], x);
        if (!val) { s->undecidable = true; continue; }

        /* Periodic trig root family (Cos[x] == 0 -> Pi/2 + C[1] Pi): enumerate
         * its concrete interior members rather than failing undecidable. */
        if (head_name_is(val, "ConditionalExpression") &&
            val->data.function.arg_count == 2) {
            const Expr* param = nl_integer_param_of(val->data.function.args[1]);
            Expr* body = val->data.function.args[0];
            if (param && !contains_symbol(body, x))
                nl_enum_periodic_pole(body, param, a, b, s, as);
            else
                s->undecidable = true;
            continue;
        }

        double rv = 0.0;
        int rk = nl_numeric(val, &rv);
        if (rk == 2 || rk == 3) continue;                  /* infinite root: skip */
        /* A root that cannot be real is no pole on the real line.  Solve over
         * the Reals keeps a parametric non-real root (x -> I a, x -> a + I for
         * real a), which no assumption could then place against a and b: a
         * smooth integrand was declared divergent (review 2026-12-30, W7). */
        if (rk == 0 && nl_root_nonreal(val, as)) continue;

        /* Classify numerically when possible; fall back to an assumption-aware
         * symbolic comparison for a symbolic root (x = a) or symbolic bound. */
        NLClass cls = (rk == 1) ? nl_classify(rv, a, b) : NL_UNKNOWN;
        if (cls == NL_UNKNOWN) cls = nl_classify_symbolic(val, a, b, as);

        if (cls == NL_INTERIOR) {
            if (rk == 1) poleset_insert(s, expr_copy(val), rv);
            else if (!s->undecidable)
                /* A symbolic interior pole (x = a under a > 0), placed in the
                 * order the assumptions give it among the others. */
                poleset_insert_symbolic(s, expr_copy(val), as);
        } else if (cls == NL_UNKNOWN) {
            s->undecidable = true;
        }
        /* NL_EXTERIOR: ignore */
    }
    expr_free(sols);
}

/* Poles contributed by trig heads that are secretly ratios: Tan[u] and Sec[u]
 * blow up where Cos[u] == 0, Cot[u] and Csc[u] where Sin[u] == 0.  These are
 * invisible to Denominator[Together[.]] because the evaluator keeps (and
 * re-canonicalizes Sin/Cos back to) the atomic head, so they must be collected
 * directly from the head.  Walks `e` for such heads with an x-dependent
 * argument. */
static void nl_collect_trig_poles(Expr* e, Expr* x, Expr* a, Expr* b, PoleSet* s, Expr* as) {
    if (!e || e->type != EXPR_FUNCTION) return;
    if (e->data.function.arg_count == 1 && contains_symbol(e->data.function.args[0], x)) {
        Expr* u = e->data.function.args[0];
        if (head_name_is(e, "Tan") || head_name_is(e, "Sec")) {
            Expr* den = mk_fn1("Cos", expr_copy(u));
            nl_add_zero_roots(den, x, a, b, s, as);
            expr_free(den);
        } else if (head_name_is(e, "Cot") || head_name_is(e, "Csc")) {
            Expr* den = mk_fn1("Sin", expr_copy(u));
            nl_add_zero_roots(den, x, a, b, s, as);
            expr_free(den);
        }
    }
    nl_collect_trig_poles(e->data.function.head, x, a, b, s, as);
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        nl_collect_trig_poles(e->data.function.args[i], x, a, b, s, as);
}

/* Collect the interior real poles of `expr` (as a function of `x`) into `s`:
 * the real roots of Denominator[Together[expr]] plus the Cos/Sin zeros under any
 * Tan/Cot/Sec/Csc head, all lying strictly in (a, b).  Sets s->undecidable if a
 * pole exists whose classification cannot be decided. */
/* The x-dependent compound arguments of the non-rational nodes of e (the 1/x
 * of Exp[1/x], the (x+1)/(x-2) of Sin[(x+1)/(x-2)]), innermost too.  A pole of
 * such an argument is a singular point of e that Together[e] keeps inside the
 * head and so never exposes: E^(1/x) x has no denominator, yet it is not
 * integrable at 0+. */
static void nl_inner_pole_args(Expr* e, Expr* x, Expr*** v, size_t* n, size_t* cap) {
    if (!e || e->type != EXPR_FUNCTION || !contains_symbol(e, x)) return;
    bool rational = head_name_is(e, "Plus") || head_name_is(e, "Times") ||
                    (head_name_is(e, "Power") && e->data.function.arg_count == 2 &&
                     e->data.function.args[1]->type == EXPR_INTEGER);
    for (size_t i = 0; i < e->data.function.arg_count; i++) {
        Expr* ai = e->data.function.args[i];
        if (!rational && ai->type == EXPR_FUNCTION && contains_symbol(ai, x)) {
            if (*n == *cap) { *cap = *cap ? 2 * *cap : 8;
                              *v = realloc(*v, *cap * sizeof(Expr*)); }
            (*v)[(*n)++] = ai;                     /* borrowed */
        }
        nl_inner_pole_args(ai, x, v, n, cap);
    }
}

static void nl_collect_poles(Expr* expr, Expr* x, Expr* a, Expr* b, PoleSet* s, Expr* as) {
    Expr* tog = eval_take(mk_fn1("Together", expr_copy(expr)));
    if (tog) {
        Expr* den = eval_take(mk_fn1("Denominator", tog));   /* tog consumed */
        if (den) { nl_add_zero_roots(den, x, a, b, s, as); expr_free(den); }
    }
    nl_collect_trig_poles(expr, x, a, b, s, as);
    /* poles hidden inside a head's argument */
    Expr** v = NULL; size_t n = 0, cap = 0;
    nl_inner_pole_args(expr, x, &v, &n, &cap);
    for (size_t i = 0; i < n; i++) {
        Expr* tg = eval_take(mk_fn1("Together", expr_copy(v[i])));
        Expr* den = tg ? eval_take(mk_fn1("Denominator", tg)) : NULL;   /* tg consumed */
        if (den) { nl_add_zero_roots(den, x, a, b, s, as); expr_free(den); }
    }
    free(v);
}

/* Branch-cut crossings of the ANTIDERIVATIVE inside (a, b).  A smooth f can
 * antidifferentiate to F with a two-argument ArcTan[u, v] = Arg[u + I v],
 * which jumps by 2 Pi where v changes sign with u < 0 -- e.g.
 * Sin[x] Sin[11 x]/(26/25 - 2/5 Cos[2 x]) gives ArcTan[Cos[2 x], -Sin[2 x]],
 * whose cut sits at x = Pi/2 -- or a Log / fractional power / Arg of a
 * non-real argument, which jumps where Im g changes sign.  F(b) - F(a)
 * telescopes across such a jump.  Every real zero of v (resp. Im g) inside
 * (a, b) is therefore a breakpoint at which F is evaluated by its ONE-SIDED
 * limits; a zero where F happens to be continuous costs one extra limit and
 * changes nothing, so the set may over-approximate the cuts.  A crossing set
 * the root finder cannot decide leaves s->undecidable for the caller, which
 * then forces the numeric cross-check rather than trusting F(b) - F(a). */
/* g is a polynomial in x (PolynomialQ). */
static bool nl_is_polynomial_in(const Expr* g, Expr* x) {
    Expr* r = eval_take(mk_fn2("PolynomialQ", expr_copy((Expr*)g), expr_copy(x)));
    bool ok = r && r->type == EXPR_SYMBOL && r->data.symbol.name == SYM_True;
    if (r) expr_free(r);
    return ok;
}

/* True iff F holds a node nl_collect_cuts would scan for crossings. */
static bool nl_has_cut_node(const Expr* e, Expr* x) {
    if (!e || e->type != EXPR_FUNCTION || !contains_symbol(e, x)) return false;
    size_t ac = e->data.function.arg_count;
    if (head_name_is((Expr*)e, "ArcTan") && ac == 2 &&
        contains_symbol(e->data.function.args[1], x)) return true;
    if ((head_name_is((Expr*)e, "Log") || head_name_is((Expr*)e, "Arg") ||
         head_name_is((Expr*)e, "Power")) && ac >= 1 &&
        contains_head(e->data.function.args[0], "Complex")) return true;
    for (size_t i = 0; i < ac; i++)
        if (nl_has_cut_node(e->data.function.args[i], x)) return true;
    return false;
}

/* Is p, at the real point x = pt, a real number clearly greater than 0
 * (evaluated to 30 digits)?  False when it cannot be decided. */
static bool nl_clearly_positive_at(Expr* p, Expr* x, Expr* pt) {
    arith_warnings_mute_push();
    Expr* v = eval_take(mk_fn1("Quiet", mk_fn2("N",
                  mk_fn2("ReplaceAll", expr_copy(p), mk_fn2("Rule", expr_copy(x), expr_copy(pt))),
                  expr_new_integer(30))));
    arith_warnings_mute_pop();
    double d;
    bool pos = v && nl_real_double(v, &d) && d > 1e-10;
    if (v) expr_free(v);
    return pos;
}

static void nl_collect_cuts(Expr* e, Expr* x, Expr* a, Expr* b, PoleSet* s, Expr* as) {
    if (!e || e->type != EXPR_FUNCTION || !contains_symbol(e, x)) return;
    size_t ac = e->data.function.arg_count;
    if (head_name_is(e, "ArcTan") && ac == 2 &&
        contains_symbol(e->data.function.args[1], x)) {
        /* ArcTan[u, v] = Arg[u + I v] is cut on {v = 0, u < 0} only: at a
         * zero of v where u > 0 it is analytic, and no breakpoint.  Taking
         * every zero of v made F's one-sided Limit there a condition of the
         * answer, and the Limit engine does not close on a 2000-leaf
         * antiderivative: E1 of SI II on {2, 10} (v = 0 at 9.5575, u = 32030)
         * and on {1, 21/20} came back unevaluated with no message (R6-C04). */
        PoleSet z; poleset_init(&z);
        nl_add_zero_roots(e->data.function.args[1], x, a, b, &z, as);
        if (z.undecidable) s->undecidable = true;
        for (size_t i = 0; i < z.n; i++) {
            if (z.symbolic) {
                poleset_insert_symbolic(s, z.pts[i], as);
            } else if (nl_clearly_positive_at(e->data.function.args[0], x, z.pts[i])) {
                expr_free(z.pts[i]);
            } else {
                poleset_insert(s, z.pts[i], z.vals[i]);
            }
            z.pts[i] = NULL;
        }
        free(z.pts); free(z.vals);
    } else if ((head_name_is(e, "ArcTanh") || head_name_is(e, "ArcCoth")) && ac == 1 &&
               contains_symbol(e->data.function.args[0], x)) {
        /* ArcTanh[u] jumps where u passes through infinity: by I Pi for an
         * imaginary u (ArcTanh[I t] = I ArcTan[t]), by the branch residue for
         * a real one.  -ArcTanh[Sqrt[r] N/D]/8, the antiderivative of
         * x/Sqrt[x^4 + 10x^2 - 96x - 71], has Sqrt[r] imaginary on [0, 4] and
         * D = 0 at 2.708 and 3.999: substituted at 0 and 4 alone it lost
         * 2 (I Pi/8) and the integral declined (TRAGER_ADVERSARIAL_R3 D04).
         * The real poles of u are breakpoints, F taken there by its one-sided
         * limits. */
        Expr* den = eval_take(mk_fn1("Denominator",
                        mk_fn1("Together", expr_copy(e->data.function.args[0]))));
        if (den && contains_symbol(den, x)) nl_add_zero_roots(den, x, a, b, s, as);
        if (den) expr_free(den);
    } else if ((head_name_is(e, "Log") || head_name_is(e, "Arg") ||
                (head_name_is(e, "Power") && ac == 2 &&
                 !contains_symbol(e->data.function.args[1], x) &&
                 (head_name_is(e->data.function.args[1], "Rational") ||
                  e->data.function.args[1]->type == EXPR_REAL))) &&
               contains_symbol(e->data.function.args[0], x)) {
        Expr* g = e->data.function.args[0];
        if (contains_head(g, "Complex")) {
            Expr* im = eval_take(mk_fn2("Refine",
                           mk_fn1("ComplexExpand", mk_fn1("Im", expr_copy(g))),
                           mk_fn2("Element", expr_copy(x), mk_sym("Reals"))));
            if (im && contains_symbol(im, x)) {
                /* At a zero of Im[g], g is on the cut where Re[g] < 0.  The
                 * one-sided limits there read the side only for a numeric
                 * Re[g]: Log[a + I x] at x = 0 with a < 0 came back Log[a] from
                 * both sides, and the jump 2 I Pi was lost.  A parametric Re[g]
                 * not provably positive under the assumptions leaves the pole
                 * set undecided (campaign F7: Solve over the Reals no longer
                 * returns the non-real pole x = I a, which had made it so). */
                PoleSet z; poleset_init(&z);
                nl_add_zero_roots(im, x, a, b, &z, as);
                if (z.undecidable) s->undecidable = true;
                Expr* re = NULL;
                for (size_t i = 0; i < z.n; i++) {
                    if (!re) re = eval_take(mk_fn1("ComplexExpand", mk_fn1("Re", expr_copy(g))));
                    Expr* rp = re ? eval_take(mk_fn2("ReplaceAll", expr_copy(re),
                                        mk_fn2("Rule", expr_copy(x), expr_copy(z.pts[i])))) : NULL;
                    double rv = 0.0;
                    /* A sign the assumptions fix is fine: off the cut when
                     * positive, and on it when negative, where the cut node is
                     * read from each side under the assumptions (nl's
                     * parametric two-sided reading).  Only an undecided sign
                     * leaves the pole set undecided. */
                    if (!rp || (nl_numeric(rp, &rv) != 1
                                && !nl_refine_true(mk_fn2("Greater", expr_copy(rp),
                                                          expr_new_integer(0)), as)
                                && !nl_refine_true(mk_fn2("Less", expr_copy(rp),
                                                          expr_new_integer(0)), as)))
                        s->undecidable = true;
                    if (rp) expr_free(rp);
                    if (z.symbolic) poleset_insert_symbolic(s, z.pts[i], as);
                    else            poleset_insert(s, z.pts[i], z.vals[i]);
                    z.pts[i] = NULL;
                }
                if (re) expr_free(re);
                free(z.pts); free(z.vals);
            }
            if (im) expr_free(im);
        } else if (!head_name_is(e, "Power") || !nl_is_polynomial_in(g, x)) {
            /* A REAL argument is on the cut where it is negative: the branch
             * jumps (by I Pi for Log, by the root's phase for a power) where
             * the argument changes sign.  x Log[5 + 6 Log[x]] jumps by
             * I Pi E^(-5/6) at x = E^(-5/6) (G&R 4.229.5).  (A polynomial
             * radicand's zeros are already the radical-hazard check's.) */
            nl_add_zero_roots(g, x, a, b, s, as);
        }
    }
    for (size_t i = 0; i < ac; i++)
        nl_collect_cuts(e->data.function.args[i], x, a, b, s, as);
}

/* ---- the branch cuts of the special functions ------------------------------
 *
 * nl_collect_cuts above knows the cuts of the elementary heads (Log, Arg, a
 * fractional Power, the two-argument ArcTan, ArcTanh / ArcCoth at a pole of
 * their argument).  An antiderivative written in a special function crosses
 * that function's cut just as silently: E^(-I x)/(x - I) integrates to
 * E ExpIntegralEi[-1 - I x], whose argument crosses the negative real axis --
 * the cut of Ei -- at x = 0, where F jumps by 2 Pi I E.  Telescoped over R
 * without that breakpoint, the integral came out -2 I E Pi for a true 0
 * (review 2026-12-30, W1).
 *
 * NL_CUTS lists every cut head, as the real segment [lo, hi] of w that the
 * cut is, w the cut argument z (or -I z for a cut on the imaginary axis,
 * `rot`).  A head with two cut segments has two entries.  F crosses a cut
 * where Im w changes sign with Re w inside [lo, hi], or -- w real on the
 * real line -- where w passes an endpoint of the segment (the real argument
 * then enters the cut: LogIntegral[x] jumps by I Pi at x = 0).  Every such
 * point is a breakpoint at which F is taken by its one-sided values
 * (nl_side_value: each candidate branch is matched against F a hair beside
 * the point at 250 digits, so a wrong candidate is a refusal, never a value).
 * A point where F happens to be continuous costs one side value and changes
 * nothing.
 *
 * The heads of NL_CUT_FREE are entire or meromorphic and single-valued; the
 * elementary cut heads, the step heads and the elliptic integrals have their
 * own guards above.  Any other built-in head over x is a head whose cuts are
 * unknown (nl_has_unknown_cut_head): its F(b) - F(a) is trusted only after a
 * numeric cross-check, and with symbolic bounds it is not trusted at all. */
typedef enum { NL_EP_INF, NL_EP_ZERO, NL_EP_ONE, NL_EP_MONE, NL_EP_MINV_E } NLEndpoint;

typedef struct {
    const char* head;
    int nargs;          /* the arity the entry applies to                     */
    int argi;           /* the argument the cut lives in                      */
    bool rot;           /* the cut is on the imaginary axis: w = -I z         */
    NLEndpoint lo, hi;  /* w's cut is [lo, hi]; NL_EP_INF is -oo (lo), +oo (hi) */
} NLCutSpec;

static const NLCutSpec NL_CUTS[] = {
    { "ExpIntegralEi",     1, 0, false, NL_EP_INF,    NL_EP_ZERO },
    { "CosIntegral",       1, 0, false, NL_EP_INF,    NL_EP_ZERO },
    { "CoshIntegral",      1, 0, false, NL_EP_INF,    NL_EP_ZERO },
    { "LogGamma",          1, 0, false, NL_EP_INF,    NL_EP_ZERO },
    { "ExpIntegralE",      2, 1, false, NL_EP_INF,    NL_EP_ZERO },
    { "Gamma",             2, 1, false, NL_EP_INF,    NL_EP_ZERO },
    { "Gamma",             3, 1, false, NL_EP_INF,    NL_EP_ZERO },
    { "Gamma",             3, 2, false, NL_EP_INF,    NL_EP_ZERO },
    { "LogIntegral",       1, 0, false, NL_EP_INF,    NL_EP_ONE  },
    { "PolyLog",           2, 1, false, NL_EP_ONE,    NL_EP_INF  },
    { "Hypergeometric2F1", 4, 3, false, NL_EP_ONE,    NL_EP_INF  },
    { "Hypergeometric2F1Regularized", 4, 3, false, NL_EP_ONE, NL_EP_INF },
    { "HypergeometricPFQ", 3, 2, false, NL_EP_ONE,    NL_EP_INF  },  /* p = q + 1 */
    { "HypergeometricU",   3, 2, false, NL_EP_INF,    NL_EP_ZERO },
    { "BesselJ",           2, 1, false, NL_EP_INF,    NL_EP_ZERO },  /* non-integer order */
    { "BesselI",           2, 1, false, NL_EP_INF,    NL_EP_ZERO },  /* non-integer order */
    { "BesselY",           2, 1, false, NL_EP_INF,    NL_EP_ZERO },
    { "BesselK",           2, 1, false, NL_EP_INF,    NL_EP_ZERO },
    { "Beta",              3, 0, false, NL_EP_INF,    NL_EP_ZERO },
    { "Beta",              3, 0, false, NL_EP_ONE,    NL_EP_INF  },
    { "EllipticK",         1, 0, false, NL_EP_ONE,    NL_EP_INF  },
    { "EllipticE",         1, 0, false, NL_EP_ONE,    NL_EP_INF  },
    { "ProductLog",        1, 0, false, NL_EP_INF,    NL_EP_MINV_E },
    { "ArcSin",            1, 0, false, NL_EP_INF,    NL_EP_MONE },
    { "ArcSin",            1, 0, false, NL_EP_ONE,    NL_EP_INF  },
    { "ArcCos",            1, 0, false, NL_EP_INF,    NL_EP_MONE },
    { "ArcCos",            1, 0, false, NL_EP_ONE,    NL_EP_INF  },
    { "ArcCosh",           1, 0, false, NL_EP_INF,    NL_EP_ONE  },
    { "ArcSec",            1, 0, false, NL_EP_MONE,   NL_EP_ONE  },
    { "ArcCsc",            1, 0, false, NL_EP_MONE,   NL_EP_ONE  },
    { "ArcSech",           1, 0, false, NL_EP_INF,    NL_EP_ZERO },
    { "ArcSech",           1, 0, false, NL_EP_ONE,    NL_EP_INF  },
    { "ArcTanh",           1, 0, false, NL_EP_INF,    NL_EP_MONE },
    { "ArcTanh",           1, 0, false, NL_EP_ONE,    NL_EP_INF  },
    { "ArcCoth",           1, 0, false, NL_EP_MONE,   NL_EP_ONE  },
    { "ArcTan",            1, 0, true,  NL_EP_INF,    NL_EP_MONE },
    { "ArcTan",            1, 0, true,  NL_EP_ONE,    NL_EP_INF  },
    { "ArcCot",            1, 0, true,  NL_EP_MONE,   NL_EP_ONE  },
    { "ArcSinh",           1, 0, true,  NL_EP_INF,    NL_EP_MONE },
    { "ArcSinh",           1, 0, true,  NL_EP_ONE,    NL_EP_INF  },
    { "ArcCsch",           1, 0, true,  NL_EP_MONE,   NL_EP_ONE  },
};
#define NL_NCUTS (sizeof NL_CUTS / sizeof *NL_CUTS)

/* Entire or meromorphic, single-valued heads: no cut to cross. */
static const char* const NL_CUT_FREE[] = {
    "Plus", "Times", "List", "Sin", "Cos", "Tan", "Cot", "Sec", "Csc",
    "Sinh", "Cosh", "Tanh", "Coth", "Sech", "Csch", "Exp", "Erf", "Erfc", "Erfi",
    "FresnelS", "FresnelC", "SinIntegral", "SinhIntegral", "PolyGamma",
    "Pochhammer", "Factorial", "Binomial", "HarmonicNumber", "AiryAi", "AiryBi",
    "AiryAiPrime", "AiryBiPrime", "Hypergeometric0F1", "Hypergeometric1F1",
    "Hypergeometric0F1Regularized", "Hypergeometric1F1Regularized",
    "HermiteH", "ChebyshevT", "ChebyshevU", "Fibonacci", "LucasL",
    "JacobiSN", "JacobiCN", "JacobiDN", "Re", "Im", "Conjugate", "Abs",
    "Max", "Min", "Clip", "Boole", "IntegerPart", "FractionalPart",
    "HeavisideTheta", "DiracDelta", "UnitStep", "Sign", "Floor", "Ceiling",
    "Round", "Mod", "Quotient", "Piecewise", "Surd", "Root", "If",
    "ConditionalExpression", "Rule", "Equal", "Less", "Greater", "LessEqual",
    "GreaterEqual", "Unequal", "And", "Or", "Not", "Inequality",
    /* the elementary cut heads: nl_collect_cuts / nl_has_cut_node */
    "Log", "Arg", "Power", "Sqrt",
    /* the incomplete elliptic integrals: cross-checked (nl_has_elliptic_head) */
    "EllipticF", "EllipticPi",
};

static bool nl_head_named(const Expr* e, const char* const* names, size_t n) {
    for (size_t i = 0; i < n; i++) if (head_name_is((Expr*)e, names[i])) return true;
    return false;
}

/* A numeric value of the endpoint (+-INFINITY for NL_EP_INF on side lo/hi). */
static double nl_ep_value(NLEndpoint ep, bool is_lo) {
    switch (ep) {
    case NL_EP_ZERO:   return 0.0;
    case NL_EP_ONE:    return 1.0;
    case NL_EP_MONE:   return -1.0;
    case NL_EP_MINV_E: return -exp(-1.0);
    default:           return is_lo ? -INFINITY : INFINITY;
    }
}

/* The exact endpoint (owned); NULL for an infinite one. */
static Expr* nl_ep_expr(NLEndpoint ep) {
    switch (ep) {
    case NL_EP_ZERO:   return expr_new_integer(0);
    case NL_EP_ONE:    return expr_new_integer(1);
    case NL_EP_MONE:   return expr_new_integer(-1);
    case NL_EP_MINV_E: return mk_fn2("Times", expr_new_integer(-1),
                                     mk_fn2("Power", mk_sym("E"), expr_new_integer(-1)));
    default:           return NULL;
    }
}

/* An exact integer (machine or big). */
static bool nl_is_exact_integer(const Expr* e) {
    return e->type == EXPR_INTEGER || e->type == EXPR_BIGINT;
}

/* Does the entry c apply to the node e?  The head and the arity, and: an
 * integer order makes BesselJ / BesselI entire, a positive integer a makes
 * Gamma[a, z] entire, and HypergeometricPFQ has the cut (1, oo) only when
 * p = q + 1 (entire for p <= q, never applied otherwise: unknown). */
static bool nl_cut_entry_active(const Expr* e, const NLCutSpec* c) {
    if (!head_name_is((Expr*)e, c->head) || (int)e->data.function.arg_count != c->nargs)
        return false;
    Expr* const* args = e->data.function.args;
    if ((head_name_is((Expr*)e, "BesselJ") || head_name_is((Expr*)e, "BesselI")) &&
        nl_is_exact_integer(args[0]))
        return false;
    if (head_name_is((Expr*)e, "Gamma") && args[0]->type == EXPR_INTEGER &&
        args[0]->data.integer > 0)
        return false;
    if (head_name_is((Expr*)e, "HypergeometricPFQ")) {
        if (!head_name_is(args[0], "List") || !head_name_is(args[1], "List")) return false;
        return args[0]->data.function.arg_count == args[1]->data.function.arg_count + 1;
    }
    return true;
}

/* Is e (an x-dependent node) a special-function cut head of NL_CUTS? */
static bool nl_is_ext_cut_node(const Expr* e) {
    for (size_t k = 0; k < NL_NCUTS; k++)
        if (nl_cut_entry_active(e, &NL_CUTS[k])) return true;
    return false;
}

/* Does e hold, over x, a built-in head whose cuts are unknown: neither in
 * NL_CUTS (active), nor NL_CUT_FREE, nor the two-argument ArcTan?  A head
 * that is not a built-in (a user's f, f' of the antiderivative of f'[x]) is
 * opaque and taken as given, as everywhere else in Integrate; so is a
 * HypergeometricPFQ with p <= q, which is entire. */
static bool nl_has_unknown_cut_head(const Expr* e, const Expr* x) {
    if (!e || e->type != EXPR_FUNCTION || !contains_symbol(e, x)) return false;
    const Expr* h = e->data.function.head;
    if (h->type == EXPR_SYMBOL) {
        bool known = nl_head_named(e, NL_CUT_FREE, sizeof NL_CUT_FREE / sizeof *NL_CUT_FREE) ||
                     nl_is_ext_cut_node(e) ||
                     (head_name_is((Expr*)e, "ArcTan") && e->data.function.arg_count == 2) ||
                     /* the incomplete EllipticE: cross-checked (nl_has_elliptic_head) */
                     (head_name_is((Expr*)e, "EllipticE") && e->data.function.arg_count == 2) ||
                     ((head_name_is((Expr*)e, "BesselJ") || head_name_is((Expr*)e, "BesselI") ||
                       head_name_is((Expr*)e, "Gamma")) && e->data.function.arg_count <= 2) ||
                     (head_name_is((Expr*)e, "HypergeometricPFQ") && e->data.function.arg_count == 3 &&
                      head_name_is(e->data.function.args[0], "List") &&
                      head_name_is(e->data.function.args[1], "List") &&
                      e->data.function.args[0]->data.function.arg_count <=
                      e->data.function.args[1]->data.function.arg_count);
        if (!known) {
            SymbolDef* d = symtab_lookup(h->data.symbol.name);
            if (d && (d->builtin_func || (d->attributes & ATTR_PROTECTED))) return true;
        }
    } else if (nl_has_unknown_cut_head(h, x)) {
        return true;
    }
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (nl_has_unknown_cut_head(e->data.function.args[i], x)) return true;
    return false;
}

/* The real part re of w (an expression in x), at the real point pt, clearly
 * outside the cut [lo, hi] of c (30 digits, a margin of 1e-10)?  False when
 * it cannot be decided, so an undecided crossing is kept. */
static bool nl_clearly_outside_cut(Expr* re, Expr* x, Expr* pt, const NLCutSpec* c) {
    arith_warnings_mute_push();
    Expr* v = eval_take(mk_fn1("Quiet", mk_fn2("N",
                  mk_fn2("ReplaceAll", expr_copy(re), mk_fn2("Rule", expr_copy(x), expr_copy(pt))),
                  expr_new_integer(30))));
    arith_warnings_mute_pop();
    double d;
    bool ok = v && nl_real_double(v, &d) && isfinite(d);
    if (v) expr_free(v);
    if (!ok) return false;
    double lo = nl_ep_value(c->lo, true), hi = nl_ep_value(c->hi, false);
    return (!isinf(lo) && d < lo - 1e-10 * (1.0 + fabs(lo))) ||
           (!isinf(hi) && d > hi + 1e-10 * (1.0 + fabs(hi)));
}

/* The crossings of the special-function cuts (NL_CUTS) by F inside (a, b),
 * into s, as nl_collect_cuts does for the elementary ones. */
static void nl_collect_ext_cuts(Expr* e, Expr* x, Expr* a, Expr* b, PoleSet* s, Expr* as) {
    if (!e || e->type != EXPR_FUNCTION || !contains_symbol(e, x)) return;
    size_t ac = e->data.function.arg_count;
    for (size_t k = 0; k < NL_NCUTS; k++) {
        const NLCutSpec* c = &NL_CUTS[k];
        if (!nl_cut_entry_active(e, c)) continue;
        Expr* z = e->data.function.args[c->argi];
        if (!contains_symbol(z, x)) continue;
        if (c->rot && !contains_head(z, "Complex")) {
            /* a real z meets the imaginary axis only at 0 */
            if (nl_ep_value(c->lo, true) <= 0.0 && nl_ep_value(c->hi, false) >= 0.0)
                nl_add_zero_roots(z, x, a, b, s, as);
            continue;
        }
        Expr* w = c->rot ? eval_take(mk_fn2("Times", mk_fn2("Complex", expr_new_integer(0),
                                                            expr_new_integer(-1)), expr_copy(z)))
                         : expr_copy(z);
        if (!w) { s->undecidable = true; continue; }
        if (contains_head(w, "Complex")) {
            /* a non-real argument crosses the cut where Im w changes sign
             * with Re w on the cut segment */
            Expr* xr = mk_fn2("Element", expr_copy(x), mk_sym("Reals"));
            Expr* im = eval_take(mk_fn1("Quiet", mk_fn2("Refine",
                           mk_fn1("ComplexExpand", mk_fn1("Im", expr_copy(w))), expr_copy(xr))));
            Expr* re = eval_take(mk_fn1("Quiet", mk_fn2("Refine",
                           mk_fn1("ComplexExpand", mk_fn1("Re", expr_copy(w))), xr)));
            if (!im || !re) {
                s->undecidable = true;
            } else if (contains_symbol(im, x)) {
                PoleSet zs; poleset_init(&zs);
                nl_add_zero_roots(im, x, a, b, &zs, as);
                if (zs.undecidable) s->undecidable = true;
                for (size_t i = 0; i < zs.n; i++) {
                    if (zs.symbolic) poleset_insert_symbolic(s, zs.pts[i], as);
                    else if (nl_clearly_outside_cut(re, x, zs.pts[i], c)) expr_free(zs.pts[i]);
                    else poleset_insert(s, zs.pts[i], zs.vals[i]);
                    zs.pts[i] = NULL;
                }
                free(zs.pts); free(zs.vals);
            }
            /* an x-free Im w: nonzero keeps w off the real axis, zero leaves
             * a real w, whose endpoint passages the branch below takes */
            bool real_w = im && !contains_symbol(im, x) && im->type == EXPR_INTEGER &&
                          im->data.integer == 0;
            if (im) expr_free(im);
            if (re) expr_free(re);
            if (!real_w) { expr_free(w); continue; }
        }
        /* a real w enters the cut where it passes a finite endpoint (ArcTanh
         * and ArcCoth blow up there: a pole of f, already a breakpoint) */
        if (!c->rot && !head_name_is(e, "ArcTanh") && !head_name_is(e, "ArcCoth")) {
            NLEndpoint eps[2] = { c->lo, c->hi };
            for (int j = 0; j < 2; j++) {
                Expr* ev = nl_ep_expr(eps[j]);
                if (!ev) continue;
                Expr* g = eval_take(mk_fn2("Plus", expr_copy(w), mk_fn2("Times",
                                    expr_new_integer(-1), ev)));
                if (g) { nl_add_zero_roots(g, x, a, b, s, as); expr_free(g); }
            }
        }
        expr_free(w);
    }
    for (size_t i = 0; i < ac; i++)
        nl_collect_ext_cuts(e->data.function.args[i], x, a, b, s, as);
}

/* Is every special-function cut head of F over x one whose sides the Limit
 * engine knows (ExpIntegralEi, CosIntegral, CoshIntegral: limit.c
 * cut_find_all)? */
static bool nl_ext_heads_limit_known(const Expr* e, const Expr* x) {
    if (!e || e->type != EXPR_FUNCTION || !contains_symbol(e, x)) return true;
    if (nl_is_ext_cut_node(e) && !head_name_is((Expr*)e, "ExpIntegralEi") &&
        !head_name_is((Expr*)e, "CosIntegral") && !head_name_is((Expr*)e, "CoshIntegral"))
        return false;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (!nl_ext_heads_limit_known(e->data.function.args[i], x)) return false;
    return true;
}

/* Is the finite real point pt strictly inside the cut of a special-function
 * node of F whose argument is non-real beside it?  There substitution reads the
 * principal value, which need not be the value from inside the range. */
static bool nl_ext_cut_at(Expr* e, Expr* x, Expr* pt) {
    if (!e || e->type != EXPR_FUNCTION || !contains_symbol(e, x)) return false;
    for (size_t k = 0; k < NL_NCUTS; k++) {
        const NLCutSpec* c = &NL_CUTS[k];
        if (!nl_cut_entry_active(e, c)) continue;
        Expr* z = e->data.function.args[c->argi];
        if (!contains_symbol(z, x) || (!c->rot && !contains_head(z, "Complex"))) continue;
        arith_warnings_mute_push();
        Expr* v = eval_take(mk_fn1("Quiet", mk_fn2("N", mk_fn2("ReplaceAll",
                      c->rot ? mk_fn2("Times", mk_fn2("Complex", expr_new_integer(0),
                                                      expr_new_integer(-1)), expr_copy(z))
                             : expr_copy(z),
                      mk_fn2("Rule", expr_copy(x), expr_copy(pt))), expr_new_integer(30))));
        arith_warnings_mute_pop();
        double d;
        bool on = false;
        if (v && nl_real_double(v, &d) && isfinite(d)) {
            double lo = nl_ep_value(c->lo, true), hi = nl_ep_value(c->hi, false);
            /* strictly inside: at a branch point (a finite end of the cut)
             * the value is the same limit from every side, or infinite */
            on = (isinf(lo) || d > lo + 1e-10 * (1.0 + fabs(lo))) &&
                 (isinf(hi) || d < hi - 1e-10 * (1.0 + fabs(hi)));
        }
        if (v) expr_free(v);
        if (on) return true;
    }
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (nl_ext_cut_at(e->data.function.args[i], x, pt)) return true;
    return false;
}

/* -------------------------------------------------------------------------
 * Boundary evaluation of the antiderivative.
 * ---------------------------------------------------------------------- */

typedef enum { NL_DIR_NONE, NL_DIR_ABOVE, NL_DIR_BELOW } NLDir;

static bool nl_is_infinite(Expr* e) {
    return is_infinity_sym(e) || is_neg_infinity_form(e) ||
           is_complex_infinity_sym(e);
}

/* True iff any subexpression of `e` is a singular sentinel (Infinity /
 * -Infinity / ComplexInfinity / Indeterminate).  A boundary substitution that
 * merely *contains* one -- e.g. ArcTan[ComplexInfinity/Sqrt[3]] from evaluating
 * a Weierstrass antiderivative exactly on a Tan[x/2] pole -- is not a usable
 * closed form and must fall back to a one-sided limit. */
static bool nl_contains_singular(const Expr* e) {
    if (!e) return false;
    if (nl_is_infinite((Expr*)e) || is_indeterminate_sym((Expr*)e)) return true;
    if (e->type != EXPR_FUNCTION) return false;
    if (nl_contains_singular(e->data.function.head)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (nl_contains_singular(e->data.function.args[i])) return true;
    return false;
}

/* True iff `e` contains 0^p with a non-numeric exponent p.  Such a power is an
 * undecided boundary value, not a closed form: x^(1+nu) MeijerG[..., x^2/4]
 * substituted at 0 gives 0^(1+nu) MeijerG[..., 0], a 0 * Infinity product
 * whose true limit depends on how the exponents combine. */
static bool nl_contains_zero_power(const Expr* e) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    if (head_name_is((Expr*)e, "Power") && e->data.function.arg_count == 2) {
        const Expr* b = e->data.function.args[0];
        const Expr* p = e->data.function.args[1];
        if (b->type == EXPR_INTEGER && b->data.integer == 0 &&
            p->type != EXPR_INTEGER && p->type != EXPR_REAL && p->type != EXPR_BIGINT &&
            !head_name_is((Expr*)p, "Rational"))
            return true;
    }
    if (nl_contains_zero_power(e->data.function.head)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (nl_contains_zero_power(e->data.function.args[i])) return true;
    return false;
}

/* True iff `v` holds a reciprocal power b^p (p < 0) whose base is a symbolic
 * sum that is identically zero but not visibly so.  A symbolic endpoint that
 * is a root of a radicand substitutes to such a husk: Sqrt[225 - 25 x^2 -
 * 9 y^2] at y = (5/3) Sqrt[9 - x^2] is Sqrt[225 - 25 x^2 - 25 (9 - x^2)],
 * which Plus does not distribute, so ArcTan[3 y/Sqrt[...]] read as a finite
 * closed form and a later Expand met 1/0 (issue #312).  Together decides
 * the zero exactly (a radical of the parameters is an atom to it). */
static bool nl_has_hidden_zero_reciprocal(const Expr* v) {
    if (!v || v->type != EXPR_FUNCTION) return false;
    if (head_name_is((Expr*)v, "Power") && v->data.function.arg_count == 2) {
        const Expr* b = v->data.function.args[0];
        const Expr* p = v->data.function.args[1];
        bool neg = (p->type == EXPR_INTEGER && p->data.integer < 0) ||
                   (head_name_is((Expr*)p, "Rational") &&
                    p->data.function.args[0]->type == EXPR_INTEGER &&
                    p->data.function.args[0]->data.integer < 0);
        if (neg && head_name_is((Expr*)b, "Plus") && !expr_is_numeric_quantity(b)) {
            Expr* t = eval_take(mk_fn1("Together", expr_copy((Expr*)b)));
            bool z = t && t->type == EXPR_INTEGER && t->data.integer == 0;
            if (t) expr_free(t);
            if (z) return true;
        }
    }
    for (size_t i = 0; i < v->data.function.arg_count; i++)
        if (nl_has_hidden_zero_reciprocal(v->data.function.args[i])) return true;
    return false;
}

/* A boundary value is usable directly only if it is a finite closed form:
 * free of x, and free of any singular sentinel / undecided 0^p / unresolved
 * Limit or Integrate. */
static bool nl_is_finite_closed(Expr* v, const Expr* x) {
    if (!v) return false;
    if (nl_contains_singular(v)) return false;
    if (nl_contains_zero_power(v)) return false;
    if (head_name_is(v, "Interval")) return false;
    if (contains_head(v, "Limit") || contains_head(v, "Integrate")) return false;
    if (contains_symbol(v, x)) return false;
    if (nl_has_hidden_zero_reciprocal(v)) return false;
    return true;
}

/* True iff F holds a cut head (limit_head_has_finite_cut_at_infinity) whose
 * argument becomes infinite at x = target.  Substitution then is not the
 * boundary value: F = c Ei[Log[x] - 7 I/3] at x = 0 evaluates
 * Ei[-Infinity - 7 I/3] -> Ei[-Infinity] -> 0, but the side of Ei's cut is
 * in the imaginary part the Plus discarded, and the one-sided limit is
 * c (-I Pi).  The same holds for Ei[-Tan[x] p I]-type arguments at a pole. */
static bool nl_cut_head_arg_diverges(const Expr* F, Expr* x, Expr* target) {
    if (!F || F->type != EXPR_FUNCTION) return false;
    const Expr* h = F->data.function.head;
    if (h->type == EXPR_SYMBOL && F->data.function.arg_count == 1 &&
        limit_head_has_finite_cut_at_infinity(h->data.symbol.name) &&
        contains_symbol(F->data.function.args[0], x)) {
        Expr* v = eval_take(mk_fn1("Quiet",
                      mk_fn2("ReplaceAll", expr_copy(F->data.function.args[0]),
                             mk_fn2("Rule", expr_copy(x), expr_copy(target)))));
        bool inf = v && (nl_is_infinite(v) || nl_contains_singular(v));
        if (v) expr_free(v);
        if (inf) return true;
    }
    for (size_t i = 0; i < F->data.function.arg_count; i++)
        if (nl_cut_head_arg_diverges(F->data.function.args[i], x, target)) return true;
    return false;
}

/* Limit[F, x -> target, Direction -> dir, Assumptions -> as]. */
/* F with every real root Surd[u, n] of x written, on ONE side of the finite
 * point `target`, in the radical that equals it there (fix C17): u^(1/n) where
 * u > 0, -(-u)^(1/n) where u < 0 (n odd), u^(1/n) for an even n (Surd is
 * defined only where u >= 0).  The sign of u is read just beside the target
 * on the side of `dir`.  A one-sided limit of F is the one-sided limit of
 * this form, which the Limit engine knows; Surd itself it does not
 * (1/Surd[x^3 + 1, 3] at its branch point x = -1).  NULL when F has no Surd
 * of x, the side is unspecified, or a radicand's sign cannot be read. */
static Expr* nl_surd_side_form(Expr* F, Expr* x, Expr* target, NLDir dir) {
    double tv;
    if (dir == NL_DIR_NONE || !contains_head(F, "Surd") || nl_numeric(target, &tv) != 1)
        return NULL;
    double probe = tv + (dir == NL_DIR_ABOVE ? 1.0 : -1.0) * 1e-9 * (1.0 + fabs(tv));
    /* the Surd nodes of F */
    Expr* cases = eval_take(mk_fn3("Cases", expr_copy(F),
        parse_expression("Surd[_, _Integer]"),
        mk_fn2("List", expr_new_integer(0), mk_sym("Infinity"))));
    if (!cases || !head_name_is(cases, "List")) { if (cases) expr_free(cases); return NULL; }
    size_t nc = cases->data.function.arg_count;
    Expr** rules = malloc((nc ? nc : 1) * sizeof(Expr*));
    size_t nr = 0;
    bool ok = true;
    for (size_t i = 0; i < nc && ok; i++) {
        Expr* sd = cases->data.function.args[i];
        Expr* u = sd->data.function.args[0];
        Expr* n = sd->data.function.args[1];
        if (!contains_symbol(u, x) || n->type != EXPR_INTEGER || n->data.integer < 2) continue;
        Expr* uv = eval_take(mk_fn1("N", mk_fn2("ReplaceAll", expr_copy(u),
                                 mk_fn2("Rule", expr_copy(x), expr_new_real(probe)))));
        double d;
        int k = uv ? nl_numeric(uv, &d) : 0;
        if (uv) expr_free(uv);
        if (k != 1 || d == 0.0) { ok = false; break; }
        Expr* rad;
        Expr* expo = make_rational(1, n->data.integer);
        if (d > 0.0 || n->data.integer % 2 == 0)
            rad = mk_fn2("Power", expr_copy(u), expo);
        else
            rad = mk_fn2("Times", expr_new_integer(-1),
                         mk_fn2("Power", mk_fn2("Times", expr_new_integer(-1), expr_copy(u)), expo));
        rules[nr++] = mk_fn2("Rule", expr_copy(sd), rad);
    }
    expr_free(cases);
    if (!ok || nr == 0) {
        for (size_t i = 0; i < nr; i++) expr_free(rules[i]);
        free(rules);
        return NULL;
    }
    Expr* rl = expr_new_function(mk_sym("List"), rules, nr);
    free(rules);
    return eval_take(mk_fn2("ReplaceAll", expr_copy(F), rl));
}

static Expr* nl_limit_raw(Expr* F, Expr* x, Expr* target, NLDir dir, Expr* as);

/* Seconds a limit of F at an infinite endpoint may take (nl_limit_raw). */
#define NL_INF_LIMIT_BUDGET 10

static Expr* nl_limit(Expr* F, Expr* x, Expr* target, NLDir dir, Expr* as) {
    Expr* Fs = nl_surd_side_form(F, x, target, dir);
    if (Fs) {
        Expr* r = nl_limit_raw(Fs, x, target, dir, as);
        expr_free(Fs);
        return r;
    }
    return nl_limit_raw(F, x, target, dir, as);
}

static Expr* nl_limit_raw(Expr* F, Expr* x, Expr* target, NLDir dir, Expr* as) {
    Expr* rule = mk_fn2("Rule", expr_copy(x), expr_copy(target));
    Expr* call;
    if (dir == NL_DIR_NONE && !as) {
        call = mk_fn2("Limit", expr_copy(F), rule);
    } else {
        /* Build the trailing options: Direction (if directed) and Assumptions.
         * Four slots: F, the rule, and both options.  This held three until
         * v0.6660, so a DIRECTED limit under assumptions wrote one pointer past
         * the block -- invisible on macOS (the 24-byte block is rounded up),
         * glibc's next chunk header on Linux, where an unrelated later free()
         * aborted with "double free or corruption" (30 Mathar corpus integrals,
         * integrate_gr132_2_tests). */
        Expr* opts[4];
        size_t no = 0;
        opts[no++] = expr_copy(F);
        opts[no++] = rule;
        if (dir != NL_DIR_NONE)
            opts[no++] = mk_fn2("Rule", mk_sym("Direction"),
                             expr_new_string(dir == NL_DIR_ABOVE ? "FromAbove" : "FromBelow"));
        if (as)
            opts[no++] = mk_fn2("Rule", mk_sym("Assumptions"), expr_copy(as));
        call = expr_new_function(mk_sym("Limit"), opts, no);
    }
    /* every Limit here is an internal probe (the endpoints, the jumps at the
     * breakpoints): an arithmetic warning inside it is not the user's, so it
     * is kept from the terminal (Quiet) and from an enclosing Check (the
     * arithmetic mute), as nl_eval_at already did for its own calls
     * (hardening with R4-B04, whose leak was King's rule's midpoint probe) */
    /* A limit at infinity runs under a budget: the incomplete-Gamma
     * antiderivative of x^(p-1) Cos[x] (p > 1) kept the Limit engine's
     * asymptotic layers busy past 60 s (review 2026-12-30, E368).  An
     * exhausted budget is no value ($Failed -> NULL), never a divergence. */
    if (nl_is_infinite(target))
        call = mk_fn3("TimeConstrained", call, expr_new_integer(NL_INF_LIMIT_BUDGET),
                      mk_sym("$Failed"));
    arith_warnings_mute_push();
    Expr* r = eval_take(mk_fn1("Quiet", call));
    arith_warnings_mute_pop();
    if (r && r->type == EXPR_SYMBOL && r->data.symbol.name == SYM_DollarFailed) {
        expr_free(r);
        return NULL;
    }
    return r;
}

/* Evaluate F at `target`, approaching per `dir`.  Uses direct substitution
 * (Refine'd under `as`) at ordinary finite points and the Limit engine at
 * infinite / singular points (or when substitution is itself singular). */
static Expr* nl_eval_at(Expr* F, Expr* x, Expr* target, NLDir dir, Expr* as) {
    arith_warnings_mute_push();
    Expr* out;
    if (nl_is_infinite(target)) {
        out = nl_limit(F, x, target, NL_DIR_NONE, as);
    } else {
        /* Quiet: a direct boundary substitution can hit a Power::infy on a form
         * like 0^(1-b) that the Refine/Limit below then resolves; it is an
         * internal probe and must not surface from Integrate. */
        Expr* sub = eval_take(mk_fn1("Quiet",
                                 mk_fn2("ReplaceAll", expr_copy(F),
                                        mk_fn2("Rule", expr_copy(x),
                                               expr_copy(target)))));
        /* Under Assumptions, Refine the substituted boundary so a symbolic
         * endpoint closes cleanly: ArcSin[a/Sqrt[a^2]] -> Pi/2 for a>0, and a
         * transient 0^(1-b) -> 0 for 0<b<1 (left unresolved it later leaks a
         * Power::infy).  Refine of an already-clean value is a no-op.  Quiet: an
         * internal boundary-cleanup probe. */
        if (sub && as && !nl_is_infinite(sub) && !contains_symbol(sub, x)) {
            Expr* ref = eval_take(mk_fn1("Quiet", mk_fn2("Refine", sub, expr_copy(as))));  /* consumes sub */
            if (ref) sub = ref;
        }
        if (sub && nl_is_infinite(sub)) {
            /* Direct substitution lands on a bare directed infinity: F itself
             * blows up at this interior finite point (e.g. F = -ArcTanh[x] at
             * x = 1, where ArcTanh[1] = Infinity).  That is a genuine boundary
             * divergence -- keep the sentinel so it propagates to the idiv
             * path -- and it is a strictly better answer than the one-sided
             * Limit, which the engine may leave unevaluated. */
            out = sub;
        } else if (nl_is_finite_closed(sub, x) &&
                   !nl_cut_head_arg_diverges(F, x, target) &&
                   !limit_point_on_branch_cut(F, x, target)) {
            out = sub;
        } else {
            if (sub) expr_free(sub);
            out = nl_limit(F, x, target, dir, as);
        }
    }
    arith_warnings_mute_pop();
    return out;
}

/* -------------------------------------------------------------------------
 * Divergence reporting + continuity cross-check.
 * ---------------------------------------------------------------------- */

/* The held-idiv region (integrate_idiv_defer_begin): its nesting depth and
 * whether an idiv was held in the innermost one. */
static int  g_idiv_hold = 0;
static bool g_idiv_pending = false;

bool integrate_idiv_defer_begin(void) {
    bool prev = g_idiv_pending;
    g_idiv_hold++;
    g_idiv_pending = false;
    return prev;
}

bool integrate_idiv_defer_end(bool prev) {
    bool held = g_idiv_pending;
    if (g_idiv_hold > 0) g_idiv_hold--;
    g_idiv_pending = prev;
    return held;
}

int* integrate_idiv_defer_counter(void) { return &g_idiv_hold; }

/* Emit the Mathematica-style Integrate::idiv warning to stderr, naming the
 * integrand and interval.  Shared (declared in the header) so other definite
 * mechanisms can report divergence with the same diagnostic. */
static unsigned long g_idiv_emitted = 0;
unsigned long integrate_idiv_emitted_count(void) { return g_idiv_emitted; }

void integrate_emit_idiv(Expr* f, Expr* a, Expr* b) {
    if (g_idiv_hold > 0) { g_idiv_pending = true; return; }
    g_idiv_emitted++;
    f = integrate_display_form(f);
    a = integrate_display_form(a);
    b = integrate_display_form(b);
    char* fs = expr_to_string(f);
    char* as = expr_to_string(a);
    char* bs = expr_to_string(b);
    mth_message("Integrate", "idiv", "Integral of %s does not converge on {%s, %s}.", fs ? fs : "?", as ? as : "?", bs ? bs : "?");
    free(fs); free(as); free(bs);
    expr_free(f); expr_free(a); expr_free(b);
}

/* Numerically cross-check a symbolic definite value `V` against NIntegrate.
 * Returns true iff both are finite reals agreeing to a loose relative
 * tolerance -- an uncorrected branch jump is a large (O(Pi/period)) discrepancy
 * far above the tolerance, while quadrature noise sits far below it, so this
 * catches every value-affecting jump without being fooled by NIntegrate's own
 * inaccuracy.  Returns false (reject) if NIntegrate cannot produce a value. */
static bool nl_crosscheck_ok(Expr* f, Expr* x, Expr* a, Expr* b, Expr* V,
                             Expr* const* mids, size_t nmid) {
    double vd;
    if (nl_numeric(V, &vd) != 1) {
        /* A real value telescoped from a complex-written antiderivative carries
         * an imaginary rounding residue (~1e-16); accept its real part when the
         * imaginary part is negligible, reject a genuinely complex value. */
        Expr* nv = eval_take(mk_fn1("N", expr_copy(V)));
        Expr *re = NULL, *im = NULL;
        double rv, iv;
        bool ok = nv && is_complex(nv, &re, &im) && nl_real_double(re, &rv) &&
                  nl_real_double(im, &iv) && fabs(iv) <= 1e-9 * (1.0 + fabs(rv));
        if (nv) expr_free(nv);
        if (!ok) return false;                    /* V not a finite (real) value */
        vd = rv;
    }

    /* the shared silent probe (integrate_sample.c) */
    double nd, nim;
    if (!integrate_nintegrate_probe_split(f, x, a, b, mids, nmid, &nd, &nim) || nim != 0.0)
        return false;                             /* cannot validate -> reject */
    return fabs(vd - nd) <= 1e-3 * (1.0 + fabs(vd));
}

/* N[e] as a complex double (re, im); false unless it is a finite number. */
static bool nl_complex_double(Expr* e, double* re, double* im) {
    Expr* nv = eval_take(mk_fn1("Quiet", mk_fn1("N", expr_copy(e))));
    if (!nv) return false;
    Expr *pr = NULL, *pi = NULL;
    bool ok;
    if (is_complex(nv, &pr, &pi)) {
        ok = nl_real_double(pr, re) && nl_real_double(pi, im);
    } else {
        *im = 0.0;
        ok = nl_real_double(nv, re);
    }
    expr_free(nv);
    return ok && isfinite(*re) && isfinite(*im);
}

/* True when the integrand itself takes non-real values inside (a, b): sampled
 * at seven interior points of a finite real interval.  A polylogarithm past its
 * branch point (PolyLog[2, x] for x > 1), a radical of a sign-changing radicand
 * or a Log of a negative argument is complex there, so its definite integral is
 * legitimately complex -- not the artifact of a branch crossing that a complex
 * value of a REAL integrand is (step 4b'). */
static int nl_eval_num_at(Expr* expr, Expr* x, double xv, double* out);
static bool nl_is_fractional_exponent(const Expr* e);

/* True when the radicand g (a rational function of x) is negative somewhere
 * strictly inside (av, bv): the real roots of its numerator and denominator
 * (NSolve over the reals) cut (av, bv) into regions of constant sign, and g is
 * read at the middle of each.  A radicand that is not a rational function of x
 * is scanned on a grid instead (nl_expr_interior_zero's spacing). */
static bool nl_radicand_negative_inside(Expr* g, const Expr* x, double av, double bv) {
    Expr* tog = eval_take(mk_fn1("Together", expr_copy(g)));
    if (!tog) return false;
    Expr* parts[2] = {
        eval_take(mk_fn1("Numerator", expr_copy(tog))),
        eval_take(mk_fn1("Denominator", expr_copy(tog))) };
    expr_free(tog);
    double* cut = malloc(2 * sizeof(double));
    size_t nc = 0, capc = 2;
    cut[nc++] = av; cut[nc++] = bv;
    bool rational = true;
    for (int k = 0; k < 2 && rational; k++) {
        Expr* p = parts[k];
        if (!p || !contains_symbol(p, x)) continue;
        Expr* pq = eval_take(mk_fn2("PolynomialQ", expr_copy(p), expr_copy((Expr*)x)));
        bool poly = pq && pq->type == EXPR_SYMBOL && pq->data.symbol.name == SYM_True;
        if (pq) expr_free(pq);
        if (!poly) { rational = false; break; }
        /* x /. NSolve[p == 0, x, Reals] */
        Expr* sol = eval_take(mk_fn1("Quiet", mk_fn2("ReplaceAll", expr_copy((Expr*)x),
                        mk_fn3("NSolve", mk_fn2("Equal", expr_copy(p), expr_new_integer(0)),
                               expr_copy((Expr*)x), mk_sym("Reals")))));
        if (!sol || !head_name_is(sol, "List")) { if (sol) expr_free(sol); rational = false; break; }
        for (size_t i = 0; i < sol->data.function.arg_count; i++) {
            double r;
            if (nl_numeric(sol->data.function.args[i], &r) == 1 && r > av && r < bv) {
                if (nc == capc) { capc *= 2; cut = realloc(cut, capc * sizeof(double)); }
                cut[nc++] = r;
            }
        }
        expr_free(sol);
    }
    for (int k = 0; k < 2; k++) if (parts[k]) expr_free(parts[k]);
    bool neg = false;
    if (rational) {
        /* sort the cut points (few: insertion sort) */
        for (size_t i = 1; i < nc; i++) {
            double t = cut[i]; size_t j = i;
            while (j > 0 && cut[j - 1] > t) { cut[j] = cut[j - 1]; j--; }
            cut[j] = t;
        }
        for (size_t i = 0; i + 1 < nc && !neg; i++) {
            if (cut[i + 1] - cut[i] <= 1e-12 * (1.0 + fabs(cut[i]))) continue;
            double gv;
            if (nl_eval_num_at(g, (Expr*)x, 0.5 * (cut[i] + cut[i + 1]), &gv) == 1 && gv < 0.0)
                neg = true;
        }
    } else {
        const int N = 256;
        for (int i = 1; i < N && !neg; i++) {
            double gv;
            if (nl_eval_num_at(g, (Expr*)x, av + (bv - av) * ((double)i / N), &gv) == 1 && gv < 0.0)
                neg = true;
        }
    }
    free(cut);
    return neg;
}

/* Does e hold a fractional power Power[g, p] of a radicand g that is negative
 * somewhere inside (av, bv) (so e, its principal value, is complex there)? */
static bool nl_negative_radicand_inside(Expr* e, const Expr* x, double av, double bv) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    if (head_name_is(e, "Power") && e->data.function.arg_count == 2) {
        Expr* base = e->data.function.args[0];
        if (nl_is_fractional_exponent(e->data.function.args[1]) && contains_symbol(base, x)) {
            arith_warnings_mute_push();
            bool neg = nl_radicand_negative_inside(base, x, av, bv);
            arith_warnings_mute_pop();
            if (neg) return true;
        }
    }
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (nl_negative_radicand_inside(e->data.function.args[i], x, av, bv)) return true;
    return false;
}

static bool nl_complex_valued_inside(Expr* f, Expr* x, Expr* a, Expr* b) {
    double av, bv;
    if (nl_numeric(a, &av) != 1 || nl_numeric(b, &bv) != 1) return false;
    if (bv < av) { double t = av; av = bv; bv = t; }
    /* A radicand negative on a subinterval makes f complex there however thin
     * the subinterval: x/Sqrt[x^4 + 10x^2 - 96x - 71] on [4, 10] is imaginary
     * on [4, 4.152) alone, which the seven samples below all missed, and the
     * complex value of the convergent integral was refused as a divergence
     * (Integrate::idiv; TRAGER_ADVERSARIAL_R3 D04).  The sign regions of each
     * radicand are read off its real roots. */
    if (nl_negative_radicand_inside(f, x, av, bv)) return true;
    bool found = false;
    arith_warnings_mute_push();
    for (int i = 0; i < 7 && !found; i++) {
        double xv = av + (bv - av) * ((double)i + 0.37) / 7.0;
        Expr* sub = eval_take(mk_fn1("Quiet", mk_fn2("ReplaceAll", expr_copy(f),
                                     mk_fn2("Rule", expr_copy(x), expr_new_real(xv)))));
        double re, im;
        if (sub && nl_complex_double(sub, &re, &im) && fabs(im) > 1e-9 * (1.0 + fabs(re)))
            found = true;
        if (sub) expr_free(sub);
    }
    arith_warnings_mute_pop();
    return found;
}

/* The complex counterpart of nl_crosscheck_ok, for an integrand that is complex
 * on part of (a, b): N[V] against NIntegrate as complex numbers. */
static bool nl_crosscheck_complex_ok(Expr* f, Expr* x, Expr* a, Expr* b, Expr* V,
                                     Expr* const* mids, size_t nmid) {
    double vr, vi, nr, ni_;
    if (!nl_complex_double(V, &vr, &vi)) return false;
    if (!integrate_nintegrate_probe_split(f, x, a, b, mids, nmid, &nr, &ni_)) return false;
    double mag = sqrt(vr * vr + vi * vi);
    /* the real check's tolerance: a branch jump is O(Pi), quadrature noise far less */
    return hypot(vr - nr, vi - ni_) <= 1e-3 * (1.0 + mag);
}

/* Evaluate `expr` with x := xv (a machine real), classifying like nl_numeric:
 * 0 = not a real number, 1 = finite real (in *out), 2/3 = +/-Infinity. */
static int nl_eval_num_at(Expr* expr, Expr* x, double xv, double* out) {
    /* an internal probe: a sample at a pole or a branch point of F is a
     * 1/0 that is not the user's message.  Quiet for the terminal, the
     * arithmetic mute for an enclosing Check (hardening with R4-B04) */
    arith_warnings_mute_push();
    Expr* sub = eval_take(mk_fn1("Quiet", mk_fn2("ReplaceAll", expr_copy(expr),
                                 mk_fn2("Rule", expr_copy(x), expr_new_real(xv)))));
    arith_warnings_mute_pop();
    if (!sub) return 0;
    int k = nl_numeric(sub, out);
    expr_free(sub);
    return k;
}

/* Numeric resolution of an undecidable pole set: scan Denominator[Together[f]]
 * across (a, b) for a real root.  Solve sometimes returns spurious complex
 * conditional roots for a nowhere-vanishing trig denominator (e.g. 2+Cos[x]),
 * flagging the pole set undecidable when there is in fact no real pole; a direct
 * sign-change / near-tangency scan settles it.  Returns
 *    1 = a real root lies strictly inside (a, b) (genuine interior pole),
 *    0 = no real root found on the grid,
 *   -1 = cannot scan (non-numeric/infinite bounds, or den not real on the grid). */
static int nl_denominator_interior_root_scan(Expr* f, Expr* x, Expr* a, Expr* b) {
    Expr* tog = eval_take(mk_fn1("Together", expr_copy(f)));
    if (!tog) return -1;
    Expr* den = eval_take(mk_fn1("Denominator", tog));   /* tog consumed */
    if (!den) return -1;
    if (!contains_symbol(den, x)) { expr_free(den); return 0; }

    double av, bv;
    if (nl_numeric(a, &av) != 1 || nl_numeric(b, &bv) != 1) { expr_free(den); return -1; }
    if (bv < av) { double t = av; av = bv; bv = t; }

    const int N = 512;
    double span = bv - av;
    double prev = 0.0;
    bool have_prev = false;
    int result = 0;
    for (int i = 0; i <= N && result == 0; i++) {
        double xv = av + span * ((double)i / (double)N);
        double dv;
        int k = nl_eval_num_at(den, x, xv, &dv);
        if (k != 1) { result = -1; break; }        /* den not real -> undecidable */
        bool interior = (i != 0 && i != N);
        if (interior && fabs(dv) < 1e-9) { result = 1; break; }   /* tangency */
        if (have_prev && prev * dv < 0.0)  { result = 1; break; } /* sign change */
        prev = dv; have_prev = true;
    }
    expr_free(den);
    return result;
}

/* -------------------------------------------------------------------------
 * Symbolic bounds: the hull of the integration range (issue #282).
 * -------------------------------------------------------------------------
 * With a symbolic bound (Integrate[x Tan[x], {x, -1, t}, Assumptions ->
 * 0 < t < 1]) the numeric cross-checks above have no interval to check, so
 * an antiderivative that needs one (a polylogarithm ladder in E^(I x), a
 * head with unknown cuts, an undecidable pole set) used to be refused
 * outright.  But every interval [a, b] the assumptions admit lies inside one
 * fixed numeric interval, the HULL [L, U]: L the least value a or b can
 * take, U the greatest, read off the assumptions' numeric bounds on the
 * parameters by interval arithmetic.  An antiderivative F that is continuous
 * on the whole hull is a continuous antiderivative on every admitted
 * [a, b], so F(b) - F(a) is the integral for EVERY admitted parameter value
 * -- which is exactly the certificate the symbolic answer needs.  F's
 * continuity on the hull is checked numerically (nl_hull_continuity_ok); a
 * hull the assumptions do not bound (t > 0) certifies nothing. */

/* The tightest numeric bounds the assumptions `as` state directly on the
 * symbol p: lo <= p <= hi (-Inf / +Inf when a side is unbounded).  Reads the
 * normalized facts (chained inequalities already split into pairs); a side
 * of a relation is a bound when it is a numeric constant (1, Pi/2, E).  Only
 * facts that entail the bound are read, so the range is sound, though it may
 * be wider than the true one (a coupling s < t gives t no bound). */
static void nl_param_range(const Expr* p, Expr* as, double* lo, double* hi) {
    *lo = -INFINITY; *hi = INFINITY;
    if (!as) return;
    AssumeCtx* ctx = assume_ctx_from_expr(as);
    if (ctx->inconsistent) { assume_ctx_free(ctx); return; }
    for (size_t i = 0; i < ctx->count; i++) {
        const Expr* f = ctx->facts[i];
        if (!f || f->type != EXPR_FUNCTION || f->data.function.arg_count != 2) continue;
        bool less = head_name_is(f, "Less") || head_name_is(f, "LessEqual");
        bool greater = head_name_is(f, "Greater") || head_name_is(f, "GreaterEqual");
        if (!less && !greater) continue;
        Expr* l = f->data.function.args[0];
        Expr* r = f->data.function.args[1];
        Expr* other;
        bool upper;        /* the fact bounds p from above */
        if (expr_eq(l, (Expr*)p))      { other = r; upper = less; }
        else if (expr_eq(r, (Expr*)p)) { other = l; upper = greater; }
        else continue;
        if (!expr_is_numeric_quantity(other)) continue;
        double v;
        if (nl_numeric(other, &v) != 1) continue;
        if (upper) { if (v < *hi) *hi = v; }
        else       { if (v > *lo) *lo = v; }
    }
    assume_ctx_free(ctx);
}

/* The numeric range [lo, hi] of the bound expression e over the parameter
 * ranges the assumptions give (interval arithmetic: each parameter replaced
 * by Interval[{lo, hi}] and the whole evaluated numerically).  False when a
 * parameter is unbounded or the result is not one finite interval. */
static bool nl_bound_range(Expr* e, Expr* as, double* lo, double* hi) {
    double v;
    int k = nl_numeric(e, &v);
    if (k == 1) { *lo = *hi = v; return true; }
    if (k != 0 || !as) return false;
    Expr** ps = NULL; size_t np = 0;
    nl_collect_param_syms(e, &ps, &np);
    bool ok = np > 0;
    Expr* rules = NULL;
    if (ok) {
        Expr** rs = malloc(np * sizeof(Expr*));
        size_t nr = 0;
        for (size_t i = 0; i < np; i++) {
            double plo, phi;
            nl_param_range(ps[i], as, &plo, &phi);
            if (!ok || !isfinite(plo) || !isfinite(phi) || plo > phi) { ok = false; continue; }
            rs[nr++] = mk_fn2("Rule", expr_copy(ps[i]),
                              mk_fn1("Interval", mk_fn2("List", expr_new_real(plo),
                                                        expr_new_real(phi))));
        }
        if (ok) rules = expr_new_function(mk_sym("List"), rs, nr);
        else { for (size_t i = 0; i < nr; i++) expr_free(rs[i]); }
        free(rs);
    }
    for (size_t i = 0; i < np; i++) expr_free(ps[i]);
    free(ps);
    if (!ok) return false;
    arith_warnings_mute_push();
    Expr* iv = eval_take(mk_fn1("Quiet", mk_fn1("N",
                   mk_fn2("ReplaceAll", expr_copy(e), rules))));
    arith_warnings_mute_pop();
    ok = iv && head_name_is(iv, "Interval") && iv->data.function.arg_count == 1 &&
         head_name_is(iv->data.function.args[0], "List") &&
         iv->data.function.args[0]->data.function.arg_count == 2 &&
         nl_real_double(iv->data.function.args[0]->data.function.args[0], lo) &&
         nl_real_double(iv->data.function.args[0]->data.function.args[1], hi) &&
         isfinite(*lo) && isfinite(*hi) && *lo <= *hi;
    if (iv) expr_free(iv);
    return ok;
}

/* The hull [L, U] of every interval {a, b} the assumptions admit, either
 * orientation.  False unless both bounds have finite numeric ranges and the
 * hull is a proper interval.  *Lpar / *Upar: that end of the hull is the end
 * of a parameter's range (an end the bound approaches, maybe never reaches),
 * not a fixed numeric bound. */
static bool nl_symbolic_hull(Expr* a, Expr* b, Expr* as, double* L, double* U,
                             bool* Lpar, bool* Upar) {
    double alo, ahi, blo, bhi;
    if (!nl_bound_range(a, as, &alo, &ahi) || !nl_bound_range(b, as, &blo, &bhi))
        return false;
    double v;
    bool afix = nl_numeric(a, &v) == 1, bfix = nl_numeric(b, &v) == 1;
    *L = fmin(alo, blo);
    *U = fmax(ahi, bhi);
    *Lpar = (!afix && alo == *L) || (!bfix && blo == *L);
    *Upar = (!afix && ahi == *U) || (!bfix && bhi == *U);
    return *L < *U;
}

/* N[e /. x -> xv] as a complex double; false unless finite.  A silent probe. */
static bool nl_complex_at(Expr* e, Expr* x, double xv, double* re, double* im) {
    arith_warnings_mute_push();
    Expr* sub = eval_take(mk_fn1("Quiet", mk_fn2("ReplaceAll", expr_copy(e),
                                 mk_fn2("Rule", expr_copy(x), expr_new_real(xv)))));
    bool ok = sub && nl_complex_double(sub, re, im);
    arith_warnings_mute_pop();
    if (sub) expr_free(sub);
    return ok;
}

/* The continuity walk of nl_hull_continuity_ok over [p, q], F(p) and F(q)
 * known: the 5-point Gauss-Legendre value of the integral of f over [p, q]
 * against F(q) - F(p).  A piece where they disagree is bisected; a smooth F
 * agrees once the pieces are short enough, while a jump of F inside the
 * piece survives every bisection (the difference tends to the jump), so the
 * walk fails there at the depth limit.  *budget bounds the evaluations. */
static bool nl_hull_piece_ok(Expr* F, Expr* f, Expr* x, double p, double q,
                             double Fpr, double Fpi, double Fqr, double Fqi,
                             int depth, int* budget) {
    static const double gx[5] = { 0.0, -0.5384693101056831, 0.5384693101056831,
                                  -0.9061798459386640, 0.9061798459386640 };
    static const double gw[5] = { 0.5688888888888889, 0.4786286704993665, 0.4786286704993665,
                                  0.2369268850561891, 0.2369268850561891 };
    double c = 0.5 * (p + q), h = 0.5 * (q - p);
    double qr = 0.0, qi = 0.0;
    for (int k = 0; k < 5; k++) {
        double fr, fi;
        if (--*budget < 0 || !nl_complex_at(f, x, c + h * gx[k], &fr, &fi)) return false;
        qr += gw[k] * fr;
        qi += gw[k] * fi;
    }
    qr *= h; qi *= h;
    double dr = Fqr - Fpr, di = Fqi - Fpi;
    double scale = 1.0 + hypot(dr, di) + hypot(qr, qi) + hypot(Fpr, Fpi) + hypot(Fqr, Fqi);
    if (hypot(dr - qr, di - qi) <= 1e-8 * scale) return true;
    if (depth >= 48) return false;
    double mr, mi;
    if (--*budget < 0 || !nl_complex_at(F, x, c, &mr, &mi)) return false;
    return nl_hull_piece_ok(F, f, x, p, c, Fpr, Fpi, mr, mi, depth + 1, budget) &&
           nl_hull_piece_ok(F, f, x, c, q, mr, mi, Fqr, Fqi, depth + 1, budget);
}

/* F is a continuous antiderivative of f on the hull [L, U]: F' = f and no
 * jump anywhere inside, checked piece by piece (nl_hull_piece_ok).  An end
 * of the hull that is the end of a parameter's range (Lpar / Upar) is moved
 * inward by 10^-6 of the hull: the range may approach a pole of f there
 * that it never reaches (Tan[x] on {0, t} with t < Pi/2), and F is read in
 * machine arithmetic -- next to the pole a Log[1 - I E^(-I x)] term loses
 * the digits a closer end would need.  A fixed numeric end is kept exact
 * (moved only where F is not finite at all). */
static bool nl_hull_continuity_ok(Expr* F, Expr* f, Expr* x, double L, double U,
                                  bool Lpar, bool Upar) {
    double w = U - L;
    if (!(w > 0.0) || !isfinite(w)) return false;
    if (Lpar) L += 1e-6 * w;
    if (Upar) U -= 1e-6 * w;
    double Lr, Li, Ur, Ui;
    if (!nl_complex_at(F, x, L, &Lr, &Li)) {
        if (Lpar) return false;
        L += 1e-6 * w;
        if (!nl_complex_at(F, x, L, &Lr, &Li)) return false;
    }
    if (!nl_complex_at(F, x, U, &Ur, &Ui)) {
        if (Upar) return false;
        U -= 1e-6 * w;
        if (!nl_complex_at(F, x, U, &Ur, &Ui)) return false;
    }
    const int NP = 16;
    int budget = 6000;
    double pr = Lr, pi = Li, p = L;
    for (int i = 1; i <= NP; i++) {
        double q = (i == NP) ? U : L + (U - L) * ((double)i / (double)NP);
        double qr, qi;
        if (i == NP) { qr = Ur; qi = Ui; }
        else if (!nl_complex_at(F, x, q, &qr, &qi)) return false;
        if (!nl_hull_piece_ok(F, f, x, p, q, pr, pi, qr, qi, 0, &budget)) return false;
        p = q; pr = qr; pi = qi;
    }
    return true;
}

/* The symbolic value V of Integrate[f, {x, a, b}] at the admissible sample
 * points of the bounds' parameters against NIntegrate: true iff at least one
 * point agrees and none disagrees.  A guard on the telescoping itself (the
 * boundary values are Refined under the assumptions), after the hull
 * certificate has proved F continuous. */
static bool nl_symbolic_sample_ok(Expr* f, Expr* x, Expr* a, Expr* b, Expr* V, Expr* as) {
    /* every parameter -- the bounds', the value's, the integrand's -- sampled
     * together, from the assumptions' region */
    Expr* ab = mk_fn4("List", expr_copy(a), expr_copy(b), expr_copy(V), expr_copy(f));
    const Expr* params[8];
    size_t np = integrate_sample_collect_params(ab, x, params, 8);
    int agreed = 0;
    bool bad = false;
    for (int k = 0; k < 2 && !bad && np >= 1 && np <= 7; k++) {
        Expr* pt = integrate_sample_region_point(as, params, np, k);
        if (!pt) break;
        Expr* s = eval_take(mk_fn2("ReplaceAll", expr_copy(ab), pt));   /* pt consumed */
        double vr, vi, nr, ni;
        if (s && head_name_is(s, "List") && s->data.function.arg_count == 4 &&
            nl_complex_double(s->data.function.args[2], &vr, &vi) &&
            integrate_nintegrate_probe(s->data.function.args[3], x, s->data.function.args[0],
                                       s->data.function.args[1], &nr, &ni)) {
            if (hypot(vr - nr, vi - ni) <= 1e-6 * (1.0 + hypot(vr, vi))) agreed++;
            else bad = true;
        }
        if (s) expr_free(s);
    }
    expr_free(ab);
    return agreed > 0 && !bad;
}

/* True if exponent `e` denotes a non-integer power (a radical): a Rational with
 * denominator != 1, or a non-integer real.  A radical's real branch can kink or
 * jump where its radicand vanishes, which is the hazard the scan below looks
 * for. */
static bool nl_is_fractional_exponent(const Expr* e) {
    int64_t n, d;
    if (is_rational((Expr*)e, &n, &d)) return d != 1 && d != -1;
    if (e->type == EXPR_REAL) {
        double v = e->data.real;
        return fabs(v - nearbyint(v)) > 1e-12;
    }
    return false;
}

/* Grid-scan `g` over (av, bv) for an interior real zero (sign change across a
 * subinterval, or a near-tangency at an interior node).  Samples where g is not
 * a finite real are skipped (they break the running sign but are not evidence of
 * a zero). */
static bool nl_expr_interior_zero(Expr* g, const Expr* x, double av, double bv) {
    if (bv < av) { double t = av; av = bv; bv = t; }
    const int N = 256;
    double span = bv - av;
    double prev = 0.0; bool have_prev = false;
    for (int i = 0; i <= N; i++) {
        double xv = av + span * ((double)i / (double)N);
        double gv;
        if (nl_eval_num_at(g, (Expr*)x, xv, &gv) != 1) { have_prev = false; continue; }
        bool interior = (i != 0 && i != N);
        if (interior && fabs(gv) < 1e-9) return true;          /* tangency */
        if (have_prev && prev * gv < 0.0) return true;          /* sign change */
        prev = gv; have_prev = true;
    }
    return false;
}

/* Recursive walk: does `e` contain a fractional-power node Power[g, p] (p a
 * non-integer) whose radicand g vanishes strictly inside (av, bv)? */
static bool nl_radical_hazard_walk(Expr* e, const Expr* x, double av, double bv) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    if (head_name_is(e, "Power") && e->data.function.arg_count == 2) {
        Expr* base = e->data.function.args[0];
        Expr* expo = e->data.function.args[1];
        if (nl_is_fractional_exponent(expo) && contains_symbol(base, x) &&
            nl_expr_interior_zero(base, x, av, bv))
            return true;
    }
    if (nl_radical_hazard_walk(e->data.function.head, x, av, bv)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (nl_radical_hazard_walk(e->data.function.args[i], x, av, bv)) return true;
    return false;
}

/* True when the antiderivative F carries a radical whose radicand vanishes
 * inside the integration interval: the real branch of such a radical (e.g.
 * Sqrt[1 - Cos[2x]] = Sqrt[2] Abs[Sin x], which touches 0 at x = Pi) can kink or
 * flip sign there, so a single-branch F(b) - F(a) is unsafe and must be
 * numerically cross-checked.  Needs finite numeric bounds to scan; returns false
 * for symbolic bounds (which the caller's own undecidable-pole path covers). */
static bool nl_find_radical_hazard(Expr* F, const Expr* x, Expr* a, Expr* b) {
    double av, bv;
    if (nl_numeric(a, &av) != 1 || nl_numeric(b, &bv) != 1) return false;
    return nl_radical_hazard_walk(F, x, av, bv);
}

/* e with each constant algebraic subexpression that holds a Root object
 * reduced by RootReduce (a Times keeps its non-algebraic factors, Pi and the
 * like, and has the product of its algebraic ones reduced); a new expression,
 * evaluated, or NULL when nothing changed. */
static Expr* nl_reduce_root_factors_rec(Expr* e, bool* changed) {
    if (!e || e->type != EXPR_FUNCTION || !contains_head(e, "Root")) return expr_copy(e);
    if (flint_qqbar_is_constant_algebraic(e)) {
        Expr* r = eval_take(mk_fn1("RootReduce", expr_copy(e)));
        if (r && !expr_eq(r, e)) { *changed = true; return r; }
        if (r) expr_free(r);
        return expr_copy(e);
    }
    size_t n = e->data.function.arg_count;
    Expr** args = malloc((n ? n : 1) * sizeof(Expr*));
    if (head_name_is(e, "Times")) {
        Expr** alg = malloc((n ? n : 1) * sizeof(Expr*));
        size_t na = 0, nr = 0;
        for (size_t i = 0; i < n; i++) {
            Expr* a = e->data.function.args[i];
            if (a->type != EXPR_SYMBOL && flint_qqbar_is_constant_algebraic(a)) alg[na++] = expr_copy(a);
            else args[nr++] = nl_reduce_root_factors_rec(a, changed);
        }
        if (na > 0) {
            Expr* prod = expr_new_function(mk_sym("Times"), alg, na);
            Expr* r = eval_take(mk_fn1("RootReduce", expr_copy(prod)));
            if (r && !expr_eq(r, prod)) *changed = true;
            args[nr++] = r ? r : expr_copy(prod);
            expr_free(prod);
        }
        free(alg);
        Expr* out = eval_take(expr_new_function(mk_sym("Times"), args, nr));
        free(args);
        return out;
    }
    for (size_t i = 0; i < n; i++) args[i] = nl_reduce_root_factors_rec(e->data.function.args[i], changed);
    Expr* out = eval_take(expr_new_function(expr_copy(e->data.function.head), args, n));
    free(args);
    return out;
}
static Expr* nl_reduce_root_factors(Expr* e) {
    bool changed = false;
    Expr* r = nl_reduce_root_factors_rec(e, &changed);
    if (!changed) { expr_free(r); return NULL; }
    return r;
}

/* -------------------------------------------------------------------------
 * Core Newton-Leibniz driver.
 * ---------------------------------------------------------------------- */

/* Cauchy principal value over [a, b] given the antiderivative F and the interior
 * pole set: valid only when every interior pole is odd-order, detected by a sign
 * change of f across it (odd -> one-sided divergences cancel; even -> no PV).
 * PV = Re[F(b) - F(a)] with F's real branch: the branch-cut crossing at each odd
 * pole contributes a purely imaginary I*Pi*residue that Re removes, leaving the
 * finite real principal value.  Returns NULL when the gate fails or the value is
 * not a finite real. */
static Expr* nl_principal_value(Expr* F, Expr* f, Expr* x, Expr* a, Expr* b,
                                PoleSet* poles, Expr* as);

/* A known analytic constant that must NOT be instantiated when probing realness. */
static bool nl_is_const_name(const char* n) {
    static const char* const C[] = { "Pi", "E", "I", "EulerGamma", "Infinity",
        "Degree", "GoldenRatio", "Catalan", "ComplexInfinity", "Indeterminate",
        "Glaisher", "Khinchin" };
    for (size_t i = 0; i < sizeof C / sizeof *C; i++)
        if (strcmp(n, C[i]) == 0) return true;
    return false;
}

/* Collect `s -> 2` rules for each distinct non-constant LEAF variable symbol of
 * `e`.  A symbol in head position (Plus, Log, CosIntegral, ...) is a function
 * name, not a variable, so the head is recursed into only when it is itself a
 * function -- a bare-symbol head is skipped. */
static void nl_collect_vars(const Expr* e, Expr*** rules, size_t* n, size_t* cap) {
    if (!e) return;
    if (e->type == EXPR_SYMBOL) {
        if (nl_is_const_name(e->data.symbol.name)) return;
        for (size_t i = 0; i < *n; i++)
            if (strcmp((*rules)[i]->data.function.args[0]->data.symbol.name,
                       e->data.symbol.name) == 0) return;
        if (*n == *cap) { *cap = *cap ? *cap * 2 : 4;
                          *rules = realloc(*rules, *cap * sizeof(Expr*)); }
        (*rules)[(*n)++] = mk_fn2("Rule", expr_copy((Expr*)e), expr_new_integer(2));
        return;
    }
    if (e->type != EXPR_FUNCTION) return;
    if (e->data.function.head && e->data.function.head->type == EXPR_FUNCTION)
        nl_collect_vars(e->data.function.head, rules, n, cap);   /* a computed head */
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        nl_collect_vars(e->data.function.args[i], rules, n, cap);
}

/* Log[p], or Log[Abs[p]] when `modulus`, for p = c q1^e1 ... qk^ek
 * (FactorList[Together[p]]) with the sign of every qi decided by the
 * assumptions: Log[|c|] + e1 Log[|q1|] + ... + ek Log[|qk|], |qi| = qi or -qi.
 * The real part of a principal-value antiderivative is a Log of a modulus,
 * which Simplify leaves unsplit: Log[1 - 2 b + b^2]/2 is Log[1 - b] when
 * b < 1, and Re[Log[-1 + b]] is Log[1 - b].  NULL when a sign is undecided;
 * without `modulus`, also when p does not split or is not positive (the Log
 * is then not of this real form).  p borrowed. */
static Expr* nl_log_modulus(Expr* p, Expr* as, bool modulus) {
    Expr* fl = eval_take(mk_fn1("FactorList", mk_fn1("Together", expr_copy(p))));
    if (!fl || !head_name_is(fl, "List")) { if (fl) expr_free(fl); return NULL; }
    size_t nf = fl->data.function.arg_count;
    Expr** terms = malloc((nf + 1) * sizeof(Expr*));
    size_t nt = 0, nsym = 0;
    bool ok = true, split = false;
    Expr* c = expr_new_integer(1);
    for (size_t i = 0; i < nf && ok; i++) {
        Expr* pr = fl->data.function.args[i];
        if (!head_name_is(pr, "List") || pr->data.function.arg_count != 2
            || pr->data.function.args[1]->type != EXPR_INTEGER) { ok = false; break; }
        Expr* q = pr->data.function.args[0];
        int64_t e = pr->data.function.args[1]->data.integer;
        double qv;
        if (nl_numeric(q, &qv) == 1) {
            c = eval_take(mk_fn2("Times", c, mk_fn2("Power", expr_copy(q), expr_new_integer(e))));
            continue;
        }
        nsym++;
        if (e != 1) split = true;
        Expr* absq;
        if (nl_refine_true(mk_fn2("Greater", expr_copy(q), expr_new_integer(0)), as))
            absq = expr_copy(q);
        else if (nl_refine_true(mk_fn2("Less", expr_copy(q), expr_new_integer(0)), as)) {
            absq = eval_take(mk_fn2("Times", expr_new_integer(-1), expr_copy(q)));
            if (e % 2 != 0) c = eval_take(mk_fn2("Times", expr_new_integer(-1), c));
        } else { ok = false; break; }
        terms[nt++] = mk_fn2("Times", expr_new_integer(e), mk_fn1("Log", absq));
    }
    expr_free(fl);
    double cv;
    if (nsym > 1) split = true;
    if (ok && nl_numeric(c, &cv) == 1 && cv != 0.0 && (modulus || (split && cv > 0.0))) {
        if (cv < 0.0) c = eval_take(mk_fn2("Times", expr_new_integer(-1), c));
        terms[nt++] = mk_fn1("Log", c);
        Expr* out = eval_take(expr_new_function(mk_sym("Plus"), terms, nt));
        free(terms);
        return out;
    }
    for (size_t i = 0; i < nt; i++) expr_free(terms[i]);
    free(terms); expr_free(c);
    return NULL;
}

/* True for Log[u] / ArcTanh[u], the atoms nl_re_atom takes the real part of. */
static bool nl_is_re_atom(const Expr* e) {
    return (head_name_is(e, "Log") || head_name_is(e, "ArcTanh"))
        && e->data.function.arg_count == 1;
}

/* Re of a Log or ArcTanh of a real argument, as Logs of moduli:
 * Re[Log[u]] = Log[|u|] and Re[ArcTanh[u]] = (Log[|1 + u|] - Log[|1 - u|])/2
 * (u real, u != +-1: ArcTanh past 1 is ArcCoth plus the branch residue I Pi/2).
 * NULL when a sign is undecided or u is not provably real. */
static Expr* nl_re_atom(Expr* e, Expr* as) {
    Expr* u = e->data.function.args[0];
    if (head_name_is(e, "Log")) return nl_log_modulus(u, as, true);
    if (!nl_refine_true(mk_fn2("Element", expr_copy(u), mk_sym("Reals")), as)) return NULL;
    Expr* up = eval_take(mk_fn2("Plus", expr_new_integer(1), expr_copy(u)));
    Expr* um = eval_take(mk_fn2("Plus", expr_new_integer(1),
                                mk_fn2("Times", expr_new_integer(-1), expr_copy(u))));
    Expr* lp = nl_log_modulus(up, as, true);
    Expr* lm = lp ? nl_log_modulus(um, as, true) : NULL;
    expr_free(up); expr_free(um);
    if (!lm) { if (lp) expr_free(lp); return NULL; }
    return eval_take(mk_fn2("Times", make_rational(1, 2),
                            mk_fn2("Plus", lp, mk_fn2("Times", expr_new_integer(-1), lm))));
}

/* Re[z] with the terms c A of (expanded) z whose c is real and whose atom A
 * (nl_is_re_atom) has a real part nl_re_atom can write, taken out as
 * c Re[A]; the other terms stay under Re.  Exact: Re is linear over real
 * coefficients.  NULL when no term qualifies.  z borrowed. */
static Expr* nl_re_of_logs(Expr* z0, Expr* as) {
    Expr* z = eval_take(mk_fn1("Expand", expr_copy(z0)));
    if (!z) return NULL;
    bool plus = head_name_is(z, "Plus");
    size_t nt = plus ? z->data.function.arg_count : 1;
    Expr** out = malloc((nt + 1) * sizeof(Expr*));
    Expr** rest = malloc((nt ? nt : 1) * sizeof(Expr*));
    size_t no = 0, nr = 0;
    for (size_t i = 0; i < nt; i++) {
        Expr* t = plus ? z->data.function.args[i] : z;
        bool times = head_name_is(t, "Times");
        size_t nfac = times ? t->data.function.arg_count : 1;
        long li = -1;
        for (size_t k = 0; k < nfac; k++) {
            Expr* fk = times ? t->data.function.args[k] : t;
            if (nl_is_re_atom(fk)) {
                if (li >= 0) { li = -2; break; }
                li = (long)k;
            }
        }
        Expr* lm = NULL;
        Expr* coef = NULL;
        if (li >= 0) {
            Expr** cf = malloc((nfac ? nfac : 1) * sizeof(Expr*));
            size_t nc = 0;
            for (size_t k = 0; k < nfac; k++)
                if ((long)k != li) cf[nc++] = expr_copy(t->data.function.args[k]);
            coef = eval_take(expr_new_function(mk_sym("Times"), cf, nc));
            free(cf);
            Expr* lg = times ? t->data.function.args[li] : t;
            if (nl_refine_true(mk_fn2("Element", expr_copy(coef), mk_sym("Reals")), as))
                lm = nl_re_atom(lg, as);
        }
        if (lm) out[no++] = mk_fn2("Times", coef, lm);
        else { if (coef) expr_free(coef); rest[nr++] = expr_copy(t); }
    }
    expr_free(z);
    if (no == 0) {
        for (size_t i = 0; i < nr; i++) expr_free(rest[i]);
        free(out); free(rest);
        return NULL;
    }
    if (nr > 0) out[no++] = mk_fn1("Re", expr_new_function(mk_sym("Plus"), rest, nr));
    free(rest);
    Expr* r = eval_take(expr_new_function(mk_sym("Plus"), out, no));
    free(out);
    return r;
}

/* The real Log forms of a principal value: nl_re_of_logs at every Re and
 * nl_log_modulus at every Log of e.  Consumes e. */
static Expr* nl_split_logs(Expr* e, Expr* as) {
    if (!e || e->type != EXPR_FUNCTION) return e;
    if (head_name_is(e, "Log") && e->data.function.arg_count == 1) {
        Expr* r = nl_log_modulus(e->data.function.args[0], as, false);
        if (r) { expr_free(e); return r; }
        return e;
    }
    if (head_name_is(e, "Re") && e->data.function.arg_count == 1) {
        Expr* r = nl_re_of_logs(e->data.function.args[0], as);
        if (r) { expr_free(e); return nl_split_logs(r, as); }
    }
    size_t n = e->data.function.arg_count;
    Expr** na = malloc((n ? n : 1) * sizeof(Expr*));
    bool changed = false;
    for (size_t i = 0; i < n; i++) {
        Expr* a = e->data.function.args[i];
        na[i] = nl_split_logs(expr_copy(a), as);
        if (!expr_eq(na[i], a)) changed = true;
    }
    if (!changed) {
        for (size_t i = 0; i < n; i++) expr_free(na[i]);
        free(na);
        return e;
    }
    Expr* out = expr_new_function(expr_copy(e->data.function.head), na, n);
    free(na);
    expr_free(e);
    return eval_take(out);
}

/* A principal value computed as Re[F(b)-F(a)] is trustworthy only if it is in
 * fact real: instantiate every non-constant free variable at a sample value and
 * confirm N[.] is a finite real.  Catches the case where Re[] failed to strip a
 * branch-cut's imaginary residue because a special function (CosIntegral[-a]) is
 * treated as real symbolically but evaluates complex -- better to decline
 * (idiv) than return a spurious complex principal value. */
static bool nl_realness_ok(Expr* pvval, Expr* as) {
    Expr** rules = NULL; size_t n = 0, cap = 0;
    nl_collect_vars(pvval, &rules, &n, &cap);
    /* The sample point must lie in the assumptions' region: under 0 < a < b
     * a point on the boundary a == b (where the genuine PV Log[b - a] - Log[a]
     * is -Infinity) would reject a correct real value, and -1 < a < b < 1
     * admits no integer point at all.  The shared region sampler
     * (integrate_sample.h: generic rationals kept where the assumptions hold,
     * else FindInstance) supplies it; with no admissible point the
     * placeholder values stay. */
    if (n > 0) {
        const Expr** ps = malloc(n * sizeof(*ps));
        for (size_t k = 0; k < n; k++) ps[k] = rules[k]->data.function.args[0];
        Expr* pt = integrate_sample_region_point(as, ps, n, 0);
        free(ps);
        for (size_t k = 0; pt && k < n; k++) {
            expr_free(rules[k]->data.function.args[1]);
            rules[k]->data.function.args[1] =
                expr_copy(pt->data.function.args[k]->data.function.args[1]);
        }
        if (pt) expr_free(pt);
    }
    Expr* subbed;
    /* An internal probe: instantiating at a sample can hit a transient
     * Power::infy / Infinity::indet (e.g. 0^(1-b) -> 0^-1 at b=2).  Quiet alone
     * would still let an enclosing Check[] see it, so the arithmetic probe mute
     * brackets it too. */
    arith_warnings_mute_push();
    if (n == 0) {
        subbed = eval_take(mk_fn1("Quiet", mk_fn1("N", expr_copy(pvval))));
    } else {
        Expr* rl = expr_new_function(mk_sym("List"), rules, n);  /* copies the array */
        subbed = eval_take(mk_fn1("Quiet", mk_fn1("N", mk_fn2("ReplaceAll", expr_copy(pvval), rl))));
    }
    arith_warnings_mute_pop();
    free(rules);
    double v;
    bool ok = subbed && nl_numeric(subbed, &v) == 1;   /* finite real only */
    if (subbed) expr_free(subbed);
    return ok;
}

/* True iff `e`, with its free variables instantiated at a sample value, N[.]'s
 * to a finite complex number with a nonzero imaginary part.  This catches a
 * value that is provably complex even when the symbolic Im[.] cannot see it
 * (CosIntegral[-a] is treated as real symbolically but evaluates complex).  A
 * non-numericizing (genuinely symbolic) real result returns false -- it is NOT
 * flagged, so a legitimate symbolic answer is never rejected.  Exposed as
 * integrate_result_is_complex() so the dispatcher's Refine cleanup can avoid
 * INTRODUCING complexity (stripping a Re that was protecting realness). */
bool nl_numeric_is_complex(Expr* e) { return nl_numeric_is_complex_as(e, NULL); }

/* As nl_numeric_is_complex, with the sample point taken inside the region of
 * the assumptions `as` (the shared region sampler, as in nl_realness_ok):
 * under -1 < s < 1 the placeholder s = 2 lies past the branch point of
 * Sqrt[1 - s^2], where a convergent integral's value is complex. */
bool nl_numeric_is_complex_as(Expr* e, Expr* as) {
    Expr** rules = NULL; size_t n = 0, cap = 0;
    nl_collect_vars(e, &rules, &n, &cap);
    if (n > 0 && as) {
        const Expr** ps = malloc(n * sizeof(*ps));
        for (size_t k = 0; k < n; k++) ps[k] = rules[k]->data.function.args[0];
        Expr* pt = integrate_sample_region_point(as, ps, n, 0);
        free(ps);
        for (size_t k = 0; pt && k < n; k++) {
            expr_free(rules[k]->data.function.args[1]);
            rules[k]->data.function.args[1] =
                expr_copy(pt->data.function.args[k]->data.function.args[1]);
        }
        if (pt) expr_free(pt);
    }
    Expr* subbed;
    /* An internal probe: instantiating at a sample can hit a transient
     * Power::infy (the all-2 sample is a pole of 1/(a - b)).  Quiet keeps it
     * off the terminal; the arithmetic mute and the counter rollback keep it
     * from an enclosing Check[] too (as in nl_realness_ok). */
    unsigned long fired = mth_msg_fired_count();
    arith_warnings_mute_push();
    if (n == 0) {
        subbed = eval_take(mk_fn1("Quiet", mk_fn1("N", expr_copy(e))));
    } else {
        Expr* rl = expr_new_function(mk_sym("List"), rules, n);
        subbed = eval_take(mk_fn1("Quiet", mk_fn1("N", mk_fn2("ReplaceAll", expr_copy(e), rl))));
    }
    arith_warnings_mute_pop();
    mth_msg_fired_restore(fired);
    free(rules);
    bool is_cplx = false;
    if (subbed) {
        Expr* re = NULL; Expr* im = NULL;
        if (is_complex(subbed, &re, &im)) {
            double iv;
            is_cplx = nl_real_double(im, &iv) && fabs(iv) > 1e-9;
        }
        expr_free(subbed);
    }
    return is_cplx;
}

static Expr* nl_principal_value(Expr* F, Expr* f, Expr* x, Expr* a, Expr* b,
                                PoleSet* poles, Expr* as) {
    /* Numeric bounds let the odd-order gate size its probe delta from the
     * interval; symbolic bounds (with Assumptions) are allowed too -- the gate
     * is a LOCAL sign-flip test at each (concrete-valued) interior pole, so it
     * only needs a small probe delta, and the endpoint values come from the
     * assumption-aware boundary evaluation below. */
    double av, bv;
    int ak = nl_numeric(a, &av), bk = nl_numeric(b, &bv);
    bool num_bounds = (ak == 1 && bk == 1);
    if (num_bounds && bv < av) { double t = av; av = bv; bv = t; }
    if (!num_bounds && !as) return NULL;   /* symbolic bounds need assumptions */

    /* Odd-order gate: sign of f must flip across every interior pole.  A
     * symbolic pole (x = a) has no numeric probe point; it is admitted when it
     * is provably SIMPLE: Limit[(x - p) f, x -> p] is a finite nonzero residue
     * under the assumptions (a simple pole is odd-order, its one-sided
     * divergences cancel).  Every symbolic pole must pass (they are distinct:
     * poleset_insert_symbolic proved them strictly ordered); a higher-order
     * one declines. */
    for (size_t i = 0; poles->symbolic && i < poles->n; i++) {
        if (!as) return NULL;
        Expr* p = poles->pts[i];
        Expr* g = mk_fn2("Times", mk_fn2("Plus", expr_copy(x),
                             mk_fn2("Times", expr_new_integer(-1), expr_copy(p))),
                         expr_copy(f));
        arith_warnings_mute_push();
        Expr* res = nl_limit(g, x, p, NL_DIR_NONE, as);
        Expr* nz = (res && nl_is_finite_closed(res, x))
            ? eval_take(mk_fn2("Refine", mk_fn2("Unequal", expr_copy(res),
                                                 expr_new_integer(0)), expr_copy(as)))
            : NULL;
        arith_warnings_mute_pop();
        expr_free(g);
        bool simple = nz && nz->type == EXPR_SYMBOL && nz->data.symbol.name == SYM_True;
        if (res) expr_free(res);
        if (nz) expr_free(nz);
        if (!simple) return NULL;
    }
    for (size_t i = 0; i < poles->n && !poles->symbolic; i++) {
        double pv = poles->vals[i];
        double near_other = HUGE_VAL;
        for (size_t j = 0; j < poles->n; j++)
            if (j != i) near_other = fmin(near_other, fabs(pv - poles->vals[j]));
        double near = num_bounds ? fmin(fmin(pv - av, bv - pv), near_other) : near_other;
        if (num_bounds && !(near > 0.0)) return NULL;
        /* delta: a small fraction of the nearest feature, capped at 1e-3 so a
         * symbolic-bound single pole (near == HUGE_VAL) still gets a tight probe. */
        double delta = (near > 0.0 && near < HUGE_VAL) ? fmin(near * 1e-3, 1e-3) : 1e-3;
        double fl, fr;
        if (nl_eval_num_at(f, x, pv - delta, &fl) != 1) return NULL;
        if (nl_eval_num_at(f, x, pv + delta, &fr) != 1) return NULL;
        if (fl == 0.0 || fr == 0.0 || fl * fr > 0.0) return NULL;   /* even order / flat */
    }

    Expr* Fa = nl_eval_at(F, x, a, NL_DIR_ABOVE, as);
    Expr* Fb = nl_eval_at(F, x, b, NL_DIR_BELOW, as);
    if (!Fa || !Fb) { if (Fa) expr_free(Fa); if (Fb) expr_free(Fb); return NULL; }

    Expr* diff = mk_fn2("Plus", Fb, mk_fn2("Times", expr_new_integer(-1), Fa));
    /* Re removes the pole branch-cut's I*Pi residue; Simplify under the
     * assumptions resolves Log[-a] = Log[a] + I Pi for a symbolic bound. */
    Expr* pvval = eval_take(as ? mk_fn1("Quiet", mk_fn2("Simplify",
                                        mk_fn1("Re", expr_copy(diff)), expr_copy(as)))
                               : mk_fn1("Simplify", mk_fn1("Re", expr_copy(diff))));
    if (pvval && as) pvval = nl_split_logs(pvval, as);   /* the real Log forms */
    if (pvval && nl_is_finite_closed(pvval, x) && nl_realness_ok(pvval, as)) {
        expr_free(diff);
        return pvval;   /* genuinely real (0, Log[b/a], 2 SinhIntegral[a], ...) */
    }
    if (pvval) expr_free(pvval);
    /* Simplify under the assumptions can wrongly STRIP the Re from a term it
     * treats as real but that evaluates complex (CosIntegral[-a]), leaving a
     * spurious complex value.  Fall back to the literal Re[F(b)-F(a)], which
     * forces the real part; accept it only if it is a real finite closed form. */
    Expr* pvre = eval_take(mk_fn1("Re", diff));   /* consumes diff */
    if (pvre && nl_is_finite_closed(pvre, x) && nl_realness_ok(pvre, as)) return pvre;
    if (pvre) expr_free(pvre);
    return NULL;
}

Expr* integrate_newton_leibniz_try(Expr* f, Expr* x, Expr* a, Expr* b,
                                   const char* method) {
    return integrate_newton_leibniz_try_pv(f, x, a, b, method, false, NULL);
}

/* True if the integrand f is provably NOT integrable at the finite point pt,
 * approached from `side` (+1 above: a lower endpoint, -1 below: an upper one,
 * 0 both: an interior pole).  The verdict is the shared convergence
 * certificate's (integrate_converge.h): the local order of f at pt, and where
 * it has none, the limits of |x - pt|^(9/10) f and (x - pt) f.  The test is on
 * the integrand itself, not on the antiderivative's boundary limit (which a
 * nested evaluation context can mis-return as finite), so it is
 * context-independent; an undecided verdict is integrable here -- a divergence
 * is never forced that is not proven. */
static bool nl_nonintegrable_at(Expr* f, Expr* x, Expr* pt, int side, Expr* as) {
    return integrate_conv_point(f, x, pt, side, as, NULL) == ICONV_DIVERGES;
}

/* True iff e contains the symbol named `name`. */
static bool contains_symbol_named(const Expr* e, const char* name) {
    if (!e) return false;
    if (e->type == EXPR_SYMBOL) return strcmp(e->data.symbol.name, name) == 0;
    if (e->type != EXPR_FUNCTION) return false;
    if (contains_symbol_named(e->data.function.head, name)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (contains_symbol_named(e->data.function.args[i], name)) return true;
    return false;
}

/* Node count of e, stopping once it exceeds cap (returns a value > cap). */
static size_t nl_node_count_capped(const Expr* e, size_t cap) {
    if (!e) return 0;
    size_t n = 1;
    if (e->type != EXPR_FUNCTION) return n;
    n += nl_node_count_capped(e->data.function.head, cap);
    for (size_t i = 0; i < e->data.function.arg_count && n <= cap; i++)
        n += nl_node_count_capped(e->data.function.args[i], cap - (n < cap ? n : cap));
    return n;
}

/* True iff F holds a PolyLog or Log whose argument contains an exponential of
 * x (E^(c x) or E^(I c x)).  The polylogarithm-ladder antiderivatives
 * (src/internal/PolyLogLadder.m) are written in T = E^(I b x): as x runs
 * along the real axis such an argument circles the origin and can cross the
 * branch cut of Log/PolyLog, where F jumps although the integrand is smooth --
 * so the telescoped value must be confirmed by the continuity cross-check. */
static bool nl_arg_has_exp_of_x(const Expr* e, const Expr* x) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    if (head_name_is(e, "Power") && e->data.function.arg_count == 2 &&
        e->data.function.args[0]->type == EXPR_SYMBOL &&
        e->data.function.args[0]->data.symbol.name == SYM_E &&
        contains_symbol(e->data.function.args[1], (Expr*)x)) return true;
    if (head_name_is(e, "Exp") && contains_symbol(e, (Expr*)x)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (nl_arg_has_exp_of_x(e->data.function.args[i], x)) return true;
    return false;
}

static bool nl_has_exp_polylog(const Expr* F, const Expr* x) {
    if (!F || F->type != EXPR_FUNCTION) return false;
    if ((head_name_is(F, "PolyLog") || head_name_is(F, "Log")) &&
        nl_arg_has_exp_of_x(F, x)) return true;
    for (size_t i = 0; i < F->data.function.arg_count; i++)
        if (nl_has_exp_polylog(F->data.function.args[i], x)) return true;
    return false;
}

/* -------------------------------------------------------------------------
 * Jump correction of a pinned Trager antiderivative (fix C17).
 * -------------------------------------------------------------------------
 * Trager's answer is an exact antiderivative on the curve: D[F] = f wherever
 * F is differentiable.  On the real line its ArcTan and Log terms can still
 * jump -- an ArcTan[u] term by +-Pi c where u passes through a pole, a Log[g]
 * term by 2 Pi I c where g crosses the negative real axis, an ArcTan of a
 * complex argument where it crosses its cut -- so F(b) - F(a) misses those
 * jumps, and the continuity cross-check (rightly) refuses the value.  The
 * fundamental theorem holds on each interval where F is continuous, so
 *
 *     Int_a^b f = F(b-) - F(a+) - Sum_{jumps t} (F(t+) - F(t-)).
 *
 * The jumps are found numerically: on each piece between the breakpoints the
 * driver already uses (poles of f, cuts of F), a grid compares the increment
 * of F over each cell with a Simpson estimate of the integral of f; a cell
 * whose discrepancy survives bisection down to a width of 1e-13 holds a jump.
 * The VALUE of each jump is exact, not numeric: every top-level term
 * T = c h(x) of F (c free of x) jumps by an integer combination of c Pi and
 * c Pi I (an inverse tangent by c Pi, a logarithm by 2 c Pi I, an inverse
 * hyperbolic tangent by c Pi I), so its numeric jump divided by c Pi is a
 * Gaussian integer, read off by rounding with a 1e-6 margin -- and refused
 * when it is not one (a term whose jump is not of that form, x Log[g], a
 * radical crossing its cut).  The corrected value then still has to pass the
 * driver's NIntegrate cross-check.  It runs only where the uncorrected value
 * was refused.  Introduced for a pinned Trager antiderivative (v0.7109), it
 * now serves every method (R4-B04): the pieces end at the branch points of f
 * as well, whose own jumps are exact one-sided values (nl_branch_jump). */

/* F at the machine real xv as a complex double. */
static bool nl_cplx_at(Expr* F, Expr* x, double xv, double* re, double* im) {
    Expr* sub = eval_take(mk_fn1("Quiet", mk_fn2("ReplaceAll", expr_copy(F),
                                 mk_fn2("Rule", expr_copy(x), expr_new_real(xv)))));
    bool ok = sub && nl_complex_double(sub, re, im);
    if (sub) expr_free(sub);
    return ok;
}

/* The discrepancy (F(v) - F(u)) - Simpson[f, u, v] as a complex double. */
static bool nl_cell_disc(Expr* F, Expr* f, Expr* x, double u, double v,
                         double* dre, double* dim) {
    double fur, fui, fmr, fmi, fvr, fvi, Fur, Fui, Fvr, Fvi;
    double m = 0.5 * (u + v), h = v - u;
    if (!nl_cplx_at(f, x, u, &fur, &fui) || !nl_cplx_at(f, x, m, &fmr, &fmi) ||
        !nl_cplx_at(f, x, v, &fvr, &fvi) || !nl_cplx_at(F, x, u, &Fur, &Fui) ||
        !nl_cplx_at(F, x, v, &Fvr, &Fvi)) return false;
    *dre = (Fvr - Fur) - h * (fur + 4.0 * fmr + fvr) / 6.0;
    *dim = (Fvi - Fui) - h * (fui + 4.0 * fmi + fvi) / 6.0;
    return true;
}

/* The exact jump of F across the cell [u, v] (width ~1e-13): the sum over the
 * top-level terms c h of F of c Pi k, k the Gaussian integer the term's numeric
 * jump divided by c Pi rounds to.  NULL when a term's jump is not of that form
 * or the terms do not account for the whole numeric jump (Jre, Jim). */
/* The additive terms of t times coef (consumed), with x-free factors
 * distributed over sums: 1/3 (a ArcTan[u] + b Log[g]) gives the terms
 * a/3 ArcTan[u] and b/3 Log[g], each of the c h(x) form nl_exact_jump values.
 * Appended (unevaluated Times) to *v. */
static void nl_split_terms(Expr* t, Expr* x, Expr* coef, Expr*** v, size_t* n, size_t* cap) {
    if (head_name_is(t, "Plus")) {
        for (size_t i = 0; i < t->data.function.arg_count; i++)
            nl_split_terms(t->data.function.args[i], x, expr_copy(coef), v, n, cap);
        expr_free(coef);
        return;
    }
    if (head_name_is(t, "Times")) {
        size_t nf = t->data.function.arg_count, ndep = 0;
        Expr* dep = NULL;
        for (size_t k = 0; k < nf; k++)
            if (contains_symbol(t->data.function.args[k], x)) { ndep++; dep = t->data.function.args[k]; }
        if (ndep == 1 && head_name_is(dep, "Plus")) {
            Expr** cf = malloc((nf + 1) * sizeof(Expr*));
            size_t nc = 0;
            cf[nc++] = coef;
            for (size_t k = 0; k < nf; k++)
                if (t->data.function.args[k] != dep) cf[nc++] = expr_copy(t->data.function.args[k]);
            Expr* c2 = expr_new_function(mk_sym("Times"), cf, nc);
            free(cf);
            nl_split_terms(dep, x, c2, v, n, cap);
            return;
        }
    }
    if (*n == *cap) { *cap = *cap ? 2 * *cap : 16; *v = realloc(*v, *cap * sizeof(Expr*)); }
    (*v)[(*n)++] = mk_fn2("Times", coef, expr_copy(t));
}

static Expr* nl_exact_jump(Expr* F, Expr* x, double u, double v, double Jre, double Jim) {
    bool plus = head_name_is(F, "Plus");
    size_t nt = plus ? F->data.function.arg_count : 1;
    Expr** parts = malloc((nt ? nt : 1) * sizeof(Expr*));
    size_t np = 0;
    double sre = 0.0, sim = 0.0;
    bool ok = true;
    for (size_t i = 0; i < nt && ok; i++) {
        Expr* t = plus ? F->data.function.args[i] : F;
        if (!contains_symbol(t, x)) continue;
        double ur, ui, vr, vi;
        if (!nl_cplx_at(t, x, u, &ur, &ui) || !nl_cplx_at(t, x, v, &vr, &vi)) { ok = false; break; }
        double dr = vr - ur, di = vi - ui;
        if (hypot(dr, di) <= 1e-7 * (1.0 + hypot(Jre, Jim))) continue;   /* continuous */
        /* c: the x-free factors of the term */
        Expr* c;
        if (head_name_is(t, "Times")) {
            size_t nf = t->data.function.arg_count;
            Expr** cf = malloc((nf ? nf : 1) * sizeof(Expr*));
            size_t nc = 0;
            for (size_t k = 0; k < nf; k++)
                if (!contains_symbol(t->data.function.args[k], x))
                    cf[nc++] = expr_copy(t->data.function.args[k]);
            c = eval_take(expr_new_function(mk_sym("Times"), cf, nc));
            free(cf);
        } else {
            c = expr_new_integer(1);
        }
        double cr, ci;
        if (!c || !nl_complex_double(c, &cr, &ci) || hypot(cr, ci) == 0.0) {
            if (c) expr_free(c);
            ok = false; break;
        }
        /* k = (dr + I di) / (c Pi) */
        double den = (cr * cr + ci * ci) * M_PI;
        double kr = (dr * cr + di * ci) / den, ki = (di * cr - dr * ci) / den;
        double rr = nearbyint(kr), ri = nearbyint(ki);
        if (fabs(kr - rr) > 1e-6 || fabs(ki - ri) > 1e-6 || (rr == 0.0 && ri == 0.0) ||
            fabs(rr) > 1e6 || fabs(ri) > 1e6) {
            expr_free(c);
            ok = false; break;
        }
        sre += M_PI * (cr * rr - ci * ri);
        sim += M_PI * (cr * ri + ci * rr);
        parts[np++] = mk_fn3("Times", c, mk_sym("Pi"),
                             mk_fn2("Complex", expr_new_integer((int64_t)rr),
                                    expr_new_integer((int64_t)ri)));
    }
    if (ok && (np == 0 || hypot(sre - Jre, sim - Jim) > 1e-6 * (1.0 + hypot(Jre, Jim))))
        ok = false;
    if (!ok) {
        for (size_t i = 0; i < np; i++) expr_free(parts[i]);
        free(parts);
        return NULL;
    }
    Expr* r = eval_take(expr_new_function(mk_sym("Plus"), parts, np));
    free(parts);
    return r;
}

#define NL_JUMP_GRID 192
#define NL_JUMP_MAX 24

/* Find the jumps of F inside (l, r) and add their exact values to *acc
 * (owned).  depth bounds the recursion on a cell's remainder after one jump
 * is taken out of it.  False when a jump cannot be valued exactly or F/f is
 * not numeric on the grid. */
static bool nl_scan_jumps(Expr* F, Expr* f, Expr* x, double l, double r,
                          Expr** acc, int* njumps, int depth) {
    if (!(r > l) || depth > 3) return depth <= 3;
    double span = r - l;
    double* t = malloc((NL_JUMP_GRID + 1) * sizeof(double));
    for (int j = 0; j <= NL_JUMP_GRID; j++) t[j] = l + span * ((double)j / NL_JUMP_GRID);
    /* stay off the breakpoints themselves: their one-sided limits are taken
     * exactly by the driver, and an integrable singularity there is not a jump */
    t[0] = l + span * 1e-9;
    t[NL_JUMP_GRID] = r - span * 1e-9;
    bool ok = true;
    /* F and f at the nodes and f at the cell midpoints, evaluated once: the
     * grid pass costs 3 N + 2 evaluations, the bisection only the flagged cells */
    double* gv = malloc((size_t)(4 * (NL_JUMP_GRID + 1) + 2 * NL_JUMP_GRID) * sizeof(double));
    double *Fr = gv, *Fi = Fr + NL_JUMP_GRID + 1, *fr = Fi + NL_JUMP_GRID + 1,
           *fi = fr + NL_JUMP_GRID + 1, *mr = fi + NL_JUMP_GRID + 1, *mi = mr + NL_JUMP_GRID;
    /* a node where F or f has no value (a node landing on the pole of an
     * ArcTan's argument, which is where a jump sits: x = 0 for
     * ArcTan[1/Sqrt[3] - 2/(Sqrt[3] x^(2/3))]) is moved a little inside its
     * cell; the nodes stay increasing */
    for (int j = 0; j <= NL_JUMP_GRID && ok; j++) {
        bool got = false;
        for (int k = 0; k < 4 && !got; k++) {
            if (k > 0) t[j] += span * 1e-7 * k / NL_JUMP_GRID;
            got = nl_cplx_at(F, x, t[j], &Fr[j], &Fi[j]) && nl_cplx_at(f, x, t[j], &fr[j], &fi[j]);
        }
        ok = got;
    }
    for (int j = 0; j < NL_JUMP_GRID && ok; j++) {
        bool got = false;
        for (int k = 0; k < 4 && !got; k++)
            got = nl_cplx_at(f, x, t[j] + (t[j + 1] - t[j]) * (0.5 + 1e-6 * k), &mr[j], &mi[j]);
        ok = got;
    }
    for (int j = 0; j < NL_JUMP_GRID && ok; j++) {
        double h = t[j + 1] - t[j];
        double dre = (Fr[j + 1] - Fr[j]) - h * (fr[j] + 4.0 * mr[j] + fr[j + 1]) / 6.0;
        double dim = (Fi[j + 1] - Fi[j]) - h * (fi[j] + 4.0 * mi[j] + fi[j + 1]) / 6.0;
        if (hypot(dre, dim) <= 1e-4) continue;
        /* bisect towards the larger discrepancy */
        double u = t[j], v = t[j + 1];
        for (int it = 0; it < 200 && v - u > 1e-13 * (1.0 + fabs(u)); it++) {
            double m = 0.5 * (u + v), d1r, d1i, d2r, d2i;
            bool got = false;
            /* the midpoint moved off a point where F or f has no value */
            for (int k = 0; k < 4 && !got; k++) {
                m = u + (v - u) * (0.5 - 0.01 * k);
                got = nl_cell_disc(F, f, x, u, m, &d1r, &d1i) &&
                      nl_cell_disc(F, f, x, m, v, &d2r, &d2i);
            }
            if (!got) { ok = false; break; }
            if (hypot(d1r, d1i) >= hypot(d2r, d2i)) v = m; else u = m;
        }
        if (!ok) break;
        double Fur, Fui, Fvr, Fvi;
        if (!nl_cplx_at(F, x, u, &Fur, &Fui) || !nl_cplx_at(F, x, v, &Fvr, &Fvi)) { ok = false; break; }
        double Jre = Fvr - Fur, Jim = Fvi - Fui;
        if (hypot(Jre, Jim) <= 1e-4) {
            /* the discrepancy vanished as the cell shrank: a steep but
             * continuous F (or an integrable endpoint singularity) */
            continue;
        }
        if (++*njumps > NL_JUMP_MAX) { ok = false; break; }
        Expr* jv = nl_exact_jump(F, x, u, v, Jre, Jim);
        if (!jv) { ok = false; break; }
        *acc = eval_take(mk_fn2("Plus", *acc, jv));
        /* a second jump in the same cell: the rest of the cell again */
        if (hypot(dre - Jre, dim - Jim) > 1e-4 * (1.0 + hypot(Jre, Jim))) {
            if (!nl_scan_jumps(F, f, x, t[j], u, acc, njumps, depth + 1) ||
                !nl_scan_jumps(F, f, x, v, t[j + 1], acc, njumps, depth + 1)) { ok = false; break; }
        }
    }
    free(gv);
    free(t);
    return ok;
}

static Expr* nl_branch_jump(Expr* F, Expr* x, Expr* p);

/* total - (the exact jumps of F inside the pieces between consecutive
 * breakpoints bpv[0..nbp-1], a sorted list of finite reals) - (the jumps
 * F(p+) - F(p-) at the branch points bjp[0..nbj-1] of f that are not
 * breakpoints of the telescoping, nl_branch_jump).  NULL when a jump cannot
 * be valued exactly or none is found (nothing to correct). */
static Expr* nl_jump_corrected(Expr* F, Expr* f, Expr* x, const double* bpv,
                               size_t nbp, Expr* const* bjp, size_t nbj, Expr* total) {
    Expr* acc = expr_new_integer(0);
    int njumps = 0;
    bool ok = true;
    arith_warnings_mute_push();
    unsigned long fired = mth_msg_fired_count();
    /* A RootSum[p, c(#) Log[u(#, x)] &] term jumps root by root: written out
     * as Sum c(r_k) Log[u(r_k, x)] over the Root objects r_k = Root[p, k],
     * each term is again c Log with c free of x, and its jump c Pi k is exact
     * in the Root object.  (The pattern variables live in a private context,
     * so a user symbol of the same name is never captured.) */
    Expr* Fx = NULL;
    if (contains_head(F, "RootSum")) {
        Expr* rule = parse_expression(
            "RootSum[Integrate`NLPrivate`p_, Integrate`NLPrivate`g_] :> "
            "Sum[Integrate`NLPrivate`g[Root[Integrate`NLPrivate`p, Integrate`NLPrivate`k]], "
            "{Integrate`NLPrivate`k, Exponent[Integrate`NLPrivate`p[Integrate`NLPrivate`z], "
            "Integrate`NLPrivate`z]}]");
        if (rule) Fx = eval_take(mk_fn2("ReplaceAll", expr_copy(F), rule));
    } else {
        Fx = expr_copy(F);
    }
    if (!Fx || contains_head(Fx, "RootSum")) ok = false;
    if (ok) {
        /* x-free factors distributed over the sums they multiply */
        Expr** tv = NULL;
        size_t nt = 0, cap = 0;
        nl_split_terms(Fx, x, expr_new_integer(1), &tv, &nt, &cap);
        expr_free(Fx);
        Fx = eval_take(expr_new_function(mk_sym("Plus"), tv, nt));
        free(tv);
        if (!Fx) ok = false;
    }
    for (size_t i = 0; i + 1 < nbp && ok; i++)
        ok = nl_scan_jumps(Fx, f, x, bpv[i], bpv[i + 1], &acc, &njumps, 0);
    if (Fx) expr_free(Fx);
    mth_msg_fired_restore(fired);
    arith_warnings_mute_pop();
    /* the jumps at the branch points, exact one-sided values; the scan's
     * pieces end there, so it never sees them */
    for (size_t i = 0; i < nbj && ok; i++) {
        Expr* j = nl_branch_jump(F, x, bjp[i]);
        if (!j) { ok = false; break; }
        if (!(j->type == EXPR_INTEGER && j->data.integer == 0)) njumps++;
        acc = eval_take(mk_fn2("Plus", acc, j));
        if (!acc) { ok = false; acc = expr_new_integer(0); }
    }
    if (!ok || njumps == 0) { expr_free(acc); return NULL; }
    return eval_take(mk_fn2("Plus", expr_copy(total), mk_fn2("Times", expr_new_integer(-1), acc)));
}

/* -------------------------------------------------------------------------
 * One-sided values of F at a branch point of f (R4-B04).
 * -------------------------------------------------------------------------
 * A branch point p of the integrand (a real zero or pole of a radicand) is
 * where the principal branches of f's radicals change: Sqrt[x] Sqrt[x - 1] is
 * real on (-3, 0), imaginary on (0, 1) and real again on (1, 3).  The
 * antiderivative is an antiderivative on each side, but its terms can jump at
 * p, so the integral is the sum over the pieces of F(p_{i+1}-) - F(p_i+), and
 * at an interior p the difference F(p+) - F(p-) has to be taken out of
 * F(b) - F(a).  The Limit engine closes these one-sided limits slowly or not
 * at all (ArcTan[(1 + Sqrt[2] + x)/(Sqrt[2 + 2 Sqrt[2]] Sqrt[x - 1] Sqrt[x])]
 * at x -> 1- took 45 s, 1/Sqrt[x - 1] at x -> 1- stays unevaluated), so they
 * are computed here directly, node by node:
 *
 *   - arithmetic (Plus, Times, integer powers) is continuous: the side value
 *     of the node is the node of the side values, an infinite operand making
 *     the node infinite (and inf - inf, 0 inf a refusal);
 *   - a fractional power u^r is continuous unless u tends to a point U of the
 *     negative real axis, its cut.  There the side value is U^r when u comes
 *     from Im u >= 0 (the principal branch owns the upper edge) and
 *     (-U)^r (-1)^(-r) from Im u < 0; the side is read off u at the probe
 *     point p + s 10^-120, evaluated to 250 digits.  u -> 0 gives 0 (r > 0) or
 *     an infinity (r < 0);
 *   - Log, ArcTan, ArcCot, ArcTanh, ArcCoth and the two-argument ArcTan jump
 *     only across their cuts, by a fixed quantum (2 Pi I, Pi, Pi, I Pi, I Pi,
 *     2 Pi), and tend to a fixed value at infinity (ArcTan to +-Pi/2, ArcTanh
 *     to +-I Pi/2, ArcCot and ArcCoth to 0).  The side value is one of these
 *     finitely many exact candidates, h(U) + k quantum (k = 0, +-1), or the
 *     values at infinity -- the one that the node, evaluated at the probe
 *     point, matches to 1e-12.  The candidates are pairwise at least 1 apart,
 *     and the node's distance from its limit at the probe point is of order
 *     10^-120/n for a ramification n, so the match is a decision, not a fit;
 *     no candidate matching is a refusal.
 *   - any other x-dependent head is a refusal.
 *
 * The value of the whole F is then compared once more with F at the probe
 * point.  NULL (refusal) leaves the driver's own path, or its decline, in
 * place. */

typedef enum { NL_SV_FAIL, NL_SV_FINITE, NL_SV_INF } NLSVKind;
typedef struct { NLSVKind k; Expr* v; } NLSV;   /* v owned, FINITE only */

#define NL_SV_DIGITS 250

static NLSV nl_sv_fail(void) { NLSV r = { NL_SV_FAIL, NULL }; return r; }
static NLSV nl_sv_inf(void)  { NLSV r = { NL_SV_INF, NULL }; return r; }
static NLSV nl_sv_val(Expr* v) {
    NLSV r = { NL_SV_FINITE, v };
    if (!v || nl_contains_singular(v) || contains_head(v, "DirectedInfinity")) {
        if (v) {
            bool inf = nl_is_infinite(v) || head_name_is(v, "DirectedInfinity");
            expr_free(v);
            r.v = NULL;
            r.k = inf ? NL_SV_INF : NL_SV_FAIL;
        } else {
            r.k = NL_SV_FAIL;
        }
    }
    return r;
}

/* e (x-free) as a complex double at NL_SV_DIGITS digits. */
static bool nl_sv_num(Expr* e, double* re, double* im) {
    Expr* nv = eval_take(mk_fn1("Quiet", mk_fn2("N", expr_copy(e),
                                                expr_new_integer(NL_SV_DIGITS))));
    if (!nv) return false;
    Expr *pr = NULL, *pi = NULL;
    bool ok;
    if (is_complex(nv, &pr, &pi)) {
        ok = nl_real_double(pr, re) && nl_real_double(pi, im);
    } else {
        ok = nl_real_double(nv, re);
        *im = 0.0;
    }
    expr_free(nv);
    return ok && isfinite(*re) && isfinite(*im);
}

/* node at the probe point q, as a complex double. */
static bool nl_sv_at(Expr* node, Expr* x, Expr* q, double* re, double* im) {
    Expr* sub = eval_take(mk_fn1("Quiet", mk_fn2("ReplaceAll", expr_copy(node),
                                 mk_fn2("Rule", expr_copy(x), expr_copy(q)))));
    if (!sub) return false;
    bool ok = !nl_contains_singular(sub) && nl_sv_num(sub, re, im);
    expr_free(sub);
    return ok;
}

/* |c - node(q)| <= 1e-12 (1 + |c|), for the exact candidate c. */
static bool nl_sv_matches(Expr* c, double nre, double nim) {
    double cr, ci;
    if (!nl_sv_num(c, &cr, &ci)) return false;
    return hypot(cr - nre, ci - nim) <= 1e-12 * (1.0 + hypot(cr, ci));
}

static bool nl_sv_is_zero(Expr* v) {
    double re, im;
    return nl_sv_num(v, &re, &im) && hypot(re, im) <= 1e-200;
}

/* The exact candidate (of `cands`, consumed) the node matches at q. */
static NLSV nl_sv_pick(Expr** cands, size_t nc, Expr* node, Expr* x, Expr* q) {
    double nre, nim;
    bool have = nl_sv_at(node, x, q, &nre, &nim);
    Expr* hit = NULL;
    for (size_t i = 0; i < nc; i++) {
        if (have && !hit && cands[i] && nl_sv_matches(cands[i], nre, nim)) {
            hit = cands[i];
            continue;
        }
        if (cands[i]) expr_free(cands[i]);
    }
    return hit ? nl_sv_val(hit) : nl_sv_fail();
}

static NLSV nl_sv(Expr* e, Expr* x, Expr* p, Expr* q, int depth);

/* The jumps across the cut of the cut head e, at the point w0 of the cut its
 * argument lands on, that have a closed form (each owned, unevaluated; up to
 * three, NULL when absent).  Only their size matters: the side is found by
 * matching.  For an argument w0 = -t on the negative axis (t > 0):
 *   Log, Ei, Ci, Chi, Gamma[0, .]:  2 Pi I;   Arg: 2 Pi;
 *   ExpIntegralE[n, .]:  2 Pi I t^(n-1)/Gamma[n];
 *   Gamma[a, .] = Gamma[a] - (z^a/a) 1F1(a; a+1; -z):  2 I Sin[Pi a] t^a 1F1(a; a+1; t)/a;
 *   BesselJ, BesselI (order v, z^v times an even function):  2 I Sin[Pi v] J_v(t);
 *   BesselY:  -2 I Sin[Pi v] Y_v(t) + 4 I Cos[Pi v] J_v(t)  (DLMF 10.11.2);
 *   BesselK:  -2 I Sin[Pi v] K_v(t) - 2 Pi I I_v(t)         (DLMF 10.34.2);
 *   LogIntegral = Ei[Log w]: 2 Pi I on (0, 1), 2 I ArcTan[Log t, Pi] for w0 < 0.
 * On (1, oo):  PolyLog[n, .]:  2 Pi I Log[w0]^(n-1)/Gamma[n];
 *   2F1(a, b; c; .):  2 Pi I Gamma[c]/(Gamma[a] Gamma[b]) (w0 - 1)^(c-a-b)
 *                     2F1~(c-a, c-b; c-a-b+1; 1 - w0)                (DLMF 15.2.3).
 * The inverse functions, from their logarithmic forms:  ArcSin, ArcCos:
 * 2 I ArcCosh[|w0|];  ArcSec, ArcCsc: 2 I ArcCosh[|1/w0|];  ArcCosh: 2 Pi I
 * on (-oo, -1), 2 I ArcCos[w0] on (-1, 1);  ArcSech: the same at 1/w0;
 * ArcSinh: 2 ArcCosh[|w0|];  ArcCsch: 2 ArcCosh[|1/w0|]. */
static void nl_cut_jumps(const Expr* e, Expr* w0, Expr** D) {
    Expr* const* args = e->data.function.args;
    Expr* twoPiI = mk_fn3("Times", expr_new_integer(2), mk_sym("I"), mk_sym("Pi"));
    Expr* t = mk_fn2("Times", expr_new_integer(-1), expr_copy(w0));
    Expr* inv = mk_fn2("Power", expr_copy(w0), expr_new_integer(-1));
#define NL_TWOI(z) mk_fn3("Times", expr_new_integer(2), mk_sym("I"), (z))
    if (head_name_is((Expr*)e, "ExpIntegralEi") || head_name_is((Expr*)e, "CosIntegral") ||
        head_name_is((Expr*)e, "CoshIntegral")) {
        D[0] = expr_copy(twoPiI);
    } else if (head_name_is((Expr*)e, "LogIntegral")) {
        D[0] = expr_copy(twoPiI);
        D[1] = NL_TWOI(mk_fn2("ArcTan", mk_fn1("Log", expr_copy(t)), mk_sym("Pi")));
    } else if (head_name_is((Expr*)e, "Arg")) {
        D[0] = mk_fn2("Times", expr_new_integer(2), mk_sym("Pi"));
    } else if (head_name_is((Expr*)e, "ExpIntegralE")) {
        D[0] = mk_fn3("Times", expr_copy(twoPiI),
                      mk_fn2("Power", expr_copy(t), mk_fn2("Plus", expr_copy(args[0]),
                                                           expr_new_integer(-1))),
                      mk_fn2("Power", mk_fn1("Gamma", expr_copy(args[0])), expr_new_integer(-1)));
    } else if (head_name_is((Expr*)e, "Gamma") && e->data.function.arg_count >= 2) {
        Expr* a = args[0];
        if (a->type == EXPR_INTEGER && a->data.integer == 0)
            D[0] = expr_copy(twoPiI);
        else
            D[0] = mk_fn3("Times", NL_TWOI(mk_fn1("Sin", mk_fn2("Times", mk_sym("Pi"), expr_copy(a)))),
                          mk_fn2("Power", expr_copy(t), expr_copy(a)),
                          mk_fn2("Times", mk_fn3("Hypergeometric1F1", expr_copy(a),
                                                 mk_fn2("Plus", expr_copy(a), expr_new_integer(1)),
                                                 expr_copy(t)),
                                 mk_fn2("Power", expr_copy(a), expr_new_integer(-1))));
    } else if (head_name_is((Expr*)e, "BesselJ") || head_name_is((Expr*)e, "BesselI")) {
        D[0] = NL_TWOI(mk_fn2("Times", mk_fn1("Sin", mk_fn2("Times", mk_sym("Pi"), expr_copy(args[0]))),
                              mk_fn2(head_name_is((Expr*)e, "BesselJ") ? "BesselJ" : "BesselI",
                                     expr_copy(args[0]), expr_copy(t))));
    } else if (head_name_is((Expr*)e, "BesselY")) {
        Expr* v = args[0];
        D[0] = mk_fn2("Plus",
            mk_fn3("Times", expr_new_integer(-2), mk_sym("I"),
                   mk_fn2("Times", mk_fn1("Sin", mk_fn2("Times", mk_sym("Pi"), expr_copy(v))),
                          mk_fn2("BesselY", expr_copy(v), expr_copy(t)))),
            mk_fn3("Times", expr_new_integer(4), mk_sym("I"),
                   mk_fn2("Times", mk_fn1("Cos", mk_fn2("Times", mk_sym("Pi"), expr_copy(v))),
                          mk_fn2("BesselJ", expr_copy(v), expr_copy(t)))));
    } else if (head_name_is((Expr*)e, "BesselK")) {
        Expr* v = args[0];
        D[0] = mk_fn2("Plus",
            mk_fn3("Times", expr_new_integer(-2), mk_sym("I"),
                   mk_fn2("Times", mk_fn1("Sin", mk_fn2("Times", mk_sym("Pi"), expr_copy(v))),
                          mk_fn2("BesselK", expr_copy(v), expr_copy(t)))),
            mk_fn3("Times", expr_copy(twoPiI), expr_new_integer(-1),
                   mk_fn2("BesselI", expr_copy(v), expr_copy(t))));
    } else if (head_name_is((Expr*)e, "PolyLog") && e->data.function.arg_count == 2) {
        D[0] = mk_fn3("Times", expr_copy(twoPiI),
                      mk_fn2("Power", mk_fn1("Log", expr_copy(w0)),
                             mk_fn2("Plus", expr_copy(args[0]), expr_new_integer(-1))),
                      mk_fn2("Power", mk_fn1("Gamma", expr_copy(args[0])), expr_new_integer(-1)));
    } else if ((head_name_is((Expr*)e, "Hypergeometric2F1") ||
                head_name_is((Expr*)e, "Hypergeometric2F1Regularized")) &&
               e->data.function.arg_count == 4) {
        Expr *A = args[0], *B = args[1], *C = args[2];
        Expr* cab = mk_fn3("Plus", expr_copy(C), mk_fn2("Times", expr_new_integer(-1), expr_copy(A)),
                           mk_fn2("Times", expr_new_integer(-1), expr_copy(B)));
        Expr* pref = head_name_is((Expr*)e, "Hypergeometric2F1")
                   ? mk_fn1("Gamma", expr_copy(C)) : expr_new_integer(1);
        D[0] = mk_fn3("Times", expr_copy(twoPiI),
            mk_fn3("Times", pref,
                   mk_fn2("Power", mk_fn2("Times", mk_fn1("Gamma", expr_copy(A)), mk_fn1("Gamma", expr_copy(B))),
                          expr_new_integer(-1)),
                   mk_fn2("Power", mk_fn2("Plus", expr_copy(w0), expr_new_integer(-1)), expr_copy(cab))),
            mk_fn4("Hypergeometric2F1Regularized",
                   mk_fn2("Plus", expr_copy(C), mk_fn2("Times", expr_new_integer(-1), expr_copy(A))),
                   mk_fn2("Plus", expr_copy(C), mk_fn2("Times", expr_new_integer(-1), expr_copy(B))),
                   mk_fn2("Plus", expr_copy(cab), expr_new_integer(1)),
                   mk_fn2("Plus", expr_new_integer(1), mk_fn2("Times", expr_new_integer(-1), expr_copy(w0)))));
        expr_free(cab);
    } else if (head_name_is((Expr*)e, "ArcSin") || head_name_is((Expr*)e, "ArcCos")) {
        D[0] = NL_TWOI(mk_fn1("ArcCosh", mk_fn1("Abs", expr_copy(w0))));
    } else if (head_name_is((Expr*)e, "ArcSec") || head_name_is((Expr*)e, "ArcCsc")) {
        D[0] = NL_TWOI(mk_fn1("ArcCosh", mk_fn1("Abs", expr_copy(inv))));
    } else if (head_name_is((Expr*)e, "ArcCosh")) {
        D[0] = expr_copy(twoPiI);
        D[1] = NL_TWOI(mk_fn1("ArcCos", expr_copy(w0)));
    } else if (head_name_is((Expr*)e, "ArcSech")) {
        D[0] = expr_copy(twoPiI);
        D[1] = NL_TWOI(mk_fn1("ArcCos", expr_copy(inv)));
    } else if (head_name_is((Expr*)e, "ArcSinh")) {
        D[0] = mk_fn2("Times", expr_new_integer(2), mk_fn1("ArcCosh", mk_fn1("Abs", expr_copy(w0))));
    } else if (head_name_is((Expr*)e, "ArcCsch")) {
        D[0] = mk_fn2("Times", expr_new_integer(2), mk_fn1("ArcCosh", mk_fn1("Abs", expr_copy(inv))));
    }
#undef NL_TWOI
    expr_free(twoPiI);
    expr_free(t);
    expr_free(inv);
}

/* The side value of a node with any other head: the side values of its
 * arguments (all finite), then the head at them, c0.  A cut-free head
 * (NL_CUT_FREE) is continuous there, or infinite at a pole; the whole F is
 * checked once more by nl_side_value.  A special-function cut head (NL_CUTS)
 * whose argument lands on its cut takes the principal value c0 on one side
 * and the value across the cut on the other: the candidates are c0, its
 * Schwarz reflection Conjugate[c0] (the other side of a function real on the
 * real axis off its cut), and c0 +- D, c0 +- D/2 for the heads whose jump D
 * has a closed form (D/2 for a principal value that is the average of the
 * two sides, as ExpIntegralEi on the negative axis).  The one the node takes
 * at the probe point q matches; none matching is a refusal. */
static NLSV nl_sv_general(Expr* e, Expr* x, Expr* p, Expr* q, int depth) {
    if (e->data.function.head->type != EXPR_SYMBOL) return nl_sv_fail();
    bool cut = nl_is_ext_cut_node(e) || head_name_is(e, "Arg");
    if (!cut && !nl_head_named(e, NL_CUT_FREE, sizeof NL_CUT_FREE / sizeof *NL_CUT_FREE))
        return nl_sv_fail();
    size_t n = e->data.function.arg_count;
    Expr** v = malloc((n ? n : 1) * sizeof(Expr*));
    for (size_t i = 0; i < n; i++) {
        NLSV c = nl_sv(e->data.function.args[i], x, p, q, depth + 1);
        if (c.k != NL_SV_FINITE) {
            for (size_t j = 0; j < i; j++) expr_free(v[j]);
            free(v);
            return nl_sv_fail();
        }
        v[i] = c.v;
    }
    /* the cut argument's side value, before v is consumed */
    Expr* w0 = NULL;
    if (cut) {
        for (size_t k = 0; k < NL_NCUTS && !w0; k++)
            if (nl_cut_entry_active(e, &NL_CUTS[k])) w0 = expr_copy(v[NL_CUTS[k].argi]);
        if (!w0) w0 = expr_copy(v[0]);                         /* Arg */
    }
    Expr* c0 = eval_take(expr_new_function(expr_copy(e->data.function.head), v, n));
    free(v);
    if (!c0) { if (w0) expr_free(w0); return nl_sv_fail(); }
    if (nl_contains_singular(c0) || contains_head(c0, "DirectedInfinity")) {
        bool inf = !is_indeterminate_sym(c0);
        expr_free(c0);
        if (w0) expr_free(w0);
        return inf ? nl_sv_inf() : nl_sv_fail();
    }
    if (!cut) return nl_sv_val(c0);
    /* the jumps D with a closed form; the candidates c0 +- D, c0 +- D/2,
     * then the reflection Conjugate[c0] last (its form is the least clean) */
    Expr* D[3] = { NULL, NULL, NULL };
    nl_cut_jumps(e, w0, D);
    Expr* cands[16];
    size_t nc = 0;
    cands[nc++] = c0;
    for (int j = 0; j < 3; j++) {
        if (!D[j]) continue;
        Expr* d = eval_take(D[j]);
        if (!d) continue;
        cands[nc++] = eval_take(mk_fn2("Plus", expr_copy(c0), expr_copy(d)));
        cands[nc++] = eval_take(mk_fn2("Plus", expr_copy(c0),
                                       mk_fn2("Times", expr_new_integer(-1), expr_copy(d))));
        cands[nc++] = eval_take(mk_fn2("Plus", expr_copy(c0),
                                       mk_fn2("Times", make_rational(1, 2), expr_copy(d))));
        cands[nc++] = eval_take(mk_fn2("Plus", expr_copy(c0),
                                       mk_fn2("Times", make_rational(-1, 2), d)));
    }
    cands[nc++] = eval_take(mk_fn1("Conjugate", mk_fn1("ComplexExpand", expr_copy(c0))));
    if (w0) expr_free(w0);
    return nl_sv_pick(cands, nc, e, x, q);
}

static NLSV nl_sv(Expr* e, Expr* x, Expr* p, Expr* q, int depth) {
    if (!contains_symbol(e, x)) return nl_sv_val(expr_copy(e));
    if (expr_eq(e, x)) return nl_sv_val(expr_copy(p));
    if (e->type != EXPR_FUNCTION || depth > 60) return nl_sv_fail();
    size_t n = e->data.function.arg_count;
    Expr** args = e->data.function.args;

    if (head_name_is(e, "Plus") || head_name_is(e, "Times")) {
        bool plus = head_name_is(e, "Plus");
        Expr** v = malloc((n ? n : 1) * sizeof(Expr*));
        size_t nv = 0, ninf = 0;
        bool fail = false, zero = false;
        for (size_t i = 0; i < n && !fail; i++) {
            NLSV c = nl_sv(args[i], x, p, q, depth + 1);
            if (c.k == NL_SV_FAIL) fail = true;
            else if (c.k == NL_SV_INF) ninf++;
            else {
                if (!plus && nl_sv_is_zero(c.v)) zero = true;
                v[nv++] = c.v;
            }
        }
        if (fail || (plus && ninf > 1) || (!plus && ninf > 0 && zero)) {
            for (size_t i = 0; i < nv; i++) expr_free(v[i]);
            free(v);
            return nl_sv_fail();
        }
        if (ninf > 0) {
            for (size_t i = 0; i < nv; i++) expr_free(v[i]);
            free(v);
            return nl_sv_inf();
        }
        Expr* r = eval_take(expr_new_function(mk_sym(plus ? "Plus" : "Times"), v, nv));
        free(v);
        return nl_sv_val(r);
    }

    if (head_name_is(e, "Power") && n == 2) {
        Expr* u = args[0];
        Expr* r = args[1];
        if (contains_symbol(r, x)) {
            /* E^u: continuous wherever u is finite */
            if (u->type != EXPR_SYMBOL || u->data.symbol.name != SYM_E) return nl_sv_fail();
            NLSV c = nl_sv(r, x, p, q, depth + 1);
            if (c.k != NL_SV_FINITE) { if (c.v) expr_free(c.v); return nl_sv_fail(); }
            return nl_sv_val(eval_take(mk_fn2("Power", mk_sym("E"), c.v)));
        }
        double rv;
        if (!nl_real_double(r, &rv) || r->type == EXPR_REAL) return nl_sv_fail();
        NLSV c = nl_sv(u, x, p, q, depth + 1);
        if (c.k == NL_SV_FAIL) return c;
        if (c.k == NL_SV_INF)
            return rv > 0 ? nl_sv_inf() : nl_sv_val(expr_new_integer(0));
        if (nl_sv_is_zero(c.v)) {
            expr_free(c.v);
            return rv > 0 ? nl_sv_val(expr_new_integer(0)) : nl_sv_inf();
        }
        if (r->type == EXPR_INTEGER)
            return nl_sv_val(eval_take(mk_fn2("Power", c.v, expr_copy(r))));
        /* a fractional power: the side of the cut u approaches from */
        double ure, uim;
        if (!nl_sv_num(c.v, &ure, &uim)) { expr_free(c.v); return nl_sv_fail(); }
        bool on_cut = ure < 0.0 && fabs(uim) <= 1e-200 * (1.0 + fabs(ure));
        if (on_cut) {
            double qre, qim;
            if (!nl_sv_at(u, x, q, &qre, &qim)) { expr_free(c.v); return nl_sv_fail(); }
            if (qim < 0.0 && fabs(qim) > 1e-200 * (1.0 + fabs(qre)))
                /* from below the cut: (-U)^r (-1)^(-r) */
                return nl_sv_val(eval_take(mk_fn2("Times",
                    mk_fn2("Power", mk_fn2("Times", expr_new_integer(-1), c.v), expr_copy(r)),
                    mk_fn2("Power", expr_new_integer(-1),
                           mk_fn2("Times", expr_new_integer(-1), expr_copy(r))))));
        }
        return nl_sv_val(eval_take(mk_fn2("Power", c.v, expr_copy(r))));
    }

    if (head_name_is(e, "ArcTan") && n == 2) {
        NLSV cu = nl_sv(args[0], x, p, q, depth + 1);
        if (cu.k != NL_SV_FINITE) { if (cu.v) expr_free(cu.v); return nl_sv_fail(); }
        NLSV cv = nl_sv(args[1], x, p, q, depth + 1);
        if (cv.k != NL_SV_FINITE) { expr_free(cu.v); if (cv.v) expr_free(cv.v); return nl_sv_fail(); }
        if (nl_sv_is_zero(cu.v) && nl_sv_is_zero(cv.v)) {
            expr_free(cu.v); expr_free(cv.v);
            return nl_sv_fail();
        }
        Expr* c0 = eval_take(mk_fn2("ArcTan", cu.v, cv.v));
        if (!c0) return nl_sv_fail();
        Expr* cands[3];
        cands[0] = c0;
        cands[1] = eval_take(mk_fn2("Plus", expr_copy(c0), mk_fn2("Times", expr_new_integer(2), mk_sym("Pi"))));
        cands[2] = eval_take(mk_fn2("Plus", expr_copy(c0), mk_fn2("Times", expr_new_integer(-2), mk_sym("Pi"))));
        return nl_sv_pick(cands, 3, e, x, q);
    }

    if (head_name_is(e, "Surd") && n == 2 && !contains_symbol(args[1], x)) {
        /* the real n-th root is continuous wherever its radicand is finite */
        NLSV c = nl_sv(args[0], x, p, q, depth + 1);
        if (c.k != NL_SV_FINITE) return c;
        return nl_sv_val(eval_take(mk_fn2("Surd", c.v, expr_copy(args[1]))));
    }

    int h1 = -1;
    if (n == 1) {
        const char* hs1[] = { "Log", "ArcTan", "ArcCot", "ArcTanh", "ArcCoth" };
        for (int i = 0; i < 5; i++) if (head_name_is(e, hs1[i])) h1 = i;
    }
    if (h1 < 0) return nl_sv_general(e, x, p, q, depth);
    {
        /* the quantum of the jump across the cut, and the values at infinity */
        const char* hs[] = { "Log", "ArcTan", "ArcCot", "ArcTanh", "ArcCoth" };
        int h = h1;
        NLSV c = nl_sv(args[0], x, p, q, depth + 1);
        if (c.k == NL_SV_FAIL) return c;
        Expr* cands[3];
        size_t nc = 0;
        if (c.k == NL_SV_INF) {
            switch (h) {
            case 0: return nl_sv_inf();                       /* Log */
            case 1:                                           /* ArcTan: +-Pi/2 */
                cands[nc++] = eval_take(mk_fn2("Times", make_rational(1, 2), mk_sym("Pi")));
                cands[nc++] = eval_take(mk_fn2("Times", make_rational(-1, 2), mk_sym("Pi")));
                break;
            case 3:                                           /* ArcTanh: +-I Pi/2 */
                cands[nc++] = eval_take(mk_fn3("Times", make_rational(1, 2), mk_sym("I"), mk_sym("Pi")));
                cands[nc++] = eval_take(mk_fn3("Times", make_rational(-1, 2), mk_sym("I"), mk_sym("Pi")));
                break;
            default:                                          /* ArcCot, ArcCoth: 0 */
                cands[nc++] = expr_new_integer(0);
                break;
            }
            return nl_sv_pick(cands, nc, e, x, q);
        }
        Expr* c0 = eval_take(mk_fn1(hs[h], c.v));
        if (!c0) return nl_sv_fail();
        if (nl_contains_singular(c0) || contains_head(c0, "DirectedInfinity")) {
            /* the argument tends to a logarithmic branch point of h */
            bool inf = !is_indeterminate_sym(c0);
            expr_free(c0);
            return inf ? nl_sv_inf() : nl_sv_fail();
        }
        Expr* quantum = (h == 0) ? mk_fn3("Times", expr_new_integer(2), mk_sym("I"), mk_sym("Pi"))
                      : (h <= 2) ? mk_sym("Pi")
                                 : mk_fn2("Times", mk_sym("I"), mk_sym("Pi"));
        cands[nc++] = c0;
        cands[nc++] = eval_take(mk_fn2("Plus", expr_copy(c0), expr_copy(quantum)));
        cands[nc++] = eval_take(mk_fn2("Plus", expr_copy(c0),
                                       mk_fn2("Times", expr_new_integer(-1), expr_copy(quantum))));
        expr_free(quantum);
        return nl_sv_pick(cands, nc, e, x, q);
    }
    return nl_sv_fail();
}

/* The one-sided value F(p+) (side = +1) or F(p-) (side = -1) at the finite
 * real point p, exact; NULL when it cannot be decided this way. */
static Expr* nl_side_value(Expr* F, Expr* x, Expr* p, int side) {
    /* the probe point p + side 10^-120, as a 300-digit number: substituted,
     * it evaluates F numerically (an exact rational there would send 240-digit
     * radicands through the exact radical canonicaliser) */
    Expr* q = eval_take(mk_fn2("N", mk_fn2("Plus", expr_copy(p),
                  mk_fn2("Times", expr_new_integer(side),
                         mk_fn2("Power", expr_new_integer(10), expr_new_integer(-120)))),
                  expr_new_integer(300)));
    if (!q) return NULL;
    arith_warnings_mute_push();
    unsigned long fired = mth_msg_fired_count();
    NLSV r = nl_sv(F, x, p, q, 0);
    Expr* out = NULL;
    if (r.k == NL_SV_FINITE) {
        double nre, nim;
        if (nl_sv_at(F, x, q, &nre, &nim) && nl_sv_matches(r.v, nre, nim)) out = r.v;
        else expr_free(r.v);
    }
    mth_msg_fired_restore(fired);
    arith_warnings_mute_pop();
    expr_free(q);
    return out;
}

/* ---- one-sided values with symbolic parameters ---------------------------
 *
 * nl_side_value decides the side numerically, so it needs a numeric F.  With
 * a parameter the Limit engine was the only resort, and it reads a cut node
 * whose argument is on its cut only through the argument's numeric sign:
 * Log[a + I x] at x = 0 under a < 0 came back Log[a] from both sides, and the
 * 2 Pi I jump was lost (Integrate[1/(x - I a), {x, -1, 1}] under a < 0; it
 * surfaced once non-real poles stopped blocking the stage, W7).  Here each
 * elementary cut node -- Log[g], g^r (r fractional), ArcTan[u, v] -- is
 * classified at p under the assumptions: off its cut (Im g0 != 0, or g0 > 0;
 * for ArcTan v0 != 0 or u0 > 0), on it (g0 < 0; u0 < 0 with v0 = 0), or
 * undecided.  On it, the side is the sign of Im g (of v) beside p, read off
 * the first nonvanishing derivative there, and the node's value from that
 * side is Log[-g0] + s I Pi, (-g0)^r E^(s I Pi r), s Pi. */
typedef enum { NL_SYM_NA, NL_SYM_OK, NL_SYM_FAIL } NLSymStatus;

/* Sign (+1/-1) of h beside p on `side`, h(p) = 0 assumed: the first nonzero
 * derivative of order k <= 4 gives sign(h^(k)(p)) side^k.  0 if undecided. */
static int nl_sym_side_sign(Expr* h, Expr* x, Expr* p, int side, Expr* as) {
    Expr* dk = expr_copy(h);
    int sg = 0;
    for (int k = 1; k <= 4 && sg == 0; k++) {
        Expr* nd = eval_take(mk_fn2("D", dk, expr_copy(x)));     /* dk consumed */
        dk = nd;
        if (!dk) break;
        Expr* at = eval_take(mk_fn2("ReplaceAll", expr_copy(dk),
                                    mk_fn2("Rule", expr_copy(x), expr_copy(p))));
        if (!at) break;
        int ds = 0;
        if (nl_refine_true(mk_fn2("Greater", expr_copy(at), expr_new_integer(0)), as)) ds = 1;
        else if (nl_refine_true(mk_fn2("Less", expr_copy(at), expr_new_integer(0)), as)) ds = -1;
        else if (!nl_refine_true(mk_fn2("Equal", expr_copy(at), expr_new_integer(0)), as)) {
            expr_free(at);
            break;                                  /* undecided */
        }
        expr_free(at);
        if (ds != 0) sg = ds * ((k % 2 == 1) ? side : 1);
    }
    if (dk) expr_free(dk);
    return sg;
}

/* Where is the (x-free) value g0 against the negative real axis, under as:
 * -1 strictly negative real (on a cut), +1 off it, 0 undecided. */
static int nl_sym_on_negative_axis(Expr* g0, Expr* as) {
    Expr* im = eval_take(mk_fn1("Quiet", mk_fn2("Refine", mk_fn1("Im", expr_copy(g0)),
                                                  as ? expr_copy(as) : mk_sym("True"))));
    bool im_nz = im && !head_name_is(im, "Im") &&
                 nl_refine_true(mk_fn2("Unequal", expr_copy(im), expr_new_integer(0)), as);
    if (im) expr_free(im);
    if (im_nz) return 1;
    if (nl_refine_true(mk_fn2("Greater", expr_copy(g0), expr_new_integer(0)), as)) return 1;
    if (nl_refine_true(mk_fn2("Less", expr_copy(g0), expr_new_integer(0)), as)) return -1;
    return 0;
}

/* Every parameter of e (a symbol other than x) is proved real under as. */
static bool nl_params_real(Expr* e, Expr* x, Expr* as) {
    Expr** ps = NULL; size_t np = 0;
    nl_collect_param_syms(e, &ps, &np);
    bool real = true;
    for (size_t i = 0; i < np; i++) {
        if (real && ps[i]->data.symbol.name != x->data.symbol.name &&
            !nl_refine_true(mk_fn2("Element", expr_copy(ps[i]), mk_sym("Reals")), as))
            real = false;
        expr_free(ps[i]);
    }
    free(ps);
    return real;
}

/* The replacement rules for the on-cut nodes of e at p from `side`, appended. */
static NLSymStatus nl_sym_side_rules(Expr* e, Expr* x, Expr* p, int side, Expr* as,
                                     Expr*** rules, size_t* nr) {
    if (!e || e->type != EXPR_FUNCTION || !contains_symbol(e, x)) return NL_SYM_NA;
    size_t ac = e->data.function.arg_count;
    NLSymStatus st = NL_SYM_NA;
    bool logpow = (head_name_is(e, "Log") && ac == 1) ||
                  (head_name_is(e, "Power") && ac == 2 &&
                   !contains_symbol(e->data.function.args[1], x) &&
                   (head_name_is(e->data.function.args[1], "Rational") ||
                    e->data.function.args[1]->type == EXPR_REAL));
    bool atan2 = head_name_is(e, "ArcTan") && ac == 2;
    if (logpow || atan2) {
        Expr* g = atan2 ? e->data.function.args[1] : e->data.function.args[0];
        if (nl_has_cut_node(g, x) || (atan2 && nl_has_cut_node(e->data.function.args[0], x)))
            return NL_SYM_FAIL;                     /* a cut inside a cut */
        Expr* u0 = eval_take(mk_fn1("Quiet", mk_fn2("ReplaceAll",
                       expr_copy(e->data.function.args[0]), mk_fn2("Rule", expr_copy(x), expr_copy(p)))));
        if (!u0 || nl_contains_singular(u0)) { if (u0) expr_free(u0); return NL_SYM_FAIL; }
        Expr* repl = NULL;
        if (atan2) {
            Expr* v0 = eval_take(mk_fn1("Quiet", mk_fn2("ReplaceAll",
                           expr_copy(g), mk_fn2("Rule", expr_copy(x), expr_copy(p)))));
            bool v_zero = v0 && nl_refine_true(mk_fn2("Equal", expr_copy(v0), expr_new_integer(0)), as);
            bool v_nz = v0 && nl_refine_true(mk_fn2("Unequal", expr_copy(v0), expr_new_integer(0)), as);
            if (v0) expr_free(v0);
            int us = nl_sym_on_negative_axis(u0, as);
            if (v_nz || us > 0) { expr_free(u0); return NL_SYM_NA; }
            if (!v_zero || us == 0) { expr_free(u0); return NL_SYM_FAIL; }
            int sg = nl_sym_side_sign(g, x, p, side, as);
            if (sg == 0) { expr_free(u0); return NL_SYM_FAIL; }
            repl = mk_fn2("Times", expr_new_integer(sg), mk_sym("Pi"));
        } else if (contains_head(g, "Complex")) {
            int gs = nl_sym_on_negative_axis(u0, as);
            if (gs > 0) { expr_free(u0); return NL_SYM_NA; }
            /* the side below is read by ComplexExpand: real parameters only */
            if (gs == 0 || !nl_params_real(g, x, as)) { expr_free(u0); return NL_SYM_FAIL; }
            Expr* im = eval_take(mk_fn1("Quiet", mk_fn2("Refine",
                           mk_fn1("ComplexExpand", mk_fn1("Im", expr_copy(g))),
                           mk_fn2("Element", expr_copy(x), mk_sym("Reals")))));
            int sg = im ? nl_sym_side_sign(im, x, p, side, as) : 0;
            if (im) expr_free(im);
            if (sg == 0) { expr_free(u0); return NL_SYM_FAIL; }
            Expr* mg = mk_fn2("Times", expr_new_integer(-1), expr_copy(u0));
            if (head_name_is(e, "Log"))
                repl = mk_fn2("Plus", mk_fn1("Log", mg),
                              mk_fn3("Times", expr_new_integer(sg), mk_sym("I"), mk_sym("Pi")));
            else
                repl = mk_fn2("Times", mk_fn2("Power", mg, expr_copy(e->data.function.args[1])),
                              mk_fn2("Power", mk_sym("E"),
                                     mk_fn3("Times", mk_fn3("Times", expr_new_integer(sg), mk_sym("I"),
                                                            mk_sym("Pi")),
                                            expr_copy(e->data.function.args[1]), expr_new_integer(1))));
        }
        expr_free(u0);
        if (repl) {
            *rules = realloc(*rules, (*nr + 1) * sizeof(Expr*));
            (*rules)[(*nr)++] = mk_fn2("Rule", expr_copy(e), repl);
            return NL_SYM_OK;
        }
        return NL_SYM_NA;
    }
    for (size_t i = 0; i < ac; i++) {
        NLSymStatus si = nl_sym_side_rules(e->data.function.args[i], x, p, side, as, rules, nr);
        if (si == NL_SYM_FAIL) return NL_SYM_FAIL;
        if (si == NL_SYM_OK) st = NL_SYM_OK;
    }
    return st;
}

/* F(p+) (side = +1) or F(p-) at a finite p with symbolic parameters: *out
 * owned on NL_SYM_OK; NL_SYM_NA when no elementary cut node of F is on its
 * cut at p (substitution and the Limit engine are then sound for them). */
static NLSymStatus nl_sym_side_value(Expr* F, Expr* x, Expr* p, int side, Expr* as, Expr** out) {
    *out = NULL;
    Expr** rules = NULL;
    size_t nr = 0;
    NLSymStatus st = nl_sym_side_rules(F, x, p, side, as, &rules, &nr);
    if (st != NL_SYM_OK) {
        for (size_t i = 0; i < nr; i++) expr_free(rules[i]);
        free(rules);
        return st;
    }
    Expr* rl = expr_new_function(mk_sym("List"), rules, nr);
    free(rules);
    arith_warnings_mute_push();
    Expr* v = eval_take(mk_fn1("Quiet", mk_fn2("ReplaceAll", mk_fn2("ReplaceAll", expr_copy(F), rl),
                                               mk_fn2("Rule", expr_copy(x), expr_copy(p)))));
    arith_warnings_mute_pop();
    if (!v || !nl_is_finite_closed(v, x)) { if (v) expr_free(v); return NL_SYM_FAIL; }
    *out = v;
    return NL_SYM_OK;
}

/* F(p+) - F(p-), exact; NULL when either side cannot be decided. */
static Expr* nl_branch_jump(Expr* F, Expr* x, Expr* p) {
    Expr* hi = nl_side_value(F, x, p, +1);
    if (!hi) return NULL;
    Expr* lo = nl_side_value(F, x, p, -1);
    if (!lo) { expr_free(hi); return NULL; }
    return eval_take(mk_fn2("Plus", hi, mk_fn2("Times", expr_new_integer(-1), lo)));
}

/* The branch points of f strictly inside (a, b) -- the real zeros and poles
 * of the radicand u of every fractional power u^r in f, nested ones included
 * -- into s.  s->undecidable when a radicand's zero set cannot be placed. */
static void nl_collect_branch_points(Expr* e, Expr* x, Expr* a, Expr* b, PoleSet* s, Expr* as) {
    if (!e || e->type != EXPR_FUNCTION || !contains_symbol(e, x)) return;
    if (head_name_is(e, "Power") && e->data.function.arg_count == 2 &&
        contains_symbol(e->data.function.args[0], x) &&
        !contains_symbol(e->data.function.args[1], x) &&
        e->data.function.args[1]->type != EXPR_INTEGER) {
        Expr* tg = eval_take(mk_fn1("Together", expr_copy(e->data.function.args[0])));
        if (tg) {
            Expr* num = eval_take(mk_fn1("Numerator", expr_copy(tg)));
            Expr* den = eval_take(mk_fn1("Denominator", tg));
            if (num) { nl_add_zero_roots(num, x, a, b, s, as); expr_free(num); }
            if (den) { nl_add_zero_roots(den, x, a, b, s, as); expr_free(den); }
        } else {
            s->undecidable = true;
        }
    }
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        nl_collect_branch_points(e->data.function.args[i], x, a, b, s, as);
}


/* ---- parameter values at which the antiderivative is not valid ------------
 *
 * The generic antiderivative of Cos[n x] is Sin[n x]/n: it holds for n != 0
 * only.  Telescoped and refined under Element[n, Integers], Sin[2 n Pi]/n is
 * 0 -- wrong at n = 0, where the integral is 2 Pi; the orthogonality
 * integrals came back 0 at n == m the same way (review 2026-12-30, W3).
 * Each x-free factor d of a denominator of F that the assumptions do not
 * prove nonzero names such a case.  When the generic value V has a finite
 * value at d = 0 that differs from the integral there (computed afresh with
 * the parameter substituted), the answer is the case split
 *     Piecewise[{{special value, p == r}, ...}, V];
 * a special value that cannot be computed leaves V under the condition
 * d != 0.  A generic value that is undefined at d = 0 (Sin[2 n Pi]/n with no
 * assumption) is a generic answer, as the reference gives it, and is kept. */

static int g_nl_case_depth = 0;

/* The x-free factors, holding a parameter, of the bases of the negative powers
 * of e, appended without duplicates. */
static void nl_param_den_factors(const Expr* e, const Expr* x, Expr*** v, size_t* n) {
    if (!e || e->type != EXPR_FUNCTION) return;
    if (head_name_is((Expr*)e, "Power") && e->data.function.arg_count == 2) {
        const Expr* base = e->data.function.args[0];
        const Expr* ex = e->data.function.args[1];
        bool neg = (ex->type == EXPR_INTEGER && ex->data.integer < 0) ||
                   (head_name_is((Expr*)ex, "Rational") &&
                    ex->data.function.args[0]->type == EXPR_INTEGER &&
                    ex->data.function.args[0]->data.integer < 0);
        Expr** syms = NULL; size_t ns = 0;
        if (neg && !contains_symbol(base, x)) nl_collect_param_syms(base, &syms, &ns);
        for (size_t i = 0; i < ns; i++) expr_free(syms[i]);
        free(syms);
        if (ns > 0) {
            Expr* fl = eval_take(mk_fn1("FactorList", expr_copy((Expr*)base)));
            if (fl && head_name_is(fl, "List")) {
                for (size_t i = 0; i < fl->data.function.arg_count; i++) {
                    Expr* pr = fl->data.function.args[i];
                    if (!head_name_is(pr, "List") || pr->data.function.arg_count != 2) continue;
                    Expr* fac = pr->data.function.args[0];
                    Expr** fs = NULL; size_t nf = 0;
                    nl_collect_param_syms(fac, &fs, &nf);
                    for (size_t j = 0; j < nf; j++) expr_free(fs[j]);
                    free(fs);
                    if (nf == 0) continue;
                    bool dup = false;
                    for (size_t j = 0; j < *n && !dup; j++) dup = expr_eq((*v)[j], fac);
                    if (dup) continue;
                    *v = realloc(*v, (*n + 1) * sizeof(Expr*));
                    (*v)[(*n)++] = expr_copy(fac);
                }
            }
            if (fl) expr_free(fl);
        }
    }
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        nl_param_den_factors(e->data.function.args[i], x, v, n);
}

/* The case split of the generic value V (consumed) at the parameter zeros of
 * F's denominators; V itself when there is none to make. */
static size_t nl_node_count_capped(const Expr* e, size_t cap);

/* u and v are numerically equal (N[u - v] within 1e-9 of 0); false when
 * either is not numeric. */
static bool nl_num_equal(Expr* u, Expr* v) {
    double re, im, vr, vi;
    if (!nl_complex_double(v, &vr, &vi)) return false;
    Expr* dif = mk_fn2("Plus", expr_copy(u), mk_fn2("Times", expr_new_integer(-1), expr_copy(v)));
    bool ok = nl_complex_double(dif, &re, &im) && hypot(re, im) < 1e-9 * (1.0 + hypot(vr, vi));
    expr_free(dif);
    return ok;
}

static Expr* nl_param_case_split(Expr* V, Expr* F, Expr* f, Expr* x, Expr* a, Expr* b,
                                 bool principal_value, Expr* as) {
    if (!V || g_nl_case_depth >= 3) return V;
    Expr** ds = NULL; size_t nd = 0;
    nl_param_den_factors(F, x, &ds, &nd);
    if (nd == 0) { free(ds); return V; }
    Expr** cases = malloc(nd * sizeof(Expr*));
    size_t ncase = 0;
    Expr* excluded = NULL;            /* the zeros no special value covers */
    g_nl_case_depth++;
    for (size_t i = 0; i < nd && ncase < 4; i++) {
        Expr* d = ds[i];
        if (nl_refine_true(mk_fn2("Unequal", expr_copy(d), expr_new_integer(0)), as)) continue;
        /* the zero as a rule p -> r for one parameter p of d */
        Expr** ps = NULL; size_t np = 0;
        nl_collect_param_syms(d, &ps, &np);
        Expr* rule = NULL;
        for (size_t k = 0; k < np && !rule; k++) {
            Expr* sol = eval_take(mk_fn1("Quiet", mk_fn2("Solve",
                            mk_fn2("Equal", expr_copy(d), expr_new_integer(0)), expr_copy(ps[k]))));
            if (sol && head_name_is(sol, "List") && sol->data.function.arg_count == 1 &&
                head_name_is(sol->data.function.args[0], "List") &&
                sol->data.function.args[0]->data.function.arg_count == 1) {
                Expr* r = sol->data.function.args[0]->data.function.args[0];
                if (head_name_is(r, "Rule") && !contains_symbol(r->data.function.args[1], ps[k]))
                    rule = expr_copy(r);
            }
            if (sol) expr_free(sol);
        }
        for (size_t k = 0; k < np; k++) expr_free(ps[k]);
        free(ps);
        if (!rule) {
            Expr* c = mk_fn2("Unequal", expr_copy(d), expr_new_integer(0));
            excluded = excluded ? mk_fn2("And", excluded, c) : c;
            continue;
        }
        /* the assumptions at the zero: a contradiction means it never occurs */
        if (as) {
            Expr* as0 = eval_take(mk_fn1("Quiet", mk_fn2("Refine",
                            mk_fn2("ReplaceAll", expr_copy(as), expr_copy(rule)), mk_sym("True"))));
            bool never = as0 && as0->type == EXPR_SYMBOL && as0->data.symbol.name == SYM_False;
            if (as0) expr_free(as0);
            if (never) { expr_free(rule); continue; }
        }
        /* the generic value there: undefined is a generic answer, kept */
        arith_warnings_mute_push();
        unsigned long fired = mth_msg_fired_count();
        Expr* v0 = eval_take(mk_fn1("Quiet", mk_fn2("ReplaceAll", expr_copy(V), expr_copy(rule))));
        mth_msg_fired_restore(fired);
        arith_warnings_mute_pop();
        bool defined = v0 && nl_is_finite_closed(v0, x);
        if (!defined) { if (v0) expr_free(v0); expr_free(rule); continue; }
        /* the integral at the zero, afresh */
        Expr* fr = mk_fn2("ReplaceAll", expr_copy(f), expr_copy(rule));
        Expr* spec = mk_fn3("List", expr_copy(x),
                            mk_fn2("ReplaceAll", expr_copy(a), expr_copy(rule)),
                            mk_fn2("ReplaceAll", expr_copy(b), expr_copy(rule)));
        Expr* opts[4];
        size_t no = 0;
        opts[no++] = fr;
        opts[no++] = spec;
        if (as)
            opts[no++] = mk_fn2("Rule", mk_sym("Assumptions"),
                                mk_fn2("ReplaceAll", expr_copy(as), expr_copy(rule)));
        if (principal_value)
            opts[no++] = mk_fn2("Rule", mk_sym("PrincipalValue"), mk_sym("True"));
        mth_msg_suppress_push();
        fired = mth_msg_fired_count();
        Expr* sv = eval_take(expr_new_function(mk_sym("Integrate"), opts, no));
        mth_msg_fired_restore(fired);
        mth_msg_suppress_pop();
        Expr* cond = eval_take(mk_fn2("Equal", expr_copy(rule->data.function.args[0]),
                                      expr_copy(rule->data.function.args[1])));
        expr_free(rule);
        if (!sv || contains_head(sv, "Integrate") || nl_contains_singular(sv)) {
            if (sv) expr_free(sv);
            expr_free(v0);
            Expr* c = mk_fn1("Not", cond);
            excluded = excluded ? mk_fn2("And", excluded, c) : c;
            continue;
        }
        Expr* dif = eval_take(mk_fn1("Quiet", mk_fn1("PossibleZeroQ",
                        mk_fn2("Plus", expr_copy(sv), mk_fn2("Times", expr_new_integer(-1), v0)))));
        bool same = dif && dif->type == EXPR_SYMBOL && dif->data.symbol.name == SYM_True;
        if (dif) expr_free(dif);
        if (same) { expr_free(sv); expr_free(cond); continue; }
        cases[ncase++] = mk_fn2("List", sv, cond);
    }
    g_nl_case_depth--;
    for (size_t i = 0; i < nd; i++) expr_free(ds[i]);
    free(ds);
    if (ncase == 0 && !excluded) { free(cases); return V; }
    Expr* out = V;
    if (excluded)
        out = eval_take(mk_fn2("ConditionalExpression", out, excluded));
    if (ncase > 0) {
        Expr* lst = expr_new_function(mk_sym("List"), cases, ncase);
        out = eval_take(mk_fn2("Piecewise", lst, out));
    }
    free(cases);
    return out;
}

Expr* integrate_newton_leibniz_try_pv(Expr* f, Expr* x, Expr* a, Expr* b,
                                      const char* method, bool principal_value,
                                      Expr* assumptions) {
    if (!f || !x || !a || !b || x->type != EXPR_SYMBOL) return NULL;

    /* 1. Antiderivative via the indefinite cascade.  Over a finite real
     * interval it is computed inside Block[{Integrate`$DefiniteInterval =
     * {a, b}}, ...]: a stage whose antiderivative carries a piecewise-constant
     * term (PolyLogLadder's Log[G] - L, which jumps by 2 Pi I at a branch
     * crossing) may then give the form valid on (a, b), whose endpoint values
     * are finite.  Outside this Block that term stays symbolic, valid on every
     * interval.  Block restores the variable on an abort or a throw. */
    Expr* call;
    if (method) {
        call = mk_fn3("Integrate", expr_copy(f), expr_copy(x),
                      mk_fn2("Rule", mk_sym("Method"), expr_new_string(method)));
    } else {
        call = mk_fn2("Integrate", expr_copy(f), expr_copy(x));
    }
    double av, bv;
    if (nl_numeric(a, &av) == 1 && nl_numeric(b, &bv) == 1 && av < bv)
        call = mk_fn2("Block",
            mk_fn1("List", mk_fn2("Set", mk_sym("Integrate`$DefiniteInterval"),
                                  mk_fn2("List", expr_copy(a), expr_copy(b)))),
            call);
    Expr* F = eval_take(call);
    if (!F) return NULL;
    if (contains_head(F, "Integrate")) { expr_free(F); return NULL; }
    /* An antiderivative is a function of x: one that is, or contains, a
     * singular sentinel (Indeterminate, ComplexInfinity, +/-Infinity) is not
     * an antiderivative at all -- an indefinite stage that failed by dividing
     * by zero -- and says nothing about convergence.  Telescoping it would
     * leave the sentinel in the total and report a false Integrate::idiv
     * (Sqrt[1 - Cos[x]] on {0, 1} converges).  Treat it as "no antiderivative":
     * decline silently, so the later stages still run. */
    if (nl_contains_singular(F)) { expr_free(F); return NULL; }

    /* 2. Interior poles of the INTEGRAND f only.  A continuous f has an
     * antiderivative that is C^1 (hence pole-free) wherever f is, so the only
     * breakpoints that matter are f's own real poles.  Detecting on F as well
     * would manufacture spurious singularities from its representation (e.g.
     * Cos[x/2] inside a Weierstrass ArcTan[Tan[x/2]]), which are not
     * discontinuities of F -- that is handled by the continuity guard below. */
    PoleSet poles; poleset_init(&poles);
    /* f on the principal reading of its Surds (below); also the integrand
     * whose radicands give the branch points.  Owned when != f. */
    Expr* f_poles = f;
    {
        /* Surd[u, n] vanishes exactly where u^(1/n) does, and Solve places the
         * zeros of the principal radical but not of Surd: the poles are
         * located on the principal reading (fix C17: the branch point x = -1
         * of 1/Surd[x^3 + 1, 3] is a breakpoint, not an undecided pole). */
        if (contains_head(f, "Surd")) {
            Expr* rule = parse_expression(
                "Surd[Integrate`NLPrivate`u_, Integrate`NLPrivate`n_Integer] :> "
                "Integrate`NLPrivate`u^(1/Integrate`NLPrivate`n)");
            f_poles = rule ? eval_take(mk_fn2("ReplaceAll", expr_copy(f), rule)) : NULL;
            if (!f_poles) f_poles = f;
        }
        nl_collect_poles(f_poles, x, a, b, &poles, assumptions);
    }
    bool force_validate = false;
    /* With a symbolic bound, the hull [hullL, hullU] of every interval the
     * assumptions admit (nl_symbolic_hull), when it is bounded: the numeric
     * interval the scans and the continuity certificate work on instead. */
    double hullL = 0.0, hullU = 0.0;
    bool sym_bounds, have_hull = false, hullLpar = false, hullUpar = false;
    {
        double av_, bv_;
        sym_bounds = nl_numeric(a, &av_) == 0 || nl_numeric(b, &bv_) == 0;
        if (sym_bounds && assumptions)
            have_hull = nl_symbolic_hull(a, b, assumptions, &hullL, &hullU,
                                         &hullLpar, &hullUpar);
    }
    if (poles.undecidable) {
        /* Solve could not place the poles symbolically.  Try to settle it
         * numerically: if the denominator has no real root in (a, b) the
         * "poles" were spurious (complex conditional roots of a nowhere-zero
         * trig denominator); proceed but force the numeric cross-check since
         * detection was incomplete.  Any real interior root, or an unscannable
         * denominator, is left unevaluated.  With a symbolic bound the scan
         * runs over the hull, which contains every admitted interval. */
        int scan;
        if (have_hull) {
            Expr* hl = expr_new_real(hullL);
            Expr* hu = expr_new_real(hullU);
            scan = nl_denominator_interior_root_scan(f, x, hl, hu);
            expr_free(hl); expr_free(hu);
        } else {
            scan = nl_denominator_interior_root_scan(f, x, a, b);
        }
        if (scan != 0) {
            poleset_free(&poles); expr_free(F);
            if (f_poles != f) expr_free(f_poles);
            return NULL;
        }
        poles.undecidable = false;
        force_validate = true;
    }

    /* 2b. Principal value: with interior poles present, compute the Cauchy PV
     * (gated on odd-order poles) instead of the telescoping sum, which would
     * diverge.  With no interior pole the ordinary FTC path below already gives
     * the correct value, so PV falls through to it. */
    if (principal_value && poles.n > 0) {
        Expr* pv = nl_principal_value(F, f, x, a, b, &poles, assumptions);
        poleset_free(&poles);
        expr_free(F);
        if (f_poles != f) expr_free(f_poles);
        if (!pv) integrate_emit_idiv(f, a, b);   /* even-order pole: no PV */
        return pv;
    }

    /* 2c. Ordinary (non-principal-value) integral with interior poles: a genuine
     * non-integrable interior pole makes it DIVERGE.  The telescoping sum below
     * would silently return the Cauchy principal value -- an odd-order pole's two
     * infinite one-sided limits of F cancel (e.g. Integrate[1/x, {x,-1,1}] -> 0),
     * which is only correct under PrincipalValue -> True.  Detect divergence: if F
     * has a non-finite one-sided limit at any interior pole, emit idiv and decline.
     * A removable / integrable singularity keeps F finite there and falls through
     * to the FTC sum unchanged. */
    if (!principal_value) {
        bool divergent = false;
        /* Interior poles: a genuine non-integrable one makes the ordinary integral
         * diverge; the telescoping sum below would otherwise silently return the
         * Cauchy principal value (an odd pole's infinities cancel -> 0). */
        for (size_t i = 0; i < poles.n && !divergent; i++)
            if (nl_nonintegrable_at(f, x, poles.pts[i], 0, assumptions)) divergent = true;
        /* Finite endpoints: a non-integrable boundary pole (1/x on [0,1]) also
         * diverges.  The telescoping's boundary limit can be mis-returned as finite
         * in a nested context (e.g. the symmetry reduction of 1/x on [-1,1] via the
         * half Integrate[1/x,{x,0,1}]), so test the integrand directly. */
        double ev;
        if (!divergent && nl_numeric(a, &ev) == 1 &&
            nl_nonintegrable_at(f, x, a, +1, assumptions)) divergent = true;
        if (!divergent && nl_numeric(b, &ev) == 1 &&
            nl_nonintegrable_at(f, x, b, -1, assumptions)) divergent = true;
        if (divergent) {
            poleset_free(&poles);
            expr_free(F);
            if (f_poles != f) expr_free(f_poles);
            integrate_emit_idiv(f, a, b);
            return NULL;
        }
    }

    /* 2c'. An infinite endpoint: the convergence certificate first.  Its
     * DIVERGES is a proof (integrate_converge.h), and the limit of F there
     * need not be taken at all -- for x^(p-1) Cos[x] on {0, Infinity} with
     * p > 1 that limit did not close in a minute (review 2026-12-30, E368). */
    /* (An x-free f is left to the limits: the certificate calls the zero
     * integrand divergent -- Integrate`ConvergenceCertificate[0, {y, 0,
     * Infinity}] is False -- and a piecewise split hands this stage 0 on
     * {y, x, Infinity}.) */
    if (!principal_value && (nl_is_infinite(a) || nl_is_infinite(b)) && contains_symbol(f, x)) {
        bool rev = is_infinity_sym(a) || is_neg_infinity_form(b);
        if (integrate_conv_certify(f, x, rev ? b : a, rev ? a : b, assumptions, NULL)
                == ICONV_DIVERGES) {
            poleset_free(&poles);
            expr_free(F);
            if (f_poles != f) expr_free(f_poles);
            integrate_emit_idiv(f, a, b);
            return NULL;
        }
    }

    /* 2d. Branch-cut crossings of F (nl_collect_cuts) join the breakpoints;
     * F is taken there by its one-sided limits, never by substitution. */
    PoleSet cuts; poleset_init(&cuts);
    nl_collect_cuts(F, x, a, b, &cuts, assumptions);
    if (cuts.undecidable || cuts.symbolic) {
        force_validate = true;
    } else if (!poles.symbolic) {
        for (size_t i = 0; i < cuts.n; i++)
            poleset_insert(&poles, expr_copy(cuts.pts[i]), cuts.vals[i]);
    }
    /* 2e. The cut crossings of the special functions (NL_CUTS), taken by
     * their one-sided values (nl_side_value).  A head whose cuts are unknown
     * is trusted only with a numeric cross-check, so with a symbolic bound F
     * is not used at all. */
    /* the values of the integrand's own poles and the elementary cuts:
     * at those breakpoints the Limit engine stays the fallback */
    size_t nold = poles.n;
    double* oldv = malloc((nold ? nold : 1) * sizeof(double));
    for (size_t i = 0; i < nold; i++) oldv[i] = poles.vals[i];
    PoleSet ecuts; poleset_init(&ecuts);
    nl_collect_ext_cuts(F, x, a, b, &ecuts, assumptions);
    if (ecuts.undecidable || ecuts.symbolic || poles.symbolic) {
        if (ecuts.n > 0 || ecuts.undecidable) force_validate = true;
    } else {
        for (size_t i = 0; i < ecuts.n; i++)
            poleset_insert(&poles, expr_copy(ecuts.pts[i]), ecuts.vals[i]);
    }
    bool ext_limit_ok = nl_ext_heads_limit_known(F, x);
    /* F has a parameter (a symbol other than x) */
    bool F_param = false;
    {
        Expr** ps = NULL; size_t np = 0;
        nl_collect_param_syms(F, &ps, &np);
        for (size_t i = 0; i < np; i++) {
            if (ps[i]->data.symbol.name != x->data.symbol.name) F_param = true;
            expr_free(ps[i]);
        }
        free(ps);
    }
    if (nl_has_unknown_cut_head(F, x)) {
        double av_, bv_;
        /* with a symbolic bound, trusted only through the hull certificate */
        if (!have_hull && (!nl_numeric(a, &av_) || !nl_numeric(b, &bv_))) {
            poleset_free(&ecuts); poleset_free(&cuts); poleset_free(&poles);
            free(oldv);
            expr_free(F);
            if (f_poles != f) expr_free(f_poles);
            return NULL;
        }
        force_validate = true;
    }

    /* 3. Breakpoints [a, poles..., b] and the telescoping sum. */
    size_t nbp = poles.n + 2;
    Expr** bp = malloc(nbp * sizeof(*bp));
    bool* bp_cut = calloc(nbp, sizeof(bool));
    bool* bp_ext = calloc(nbp, sizeof(bool));
    bool* bp_old = calloc(nbp, sizeof(bool));   /* also a pole / elementary cut */
    bp[0] = a;                                  /* borrowed */
    for (size_t i = 0; i < poles.n; i++) {
        bp[i + 1] = poles.pts[i];               /* borrowed */
        for (size_t j = 0; j < cuts.n && !cuts.undecidable && !cuts.symbolic; j++)
            if (fabs(poles.vals[i] - cuts.vals[j]) <= 1e-12 * (1.0 + fabs(cuts.vals[j])))
                bp_cut[i + 1] = true;
        for (size_t j = 0; j < ecuts.n && !ecuts.undecidable && !ecuts.symbolic; j++)
            if (fabs(poles.vals[i] - ecuts.vals[j]) <= 1e-12 * (1.0 + fabs(ecuts.vals[j])))
                bp_ext[i + 1] = true;
        for (size_t j = 0; j < nold && bp_ext[i + 1]; j++)
            if (fabs(poles.vals[i] - oldv[j]) <= 1e-12 * (1.0 + fabs(oldv[j])))
                bp_old[i + 1] = true;
    }
    free(oldv);
    bp[nbp - 1] = b;                            /* borrowed */
    /* a finite numeric endpoint on a special-function cut (nl_ext_cut_at) */
    {
        double ev_;
        if (nl_numeric(a, &ev_) == 1 && nl_ext_cut_at(F, x, a)) bp_ext[0] = true;
        if (nl_numeric(b, &ev_) == 1 && nl_ext_cut_at(F, x, b)) bp_ext[nbp - 1] = true;
    }
    /* The branch points of f inside (a, b) (nl_collect_branch_points), with
     * finite numeric bounds and numeric breakpoints only.  Found lazily: they
     * are needed at an interior cut breakpoint (whose one-sided values are
     * then taken by nl_side_value before the Limit engine) and when the value
     * has to be cross-checked or corrected. */
    double av0 = 0.0, bv0 = 0.0;
    bool numeric_frame = !poles.symbolic && nl_numeric(a, &av0) == 1 &&
                         nl_numeric(b, &bv0) == 1 && av0 < bv0;
    PoleSet bps; poleset_init(&bps);
    bool bps_done = false;
#define NL_BRANCH_POINTS() do {                                                  \
        if (!bps_done) {                                                          \
            bps_done = true;                                                      \
            if (numeric_frame) {                                                  \
                nl_collect_branch_points(f_poles, x, a, b, &bps, assumptions);    \
                if (bps.undecidable || bps.symbolic) poleset_free(&bps);          \
            }                                                                     \
        }                                                                         \
    } while (0)
    bool* bp_branch = calloc(nbp, sizeof(bool));
    {
        bool any_cut = false;
        for (size_t i = 1; i + 1 < nbp; i++) any_cut = any_cut || bp_cut[i];
        if (any_cut && numeric_frame) {
            NL_BRANCH_POINTS();
            for (size_t i = 1; i + 1 < nbp; i++)
                for (size_t j = 0; j < bps.n; j++)
                    if (fabs(poles.vals[i - 1] - bps.vals[j]) <= 1e-12 * (1.0 + fabs(bps.vals[j])))
                        bp_branch[i] = true;
        }
    }
    /* A finite endpoint can itself sit on a cut (ArcTan[-1 + ..., -5 Sin[2x]]
     * at x = 0): there too F's value is its one-sided limit, not the principal
     * value substitution reads on the cut. */
    if (nl_has_cut_node(F, x)) {
        if (!nl_is_infinite(a)) bp_cut[0] = true;
        if (!nl_is_infinite(b)) bp_cut[nbp - 1] = true;
    }

    Expr* total = expr_new_integer(0);
    bool failed = false;
    Expr* prev_hi = NULL;          /* F at the last breakpoint, from below */
    /* an endpoint strictly inside a special-function cut has been read from
     * inside the range, not at its principal value */
    bool ext_jump = bp_ext[0] || bp_ext[nbp - 1];
    bool ext_jump_any = ext_jump;  /* also at a pole / elementary cut */
    for (size_t i = 0; i + 1 < nbp && !failed; i++) {
        /* at a cut breakpoint that is a branch point of f, the one-sided
         * values node by node (nl_side_value) before the Limit engine, which
         * can take minutes there (F of Sqrt[x - Sqrt[x^2 - 1]]/x at x -> -1+) */
        Expr* lo = ((bp_cut[i] && bp_branch[i]) || bp_ext[i]) ? nl_side_value(F, x, bp[i], +1) : NULL;
        Expr* hi = ((bp_cut[i + 1] && bp_branch[i + 1]) || bp_ext[i + 1])
                 ? nl_side_value(F, x, bp[i + 1], -1) : NULL;
        /* a special-function cut whose side values could not be matched: the
         * Limit engine knows the sides of Ei, Ci and Chi only (limit.c
         * cut_find_all); for any other head it would read the principal value */
        if ((!lo && bp_ext[i] && !bp_old[i] && !ext_limit_ok) ||
            (!hi && bp_ext[i + 1] && !bp_old[i + 1] && !ext_limit_ok)) {
            if (lo) expr_free(lo);
            if (hi) expr_free(hi);
            failed = true;
            break;
        }
        if (!lo && bp_ext[i] && !bp_old[i])
            lo = nl_limit(F, x, bp[i], NL_DIR_ABOVE, assumptions);
        if (!hi && bp_ext[i + 1] && !bp_old[i + 1])
            hi = nl_limit(F, x, bp[i + 1], NL_DIR_BELOW, assumptions);
        /* with a parameter, an elementary cut node on its cut is taken from
         * its side exactly (nl_sym_side_value); one the assumptions cannot
         * place is no value */
        if (F_param && ((!lo && bp_cut[i] && !nl_is_infinite(bp[i])) ||
                        (!hi && bp_cut[i + 1] && !nl_is_infinite(bp[i + 1])))) {
            NLSymStatus sl = NL_SYM_NA, sh = NL_SYM_NA;
            if (!lo && bp_cut[i] && !nl_is_infinite(bp[i]))
                sl = nl_sym_side_value(F, x, bp[i], +1, assumptions, &lo);
            if (!hi && bp_cut[i + 1] && !nl_is_infinite(bp[i + 1]))
                sh = nl_sym_side_value(F, x, bp[i + 1], -1, assumptions, &hi);
            if (sl == NL_SYM_FAIL || sh == NL_SYM_FAIL) {
                if (lo) expr_free(lo);
                if (hi) expr_free(hi);
                failed = true;
                break;
            }
        }
        if (!lo)
            lo = bp_cut[i]
               ? nl_limit(F, x, bp[i], NL_DIR_ABOVE, assumptions)
               : nl_eval_at(F, x, bp[i],     NL_DIR_ABOVE, assumptions);
        if (!hi)
            hi = bp_cut[i + 1]
               ? nl_limit(F, x, bp[i + 1], NL_DIR_BELOW, assumptions)
               : nl_eval_at(F, x, bp[i + 1], NL_DIR_BELOW, assumptions);
        /* An endpoint whose one-sided limit did not close falls back to the
         * ordinary evaluation (substitution is the limit off a cut). */
        if (bp_cut[i] && (!lo || !nl_is_finite_closed(lo, x))) {
            if (lo) expr_free(lo);
            lo = (i == 0) ? nl_eval_at(F, x, bp[i], NL_DIR_ABOVE, assumptions) : NULL;
        }
        if (bp_cut[i + 1] && (!hi || !nl_is_finite_closed(hi, x))) {
            if (hi) expr_free(hi);
            hi = (i + 1 == nbp - 1) ? nl_eval_at(F, x, bp[i + 1], NL_DIR_BELOW, assumptions) : NULL;
        }
        if (!lo || !hi) {
            if (lo) expr_free(lo);
            if (hi) expr_free(hi);
            failed = true;
            break;
        }
        /* Quiet: forming F(hi) - F(lo) can transiently evaluate a boundary term
         * like 0^(1-b) that raises Power::infy before the telescoping sum /
         * final Simplify resolves it; it is internal and must not surface. */
        /* a jump of F across a special-function cut: the side values left
         * on either side of the breakpoint differ */
        if (bp_ext[i] && i > 0 && prev_hi && !nl_num_equal(lo, prev_hi)) {
            ext_jump_any = true;
            if (!bp_old[i]) ext_jump = true;
        }
        if (prev_hi) expr_free(prev_hi);
        prev_hi = bp_ext[i + 1] ? expr_copy(hi) : NULL;
        arith_warnings_mute_push();
        Expr* contrib = eval_take(mk_fn1("Quiet", mk_fn2("Plus", hi,
                                         mk_fn2("Times", expr_new_integer(-1), lo))));
        total = eval_take(mk_fn1("Quiet", mk_fn2("Plus", total, contrib)));
        arith_warnings_mute_pop();
    }

    /* One-sided values across a special-function cut leave the principal
     * values and the jumps side by side (E (I Pi + Ei[-1]) - E (-I Pi +
     * Ei[-1]) - 2 I E Pi): combined into one closed form. */
    if (prev_hi) expr_free(prev_hi);
    if (ext_jump && !failed && total && nl_node_count_capped(total, 1500) <= 1500) {
        /* Expand first (the jumps cancel term by term and the form stays
         * the one the substitution gives); a real integrand's value still
         * holding I in real form (ComplexExpand), adopted only free of I and
         * numerically equal; otherwise Simplify */
        Expr* sm = eval_take(mk_fn1("Quiet", mk_fn1("Expand", expr_copy(total))));
        if (sm && (nl_contains_singular(sm) ||
                   (!contains_head(f, "Complex") && contains_head(sm, "Complex")) ||
                   nl_node_count_capped(sm, 1500) >= nl_node_count_capped(total, 1500))) {
            expr_free(sm);
            sm = NULL;
        }
        if (!sm && !contains_head(f, "Complex")) {
            sm = eval_take(mk_fn1("Quiet", mk_fn1("Simplify", mk_fn1("ComplexExpand", expr_copy(total)))));
            if (sm && (contains_head(sm, "Complex") || nl_contains_singular(sm) ||
                       !nl_num_equal(sm, total))) {
                expr_free(sm);
                sm = NULL;
            }
        }
        if (!sm) {
            sm = eval_take(mk_fn1("Quiet", mk_fn1("Simplify", expr_copy(total))));
            if (sm && nl_contains_singular(sm)) { expr_free(sm); sm = NULL; }
        }
        if (sm) { expr_free(total); total = sm; }
    }
    free(bp);
    free(bp_cut);
    free(bp_branch);
    free(bp_ext);
    free(bp_old);
    poleset_free(&ecuts);

    /* The points the jump correction and the cross-checks split at: the
     * interior breakpoints and the branch points of f.  bpv is [a, those, b]
     * as machine reals; bjp the branch points that are not breakpoints, at
     * which nl_jump_corrected takes F(p+) - F(p-) out of the telescoped sum
     * (a breakpoint's own one-sided values are already in it).  Built on
     * first use (NL_SPLIT), only when a value is cross-checked. */
    PoleSet split; poleset_init(&split);
    double* bpv = NULL;
    size_t nsp = 0;
    Expr** bjp = NULL;
    size_t nbj = 0;
    bool split_done = false;
#define NL_SPLIT() do {                                                          \
        if (!split_done && numeric_frame) {                                       \
            split_done = true;                                                    \
            NL_BRANCH_POINTS();                                                   \
            for (size_t i_ = 0; i_ < poles.n; i_++)                               \
                poleset_insert(&split, expr_copy(poles.pts[i_]), poles.vals[i_]); \
            bjp = malloc((bps.n ? bps.n : 1) * sizeof(Expr*));                    \
            for (size_t j_ = 0; j_ < bps.n; j_++) {                               \
                bool is_bp_ = false;                                              \
                for (size_t i_ = 0; i_ < poles.n; i_++)                           \
                    if (fabs(poles.vals[i_] - bps.vals[j_]) <=                    \
                        1e-12 * (1.0 + fabs(bps.vals[j_])))                       \
                        is_bp_ = true;                                            \
                if (!is_bp_) bjp[nbj++] = bps.pts[j_];  /* borrowed from bps */   \
                poleset_insert(&split, expr_copy(bps.pts[j_]), bps.vals[j_]);     \
            }                                                                     \
            nsp = split.n + 2;                                                    \
            bpv = malloc(nsp * sizeof(double));                                   \
            bpv[0] = av0;                                                         \
            for (size_t i_ = 0; i_ < split.n; i_++) bpv[i_ + 1] = split.vals[i_]; \
            bpv[nsp - 1] = bv0;                                                   \
        }                                                                         \
    } while (0)
    poleset_free(&cuts);

    /* Capture F's continuity-risk fingerprint before releasing it: a step head,
     * an inverse-trig node over a pole-bearing trig head, or a radical whose
     * radicand vanishes inside (a,b) all mean F could carry an uncorrected
     * branch jump and must be cross-checked. */
    bool F_triggers = nl_has_step_head(F, x) || nl_has_arctrig_over_pole(F, x)
                      || nl_arctan_quotient_hazard_top(F, x, a, b, assumptions)
                      || nl_find_radical_hazard(F, x, a, b)
                      || nl_has_exp_polylog(F, x)
                      || nl_has_elliptic_head(F, x);
    /* F, the poles and the split points are kept for the jump correction;
     * every return below releases them. */
#define NL_RELEASE_F() do { expr_free(F); free(bpv); free(bjp); poleset_free(&bps); \
                            poleset_free(&split); poleset_free(&poles);             \
                            if (f_poles != f) expr_free(f_poles); } while (0)

    if (failed || !total) { if (total) expr_free(total); NL_RELEASE_F(); return NULL; }

    /* 4a. Genuine divergence: an interior pole (or a boundary blow-up) leaves a
     * divergence sentinel.  Warn as Mathematica does and leave the integral
     * unevaluated. */
    if (nl_is_infinite(total) || is_indeterminate_sym(total)) {
        integrate_emit_idiv(f, a, b);
        expr_free(total);
        NL_RELEASE_F();
        return NULL;
    }

    /* 4b. An unresolved Limit/Integrate, a stray x, an Interval, or a residual
     * singular sentinel buried inside the result means the engine could not
     * decide -- leave the integral unevaluated. */
    if (contains_head(total, "Limit") || contains_head(total, "Integrate") ||
        head_name_is(total, "Interval") || contains_symbol(total, x) ||
        nl_contains_singular(total) || nl_contains_zero_power(total)) {
        expr_free(total);
        NL_RELEASE_F();
        return NULL;
    }

    /* 4b'. A real-looking integrand over a real interval cannot have a complex
     * definite value: a nonzero imaginary part means the antiderivative crossed
     * a branch cut at an interior singularity the pole scan missed (e.g. Tan
     * with its pole hidden inside the atomic head gives -Log[Cos] -> -I Pi, or
     * an odd integrand telescoping to CosIntegral[a]-CosIntegral[-a] = -I Pi),
     * so the integral actually diverges (or needs a principal value).  Tested
     * NUMERICALLY (symbolic Im[.] cannot see the CosIntegral branch); emit idiv
     * and decline rather than return the complex artifact. */
    bool f_complex = false, jump_fixed = false;
    if (!contains_head(f, "Complex") && nl_numeric_is_complex_as(total, assumptions)) {
        /* With a symbolic bound the sample is a point of the bound's range,
         * not evidence about the integrand: past a branch point the value of
         * a convergent integral is complex (Sqrt[1 - x^2] on {0, s} at s = 2).
         * Decline silently; the caller's split by gap
         * (integrate_symbolic_bounds_conditional) asks again under an
         * assumption that places the bound. */
        double av_, bv_;
        if (nl_numeric(a, &av_) != 1 || nl_numeric(b, &bv_) != 1) {
            expr_free(total);
            NL_RELEASE_F();
            return NULL;
        }
        /* ...unless the integrand is itself complex inside (a, b): then the
         * value is complex legitimately, and is accepted only if it agrees with
         * a complex NIntegrate (the branch convention of the antiderivative
         * must match the integrand's on the whole interval). */
        f_complex = nl_complex_valued_inside(f, x, a, b);
        if (!f_complex) NL_SPLIT();
        if (!f_complex && bpv) {
            /* a pinned Trager antiderivative of a real integrand: a Log term
             * whose argument crosses the negative axis jumps by 2 c Pi I, which
             * is the imaginary part, not a divergence -- the jump-corrected
             * value, when it agrees with NIntegrate */
            Expr* jc = nl_jump_corrected(F, f, x, bpv, nsp, bjp, nbj, total);
            if (jc && nl_crosscheck_ok(f, x, a, b, jc, split.pts, split.n)) {
                expr_free(total);
                total = jc;              /* on to the real form (4b'') */
                jc = NULL;
                jump_fixed = true;
            }
            if (jc) expr_free(jc);
        }
        if (!f_complex && !jump_fixed) {
            integrate_emit_idiv(f, a, b);
            expr_free(total);
            NL_RELEASE_F();
            return NULL;
        }
        if (f_complex) NL_SPLIT();
        if (f_complex && !nl_crosscheck_complex_ok(f, x, a, b, total, split.pts, split.n)) {
            /* a pinned Trager antiderivative with jumps on the real line: the
             * value with its exact jumps taken out, when that one agrees */
            Expr* jc = bpv ? nl_jump_corrected(F, f, x, bpv, nsp, bjp, nbj, total) : NULL;
            expr_free(total);
            if (!jc || !nl_crosscheck_complex_ok(f, x, a, b, jc, split.pts, split.n)) {
                if (jc) expr_free(jc);
                NL_RELEASE_F();
                return NULL;
            }
            total = jc;
        }
    }

    /* 4b''. Real form.  A real integrand's value, telescoped from a complex-
     * written antiderivative (a polylogarithm ladder in E^(I x), Log[1 + I x]),
     * arrives as a combination like I (Log[1 - I] - Log[1 + I]) Pi + PolyLog
     * values whose imaginary parts cancel.  ComplexExpand + Simplify expose
     * the real closed form (x Csc[x] on [0, Pi/2] -> 2 Catalan); it is adopted
     * only if it is free of I and numerically equal to the original.  Gated to
     * small PolyLog-bearing values: Simplify[ComplexExpand[..]] on a large
     * complex-exponential value (DSolve's variation of parameters over
     * Sin[t] + DiracDelta[t - 3 Pi]) ran past the 8 s corpus budget. */
    if (!contains_head(f, "Complex") && contains_head(total, "Complex") &&
        (contains_head(total, "PolyLog") || contains_symbol_named(total, "Catalan") ||
         contains_head(total, "Log")) &&
        nl_node_count_capped(total, 400) <= 400) {
        Expr* ce = eval_take(mk_fn1("Quiet", mk_fn1("Simplify", mk_fn1("ComplexExpand", expr_copy(total)))));
        if (ce && !contains_head(ce, "Complex") && !contains_symbol(ce, x)) {
            Expr* dif = eval_take(mk_fn1("N", mk_fn2("Plus", expr_copy(ce),
                                     mk_fn2("Times", expr_new_integer(-1), expr_copy(total)))));
            double dre;
            bool same = dif && ((nl_numeric(dif, &dre) == 1 && fabs(dre) < 1e-9) ||
                                (dif->type == EXPR_INTEGER && dif->data.integer == 0));
            if (!same && dif && head_name_is(dif, "Complex") && dif->data.function.arg_count == 2) {
                double r0, i0;
                same = nl_numeric(dif->data.function.args[0], &r0) == 1 &&
                       nl_numeric(dif->data.function.args[1], &i0) == 1 &&
                       fabs(r0) < 1e-9 && fabs(i0) < 1e-9;
            }
            if (dif) expr_free(dif);
            if (same) { expr_free(total); total = ce; ce = NULL; }
        }
        if (ce) expr_free(ce);
    }

    /* 4b-ext.  The real form of 4b'' for a value too large for it that a
     * special-function cut crossing produced (the PolyLog ladder of
     * Log[2 + Sin[x]] on {0, 2 Pi}: 285 leaves for 2 Pi Log[(2 + Sqrt[3])/2]),
     * adopted on the same terms: free of I and numerically equal. */
    if (ext_jump_any && !contains_head(f, "Complex") && contains_head(total, "Complex") &&
        nl_node_count_capped(total, 400) > 400 && nl_node_count_capped(total, 1500) <= 1500) {
        Expr* ce = eval_take(mk_fn1("Quiet", mk_fn1("Simplify", mk_fn1("ComplexExpand", expr_copy(total)))));
        if (ce && !contains_head(ce, "Complex") && !contains_symbol(ce, x) &&
            !nl_contains_singular(ce) && nl_num_equal(ce, total)) {
            expr_free(total);
            total = ce;
            ce = NULL;
        }
        if (ce) expr_free(ce);
    }

    /* 4b-alg.  Algebraic constants at algebraic breakpoints.  A one-sided
     * limit at a breakpoint Root[p, k] (a pole of an ArcTanh argument, a cut
     * crossing) is written in that Root: the D04 value of
     * Integrate[x/Sqrt[x^4 + 10x^2 - 96x - 71], {x, 0, 4}] carried
     * Pi Sqrt[<polynomials in Root[p, 1]>] for -I Pi/16.  Each constant
     * algebraic factor that holds a Root is reduced (RootReduce), exactly. */
    if (contains_head(total, "Root")) {
        Expr* red = nl_reduce_root_factors(total);
        if (red) { expr_free(total); total = red; }
    }

    /* 4c. Continuity guard.  A finite value is trusted only if a numeric
     * NIntegrate cross-check agrees when either the antiderivative is jump-risk
     * (branch/step form) or pole detection was incomplete (bounds must be
     * numeric or +/-Infinity); otherwise bail rather than risk a wrong number. */
    if ((F_triggers || force_validate) && !f_complex) {
        double av, bv;
        bool bounds_num = nl_numeric(a, &av) && nl_numeric(b, &bv);
        NL_SPLIT();
        /* a complex integrand (E^(-I x)/(x - I)) is checked as complex numbers:
         * the real check refuses every complex value */
        bool (*check)(Expr*, Expr*, Expr*, Expr*, Expr*, Expr* const*, size_t) =
            contains_head(f, "Complex") ? nl_crosscheck_complex_ok : nl_crosscheck_ok;
        /* A symbolic bound: F(b) - F(a) holds for every admitted bound when
         * F is a continuous antiderivative on the hull of the admitted
         * intervals (nl_hull_continuity_ok), confirmed at sample points of
         * the assumptions' region (issue #282). */
        if (!bounds_num && have_hull &&
            nl_hull_continuity_ok(F, f, x, hullL, hullU, hullLpar, hullUpar) &&
            nl_symbolic_sample_ok(f, x, a, b, total, assumptions)) {
            /* certified */
        } else if (!bounds_num || !check(f, x, a, b, total, split.pts, split.n)) {
            /* as in 4b': a pinned Trager antiderivative's exact jumps */
            Expr* jc = (bounds_num && bpv) ? nl_jump_corrected(F, f, x, bpv, nsp, bjp, nbj, total) : NULL;
            expr_free(total);
            if (!jc || !check(f, x, a, b, jc, split.pts, split.n)) {
                if (jc) expr_free(jc);
                NL_RELEASE_F();
                return NULL;
            }
            total = jc;
        }
    }
    /* 5. The parameter values the antiderivative excludes (n = 0 for
     * Sin[n x]/n): their own values, as a case split. */
    total = nl_param_case_split(total, F, f, x, a, b, principal_value, assumptions);
    NL_RELEASE_F();
#undef NL_RELEASE_F
#undef NL_SPLIT
#undef NL_BRANCH_POINTS
    return total;
}

/* -------------------------------------------------------------------------
 * Spec parsing + builtins.
 * ---------------------------------------------------------------------- */

/* Extract (x, a, b) from a `{x, a, b}` List spec.  Returns borrowed
 * pointers; false if the spec is malformed. */
static bool nl_parse_spec(Expr* spec, Expr** x, Expr** a, Expr** b) {
    if (!head_name_is(spec, "List") || spec->data.function.arg_count != 3)
        return false;
    Expr* v = spec->data.function.args[0];
    if (v->type != EXPR_SYMBOL) return false;
    *x = v;
    *a = spec->data.function.args[1];
    *b = spec->data.function.args[2];
    return true;
}

Expr* builtin_integrate_newton_leibniz(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count != 2)
        return NULL;
    Expr* f = res->data.function.args[0];
    Expr* x; Expr* a; Expr* b;
    if (!nl_parse_spec(res->data.function.args[1], &x, &a, &b)) return NULL;
    return integrate_newton_leibniz_try(f, x, a, b, NULL);
}

bool integrate_nl_interior_poles(Expr* f, Expr* x, Expr* a, Expr* b, Expr* as,
                                 Expr** out) {
    *out = NULL;
    if (!f || !x || x->type != EXPR_SYMBOL) return false;
    PoleSet poles; poleset_init(&poles);
    nl_collect_poles(f, x, a, b, &poles, as);
    if (poles.undecidable) { poleset_free(&poles); return false; }
    Expr** args = poles.n ? malloc(poles.n * sizeof(*args)) : NULL;
    for (size_t i = 0; i < poles.n; i++) args[i] = expr_copy(poles.pts[i]);
    *out = expr_new_function(mk_sym("List"), args, poles.n);
    free(args);
    poleset_free(&poles);
    return true;
}

Expr* builtin_integrate_singular_points(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count != 2)
        return NULL;
    Expr* expr = res->data.function.args[0];
    Expr* x; Expr* a; Expr* b;
    if (!nl_parse_spec(res->data.function.args[1], &x, &a, &b)) return NULL;

    PoleSet poles; poleset_init(&poles);
    nl_collect_poles(expr, x, a, b, &poles, NULL);
    /* The detector returns only the confirmed interior poles; the
     * undecidable flag is what makes the *integrator* bail, not this. */

    Expr** args = poles.n ? malloc(poles.n * sizeof(*args)) : NULL;
    for (size_t i = 0; i < poles.n; i++) args[i] = expr_copy(poles.pts[i]);
    Expr* out = expr_new_function(mk_sym("List"), args, poles.n);
    free(args);
    poleset_free(&poles);
    return out;
}

void integrate_newton_leibniz_init(void) {
    symtab_add_builtin("Integrate`NewtonLeibniz", builtin_integrate_newton_leibniz);
    symtab_get_def("Integrate`NewtonLeibniz")->attributes |=
        ATTR_PROTECTED;
    symtab_set_docstring("Integrate`NewtonLeibniz",
        "Integrate`NewtonLeibniz[f, {x, a, b}] evaluates the definite integral "
        "of f over x from a to b by the fundamental theorem of calculus: it "
        "antidifferentiates f, then forms F(b)-F(a) via the Limit engine, "
        "splitting at interior poles and taking one-sided limits so improper "
        "integrals get their value.  A divergent integral (a non-integrable "
        "pole, or a boundary limit that is infinite) emits Integrate::idiv and "
        "stays unevaluated.  Returns unevaluated, with no message, when the "
        "antiderivative is unknown or not finite, or a pole position is "
        "undecidable.");

    symtab_add_builtin("Integrate`SingularPoints", builtin_integrate_singular_points);
    symtab_get_def("Integrate`SingularPoints")->attributes |=
        ATTR_PROTECTED;
    symtab_set_docstring("Integrate`SingularPoints",
        "Integrate`SingularPoints[expr, {x, a, b}] returns the sorted list of "
        "real poles of expr (roots of Denominator[Together[expr]]) lying "
        "strictly inside the interval (a, b).");
}
