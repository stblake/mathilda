/*
 * test_limit.c -- Correctness tests for the native Limit builtin.
 *
 * Exercises the public surface of src/limit.c across all four return
 * categories called out in docs/notes/plans/limit_candidate_spec.md:
 *   - definite numeric / symbolic limits,
 *   - directional limits (including the Mathematica sign flip),
 *   - bounded-oscillation Interval returns,
 *   - unevaluated fall-through for unknown heads.
 *
 * Organised so that each new test can be added with a single assertion
 * line; the helpers do the plumbing.
 */

#include "test_utils.h"
#include "eval.h"
#include "parse.h"
#include "expr.h"
#include "symtab.h"
#include "core.h"
#include "print.h"

#include <stdbool.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* Compare the InputForm (default) printed result of `input` to `expected`.
 * Mismatches print both strings for easy debugging. */
static void check(const char* input, const char* expected) {
    Expr* e = parse_expression(input);
    ASSERT_MSG(e != NULL, "Failed to parse: %s", input);
    Expr* v = evaluate(e);
    char* got = expr_to_string(v);
    ASSERT_MSG(strcmp(got, expected) == 0,
               "Limit mismatch for %s:\n    expected: %s\n    got:      %s",
               input, expected, got);
    free(got);
    expr_free(v);
    expr_free(e);
}

/* Structural-equality check: accept any spelling that the printer might
 * emit by testing whether (result) - (expected) simplifies to 0.
 *
 * Mathematica's Infinity arithmetic refuses to fold Infinity - Infinity
 * (it is genuinely Indeterminate), so for results that are exactly an
 * infinity flavour we fall back to a literal printed-form comparison
 * rather than the subtractive equivalence check. */
static void check_equiv(const char* input, const char* expected) {
    /* First try direct printed-form equality -- this catches Infinity,
     * -Infinity, ComplexInfinity, Indeterminate, and any other case the
     * subtractive check cannot distinguish. */
    Expr* lhs = parse_expression(input);
    ASSERT_MSG(lhs != NULL, "Failed to parse: %s", input);
    Expr* lhs_v = evaluate(lhs);
    char* lhs_s = expr_to_string(lhs_v);
    Expr* rhs = parse_expression(expected);
    Expr* rhs_v = rhs ? evaluate(rhs) : NULL;
    char* rhs_s = rhs_v ? expr_to_string(rhs_v) : NULL;
    bool literal_match = rhs_s && strcmp(lhs_s, rhs_s) == 0;
    free(lhs_s);
    if (rhs_s) free(rhs_s);
    expr_free(lhs_v);
    expr_free(lhs);
    if (rhs_v) expr_free(rhs_v);
    if (rhs) expr_free(rhs);
    if (literal_match) return;

    char buf[2048];
    snprintf(buf, sizeof(buf), "Expand[Together[(%s) - (%s)]]", input, expected);
    Expr* e = parse_expression(buf);
    ASSERT_MSG(e != NULL, "Failed to parse: %s", buf);
    Expr* v = evaluate(e);
    char* got = expr_to_string_fullform(v);
    ASSERT_MSG(strcmp(got, "0") == 0,
               "Limit not equivalent: %s\n    expected ~ %s\n    diff:       %s",
               input, expected, got);
    free(got);
    expr_free(v);
    expr_free(e);
}

/* ----------------------------------------------------------------- */
/* Layer 1 -- fast paths                                              */
/* ----------------------------------------------------------------- */
static void test_fast_paths(void) {
    /* Free of the variable. */
    check("Limit[7, x -> 0]", "7");
    check("Limit[a, x -> 5]", "a");
    /* The variable itself. */
    check("Limit[x, x -> 5]", "5");
    /* Continuous polynomial / trig. */
    check("Limit[x^2, x -> 2]", "4");
    check("Limit[a x^2 + 4 x + 7, x -> 1]", "11 + a");
    check("Limit[Sin[Pi/2], x -> 0]", "1");
}

/* ----------------------------------------------------------------- */
/* Layer 2 -- series-based                                            */
/* ----------------------------------------------------------------- */
static void test_series(void) {
    check("Limit[Sin[x]/x, x -> 0]", "1");
    check("Limit[(Cos[x]-1)/(Exp[x^2]-1), x -> 0]", "-1/2");
    check("Limit[(Tan[x]-x)/x^3, x -> 0]", "1/3");
    check("Limit[Sin[2 x]/Sin[x], x -> Pi]", "-2");
    check("Limit[(x^a - 1)/a, a -> 0]", "Log[x]");
}

/* ----------------------------------------------------------------- */
/* Layer 3 -- rational functions                                      */
/* ----------------------------------------------------------------- */
static void test_rational(void) {
    check("Limit[x/(x + 1), x -> Infinity]", "1");
    check("Limit[3 x^2/(x^2 - 2), x -> -Infinity]", "3");
    check("Limit[x/(x - 2 a), x -> a]", "-1");
}

/* ----------------------------------------------------------------- */
/* Layer 5 -- log reduction                                           */
/* ----------------------------------------------------------------- */
static void test_log_reduction(void) {
    /* Classical 1^Infinity forms. */
    check("Limit[(1 + A x)^(1/x), x -> 0]", "E^A");
    check("Limit[(1 + a/x)^(b x), x -> Infinity]", "E^(a b)");
}

/* ArcTanh/ArcCoth at a ±1 branch point approached non-linearly: the inner
 * (Sqrt[1-a^2] = 1 + O(a^2)) is NOT 1 + O(a), so the linear branch handler
 * declines; the Log-rewrite fallback must still extract the logarithmic
 * singularity.  ArcTanh[Sqrt[1-a^2]] ~ Log[2] - Log[a], so the individually
 * divergent Log[a] + ArcTanh[...] cancels to a finite Log[2]. */
static void test_arctanh_branch_point(void) {
    /* Simplify-based equivalence: the value is Log[2] but is spelled with a
     * Log[1/2] that Expand/Together (check_equiv) cannot fold. */
    check("Simplify[Limit[Log[a] + ArcTanh[Sqrt[1 - a^2]], a -> 0, Direction -> \"FromAbove\"] - Log[2]]", "0");
    check("Simplify[Limit[ArcTanh[Sqrt[1 - a^2]] + Log[a/2], a -> 0, Direction -> \"FromAbove\"]]", "0");
    /* From below Log[a] carries I Pi, so the two-sided (real) limit does not
     * exist -- the reference system agrees (v0.6162; this was Log[2]). */
    check("Simplify[Limit[Log[a] + ArcTanh[Sqrt[1 - a^2]], a -> 0, Direction -> \"FromBelow\"] - Log[2] - I Pi]", "0");
    check("Limit[Log[a] + ArcTanh[Sqrt[1 - a^2]], a -> 0]", "Indeterminate");
    check("Limit[ArcTanh[Sqrt[1 - a^2]] + Log[a/2], a -> 0]", "Indeterminate");
    /* The underlying Series must close (not return unevaluated). */
    check("FreeQ[Series[ArcTanh[Sqrt[1 - a^2]], {a, 0, 1}], Series]", "True");
}

/* ----------------------------------------------------------------- */
/* Layer 4-ish -- RP-form families via Series                         */
/* ----------------------------------------------------------------- */
static void test_rp_forms(void) {
    check_equiv("Limit[Sqrt[x^2 + a x] - Sqrt[x^2 + b x], x -> Infinity]",
                "(a - b)/2");
}

/* ----------------------------------------------------------------- */
/* Directional limits + sign-convention tests                         */
/* ----------------------------------------------------------------- */
static void test_directions(void) {
    check("Limit[1/x, x -> 0, Direction -> \"FromAbove\"]", "Infinity");
    check("Limit[1/x, x -> 0, Direction -> \"FromBelow\"]", "-Infinity");
    /* Mathematica sign convention: -1 == FromAbove, +1 == FromBelow. */
    check("Limit[1/x, x -> 0, Direction -> -1]",           "Infinity");
    check("Limit[1/x, x -> 0, Direction -> 1]",            "-Infinity");
}

/* ----------------------------------------------------------------- */
/* Layer 6 -- bounded oscillation (Interval)                          */
/* ----------------------------------------------------------------- */
static void test_interval_returns(void) {
    /* Unbounded-oscillation limits return Indeterminate, matching
     * Mathematica. Previously we returned Interval[{-1, 1}] which is a
     * correct bound but not a limit value. */
    check("Limit[Sin[1/x], x -> 0]", "Indeterminate");
    check("Limit[Sin[x], x -> Infinity]", "Indeterminate");
}

/* ----------------------------------------------------------------- */
/* Iterated / multivariate forms                                      */
/* ----------------------------------------------------------------- */
static void test_iterated(void) {
    /* Iterated right-to-left: first y -> 0 gives x/x = 1, then x -> 0
     * of 1 is 1. */
    check("Limit[x/(x + y), {x -> 0, y -> 0}]", "1");
}

/* ----------------------------------------------------------------- */
/* Calling-form error handling                                        */
/* ----------------------------------------------------------------- */
static void test_unevaluated(void) {
    /* Non-rule second argument: Limit[f, a] should stay unevaluated. */
    check("Limit[x, x]", "Limit[x, x]");
    /* Unknown direction option: unevaluated. */
    check("Limit[x, x -> 0, Direction -> foo]",
          "Limit[x, x -> 0, Direction -> foo]");
}

/* Regression: a limit value must be free of the limit variable. The series
 * layer's leading-term reader used to hand back the x-dependent, undecidable
 * `Infinity x^-s` for Log[x]/x^s (whose sign depends on Sign[s]); it is now
 * discarded so the limit stays honestly unevaluated. The decidable siblings
 * must still resolve. */
static void test_symbolic_exponent_no_garbage(void) {
    check("Limit[Log[x]/x^s, x -> Infinity]",
          "Limit[Log[x]/x^s, x -> Infinity]");
    check("Limit[Log[x]/x^s, x -> Infinity, Method -> \"Series\"]",
          "Limit[Log[x]/x^s, x -> Infinity, Method -> \"Series\"]");
    check_equiv("Limit[Log[x]/x^2, x -> Infinity]", "0");
    check_equiv("Limit[x^s/x^s, x -> Infinity]",    "1");
}

/* ----------------------------------------------------------------- */
/* Reciprocal trig at singular points                                 */
/*                                                                    */
/* Every one of these collapses the 0 * ComplexInfinity trap unless   */
/* Csc/Sec/Cot are rewritten in terms of Sin/Cos before the layered   */
/* dispatcher runs. Covers the bulk of the new regression suite.     */
/* ----------------------------------------------------------------- */
static void test_reciprocal_trig(void) {
    check_equiv("Limit[x Csc[x], x -> 0]",              "1");
    check_equiv("Limit[x Csc[2 x], x -> 0]",            "1/2");
    check_equiv("Limit[Csc[7 x] Tan[2 x], x -> 0]",     "2/7");
    check_equiv("Limit[Csc[a x] Tan[b x], x -> 0]",     "b/a");
    check_equiv("Limit[Cot[4 x] Tan[3 x], x -> 0]",     "3/4");
    check_equiv("Limit[Cot[a x] Tan[b x], x -> 0]",     "b/a");
    check_equiv("Limit[x Cot[a x], x -> 0]",            "1/a");
    check_equiv("Limit[x Cot[x], x -> 0]",              "1");
    check_equiv("Limit[x^2 Csc[x], x -> 0]",            "0");
    check_equiv("Limit[(-1 + E^x) Cot[a x], x -> 0]",   "1/a");
    check_equiv("Limit[Csc[x] (x + Tan[x]), x -> 0]",   "2");
    check_equiv("Limit[(x - ArcSin[x]) Csc[x]^3, x -> 0]", "-1/6");
    check_equiv("Limit[Csc[Pi x] Log[x], x -> 1]",      "-1/Pi");
    check_equiv("Limit[Csch[a x] Sin[b x], x -> 0]",    "b/a");
    check_equiv("Limit[Csc[x]^2 Log[Cos[x]], x -> 0]",  "-1/2");
    check_equiv("Limit[Csc[2 x] Sin[3 x], x -> Pi]",    "-3/2");
    check_equiv("Limit[Sec[2 x] (1 - Tan[x]), x -> Pi/4]", "1");
    check_equiv("Limit[(-Pi/2 + x) Tan[3 x], x -> Pi/2]", "-1/3");
}

/* ----------------------------------------------------------------- */
/* Bounded envelope at +Infinity                                      */
/*                                                                    */
/* Families where |f| is dominated by something that decays to zero;  */
/* the squeeze layer short-circuits before Series trips on Sin[t^2]   */
/* (which has no Taylor expansion at infinity).                       */
/* ----------------------------------------------------------------- */
static void test_bounded_envelope(void) {
    check_equiv("Limit[Sin[t^2]/t^2, t -> Infinity]",         "0");
    check_equiv("Limit[(1 - Cos[x])/x, x -> Infinity]",       "0");
    check_equiv("Limit[(1 + Sin[x])/x, x -> Infinity]",       "0");
    check_equiv("Limit[(x Sin[x])/(5 + x^2), x -> Infinity]", "0");
    /* Interior bounded oscillation at 0 -- Sin[1/x] has no series at 0,
     * so the squeeze is the cleanest route.                              */
    check_equiv("Limit[x^2 Sin[1/x], x -> 0]",                "0");

    /* Bounded base raised to a divergent positive power. The base stays in
     * [-1/2, 1/2] while 1/x^2 -> +Infinity, so |f| <= (1/2)^(1/x^2) -> 0.  */
    check_equiv("Limit[(Sin[1/x]/2)^(1/x^2), x -> 0]",        "0");
    check_equiv("Limit[(Cos[1/x]/3)^(1/x^2), x -> 0]",        "0");
    /* At Infinity the exponent -> 0, so f -> 1 (envelope must not fire).  */
    check_equiv("Limit[(Sin[1/x]/2)^(1/x^2), x -> Infinity]", "1");
    /* Base magnitude bound >= 1: (2 Sin[1/x])^(1/x^2) is unbounded, so no
     * false 0 -- the shape is left unevaluated.                          */
    check("Limit[(2 Sin[1/x])^(1/x^2), x -> 0]",
          "Limit[(2 Sin[1/x])^(1/x^2), x -> 0]");
    /* Negative divergent exponent: the bound inequality flips and a
     * vanishing base blows up, so this too stays unevaluated. Limit no
     * longer holds its first argument, so the echoed (still unevaluated)
     * form is the canonicalised Sin[1/x]/2 -> 1/2 Sin[1/x].              */
    check("Limit[(Sin[1/x]/2)^(-1/x^2), x -> 0]",
          "Limit[(1/2 Sin[1/x])^(-1/x^2), x -> 0]");

    /* Shrinking (x-dependent) magnitude bound: |x Sin[1/x]/2| <= Abs[x]/2,
     * whose limit is 0 < 1, so the squeeze fires even though the bound is
     * not a constant.                                                    */
    check_equiv("Limit[(x Sin[1/x]/2)^(1/x^2), x -> 0]",     "0");

    /* Base bounded below by a constant > 1 (band [3/2, 5/2], positive):
     * base^(1/x^2) -> +Infinity as the exponent -> +Infinity.           */
    check("Limit[(2 + Sin[1/x]/2)^(1/x^2), x -> 0]",         "Infinity");

    /* Bounded base with a *linearly divergent* exponent at Infinity. The
     * general log-reduction/Series path used to recurse without progress
     * (magnitude bound keeps the oscillator inside Abs[Log[..]]) and hang;
     * the squeeze now settles both quickly.                              */
    check_equiv("Limit[(Cos[x]/2)^x, x -> Infinity]",        "0");
    check_equiv("Limit[(Sin[x]/2)^x, x -> Infinity]",        "0");

    /* Genuine 1^Infinity with an unbounded-oscillation log (x Sin[x] has no
     * limit): must terminate, not hang.  It has no limit: 1 along
     * x = 2 k Pi, (1 + 1/x)^(x^2) -> Infinity along x = Pi/2 + 2 k Pi.  */
    check("Limit[(1 + Sin[x]/x)^(x^2), x -> Infinity]", "Indeterminate");

    /* Convergent 1^Infinity through a bounded head (Cos[1/x] -> 1): once
     * the squeeze stops the hang, Series recovers the true value E^(-1/2). */
    check_equiv("Limit[Cos[1/x]^(x^2), x -> Infinity]",      "1/Sqrt[E]");
}

/* ----------------------------------------------------------------- */
/* Bessel decay + bounded Max/Min (squeeze-style bounded reasoning)   */
/* ----------------------------------------------------------------- */
static void test_bessel_maxmin_bounded(void) {
    /* BesselJ/BesselY oscillate with a Sqrt[2/(Pi x)] envelope -> 0. */
    check_equiv("Limit[BesselJ[0, x], x -> Infinity]",      "0");
    check_equiv("Limit[BesselJ[1, x], x -> Infinity]",      "0");
    check_equiv("Limit[BesselY[0, x], x -> Infinity]",      "0");
    check_equiv("Limit[BesselJ[0, x]/x, x -> Infinity]",    "0");
    check_equiv("Limit[BesselJ[0, x^2], x -> Infinity]",    "0");
    /* Envelope Sqrt[x] / const -> no limit -> stays unevaluated (never a
     * false 0 or Infinity). */
    check("Limit[x BesselJ[0, x], x -> Infinity]",
          "Limit[x BesselJ[0, x], x -> Infinity]");
    check("Limit[Sqrt[x] BesselJ[0, x], x -> Infinity]",
          "Limit[Sqrt[x] BesselJ[0, x], x -> Infinity]");

    /* Max/Min of a bounded oscillation vs a dominating definite limit. */
    check_equiv("Limit[Max[Sin[x], 2], x -> Infinity]",     "2");
    check_equiv("Limit[Max[Sin[x], x], x -> Infinity]",     "Infinity");
    check_equiv("Limit[Min[Cos[x], -x], x -> Infinity]",    "-Infinity");
    check_equiv("Limit[Min[Sin[x], -2], x -> Infinity]",    "-2");
    /* No unambiguous winner -> genuinely no limit -> unevaluated. */
    check("Limit[Max[Cos[x], 1/2], x -> Infinity]",
          "Limit[Max[1/2, Cos[x]], x -> Infinity]");
    check("Limit[Min[Sin[x], 2], x -> Infinity]",
          "Limit[Min[2, Sin[x]], x -> Infinity]");
}

/* ----------------------------------------------------------------- */
/* ArcTan / ArcCot with divergent inner argument                     */
/* ----------------------------------------------------------------- */
/* The log reduction of a power product used to fold a constant factor in as
 * Log[c]: Log[-1] = I Pi beside a divergent log read as +Infinity, so every
 * negative multiple of a divergent exponential came back +Infinity, and
 * E^(-E^x) (whose exponent is such a product) came back Infinity, not 0. */
static void test_signed_constant_times_exponential(void) {
    check_equiv("Limit[-E^x, x -> Infinity]", "-Infinity");
    check_equiv("Limit[-E^E^x, x -> Infinity]", "-Infinity");
    check_equiv("Limit[-2 x^x, x -> Infinity]", "-Infinity");
    check_equiv("Limit[E^(-E^x), x -> Infinity]", "0");
    check_equiv("Limit[E^(E^x)/E^(E^x - E^(-E^(E^x))), x -> Infinity]", "1");
    check_equiv("Limit[-2 (1 + 1/x)^x, x -> Infinity]", "-2 E");
    check_equiv("Limit[-Gamma[x], x -> Infinity]", "-Infinity");
}

static void test_arctan_infinity(void) {
    check_equiv("Limit[ArcTan[x^2 - x^4], x -> Infinity]", "-Pi/2");

    /* Issue #41: a constant multiple of ArcTan of a *shifted* radical
     * argument at Infinity used to hang. The bare form always worked
     * (compose_at_infinity), but any coefficient routed it into the Series
     * layer, whose kernel composition over the shifted Sqrt exploded on
     * ever-nesting radical coefficients. Fixed by keeping the series
     * coefficients collected (Expand) during composition; these lock the
     * antiderivative-at-both-endpoints values from the report. */
    check_equiv("Limit[ArcTan[Sqrt[-1 + x]/Sqrt[2]], x -> Infinity]", "Pi/2");
    check_equiv("Limit[2 ArcTan[Sqrt[-1 + x]/Sqrt[2]], x -> Infinity]", "Pi");
    check_equiv("Limit[Sqrt[2] ArcTan[Sqrt[-1 + x]/Sqrt[2]], x -> Infinity]",
                "Pi/Sqrt[2]");
    check_equiv("Limit[Sqrt[2] ArcTan[Sqrt[-1 + x]/Sqrt[2]], x -> 1]", "0");
}

/* ----------------------------------------------------------------- */
/* Asymptotic values of the builtin math functions at +/-Infinity.   */
/*                                                                    */
/* layer_compose_at_infinity applies f to the (infinite) inner limit  */
/* and lets the builtin fold it. Every function that self-evaluates   */
/* at Infinity is therefore covered by a single mechanism. Oscillatory */
/* heads (Sin, Cos) stay Indeterminate.                               */
/* ----------------------------------------------------------------- */
static void test_asymptotic_at_infinity(void) {
    /* Error functions -- the motivating gap. */
    check("Limit[Erf[x], x -> Infinity]",   "1");
    check("Limit[Erf[x], x -> -Infinity]",  "-1");
    check("Limit[Erfc[x], x -> Infinity]",  "0");
    check("Limit[Erfc[x], x -> -Infinity]", "2");
    check("Limit[Erfi[x], x -> Infinity]",  "Infinity");
    check("Limit[Erfi[x], x -> -Infinity]", "-Infinity");
    /* Composed inner argument: inner limit is still +/-Infinity. */
    check("Limit[Erf[3 x + 1], x -> Infinity]",  "1");
    check("Limit[Erf[1 - x^3], x -> Infinity]",  "-1");

    /* Exponential / logarithm. */
    check("Limit[Exp[x], x -> Infinity]",   "Infinity");
    check("Limit[Exp[x], x -> -Infinity]",  "0");
    check("Limit[Log[x], x -> Infinity]",   "Infinity");

    /* Hyperbolic + inverse hyperbolic. */
    check("Limit[Sinh[x], x -> Infinity]",  "Infinity");
    check("Limit[Cosh[x], x -> -Infinity]", "Infinity");
    check("Limit[Tanh[x], x -> Infinity]",  "1");
    check("Limit[Tanh[x], x -> -Infinity]", "-1");
    check("Limit[Coth[x], x -> Infinity]",  "1");
    check("Limit[Sech[x], x -> Infinity]",  "0");
    check("Limit[Csch[x], x -> Infinity]",  "0");
    check("Limit[ArcSinh[x], x -> Infinity]", "Infinity");
    check("Limit[ArcCoth[x], x -> Infinity]", "0");

    /* Inverse trig (values now self-evaluate in the builtins). */
    check_equiv("Limit[ArcTan[x], x -> Infinity]",  "Pi/2");
    check_equiv("Limit[ArcTan[x], x -> -Infinity]", "-Pi/2");
    check("Limit[ArcCot[x], x -> Infinity]",  "0");
    check("Limit[ArcCot[x], x -> -Infinity]", "0");   /* odd: 0 (not Pi) */
    check_equiv("Limit[ArcSec[x], x -> Infinity]",  "Pi/2");
    check("Limit[ArcCsc[x], x -> Infinity]",  "0");

    /* Special functions. */
    check("Limit[Gamma[x], x -> Infinity]",     "Infinity");
    check("Limit[Zeta[x], x -> Infinity]",      "1");
    check("Limit[ProductLog[x], x -> Infinity]", "Infinity");

    /* Oscillatory heads have no limit at Infinity. */
    check("Limit[Sin[x], x -> Infinity]", "Indeterminate");
    check("Limit[Cos[x], x -> Infinity]", "Indeterminate");
}

/* ----------------------------------------------------------------- */
/* Log-reduction of Power-in-x-exponent indeterminate forms          */
/*                                                                    */
/* Covers both the single-Power case (handled by the old code) and   */
/* the product-of-Powers generalization.                              */
/* ----------------------------------------------------------------- */
static void test_exp_indeterminate(void) {
    /* Classical 1^Infinity / 0^0 shapes that continuous substitution
     * cannot touch. */
    check_equiv("Limit[(-1 + x)^(-1 + x), x -> 1]",                 "1");
    check_equiv("Limit[Cos[x]^Cot[x], x -> 0]",                     "1");
    check_equiv("Limit[Sec[x]^Cot[x], x -> 0]",                     "1");
    check_equiv("Limit[(1 - 1/x^2)^Cot[1/x], x -> Infinity]",       "1");
    check_equiv("Limit[(1 - 1/x)^(x^2), x -> Infinity]",            "0");
    check_equiv("Limit[(1 + Sin[a x])^Cot[b x], x -> 0]",           "E^(a/b)");
    check_equiv("Limit[x^Tan[(Pi x)/2], x -> 1]",                   "E^(-2/Pi)");
    check_equiv("Limit[((-3 + 2*x)/(5 + 2*x))^(1 + 2*x), x -> Infinity]",
                "1/E^8");
    /* Polynomial-dominates-exponential decay (product-of-Powers log-
     * reduction discovers this via Log[E^(-x) x^20] = -x + 20 Log[x] -> -Inf). */
    check_equiv("Limit[E^(-x) x^20, x -> Infinity]", "0");
}

/* ----------------------------------------------------------------- */
/* Continuous-substitution residuals                                  */
/*                                                                    */
/* Power[0, positive] appears naturally when substituting directly:   */
/* Sqrt[x-1]/x at x=1 evaluates to Sqrt[0]/1 which Mathilda's Power    */
/* evaluator leaves un-folded. The limit module has a small folder   */
/* so the answer printed is the plain 0.                              */
/* ----------------------------------------------------------------- */
static void test_power_zero_folding(void) {
    check_equiv("Limit[Sqrt[x - 1]/x, x -> 1]", "0");
}

/* ----------------------------------------------------------------- */
/* Miscellaneous exact cases                                          */
/* ----------------------------------------------------------------- */
static void test_misc(void) {
    check_equiv("Limit[x (-Sqrt[x] + Sqrt[2 + x]), x -> Infinity]", "Infinity");
    check_equiv("Limit[E^(9/x)*(-2 + x) - x, x -> Infinity]", "7");
    check_equiv("Limit[(Tan[x] - x)/x^3, x -> 0]", "1/3");
}

/* Regression set added 2026-04-20 (batch 2).
 * Includes the Factor[(1+t)^(-1/2)] segfault case and eight challenging
 * limits reported from the REPL, covering Csc * Log, (1+sin)^cot forms,
 * ArcTan at infinity, Csc^3 singularity, Log merge at infinity, and
 * Sin/Cos removable singularities. */
static void test_regression_batch2(void) {
    check_equiv("Limit[1/(t*Sqrt[t + 1]) - 1/t, t -> 0]", "-1/2");
    check_equiv("Limit[Csc[Pi*x]*Log[x], x -> 1]", "-1/Pi");
    check_equiv("Limit[(1 + Sin[a x])^Cot[b x], x -> 0]", "E^(a/b)");
    check_equiv("Limit[ArcTan[x^2 - x^4], x -> Infinity]", "-Pi/2");
    check_equiv("Limit[(x - ArcSin[x]) Csc[x]^3, x -> 0]", "-1/6");
    check_equiv("Limit[Cos[x]^Cot[x], x -> 0]", "1");
    check_equiv("Limit[-x + Log[2 + E^x], x -> Infinity]", "0");
    check_equiv("Limit[(Sin[x] - Cos[x])/Cos[2x], x -> Pi/4]", "-1/Sqrt[2]");
    check_equiv("Limit[(Sqrt[x^2 + 4] - Sqrt[8])/(x^2 - 4), x -> 2]", "Sqrt[2]/8");
    /* Radical-ratio post-processing: Sqrt[6]/Sqrt[2] -> Sqrt[3], and the
     * 0/0 Sqrt-denominator path must not emit a spurious Power::infy. */
    check("Limit[Sqrt[x^2 - 9]/Sqrt[2 x - 6], x -> 3]", "Sqrt[3]");
}

/* Regression set added 2026-04-21.
 * Covers a batch of failures reported from the REPL:
 *   - Display normalisation (-1 Infinity -> -Infinity)
 *   - Unknown / discontinuous head refusal (stay unevaluated)
 *   - Even-order pole returning +Infinity rather than ComplexInfinity
 *   - Oscillatory limit returning Indeterminate (not Interval[{-1,1}])
 *   - Direction -> I parsed as complex (stays unevaluated, doesn't error)
 *   - Leaked limit variable in directional-infinity coefficient
 */
static void test_regression_batch3(void) {
    /* -Infinity display: formerly printed as "-1 Infinity". */
    check("Limit[1/x, x -> 0, Direction -> \"FromBelow\"]", "-Infinity");
    check("Limit[-1/(x-2)^2, x -> 2]", "-Infinity");

    /* Even-order pole: two-sided limit is +Infinity, not ComplexInfinity. */
    check("Limit[1/(x-2)^2, x -> 2]", "Infinity");
    check("Limit[1/x^2, x -> 0]", "Infinity");
    /* Odd-order pole keeps the old ComplexInfinity behaviour. */
    check("Limit[1/(x-2)^3, x -> 2]", "ComplexInfinity");

    /* Unknown head stays unevaluated instead of silently substituting. */
    check("Limit[f[x], x -> a]", "Limit[f[x], x -> a]");

    /* Discontinuous heads (Floor, Ceiling, FractionalPart, ...) are never
     * substituted: a two-sided limit through a jump is read from its two
     * sides, here 5 from below and 4 from above. */
    check("Limit[Ceiling[5 - x^2], x -> 1]", "Indeterminate");
    check("Limit[FractionalPart[x^2] Sin[x], x -> 2, Direction -> \"FromBelow\"]",
          "Limit[FractionalPart[x^2] Sin[x], x -> 2, Direction -> \"FromBelow\"]");

    /* Unbounded oscillation -> Indeterminate, not a bounded interval. */
    check("Limit[Sin[1/x], x -> 0]", "Indeterminate");
    check("Limit[Sin[x], x -> Infinity]", "Indeterminate");
    check("Limit[Cos[x], x -> Infinity]", "Indeterminate");

    /* Sin[x]/x at infinity: squeeze to 0. */
    check("Limit[Sin[x]/x, x -> Infinity]", "0");

    /* Series left the limit variable inside a DirectedInfinity coefficient
     * (Log[x]/x at 0). Bail to unevaluated instead. */
    check("Limit[Log[x]/x, x -> 0]", "Limit[Log[x]/x, x -> 0]");

    /* Direction -> I now threads and flips the imaginary part (covered
     * by test_wp9_branch_cuts below). The previous batch-3 assertion
     * pinned the unevaluated fall-through; WP-9 replaces it. */
}

/* ----------------------------------------------------------------- */
/* WP-8 -- Finite-point direct-substitution fast path                 */
/*                                                                    */
/* Numeric limit points where the expression is analytic must resolve */
/* by plain substitution, even when the expression is large enough    */
/* that the Series or L'Hospital layers would spin on it. The two     */
/* tests below each time-bound their own execution indirectly: if     */
/* substitution didn't fire we'd block the test runner indefinitely.  */
/* ----------------------------------------------------------------- */
static void test_wp8_numeric_point_bypass(void) {
    /* Previously hung: Log[1-(Log[Exp[z]/z-1]+Log[z])/z]/z at z=100.
     * Now returns the analytic value via direct substitution. We assert
     * structural equivalence rather than a single canonical string, so
     * printer-formatting changes don't break the test. */
    check_equiv(
        "Limit[Log[1 - (Log[Exp[z]/z - 1] + Log[z])/z]/z, z -> 100]",
        "Log[1 - (Log[100] + Log[-1 + E^100/100])/100]/100");

    /* Trivial analytic-at-numeric-point cases that exercise the new
     * fast path; they used to resolve through the Together path too,
     * but we pin them so a future refactor can't silently drop the
     * short-circuit. */
    check("Limit[Exp[z] + z^3, z -> 2]", "8 + E^2");
    check("Limit[Log[z] + 1/z, z -> 1]", "1");

    /* Sanity: the fast path must NOT short-cut when the denominator
     * actually vanishes at the point. Sin[x]/x at 0 must still give 1
     * through the Series / L'Hospital layers, not 0 via substitution. */
    check("Limit[Sin[x]/x, x -> 0]", "1");
    check("Limit[(1 - Cos[x])/x^2, x -> 0]", "1/2");
}

/* ----------------------------------------------------------------- */
/* WP-2 -- b^x kernel: series inversion with symbolic-Log coefs       */
/*                                                                    */
/* Previously hung inside so_inv because each iteration multiplied    */
/* growing polynomials in Log[a], Log[b], ... and Mathilda's evaluator */
/* did not collapse them to a canonical form. The fix caps the so_inv */
/* iteration count based on total leaf count of input coefficients:   */
/* large symbolic coefficients use a smaller N, so we still get the   */
/* leading Laurent term (enough for Limit) in bounded time.           */
/* ----------------------------------------------------------------- */
static void test_wp2_bx_kernel(void) {
    /* Used to hang; now resolves via Series + so_inv cap. Matches
     * Mathematica's raw output (no auto-Log[25] -> 2 Log[5] fold). */
    check_equiv("Limit[(25^x - 5^x)/(4^x - 2^x), x -> 0]",
                "(Log[25] - Log[5])/(Log[4] - Log[2])");

    /* Classic derivative-definition limit. Unchanged by WP-2 but a
     * useful control that the cap didn't regress the common case. */
    check_equiv("Limit[(a^x - 1)/x, x -> 0]", "Log[a]");
    check_equiv("Limit[(2^x - 1)/x, x -> 0]", "Log[2]");

    /* Two distinct bases in both numerator and denominator was the
     * original hang. */
    check_equiv("Limit[(3^x - 2^x)/(5^x - 2^x), x -> 0]",
                "(Log[3] - Log[2])/(Log[5] - Log[2])");

    /* Pin Series on the problematic shapes so a future tighter cap
     * doesn't silently drop the leading term. */
    check_equiv("Normal[Series[1/(2^x - 3^x), {x, 0, 0}]]",
                "1/((Log[2] - Log[3]) x) - (Log[2]^2 - Log[3]^2)"
                "/(2 (Log[2] - Log[3])^2)");
}

/* ----------------------------------------------------------------- */
/* WP-4 -- Pole-with-sign-disagreement classifier                     */
/*                                                                    */
/* Mathematica's Direction -> Reals specifically asks for the real-   */
/* line answer at a pole. If the two one-sided limits disagree in     */
/* sign (odd-order real pole, Sqrt-type branch singularity, Tan at    */
/* Pi/2) the real-line limit does not exist -> Indeterminate.         */
/*                                                                    */
/* Direction -> Complexes asks for the radial / all-direction answer; */
/* any isolated pole is ComplexInfinity regardless of parity.         */
/*                                                                    */
/* The implicit two-sided default (no Direction option) keeps the old */
/* ComplexInfinity fall-back -- it is the older Mathematica convention */
/* for unqualified two-sided limits on rational functions and our     */
/* internal tests pin it.                                             */
/* ----------------------------------------------------------------- */
static void test_wp4_pole_sign_disagreement(void) {
    /* Tan[x] at Pi/2: two-sided disagreement (+inf vs -inf). */
    check("Limit[Tan[x], x -> Pi/2]",                       "ComplexInfinity");
    check("Limit[Tan[x], x -> Pi/2, Direction -> Reals]",   "Indeterminate");
    check("Limit[Tan[x], x -> Pi/2, Direction -> Complexes]", "ComplexInfinity");
    /* One-sided still goes to the signed-infinity answer. */
    check("Limit[Tan[x], x -> Pi/2, Direction -> \"FromBelow\"]", "Infinity");
    check("Limit[Tan[x], x -> Pi/2, Direction -> \"FromAbove\"]", "-Infinity");

    /* Sqrt branch singularity: Sqrt[x] - 3 at x = 9 hits 0 but only
     * approaches from above on the principal branch. */
    check("Limit[(x - 3)/(Sqrt[x] - 3), x -> 9, Direction -> Reals]",
          "Indeterminate");

    /* Sin[Tan[x]] at Pi/2 Reals: Tan diverges both ways with sign
     * disagreement, so the composed limit is Indeterminate too.
     * Previously returned Interval[{-1, 1}] then Indeterminate via WP-3
     * batch; this test pins the Direction -> Reals path specifically. */
    check("Limit[Sin[Tan[x]], x -> Pi/2, Direction -> Reals]",
          "Indeterminate");

    /* Odd-order rational-function pole: default direction keeps the
     * ComplexInfinity convention, explicit Reals asks for Indeterminate,
     * Complexes says ComplexInfinity. */
    check("Limit[1/(x-2)^3, x -> 2]",                       "ComplexInfinity");
    check("Limit[1/(x-2)^3, x -> 2, Direction -> Reals]",   "Indeterminate");
    check("Limit[1/(x-2)^3, x -> 2, Direction -> Complexes]", "ComplexInfinity");

    /* Even-order pole: both sides agree on +Infinity regardless of the
     * direction-mode interpretation. */
    check("Limit[1/(x-2)^2, x -> 2]",                        "Infinity");
    check("Limit[1/(x-2)^2, x -> 2, Direction -> Reals]",    "Infinity");
    check("Limit[1/(x-2)^2, x -> 2, Direction -> Complexes]", "ComplexInfinity");
}

/* ----------------------------------------------------------------- */
/* WP-1 -- Multivariate path-dependence analyzer                      */
/*                                                                    */
/* Joint limits {x1,...,xn} -> {a1,...,an} run a polar / spherical    */
/* substitution plus a direction-sampling cross-check. The result:    */
/*   - polar r-limit free of angles -> that value;                    */
/*   - polar r-limit depends on angles -> sample axis and diagonal    */
/*     paths; if they all agree return the common value, else         */
/*     Indeterminate.                                                 */
/*                                                                    */
/* The origin-case fast path also scans for any reciprocal subterm    */
/* whose base vanishes at the joint point, which catches 0/0 inside   */
/* ArcTan/Sin/etc. that Mathilda would otherwise fold to 0.            */
/* ----------------------------------------------------------------- */
static void test_wp1_multivariate(void) {
    /* Single-direction collapse: u = x y, so Tan[u]/u -> 1 as u -> 0. */
    check("Limit[Tan[x y]/(x y), {x, y} -> {0, 0}]", "1");

    /* Classic path-dependent origin limit. */
    check("Limit[y/(x + y), {x, y} -> {0, 0}]", "Indeterminate");

    /* Polar r-limit independent of angle. */
    check("Limit[(x^3 + y^3)/(x^2 + y^2), {x, y} -> {0, 0}]", "0");

    /* 0/0 inside ArcTan: without the inner-divide-by-zero scan,
     * Mathilda's ArcTan[0/0] -> ArcTan[0] = 0 fold would produce a
     * spurious finite answer. Sampling gives disagreement. */
    check("Limit[ArcTan[y^2/(x^2 + x^3)], {x, y} -> {0, 0}]",
          "Indeterminate");

    /* 3D spherical. Depends on both theta and phi, diverges between
     * path samples. */
    check("Limit[(x z)/(x^2 + y^2 + z^2), {x, y, z} -> {0, 0, 0}]",
          "Indeterminate");

    /* 2D reduction of the 3D case with y pinned at 0. */
    check("Limit[(x z)/(x^2 + y^2 + z^2) /. y -> 0, {x, z} -> {0, 0}]",
          "Indeterminate");

    /* Joint at infinity: ArcTan[y/x] is path-dependent along the
     * positive orthant (different y/x slopes give different angles). */
    check("Limit[ArcTan[y/x], {x, y} -> {Infinity, Infinity}]",
          "Indeterminate");
    check("Limit[x/y, {x, y} -> {Infinity, Infinity}]",
          "Indeterminate");

    /* Polar limit that IS continuous at origin; should pass through. */
    check("Limit[x y/(x^2 + y^2 + 1), {x, y} -> {0, 0}]", "0");
}

/* ----------------------------------------------------------------- */
/* WP-3 -- Series of x^a at a nonzero finite point                    */
/*                                                                    */
/* Previously `try_factor_power_prefactor` pulled `x^a` out of any    */
/* top-level Times regardless of x0; at x0 = 1 that left the other    */
/* factors to be expanded in isolation, producing 0. Two fixes combine */
/* here:                                                              */
/*   - The prefactor factoring is now gated to x0 = 0 or Infinity.    */
/*   - Apart preprocessing is skipped when the expression has a       */
/*     non-rational power (e.g. x^a), because Mathilda's Apart         */
/*     collapses such inputs to 0.                                    */
/* ----------------------------------------------------------------- */
static void test_wp3_xpow_a_at_nonzero(void) {
    /* The motivating regression. 3 (x^a - a x + a - 1) has a second-order
     * zero at x = 1 with leading coefficient 3 * a(a-1)/2; dividing by
     * (x-1)^2 gives the stated limit. */
    check_equiv("Limit[3 (x^a - a x + a - 1)/(x-1)^2, x -> 1]",
                "3/2 a (a - 1)");

    /* Pin Series at the nonzero point so future regressions don't
     * silently collapse to 0 again. */
    check_equiv("Normal[Series[x^a, {x, 1, 2}]]",
                "1 + a (x - 1) + (1/2) a (a - 1) (x - 1)^2");
    check_equiv("Normal[Series[x^a/(x-1)^2, {x, 1, 0}]]",
                "1/(x - 1)^2 + a/(x - 1) + (1/2) a (a - 1)");
    check_equiv("Normal[Series[x^a (x-1), {x, 1, 2}]]",
                "(x - 1) + a (x - 1)^2");
}

/* ----------------------------------------------------------------- */
/* WP-6 -- Sinh/Cosh/Tanh exponentialisation at infinity              */
/*                                                                    */
/* Rewrites Sinh[z] -> (E^z - E^-z)/2, Cosh[z] -> (E^z + E^-z)/2,     */
/* Tanh[z] -> ratio, then Expand[]s the whole expression. After this  */
/* the term-wise Plus layer catches cancelling Exp[kx] summands that  */
/* the series kernels on Sinh/Cosh themselves couldn't see.           */
/* ----------------------------------------------------------------- */
static void test_wp6_hyperbolic_at_infinity(void) {
    /* The motivating failure: (1 + Sinh[x])/Exp[x] -> 1/2. After the
     * rewrite this expands to 1/2 + E^-x - E^-2x/2, which is a
     * term-wise sum with a finite limit. */
    check("Limit[(1 + Sinh[x])/Exp[x], x -> Infinity]", "1/2");
    check("Limit[Cosh[x]/Exp[x], x -> Infinity]", "1/2");

    /* -Infinity case: Sinh[-x] rewrites to (E^-x - E^x)/2; Expand
     * still sums term-wise to the right value. */
    check("Limit[Cosh[x]/Exp[-x], x -> -Infinity]", "1/2");

    /* Limits at finite points must keep their old behaviour -- we
     * only rewrite at Infinity. Sinh[x] at 0 is 0, Cosh[x] at 0 is 1
     * via Taylor expansion, not the Exp rewrite. */
    check("Limit[Sinh[x], x -> 0]", "0");
    check("Limit[Cosh[x], x -> 0]", "1");
    check("Limit[Sinh[x]/x, x -> 0]", "1");
}

/* ----------------------------------------------------------------- */
/* WP-5 -- Sign-aware envelope / dominant-term at infinity            */
/*                                                                    */
/* A Plus at +/-Infinity where one term strictly dominates (higher    */
/* polynomial growth than everything else) evaluates to that term's   */
/* limit. Bounded oscillators (Sin/Cos/Tanh/ArcTan) count as growth   */
/* exponent 0, so they are absorbed by any positive-degree dominant   */
/* polynomial term.                                                   */
/* ----------------------------------------------------------------- */
static void test_wp5_dominant_term_at_infinity(void) {
    /* Dominant x^2 absorbs x Sin[x^2] (growth 1 * 0 = 1). */
    check("Limit[x^2 + x Sin[x^2], x -> Infinity]", "Infinity");

    /* Dominant x absorbs Sin[x] (bounded). */
    check("Limit[x + Sin[x], x -> Infinity]", "Infinity");
    check("Limit[x - Cos[x], x -> Infinity]", "Infinity");

    /* At -Infinity: dominant x -> -Infinity, Sin[x] is still bounded. */
    check("Limit[x + Sin[x], x -> -Infinity]", "-Infinity");

    /* Two bounded oscillations with no dominant term. This layer abstains,
     * but the oscillatory normal form (limit_osc.c) proves there is no
     * limit: the phases x^2 and x are distinct non-constant polynomials, so
     * their amplitudes cannot cancel, and a surviving oscillation with a
     * finite non-oscillatory part rules out both a finite limit and
     * +/-Infinity. (This assertion used to record the *abstention*.) */
    check("Limit[Sin[x^2] + Cos[x], x -> Infinity]", "Indeterminate");
}

/* ----------------------------------------------------------------- */
/* WP-9 -- Complex-direction branch-cut handling                      */
/*                                                                    */
/* At a branch point on the negative real axis (Sqrt, Log, etc.):     */
/*   Direction -> Reals   keeps the principal-branch value            */
/*   Direction -> I       flips the sign of the imaginary part        */
/*   Direction -> Complexes returns Indeterminate for a branch point  */
/*     whose radial approach gives different values on either side    */
/*     of the cut.                                                    */
/* Limit also threads over a top-level List in its first argument.    */
/* ----------------------------------------------------------------- */
static void test_wp9_branch_cuts(void) {
    /* Sqrt at z = -1. */
    check("Limit[Sqrt[z], z -> -1, Direction -> Reals]",      "I");
    check("Limit[Sqrt[z], z -> -1, Direction -> I]",          "-I");
    check("Limit[Sqrt[z], z -> -1, Direction -> Complexes]",  "Indeterminate");

    /* Log at z = -1. */
    check("Limit[Log[z], z -> -1, Direction -> Reals]",      "I Pi");
    check("Limit[Log[z], z -> -1, Direction -> I]",          "-I Pi");
    check("Limit[Log[z], z -> -1, Direction -> Complexes]",  "Indeterminate");

    /* List threading in the first argument. */
    check("Limit[{Sqrt[z], Log[z]}, z -> -1, Direction -> I]",
          "{-I, -I Pi}");
    check("Limit[{Sqrt[z], Log[z]}, z -> -1, Direction -> Complexes]",
          "{Indeterminate, Indeterminate}");

    /* Direction -> I is the ray x = 2 - I t: 1/(x-2) = I/t -> I Infinity. */
    check("Limit[1/(x-2), x -> 2, Direction -> I]", "I Infinity");
}

/* ----------------------------------------------------------------- */
/* WP-7 -- Gruntz-lite: Log[sum] with dominant summand                */
/*                                                                    */
/* Partial Gruntz implementation: rewrites Log[dom + rest...] at      */
/* +Infinity into Log[dom] + Log[1 + rest/dom] when one summand       */
/* strictly dominates (higher growth_exponent). This unblocks a       */
/* subset of iterated-log limits. Full Hardy-field comparative        */
/* asymptotics (stacked Exp, nested logs with multiple dominance      */
/* levels, Sin[x] + Log[x-a]/Log[E^x-E^a], etc.) remain future work.  */
/* ----------------------------------------------------------------- */
static void test_wp7_gruntz_log_sum(void) {
    /* A direct test of the rewrite: Log[x + Log[x]] at infinity.
     * dom = x, rest = Log[x]. The ratio Log[x]/x -> 0 so the limit of
     * Log[x + Log[x]] - Log[x] = Log[1 + Log[x]/x] -> Log[1] = 0. */
    check_equiv("Limit[Log[x + Log[x]] - Log[x], x -> Infinity]", "0");

    /* A finite non-zero case: Log[x^2 + x] - 2 Log[x]. Rewrite: Log[x]
     * doesn't dominate x^2, so the Log[sum] rewrites with dom = x^2,
     * rest = x, ratio x/x^2 = 1/x -> 0. Log[x^2 + x] -> 2 Log[x], so
     * the difference -> 0. */
    check_equiv("Limit[Log[x^2 + x] - 2 Log[x], x -> Infinity]", "0");
}

/* ----------------------------------------------------------------- */
/* Abs[g(x)] in directional limits                                    */
/*                                                                    */
/* Abs is continuous everywhere but non-differentiable at the kink.   */
/* L'Hospital and Series both fail on Abs[g(x)] near a zero of g and  */
/* would otherwise emit Derivative[1][Abs][a] -- a non-numeric        */
/* symbolic value -- as a "clean" answer. The Abs-rewrite layer       */
/* resolves these by direction:                                       */
/*                                                                    */
/*   FromAbove (x -> a^+):  Abs[g(x)] -> sign(g near a^+) g(x)        */
/*   FromBelow (x -> a^-):  Abs[g(x)] -> sign(g near a^-) g(x)        */
/*                                                                    */
/* For two-sided limits where the one-sided values disagree, the      */
/* genuine answer is Indeterminate. The continuity identity           */
/* Abs[Limit[g]] = Limit[Abs[g]] handles divergent inner limits        */
/* (Abs[Tan[x]] near Pi/2, Abs[1/x] near 0, Abs[Log[x]] near 0+, ...).*/
/* ----------------------------------------------------------------- */
static void test_abs_directional(void) {
    /* The canonical kink: Abs[x]/x at x = 0. Direction -> -1 and +1 use
     * Mathematica's sign convention (-1 = approach from above). */
    check_equiv("Limit[Abs[x]/x, x -> 0, Direction -> -1]", "1");
    check_equiv("Limit[Abs[x]/x, x -> 0, Direction -> 1]", "-1");
    check_equiv("Limit[Abs[x]/x, x -> 0, Direction -> \"FromAbove\"]", "1");
    check_equiv("Limit[Abs[x]/x, x -> 0, Direction -> \"FromBelow\"]", "-1");
    check_equiv("Limit[Abs[x]/x, x -> 0]", "Indeterminate");

    /* Polynomial argument with a zero at the limit point: factor
     * (x-1)(x+1) so the sign of x^2 - 1 changes through x = 1. */
    check_equiv("Limit[Abs[x^2 - 1]/(x - 1), x -> 1, Direction -> -1]", "2");
    check_equiv("Limit[Abs[x^2 - 1]/(x - 1), x -> 1, Direction -> 1]", "-2");
    check_equiv("Limit[Abs[x^2 - 1]/(x - 1), x -> 1]", "Indeterminate");

    /* Linear argument vanishing at a non-zero point. */
    check_equiv("Limit[Abs[x + 1]/(x + 1), x -> -1, Direction -> -1]", "1");
    check_equiv("Limit[Abs[x + 1]/(x + 1), x -> -1, Direction -> 1]", "-1");
    check_equiv("Limit[Abs[x + 1]/(x + 1), x -> -1]", "Indeterminate");

    /* Even-order vanishing: x^2 >= 0 globally so both sides agree. */
    check_equiv("Limit[Abs[x^2]/x^2, x -> 0]", "1");
    check_equiv("Limit[Abs[x^2]/x, x -> 0]", "0");

    /* Cubic kink (odd order vanishing): sides disagree. */
    check_equiv("Limit[Abs[x^3]/x^3, x -> 0, Direction -> -1]", "1");
    check_equiv("Limit[Abs[x^3]/x^3, x -> 0, Direction -> 1]", "-1");
    check_equiv("Limit[Abs[x^3]/x^3, x -> 0]", "Indeterminate");

    /* Trig argument vanishing at the limit point: sign of Sin[x] near 0
     * matches the side. */
    check_equiv("Limit[Abs[Sin[x]]/x, x -> 0, Direction -> -1]", "1");
    check_equiv("Limit[Abs[Sin[x]]/x, x -> 0, Direction -> 1]", "-1");
    check_equiv("Limit[Abs[Sin[x]]/x, x -> 0]", "Indeterminate");

    /* Non-trivial Taylor leading term: Sin[x] - x = -x^3/6 + ... */
    check_equiv("Limit[Abs[Sin[x] - x]/x^3, x -> 0, Direction -> -1]", "1/6");
    check_equiv("Limit[Abs[Sin[x] - x]/x^3, x -> 0, Direction -> 1]", "-1/6");
    check_equiv("Limit[Abs[Sin[x] - x]/x^3, x -> 0]", "Indeterminate");

    /* Even-leading-order argument: Cos[x] - 1 = -x^2/2 + ... is negative
     * on both sides of 0, so Abs[Cos[x] - 1] = 1 - Cos[x] and the limit
     * is unambiguous (no direction split needed). */
    check_equiv("Limit[Abs[Cos[x] - 1]/x^2, x -> 0]", "1/2");
    check_equiv("Limit[Abs[1 - Cos[x]]/x^2, x -> 0]", "1/2");

    /* Exponential-minus-one: leading term is x. */
    check_equiv("Limit[Abs[E^x - 1]/x, x -> 0, Direction -> -1]", "1");
    check_equiv("Limit[Abs[E^x - 1]/x, x -> 0, Direction -> 1]", "-1");
    check_equiv("Limit[Abs[E^(2 x) - 1]/x, x -> 0, Direction -> -1]", "2");
    check_equiv("Limit[Abs[E^(2 x) - 1]/x, x -> 0, Direction -> 1]", "-2");
    check_equiv("Limit[Abs[E^(2 x) - 1]/x, x -> 0]", "Indeterminate");

    /* Sign-cancellation in a sum: Abs[x] + x equals 2x for x>0, 0 for x<0. */
    check_equiv("Limit[(Abs[x] + x)/x, x -> 0, Direction -> -1]", "2");
    check_equiv("Limit[(Abs[x] + x)/x, x -> 0, Direction -> 1]", "0");

    /* x/Abs[x] is the sign function -- one-sided gives ±1, two-sided is
     * the canonical disagreement. */
    check_equiv("Limit[x/Abs[x], x -> 0, Direction -> -1]", "1");
    check_equiv("Limit[x/Abs[x], x -> 0, Direction -> 1]", "-1");
    check_equiv("Limit[x/Abs[x], x -> 0]", "Indeterminate");

    /* Continuity identity Abs[Limit[g]] = Limit[Abs[g]] for divergent
     * inner limits. */
    check_equiv("Limit[Abs[1/x], x -> 0, Direction -> -1]", "Infinity");
    check_equiv("Limit[Abs[1/x], x -> 0, Direction -> 1]", "Infinity");
    check_equiv("Limit[Abs[1/x], x -> 0]", "Infinity");
    check_equiv("Limit[Abs[Tan[x]], x -> Pi/2, Direction -> -1]", "Infinity");
    check_equiv("Limit[Abs[Tan[x]], x -> Pi/2, Direction -> 1]", "Infinity");
    check_equiv("Limit[Abs[Tan[x]], x -> Pi/2]", "Infinity");
    check_equiv("Limit[Abs[Log[x]], x -> 0, Direction -> -1]", "Infinity");

    /* Abs of the limit variable approaching a finite point or infinity
     * stays continuous. */
    check_equiv("Limit[Abs[x], x -> 0]", "0");
    check_equiv("Limit[x Abs[x], x -> 0]", "0");
    check_equiv("Limit[Abs[x]/x, x -> Infinity]", "1");
    check_equiv("Limit[Abs[x]/x, x -> -Infinity]", "-1");

    /* Nested / product Abs: each subterm resolves independently. */
    check_equiv("Limit[Abs[x - 1] Abs[x + 1], x -> 0]", "1");

    /* Bounded oscillator times Abs[x] -- |Sin[1/x]| <= 1 squeezes to 0. */
    check_equiv("Limit[Abs[x] Sin[1/x], x -> 0]", "0");
}

/* ----------------------------------------------------------------- */
/* Special functions with a logarithmic leading-order term            */
/*                                                                    */
/* ExpIntegralEi[x] at x -> 0 has no Taylor series: its Series leading */
/* (x^0) coefficient is EulerGamma + Log[x], which itself diverges.   */
/* The series layer reads that coefficient and recurses on its limit  */
/* (every higher-order term vanishes), giving -Infinity. LogIntegral  */
/* takes the finite value 0 at the origin and must stay 0.            */
/* ----------------------------------------------------------------- */
static void test_special_log_leading(void) {
    check_equiv("Limit[ExpIntegralEi[x], x -> 0]", "-Infinity");
    check_equiv("Limit[LogIntegral[x], x -> 0]",   "0");
    /* The leading coefficient itself, resolved via finite-point
     * single-dominant termwise reduction. */
    check_equiv("Limit[EulerGamma + Log[x], x -> 0]", "-Infinity");
    /* Plain Log baseline (handled by layer_log_of_finite) still works. */
    check_equiv("Limit[Log[x], x -> 0]", "-Infinity");
}

/* ----------------------------------------------------------------- */
/* Method option                                                      */
/*                                                                    */
/* Method -> Automatic (default) runs the full cascade; a named       */
/* method restricts the top-level call to a single strategy group and */
/* leaves Limit unevaluated when that group does not apply.           */
/* ----------------------------------------------------------------- */
static void test_method(void) {
    /* Options[Limit] advertises Method -> Automatic. */
    check("MemberQ[Options[Limit], Method -> Automatic]", "True");

    /* Default is unchanged by the Method plumbing. */
    check("Limit[Sin[x]/x, x -> 0]", "1");
    check("Limit[Sin[x]/x, x -> 0, Method -> Automatic]", "1");

    /* Each named method resolves the shape it is meant for. */
    check("Limit[Sin[x]/x, x -> 0, Method -> \"Series\"]", "1");
    check("Limit[(2 x^2 + 1)/(x^2 + x), x -> Infinity, Method -> \"RationalFunction\"]", "2");
    check("Limit[(x^2 - 1)/(x - 1), x -> 1, Method -> \"Substitution\"]", "2");
    check("Limit[(Exp[x] - 1)/x, x -> 0, Method -> \"LHospital\"]", "1");
    check("Limit[(1 + 1/x)^x, x -> Infinity, Method -> \"Asymptotic\"]", "E");
    check("Limit[Sin[x^2]/x, x -> Infinity, Method -> \"Bounded\"]", "0");

    /* A named method that does not apply to this shape leaves the whole
     * expression unevaluated (the RationalFunction shortcut cannot see a
     * transcendental numerator). */
    check("Limit[Sin[x]/x, x -> 0, Method -> \"RationalFunction\"]",
          "Limit[Sin[x]/x, x -> 0, Method -> \"RationalFunction\"]");

    /* An unrecognised method value is left unevaluated. */
    check("Limit[Sin[x]/x, x -> 0, Method -> \"Bogus\"]",
          "Limit[Sin[x]/x, x -> 0, Method -> \"Bogus\"]");

    /* The restriction is confined to the outermost call: the two-sided
     * probe recurses into one-sided sub-limits that run the full cascade,
     * so Series still resolves the pole at Pi/2. */
    check("Limit[Tan[x], x -> Pi/2, Method -> \"Series\"]", "ComplexInfinity");
}

/* ----------------------------------------------------------------- */
/* Per-method heads: Limit`m[f, x -> a] == Limit[f, x -> a, Method -> m] */
/* ----------------------------------------------------------------- */

static void test_method_heads(void) {
    /* Every Method setting has a head, resolving the shape it is meant for. */
    check("Limit`Automatic[Sin[x]/x, x -> 0]", "1");
    check("Limit`Series[Sin[x]/x, x -> 0]", "1");
    check("Limit`RationalFunction[(2 x^2 + 1)/(x^2 + x), x -> Infinity]", "2");
    check("Limit`Substitution[(x^2 - 1)/(x - 1), x -> 1]", "2");
    check("Limit`LHospital[(Exp[x] - 1)/x, x -> 0]", "1");
    check("Limit`Asymptotic[(1 + 1/x)^x, x -> Infinity]", "E");
    check("Limit`Bounded[Sin[x^2]/x, x -> Infinity]", "0");
    check("Limit`Gruntz[x (E^(1/x) - 1), x -> Infinity]", "1");
    check("Limit`Oscillatory[Sin[x^2] + Cos[x], x -> Infinity]", "Indeterminate");

    /* A head that does not apply leaves the call unevaluated -- the same
     * honest abstention the Method option gives, echoed under the head the
     * user asked for rather than silently falling back to the cascade. */
    check("Limit`RationalFunction[Sin[x]/x, x -> 0]",
          "Limit`RationalFunction[Sin[x]/x, x -> 0]");
    check("Limit`Series[Sin[x^2] + Cos[x], x -> Infinity]",
          "Limit`Series[Cos[x] + Sin[x^2], x -> Infinity]");

    /* Other options are forwarded untouched. */
    check("Limit`Substitution[Abs[x]/x, x -> 0, Direction -> \"FromAbove\"]", "1");
    check("Limit`Substitution[Abs[x]/x, x -> 0, Direction -> \"FromBelow\"]", "-1");

    /* The head names the method, so a Method option is dropped rather than
     * honoured -- otherwise this would be ambiguous. RationalFunction cannot
     * see a transcendental numerator, so a result proves Series ran. */
    check("Limit`Series[Sin[x]/x, x -> 0, Method -> \"RationalFunction\"]", "1");

    /* First-argument list threading survives the rewrite. */
    check("Limit`Series[{Sin[x]/x, (1 - Cos[x])/x^2}, x -> 0]", "{1, 1/2}");

    /* Attributes match Limit's own. */
    check("Attributes[Limit`Series]", "{Protected}");

    /* A non-symbol limit variable must not leak Series::ivar out of the Series
     * layer. Limit does not hold its arguments, so `x = 5` makes the spec
     * `5 -> 0` and ctx->x the integer 5; the layer's Series probe would then be
     * rejected by series_spec_vars_ok, and because the funnel notes a firing even
     * under Quiet[] the message would flip an enclosing Check[] to its failure
     * branch. layer2_series declines silently instead. */
    /* ... but the top-level spec check does: a number is not a limit variable,
     * for a method head as for Limit itself (Limit::ivar, as in the reference). */
    check("Check[Block[{x}, x = 5; Limit`Series[Sin[x]/x, x -> 0]], $Failed]",
          "$Failed");
    /* A number is not a limit variable: Limit::ivar, as in the reference. */
    check("Check[Block[{x}, x = 5; Limit[Sin[x]/x, x -> 0]], $Failed]", "$Failed");

    /* Every head is documented. */
    check("StringLength[Information[\"Limit`Oscillatory\"]] > 80", "True");
    check("StringLength[Information[\"Limit`Gruntz\"]] > 80", "True");
    check("StringLength[Information[\"Limit`Automatic\"]] > 80", "True");
    check("StringLength[Information[\"Limit`Substitution\"]] > 80", "True");
    check("StringLength[Information[\"Limit`RationalFunction\"]] > 80", "True");
    check("StringLength[Information[\"Limit`Asymptotic\"]] > 80", "True");
    check("StringLength[Information[\"Limit`Bounded\"]] > 80", "True");
    check("StringLength[Information[\"Limit`Series\"]] > 80", "True");
    check("StringLength[Information[\"Limit`LHospital\"]] > 80", "True");
}

/* Sqrt[g^2]-family branch phase (v0.6162). Series used to reduce the leading
 * monomial of a fractional power to its principal root -- (x^2)^(1/2) -> x -- and
 * Log[x^2] to 2 Log[x], so Limit[Sqrt[x^2]/x, x -> 0, Direction -> 1] was 1
 * (truth -1) and the two-sided limit 1 (truth Indeterminate). Every expected
 * value below is the reference system's answer for the same input. */
static void test_sqrt_square_branch_phase(void) {
    check_equiv("Limit[Sqrt[x^2]/x, x -> 0, Direction -> 1]", "-1");
    check_equiv("Limit[Sqrt[x^2]/x, x -> 0, Direction -> -1]", "1");
    check_equiv("Limit[Sqrt[x^2]/x, x -> 0]", "Indeterminate");
    check_equiv("Limit[Sqrt[x^2]/x, x -> 0, Direction -> \"FromBelow\"]", "-1");
    check_equiv("Limit[Sqrt[x^2]/x, x -> 0, Direction -> \"FromAbove\"]", "1");
    check_equiv("Limit[Sqrt[x^2]/x, x -> 0, Direction -> Reals]", "Indeterminate");
    check_equiv("Limit[x/Sqrt[x^2], x -> 0, Direction -> 1]", "-1");
    check_equiv("Limit[Sqrt[4*x^2]/x, x -> 0, Direction -> 1]", "-2");
    check_equiv("Limit[Sqrt[x^2 + x^3]/x, x -> 0, Direction -> 1]", "-1");
    check_equiv("Limit[Sqrt[x^2 + x^3]/x, x -> 0, Direction -> -1]", "1");
    check_equiv("Limit[Sqrt[x^2 + x^4]/x, x -> 0]", "Indeterminate");
    check_equiv("Limit[Sqrt[1 - Cos[x]]/x, x -> 0, Direction -> 1]", "-(1/Sqrt[2])");
    check_equiv("Limit[Sqrt[1 - Cos[x]]/x, x -> 0, Direction -> -1]", "1/Sqrt[2]");
    check_equiv("Limit[Sqrt[1 - Cos[x]]/x, x -> 0]", "Indeterminate");
    check_equiv("Limit[Sqrt[Sin[x]^2]/x, x -> 0, Direction -> 1]", "-1");
    check_equiv("Limit[Sqrt[Sin[x]^2]/Sin[x], x -> 0, Direction -> \"FromAbove\"]", "1");
    check_equiv("Limit[Sqrt[x^4]/x^2, x -> 0]", "1");
    check_equiv("Limit[Sqrt[x^6]/x^3, x -> 0, Direction -> 1]", "-1");
    check_equiv("Limit[(x^3)^(1/3)/x, x -> 0, Direction -> 1]", "-(-1)^(1/3)");
    check_equiv("Limit[(x^2)^(1/3)/x^(2/3), x -> 0, Direction -> 1]", "-(-1)^(1/3)");
    check_equiv("Limit[(x^4)^(1/4)/x, x -> 0, Direction -> 1]", "-1");
    check_equiv("Limit[(x^4 + x^5)^(1/4)/x, x -> 0, Direction -> 1]", "-1");
    check_equiv("Limit[Sqrt[(x - 1)^2]/(x - 1), x -> 1, Direction -> 1]", "-1");
    check_equiv("Limit[Sqrt[(x - 1)^2]/(x - 1), x -> 1, Direction -> -1]", "1");
    check_equiv("Limit[Sqrt[(x - 1)^2]/(x - 1), x -> 1]", "Indeterminate");
    check_equiv("Limit[Sqrt[x^2 - 2*x + 1]/(x - 1), x -> 1, Direction -> 1]", "-1");
    check_equiv("Limit[Sqrt[(x + 2)^2]/(x + 2), x -> -2, Direction -> \"FromBelow\"]", "-1");
    check_equiv("Limit[(Sqrt[x^2] + x)/x, x -> 0, Direction -> 1]", "0");
    check_equiv("Limit[(Sqrt[x^2] + x)/x, x -> 0, Direction -> -1]", "2");
    check_equiv("Limit[Sqrt[x^2]/Sin[x], x -> 0, Direction -> 1]", "-1");
    check_equiv("Limit[Sqrt[x^2]/Tan[2*x], x -> 0, Direction -> 1]", "-1/2");
    check_equiv("Limit[Sqrt[x^2]*(Exp[x]/x), x -> 0, Direction -> 1]", "-1");
    check_equiv("Limit[Sqrt[x^2]/(x + x^2), x -> 0, Direction -> 1]", "-1");
    check_equiv("Limit[Sqrt[x^2]/x^2, x -> 0, Direction -> 1]", "Infinity");
    check_equiv("Limit[x*(Sqrt[x^2]/x^2), x -> 0, Direction -> -1]", "1");
    check_equiv("Limit[Sqrt[x^2], x -> 0, Direction -> 1]", "0");
    check_equiv("Limit[Sqrt[x^2]/x, x -> 2]", "1");
    check_equiv("Limit[Sqrt[x^2]/x, x -> -3]", "-1");
    check_equiv("Limit[Sqrt[x^2]/x, x -> Infinity]", "1");
    check_equiv("Limit[Sqrt[x^2]/x, x -> -Infinity]", "-1");
    check_equiv("Limit[Sqrt[x^2 + 1]/x, x -> -Infinity]", "-1");
    check_equiv("Limit[Sqrt[-x]/Sqrt[x], x -> 0, Direction -> -1]", "I");
    check_equiv("Limit[(1 - Cos[x])^(3/2)/x^3, x -> 0, Direction -> 1]", "-1/2*1/Sqrt[2]");
    check_equiv("Limit[x + Log[x^2]/2 - Log[x], x -> 0, Direction -> 1]", "(-I)*Pi");
    check_equiv("Limit[Log[x^2]/2 - Log[x], x -> 0, Direction -> -1]", "0");
    check_equiv("Limit[Log[x^2] - 2*Log[x], x -> 0]", "Indeterminate");
    check_equiv("Limit[Log[x^2]/Log[x], x -> 0]", "2");
    check_equiv("Limit[x*Log[x^2], x -> 0]", "0");
    check_equiv("Limit[Log[-x] - Log[x], x -> 0, Direction -> 1]", "(-I)*Pi");
    check_equiv("Limit[Exp[Log[x^2]/2]/x, x -> 0, Direction -> 1]", "-1");
    check_equiv("Limit[(x^2)^x, x -> 0, Direction -> 1]", "1");
    check_equiv("Limit[Sqrt[x^2]^x, x -> 0, Direction -> 1]", "1");
    check_equiv("Limit[x^x, x -> 0, Direction -> -1]", "1");
    check_equiv("Limit[(Sqrt[x^2] - Sin[x])/x, x -> 0, Direction -> 1]", "-2");
}
/* Limit stress set around branch phases (v0.6162): odd/even roots of powers,
 * Log of a vanishing argument, shifted and symbolic points, products with a
 * jump (ArcTan[1/x] Sqrt[x^2]/x), x in an exponent, nested radicals, +-Infinity.
 * Every expected value is the reference system's answer for the same input;
 * it exposed the ArcTan/ArcCot/ArcTanh/ArcCoth half-Pi constant reading only the
 * sign of the leading coefficient, never the side of the point. */
static void test_limit_branch_stress(void) {
    check_equiv("Limit[(Sqrt[x^2] - x)/x^2, x -> 0, Direction -> -1]", "0");
    check_equiv("Limit[(Sqrt[x^2] - x)/x, x -> 0, Direction -> 1]", "-2");
    check_equiv("Limit[(Sqrt[x^2 + x^4] - Sqrt[x^2])/x^3, x -> 0, Direction -> 1]", "-1/2");
    check_equiv("Limit[Sqrt[x^2 + x^4]/Sin[x], x -> 0, Direction -> \"FromBelow\"]", "-1");
    check_equiv("Limit[Sqrt[1 - Cos[2*x]]/Sin[x], x -> 0, Direction -> 1]", "-Sqrt[2]");
    check_equiv("Limit[Sqrt[1 - Cos[2*x]]/Sin[x], x -> 0]", "Indeterminate");
    check_equiv("Limit[Sqrt[x^2*(1 + x)]/x, x -> 0, Direction -> 1]", "-1");
    check_equiv("Limit[Sqrt[x^4 + x^6]/x^2, x -> 0]", "1");
    check_equiv("Limit[(x^6)^(1/3)/x^2, x -> 0, Direction -> 1]", "1");
    check_equiv("Limit[(x^3)^(2/3)/x^2, x -> 0, Direction -> 1]", "(-1)^(2/3)");
    check_equiv("Limit[(x^5)^(1/5)/x, x -> 0, Direction -> 1]", "-(-1)^(1/5)");
    check_equiv("Limit[(x^4)^(3/4)/x^3, x -> 0, Direction -> 1]", "-1");
    check_equiv("Limit[(x^4)^(3/4)/x^3, x -> 0]", "Indeterminate");
    check_equiv("Limit[Sqrt[Sin[x]^2]/Tan[x], x -> 0, Direction -> 1]", "-1");
    check_equiv("Limit[Sqrt[Sin[x]^2]/Tan[x], x -> Pi, Direction -> 1]", "-1");
    check_equiv("Limit[Sqrt[Sin[x]^2]/Tan[x], x -> Pi, Direction -> -1]", "1");
    check_equiv("Limit[Sqrt[(x - 2)^2]/(x^2 - 4), x -> 2, Direction -> 1]", "-1/4");
    check_equiv("Limit[Sqrt[(x - 2)^2]/(x^2 - 4), x -> 2]", "Indeterminate");
    check_equiv("Limit[Sqrt[x^2 - 2*x + 1]/(1 - x), x -> 1, Direction -> -1]", "-1");
    check_equiv("Limit[Sqrt[(x - a)^2]/(x - a), x -> a, Direction -> 1]", "-1");
    check_equiv("Limit[Sqrt[(x - a)^2]/(x - a), x -> a, Direction -> -1]", "1");
    check_equiv("Limit[Sqrt[x^2]*Log[x^2], x -> 0]", "0");
    check_equiv("Limit[x*(Log[x^2]/Sqrt[x^2]), x -> 0, Direction -> 1]", "Infinity");
    check_equiv("Limit[Log[x^2]/Log[x^4], x -> 0]", "1/2");
    check_equiv("Limit[Log[-x], x -> 0, Direction -> 1]", "-Infinity");
    check_equiv("Limit[Log[-x]/Log[x], x -> 0, Direction -> -1]", "1");
    check_equiv("Limit[x*Log[-x], x -> 0, Direction -> 1]", "0");
    check_equiv("Limit[Log[x^2] - Log[x], x -> 0, Direction -> 1]", "-Infinity");
    check_equiv("Limit[Log[Sin[x]^2] - 2*Log[x], x -> 0, Direction -> -1]", "0");
    check("Simplify[Limit[Log[1 - Cos[x]] - Log[x^2], x -> 0] + Log[2]]", "0");   /* = -Log[2] */
    check_equiv("Limit[(x^2)^(1/x), x -> 0, Direction -> -1]", "0");
    check_equiv("Limit[(1 + Sqrt[x^2])^(1/x), x -> 0, Direction -> 1]", "E^(-1)");
    check_equiv("Limit[(1 + Sqrt[x^2])^(1/x), x -> 0, Direction -> -1]", "E");
    check_equiv("Limit[(1 + Sqrt[x^2])^(1/x), x -> 0]", "Indeterminate");
    check_equiv("Limit[Exp[Sqrt[x^2]/x], x -> 0, Direction -> 1]", "E^(-1)");
    check_equiv("Limit[Sin[Sqrt[x^2]]/x, x -> 0, Direction -> 1]", "-1");
    check_equiv("Limit[ArcTan[1/x]*(Sqrt[x^2]/x), x -> 0, Direction -> 1]", "Pi/2");
    check_equiv("Limit[(Sqrt[x^2] - Sin[x])/x^3, x -> 0, Direction -> -1]", "1/6");
    check_equiv("Limit[(Exp[Sqrt[x^2]] - 1)/x, x -> 0, Direction -> 1]", "-1");
    check_equiv("Limit[(Exp[Sqrt[x^2]] - 1)/x, x -> 0]", "Indeterminate");
    check_equiv("Limit[Sqrt[x^2 + x] - Sqrt[x^2 - x], x -> -Infinity]", "-1");
    check_equiv("Limit[Sqrt[x^2 + x] + x, x -> -Infinity]", "-1/2");
    check_equiv("Limit[x + Sqrt[x^2 + 2*x], x -> -Infinity]", "-1");
    check_equiv("Limit[(x^3)^(1/3)/x, x -> -Infinity]", "-(-1)^(1/3)");
    check_equiv("Limit[Sqrt[x^4 + x]/x^2, x -> -Infinity]", "1");
    check_equiv("Limit[x*(Sqrt[x^2 + 1] - Sqrt[x^2]), x -> -Infinity]", "-1/2");
    check_equiv("Limit[Sqrt[x + Sqrt[x^2]]/Sqrt[x], x -> 0, Direction -> -1]", "Sqrt[2]");
    check_equiv("Limit[Sqrt[1 + Sqrt[x^2]] - 1, x -> 0]", "0");
    check_equiv("Limit[(Sqrt[1 + Sqrt[x^2]] - 1)/x, x -> 0, Direction -> 1]", "-1/2");
    check_equiv("Limit[Sqrt[x^2*Sin[x]^2]/x^2, x -> 0]", "1");
}

/* A dominant summand needs an EXACT growth exponent: (1 - x)/x^2 is bounded
 * by x but decays like 1/x, so it does not dominate 1 in Log[1 + (1 - x)/x^2];
 * splitting there wrapped by 2 Pi I. */
static void test_limit_dominant_exact_growth(void) {
    check("Limit[3/32 (Log[1 + x + x^2] - Log[1 - x + x^2]), x -> Infinity]", "0");
    check("Limit[2 Log[1 + x + x^2] - 2 Log[1 - x + x^2], x -> Infinity]", "0");
    check("Limit[(1 + x^3)/(1 + x^2) - x^2, x -> Infinity]", "-Infinity");
    check("Limit[Log[x^3 + x] - 3 Log[x], x -> Infinity]", "0");
}


/* Limits of quotients whose two sides cancel to a high order, resolved from
 * leading terms (limit_leadterm.c).  With F(y) = Tan[Sin[y]] - Sin[Tan[y]]
 * ~ y^7/30 and G(x) = Sinh[x] - Sin[x] ~ x^3/3, F(G(x)) ~ (1/30)(1/3)^7 x^21
 * and G(F(x)) ~ (1/3)(1/30)^3 x^21. */
static void test_limit_high_order_cancellation(void) {
    check("Limit[(Tan[Sin[x]] - Sin[Tan[x]])/x^7, x -> 0]", "1/30");
    check("Limit[(Tan[Sin[Sinh[x] - Sin[x]]] - Sin[Tan[Sinh[x] - Sin[x]]])/x^21, x -> 0]",
          "1/65610");
    check("Limit[(Tan[Sin[Sinh[x] - Sin[x]]] - Sin[Tan[Sinh[x] - Sin[x]]])/"
          "(Sinh[Tan[Sin[x]] - Sin[Tan[x]]] - Sin[Tan[Sin[x]] - Sin[Tan[x]]]), x -> 0]",
          "100/81");
    /* The same at a nonzero point: x -> 1 with the inner argument x - 1. */
    check("Limit[(Tan[Sin[x - 1]] - Sin[Tan[x - 1]])/(x - 1)^7, x -> 1]", "1/30");
    /* A vanishing quotient and an identically cancelled numerator. */
    check("Limit[(Tan[Sin[x]] - Sin[Tan[x]])/x^6, x -> 0]", "0");
    check("Limit[(Sin[Sinh[x]]^2 + Cos[Sinh[x]]^2 - 1)/x^5, x -> 0]", "0");
    /* The composition rule needs the inner argument to vanish: here it tends
     * to 1, and the limit is the derivative Cos[1]. */
    check("Limit[(Sin[1 + x] - Sin[1])/x, x -> 0]", "Cos[1]");
    /* Genuine oscillation at a finite point still reaches the oscillatory
     * layer (its phase 1/x diverges). */
    check("Limit[x Sin[1/x], x -> 0]", "0");
}

/* A composed branch-point expansion with the side unknown holds on the
 * x > a sheet only.  For 0 < z < 1, 2 ArcTanh[1 - 2 z] = Log[(1 - z)/z], so
 * 2 ArcTanh[1 - 2 z] - Log[1 - z] = -Log[z] -> 0; for z > 1 both terms carry
 * I Pi and cancel to the same real -Log[z].  The one-sheet value 2 I Pi was
 * returned from below. */
static void test_limit_branch_sheet_per_side(void) {
    check("Limit[2 ArcTanh[1 - 2 z] - Log[1 - z], z -> 1, Direction -> \"FromBelow\"]", "0");
    check("Limit[2 ArcTanh[1 - 2 z] - Log[1 - z], z -> 1, Direction -> \"FromAbove\"]", "0");
    check("Limit[2 ArcTanh[1 - 2 z] - Log[1 - z], z -> 1]", "0");
    /* Log[x - 1] - Log[1 - x]: for x > 1, Log[1 - x] = Log[x - 1] + I Pi, so
     * -I Pi from above; for x < 1, Log[x - 1] = Log[1 - x] + I Pi, so I Pi
     * from below. */
    check("Limit[Log[x - 1] - Log[1 - x], x -> 1, Direction -> \"FromAbove\"]", "-I Pi");
    check("Limit[Log[x - 1] - Log[1 - x], x -> 1, Direction -> \"FromBelow\"]", "I Pi");
}

/* ISSAC '97 problem 7: f, g signed sums of twelve 3-fold compositions of
 * Sin/Tan/Sinh/Tanh with f ~ a x^15, a = 7769/3274425 and g ~ b x^11,
 * b = 4/63, so f(g(x))/g(f(x)) -> a b^15/(b a^11). */
static void test_limit_issac97_p7(void) {
    check("Module[{f, g}, "
          "f[x_] = Tan[Tanh[Sin[x]]] + Tanh[Sin[Tan[x]]] + Sin[Tan[Tanh[x]]] - Tan[Sin[Tanh[x]]] - "
          "Sin[Tanh[Tan[x]]] - Tanh[Tan[Sin[x]]] - Tan[Sinh[Tanh[x]]] - Sinh[Tanh[Tan[x]]] - "
          "Tanh[Tan[Sinh[x]]] + Tan[Tanh[Sinh[x]]] + Tanh[Sinh[Tan[x]]] + Sinh[Tan[Tanh[x]]]; "
          "g[x_] = Sinh[Tanh[Sin[x]]] + Tanh[Sin[Sinh[x]]] + Sin[Sinh[Tanh[x]]] - Sinh[Sin[Tanh[x]]] - "
          "Sin[Tanh[Sinh[x]]] - Tanh[Sinh[Sin[x]]] - Tan[Sinh[Sin[x]]] - Sinh[Sin[Tan[x]]] - "
          "Sin[Tan[Sinh[x]]] + Tan[Sin[Sinh[x]]] + Sin[Sinh[Tan[x]]] + Sinh[Tan[Sin[x]]]; "
          "Limit[f[g[x]]/g[f[x]], x -> 0] === "
          "(7769/3274425) (4/63)^15/((4/63) (7769/3274425)^11)]",
          "True");
}

/* Deep cancellations of the ISSAC '97 holdout family 7, each pinned on a
 * family with a closed form derived by hand (and confirmed with mpmath at 40
 * digits at a sample point 1e-15 / 1e8 from the limit). */

/* log Gamma(1+x) = -gamma x + Sum_{k>=2} (-1)^k zeta(k) x^k/k: the Series
 * coefficient PolyGamma[2, 1]/6 + Zeta[3]/3 at x^3 is an unnormalised zero,
 * and reading it as the leading term gave ComplexInfinity. */
static void test_limit_loggamma_taylor_cancellation(void) {
    check("Limit[(LogGamma[1 + x] + EulerGamma x - Zeta[2] x^2/2 + Zeta[3] x^3/3)/x^4, x -> 0]",
          "1/360 Pi^4");
    check("PossibleZeroQ[Limit[(LogGamma[1 + x] + EulerGamma x - Zeta[2] x^2/2 + "
          "Zeta[3] x^3/3 - Zeta[4] x^4/4)/x^5, x -> 0] + Zeta[5]/5]", "True");
}

/* zeta(s) = 1/(s-1) + Sum_k (-1)^k gamma_k (s-1)^k/k!, through a composed
 * argument (1 + 1/n at n -> Infinity). */
static void test_limit_zeta_laurent_stieltjes(void) {
    check("Limit[n (Zeta[1 + 1/n] - n - EulerGamma), n -> Infinity]", "-StieltjesGamma[1]");
    check("Limit[(Zeta[x] - 1/(x - 1) - EulerGamma)/(x - 1), x -> 1]", "-StieltjesGamma[1]");
    check("Limit[n^2 (Zeta[1 + 1/n] - n - EulerGamma + StieltjesGamma[1]/n), n -> Infinity]",
          "1/2 StieltjesGamma[2]");
    check("NumericQ[-StieltjesGamma[1]]", "True");
}

/* x^(x^x) = x Exp[(x^x - 1) Log[x]], x^x - 1 = x Log[x] + ...: the Gruntz
 * rewrite moved an exponential up into a power of another dummy (a NULL
 * exponent and a crash), and its leading coefficient vanished only after
 * the log scale was restored. */
static void test_limit_power_tower_at_zero(void) {
    check("Limit[(x^(x^x) - x)/(x^2 Log[x]^2), x -> 0, Direction -> \"FromAbove\"]", "1");
    check("Limit[(x^(x^x) - x)/(x^2 Log[x]^2), x -> 0, Direction -> \"FromAbove\", "
          "Method -> \"Gruntz\"]", "1");
    check("Limit[(x^(x^x) - x)/(x^2 Log[x]), x -> 0, Direction -> \"FromAbove\"]", "-Infinity");
}

/* H_n = Log[n] + gamma + 1/(2n) - 1/(12 n^2) + 1/(120 n^4) - ... and
 * H_n^(2) = Pi^2/6 - 1/n + ... */
static void test_limit_harmonic_asymptotics(void) {
    check("Limit[n^2 (HarmonicNumber[n] - Log[n] - EulerGamma - 1/(2 n)), n -> Infinity]", "-1/12");
    check("Limit[n^4 (HarmonicNumber[n] - Log[n] - EulerGamma - 1/(2 n) + 1/(12 n^2)), "
          "n -> Infinity]", "1/120");
    check("Limit[HarmonicNumber[2 n] - HarmonicNumber[n], n -> Infinity]", "Log[2]");
    check("Limit[n (HarmonicNumber[n, 2] - Pi^2/6), n -> Infinity]", "-1");
}

/* Special-function leading terms with the remainder carried: where the
 * expression cancels the leading term the dropped correction is the answer
 * (each of these read 0 or +-Infinity with the bare leading term). */
static void test_limit_asymptotic_remainder(void) {
    /* Sqrt[Pi] x E^(x^2) Erfc[x] = Sum (-1)^m (2m-1)!!/(2 x^2)^m */
    check("Limit[x^6 (Sqrt[Pi] x Exp[x^2] Erfc[x] - 1 + 1/(2 x^2) - 3/(4 x^4)), x -> Infinity]",
          "-15/8");
    check("Limit[x^6 (Sqrt[Pi] x Exp[x^2] Erfc[x] - 1 + 1/(2 x^2) - 3/(4 x^4)), x -> Infinity, "
          "Method -> \"Gruntz\"]", "-15/8");
    check("Limit[x^2 (Sqrt[Pi] x Exp[x^2] Erfc[x] - 1), x -> Infinity]", "-1/2");
    check("Limit[x Exp[x^2] Erfc[x], x -> Infinity]", "1/Sqrt[Pi]");
    /* Stirling: Gamma[x] = Sqrt[2 Pi] x^(x - 1/2) E^-x (1 + 1/(12 x) + ...) */
    check("Limit[x (Gamma[x] Exp[x] x^(1/2 - x)/Sqrt[2 Pi] - 1), x -> Infinity]", "1/12");
    check("Limit[Gamma[x] Exp[x] x^(1/2 - x), x -> Infinity]", "Sqrt[2 Pi]");
    /* Gamma[A]/Gamma[B] ~ A^(A - B), not x^(A - B) */
    check("Limit[Gamma[2 x + 1]/Gamma[2 x]/x, x -> Infinity]", "2");
    check("Limit[x (Gamma[x + 1/2]/(Gamma[x] Sqrt[x]) - 1), x -> Infinity]", "-1/8");
    /* E^x x Gamma[0, x] = 1 - 1/x + 2/x^2 - ... */
    check("Limit[x (x Gamma[0, x] Exp[x] - 1), x -> Infinity]", "-1");
    /* Hurwitz zeta: q^(1-s)/(s-1) + q^(-s)/2 + s q^(-s-1)/12 + ... */
    check("Limit[x^(3/2) Zeta[3/2, x] - 2 x, x -> Infinity]", "1/2");
    /* BesselJ[1, x] = x/2 - x^3/16 + ... */
    check("Limit[(BesselJ[1, x] - x/2)/x^3, x -> 0, Direction -> \"FromAbove\"]", "-1/16");
}

/* 2 J_1(sin x) and sin(2 J_1(x)) agree through x^5; the power mean
 * (((a^x + b^x + c^x)/3)^(1/x) - (abc)^(1/3))/x -> (abc)^(1/3) Var(log)/2. */
static void test_limit_composed_cancellation(void) {
    check("Limit[(2 BesselJ[1, Sin[x]] - Sin[2 BesselJ[1, x]])/x^7, x -> 0]", "-13/5760");
    check("PossibleZeroQ[Limit[(((2^x + 3^x)/2)^(1/x) - Sqrt[6])/x, x -> 0] - "
          "Sqrt[6] Log[3/2]^2/8]", "True");
    check("Module[{L = {Log[2], Log[3], Log[5]}, m}, m = Total[L]/3; "
          "PossibleZeroQ[Limit[(((2^x + 3^x + 5^x)/3)^(1/x) - 30^(1/3))/x, x -> 0] - "
          "30^(1/3) Total[(L - m)^2]/6]]", "True");
}

/* Ei / Ci / Chi on their cut, reached from off the axis: each is a Log plus
 * an entire function, so it jumps by 2 I Pi across the negative axis like
 * Log, and Ei's value ON the cut is the real mean of the two sides.
 * Substituting the point read that mean (Ei) or the upper side (Ci, Chi)
 * from either direction. */
static void test_limit_log_type_special_cut(void) {
    check("Limit[ExpIntegralEi[-1 + I x], x -> 0, Direction -> \"FromAbove\"]",
          "I Pi + ExpIntegralEi[-1]");
    check("Limit[ExpIntegralEi[-1 + I x], x -> 0, Direction -> \"FromBelow\"]",
          "-I Pi + ExpIntegralEi[-1]");
    check("Limit[ExpIntegralEi[-1 + I x], x -> 0]", "Indeterminate");
    check("Limit[ExpIntegralEi[-1 + x], x -> 0, Direction -> \"FromAbove\"]",
          "ExpIntegralEi[-1]");          /* real near the point: on the cut */
    check("Limit[CosIntegral[-1 - I x], x -> 0, Direction -> \"FromBelow\"]",
          "I Pi + CosIntegral[1]");
    check("Limit[CosIntegral[-1 - I x], x -> 0, Direction -> \"FromAbove\"]",
          "-I Pi + CosIntegral[1]");
    check("Limit[CoshIntegral[-1 - I x], x -> 0, Direction -> \"FromAbove\"]",
          "-I Pi + CoshIntegral[1]");
}

/* A parametric power at a zero of its base: substitution leaves the husk
 * 0^p, which Together dropped (x^(1 - a)/(a - 1) + c -> c), and Gamma[s, 0]
 * evaluates to Gamma[s], right only for Re s > 0. */
static void test_limit_parametric_zero_power(void) {
    check("Limit[x^(1 - a)/(a - 1) + c, x -> 0, Direction -> \"FromAbove\", "
          "Assumptions -> 1 < a < 3]", "Infinity");
    check("Limit[x^(3 - a) + c, x -> 0, Direction -> \"FromAbove\", "
          "Assumptions -> 1 < a < 3]", "c");
    check("Limit[Gamma[-1/2, x] - 2 x^(-1/2), x -> 0, Direction -> \"FromAbove\"]",
          "-2 Sqrt[Pi]");
    check("Limit[Gamma[-a, x] - x^(-a)/a, x -> 0, Direction -> \"FromAbove\", "
          "Assumptions -> 0 < a < 1]", "Gamma[-a]");
    check("Limit[Gamma[a, x], x -> 0, Direction -> \"FromAbove\", Assumptions -> a > 0]",
          "Gamma[a]");
}

/* A Puiseux argument at Infinity under a special function (the boundary
 * value of a Carlson-reduced elliptic antiderivative) closes through Series'
 * outer-Taylor composition; a numeric constant factor is taken out before the
 * cascade, so c ArcTan[R/Sqrt[P]] folds like the bare call (was 7 s in the
 * Series layers) and a proven nonexistence or infinity keeps its form. */
static void test_limit_puiseux_special_and_numeric_factor(void) {
    check("Limit[Sqrt[z] EllipticF[ArcSin[Sqrt[(12 - 9 I)/(z - 1)]], 7/25 + 24 I/25], "
          "z -> Infinity]", "Sqrt[12 - 9*I]");
    check("Limit[EllipticF[ArcSin[Sqrt[2/(z - 1)]], 1/2], z -> Infinity]", "0");
    check("Limit[-ArcTan[z^2/Sqrt[z^3 + 1]]/(90 Sqrt[6]), z -> Infinity]", "-Pi/(180 Sqrt[6])");
    check("Limit[3 Sin[z], z -> Infinity]", "Indeterminate");
    check("Limit[2 I z, z -> Infinity]", "I Infinity");
    check("Limit[-2 Sin[x]/x, x -> 0]", "-2");
    check("Limit[a Sin[x]/x, x -> 0]", "a");
    /* The factored limit is built by evaluation, so I x^2 -> I Infinity
     * arrives as Times[I, Infinity] (what DirectedInfinity[I] evaluates to);
     * the incomplete-Gamma asymptotic reads that direction too. */
    check("Limit[I Gamma[-1, I x^2], x -> Infinity]", "0");
    check("Limit[(I Gamma[-1, I x^2] - I Gamma[-1, -I x^2])/4, x -> Infinity]", "0");
    check("Integrate[(1 - Cos[x^2])/x^3, {x, 0, Infinity}]", "1/4 Pi");
}

/* #151: a constant 0 or infinity raised to an x-dependent power is locally
 * constant (0 / ComplexInfinity / Infinity by the sign of Re of the
 * exponent), and an infinite constant times g(x) is the infinity in
 * direction Sign[g].  The cascade read 0^t as Exp[t Log[0]] and Series as
 * 1 - Infinity t + ..., so every one of these was 1 (or 0 / Infinity). */
static void test_limit_degenerate_constant_power(void) {
    check("Limit[0^t, t -> 0]", "Indeterminate");
    check("Limit[0^t, t -> 0, Direction -> -1]", "0");
    check("Limit[0^t, t -> 0, Direction -> 1]", "ComplexInfinity");
    check("Limit[0^t, t -> 0, Direction -> \"FromAbove\"]", "0");
    check("Limit[0^t, t -> 0, Direction -> \"FromBelow\"]", "ComplexInfinity");
    check("Limit[0^t, t -> 0, Direction -> Reals]", "Indeterminate");
    check("Limit[0^t, t -> 0, Direction -> Complexes]", "Indeterminate");
    check("Limit[0^t, t -> Infinity]", "0");
    check("Limit[0^t, t -> -Infinity]", "ComplexInfinity");
    check("Limit[0^t, t -> -1]", "ComplexInfinity");
    check("Limit[0^t, t -> 1]", "0");
    check("Limit[0^(t^2), t -> 0]", "0");
    check("Limit[0^(-t^2), t -> 0]", "ComplexInfinity");
    check("Limit[0^(I t), t -> 0]", "Indeterminate");
    check("Limit[0^Abs[t], t -> 0]", "0");
    check("Limit[0^(1/t), t -> 0]", "Indeterminate");
    check("Limit[0^(1/t), t -> 0, Direction -> 1]", "ComplexInfinity");
    check("Limit[0^(1/t), t -> Infinity]", "0");
    check("Limit[0^Sin[t], t -> 0, Direction -> 1]", "ComplexInfinity");
    check("Limit[0^t + 1, t -> 0, Direction -> -1]", "1");
    check("Limit[0^t Sin[t], t -> 0]", "Indeterminate");
    check("Limit[(0^t)^2, t -> 0, Direction -> -1]", "0");
    check("Limit[Log[0^t], t -> 0, Direction -> -1]", "-Infinity");
    check("Limit[0.^t, t -> 0, Direction -> -1]", "0.0");
    check("Limit[Infinity^t, t -> 0]", "Indeterminate");
    check("Limit[Infinity^t, t -> 0, Direction -> -1]", "Infinity");
    check("Limit[Infinity^t, t -> 0, Direction -> 1]", "0");
    check("Limit[ComplexInfinity^t, t -> 0]", "Indeterminate");
    check("Limit[Exp[t Log[0]], t -> 0]", "Indeterminate");
    check("Limit[Exp[t Log[0]], t -> 0, Direction -> -1]", "0");
    check("Limit[t Infinity, t -> 0, Direction -> -1]", "Infinity");
    check("Limit[t Infinity, t -> 0, Direction -> 1]", "-Infinity");
    /* A parameter exponent limit: the generic value c^e0; an undecided sign
     * at a zero of the exponent stays unevaluated; an assumption decides. */
    check("Limit[0^(x + y), x -> 0]", "0^y");
    check("Limit[Limit[0^(x + y), x -> 0], y -> 0]", "Indeterminate");
    check("Limit[0^(a t), t -> 0]", "Limit[0^(a t), t -> 0]");
    check("Limit[0^(a t), t -> 0, Direction -> -1, Assumptions -> a > 0]", "0");
    /* Complex approach: along the ray, or every direction. */
    check("Limit[0^(t^2), t -> 0, Direction -> I]", "ComplexInfinity");
    check("Limit[0^(t^2), t -> 0, Direction -> Complexes]", "Indeterminate");
    check("Limit[0^(t - 1), t -> 0, Direction -> Complexes]", "ComplexInfinity");
    /* Series has no expansion for a constant degenerate base. */
    check("Series[0^t, {t, 0, 3}]", "Series[0^t, {t, 0, 3}]");
    /* Unchanged: x-dependent bases still go through the log reduction. */
    check("Limit[t^t, t -> 0, Direction -> -1]", "1");
    check("Limit[t^(1/t), t -> 0, Direction -> -1]", "0");
    check("Limit[(1 + 1/x)^x, x -> Infinity]", "E");
    check("Limit[(-1)^t, t -> 0]", "1");
    /* b(x)^(+-Infinity): locally 0 / Infinity / ComplexInfinity by |b| vs 1. */
    check("Limit[(1 + x)^Infinity, x -> 0]", "Indeterminate");
    check("Limit[(1 + x)^Infinity, x -> 0, Direction -> -1]", "Infinity");
    check("Limit[(1 + x)^Infinity, x -> 0, Direction -> 1]", "0");
    check("Limit[(1 + x^2)^Infinity, x -> 0]", "Infinity");
    check("Limit[(1/2 + x)^Infinity, x -> 0]", "0");
}

/* A log tending to an infinity off the real axis: the modulus decides
 * (ComplexInfinity / 0), or, with a purely imaginary direction and a
 * convergent real part, the phase winds and no limit exists.  The log/
 * polynomial merge no longer combines non-real summands. */
static void test_limit_complex_constant_base_at_infinity(void) {
    check("Limit[(-2)^t, t -> Infinity]", "ComplexInfinity");
    check("Limit[(-2)^t, t -> -Infinity]", "0");
    check("Limit[(-1/2)^t, t -> -Infinity]", "ComplexInfinity");
    check("Limit[(1 + I)^t, t -> Infinity]", "ComplexInfinity");
    check("Limit[(-1)^t, t -> Infinity]", "Indeterminate");
    check("Limit[I^t, t -> Infinity]", "Indeterminate");
    check("Limit[(I/2)^t, t -> Infinity]", "0");
    check("Limit[(-1)^x x, x -> Infinity]", "ComplexInfinity");
    check("Limit[x E^(I Pi x), x -> Infinity]", "ComplexInfinity");
    check("Limit[(-1)^x/x, x -> Infinity]", "0");
    check("Limit[(-1/2)^x x, x -> Infinity]", "0");
    check("Limit[(-2)^x/x, x -> Infinity]", "ComplexInfinity");
    check("Limit[-x + Log[2 + E^x], x -> Infinity]", "0");
}

/* The polar form reads the angle generically; a coordinate hyperplane on
 * which f is a different function (x^y is 0^y on x = 0) must agree. */
static void test_limit_multivariate_axis_restriction(void) {
    check("Limit[x^y, {x, y} -> {0, 0}]", "Indeterminate");
    check("Limit[(x^2 + y^2)^(x^2 y^2), {x, y} -> {0, 0}]", "1");
    check("Limit[Sin[x y]/(x y), {x, y} -> {0, 0}]", "1");
    check("Limit[x y/(x^2 + y^2), {x, y} -> {0, 0}]", "Indeterminate");
    check("Limit[x^2 y/(x^2 + y^2), {x, y} -> {0, 0}]", "0");
}

/* #279: the limit of the partial sums of a series is the series (the
 * variable only in the iterator bounds; a lower bound -> -Infinity, Product,
 * and a partial sum inside a Plus / Times with a finite value); incomplete
 * Gamma of large order; pFq with lower parameters -> Infinity. */
static void test_limit_partial_sums(void) {
    check("Limit[Sum[1/n!, {n, 0, k}], k -> Infinity]", "E");
    check("Limit[Sum[1/(n!)^2, {n, 0, k}], k -> Infinity]", "BesselI[0, 2]");
    check("Limit[Sum[(-1)^n/(2 n + 1), {n, 0, k}], k -> Infinity]", "1/4 Pi");
    check("Limit[Sum[(-1)^n/(2 n)!, {n, 0, k}], k -> Infinity]", "Cos[1]");
    check("Limit[Sum[1/n!, {n, 0, 2 k}], k -> Infinity]", "E");
    check("Limit[Sum[1/n^3, {n, 1, k^2}], k -> Infinity]", "Zeta[3]");
    check("Limit[Sum[1/(n^2 + 1), {n, -k, k}], k -> Infinity]", "Pi Coth[Pi]");
    check("Limit[Sum[(-1)^n/(2 n + 1), {n, 0, 1/x}], x -> 0, Direction -> \"FromAbove\"]", "1/4 Pi");
    check("Limit[Sum[2^n/n!, {n, 0, k}] k/(k + 1), k -> Infinity]", "E^2");
    check("Limit[Sum[1/n!, {n, 0, k}] - 1/k, k -> Infinity]", "E");
    check("Limit[Product[1 - 1/(n + 1)^2, {n, 1, k}], k -> Infinity]", "1/2");
    /* The finite product now closes (Pochhammer[1 - I, k] Pochhammer[1 + I, k]/k!^2),
     * so the limit is 1/(Gamma[1 - I] Gamma[1 + I]) -- Sinh[Pi]/Pi by the
     * reflection formula, which nothing applies automatically yet. */
    check("Limit[Product[1 + 1/n^2, {n, 1, k}], k -> Infinity]", "1/(Gamma[1 - I] Gamma[1 + I])");
    check("Chop[N[Limit[Product[1 + 1/n^2, {n, 1, k}], k -> Infinity] - Sinh[Pi]/Pi, 40], 10^-35]", "0");
    /* the cancelling k (s_k - S) is not taken apart */
    check("Limit[k (Sum[1/n^2, {n, 1, k}] - Pi^2/6), k -> Infinity]", "-1");
    check("Limit[Gamma[k + 1, 1]/Gamma[k + 1], k -> Infinity]", "1");
    check("Limit[E Gamma[k + 1, 1]/k!, k -> Infinity]", "E");
    check("Limit[HypergeometricPFQ[{1}, {3/2 + k, 2 + k}, -1/4], k -> Infinity]", "1");
    /* a partial sum the rule cannot resolve keeps its iterator intact */
    check("Limit[Sum[f[n], {n, 1, k}], k -> Infinity]", "Limit[Sum[f[n], {n, 1, k}], k -> Infinity]");
}

/* Adversarial review 2026-12-29, Limit W1/W2/W11: Direction -> d is the ray
 * x = a - d t, t -> 0+ (no conjugation of a real limit); Complexes is every
 * direction (rays that disagree -> Indeterminate, agreement only with a
 * uniformity certificate); the point ComplexInfinity is x = 1/w, w -> 0 over
 * Complexes.  Truths: substitute the ray and read the one-sided limit, e.g.
 * Log[-1 + I t] -> I Pi, Exp[-1/(-I t)^2] = Exp[1/t^2] -> Infinity. */
static void test_review_complex_direction(void) {
    check("Limit[I + x, x -> 0, Direction -> I]", "I");
    check("Limit[Exp[I x], x -> 1, Direction -> I]", "E^I");
    check("Limit[x, x -> I, Direction -> -I]", "I");
    check("Limit[Log[x], x -> -1, Direction -> -I]", "I Pi");
    check("Limit[Sqrt[x], x -> -1, Direction -> -I]", "I");
    check("Limit[Sqrt[x], x -> -4, Direction -> I]", "-2*I");
    check("Limit[Sqrt[x], x -> -4, Direction -> 2 I]", "-2*I");
    check("Limit[Exp[-1/x^2], x -> 0, Direction -> I]", "Infinity");
    check("Limit[Abs[x]/x, x -> 0, Direction -> I]", "I");
    check("Limit[Log[x] - Log[-x], x -> 0, Direction -> I]", "-I Pi");
    check("Limit[Sqrt[x]/Sqrt[-x], x -> 0, Direction -> -I]", "I");
    check("Limit[Log[x], x -> -1, Direction -> 1 - I]", "I Pi");
    check("Limit[x^2, x -> 3, Direction -> 2]", "9");
    check("Limit[1/x, x -> 0, Direction -> 2]", "-Infinity");
    check("Limit[x + I, x -> 0, Direction -> Complexes]", "I");
    check("Limit[Exp[I x], x -> 1, Direction -> Complexes]", "E^I");
    check("Limit[Exp[-1/x^2], x -> 0, Direction -> Complexes]", "Indeterminate");
    check("Limit[Exp[1/x], x -> 0, Direction -> \"Complexes\"]", "Indeterminate");
    check("Limit[Sin[x]/x, x -> 0, Direction -> Complexes]", "1");
    check("Limit[x Log[x], x -> 0, Direction -> Complexes]", "0");
    /* All eight rays see the same side of the cut of Sqrt[-1 + x^8]; not a
     * proof (the side changes between the rays), so it stays unevaluated. */
    check("Limit[Sqrt[-1 + x^8], x -> 0, Direction -> Complexes]",
          "Limit[Sqrt[-1 + x^8], x -> 0, Direction -> Complexes]");
    check("Limit[(x^2 + 1)/(2 x^2 + 3), x -> ComplexInfinity]", "1/2");
    check("Limit[x^3/(x^2 + 1), x -> ComplexInfinity]", "ComplexInfinity");
    check("Limit[Exp[x], x -> ComplexInfinity]", "Indeterminate");
}

/* The input stays unevaluated (head Limit): undecided, never a guess. */
static void check_held(const char* input) {
    Expr* e = parse_expression(input);
    ASSERT_MSG(e != NULL, "Failed to parse: %s", input);
    Expr* v = evaluate(e);
    char* got = expr_to_string(v);
    ASSERT_MSG(v->type == EXPR_FUNCTION && v->data.function.head->type == EXPR_SYMBOL &&
               strcmp(v->data.function.head->data.symbol.name, "Limit") == 0,
               "Expected %s to stay unevaluated, got %s", input, got);
    free(got);
    expr_free(v);
    expr_free(e);
}

/* Multivariate limits are certified or refuted, never sampled (adversarial
 * review 2026-12-29, W6 follow-up).  A value needs a proof over a whole
 * punctured neighbourhood: continuity; a squeeze |f| <= (-> 0) x bounded;
 * a norm majorant uniform in the direction (|x| <= rho, x^2 + y^2 >= rho^2,
 * |Sin u| <= |u|, S >= one term of S); a radial or removable reduction;
 * first-order replacements (Sin[u] -> u for u -> 0).  Indeterminate needs
 * two paths with provably different limits.  Truths by hand:
 * |x y Sin[1/x]| <= |x y|; |x^2 y^2/(x^2 + y^4)| <= y^2; |x^2 y z|/(x^4 +
 * y^2 + z^2) <= |z|/2; x^5 y/(x^10 + y^2) is 1/2 on y = x^5 and 0 on
 * y = 0; x/(x + y^2) at infinity is 1/2 on y = Sqrt[x] and 0 on y = x;
 * x y at {0, Infinity} is c on y = c/x; Floor[x + y] is 0 on x = y > 0 and
 * -1 on x = y < 0.  Sin[x]/Sin[y] was 0 (x -> 0 substituted first). */
static void test_limit_multivariate_certification(void) {
    /* squeeze by a bounded factor (previously Indeterminate: wrong) */
    check("Limit[x y Sin[1/x], {x, y} -> {0, 0}]", "0");
    check("Limit[x^2 Sin[1/y], {x, y} -> {0, 0}]", "0");
    check("Limit[x^2 y/(x^2 + y^2) Cos[1/(x y)], {x, y} -> {0, 0}]", "0");
    check("Limit[y Sin[1/x] + x Sin[1/y], {x, y} -> {0, 0}]", "0");
    check("Limit[Sqrt[x^2 + y^2] Sin[1/(x y)], {x, y} -> {0, 0}]", "0");
    check("Limit[Sin[x y Sin[1/x]], {x, y} -> {0, 0}]", "0");
    check("Limit[(x y)^(1/3) Sin[1/x], {x, y} -> {0, 0}]", "0");
    check("Limit[x^2 y^2/(x^2 + y^4) Sin[1/x], {x, y} -> {0, 0}]", "0");
    check("Limit[x^3/(x^2 + y^2) Sin[1/y], {x, y} -> {0, 0}]", "0");
    check("Limit[(x^2 + y^2) Cos[1/z], {x, y, z} -> {0, 0, 0}]", "0");
    check("Limit[(x - 1)^2 (y - 2) Sin[1/(x - 1)], {x, y} -> {1, 2}]", "0");
    /* norm majorants, radial and removable reductions */
    check("Limit[(x^2 + y^2) Log[x^2 + y^2], {x, y} -> {0, 0}]", "0");
    check("Limit[x Log[x^2 + y^2], {x, y} -> {0, 0}]", "0");
    check("Limit[x y/Sqrt[x^2 + y^2], {x, y} -> {0, 0}]", "0");
    check("Limit[Sin[x] Sin[y]/Sqrt[x^2 + y^2], {x, y} -> {0, 0}]", "0");
    check("Limit[x y/(Abs[x] + Abs[y]), {x, y} -> {0, 0}]", "0");
    check("Limit[x^2 y z/(x^4 + y^2 + z^2), {x, y, z} -> {0, 0, 0}]", "0");
    check("Limit[x y z w/(x^2 + y^2 + z^2 + w^2), {x, y, z, w} -> {0, 0, 0, 0}]", "0");
    check("Limit[Log[1 + x^2 + y^2]/(x^2 + y^2), {x, y} -> {0, 0}]", "1");
    check("Limit[Sin[x + y]/(x + y), {x, y} -> {0, 0}]", "1");
    check("Limit[Sin[x^2 + y]/(x^2 + y), {x, y} -> {0, 0}]", "1");
    check("Limit[Sin[x^2 y]/(x y), {x, y} -> {0, 0}]", "0");
    check("Limit[x y/(Sin[x] Sin[y]), {x, y} -> {0, 0}]", "1");
    check("Limit[(Exp[x y] - 1)/x, {x, y} -> {0, 0}]", "0");
    check("Limit[(x^2 + y^2)^(x^2 y^2), {x, y} -> {0, 0}]", "1");
    /* divergence, proved */
    check("Limit[1/(x^2 + y^4), {x, y} -> {0, 0}]", "Infinity");
    check("Limit[-1/(x^4 + y^2), {x, y} -> {0, 0}]", "-Infinity");
    check("Limit[(Abs[x] + Abs[y])/(x^2 + y^2), {x, y} -> {0, 0}]", "Infinity");
    check("Limit[(x^2 + y^2)/(x + y), {x, y} -> {Infinity, Infinity}]", "Infinity");
    /* infinite and mixed points (x -> 1/x^2) */
    check("Limit[Sin[x y]/(x + y), {x, y} -> {Infinity, Infinity}]", "0");
    check("Limit[x Exp[-y], {x, y} -> {0, Infinity}]", "0");
    check("Limit[x/(x + y), {x, y} -> {1, Infinity}]", "0");
    check("Limit[x/(x + y^2), {x, y} -> {Infinity, Infinity}]", "Indeterminate");
    check("Limit[x^2/(x^2 + y), {x, y} -> {Infinity, Infinity}]", "Indeterminate");
    check("Limit[x y, {x, y} -> {0, Infinity}]", "Indeterminate");
    check("Limit[x y/(1 + x^2 y^2), {x, y} -> {Infinity, 0}]", "Indeterminate");
    /* refutation along Newton-polygon curves */
    check("Limit[x^5 y/(x^10 + y^2), {x, y} -> {0, 0}]", "Indeterminate");
    check("Limit[x^5 y/(x^10 + y^2) Exp[x], {x, y} -> {0, 0}]", "Indeterminate");
    check("Limit[Sin[x^2 y]/(x^4 + y^2), {x, y} -> {0, 0}]", "Indeterminate");
    check("Limit[(Exp[x] - 1 - x) y/(x^4 + y^2), {x, y} -> {0, 0}]", "Indeterminate");
    check("Limit[((x - 1) (y - 2))/((x - 1)^2 + (y - 2)^2), {x, y} -> {1, 2}]", "Indeterminate");
    check("Limit[x^2 y/(x^4 + y^2 + z^2 + w^2), {x, y, z, w} -> {0, 0, 0, 0}]", "Indeterminate");
    check("Limit[x^2/(x^2 + y^2 + z^2 + w^2 + v^2), {x, y, z, w, v} -> {0, 0, 0, 0, 0}]",
          "Indeterminate");
    /* no continuity through a discontinuous head or a reciprocal at 0 */
    check("Limit[Floor[x + y], {x, y} -> {0, 0}]", "Indeterminate");
    check("Limit[Sign[x y], {x, y} -> {0, 0}]", "Indeterminate");
    check("Limit[Sin[x]/Sin[y], {x, y} -> {0, 0}]", "Indeterminate");
    check("Limit[x Csc[y], {x, y} -> {0, 0}]", "Indeterminate");
    /* neither certified nor refuted: held */
    check_held("Limit[(Sin[x] - Sin[y])/(x - y), {x, y} -> {0, 0}]");
    check_held("Limit[x Exp[-x y], {x, y} -> {Infinity, Infinity}]");
    check_held("Limit[Log[x]/y, {x, y} -> {Infinity, Infinity}]");
}

/* Adversarial review 2026-12-29, Limit W3-W10, W12-W14, H1/H2.  Truths
 * derived by hand: on a real approach the variable is real (Re[x] = x),
 * |c^h| = |c|^h for real h, so Abs[2^n/n]^(1/n) -> 2 and Abs[x^n/n]^(1/n)
 * -> Abs[x]; (x^n)^(1/n) -> Abs[x], not x (the phase Arg[x^n]/n -> 0), so
 * the old answer x was wrong and the limit is now held.  Wrong values that
 * are now held: L'Hospital on an oscillating derivative ratio (x/(x +
 * Sin[x]) -> 1 by squeeze, not an Interval), squeeze with a negative-power
 * bound (1/(x Sin[x] + 1/x) = x at x = k Pi), Gruntz on Sec/Csc of a
 * divergent argument (poles accumulate) and on Gamma at -Infinity. */
static void test_review_limit_batch2(void) {
    check("Limit[Re[x]/x, x -> Infinity]", "1");
    check("Limit[Exp[Re[x]]/x, x -> Infinity]", "Infinity");
    check("Limit[Conjugate[x]/x, x -> Infinity]", "1");
    check("Limit[Exp[Re[x]/x], x -> Infinity]", "E");
    check("Limit[Im[x]/x, x -> 0]", "0");
    check("Limit[Conjugate[z]/z, z -> 0]", "1");
    check("Limit[Abs[2^x]/x, x -> Infinity]", "Infinity");
    check("Limit[Abs[2^n]^(1/n), n -> Infinity]", "2");
    check("Limit[Abs[(-2)^x]^(1/x), x -> Infinity]", "2");
    check("Limit[Abs[Exp[-x^2]]^(1/x), x -> Infinity]", "0");
    check_equiv("Limit[Abs[x!]^(1/x)/x, x -> Infinity]", "1/E");
    check("Limit[Abs[x^n/n]^(1/n), n -> Infinity]", "Abs[x]");
    check("Limit[Abs[2^n/n]^(1/n), n -> Infinity]", "2");
    check("Limit[Abs[(1/3)^n/n]^(1/n), n -> Infinity]", "1/3");
    check("Limit[Abs[2^n/n]^(2/n), n -> Infinity]", "4");
    check("Limit[Abs[x^(2 n)/n]^(1/n), n -> Infinity]", "Abs[x]^2");
    check_held("Limit[Log[x^n]/n, n -> Infinity]");
    check("Limit[Sqrt[4 + (-1/2)^n], n -> Infinity]", "2");
    /* multivariate: curves tangent to a zero direction of the denominator */
    check("Limit[x^2 y/(x^4 + y^2), {x, y} -> {0, 0}]", "Indeterminate");
    check("Limit[x y^2/(x^2 + y^4), {x, y} -> {0, 0}]", "Indeterminate");
    check("Limit[x y^3/(x^2 + y^6), {x, y} -> {0, 0}]", "Indeterminate");
    check("Limit[x^2 y^3/(x^4 + y^6), {x, y} -> {0, 0}]", "Indeterminate");
    check("Limit[x^2 y^2/(x^2 y^2 + (x - y)^2), {x, y} -> {0, 0}]", "Indeterminate");
    check("Limit[x y^2/(x^2 + y^2), {x, y} -> {0, 0}]", "0");
    check("Limit[(x^3 + y^3)/(x^2 + y^2), {x, y} -> {0, 0}]", "0");
    check("Limit[Sin[x y]/(x y), {x, y} -> {0, 0}]", "1");
    check("Limit[(x^2 - y^2)/(x - y), {x, y} -> {1, 1}]", "2");
    /* L'Hospital, squeeze, Gruntz validity */
    /* quotient rule after dividing by the dominant summand of D (not
     * L'Hospital, whose ratio 1/(1 + Cos[x]) has no limit) */
    check("Limit[x/(x + Sin[x]), x -> Infinity]", "1");
    check("Limit[(x + Sin[x])/(x - Sin[x]), x -> Infinity]", "1");
    check("Limit[(x^2 + Sin[x])/(x^2 + Cos[x]), x -> Infinity, Method -> \"Asymptotic\"]", "1");
    check("Limit[x^2/(x + Sin[x]), x -> Infinity]", "Infinity");
    check("Limit[Sin[x]/(x + Cos[x]), x -> Infinity]", "0");
    check("Limit[1/(x Sin[x] + 1/x), x -> Infinity]", "Indeterminate");
    /* the substituted quotient before any differentiation is f's range
     * enclosure, the bounded-oscillation answer */
    check("Limit[1/(2 + Sin[x]), x -> Infinity]", "Interval[{1/3, 1}]");
    check("Limit[Cos[x]/(2 + Sin[x]), x -> Infinity]", "Interval[{-1, 1}]");
    /* a positive constant lower bound still squeezes: |2 + Sin[x]| >= 1 */
    check("Limit[1/(x (2 + Sin[x])), x -> Infinity]", "0");
    /* a bounded prefactor with no limit times a vanishing series */
    check("Limit[Abs[Sin[x]]/x, x -> Infinity]", "0");
    check("Limit[x Abs[Sin[1/x]], x -> 0]", "0");
    check("Limit[x/(x^2 Sin[x]^2 + 1), x -> Infinity]", "Indeterminate");
    check("Limit[Exp[-x] Sec[x], x -> Infinity]", "Indeterminate");
    check("Limit[Exp[-x]/Sin[x], x -> Infinity]", "Indeterminate");
    check("Limit[Exp[-x] Tan[x]^2, x -> Infinity]", "Indeterminate");
    check_held("Limit[Gamma[-x] Exp[-x^2], x -> Infinity]");
    check("Limit[Exp[-x] Sin[x], x -> Infinity]", "0");
    check("Limit[Exp[x] (Sin[x] + 1)/x, x -> Infinity]", "Indeterminate");
    check_held("Limit[Exp[x] (Sin[x] + 1)/x, x -> Infinity, Method -> \"Bounded\"]");
    /* inverse functions on their cut, approached from a side */
    check_equiv("Limit[ArcTan[2 I + x], x -> 0, Direction -> \"FromBelow\"]", "-Pi/2 + I Log[3]/2");
    check_equiv("Limit[ArcTan[2 I + x], x -> 0, Direction -> \"FromAbove\"]", "Pi/2 + I Log[3]/2");
    check_equiv("Limit[ArcTanh[2 + I x], x -> 0, Direction -> \"FromBelow\"]", "Log[3]/2 - I Pi/2");
    /* -I Log[2 I - I Sqrt[3]] = Pi/2 + I Log[2 + Sqrt[3]] = 1.5708 + 1.31696 I,
     * which is N[ArcSin[2 + 10^-8 I]]. */
    check_equiv("Limit[ArcSin[x], x -> 2, Direction -> -I]", "Pi/2 - I Log[7 - 4 Sqrt[3]]/2");
    check("Limit[ArcTan[x], x -> I]", "I Infinity");
    check("Limit[DiracDelta[x], x -> 0, Direction -> \"FromAbove\"]", "0");
    check("Limit[DiracDelta[x - 1], x -> 1]", "0");
    /* Arg of a real function is Pi (1 - Sign[g])/2 off its zeros */
    check("Limit[Arg[x], x -> 0, Direction -> \"FromBelow\"]", "Pi");
    check("Limit[Arg[1 - x^2], x -> 1, Direction -> \"FromAbove\"]", "Pi");
    check("Limit[Fibonacci[n + 1]/Fibonacci[n], n -> Infinity]", "GoldenRatio");
    /* huge powers: no expansion */
    check("Limit[(1 + x)^(10^6)/(1 + 10^6 x), x -> 0]", "1");
    check("Limit[(1 + x)^100000/x, x -> Infinity]", "Infinity");
}

/* Follow-up campaign 2026-12-30: ArcCosh and the reciprocal inverse heads on
 * their cut, Arg at a zero, oscillation sampling at Infinity, and a power
 * whose exponent vanishes.  Every value was checked against N at a point
 * 10^-12 off the cut. */
static void test_limit_cut_arg_osc_followup(void) {
    /* ArcCosh: cut x < 1 on the real axis */
    check_equiv("Limit[ArcCosh[-2 + I x], x -> 0, Direction -> \"FromBelow\"]", "Log[2 + Sqrt[3]] - I Pi");
    check_equiv("Limit[ArcCosh[-2 + I x], x -> 0, Direction -> \"FromAbove\"]", "Log[2 + Sqrt[3]] + I Pi");
    check("Limit[ArcCosh[-2 + I x], x -> 0]", "Indeterminate");
    check_equiv("Limit[ArcCosh[1/2 + I x], x -> 0, Direction -> \"FromBelow\"]", "-I Pi/3");
    check_equiv("Limit[ArcCosh[-1 + I x], x -> 0, Direction -> \"FromBelow\"]", "-I Pi");
    check("Limit[ArcCosh[x], x -> -2]", "ArcCosh[-2]");
    /* reciprocal heads, through their base head at 1/z */
    check_equiv("Limit[ArcSech[2 + I x], x -> 0, Direction -> \"FromAbove\"]", "-I Pi/3");
    check_equiv("Limit[ArcSech[-2 + I x], x -> 0, Direction -> \"FromAbove\"]", "-2 I Pi/3");
    check_equiv("Limit[ArcCoth[1/2 + I x], x -> 0, Direction -> \"FromAbove\"]", "Log[3]/2 - I Pi/2");
    check_equiv("Limit[ArcCsc[1/2 + I x], x -> 0, Direction -> \"FromBelow\"]", "Pi/2 - I Log[7 - 4 Sqrt[3]]/2");
    check_equiv("Limit[ArcSec[1/2 + I x], x -> 0, Direction -> \"FromAbove\"]", "I Log[7 + 4 Sqrt[3]]/2");
    check_equiv("Limit[ArcCsch[I/2 + x], x -> 0, Direction -> \"FromAbove\"]", "Log[7 + 4 Sqrt[3]]/2 - I Pi/2");
    check_equiv("Limit[ArcCot[I/2 + x], x -> 0, Direction -> \"FromBelow\"]", "-Pi/2 - I Log[3]/2");
    /* Log of a nested square root on the Log's cut */
    check_equiv("Limit[Log[-3 + Sqrt[1 + I x]], x -> 0, Direction -> \"FromBelow\"]", "Log[2] - I Pi");
    check_equiv("Limit[Log[-2 - Sqrt[4 + I x]], x -> 0, Direction -> \"FromAbove\"]", "Log[4] - I Pi");
    check_equiv("Limit[Log[-2 + Sqrt[-1 + I x] Sqrt[-3 + I x]], x -> 0, Direction -> \"FromBelow\"]", "Log[2 + Sqrt[3]] - I Pi");
    /* Arg is not analytic: no Derivative[1][Arg] answers */
    check_held("Limit[Sin[Arg[1 + I x]/2]/x, x -> 0, Direction -> \"FromAbove\"]");
    /* Arg at a zero of its argument */
    check("Limit[Arg[x], x -> 0]", "Indeterminate");
    check("Limit[Arg[x], x -> 0, Direction -> Reals]", "Indeterminate");
    check_equiv("Limit[Arg[x], x -> 0, Direction -> I]", "-Pi/2");
    check_equiv("Limit[Arg[x], x -> 0, Direction -> -I]", "Pi/2");
    check_equiv("Limit[Arg[x], x -> 0, Direction -> 1 + I]", "-3 Pi/4");
    check("Limit[Arg[x^2], x -> 0]", "0");
    check_equiv("Limit[Arg[x + I x^2], x -> 0, Direction -> \"FromBelow\"]", "Pi");
    check_equiv("Limit[Arg[-x - I x^2], x -> 0, Direction -> \"FromAbove\"]", "-Pi");
    check_equiv("Limit[Arg[x^3 - I x^2], x -> 0]", "-Pi/2");
    check("Limit[Sign[x], x -> 0]", "Indeterminate");
    check("Limit[x Sign[x], x -> 0]", "0");
    /* no limit at Infinity, proved along phase sequences */
    check("Limit[Log[Abs[Sin[x]]]/x, x -> Infinity]", "Indeterminate");
    check("Limit[Exp[-x] Tan[x], x -> Infinity]", "Indeterminate");
    check("Limit[Exp[-x]/(1 + Sin[x]), x -> Infinity]", "Indeterminate");
    check("Limit[Exp[-x] Sec[x], x -> -Infinity]", "Indeterminate");
    check("Limit[Sec[x]/x, x -> Infinity]", "Indeterminate");
    check("Limit[Exp[-x] Sec[Sqrt[x]], x -> Infinity]", "Indeterminate");
    check("Limit[Sin[x]/x, x -> Infinity]", "0");
    check("Limit[x/(x + Sin[x]), x -> Infinity]", "1");
    check_held("Limit[Gamma[-x] Exp[-x^2], x -> Infinity]");
    /* g^h with h -> 0 is Abs[g]^h in the limit */
    check("Limit[(x^n)^(1/n), n -> Infinity]", "Abs[x]");
    check("Limit[(x^n/n)^(1/n), n -> Infinity]", "Abs[x]");
    check_equiv("Limit[(x^(2 n))^(1/n), n -> Infinity]", "Abs[x]^2");
    check("Limit[((-2)^n)^(1/n), n -> Infinity]", "2");
    check("Limit[(2^n)^(1/n), n -> Infinity]", "2");
}

/* Issue #322: the remainder of an alternating Taylor partial sum,
 * (-1)^k Pi^(2k+3) HypergeometricPFQ[{1}, {k + 5/2, k + 2}, -Pi^2/4]/(2k+3)!,
 * tends to 0 (a unimodular factor times a vanishing product). */
static void test_limit_issue_322_alternating_partial_sums(void) {
    check("Limit[Sum[(-1)^n Pi^(2 n + 1)/(2 n + 1)!, {n, 0, k}], k -> Infinity]", "0");
    check("Limit[Sum[(-1)^n Pi^(2 n)/(2 n)!, {n, 0, k}], k -> Infinity]", "-1");
    check("Limit[Sum[(-1)^n 2^(2 n)/(2 n)!, {n, 0, k}], k -> Infinity]", "Cos[2]");
    check("Limit[Sum[(-1)^n/(2 n + 1)!, {n, 0, k}], k -> Infinity]", "Sin[1]");
    check_equiv("Limit[Sum[(-1)^n 3^n/n!, {n, 0, k}], k -> Infinity]", "E^(-3)");
    check_equiv("Limit[Sum[2^(2 n)/(2 n)!, {n, 0, k}], k -> Infinity]", "E^2/2 + E^(-2)/2");
    check("Limit[Sum[2^n/n!, {n, 0, k}], k -> Infinity]", "E^2");
    check("Limit[(-1)^k Pi^(3 + 2 k)/(2 k + 3)!, k -> Infinity]", "0");
    check("Limit[-1 + (-1)^k Pi^(2 + 2 k)/(2 k + 2)!, k -> Infinity]", "-1");
    check("Limit[E^(I k)/k, k -> Infinity]", "0");
    check("Limit[(-1)^k, k -> Infinity]", "Indeterminate");
}

/* Issue #321: regularized incomplete Gamma / Beta of a growing parameter. */
static void test_limit_issue_321_regularized_gamma(void) {
    check("Limit[GammaRegularized[k, 1], k -> Infinity]", "1");
    check("Limit[Sum[1/(n - 1)!, {n, 1, k}], k -> Infinity]", "E");
    check("Limit[GammaRegularized[k + 1/2, -3], k -> Infinity]", "1");
    check("Limit[GammaRegularized[k, I], k -> Infinity]", "1");
    check("Limit[GammaRegularized[k, 0, 2], k -> Infinity]", "0");
    check("Limit[k (1 - GammaRegularized[k, 1]), k -> Infinity]", "0");
    check_equiv("Limit[GammaRegularized[k, k], k -> Infinity]", "1/2");
    check("Limit[GammaRegularized[k, k/2], k -> Infinity]", "1");
    check("Limit[GammaRegularized[k, 2 k], k -> Infinity]", "0");
    check_equiv("Limit[GammaRegularized[k, k + Sqrt[k]], k -> Infinity]", "Erfc[1/Sqrt[2]]/2");
    check("Limit[Gamma[k, Sqrt[k]]/Gamma[k], k -> Infinity]", "1");
    check("Limit[Gamma[k, 1]/Gamma[k], k -> Infinity]", "1");
    check("Limit[BetaRegularized[1/2, k, 3], k -> Infinity]", "0");
    check("Limit[BetaRegularized[1/2, 3, k], k -> Infinity]", "1");
    /* no rate for the central-limit value: an additive use stays held */
    check_held("Limit[k (1 - GammaRegularized[k, k]), k -> Infinity]");
}

int main(void) {
    symtab_init();
    core_init();
    TEST(test_review_complex_direction);
    TEST(test_review_limit_batch2);
    TEST(test_limit_log_type_special_cut);
    TEST(test_limit_degenerate_constant_power);
    TEST(test_limit_complex_constant_base_at_infinity);
    TEST(test_limit_multivariate_axis_restriction);
    TEST(test_limit_multivariate_certification);
    TEST(test_limit_parametric_zero_power);
    TEST(test_limit_dominant_exact_growth);

    TEST(test_fast_paths);
    TEST(test_series);
    TEST(test_rational);
    TEST(test_log_reduction);
    TEST(test_arctanh_branch_point);
    TEST(test_rp_forms);
    TEST(test_directions);
    TEST(test_interval_returns);
    TEST(test_iterated);
    TEST(test_unevaluated);
    TEST(test_symbolic_exponent_no_garbage);

    TEST(test_reciprocal_trig);
    TEST(test_bounded_envelope);
    TEST(test_bessel_maxmin_bounded);
    TEST(test_arctan_infinity);
    TEST(test_signed_constant_times_exponential);
    TEST(test_asymptotic_at_infinity);
    TEST(test_exp_indeterminate);
    TEST(test_power_zero_folding);
    TEST(test_misc);
    TEST(test_regression_batch2);
    TEST(test_regression_batch3);
    TEST(test_wp8_numeric_point_bypass);
    TEST(test_wp2_bx_kernel);
    TEST(test_wp4_pole_sign_disagreement);
    TEST(test_wp1_multivariate);
    TEST(test_wp3_xpow_a_at_nonzero);
    TEST(test_wp6_hyperbolic_at_infinity);
    TEST(test_wp5_dominant_term_at_infinity);
    TEST(test_wp9_branch_cuts);
    TEST(test_wp7_gruntz_log_sum);
    TEST(test_abs_directional);
    TEST(test_special_log_leading);
    TEST(test_method);
    TEST(test_method_heads);
    TEST(test_sqrt_square_branch_phase);
    TEST(test_limit_branch_stress);
    TEST(test_limit_high_order_cancellation);
    TEST(test_limit_issac97_p7);
    TEST(test_limit_branch_sheet_per_side);
    TEST(test_limit_loggamma_taylor_cancellation);
    TEST(test_limit_zeta_laurent_stieltjes);
    TEST(test_limit_power_tower_at_zero);
    TEST(test_limit_harmonic_asymptotics);
    TEST(test_limit_asymptotic_remainder);
    TEST(test_limit_composed_cancellation);
    TEST(test_limit_puiseux_special_and_numeric_factor);
    TEST(test_limit_partial_sums);
    TEST(test_limit_cut_arg_osc_followup);
    TEST(test_limit_issue_322_alternating_partial_sums);
    TEST(test_limit_issue_321_regularized_gamma);

    printf("All limit tests passed.\n");
    return 0;
}
