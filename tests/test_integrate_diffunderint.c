/* test_integrate_diffunderint.c
 *
 * Tests for definite integration by differentiation under the integral sign
 * (Integrate`DiffUnderInt, Method -> "DiffUnderInt" / "DifferentiationUnder-
 * Integral").  Correctness is asserted by Simplify[<integral> - <expected>,
 * <assumptions>] === 0 (the method's own silent NIntegrate spot-check only
 * declines on disagreement; the tests assert the closed forms symbolically).
 *
 * The method computes the standard parameter-dependent families -- Laplace /
 * Fourier half-line, sinc / Frullani, and even-rational half-line -- via its own
 * closed-form evaluators, so these all return fast, clean closed forms.
 */

#include "core.h"
#include "test_utils.h"
#include "expr.h"
#include "eval.h"
#include "parse.h"
#include "symtab.h"
#include "print.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* Evaluate `input`, hard-assert its printed form equals `expected`
 * (ASSERT_STR_EQ exits on mismatch, so this holds under -DNDEBUG too). */
static void assert_eval_hard(const char* input, const char* expected) {
    Expr* parsed = parse_expression(input);
    ASSERT(parsed != NULL);
    Expr* evaluated = evaluate(parsed);
    expr_free(parsed);
    char* str = expr_to_string(evaluated);
    ASSERT_STR_EQ(str, expected);
    free(str);
    expr_free(evaluated);
}

/* v0.481: a definite integral that SUCCEEDS must not emit Integrate::nonelem.
 * The Newton-Leibniz probe's indefinite cascade proves Log[1 + a^2 x^2]/(1 + x^2)
 * non-elementary and used to flush the message on its own exit, before the
 * definite cascade answered Pi Log[1 + a] -- so Check[] took its failure branch
 * for a call that succeeded.  The message is now held until the outermost
 * definite call is done and printed only if it declined. */
static void test_no_spurious_nonelem(void) {
    assert_eval_hard(
        "Check[Integrate[Log[1 + a^2 x^2]/(1 + x^2), {x, 0, Infinity}, "
        "Assumptions -> a > 0], failed] === Pi Log[1 + a]", "True");
    assert_eval_hard(
        "Check[Integrate[x^3/(E^x - 1), {x, 0, Infinity}], failed] === Pi^4/15",
        "True");
    /* Integrate::nonelem is about ANTIDERIVATIVES, so a definite integral never
     * emits it (unreleased: definite nonelem message and Glasser): one that
     * declines stays unevaluated silently and does not trip Check[] -- its
     * Newton-Leibniz probe's proof that x^x has no elementary antiderivative
     * says nothing about the definite value. */
    assert_eval_hard("Check[Integrate[x^x, {x, 1, 2}], failed] === Integrate[x^x, {x, 1, 2}]",
                     "True");
    assert_eval_hard("Quiet[Check[Integrate[x^x, {x, 1, 2}], failed]] === "
                     "Integrate[x^x, {x, 1, 2}]", "True");
    /* The indefinite surface is unchanged: a proved decline still speaks. */
    assert_eval_hard("Check[Integrate[Exp[x^2] Sin[x], x], failed]", "failed");
}

/* Assert Simplify[<expr> - <expected>, <assum>] === 0. */
static void assert_closes(const char* integral, const char* expected,
                          const char* assum) {
    char buf[1024];
    if (assum && assum[0])
        snprintf(buf, sizeof(buf), "Simplify[(%s) - (%s), %s]", integral, expected, assum);
    else
        snprintf(buf, sizeof(buf), "Simplify[(%s) - (%s)]", integral, expected);
    assert_eval_eq(buf, "0", 0);
}

/* Assert <integral> is ConditionalExpression[v, c] with v - <expected> == 0
 * and c true on <inside>, false on <outside>: the result of a parameter
 * integral whose inner integral converges only on a region (Integrate[x^a,
 * {x, 0, 1}] needs Re[a] > -1), returned without assumptions to decide it. */
static void assert_closes_cond(const char* integral, const char* expected,
                               const char* inside, const char* outside) {
    char buf[1400];
    snprintf(buf, sizeof(buf),
             "Module[{r = %s}, Head[r] === ConditionalExpression && "
             "Simplify[r[[1]] - (%s)] === 0 && Refine[r[[2]], %s] === True && "
             "Refine[r[[2]], %s] === False]", integral, expected, inside, outside);
    assert_eval_eq(buf, "True", 0);
}

/* Assert |N[(<integral> - <expected>) /. subst]| < 1e-8.  Used where the result
 * is correct but Simplify cannot PROVE the two forms equal (e.g. it does not
 * know ArcTan[b/a] + ArcTan[a/b] == Pi/2, or combine a split Log).  This is a
 * test-side numeric check. */
static void assert_closes_num(const char* integral, const char* expected,
                             const char* subst) {
    char buf[1400];
    snprintf(buf, sizeof(buf),
             "Abs[N[((%s) - (%s)) /. {%s}]] < 1/100000000", integral, expected, subst);
    assert_eval_eq(buf, "True", 0);
}

/* Assert that the evaluated `input` is an unevaluated call with head `head`. */
static void assert_head_unevaluated(const char* input, const char* head) {
    Expr* parsed = parse_expression(input);
    Expr* result = evaluate(parsed);
    expr_free(parsed);
    ASSERT(result != NULL);
    ASSERT_MSG(result->type == EXPR_FUNCTION
        && result->data.function.head
        && result->data.function.head->type == EXPR_SYMBOL
        && strcmp(result->data.function.head->data.symbol.name, head) == 0,
        "expected unevaluated %s[...] for: %s", head, input);
    expr_free(result);
}

/* Log-in-the-denominator / power families over [0,1]. */
static void test_log_denominator(void) {
    /* Converges only for Re[a] > -1: conditional without assumptions,
     * plain under a > -1. */
    assert_closes_cond("Integrate[(x^a - 1)/Log[x], {x, 0, 1}, Method -> \"DiffUnderInt\"]",
                       "Log[1 + a]", "a > -1", "a < -1");
    assert_closes("Integrate[(x^a - 1)/Log[x], {x, 0, 1}, Method -> \"DiffUnderInt\", Assumptions -> a > -1]",
                  "Log[1 + a]", "a > -1");
    assert_closes("Integrate[(x^a - x^b)/Log[x], {x, 0, 1}, "
                  "Method -> \"DiffUnderInt\", Assumptions -> {a > -1, b > -1}]",
                  "Log[(1 + a)/(1 + b)]", "a > -1 && b > -1");
}

/* Laplace / Fourier half-line (exponential x trig). */
static void test_laplace_fourier(void) {
    assert_closes("Integrate[(Exp[-a x] - Exp[-b x])/x, {x, 0, Infinity}, "
                  "Method -> \"DiffUnderInt\", Assumptions -> {a > 0, b > 0}]",
                  "Log[b/a]", "a > 0 && b > 0");
    /* Correct value; Simplify cannot prove ArcTan[b/a]+ArcTan[a/b]==Pi/2. */
    assert_closes_num("Integrate[Exp[-a x] Sin[b x]/x, {x, 0, Infinity}, "
                  "Method -> \"DiffUnderInt\", Assumptions -> a > 0]",
                  "ArcTan[b/a]", "a -> 13/10, b -> 7/10");
    /* Correct value; Simplify cannot combine the split Log. */
    assert_closes_num("Integrate[(Exp[-a x] - Exp[-b x]) Cos[c x]/x, {x, 0, Infinity}, "
                  "Method -> \"DiffUnderInt\", "
                  "Assumptions -> {a > 0, b > 0, Element[c, Reals]}]",
                  "1/2 Log[(b^2 + c^2)/(a^2 + c^2)]", "a -> 13/10, b -> 7/10, c -> 1/2");
    assert_closes("Integrate[Exp[-x] Sin[a x]^2/x, {x, 0, Infinity}, "
                  "Method -> \"DiffUnderInt\"]",
                  "1/4 Log[1 + 4 a^2]", "a > 0");
}

/* Sinc / Frullani (oscillatory /x, /x^2). */
static void test_sinc(void) {
    assert_closes("Integrate[Sin[a x]^2/x^2, {x, 0, Infinity}, "
                  "Method -> \"DiffUnderInt\", Assumptions -> a > 0]",
                  "Pi a/2", "a > 0");
    assert_closes("Integrate[(1 - Cos[a x])/x^2, {x, 0, Infinity}, "
                  "Method -> \"DiffUnderInt\", Assumptions -> a > 0]",
                  "Pi a/2", "a > 0");
    assert_closes("Integrate[(ArcTan[a x] - ArcTan[b x])/x, {x, 0, Infinity}, "
                  "Method -> \"DiffUnderInt\", Assumptions -> {a > 0, b > 0}]",
                  "Pi/2 Log[a/b]", "a > 0 && b > 0");
}

/* Even-rational half-line (with a Log/ArcTan outer parameter integral). */
static void test_rational_halfline(void) {
    assert_closes("Integrate[Log[1 + a^2 x^2]/(1 + x^2), {x, 0, Infinity}, "
                  "Method -> \"DiffUnderInt\", Assumptions -> a > 0]",
                  "Pi Log[1 + a]", "a > 0");
    assert_closes("Integrate[ArcTan[a x]/(x (1 + x^2)), {x, 0, Infinity}, "
                  "Method -> \"DiffUnderInt\", Assumptions -> a > 0]",
                  "Pi/2 Log[1 + a]", "a > 0");
    assert_closes("Integrate[Log[1 + a^2 x^2]/(x^2 (1 + x^2)), {x, 0, Infinity}, "
                  "Method -> \"DiffUnderInt\", Assumptions -> a > 0]",
                  "Pi (a - Log[1 + a])", "a > 0");
}

/* Non-even (decaying) rational half-line: the differentiated inner integral is a
 * DECAYING sinc ∫₀^∞ e^{-c x} Sin[a x]/x dx = ArcTan[a/c], whose Laplace image
 * M(s) = a/((s+c)^2+a^2) is non-even -> rational_halfline_general, producing a
 * real ArcTan directly (no complex-Log reduction). */
static void test_rational_halfline_general(void) {
    assert_closes("Integrate[Exp[-c x] (1 - Cos[a x])/x^2, {x, 0, Infinity}, "
                  "Method -> \"DiffUnderInt\", Assumptions -> {a > 0, c > 0}]",
                  "a ArcTan[a/c] - c/2 Log[1 + a^2/c^2]", "a > 0 && c > 0");
}

/* Gaussian moment family + Erf back-integration: differentiating removes the 1/x
 * to leave the cosine moment ∫₀^∞ e^{-x^2} Cos[a x] dx = (Sqrt[Pi]/2) e^{-a^2/4},
 * whose parameter integral is an Erf the engine cannot produce. */
static void test_gaussian(void) {
    assert_closes("Integrate[Exp[-x^2] Sin[a x]/x, {x, 0, Infinity}, "
                  "Method -> \"DiffUnderInt\"]",
                  "Pi/2 Erf[a/2]", "");
}

/* Finite-domain family 1 (power-log): Log[1 + c x^p]/(x Sqrt[1 - x^(2p)]) on
 * {0,1} -> (Pi^2/8 - ArcCos[c]^2/2)/p.  Introduces an artificial parameter and
 * emits the ArcCos inner integral (u = x^p substitution).  Diverse (c,p) so a
 * hardcoded value cannot pass: p is read from the monomial and c from the Log. */
static void test_finite_power_log(void) {
    /* The reported case: c=1, p=3/2 -> Pi^2/12. */
    assert_closes("Integrate[Log[1 + x Sqrt[x]]/(x Sqrt[1 - x^3]), {x, 0, 1}, "
                  "Method -> \"DiffUnderInt\"]", "Pi^2/12", "");
    assert_closes("Integrate[Log[1 + x]/(x Sqrt[1 - x^2]), {x, 0, 1}, "
                  "Method -> \"DiffUnderInt\"]", "Pi^2/8", "");
    assert_closes("Integrate[Log[1 + x^2]/(x Sqrt[1 - x^4]), {x, 0, 1}, "
                  "Method -> \"DiffUnderInt\"]", "Pi^2/16", "");
    assert_closes("Integrate[Log[1 + Sqrt[x]]/(x Sqrt[1 - x]), {x, 0, 1}, "
                  "Method -> \"DiffUnderInt\"]", "Pi^2/4", "");
    /* c != 1: the ArcCos[c] term must appear -- no collapse to a pi^2 multiple. */
    assert_closes("Integrate[Log[1 + x/2]/(x Sqrt[1 - x^2]), {x, 0, 1}, "
                  "Method -> \"DiffUnderInt\"]", "Pi^2/8 - ArcCos[1/2]^2/2", "");
    assert_closes("Integrate[Log[1 + (Sqrt[3]/2) x^2]/(x Sqrt[1 - x^4]), {x, 0, 1}, "
                  "Method -> \"DiffUnderInt\"]", "(Pi^2/8 - ArcCos[Sqrt[3]/2]^2/2)/2", "");
}

/* Finite-domain family 2 (secant-radical): Sec[2x] Log[1 + c Sqrt[1 - Tan[x]^2]]
 * on {0,Pi/4} -> Pi^2/8 - ArcCos[c]^2/2.  Same ArcCos inner integral as family 1
 * (via t = Tan[x], then the Feynman parameter on the radical). */
static void test_finite_secant_radical(void) {
    assert_closes("Integrate[Sec[2 x] Log[1 + Sqrt[1 - Tan[x]^2]], {x, 0, Pi/4}, "
                  "Method -> \"DiffUnderInt\"]", "Pi^2/8", "");
    assert_closes("Integrate[Log[1 + Sqrt[1 - Tan[x]^2]]/Cos[2 x], {x, 0, Pi/4}, "
                  "Method -> \"DiffUnderInt\"]", "Pi^2/8", "");
    assert_closes("Integrate[Sec[2 x] Log[1 + (1/2) Sqrt[1 - Tan[x]^2]], {x, 0, Pi/4}, "
                  "Method -> \"DiffUnderInt\"]", "Pi^2/8 - ArcCos[1/2]^2/2", "");
    assert_closes("Integrate[Sec[2 x] Log[1 + (Sqrt[3]/2) Sqrt[1 - Tan[x]^2]], {x, 0, Pi/4}, "
                  "Method -> \"DiffUnderInt\"]", "Pi^2/8 - ArcCos[Sqrt[3]/2]^2/2", "");
}

/* Finite-domain family 3 (tangent-power): Csc[2x]^2 Log[1 + Tan[x]^a] on
 * {0,Pi/4} -> (Pi Csc[Pi/a] - a)/4 (direct Beta/digamma reflection).  The
 * general symbolic-a result is the strongest anti-overfit check. */
static void test_finite_tangent_power(void) {
    /* General a (the reported case), symbolic.  The integral converges only
     * for Re[a] > 1 (k-diui-convergence), and the value carries that region. */
    assert_closes_cond("Integrate[Log[1 + Tan[x]^a]/Sin[2 x]^2, {x, 0, Pi/4}, "
                       "Method -> \"DiffUnderInt\"]", "(Pi Csc[Pi/a] - a)/4",
                       "a > 2", "a < 1");
    /* Same, with Assumptions that do not imply the region. */
    assert_closes_cond("Integrate[Log[1 + Tan[x]^a]/Sin[2 x]^2, {x, 0, Pi/4}, "
                       "Method -> \"DiffUnderInt\", Assumptions -> Re[a] > 0]",
                       "(Pi Csc[Pi/a] - a)/4", "a > 2", "0 < a < 1");
    /* Concrete exponents, integer and rational. */
    assert_closes("Integrate[Csc[2 x]^2 Log[1 + Tan[x]^2], {x, 0, Pi/4}, "
                  "Method -> \"DiffUnderInt\"]", "(Pi - 2)/4", "");
    assert_closes("Integrate[Csc[2 x]^2 Log[1 + Tan[x]^3], {x, 0, Pi/4}, "
                  "Method -> \"DiffUnderInt\"]", "(Pi Csc[Pi/3] - 3)/4", "");
    assert_closes("Integrate[Csc[2 x]^2 Log[1 + Tan[x]^(5/2)], {x, 0, Pi/4}, "
                  "Method -> \"DiffUnderInt\"]", "(Pi Csc[2 Pi/5] - 5/2)/4", "");
}

/* Emit guard: the in-builtin D[I,p]-J===0 check is tautological w.r.t. J (G=int J),
 * so a bug in the emitted ArcCos inner integral would slip through.  These
 * top-level cross-checks compare our closed form against the engine's OWN value of
 * the same integral at a rational point (Form A directly, Form B via its cos-theta
 * image), which the engine can do correctly there -- catching a sign/exponent bug. */
static void test_arccos_emit_guard(void) {
    assert_closes("Integrate[1/((1 + u/2) Sqrt[1 - u^2]), {u, 0, 1}]",
                  "ArcCos[1/2]/Sqrt[3/4]", "");
    assert_closes("Integrate[1/(1 + Cos[t]/2), {t, 0, Pi/2}]",
                  "ArcCos[1/2]/Sqrt[1 - 1/4]", "");
}

/* Reachable three ways: Method string, the alias, and the direct builtin. */
static void test_routing(void) {
    assert_closes_cond("Integrate[(x^a - 1)/Log[x], {x, 0, 1}, "
                       "Method -> \"DifferentiationUnderIntegral\"]",
                       "Log[1 + a]", "a > -1", "a < -1");
    assert_closes_cond("Integrate`DiffUnderInt[(x^a - 1)/Log[x], {x, 0, 1}]",
                       "Log[1 + a]", "a > -1", "a < -1");
    /* Also picked up by the Automatic cascade (an integral only this method
     * closes): no Method option given. */
    assert_closes("Integrate[Sin[a x]^2/x^2, {x, 0, Infinity}, "
                  "Assumptions -> a > 0]",
                  "Pi a/2", "a > 0");
}

/* Safety: integrands the method cannot yet close return the input unevaluated
 * *fast* (never hang) rather than a wrong value. */
static void test_declines_cleanly(void) {
    /* No free parameter -> not applicable. */
    assert_head_unevaluated(
        "Integrate`DiffUnderInt[Sin[x]/x, {x, 0, Infinity}]", "Integrate`DiffUnderInt");
    /* Whole-line integrand with a real axis pole (Exp[x]-1 = 0 at x = 0): the
     * integral diverges (principal value only), so DiffUnderInt declines up front
     * rather than pursue the non-terminating Integrate[x^k f] escalation that
     * used to run for minutes.  Must return fast + unevaluated. */
    assert_head_unevaluated(
        "Integrate`DiffUnderInt[Exp[a x]/(Exp[x]-1), {x, -Infinity, Infinity}, "
        "Assumptions -> 0 < a < 1]", "Integrate`DiffUnderInt");
    /* Half-line exponential-geometric (fugacity) integrand with two parameters:
     * differentiating w.r.t. z gives an inner integrand that is NOT rational in x
     * (it still carries e^x and x^(s-1)).  Feeding it to rational_halfline_general's
     * Apart[g, x] used to drive a non-terminating rewrite (the query ran until
     * ^C).  The is_rational_in_x gate now declines it up front -- fast and
     * unevaluated; this is Mellin/Ramanujan territory, not a Feynman target. */
    assert_head_unevaluated(
        "Integrate`DiffUnderInt[x^(s-1)/(z^-1 Exp[x]-1), {x, 0, Infinity}, "
        "Assumptions -> Re[s] > 1 && 0 < z < 1]", "Integrate`DiffUnderInt");
}

/* The reported case, end to end: the FULL Automatic cascade must reach the
 * Ramanujan kernel (not hang in DiffUnderInt) and return the general Bose
 * integral Gamma(s) PolyLog(s, z). */
static void test_fugacity_cascade(void) {
    assert_eval_eq(
        "Simplify[((Integrate[x^(s-1)/(z^-1 Exp[x]-1), {x, 0, Infinity}, "
        "Assumptions -> Re[s] > 1 && z < 1 && z > 0]) "
        "/. ConditionalExpression[cv_, cc_] :> cv) - Gamma[s] PolyLog[s, z], "
        "Re[s] > 1 && 0 < z < 1]", "0", 0);
}

/* Stage B: first-order linear ODE in the parameter (lambda != 0).  The inner
 * integral J = Integrate[D[f,p]] does not close to an x-free form, but equals
 * lambda(p) I + M(p), so the integral is recovered by the integrating factor. */
static void test_stage_b_ode(void) {
    /* The classic Feynman Gaussian: differentiating in the frequency gives a
     * Sin-Gaussian inner integral the moment family declines; Stage B finds
     * I'(a) = -2a I and closes I = (Sqrt[Pi]/2) Exp[-a^2]. */
    assert_closes(
        "Integrate[Exp[-x^2] Cos[2 a x], {x, 0, Infinity}, Method -> \"DiffUnderInt\"]",
        "(Sqrt[Pi]/2) Exp[-a^2]", "");
    /* Two-parameter form: I'(b) = -(b/(2a^2)) I, base I(0) = Sqrt[Pi]/(2a). */
    assert_closes(
        "Integrate[Exp[-a^2 x^2] Cos[b x], {x, 0, Infinity}, "
        "Method -> \"DiffUnderInt\", Assumptions -> {a > 0, Element[b, Reals]}]",
        "(Sqrt[Pi]/(2 a)) Exp[-b^2/(4 a^2)]", "a > 0");
    /* Self-similar Gaussian: IBP-in-x cannot find it; the reciprocal substitution
     * x -> Sqrt[b^2/a^2]/x gives I'(b) = -2a I, so I = (Sqrt[Pi]/(2a)) Exp[-2 a b]. */
    assert_closes(
        "Integrate[Exp[-a^2 x^2 - b^2/x^2], {x, 0, Infinity}, "
        "Method -> \"DiffUnderInt\", Assumptions -> {a > 0, b > 0}]",
        "(Sqrt[Pi]/(2 a)) Exp[-2 a b]", "a > 0 && b > 0");
}

/* Repeated differentiation / power reduction: Sin[a x]^3/x^3 needs TWO parameter
 * differentiations to reduce 1/x^3 to a sinc the families close, then two
 * back-integrations with I(0) = I'(0) = 0. */
static void test_repeated_quadrature(void) {
    assert_closes(
        "Integrate[Sin[a x]^3/x^3, {x, 0, Infinity}, "
        "Method -> \"DiffUnderInt\", Assumptions -> a > 0]",
        "3 Pi a^2/8", "a > 0");
}

/* Reverse recognition: the integrand is a parameter-derivative of a known integral.
 * Exp[-x] x^(a-1) Log[x] = d/da (Exp[-x] x^(a-1)), and Integrate[Exp[-x] x^(a-1)] =
 * Gamma[a], so the integral is d/da Gamma[a] = Gamma[a] PolyGamma[0,a]. */
static void test_reverse_feynman(void) {
    assert_closes(
        "Integrate[Exp[-x] x^(a-1) Log[x], {x, 0, Infinity}, "
        "Method -> \"DiffUnderInt\", Assumptions -> a > 0]",
        "Gamma[a] PolyGamma[0, a]", "a > 0");
}

/* Output-quality finalize: an assumption-aware FullSimplify contracts the split
 * Log the per-family Simplify leaves standing. */
static void test_finalize_quality(void) {
    assert_closes(
        "Integrate[Log[1 + a^2 x^2]/(1 + b^2 x^2), {x, 0, Infinity}, "
        "Method -> \"DiffUnderInt\", Assumptions -> {a > 0, b > 0}]",
        "(Pi/b) Log[(a + b)/b]", "a > 0 && b > 0");
    /* The uncontracted Log[a b + b^2] must not survive the finalize. */
    assert_eval_eq(
        "FreeQ[Integrate[Log[1 + a^2 x^2]/(1 + b^2 x^2), {x, 0, Infinity}, "
        "Method -> \"DiffUnderInt\", Assumptions -> {a > 0, b > 0}], Log[a b + b^2]]",
        "True", 0);
}

/* Phase 1: robustness (no hang) + correctness (no non-real / Indeterminate). */
static void test_phase1_robustness(void) {
    /* (a) Exp[-a x] (Sin[b x]/x)^2 used to HANG uninterruptibly: the parameter
     * back-integration handed the engine a Log[1/poly^(1/4)] form that drove it
     * into a radical grind.  integrate_over_param now PowerExpands + gates, so it
     * closes fast to b ArcTan[2b/a] - (a/4) Log[1 + 4 b^2/a^2]. (If the fix
     * regresses, this test hangs rather than fails -- that is the signal.) */
    assert_closes_num(
        "Integrate[Exp[-a x] (Sin[b x]/x)^2, {x, 0, Infinity}, "
        "Method -> \"DiffUnderInt\", Assumptions -> {a > 0, b > 0}]",
        "b ArcTan[2 b/a] - (a/4) Log[1 + 4 b^2/a^2]", "a -> 13/10, b -> 7/10");
    /* (b) Exp[-a x] Sin[b x] Sin[c x]/x used to return a non-real form (a spurious
     * -I Pi/2) for b < c, and Indeterminate for b == c: the a-parameter path's
     * sign-sensitive computed base was taken over the exact zero base of the b/c
     * paths.  The zero-base-first pass + trig-product TrigReduce now give the
     * clean, all-signs-real value.  Checked at a b < c point, where the bug bit. */
    assert_closes_num(
        "Integrate[Exp[-a x] Sin[b x] Sin[c x]/x, {x, 0, Infinity}, "
        "Method -> \"DiffUnderInt\", "
        "Assumptions -> {a > 0, Element[b, Reals], Element[c, Reals]}]",
        "1/4 Log[(a^2 + (b + c)^2)/(a^2 + (b - c)^2)]",
        "a -> 1, b -> 7/10, c -> 13/10");
}

/* An inner integral the engine leaves unevaluated is a decline, taken BEFORE
 * the Simplify[J, assumptions] that follows it: Simplify re-evaluates the
 * subexpressions it rewrites, and every re-evaluation of the inert
 * Integrate[...] ran the whole definite cascade again.  Roach R08-03
 * (2008 paper) spent ~300 of its 310 CPU s in this stage on an inner J that
 * was then discarded; the stage now declines in seconds.  The bound is CPU
 * time and deliberately generous (load-independent; it guards the 300 s
 * regression, not the exact cost). */
static void test_unclosed_inner_declines_fast(void) {
    assert_eval_hard(
        "With[{t = Timing[Integrate`DiffUnderInt[(a^2 - x^2)^(n - 1/2), {x, 0, a}, "
        "Assumptions -> a > 0 && n > 0]]}, "
        "{t[[1]] < 120, Head[t[[2]]] === Integrate`DiffUnderInt}]",
        "{True, True}");
    /* and the full cascade still answers it, in the reference's value
     * a^(2n) Pi^(3/2) Sec[n Pi]/(2 Gamma[1/2 - n] Gamma[1 + n]) (equal by the
     * reflection formula) */
    assert_eval_hard(
        "Integrate[(a^2 - x^2)^(n - 1/2), {x, 0, a}, Assumptions -> a > 0 && n > 0] === "
        "a^(2 n) Sqrt[Pi] Gamma[1/2 + n]/(2 Gamma[1 + n])",
        "True");
}

/* (unreleased: k-diui-limit-param) A parameter that also occurs in a limit
 * was differentiated without the Leibniz boundary terms
 *   f(v,p) v' - f(u,p) u',
 * and the stage's own D[I,p] == J check could not see it.  The stage
 * returned a^3/6 for INT_0^a a x dx (= a^3/2) and 7 a^4/12 for
 * INT_a^2a a x^2 dx (= 7 a^4/3).  Such a parameter is now never a
 * differentiation parameter, so with no other parameter the stage declines.
 * The full cascade still answers these through Newton-Leibniz. */
static void test_limit_parameter_not_differentiated(void) {
    assert_head_unevaluated("Integrate`DiffUnderInt[a x, {x, 0, a}]",
                            "Integrate`DiffUnderInt");
    assert_head_unevaluated("Integrate`DiffUnderInt[a x^2, {x, a, 2 a}, Assumptions -> a > 0]",
                            "Integrate`DiffUnderInt");
    assert_head_unevaluated("Integrate[a x, {x, 0, a}, Method -> \"DiffUnderInt\"]",
                            "Integrate");
    assert_eval_hard("Integrate[a x^2, {x, a, 2 a}] === 7 a^4/3", "True");
    /* A parameter that occurs only in a limit is harmless: the stage
     * differentiates with respect to the integrand's own parameter b and keeps
     * c fixed.  INT_0^c x Exp[-b x] dx = (1 - (1 + b c) Exp[-b c])/b^2. */
    assert_closes("Integrate`DiffUnderInt[x Exp[-b x], {x, 0, c}, Assumptions -> b > 0 && c > 0]",
                  "(1 - (1 + b c) Exp[-b c])/b^2", "b > 0 && c > 0");
    assert_closes("Integrate`DiffUnderInt[x^b, {x, 0, c}, Assumptions -> b > 0 && c > 0]",
                  "c^(1 + b)/(1 + b)", "b > 0 && c > 0");
    /* The safety net is silent: the spot-check probe never trips Check[]. */
    assert_eval_hard("Check[Integrate`DiffUnderInt[Log[1 + a^2 x^2]/(1 + x^2), "
                     "{x, 0, Infinity}, Assumptions -> a > 0], failed] === Pi Log[1 + a]",
                     "True");
}

/* (unreleased: k-diui-convergence) Every answer carries its convergence
 * region.  The tangent-power family returned (Pi Csc[Pi/a] - a)/4 bare.  At
 * x = 0 the integrand is ~ x^(a - 2)/4 for Re[a] > 0 and ~ a Log[x]/(4 x^2)
 * otherwise, so the integral converges only for Re[a] > 1.  The Laplace-sinc
 * and Frullani families returned ArcTan[b/a] and Log[b] - Log[a] bare.
 * Reference values:
 *   Integrate[Csc[2x]^2 Log[1 + Tan[x]^3], {x, 0, Pi/4}] = (-9 + 2 Sqrt[3] Pi)/12
 *   Integrate[Csc[2x]^2 Log[1 + Tan[x]^(1/2)], {x, 0, Pi/4}]: Integrate::idiv
 *   Integrate[Exp[-a x] Sin[b x]/x, {x, 0, Infinity}] =
 *     ConditionalExpression[ArcTan[b/a], Abs[Im[b]] <= Re[a] && Re[a] > 0]
 *   Integrate[(Exp[-a x] - Exp[-b x])/x, {x, 0, Infinity}] =
 *     ConditionalExpression[-Log[a] + Log[b], Re[a] > 0 && Re[b] > 0] */
static void test_convergence_region(void) {
    /* the region; plain when the Assumptions imply it */
    assert_eval_hard("Integrate`DiffUnderInt[Csc[2 x]^2 Log[1 + Tan[x]^a], {x, 0, Pi/4}] === "
                     "ConditionalExpression[(Pi Csc[Pi/a] - a)/4, Re[a] > 1]", "True");
    assert_eval_hard("Integrate`DiffUnderInt[Csc[2 x]^2 Log[1 + Tan[x]^a], {x, 0, Pi/4}, "
                     "Assumptions -> a > 1] === (Pi Csc[Pi/a] - a)/4", "True");
    assert_eval_hard("Integrate`DiffUnderInt[Csc[2 x]^2 Log[1 + Tan[x]^a], {x, 0, Pi/4}, "
                     "Assumptions -> a > 0] === "
                     "ConditionalExpression[(Pi Csc[Pi/a] - a)/4, a > 1]", "True");
    /* the reference's value at a = 3 */
    assert_closes("Integrate`DiffUnderInt[Csc[2 x]^2 Log[1 + Tan[x]^3], {x, 0, Pi/4}]",
                  "(-9 + 2 Sqrt[3] Pi)/12", "");
    /* a divergent exponent: no value (the reference reports idiv) */
    assert_head_unevaluated("Integrate`DiffUnderInt[Csc[2 x]^2 Log[1 + Tan[x]^(1/2)], {x, 0, Pi/4}]",
                            "Integrate`DiffUnderInt");
    /* both sides of the boundary a = 1 */
    assert_eval_hard("Module[{r = Integrate`DiffUnderInt[Csc[2 x]^2 Log[1 + Tan[x]^a], {x, 0, Pi/4}]}, "
                     "{r[[2]] /. a -> 101/100, r[[2]] /. a -> 99/100}]", "{True, False}");
    assert_closes_num("Integrate`DiffUnderInt[Csc[2 x]^2 Log[1 + Tan[x]^a], {x, 0, Pi/4}][[1]]",
                      "NIntegrate[Csc[2 x]^2 Log[1 + Tan[x]^(3/2)], {x, 0, Pi/4}]", "a -> 3/2");
    /* Laplace-sinc and Frullani: the reference's regions */
    assert_eval_hard("Module[{r = Integrate`DiffUnderInt[Exp[-a x] Sin[b x]/x, {x, 0, Infinity}]}, "
                     "{Head[r], r[[1]], r[[2]] /. {a -> 1, b -> 2}, r[[2]] /. {a -> -1, b -> 2}, "
                     "r[[2]] /. {a -> 1, b -> 2 I}}]",
                     "{ConditionalExpression, ArcTan[b/a], True, False, False}");
    assert_eval_hard("Integrate`DiffUnderInt[(Exp[-a x] - Exp[-b x])/x, {x, 0, Infinity}] === "
                     "ConditionalExpression[-Log[a] + Log[b], Re[a] > 0 && Re[b] > 0]", "True");
    assert_eval_hard("Integrate`DiffUnderInt[(Exp[-a x] - Exp[-b x])/x, {x, 0, Infinity}, "
                     "Assumptions -> a > 0 && b > 0] === -Log[a] + Log[b]", "True");
    /* the certificate itself reads Log[1 + x^a] at x = 0 */
    assert_eval_hard("Integrate`ConvergenceCertificate[Log[1 + t^a]/t^2, {t, 0, 1/2}]",
                     "Re[a] > 1");
    assert_eval_hard("Integrate`ConvergenceCertificate[Log[1 + t^a]/t^2, {t, 0, 1/2}, "
                     "Assumptions -> a > 0]", "a > 1");
}

void test_integrate_diffunderint(void) {
    symtab_init();
    core_init();

    TEST(test_log_denominator);
    TEST(test_laplace_fourier);
    TEST(test_sinc);
    TEST(test_rational_halfline);
    TEST(test_rational_halfline_general);
    TEST(test_gaussian);
    TEST(test_finite_power_log);
    TEST(test_finite_secant_radical);
    TEST(test_finite_tangent_power);
    TEST(test_arccos_emit_guard);
    TEST(test_routing);
    TEST(test_declines_cleanly);
    TEST(test_fugacity_cascade);
    TEST(test_phase1_robustness);
    TEST(test_stage_b_ode);
    TEST(test_reverse_feynman);
    TEST(test_repeated_quadrature);
    TEST(test_finalize_quality);
    TEST(test_no_spurious_nonelem);
    TEST(test_unclosed_inner_declines_fast);
    TEST(test_limit_parameter_not_differentiated);
    TEST(test_convergence_region);

    printf("All Integrate DiffUnderInt tests passed!\n");
}

int main(void) {
    test_integrate_diffunderint();
    return 0;
}
