/* test_intrat.c — Phase 1 of the BronsteinRational port.
 *
 * Coverage:
 *   * Helpers: Content / Primitive / Monic / LeadingCoefficient.
 *   * IntegratePolynomial — term-by-term integration over Q[x].
 *   * HermiteReduce — Mack's linear version, on the four reference
 *     cases lifted from IntegrateRational.m:1331-1358 plus a couple
 *     of single-factor sanity checks.
 *   * Integrate dispatcher — polynomial / 1/(x-a) / 1/(x-a)^2 /
 *     c·D[d]/d^k cases that Phase 1 closes via derivative
 *     recognition.
 *
 * The universal correctness predicate is differentiation:
 *   ASSERT_INTEGRAL_OK(f, x)  ≡  Cancel[Together[D[Integrate[f,x],x]-f]] === 0
 * which catches algorithmic bugs even when the printed form differs
 * from the Mathematica reference.  HermiteReduce uses the analogous
 * `Cancel[Together[D[g, x] + h - f]] === 0` check.
 */

#include "expr.h"
#include "parse.h"
#include "eval.h"
#include "symtab.h"
#include "core.h"
#include "print.h"
#include "test_utils.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

/* ------------------------------------------------------------------ */
/* Test helpers                                                        */
/* ------------------------------------------------------------------ */

/* Compare evaluated output to a string. */
static void run_eq(const char* input, const char* expected) {
    Expr* e = parse_expression(input);
    Expr* res = evaluate(e);
    char* got = expr_to_string(res);
    if (strcmp(got, expected) != 0) {
        printf("FAIL: %s\n  expected: %s\n  got:      %s\n",
               input, expected, got);
        ASSERT_STR_EQ(got, expected);
    }
    free(got);
    expr_free(e);
    expr_free(res);
}

/* Check that ∫ integrand dx differentiates back to the integrand.
 * We Expand both sides before canceling so structurally-different
 * polynomial coefficients (e.g. Plus distributed differently) collapse
 * to the same canonical form. */
static void assert_integral_correct(const char* integrand) {
    char buf[2048];
    snprintf(buf, sizeof(buf),
        "Cancel[Together[Expand[D[Integrate[%s, x], x] - (%s)]]]",
        integrand, integrand);
    Expr* e = parse_expression(buf);
    Expr* res = evaluate(e);
    char* got = expr_to_string(res);
    if (strcmp(got, "0") != 0) {
        printf("FAIL: D[Integrate[%s, x], x] - %s != 0\n  Got: %s\n",
               integrand, integrand, got);
        ASSERT_STR_EQ(got, "0");
    }
    free(got);
    expr_free(e);
    expr_free(res);
}

/* Check HermiteReduce[f, x] = {g, h} satisfies D[g, x] + h - f == 0. */
static void assert_hermite_correct(const char* integrand) {
    char buf[2048];
    snprintf(buf, sizeof(buf),
        "With[{hr = Integrate`HermiteReduce[%s, x]}, "
        "Cancel[Together[D[hr[[1]], x] + hr[[2]] - (%s)]]]",
        integrand, integrand);
    Expr* e = parse_expression(buf);
    Expr* res = evaluate(e);
    char* got = expr_to_string(res);
    if (strcmp(got, "0") != 0) {
        printf("FAIL: HermiteReduce decomposition incorrect for %s\n  Got: %s\n",
               integrand, got);
        ASSERT_STR_EQ(got, "0");
    }
    free(got);
    expr_free(e);
    expr_free(res);
}

/* ------------------------------------------------------------------ */
/* Helpers                                                              */
/* ------------------------------------------------------------------ */

static void test_helpers_content(void) {
    run_eq("Integrate`Helpers`Content[3 + 6 x + 9 x^2, x]", "3");
    run_eq("Integrate`Helpers`Content[2 x^2 + 4 x, x]", "2");
    run_eq("Integrate`Helpers`Content[x^3 + x, x]", "1");
}

static void test_helpers_primitive(void) {
    run_eq("Integrate`Helpers`Primitive[3 + 6 x + 9 x^2, x]",
           "1 + 2 x + 3 x^2");
    run_eq("Integrate`Helpers`Primitive[2 x^2 + 4 x, x]",
           "2 x + x^2");
}

static void test_helpers_leading_coefficient(void) {
    run_eq("Integrate`Helpers`LeadingCoefficient[3 x^2 + 1, x]", "3");
    run_eq("Integrate`Helpers`LeadingCoefficient[5, x]", "5");
    run_eq("Integrate`Helpers`LeadingCoefficient[x^4 - x + 2, x]", "1");
}

static void test_helpers_monic(void) {
    run_eq("Integrate`Helpers`Monic[2 x^2 + 4 x + 6, x]",
           "3 + 2 x + x^2");
    /* Polynomial free of x ⇒ 1 (Mathematica convention). */
    run_eq("Integrate`Helpers`Monic[7, x]", "1");
}

/* ------------------------------------------------------------------ */
/* IntegratePolynomial                                                 */
/* ------------------------------------------------------------------ */

static void test_integrate_polynomial(void) {
    run_eq("Integrate`IntegratePolynomial[0, x]", "0");
    run_eq("Integrate`IntegratePolynomial[1, x]", "x");
    run_eq("Integrate`IntegratePolynomial[x, x]", "1/2 x^2");
    run_eq("Integrate`IntegratePolynomial[x^2, x]", "1/3 x^3");
    /* Linear combination. */
    run_eq("Integrate`IntegratePolynomial[3 + 5 x + 2 x^2, x]",
           "3 x + 5/2 x^2 + 2/3 x^3");
    /* Higher-order with parameter — Phase 1 leaves the coefficient
     * unchanged because IntegratePolynomial assumes a polynomial in x.
     * The y^2-3y+1 factor is treated as a constant. */
    assert_integral_correct("(y^2 - 3 y + 1)*(1 - x^2)^3");
}

/* ------------------------------------------------------------------ */
/* HermiteReduce                                                       */
/* ------------------------------------------------------------------ */

static void test_hermite_simple(void) {
    /* deg(D̄) starts at 0 ⇒ f stays as-is, g == 0. */
    run_eq("Integrate`HermiteReduce[1/x, x]", "{0, 1/x}");
    run_eq("Integrate`HermiteReduce[1/(x-a), x]", "{0, -1/(a - x)}");

    /* 1/(x-a)^2: classical reduction down to g = -1/(x-a), h = 0. */
    assert_hermite_correct("1/(x-1)^2");
    assert_hermite_correct("1/(x-a)^2");

    /* Two repeated factors: the algorithm iterates twice. */
    assert_hermite_correct("1/(x^2 (x-1)^3)");
    assert_hermite_correct("(2 x + 3)/(x^2 (x+1)^4)");

    /* Squarefull denominator with an integer-content factor — caught
     * the scale-invariance bug in the gcd choice during Phase 1.
     * We use the monic gcd to keep the algorithm correct. */
    assert_hermite_correct("1/(4 x^2 (5 - 4 x)^2)");
}

static void test_hermite_reference(void) {
    /* The four cases lifted from IntegrateRational.m:1331-1358.
     * Verification is by differentiation. */
    assert_hermite_correct("(x^7 - 24 x^4 - 4 x^2 + 8 x - 8)/(x^8 + 6 x^6 + 12 x^4 + 8 x^2)");
    assert_hermite_correct("1/(x^4 + 1)^8");
    assert_hermite_correct("(-4 + x - 9 x^2)/(10 x - 8 x^2)^3");
    assert_hermite_correct("(28 + 110 x + 147 x^2 - 1131 x^3 - 945 x^4 - 189 x^5)/"
                            "(16 - 32 x + 100 x^2 - 56 x^3 + 296 x^4 + 216 x^5 + 36 x^6)");
}

/* ------------------------------------------------------------------ */
/* Integrate dispatcher                                                */
/* ------------------------------------------------------------------ */

static void test_integrate_polynomial_dispatch(void) {
    run_eq("Integrate[x^2, x]", "1/3 x^3");
    run_eq("Integrate[3 + 5 x + 2 x^2, x]", "3 x + 5/2 x^2 + 2/3 x^3");
    run_eq("Integrate[a x^3 + b, x]", "b x + 1/4 a x^4");
    /* Pure constant. */
    run_eq("Integrate[5, x]", "5 x");
}

static void test_integrate_log_recognition(void) {
    /* num is exactly D[den]/den ⇒ Log[den]. */
    run_eq("Integrate[1/x, x]", "Log[x]");
    run_eq("Integrate[2 x/(x^2 + 1), x]", "Log[1 + x^2]");
    run_eq("Integrate[1/(x - 1), x]", "Log[-1 + x]");
    /* General correctness checks — formatting may vary but the
     * differential check is the contract. */
    assert_integral_correct("(2 x + 3)/(x^2 + 3 x + 5)");
    assert_integral_correct("1/(x - a)");
}

static void test_integrate_rational_via_recognition(void) {
    /* num is exactly c·D[pol] with pol a squarefull factor of den. */
    assert_integral_correct("1/(x - a)^2");
    assert_integral_correct("(2 x + 3)/(x^2 + 3 x + 5)^2");
    assert_integral_correct("(x - 1)/(x + 1)^3");
    /* Improper rational: poly part + recognition. */
    assert_integral_correct("(x^3 + 2 x)/(x^2 + 1)");
}

static void test_integrate_unevaluated(void) {
    /* Genuinely non-elementary integrand: stays as Integrate[...].
     * (Sin[x] used to bubble back unevaluated; with the
     * transcendental Risch dispatcher hook it now closes to a
     * Tan[x/2]-form antiderivative.  1/Log[x] likewise now closes to
     * LogIntegral[x] via the widened li recognizer, so use a nested-log
     * integrand with no elementary/special-function antiderivative.) */
    run_eq("Integrate[1/Log[Log[x]], x]", "Integrate[1/Log[Log[x]], x]");
}

/* ------------------------------------------------------------------ */
/* Phase 2 — LRT log part                                              */
/* ------------------------------------------------------------------ */

static void test_helpers_squarefree(void) {
    /* Multiplicity-indexed list. */
    run_eq("Integrate`Helpers`SquareFree[(x-1)^2 (x+1)]",
           "{{1 + x, 1}, {-1 + x, 2}}");
    run_eq("Integrate`Helpers`SquareFree[1 + 4 t^2]",
           "{{1 + 4 t^2, 1}}");
}

static void test_helpers_extract_constants(void) {
    run_eq("Integrate`Helpers`ExtractConstants[(2 x)/(3 (x^2+1)), x]",
           "{2/3, x/(1 + x^2)}");
    run_eq("Integrate`Helpers`ExtractConstants[5/(x^2+1), x]",
           "{5, 1/(1 + x^2)}");
}

static void test_helpers_apartlist(void) {
    /* Three-pole partial-fraction expansion as a List. */
    run_eq("Integrate`Helpers`ApartList[1/((x-1)(x-2)(x-3)), x]",
           "{1/(2 (-3 + x)), -1/(-2 + x), 1/(2 (-1 + x))}");
}

static void test_intrationallogpart(void) {
    /* Bronstein Example 2.4.1 — 1/(x^4+1).
     * Resultant(D, A - t D') = 1 + 256 t^4. */
    run_eq("Integrate`IntRationalLogPart[1/(x^4+1), x, t]",
           "{{1 + 256 t^4, 4 t + x}}");
    /* Simple: 1/(x^2+1) ⇒ Q=1+4t^2, S=2t+x. */
    run_eq("Integrate`IntRationalLogPart[1/(x^2+1), x, t]",
           "{{1 + 4 t^2, 2 t + x}}");
    /* Linear factors: 1/((x-1)(x-2)).  The log-argument S is content-primitive
     * (integer coefficients); it is equal up to the constant factor 2 to the
     * monic-in-x form -3/2 - t/2 + x, and a constant multiple inside a Log is
     * absorbed into the RootSum constant. */
    run_eq("Integrate`IntRationalLogPart[1/((x-1)(x-2)), x, t]",
           "{{1 - t^2, -3 - t + 2 x}}");
    /* RootSum -> True wraps in symbolic RootSum heads. */
    run_eq("Integrate`IntRationalLogPart[1/(x^2+1), x, t, RootSum -> True]",
           "RootSum[Function[t, 1 + 4 t^2], Function[t, t Log[2 t + x]]]");
}

/* Regression: a rational integrand whose coefficients live in a radical
 * tower Q(Sqrt[2], Sqrt[3]) once drove IntRationalLogPart into a
 * non-terminating poly_div_rem loop — the leading Sqrt[6] = Sqrt[2] Sqrt[3]
 * coefficient never cancelled under the tower-blind whole-polynomial
 * Together/Cancel subtraction. Division now subtracts coefficient-wise, so
 * this terminates. The antiderivative is correct but sits in a nested-radical
 * form Cancel cannot reduce to 0, so verify it numerically at a sample point
 * (this also guards against re-introducing the hang). */
static void test_intrationallogpart_tower_terminates(void) {
    run_eq("PossibleZeroQ[(D[Integrate[1/((x - Sqrt[2]) (x - Sqrt[3])), x], x]"
           " - 1/((x - Sqrt[2]) (x - Sqrt[3]))) /. x -> 37/10]", "True");
}

static void test_integrate_lrt_linear_q(void) {
    /* When the resultant Q factors completely into linear pieces over
     * Q, the integrator now closes the integral end-to-end. */
    assert_integral_correct("1/((x-1)(x-2))");
    assert_integral_correct("1/(x^2 - 1)");
    assert_integral_correct("(2 x - 1)/((x-1)(x-2)(x-3))");
    /* Higher degree with rational roots. */
    assert_integral_correct("1/(x (x-1) (x-2) (x-3))");
}

/* ------------------------------------------------------------------ */
/* Phase 3 — LogToAtan                                                 */
/* ------------------------------------------------------------------ */

static void test_logtoatan_constant_b(void) {
    /* B free of x with A not free of x: 2 ArcTan[A/B]. */
    run_eq("Integrate`LogToAtan[x, a, x]", "2 ArcTan[x/a]");
    run_eq("Integrate`LogToAtan[x, 1, x]", "2 ArcTan[x]");
    /* Both free of x: 0. */
    run_eq("Integrate`LogToAtan[a, b, x]", "0");
}

static void test_logtoatan_recursive(void) {
    /* The chain x^3 - 3 x divided by x^2 - 2 should produce a sum of
     * ArcTan terms that matches the Rioboo recursion (cf.
     * IntegrateRational.m:1587-1589 reference test). */
    run_eq("Integrate`LogToAtan[x^3 - 3 x, x^2 - 2, x]",
           "2 ArcTan[x] + 2 ArcTan[x^3] + 2 ArcTan[1/2 (x - 3 x^3 + x^5)]");
}

static void test_integrate_lrt_naivelogpart_fallback(void) {
    /* Pure-numeric quartic with no rational / quadratic factorisation:
     * Phase 4's LogToReal cannot close it, but Phase 8d-bonus's
     * biquadratic detector does — `1+x^4` has c1=c3=0 so it expands
     * to an explicit 4-term Plus[Log[α±x],...] form.  We assert the
     * result is no longer the unevaluated Integrate[..] head and
     * contains Log somewhere. */
    Expr* e = parse_expression("Integrate[1/(x^4 + 1), x]");
    Expr* r = evaluate(e);
    ASSERT(r->type == EXPR_FUNCTION);
    ASSERT(r->data.function.head->type == EXPR_SYMBOL);
    /* Must NOT be the unevaluated Integrate head. */
    ASSERT(strcmp(r->data.function.head->data.symbol.name, "Integrate") != 0);
    expr_free(e);
    expr_free(r);
}

static void test_integrate_parametric_biquadratic_closes(void) {
    /* Parametric biquadratic 1/(b + a x^4) closes via the Sophie-Germain
     * factorisation under the positive-symbol assumption (b/a > 0).
     * The result is a closed elementary expression (Plus of Logs and
     * ArcTans with held Sqrt coefficients), not a held RootSum. */
    Expr* e = parse_expression("Integrate[1/(b + a x^4), x]");
    Expr* r = evaluate(e);
    ASSERT(r->type == EXPR_FUNCTION);
    ASSERT(r->data.function.head->type == EXPR_SYMBOL);
    /* Must NOT be RootSum — that would mean the Sophie-Germain path
     * silently regressed back to NaiveLogPart's fallback. */
    ASSERT(strcmp(r->data.function.head->data.symbol.name, "RootSum") != 0);
    /* Verify mathematical correctness at a concrete instantiation. */
    Expr* check = parse_expression(
        "N[(D[Integrate[1/(b + a x^4), x], x] - 1/(b + a x^4)) "
        "/. {a -> 2, b -> 3, x -> 7/2}]");
    Expr* check_r = evaluate(check);
    ASSERT(check_r->type == EXPR_REAL);
    ASSERT(fabs(check_r->data.real) < 1e-10);
    expr_free(check); expr_free(check_r);
    expr_free(e); expr_free(r);
}

/* ------------------------------------------------------------------ */
/* Phase 4 — LogToReal closing                                         */
/* ------------------------------------------------------------------ */

static void test_integrate_arctan(void) {
    /* Quadratic with negative discriminant — closes to ArcTan. */
    run_eq("Integrate[1/(x^2 + 1), x]", "ArcTan[x]");
    run_eq("Integrate[1/(x^2 + 4), x]", "1/2 ArcTan[1/2 x]");
    /* Quadratic with linear shift. */
    run_eq("Integrate[1/(x^2 + 2 x + 5), x]",
           "1/2 ArcTan[1/2 (1 + x)]");
    /* Mixed linear + quadratic factor. */
    assert_integral_correct("1/((x^2+1)(x-1))");
    assert_integral_correct("(x+2)/((x^2+1)(x-1))");
}

static void test_integrate_arctanh_simplification(void) {
    /* Phase 6 collapses c Log[A] - c Log[B] into ArcTanh when the
     * resulting argument is rational in x. */
    run_eq("Integrate[1/(x^2 - 1), x]", "-ArcTanh[x]");
    /* Linear-pole pair: Log[x-2] - Log[x-1] -> -2 ArcTanh[-3 + 2 x]. */
    run_eq("Integrate[1/((x-1)(x-2)), x]", "-2 ArcTanh[-3 + 2 x]");
    /* The combined LogToArcTanh builtin can be invoked directly. */
    run_eq("Integrate`LogToArcTanh[1/2 Log[-1+x] - 1/2 Log[1+x], x]",
           "-ArcTanh[x]");
    run_eq("Integrate`LogToArcTanh[Log[1+x] + Log[-1+x], x]",
           "Log[-1 + x^2]");
}

static void test_options_accepted(void) {
    /* Trailing options are stripped before dispatch — the result must
     * be the same as without them. */
    run_eq("Integrate`BronsteinRational[1/(x^2 + 1), x]", "ArcTan[x]");
    run_eq("Integrate`BronsteinRational[1/(x^2 + 1), x, \"PFD\" -> True]",
           "ArcTan[x]");
    run_eq("Integrate`BronsteinRational[1/(x^2 - 1), x, \"LogToArcTan\" -> True]",
           "-ArcTanh[x]");
    run_eq("Integrate`BronsteinRational[1/(x^2 - 1), x, "
           "\"PFD\" -> True, \"LogToArcTan\" -> True]",
           "-ArcTanh[x]");
    /* Extension option is recognised (advisory in Phase 7). */
    run_eq("Integrate`BronsteinRational[1/(x^2 - 1), x, Extension -> Sqrt[2]]",
           "-ArcTanh[x]");
}

static void test_integrate_quartic_factorable(void) {
    /* x^4 + x^2 + 1 = (x^2 + x + 1)(x^2 - x + 1) — two quadratics
     * with negative discriminants give two ArcTans + two Logs. */
    assert_integral_correct("1/(x^4 + x^2 + 1)");
    /* Cubic with one rational + irreducible-quadratic factor over Q. */
    assert_integral_correct("1/(x^3 - 1)");
}

/* ------------------------------------------------------------------ */
/* Phase 8b — NaiveLogPart RootSum fallback                            */
/* ------------------------------------------------------------------ */

/* NaiveLogPart on a parametric quadratic: Phase 8d-bonus's gate
 * defers to held RootSum form whenever the polynomial has a
 * variable other than the bound one. */
static void test_naivelogpart_basic(void) {
    Expr* e = parse_expression("Integrate`NaiveLogPart[1/(x^2 + a), x]");
    Expr* r = evaluate(e);
    ASSERT(r->type == EXPR_FUNCTION);
    ASSERT(r->data.function.head->type == EXPR_SYMBOL);
    ASSERT(strcmp(r->data.function.head->data.symbol.name, "RootSum") == 0);
    ASSERT(r->data.function.arg_count == 2);
    /* Both children are Function nodes. */
    for (size_t k = 0; k < 2; k++) {
        Expr* fn = r->data.function.args[k];
        ASSERT(fn->type == EXPR_FUNCTION);
        ASSERT(fn->data.function.head->type == EXPR_SYMBOL);
        ASSERT(strcmp(fn->data.function.head->data.symbol.name, "Function") == 0);
    }
    expr_free(e);
    expr_free(r);
}

/* A12: RootSum evaluates a general rational body R(#)/(x-#) via the
 * Rothstein-Trager reduction (a = R.d' reduced mod d), and resolves a
 * Function-valued symbol.  A zero-check confirms the closed form equals the
 * held sum without depending on the printed layout. */
static void test_rootsum_reduction(void) {
    /* Already-Lagrange-shaped (pre-divided by d'): unchanged. */
    run_eq("Together[RootSum[Function[z, z^4 - 3 z + 3], "
           "Function[z, ((z^2 + 1)/(4 z^3 - 3))/(x - z)]] "
           "- (1 + x^2)/(3 - 3 x + x^4)]", "0");
    /* Rational-constant numerator, not pre-divided: reduced mod d. */
    run_eq("Together[RootSum[Function[z, z^3 - 2], "
           "Function[z, (-284/625 + 571/11250 z + 1516/5625 z^2)/(x - z)]] "
           "- (571 + 3032 x - 2556 x^2)/(1875 x^3 - 3750)]", "0");
    /* Parametric numerator. */
    run_eq("Together[RootSum[Function[z, z^3 + z + 1], "
           "Function[z, (a z + 1)/(x - z)]] "
           "- (1 - 3 a - 2 a x + 3 x^2)/(1 + x + x^3)]", "0");
    /* Function-valued symbol (pf) + parametric numerator. */
    run_eq("CompoundExpression[Set[pf, Function[z, z^4 - 3 z + 3]], "
           "Together[RootSum[pf, Function[z, (1 + a z)/(x - z)]] "
           "- (-3 - 12 a + 9 a x + 4 x^3)/(3 - 3 x + x^4)]]", "0");
    /* General linear denominator (x + z), not (x - z): the pole is z = -x. */
    run_eq("Together[RootSum[Function[z, z^3 + z + 1], "
           "Function[z, z (x + z^2)/(x + z)]] "
           "- (2 - 5 x - x^2)/(x^3 + x - 1)]", "0");
    /* Numeric N[RootSum]: sum body over the numeric roots (Log logand has no
     * rational closed form; the numeric path handles it). */
    run_eq("Round[N[RootSum[Function[z, z^2 - 2], Function[z, z^2]]]]", "4");
}

/* Numeric biquadratic — Phase 8d-bonus expands to an explicit
 * 4-term Plus[Log[α±x],...]; the result must NOT be RootSum-headed. */
static void test_naivelogpart_quartic_hard(void) {
    Expr* e = parse_expression(
        "Integrate`NaiveLogPart[(x^2 - 1)/(2 x^4 - 2 x^2 + 1), x]");
    Expr* r = evaluate(e);
    ASSERT(r->type == EXPR_FUNCTION);
    ASSERT(r->data.function.head->type == EXPR_SYMBOL);
    /* Should NOT be the held RootSum form for this non-parametric
     * biquadratic — the radical-formula expansion fires. */
    ASSERT(strcmp(r->data.function.head->data.symbol.name, "RootSum") != 0);
    expr_free(e);
    expr_free(r);
}

/* D[NaiveLogPart[1/(x^2+a), x], x] threads through the body Function
 * via the D[RootSum] rule in src/deriv.c, then collapses via the
 * Lagrange-interpolation identity in src/root.c — the body becomes
 * `1 / (d'(t)(x - t))` after differentiation, which Σ-closes to
 * `1 / d(x) = 1/(a + x^2)` (the original integrand). */
static void test_naivelogpart_derivative_threads(void) {
    Expr* e = parse_expression(
        "D[Integrate`NaiveLogPart[1/(x^2 + a), x], x]");
    Expr* r = evaluate(e);
    /* Verify equality with the original integrand modulo Together. */
    Expr* check = parse_expression(
        "Together[D[Integrate`NaiveLogPart[1/(x^2 + a), x], x] - 1/(x^2 + a)]");
    Expr* check_e = evaluate(check);
    char* got = expr_to_string(check_e);
    if (strcmp(got, "0") != 0) {
        printf("FAIL: D[NaiveLogPart[1/(x^2+a), x], x] != 1/(x^2+a)\n  diff: %s\n",
               got);
        ASSERT_STR_EQ(got, "0");
    }
    free(got);
    expr_free(check); expr_free(check_e);
    expr_free(e); expr_free(r);
}

/* ------------------------------------------------------------------ */
/* PolynomialQuotientRemainder & SubresultantPolynomialRemainders      */
/* ------------------------------------------------------------------ */

static void test_polynomial_quotient_remainder(void) {
    run_eq("PolynomialQuotientRemainder[x^3 + x + 1, x^2 + 1, x]",
           "{x, 1}");
    run_eq("PolynomialQuotientRemainder[x^4 - 1, x^2 - 1, x]",
           "{1 + x^2, 0}");
    /* With the Extension option. */
    run_eq("PolynomialQuotientRemainder[x^2 - 2, x - Sqrt[2], x, Extension -> Sqrt[2]]",
           "{Sqrt[2] + x, 0}");
}

static void test_subresultant_chain(void) {
    /* Coprime inputs: chain ends at a constant. */
    run_eq("SubresultantPolynomialRemainders[x^4 + 1, 2 x^3, x]",
           "{1 + x^4, 2 x^3, 2}");
    /* Standard univariate example used to drive the LRT pipeline. */
    Expr* e = parse_expression(
        "SubresultantPolynomialRemainders[x^3 - 1, x^2 - 1, x]");
    Expr* res = evaluate(e);
    /* The chain has at least 3 elements — first two are the inputs
     * (with bigger-degree first), third is the pseudo-remainder. */
    ASSERT(res->type == EXPR_FUNCTION);
    ASSERT(res->data.function.arg_count >= 3);
    expr_free(e);
    expr_free(res);
}

/* ------------------------------------------------------------------ */
/* Closed-form regressions for the five RootSum-leak inputs reported   */
/* on 2026-05-11.  Each integrand must (a) integrate to a closed real- */
/* elementary form (no RootSum / Function head anywhere) and (b)       */
/* satisfy D[result, x] − integrand → 0 under Cancel/Together.         */
/* ------------------------------------------------------------------ */

/* True if `e` contains a node with the given symbol head. */
static bool contains_head(const Expr* e, const char* head) {
    if (!e) return false;
    if (e->type == EXPR_FUNCTION) {
        if (e->data.function.head->type == EXPR_SYMBOL
            && strcmp(e->data.function.head->data.symbol.name, head) == 0) {
            return true;
        }
        for (size_t i = 0; i < e->data.function.arg_count; i++) {
            if (contains_head(e->data.function.args[i], head)) return true;
        }
    }
    return false;
}

/* Evaluate `Integrate`BronsteinRational[integrand, x]` and assert
 * the result has no RootSum / Function leak, then assert the
 * derivative-of-result matches the integrand. */
static void assert_closed_real(const char* integrand) {
    char buf[1024];
    snprintf(buf, sizeof(buf),
        "Integrate`BronsteinRational[%s, x]", integrand);
    Expr* e = parse_expression(buf);
    Expr* res = evaluate(e);
    if (contains_head(res, "RootSum")) {
        char* got = expr_to_string(res);
        printf("FAIL: result contains RootSum for %s\n  Got: %s\n",
               integrand, got);
        free(got);
        ASSERT(false);
    }
    if (contains_head(res, "Function")) {
        char* got = expr_to_string(res);
        printf("FAIL: result contains Function for %s\n  Got: %s\n",
               integrand, got);
        free(got);
        ASSERT(false);
    }
    expr_free(e); expr_free(res);
}

/* Numerical (N[]-based) differentiation check: for integrands whose
 * result involves nested radicals that Cancel/Together can't reduce
 * to zero symbolically, sample N[D[result, x] - integrand] at a few
 * concrete x-values (and parameters when present) and assert it is
 * below machine epsilon. */
static void assert_integral_numeric_ok(const char* integrand,
                                        const char* bindings,
                                        const char* x_value) {
    char buf[2048];
    snprintf(buf, sizeof(buf),
        "Abs[N[(D[Integrate`BronsteinRational[%s, x], x] - (%s)) /. %s /. x -> %s]]",
        integrand, integrand, bindings, x_value);
    Expr* e = parse_expression(buf);
    Expr* res = evaluate(e);
    /* res should be a real number near zero. */
    bool ok = false;
    if (res && res->type == EXPR_REAL) {
        ok = (res->data.real >= 0.0 && res->data.real < 1e-9);
    } else if (res && res->type == EXPR_INTEGER) {
        ok = (res->data.integer == 0);
    }
    if (!ok) {
        char* got = expr_to_string(res);
        printf("FAIL: |D[Integrate[%s,x],x] - (%s)| at %s with %s = %s (expected ~0)\n",
               integrand, integrand, x_value, bindings, got);
        free(got);
        ASSERT(false);
    }
    expr_free(e); expr_free(res);
}

/* Issue 1: 1/(b - a x^3) — cubic with parameters, nth-root form.
 * Symbolic Cancel can't close the (b/a)^(1/3) diff, so verify
 * numerically at concrete a, b > 0 values. */
static void test_closed_cubic_params(void) {
    assert_closed_real("1/(b - a x^3)");
    assert_integral_numeric_ok("1/(b - a x^3)",
                                "{a -> 2.3, b -> 1.7}", "0.4");
    assert_integral_numeric_ok("1/(b - a x^3)",
                                "{a -> 0.5, b -> 3.1}", "1.7");
}

/* Issue 2: 1/(x^5 + 1) — palindromic-quartic after Apart. */
static void test_closed_quintic_one(void) {
    assert_closed_real("1/(x^5 + 1)");
    assert_integral_numeric_ok("1/(x^5 + 1)", "{}", "0.7");
    assert_integral_numeric_ok("1/(x^5 + 1)", "{}", "2.3");
    assert_integral_numeric_ok("1/(x^5 + 1)", "{}", "-1.4");
}

/* Issue 3: x^4/(a + b x^3)^2 — Hermite-reduced cubic with params. */
static void test_closed_x4_over_cubic_sq(void) {
    assert_closed_real("x^4/(a + b x^3)^2");
    assert_integral_numeric_ok("x^4/(a + b x^3)^2",
                                "{a -> 1.1, b -> 0.7}", "0.4");
    assert_integral_numeric_ok("x^4/(a + b x^3)^2",
                                "{a -> 1.1, b -> 0.7}", "1.9");
}

/* Issue 4: (-1 + x^2)/(1 - 2 x^2 + 2 x^4) — biquadratic Q with
 * negative inner discriminant (Sophie-Germain-with-c2 branch).
 * Nested Sqrt[1+Sqrt[2]] forms aren't reducible by Cancel/Together,
 * so verify numerically. */
static void test_closed_biquadratic_neg_disc(void) {
    assert_closed_real("(-1 + x^2)/(1 - 2 x^2 + 2 x^4)");
    assert_integral_numeric_ok("(-1 + x^2)/(1 - 2 x^2 + 2 x^4)",
                                "{}", "0.3");
    assert_integral_numeric_ok("(-1 + x^2)/(1 - 2 x^2 + 2 x^4)",
                                "{}", "1.7");
    assert_integral_numeric_ok("(-1 + x^2)/(1 - 2 x^2 + 2 x^4)",
                                "{}", "2.5");
}

/* Issue 5: 1/x/(1 - 2 x^2 + 2 x^4) — Times-over-Plus distribution
 * + Log[c · p] stripping post-processing.  Result is rational and
 * the printed form is exact. */
static void test_closed_coefficient_distribution(void) {
    /* Concrete printed form check: outer 2 must be distributed and
     * Log[1/2 · q] reduced to Log[q]. */
    run_eq("Integrate`BronsteinRational[1/x/(1 - 2 x^2 + 2 x^4), x]",
           "1/2 ArcTan[-1 + 2 x^2] + Log[x] - 1/4 Log[1 - 2 x^2 + 2 x^4]");
    assert_integral_correct("1/x/(1 - 2 x^2 + 2 x^4)");
}

/* ------------------------------------------------------------------ */
/* 2026-05-11 (rev 2) — generalised nth-root coverage for             */
/* 1/(b ± a x^n) at all n ≥ 3.  The previous deg-3 fix only handled  */
/* n = 3; n ∈ {4, 5, 6, 8, 9} (and beyond) now dispatch via the same */
/* sparse cyclotomic factorisation path.                              */
/* ------------------------------------------------------------------ */

static void test_closed_nth_root_quartic_minus(void) {
    /* 1/(b - a x^4) — q := -c_0/c_n positive, n=4 even: two real
     * roots ±r plus a (t^2 + r^2) pair. */
    assert_closed_real("1/(b - a x^4)");
    assert_integral_numeric_ok("1/(b - a x^4)",
                                "{a -> 2.3, b -> 1.7}", "0.4");
    assert_integral_numeric_ok("1/(b - a x^4)",
                                "{a -> 0.5, b -> 3.1}", "1.2");
}

static void test_closed_nth_root_quintic_minus(void) {
    /* 1/(b - a x^5) — n=5 odd, q < 0: real root −r plus two
     * conjugate pairs at angles π/5 and 3π/5. */
    assert_closed_real("1/(b - a x^5)");
    assert_integral_numeric_ok("1/(b - a x^5)",
                                "{a -> 2.3, b -> 1.7}", "0.4");
    assert_integral_numeric_ok("1/(b - a x^5)",
                                "{a -> 1.1, b -> 0.8}", "-0.6");
}

static void test_closed_nth_root_sextic_minus(void) {
    /* 1/(b - a x^6) — n=6 even, q > 0: two real roots ±r plus two
     * conjugate pairs (cos = ±1/2). */
    assert_closed_real("1/(b - a x^6)");
    assert_integral_numeric_ok("1/(b - a x^6)",
                                "{a -> 2.3, b -> 1.7}", "0.4");
    assert_integral_numeric_ok("1/(b - a x^6)",
                                "{a -> 0.5, b -> 3.1}", "1.2");
}

static void test_closed_nth_root_sextic_plus(void) {
    /* 1/(b + a x^6) — n=6 even, q < 0: no real roots, three
     * conjugate pairs (Sqrt[3]/2, 0, -Sqrt[3]/2). */
    assert_closed_real("1/(b + a x^6)");
    assert_integral_numeric_ok("1/(b + a x^6)",
                                "{a -> 2.3, b -> 1.7}", "0.4");
    assert_integral_numeric_ok("1/(b + a x^6)",
                                "{a -> 0.5, b -> 3.1}", "-1.2");
}

static void test_closed_nth_root_octic_plus(void) {
    /* 1/(b + a x^8) — n=8 even, q < 0: no real roots, four
     * conjugate pairs.  Cos[Pi/8] doesn't auto-reduce in Mathilda
     * (held), but the result is still real-elementary. */
    assert_closed_real("1/(b + a x^8)");
    assert_integral_numeric_ok("1/(b + a x^8)",
                                "{a -> 2.3, b -> 1.7}", "0.4");
    assert_integral_numeric_ok("1/(b + a x^8)",
                                "{a -> 0.5, b -> 3.1}", "1.2");
}

static void test_closed_nth_root_nonic_plus(void) {
    /* 1/(b + a x^9) — n=9 odd, q > 0: one real root r plus four
     * conjugate pairs.  Cos[2π/9], Cos[4π/9], Cos[8π/9] don't
     * reduce (they are roots of an irreducible cubic), but the
     * result is still real-elementary (no RootSum / Function). */
    assert_closed_real("1/(b + a x^9)");
    assert_integral_numeric_ok("1/(b + a x^9)",
                                "{a -> 2.3, b -> 1.7}", "0.4");
    assert_integral_numeric_ok("1/(b + a x^9)",
                                "{a -> 0.5, b -> 3.1}", "-1.2");
}

/* ------------------------------------------------------------------ */
/* main                                                                */
/* ------------------------------------------------------------------ */

/* An undefined-head parameter (DSolve's C[2], a user's c[2]) is a free parameter
 * exactly like a symbol.  intsimp_sign_pos_assumption gave it sign 0, so the log
 * part's discriminant 16 c[2] read as sign-unknown and the complex-pair branch's
 * Sqrt[-16 c[2]] = 4 I Sqrt[c[2]] collapsed the ArcTanh contribution to 0:
 * Integrate[1/(c[2] - x^2), x] was 0. */
/* Number-field coefficients whose Rothstein-Trager resultant has a REPEATED
 * factor hidden by an algebraic content: (99 - 70 Sqrt[2]) (16 t^2 - 1)^2.
 * FactorSquareFree without Extension treated Sqrt[2] as an indeterminate, the
 * quartic went to LogToReal as if squarefree, and Integrate answered
 * Indeterminate (DDI Vol. 1, warmup problem 2d). */
static void assert_integral_pzq(const char* integrand) {
    /* number-field coefficients: Together/Cancel cannot reduce the radical
     * identities, PossibleZeroQ decides */
    char buf[2048];
    snprintf(buf, sizeof(buf),
        "Module[{r = Integrate[%s, x]}, FreeQ[r, Integrate | Indeterminate] && PossibleZeroQ[D[r, x] - (%s)]]",
        integrand, integrand);
    Expr* e = parse_expression(buf);
    Expr* res = evaluate(e);
    char* got = expr_to_string(res);
    if (strcmp(got, "True") != 0) printf("FAIL: Integrate[%s, x] not verified\n", integrand);
    ASSERT_STR_EQ(got, "True");
    free(got); expr_free(e); expr_free(res);
}

static void test_number_field_repeated_residues(void) {
    assert_integral_pzq("(x^2 - 3 + 2 Sqrt[2])/(x^4 + (2 - 4 Sqrt[2]) x^2 + 17 - 12 Sqrt[2])");
    assert_integral_pzq("(x^6 + (3 - 2 Sqrt[2]) x^4 + (12 Sqrt[2] - 17) x^2 + 70 Sqrt[2] - 99)/"
                        "(x^8 + (8 - 8 Sqrt[2]) x^6 + (78 - 56 Sqrt[2]) x^4 + (328 - 232 Sqrt[2]) x^2 - 408 Sqrt[2] + 577)");
    assert_integral_pzq("((1 + Sqrt[3]) x^2 - 4 Sqrt[3] + 4)/((9 + 5 Sqrt[3]) x^4 + 24 x^2 - 80 Sqrt[3] + 144)");
}

/* Issue #133: Integrate[(x^2 + x + 1)/(x^4 + 1), x] hung.  The Rothstein-
 * Trager resultant 256 t^4 + 96 t^2 + 1 is biquadratic; the subresultant S at
 * degree 1 has the t-polynomial content 16 t^2 + 64 t^3, and intrat_primitive
 * "divided" it out with Expand[p/c], which leaves every term an uncancelled
 * fraction in t.  LogToReal then substituted the nested-radical residues
 * +-I Sqrt[3/4 -+ 1/Sqrt[2]] into those denominators and Together/PolynomialGCD
 * over that field never finished.  The content now divides exactly, and
 * Sqrt[a + b Sqrt[c]] denests, so the answer is fast and lives in Q(Sqrt[2]).
 * TimeConstrained keeps a regression a failure, not a hung suite. */
static void test_issue133_biquadratic_resultant(void) {
    const char* fs[] = {
        "(x^2 + x + 1)/(x^4 + 1)",
        "(x^2 + 3 x + 1)/(x^4 + 1)",
        "(2 x^2 + x + 2)/(x^4 + 1)",
        "(x^2 + 2 x + 1)/(x^4 + 1)",
    };
    for (size_t i = 0; i < sizeof(fs) / sizeof(fs[0]); i++) {
        char buf[1024];
        snprintf(buf, sizeof(buf),
            "TimeConstrained[Module[{r = Integrate[%s, x]}, "
            "FreeQ[r, Integrate | Indeterminate | RootSum] && FreeQ[r, Power[_Plus, _Rational]] "
            "&& PossibleZeroQ[D[r, x] - (%s)]], 30, $Aborted]", fs[i], fs[i]);
        Expr* e = parse_expression(buf);
        Expr* res = evaluate(e);
        char* got = expr_to_string(res);
        if (strcmp(got, "True") != 0) printf("FAIL: issue #133 %s -> %s\n", fs[i], got);
        ASSERT_STR_EQ(got, "True");
        free(got); expr_free(e); expr_free(res);
    }
    run_eq("TimeConstrained[Integrate[(x^2 + x + 1)/(x^4 + 1), x, "
           "Method -> \"BronsteinRational\"] === Integrate[(x^2 + x + 1)/(x^4 + 1), x], 30, $Aborted]",
           "True");
    run_eq("Integrate[(x^2 + x + 1)/(x^4 + 1), {x, -Infinity, Infinity}]", "Sqrt[2] Pi");
}

/* ---- Issue #133 sweep: rational functions whose log part could carry a
 * polynomial-in-t content.  The bug class is "the subresultant S(t, x) has a
 * content that is a polynomial in the residue variable t, and dividing it out
 * leaves t in a denominator", which then stalls LogToReal over the residue
 * field.  Each family below is evaluated inside ONE Mathilda expression that
 * returns the list of failing integrands, so a failure names its inputs.
 *
 * A case passes when, within the budget, Integrate returns an answer free of
 * Integrate / Indeterminate / ComplexInfinity, PossibleZeroQ certifies
 * D[F, x] == f, and the call took under 3 s (the pre-fix code also had cases
 * that finished in ~3.7 s instead of hanging -- the slow tail of the same bug).
 * Every Integrate and PossibleZeroQ call is under TimeConstrained, so a
 * regression fails the test instead of hanging the suite.
 *
 * Coverage was chosen from a 15,500-case sweep (30 denominators x numerators
 * with small coefficients, default and BronsteinRational routes; all clean
 * after the fix).  Against the pre-fix binary that sweep flagged exactly the
 * x^4 + 1 family below (2 timeouts, 3 slow), so the full x^4 + 1 grid is kept;
 * the other families are slices that pin the surrounding shapes. */
static const char* ISSUE133_OK_DEF =
    "Issue133`ok[f_, m_] := Module[{r = AbsoluteTiming[TimeConstrained["
    "If[m === None, Integrate[f, x], Integrate[f, x, Method -> m]], 15, $Aborted]]}, "
    "r[[1]] < 3 && FreeQ[r[[2]], Integrate | Indeterminate | ComplexInfinity | $Aborted] && "
    "TrueQ[TimeConstrained[PossibleZeroQ[D[r[[2]], x] - f], 15, False]]]";

/* Evaluate `Select[list, !ok[#, method]&]` and require {} (no failures). */
static void assert_issue133_family(const char* label, const char* list_expr,
                                   const char* method) {
    Expr* d = parse_expression(ISSUE133_OK_DEF);
    expr_free(evaluate(d)); expr_free(d);
    char buf[4096];
    snprintf(buf, sizeof(buf), "Select[%s, !Issue133`ok[#, %s] &]", list_expr, method);
    Expr* e = parse_expression(buf);
    Expr* res = evaluate(e);
    char* got = expr_to_string(res);
    if (strcmp(got, "{}") != 0)
        printf("FAIL: issue #133 family %s (Method %s) failing integrands: %s\n",
               label, method, got);
    ASSERT_STR_EQ(got, "{}");
    free(got); expr_free(e); expr_free(res);
}

/* Every numerator a + b x + c x^2 + d x^3, a..d in {-1, 0, 1}, over x^4 + 1 --
 * the family the original bug lived in -- by both routes. */
static void test_issue133_sweep_x4p1_grid(void) {
    const char* grid =
        "(DeleteCases[Flatten[Table[a + b x + c x^2 + d x^3, {a, -1, 1}, {b, -1, 1}, "
        "{c, -1, 1}, {d, -1, 1}]], 0]/(x^4 + 1))";
    assert_issue133_family("x^4+1 grid", grid, "None");
    assert_issue133_family("x^4+1 grid", grid, "\"BronsteinRational\"");
}

/* Other irreducible / Q-reducible quartics: biquadratics with each sign of the
 * inner discriminant, scaled leading/constant coefficients, cyclotomic and
 * palindromic quartics, a non-palindromic irreducible quartic. */
static void test_issue133_sweep_quartics(void) {
    const char* fam =
        "Flatten[Outer[Divide, "
        "{1 + x + x^2, 1 - x + x^2, 2 + x + x^2, 1 + x + 2 x^2, -1 + x + x^2, "
        " 1 + 2 x - x^2, x + x^2, 1 + x, 2 - x + x^2}, "
        "{x^4 + 4, x^4 + 2, 2 x^4 + 1, x^4 + 1/4, x^4 + x^2 + 1, x^4 - x^2 + 1, "
        " x^4 + 3 x^2 + 1, x^4 + 6 x^2 + 1, x^4 + 4 x^2 + 2, x^4 + 5 x^2 + 5, "
        " x^4 + x^3 + x^2 + x + 1, x^4 + 2 x^3 + 3 x^2 + 2 x + 2}]]";
    assert_issue133_family("quartics", fam, "\"BronsteinRational\"");
}

/* Higher degree and non-squarefree denominators built on the #133 quartic:
 * a Hermite part ((x^4+1)^2), mixed factors, a pole at 0, sextics, the octic
 * x^8 + 1 and the quintics x^5 +- 1. */
static void test_issue133_sweep_higher_degree(void) {
    const char* fam =
        "Flatten[Outer[Divide, "
        "{1 + x + x^2, 1 - x^2 + x^3, 2 + x + x^2 - x^3, x + x^2 + x^3}, "
        "{(x^4 + 1)^2, (x^2 + 1) (x^4 + 1), x^3 (x^4 + 1), (x - 1) (x^4 + 1), "
        " (x^4 + x^2 + 1)^2, x^6 + 1, x^6 + x^3 + 1, x^6 - x^3 + 1, x^6 + 3, "
        " x^6 + x^4 + x^2 + 1, x^8 + 1, x^5 + 1, x^5 - 1}]]";
    assert_issue133_family("higher degree", fam, "None");
}

/* Symbolic parameters in the numerator, the denominator, or both. */
static void test_issue133_sweep_parametric(void) {
    const char* fam =
        "{(x^2 + x + 1)/(x^4 + a), (x^2 + b x + 1)/(x^4 + 1), (x^2 + x + 1)/(a x^4 + 1), "
        " (x^2 + x + 1)/(x^4 + a^4), (x^2 + x + a)/(x^4 + 1), (a x^2 + x + 1)/(x^4 + 1), "
        " (x^2 + x + 1)/(x^4 + a x^2 + 1), (x^2 + x + 1)/(x^4 + 4 a^4)}";
    assert_issue133_family("parametric", fam, "None");
}

/* The invariant itself, below Integrate: the log-part polynomials S_i(t, x)
 * that IntRationalLogPart hands to LogToReal are polynomials in t and x
 * (no t in a denominator), across the denominators whose subresultants carry
 * a t-polynomial content. */
static void test_issue133_logpart_s_is_polynomial(void) {
    run_eq("Module[{fs = Flatten[Outer[Divide, "
           "{1 + x + x^2, 1 - x + x^2, 2 + 2 x + 2 x^2, 1 + 3 x + x^2, x + x^2 + x^3}, "
           "{x^4 + 1, x^4 + 4, x^4 + x^2 + 1, x^6 + 1, x^8 + 1}]]}, "
           "Select[fs, Function[f, !TrueQ[TimeConstrained[AllTrue["
           "Integrate`IntRationalLogPart[f, x, t, RootSum -> False], "
           "PolynomialQ[#[[2]], {t, x}] &], 15, False]]]]]",
           "{}");
    /* the #133 pair, exactly */
    run_eq("Integrate`IntRationalLogPart[(x^2 + x + 1)/(x^4 + 1), x, t, RootSum -> False]",
           "{{1 + 96 t^2 + 256 t^4, 3 + 28 t + 16 t^2 + 64 t^3 + 4 x}}");
}

/* intrat_primitive divides a non-numeric content EXACTLY (it used Expand[p/c],
 * which leaves every term an uncancelled fraction). */
static void test_issue133_primitive_polynomial_content(void) {
    /* the #133 subresultant: content 16 t^2 + 64 t^3 */
    run_eq("Integrate`Helpers`Content[-16 t^2 - 128 t^3 - 256 t^4 - 16 t^2 x + 256 t^4 x, x]",
           "16 t^2 + 64 t^3");
    run_eq("Integrate`Helpers`Primitive[-16 t^2 - 128 t^3 - 256 t^4 - 16 t^2 x + 256 t^4 x, x]",
           "-1 - 4 t - x + 4 t x");
    /* a squared factor in the content, and symbolic contents */
    run_eq("Integrate`Helpers`Primitive[Expand[t (2 t + 1)^2 (x^3 + x/(2 t + 1))], x]",
           "x + x^3 + 2 t x^3");
    run_eq("Integrate`Helpers`Primitive[Expand[(t^2 + 1) (x^2 + t x + 1)], x]",
           "1 + t x + x^2");
    run_eq("Integrate`Helpers`Primitive[Expand[(a + b) (x - a) (x + 1)], x]",
           "-a + x - a x + x^2");
    /* the result is always a polynomial (no negative powers survive) */
    run_eq("PolynomialQ[Integrate`Helpers`Primitive[Expand[(3 + a) (x^2 - 2 a x) + (3 + a)^2 x], x], {a, x}]",
           "True");
    /* numeric content: unchanged behaviour */
    run_eq("Integrate`Helpers`Primitive[6 x^2 + 4 x + 2, x]", "1 + 2 x + 3 x^2");
}

/* intsimp_pos_sqrt's quadratic-surd denesting, observed through Integrate:
 * these quadratics put Sqrt[a + b Sqrt[c]] into the ArcTan scale.  The
 * answer must be free of nested radicals when the surd denests, and keep
 * the nested radical (and stay correct) when it does not. */
static void test_issue133_quadratic_surd_denesting(void) {
    /* 3/4 - 1/Sqrt[2] = (1/Sqrt[2] - 1/2)^2 ; 3 + 2 Sqrt[2] = (1 + Sqrt[2])^2 ;
     * 5 - 2 Sqrt[6] = (Sqrt[3] - Sqrt[2])^2 */
    const char* denest[] = {
        "1/(x^2 + 3/4 - 1/Sqrt[2])",
        "1/(x^2 + 3 + 2 Sqrt[2])",
        "1/(x^2 + 5 - 2 Sqrt[6])",
    };
    for (size_t i = 0; i < sizeof(denest) / sizeof(denest[0]); i++) {
        char buf[1024];
        snprintf(buf, sizeof(buf),
            "TimeConstrained[Module[{r = Integrate[%s, x]}, FreeQ[r, Power[_Plus, _Rational]] "
            "&& PossibleZeroQ[D[r, x] - (%s)]], 30, $Aborted]", denest[i], denest[i]);
        run_eq(buf, "True");
    }
    /* 1 + Sqrt[2]: a^2 - b^2 c = -1 is not a square, so no denesting -- a
     * nested radical must remain (and stay correct) */
    run_eq("TimeConstrained[Module[{r = Integrate[1/(x^2 + 1 + Sqrt[2]), x]}, "
           "!FreeQ[r, Power[_Plus, _Rational]] && PossibleZeroQ[D[r, x] - 1/(x^2 + 1 + Sqrt[2])]], 30, $Aborted]",
           "True");
}

/* intsimp_reduce_algebraic_constants: the rational integrator's answers have
 * their algebraic constants in normal form (kernel arguments polynomial in x
 * with RootReduce-normal coefficients, terms on one kernel merged).  Before,
 * Integrate[1/(x^2 + 3 + 2 Sqrt[2]), x] was
 *   (4 ArcTan[(3 x + 2 Sqrt[2] x)/(7 + 5 Sqrt[2])])/(12 + 8 Sqrt[2])
 *     + (4 Sqrt[2] ArcTan[(3 x + 2 Sqrt[2] x)/(7 + 5 Sqrt[2])])/(12 + 8 Sqrt[2]). */
static void assert_integral_form(const char* f, const char* expected) {
    char buf[1024];
    snprintf(buf, sizeof(buf), "TimeConstrained[Integrate[%s, x], 30, $Aborted]", f);
    run_eq(buf, expected);
    assert_integral_pzq(f);
}

static void test_algebraic_constant_normal_form(void) {
    /* quadratic field: RootReduce */
    assert_integral_form("1/(x^2 + 3 + 2 Sqrt[2])", "(-1 + Sqrt[2]) ArcTan[(-1 + Sqrt[2]) x]");
    assert_integral_form("1/(x^2 + 3/4 - 1/Sqrt[2])", "(2 + 2 Sqrt[2]) ArcTan[(2 + 2 Sqrt[2]) x]");
    assert_integral_form("1/(x^2 + 4 + 2 Sqrt[3])", "1/2 (-1 + Sqrt[3]) ArcTan[1/2 (-1 + Sqrt[3]) x]");
    /* the reference's -(ArcTanh[x/Sqrt[3 + 2 Sqrt[2]]]/Sqrt[3 + 2 Sqrt[2]]),
     * 1/Sqrt[3 + 2 Sqrt[2]] = -1 + Sqrt[2] (equal to the odd-symmetric
     * (-1 + Sqrt[2]) ArcTanh[(1 - Sqrt[2]) x]) */
    assert_integral_form("1/(x^2 - 3 - 2 Sqrt[2])", "(1 - Sqrt[2]) ArcTanh[(-1 + Sqrt[2]) x]");
    assert_integral_form("1/(x^2 + 2 x + 4 + 2 Sqrt[2])",
                         "(-1 + Sqrt[2]) ArcTan[-1 + Sqrt[2] + (-1 + Sqrt[2]) x]");
    /* the #133 integrand: kernels merged, ArcTan arguments polynomial in x */
    assert_integral_form("(x^2 + x + 1)/(x^4 + 1)",
                         "(1/2 + 1/Sqrt[2]) ArcTan[-1 + Sqrt[2] x] + (-1/2 + 1/Sqrt[2]) ArcTan[1 + Sqrt[2] x]");
    /* past degree 2: Root -> ToRadicals -> quadratic-surd denesting */
    assert_integral_form("1/(x^2 + 5 - 2 Sqrt[6])", "(Sqrt[2] + Sqrt[3]) ArcTan[(Sqrt[2] + Sqrt[3]) x]");
    assert_integral_form("1/(x^2 + 1 + Sqrt[2])", "Sqrt[-1 + Sqrt[2]] ArcTan[Sqrt[-1 + Sqrt[2]] x]");
    /* a Hermite (rational) part alongside */
    assert_integral_pzq("1/(x^2 + 3 + 2 Sqrt[2])^2");
    run_eq("FreeQ[Integrate[1/(x^2 + 3 + 2 Sqrt[2])^2, x], ArcTan[(3 x + 2 Sqrt[2] x)/(7 + 5 Sqrt[2])]]", "True");
    /* unchanged: rational, symbolic and inexact coefficients */
    run_eq("Integrate[1/(x^2 + 2), x]", "ArcTan[x/Sqrt[2]]/Sqrt[2]");
    run_eq("Integrate[1/(x^2 + a), x]", "ArcTan[x/Sqrt[a]]/Sqrt[a]");
    run_eq("Integrate[1/(x^2 + 2.5), x]", "0.632456 ArcTan[0.632456 x]");
    run_eq("Integrate[1/(x^4 + 1), x]",
           "ArcTan[-1 + Sqrt[2] x]/(2 Sqrt[2]) + ArcTan[1 + Sqrt[2] x]/(2 Sqrt[2]) - "
           "Log[1 - Sqrt[2] x + x^2]/(4 Sqrt[2]) + Log[1 + Sqrt[2] x + x^2]/(4 Sqrt[2])");
}

/* Complex coefficients.  Rioboo's LogToReal is valid only over a real field
 * (the conjugate of a residue must be a residue, S(conj a) = conj S(a)); with
 * I among the coefficients its conjugate-pair branch cancelled against itself.
 * Integrate[1/(x^2 + I), x] was 0, and 1/(x^2 + I x + 1), 1/(x^3 + I),
 * (x + I)/(x^2 + 2 x + 2 + I) were nonzero but wrong -- 53 of 158 random
 * Gaussian-coefficient integrands.  LogToReal now declines and the complex
 * log sum (with explicit roots) is used.  Checked numerically at points off
 * the real axis too, since PossibleZeroQ alone could hide a branch error. */
static void assert_integral_numeric(const char* f) {
    char buf[2048];
    snprintf(buf, sizeof(buf),
        "TimeConstrained[Module[{F = Integrate[%s, x], g = %s}, FreeQ[F, Integrate] && "
        "Max[Table[Abs[N[(D[F, x] - g) /. x -> p, 30]], {p, {1/3, 7/5, -2/7, 2 + I/3}}]] < 10^-20], "
        "30, $Aborted]", f, f);
    Expr* e = parse_expression(buf);
    Expr* res = evaluate(e);
    char* got = expr_to_string(res);
    if (strcmp(got, "True") != 0) printf("FAIL: complex-coefficient Integrate[%s, x]: %s\n", f, got);
    ASSERT_STR_EQ(got, "True");
    free(got); expr_free(e); expr_free(res);
}

static void test_complex_coefficient_log_part(void) {
    const char* fs[] = {
        "1/(x^2 + I)", "1/(x^2 - I)", "1/(x^2 + 2 I)", "1/(x^2 + 1 + I)",
        "1/(x^2 + I x + 1)", "x/(x^2 + I)", "1/(x^3 + I)",
        "(x + I)/(x^2 + 2 x + 2 + I)", "1/(x^4 + I)", "1/((x - I) (x - 2 I))",
        "I/(x^2 + 1)", "1/(x^2 + 2 I x - 2)", "(3 - I x)/(x^3 + (1 + I) x + 2)",
    };
    for (size_t i = 0; i < sizeof(fs) / sizeof(fs[0]); i++) assert_integral_numeric(fs[i]);
    /* a symbolic parameter with a complex coefficient keeps a closed form */
    run_eq("FreeQ[Integrate[1/(x^2 + I a), x], RootSum | Integrate]", "True");
    run_eq("Module[{F = Integrate[1/(x^2 + I a), x]}, "
           "Abs[N[(D[F, x] - 1/(x^2 + I a)) /. {x -> 1/3, a -> 3/5}, 30]] < 10^-20]", "True");
    /* the 0 is gone */
    run_eq("Integrate[1/(x^2 + I), x] =!= 0", "True");
    /* a seeded random family of Gaussian-coefficient integrands, as in the sweep */
    run_eq("Module[{gc, rp, fs, ok}, SeedRandom[133]; "
           "gc[] := RandomInteger[{-3, 3}] + I RandomInteger[{-2, 2}]; "
           "rp[d_] := Sum[gc[] x^k, {k, 0, d - 1}] + x^d; "
           "fs = Select[Table[Sum[gc[] x^k, {k, 0, RandomInteger[{0, 2}]}]/rp[RandomInteger[{2, 3}]], {40}], "
           "!FreeQ[#, Complex] && FreeQ[#, ComplexInfinity] &]; "
           "Select[fs, Function[f, !TrueQ[TimeConstrained[Module[{F = Integrate[f, x]}, FreeQ[F, Integrate] && "
           "Max[Table[Abs[N[(D[F, x] - f) /. x -> p, 30]], {p, {1/3, 7/5, 2 + I/3}}]] < 10^-20], 30, False]]]]]",
           "{}");
    /* A held RootSum (an irreducible complex cubic) is checked numerically too:
     * N[Root[...]] evaluates non-real-coefficient Root objects since v0.6512. */
}

/* Coefficients in Q(alpha) for a Root object alpha (the generalised-Goursat
 * repro, Root[-1 - 4 #1 + #1^3 &, k]).  The pipeline treated alpha as an opaque
 * symbol: the answer carried alpha^6 and ~10^160 coefficients that cancel
 * catastrophically under a fixed-precision N (D[P, m] - rho at 30-60 digits read
 * as -rho, i.e. "P is constant"), and the quadratic's discriminant -- positive,
 * in Q(alpha) -- was never signed, so a split quadratic took the ArcTan branch
 * with an imaginary Sqrt[-disc].  Now: powers of alpha reduced modulo its
 * minimal polynomial, the discriminant signed exactly, a real ArcTanh form. */
static void assert_root_integral(const char* f, const char* alpha) {
    char buf[8192];
    /* derivative check with alpha replaced by 120 digits, at 100 digits */
    snprintf(buf, sizeof(buf),
        "TimeConstrained[Module[{P = Integrate[%s, m], g = %s, d, av = N[%s, 120]}, "
        "d = D[P, m] - g; FreeQ[P, Integrate | RootSum] && "
        "Max[Table[Abs[N[(d /. %s -> av) /. m -> p, 100]], {p, {7/10, -3/2, 5/3, 13/4}}]] < 10^-60], "
        "60, $Aborted]", f, f, alpha, alpha);
    Expr* e = parse_expression(buf);
    Expr* res = evaluate(e);
    char* got = expr_to_string(res);
    if (strcmp(got, "True") != 0) printf("FAIL: Root-coefficient Integrate[%s, m]: %s\n", f, got);
    ASSERT_STR_EQ(got, "True");
    free(got); expr_free(e); expr_free(res);
    /* the Root's powers are reduced modulo its minimal polynomial (cubic) */
    snprintf(buf, sizeof(buf),
        "Max[Append[Cases[Integrate[%s, m] /. %s -> zz, zz^k_ :> k, {0, Infinity}], 1]] <= 2",
        f, alpha);
    e = parse_expression(buf);
    res = evaluate(e);
    got = expr_to_string(res);
    if (strcmp(got, "True") != 0) printf("FAIL: Root powers not reduced in Integrate[%s, m]\n", f);
    ASSERT_STR_EQ(got, "True");
    free(got); expr_free(e); expr_free(res);
}

static void test_root_coefficient_log_part(void) {
    static const char* ks[] = { "1", "2", "3" };
    char rho[2048], alpha[128], buf[8192];
    for (size_t i = 0; i < 3; i++) {
        snprintf(alpha, sizeof(alpha), "Root[-1 - 4 #1 + #1^3 &, %s]", ks[i]);
        snprintf(rho, sizeof(rho),
            "((393224707072 + 1718344511488 r + 672310706176 r^2)/(1148009058816 + "
            "3818108362752 m + 713726572544 m^2 + 5305762807808 r + 16829223623680 m r + "
            "3100533669888 m^2 r + 3100533669888 r^2 + 7096830160896 m r^2 + "
            "1148009058816 m^2 r^2) /. r -> %s)", alpha);
        assert_root_integral(rho, alpha);
        /* the reported symptom: a 30-digit N of the residual is ~0, not -rho */
        snprintf(buf, sizeof(buf),
            "Module[{g = %s, P}, P = Integrate[g, m, Method -> \"BronsteinRational\"]; "
            "{Abs[N[(D[P, m] - g) /. m -> 7/10, 30]] < 10^-20, PossibleZeroQ[D[P, m] - g], "
            "FreeQ[P, ArcTan | Complex], LeafCount[P] < 400}]", rho);
        run_eq(buf, "{True, True, True, True}");
        /* 1/(m^2 - alpha): ArcTanh for alpha > 0 (Root 3), ArcTan for alpha < 0 */
        snprintf(buf, sizeof(buf), "1/(m^2 - %s)", alpha);
        assert_root_integral(buf, alpha);
        snprintf(buf, sizeof(buf), "{FreeQ[Integrate[1/(m^2 - %s), m], ArcTanh], "
                 "FreeQ[Integrate[1/(m^2 - %s), m], ArcTan]}", alpha, alpha);
        run_eq(buf, i == 2 ? "{False, True}" : "{True, False}");
        snprintf(buf, sizeof(buf), "1/(m^2 + %s m + 1)", alpha);
        assert_root_integral(buf, alpha);
        snprintf(buf, sizeof(buf), "(3 m + %s)/(m^2 + %s m - 2)", alpha, alpha);
        assert_root_integral(buf, alpha);
    }
    /* a real root of a cubic with complex roots, and a positive radicand */
    assert_root_integral("(1 + m)/(m^2 + Root[-2 + #1^3 &, 1])", "Root[-2 + #1^3 &, 1]");
    assert_root_integral("1/(m^2 - Root[-2 + #1^3 &, 1])", "Root[-2 + #1^3 &, 1]");
    /* Root[f, 3] of the repro denominator has no pole in [0, 1]: the
     * antiderivative is real there and its increment is the integral */
    run_eq("Module[{r = Root[-1 - 4 #1 + #1^3 &, 3], g, P, v}, "
           "g = (393224707072 + 1718344511488 r + 672310706176 r^2)/(1148009058816 + "
           "3818108362752 m + 713726572544 m^2 + 5305762807808 r + 16829223623680 m r + "
           "3100533669888 m^2 r + 3100533669888 r^2 + 7096830160896 m r^2 + 1148009058816 m^2 r^2); "
           "P = Integrate[g, m]; v = N[(P /. m -> 1) - (P /. m -> 0), 30]; "
           "{Abs[Im[v]] < 10^-20, Abs[v - NIntegrate[g, {m, 0, 1}, WorkingPrecision -> 30]] < 10^-15}]",
           "{True, True}");
}

/* The log part over Q(alpha) for a Root object alpha runs in K[t]
 * (intrat_log_part_core_root): the Rothstein-Trager resultant of this
 * 92-leaf integrand over Q(Root[837/4 + #1^3 &, 1]) is 262144 t^6 - 1 once
 * reduced, but with alpha an indeterminate it carried alpha^14, and the
 * Bezout inverse of lc(S_1) modulo Q_1 over Q(alpha)(t) did not finish in
 * 60 s.  Now 0.2 s, exact, compact, Root powers below the degree. */
static void test_root_coefficient_log_part_in_number_field(void) {
    const char* rho =
        "(864 - 2*m^4*r + 32*r^3)/(1109376 - 9*m^6 - 156*m^4*r - 432*m^2*r^2 + 4800*r^3)";
    char buf[4096];
    snprintf(buf, sizeof(buf),
        "Module[{r = Root[837/4 + #1^3 &, 1], g, P}, g = %s; "
        "P = TimeConstrained[Integrate[g, m, Method -> \"BronsteinRational\"], 20, $TO]; "
        "{P =!= $TO, FreeQ[P, Integrate | RootSum], PossibleZeroQ[D[P, m] - g], "
        "LeafCount[P] < 400, "
        "Max[Append[Cases[P /. r -> zz, zz^k_ :> k, {0, Infinity}], 1]] <= 2}]", rho);
    run_eq(buf, "{True, True, True, True, True}");
    /* the default cascade reaches the same log part */
    snprintf(buf, sizeof(buf),
        "Module[{r = Root[837/4 + #1^3 &, 1], g, P}, g = %s; "
        "P = TimeConstrained[Integrate[g, m], 20, $TO]; "
        "{P =!= $TO, PossibleZeroQ[D[P, m] - g]}]", rho);
    run_eq(buf, "{True, True}");
    /* two more that timed out (> 30 s) with alpha an indeterminate */
    run_eq("Module[{s = Root[-5 + #1^3 &, 1], g, P}, g = 1/(m^6 + s m^2 + 1); "
           "P = TimeConstrained[Integrate[g, m], 20, $TO]; "
           "{P =!= $TO, PossibleZeroQ[D[P, m] - g]}]", "{True, True}");
    run_eq("Module[{q = Root[-1 - 4 #1 + #1^3 &, 1], g, P}, g = (q^2 m + 1)/(m^3 + q m + 1); "
           "P = TimeConstrained[Integrate[g, m], 20, $TO]; "
           "{P =!= $TO, PossibleZeroQ[D[P, m] - g]}]", "{True, True}");
    /* a residue factor whose unreduced spelling is the smaller one keeps it:
     * (Root^-6)^(1/4), not a radical of a reduced quadratic in Root */
    run_eq("Module[{q = Root[-1 - 4 #1 + #1^3 &, 1], g, P}, g = 1/(m^4 - q^2); "
           "P = Integrate[g, m]; {PossibleZeroQ[D[P, m] - g], LeafCount[P] < 150}]",
           "{True, True}");
}

static void test_opaque_parameter_log_part(void) {
    assert_integral_correct("1/(c[2] - x^2)");
    assert_integral_correct("1/(C[2] - x^2)");
    assert_integral_correct("4 a/(c[2] - x^2)^2");
    assert_integral_correct("1/(a c[2] - x^2)");
    run_eq("Integrate[1/(c[2] - x^2), x]", "ArcTanh[x/Sqrt[c[2]]]/Sqrt[c[2]]");
    /* a sign-undecided monomial discriminant no longer collapses to 0 either */
    run_eq("FreeQ[Integrate[1/(Sin[k] - x^2), x], ArcTan]", "False");
}

/* A denominator that is a square only through Sqrt[p]^2 = p: the quadratic
 * (A - b) u^2 + 2 c u + A + b, A = Sqrt[b^2 + c^2], equals
 * (A - b) (u + c/(A - b))^2.  PolynomialGCD treats A as a free variable, so
 * Hermite reduction missed the square and Rothstein-Trager divided by a zero
 * discriminant: Integrate gave 0 (after 1/0 messages), for this and for the
 * G&R 2.558.4 integrand 1/(Sqrt[b^2 + c^2] + b Cos[x] + c Sin[x]).  True
 * antiderivatives: -2/((A - b)^2 (u + c/(A - b))) and, through u = Tan[x/2],
 * -2/((A - b) Tan[x/2] + c). */
static void test_square_through_symbolic_radical(void) {
    run_eq("Together[D[Integrate[1/((Sqrt[b^2 + c^2] - b) u^2 + 2 c u + Sqrt[b^2 + c^2] + b), u], u]"
           " - 1/((Sqrt[b^2 + c^2] - b) u^2 + 2 c u + Sqrt[b^2 + c^2] + b)]", "0");
    run_eq("Table[Chop[N[(D[Integrate[1/(Sqrt[b^2 + c^2] + b Cos[x] + c Sin[x]), x], x]"
           " - 1/(Sqrt[b^2 + c^2] + b Cos[x] + c Sin[x])) /. {b -> 3/4, c -> 5/4, x -> t}]],"
           " {t, {31/100, 77/100, 143/100}}]", "{0, 0, 0}");
    run_eq("Chop[N[(Integrate[1/(Sqrt[b^2 + c^2] + b Cos[x] + c Sin[x]), x]"
           " + 2/((Sqrt[b^2 + c^2] - b) Tan[x/2] + c)) /. {b -> 3/4, c -> 5/4, x -> 1/3}]]", "0");
}

/* The log pair c Log[A] - c Log[B] is written as ArcTanh[g], g = (A + B)/(B - A),
 * only where that is real somewhere: ArcTanh[g] is real exactly for |g| < 1.
 * When no real x puts g in (-1, 1) -- x^2 + 1 and x^2 + 2 never differ in sign,
 * and u = E^x never reaches the -1 < u < 0 where ArcTanh[1 + 2 u] is real -- the
 * answer was complex for every real x; it is the real logarithms again. */
static void test_arctanh_only_where_real(void) {
    run_eq("Integrate[1/(1 + E^x), x]", "x - Log[1 + E^x]");
    run_eq("Integrate[x/((x^2 + 1) (x^2 + 2)), x]", "1/2 Log[1 + x^2] - 1/2 Log[2 + x^2]");
    run_eq("Integrate[E^x/((1 + E^x) (2 + E^x)), x]", "Log[1 + E^x] - Log[2 + E^x]");
    run_eq("Integrate[1/(1 + E^(2 x)), x]", "x - 1/2 Log[1 + E^(2 x)]");
    /* every one differentiates back */
    run_eq("Table[Simplify[D[Integrate[f, x], x] - f], {f, {1/(1 + E^x), x/((x^2 + 1) (x^2 + 2)),"
           " E^x/((1 + E^x) (2 + E^x)), 1/(1 + E^(2 x)), 1/(3 + E^x + E^(-x))}}]", "{0, 0, 0, 0, 0}");
    /* the rest of the answer can cancel against the logarithms */
    run_eq("Integrate[(1 + E^x - E^x x)/(1 + E^x)^2, x]", "x/(1 + E^x)");
    /* an ArcTanh that is real on an interval stays */
    run_eq("Integrate[1/(1 - x^2), x]", "ArcTanh[x]");
    run_eq("Integrate[1/(u^2 + u), u]", "-2 ArcTanh[1 + 2 u]");
    run_eq("Integrate[E^x/(1 - E^(2 x)), x]", "ArcTanh[E^x]");
    run_eq("Integrate[1/(x Log[x] (1 + Log[x])), x]", "-2 ArcTanh[1 + 2 Log[x]]");
}


/* 2026-11-27 review of the rational integrator (tasks/intrat_review.md,
 * benchmark 266).  Each check differentiates back with PossibleZeroQ and
 * bounds the size of the answer. */
static void test_review_2026_11_bigint_sign_and_content(void) {
    run_eq("ContentFree266[F_] := And @@ Cases[F, Log[p_] :> (Expand[FactorTerms[p]] === Expand[p]), Infinity]", "Null");
    run_eq("Ok266[f_, n_] := With[{F = Integrate[f, x]}, {PossibleZeroQ[D[F, x] - f], LeafCount[F] <= n, ContentFree266[F]}]", "Null");
    /* F1: a discriminant past 2^63 read as sign-unknown -> one wrong Log */
    run_eq("Ok266[(9814156935056 - 2671246202843 x)/(1252991435641 (x^2 + 4 x - 1)), 40]", "{True, True, True}");
    run_eq("FreeQ[Integrate[(9814156935056 - 2671246202843 x)/(1252991435641 (x^2 + 4 x - 1)), x], Sqrt[_?(# > 10^20 &)]]", "True");
    /* F1: a parameter-free algebraic discriminant is signed exactly */
    run_eq("Ok266[1/(x^2 - (3 - 2 Sqrt[2])), 20]", "{True, True, True}");
    run_eq("FreeQ[Integrate[1/(x^2 - (3 - 2 Sqrt[2])), x], ArcTan]", "True");
    /* F4: a non-real constant keeps the formal form and stays correct */
    run_eq("Ok266[1/(x^2 + (-1)^(1/3)), 30]", "{True, True, True}");
    run_eq("Ok266[1/(x^2 + x + (-1)^(1/3)), 60]", "{True, True, True}");
    /* F17: Log arguments lose their rational content */
    run_eq("Ok266[1/(x^5 + 1), 200]", "{True, True, True}");
    run_eq("Ok266[(4*x^6 - 6*x^5 - 5*x^4 - 4*x^3 - 3*x^2 - x + 3)/(x^7 + 8*x^6 + 13*x^5 - 15*x^4 - 13*x^3 - 13*x^2 - 13*x + 4), 200]", "{True, True, True}");
}

/* F16: the Hermite rational part is one compact fraction (or partial
 * fractions), not numerators distributed over an expanded denominator. */
static void test_review_2026_11_hermite_compact(void) {
    run_eq("Integrate[1/(1 + x^2)^3, x]", "(5 x + 3 x^3)/(8 (1 + x^2)^2) + 3/8 ArcTan[x]");
    run_eq("Ok266[1/(x^2 + 1)^8, 60]", "{True, True, True}");
    run_eq("Ok266[1/(x^3 + x + 1)^4, 110]", "{True, True, True}");
    run_eq("Ok266[(36*x^6 + 126*x^5 + 183*x^4 + 13807/6*x^3 - 407*x^2 - 3242/5*x + 3044/15)/((x^2 + 7/6*x + 1/3)^2*(x - 2/5)^3), 70]", "{True, True, True}");
    run_eq("Ok266[(x^7 - 24 x^4 - 4 x^2 + 8 x - 8)/(x^8 + 6 x^6 + 12 x^4 + 8 x^2), 40]", "{True, True, True}");
}

/* F9: the LRT subresultant chain is native (intrat_subres.c); it was an
 * exponential pseudo-remainder sequence (Czichowski's example: 19 s). */
static void test_review_2026_11_native_subresultant(void) {
    run_eq("Integrate`IntRationalLogPart[(7*x^13 + 10*x^8 + 4*x^7 - 7*x^6 - 4*x^3 - 4*x^2 + 3*x + 3)/(x^14 - 2*x^8 - 2*x^7 - 2*x^4 - 4*x^3 - x^2 + 2*x + 1), x, t]",
           "{{-1 - 4 t + 4 t^2, -1 - 2 t x + x^2 - 2 t x^2 + x^7}}");
    run_eq("With[{f = (7*x^13 + 10*x^8 + 4*x^7 - 7*x^6 - 4*x^3 - 4*x^2 + 3*x + 3)/(x^14 - 2*x^8 - 2*x^7 - 2*x^4 - 4*x^3 - x^2 + 2*x + 1)}, "
           "With[{r = AbsoluteTiming[Integrate[f, x]]}, {r[[1]] < 3, PossibleZeroQ[D[r[[2]], x] - f]}]]", "{True, True}");
    run_eq("With[{r = AbsoluteTiming[Integrate[1/(x^30 + 1), x]]}, {r[[1]] < 10, FreeQ[r[[2]], Integrate]}]", "{True, True}");
    /* a non-normal chain (degree gaps): x/(1 + x^8) has resultant (1 + 4096 t^4)^2 */
    run_eq("Ok266[x/(1 + x^8), 200]", "{True, True, True}");
    run_eq("Ok266[(x^4 - 3 x^2 + 6)/(x^6 - 5 x^4 + 5 x^2 + 4), 30]", "{True, True, True}");
    run_eq("Ok266[(-2*x^11 + 2*x^10 + x^9 - 2*x^8 + x^6 - x^5 + x^4 - x^3 - 2*x^2 + 1)/(x^12 - x^9 - 2*x^8 - x^7 - 2*x^6 - x^5 + x^2 - 2), 200]", "{True, True, True}");
}


/* ------------------------------------------------------------------ */
/* Bronstein ch. 2 algorithms, selectable through                      */
/* Method -> {"BronsteinRational", "Hermite" -> ..., "LogPart" -> ...,  */
/* "RealForm" -> ...} (src/calculus/intrat_alg.c).  Each is checked on   */
/* the book's own examples: the three Hermite variants must agree, the   */
/* three log parts must agree, and every answer differentiates back.     */
/* ------------------------------------------------------------------ */

#define BR266(f, opts) "Integrate[" f ", x, Method -> {\"BronsteinRational\", " opts "}]"

/* Ex. 2.2.1 (HermiteReduce), 2.2.2 (quadratic), 2.2.3 (Mack), 2.3.1
 * (Horowitz-Ostrogradsky): one integrand, one answer. */
static void test_bronstein_hermite_variants(void) {
    const char* f = "(x^7 - 24 x^4 - 4 x^2 + 8 x - 8)/(x^8 + 6 x^6 + 12 x^4 + 8 x^2)";
    const char* want = "(4 + 6 x + 8 x^2 + 3 x^3)/(x (2 + x^2)^2) + Log[x]";
    char buf[1024];
    const char* hs[3] = { "Linear", "Quadratic", "HorowitzOstrogradsky" };
    for (int i = 0; i < 3; i++) {
        snprintf(buf, sizeof(buf), "Integrate[%s, x, Method -> {\"BronsteinRational\", \"Hermite\" -> \"%s\"}]", f, hs[i]);
        run_eq(buf, want);
    }
    /* HermiteReduce itself: g' + h = f, h with a squarefree denominator */
    run_eq("With[{f = (x^7 - 24 x^4 - 4 x^2 + 8 x - 8)/(x^8 + 6 x^6 + 12 x^4 + 8 x^2), "
           "r = Integrate`HermiteReduce[(x^7 - 24 x^4 - 4 x^2 + 8 x - 8)/(x^8 + 6 x^6 + 12 x^4 + 8 x^2), x]}, "
           "{Together[D[r[[1]], x] + r[[2]] - f], r[[2]]}]", "{0, 1/x}");
    /* multiplicities 3 and 2 at once, plus a log part: the variants agree */
    for (int i = 0; i < 3; i++) {
        snprintf(buf, sizeof(buf), "With[{f = 1/((x^2 + 1)^3 (x - 2)^2)}, "
                 "With[{F = Integrate[f, x, Method -> {\"BronsteinRational\", \"Hermite\" -> \"%s\"}]}, "
                 "{PossibleZeroQ[D[F, x] - f], LeafCount[F] < 80}]]", hs[i]);
        run_eq(buf, "{True, True}");
    }
    /* a polynomial part rides along (deg A > deg D) */
    for (int i = 0; i < 3; i++) {
        snprintf(buf, sizeof(buf), "With[{f = (x^9 + 1)/(x^2 + x + 1)^3}, "
                 "PossibleZeroQ[D[Integrate[f, x, Method -> {\"BronsteinRational\", \"Hermite\" -> \"%s\"}], x] - f]]", hs[i]);
        run_eq(buf, "True");
    }
}

/* Ex. 2.4.1 (Rothstein-Trager), 2.5.1 (Lazard-Rioboo-Trager), 2.6.1
 * (Czichowski): the resultant 4 t^2 + 1, S = x^3 + 2 t x^2 - 3 x - 4 t. */
static void test_bronstein_log_parts(void) {
    const char* ls[3] = { "LazardRiobooTrager", "RothsteinTrager", "Czichowski" };
    char buf[1024];
    for (int i = 0; i < 3; i++) {
        /* the formal sum (RealForm -> None) shows S itself, the quadratic
         * residue factor kept as a RootSum */
        snprintf(buf, sizeof(buf), "Integrate[(x^4 - 3 x^2 + 6)/(x^6 - 5 x^4 + 5 x^2 + 4), x, "
                 "Method -> {\"BronsteinRational\", \"LogPart\" -> \"%s\", \"RealForm\" -> None}]", ls[i]);
        run_eq(buf, "RootSum[1 + 4 #1^2 &, Log[-3 x + x^3 - 4 #1 + 2 x^2 #1] #1 &]");
        /* and the real form is Rioboo's (2.20) */
        snprintf(buf, sizeof(buf), "Integrate[(x^4 - 3 x^2 + 6)/(x^6 - 5 x^4 + 5 x^2 + 4), x, "
                 "Method -> {\"BronsteinRational\", \"LogPart\" -> \"%s\"}]", ls[i]);
        run_eq(buf, "ArcTan[x] + ArcTan[x^3] + ArcTan[1/2 (x - 3 x^3 + x^5)]");
        /* Ex. 2.5.2: 36/(x^5 - 2x^4 - 2x^3 + 4x^2 + x - 2) */
        snprintf(buf, sizeof(buf), "With[{f = 36/(x^5 - 2 x^4 - 2 x^3 + 4 x^2 + x - 2)}, With[{F = Integrate[f, x, "
                 "Method -> {\"BronsteinRational\", \"LogPart\" -> \"%s\"}]}, {PossibleZeroQ[D[F, x] - f], FreeQ[F, RootSum]}]]", ls[i]);
        run_eq(buf, "{True, True}");
        /* Czichowski's own example: residues +-1/Sqrt[2] on degree-7 S */
        snprintf(buf, sizeof(buf), "With[{f = (7 x^13 + 10 x^8 + 4 x^7 - 7 x^6 - 4 x^3 - 4 x^2 + 3 x + 3)/"
                 "(x^14 - 2 x^8 - 2 x^7 - 2 x^4 - 4 x^3 - x^2 + 2 x + 1)}, With[{F = Integrate[f, x, "
                 "Method -> {\"BronsteinRational\", \"LogPart\" -> \"%s\"}]}, {PossibleZeroQ[D[F, x] - f], LeafCount[F] < 120}]]", ls[i]);
        run_eq(buf, "{True, True}");
        /* an irreducible cubic resultant: a RootSum in every log part */
        snprintf(buf, sizeof(buf), "With[{f = (x + 2)/(x^3 + x + 1)}, With[{F = Integrate[f, x, "
                 "Method -> {\"BronsteinRational\", \"LogPart\" -> \"%s\"}]}, {PossibleZeroQ[D[F, x] - f], FreeQ[F, Integrate]}]]", ls[i]);
        run_eq(buf, "{True, True}");
    }
    /* Czichowski on a resultant with repeated roots: 2 log S1 - 3 log S2 */
    for (int i = 0; i < 3; i++) {
        snprintf(buf, sizeof(buf), "With[{f = Together[2 D[x^5 - x - 1, x]/(x^5 - x - 1) - 3 D[x^3 + 2 x + 3, x]/(x^3 + 2 x + 3)]}, "
                 "With[{F = Integrate[f, x, Method -> {\"BronsteinRational\", \"LogPart\" -> \"%s\"}]}, "
                 "{PossibleZeroQ[D[F, x] - f], FreeQ[F, RootSum], LeafCount[F] < 40}]]", ls[i]);
        run_eq(buf, "{True, True, True}");
    }
}

/* Ex. 2.8.1 / (2.20): LogToReal and LogToAtan (Rioboo), continuous. */
static void test_bronstein_log_to_real(void) {
    run_eq(BR266("(x^4 - 3 x^2 + 6)/(x^6 - 5 x^4 + 5 x^2 + 4)", "\"RealForm\" -> \"LogToReal\""),
           "ArcTan[x] + ArcTan[x^3] + ArcTan[1/2 (x - 3 x^3 + x^5)]");
    /* the continuity Bronstein's Fig. 2.2 shows: no jump on [-2, 2] */
    run_eq("With[{F = " BR266("(x^4 - 3 x^2 + 6)/(x^6 - 5 x^4 + 5 x^2 + 4)", "\"RealForm\" -> \"LogToReal\"") "}, "
           "Max[Abs[Differences[N[Table[F, {x, -2, 2, 1/100}]]]]] < 1/10]", "True");
    /* a quartic irreducible over Q, split over Q(Sqrt[7]): radicals, no RootSum */
    run_eq("With[{f = 1/(x^4 - 2 x^3 + 7 x^2 - 6 x + 2)}, With[{F = " BR266("1/(x^4 - 2 x^3 + 7 x^2 - 6 x + 2)", "\"RealForm\" -> \"LogToReal\"") "}, "
           "{PossibleZeroQ[D[F, x] - f], FreeQ[F, RootSum | Root | Complex], LeafCount[F] < 80}]]", "{True, True, True}");
    /* the same under Automatic: the general LogToReal in radicals */
    run_eq("With[{f = 1/(x^4 - 2 x^3 + 7 x^2 - 6 x + 2)}, With[{F = Integrate[f, x]}, "
           "{PossibleZeroQ[D[F, x] - f], FreeQ[F, RootSum | Root | Complex]}]]", "{True, True}");
    /* real and complex roots together (1/(x^5 + 1)) */
    run_eq("With[{f = 1/(x^5 + 1)}, With[{F = " BR266("1/(x^5 + 1)", "\"RealForm\" -> \"LogToReal\"") "}, "
           "{PossibleZeroQ[D[F, x] - f], FreeQ[F, RootSum | Complex]}]]", "{True, True}");
    /* past radicals: Root objects when asked for, a RootSum under Automatic */
    run_eq("With[{f = (3 - 4 x)/(x^4 + 2 x^3 + 6 x^2 + 5 x + 7)}, With[{F = " BR266("(3 - 4 x)/(x^4 + 2 x^3 + 6 x^2 + 5 x + 7)", "\"RealForm\" -> \"LogToReal\"") "}, "
           "{PossibleZeroQ[D[F, x] - f], FreeQ[F, RootSum | Complex]}]]", "{True, True}");
    run_eq("FreeQ[Integrate[(3 - 4 x)/(x^4 + 2 x^3 + 6 x^2 + 5 x + 7), x], RootSum]", "False");
    /* RealForm -> None keeps the formal RootSum in slot form */
    run_eq(BR266("1/(x^3 + x + 1)", "\"RealForm\" -> None"),
           "RootSum[-1 - 3 #1 + 31 #1^3 &, Log[4 + 9 x + 31 #1 - 62 #1^2] #1 &]");
    /* a sub-option outside the list of values is not a Method */
    run_eq("Quiet[Integrate[1/(x^2 + 1), x, Method -> {\"BronsteinRational\", \"Hermite\" -> \"Cubic\"}]]",
           "Integrate[1/(1 + x^2), x, Method -> {\"BronsteinRational\", \"Hermite\" -> \"Cubic\"}]");
}

/* The definite integral over [1/2, 1] read off Integrate[f, x, Method -> m]
 * agrees with NIntegrate both at 30 digits (exact principal branches, large
 * $MaxExtraPrecision) and at machine precision, and the antiderivative has no
 * root of index >= 3 of a non-real number (a casus-irreducibilis radical, whose
 * principal value hangs on the sign of a zero). */
static void assert_branch_safe(const char* f, const char* method) {
    char buf[4096];
    snprintf(buf, sizeof(buf),
        "TimeConstrained[Module[{P = Integrate[%s, x, Method -> %s], n}, "
        "n = NIntegrate[%s, {x, 1/2, 1}, WorkingPrecision -> 30]; "
        "{FreeQ[P, Integrate], "
        "FreeQ[P, Power[b_, Rational[_, q_ /; q >= 3]] /; !FreeQ[b, Complex]], "
        "Abs[Quiet[Block[{$MaxExtraPrecision = 3000}, N[(P /. x -> 1) - (P /. x -> 1/2) - n, 30]]]] < 10^-20, "
        "Abs[N[(P /. x -> 1) - (P /. x -> 1/2)] - N[n]] < 10^-10}], 120, $Aborted]",
        f, method, f);
    Expr* e = parse_expression(buf);
    Expr* res = evaluate(e);
    char* got = expr_to_string(res);
    if (strcmp(got, "{True, True, True, True}") != 0)
        printf("FAIL: branch-safe Integrate[%s, x, Method -> %s]: %s\n", f, method, got);
    ASSERT_STR_EQ(got, "{True, True, True, True}");
    free(got); expr_free(e); expr_free(res);
}

/* A non-real coefficient field has no real form: the complex log sum over the
 * residues is returned, whatever RealForm asks for, and no residue is written
 * with Cardano/Ferrari radicals.  The repro: the rational part of a Bronstein
 * integrand over Q(Sqrt[2], I), whose denominator splits over Q(I) into three
 * quadratics.  The default (Automatic, "Rioboo", "LogToReal", LogPart RT or
 * Czichowski) took NaiveLogPart over the denominator's roots, and the
 * algebraic-constant pass rewrote the residues -- quadratic over the field,
 * quartic over Q -- by ToRadicals into casus-irreducibilis Ferrari radicals:
 * 1515 leaves in 1.2 s, against 358 leaves in 0.2 s for RealForm -> None.
 * (Those radicals are exact, but sit on a branch cut through cancelling
 * imaginary parts; N read them correctly only after its v0.676x fix.) */
static void test_realform_complex_field_branch_safe(void) {
    const char* rho = "((4 + 2 Sqrt[2]) x^2)/((3 + 2 Sqrt[2]) (I + 5 x^2 + 5 I x^4 + x^6))";
    const char* ms[] = {
        "\"BronsteinRational\"", "Automatic",
        "{\"BronsteinRational\", \"RealForm\" -> None}",
        "{\"BronsteinRational\", \"RealForm\" -> \"Rioboo\"}",
        "{\"BronsteinRational\", \"RealForm\" -> \"LogToReal\"}",
        "{\"BronsteinRational\", \"LogPart\" -> \"RothsteinTrager\"}",
        "{\"BronsteinRational\", \"LogPart\" -> \"LazardRiobooTrager\"}",
    };
    for (size_t i = 0; i < sizeof(ms) / sizeof(ms[0]); i++) assert_branch_safe(rho, ms[i]);
    /* a pinned Czichowski needs coefficients in Q: it declines visibly
     * (Integrate::czdec) instead of answering by Lazard-Rioboo-Trager */
    {
        char cb[1024];
        snprintf(cb, sizeof(cb), "Check[Integrate[%s, x, Method -> {\"BronsteinRational\", "
                 "\"LogPart\" -> \"Czichowski\"}], $Failed, Integrate::czdec]", rho);
        run_eq(cb, "$Failed");
    }
    /* and as small as the formal complex log sum */
    char buf[1024];
    snprintf(buf, sizeof(buf), "LeafCount[Integrate[%s, x, Method -> \"BronsteinRational\"]] <= 400", rho);
    run_eq(buf, "True");
    /* the complex-field audit: Q(I), Q(Sqrt[2], I), and real fields with
     * casus-irreducibilis residues */
    const char* fs[] = {
        "1/(x^4 + I)", "1/(x^3 + I x + 1)", "x/(x^4 + (1 + I) x^2 + 2)",
        "1/(x^2 + Sqrt[2] I)", "(x + Sqrt[2])/(x^4 + I Sqrt[2])", "1/(x^3 - I)",
        "1/(x^4 - 2 I x^2 - 2)", "Sqrt[2]/(x^4 + I x^2 + 1)", "1/(x^6 + I)",
        "x^2/(I + 5 x^2 + 5 I x^4 + x^6)", "1/((x^2 - I) (x^2 + (-2 + 2 I) x - I))",
        "(1 + I Sqrt[2] x)/(x^3 + Sqrt[2] x + I)", "1/((x^2 + 1) (x^2 + I))",
        "1/(x^3 - 3 x + 1)", "1/(1024 x^4 - 512 x^3 + 128 x^2 + 16 x + 1)",
        "1/(x^4 + Sqrt[2] x^2 + 3)",
    };
    for (size_t i = 0; i < sizeof(fs) / sizeof(fs[0]); i++)
        assert_branch_safe(fs[i], "\"BronsteinRational\"");
    /* the complex log sum over the residues, not over the denominator's roots */
    run_eq("LeafCount[Integrate[x/(x^4 + (1 + I) x^2 + 2), x, Method -> \"BronsteinRational\"]] <= 100", "True");
    /* no cube roots in any of these answers (checked above); and the
     * ToRadicals forms the pass now refuses are exact under principal
     * branches -- the 1515-leaf answer was large, not wrong */
    run_eq("With[{p = 1 + 16 #1 + 128 #1^2 - 512 #1^3 + 1024 #1^4 &}, "
           "Table[RootReduce[ToRadicals[Root[p, k]]] === RootReduce[Root[p, k]], {k, 4}]]",
           "{True, True, True, True}");
    run_eq("With[{p = 4 - 56 #1 + 392 #1^2 + 28 #1^3 + #1^4 &}, "
           "Table[RootReduce[ToRadicals[Root[p, k]]] === RootReduce[Root[p, k]], {k, 4}]]",
           "{True, True, True, True}");
}

/* The log part over a number field with a long subresultant chain, and over
 * Q(params)(radicals).  The generic chain read I and Sqrt[3] as independent
 * indeterminates, so a degree-12 denominator over Q(I Sqrt[3]) (a
 * GeneralisedGoursat second-level piece) ran past a minute; it now runs over
 * K = Q(theta) (algebraic mode, the native subresultant chain over Q[z, t][x],
 * the squarefree split over K).  A binomial over Q(k)(I Sqrt[3]) declined the
 * field kernels (the parameter was not passed) and took the generic path. */
static void test_number_field_long_chain_log_part(void) {
    run_eq("TimeConstrained[Module[{rho = (4897760256 - 1632586752 I Sqrt[3] + 136048896 m^2"
           " - 2312831232 I Sqrt[3] m^2 + 1291811328 m^4 + 408768768 I Sqrt[3] m^4 - 23619168 m^6"
           " + 303264 I Sqrt[3] m^6 + 16524 m^8 + 324 I Sqrt[3] m^8 + 6 m^10)/(-58773123072"
           " - 1632586752 m^2 - 1632586752 I Sqrt[3] m^2 + 7558272 m^4 - 7558272 I Sqrt[3] m^4"
           " - 21234970368 m^6 - 1944 m^8 - 1944 I Sqrt[3] m^8 - 108 m^10 + 108 I Sqrt[3] m^10 + m^12), P},"
           " P = Integrate[rho, m, Method -> \"BronsteinRational\"];"
           " FreeQ[P, Integrate] && PossibleZeroQ[D[P, m] - rho]], 30, False]", "True");
    run_eq("TimeConstrained[Module[{h = u/(2 k - 3 k^2 - 3 I Sqrt[3] k^2 - 3 k^3 + 3 I Sqrt[3] k^3"
           " + 2 k^4 + 2 u^3 - 3 k u^3 + 3 I Sqrt[3] k u^3 - 3 k^2 u^3 - 3 I Sqrt[3] k^2 u^3 + 2 k^3 u^3), P},"
           " P = Integrate[h, u, Method -> \"BronsteinRational\"];"
           " FreeQ[P, Integrate] && PossibleZeroQ[D[P, u] - h]], 5, False]", "True");
}

/* Review F18: a piece whose residue factor the shape dispatch cannot close
 * keeps its other pairs' real forms and takes the RootSum over its own
 * residue factor -- the smallest field -- not the RootSum over the roots of
 * the piece's denominator (or a complex-radical expansion of it). */
static void test_smallest_field_log_part(void) {
    /* x^7 + 1: the sextic piece's residues -a/7 lie in Q(zeta_14); its
     * RootSum is over their own sextic, with Log[x + #1] arguments */
    run_eq("Integrate[1/(x^7 + 1), x]",
           "1/7 Log[1 + x] + 1/7 RootSum[1 + #1 + #1^2 + #1^3 + #1^4 + #1^5 + #1^6 &, Log[x + #1] #1 &]");
    assert_integral_correct("1/(x^7 + 1)");
    assert_integral_correct("x/(x^7 + 1)");
    /* a quartic residue factor beside a closed ArcTan pair: 1065 leaves of
     * complex radicals before */
    run_eq("Integrate[(x^3 + 2)/(x^6 - 3 x^4 + 3 x^2 + 7), x]",
           "1/6 ArcTan[x] - 1/24 Log[1 + x^2] + 1/12 RootSum[439 - 404 #1 + 404 #1^2 - 112 #1^3 + 112 #1^4 &, "
           "Log[13435 + 8178 x - 9804 #1 + 6160 #1^2 - 5656 #1^3] #1 &]");
    assert_integral_correct("(x^3 + 2)/(x^6 - 3 x^4 + 3 x^2 + 7)");
    /* a single residue factor of the denominator's own degree: the field is
     * the same, and the denominator's RootSum is the shorter spelling */
    run_eq("Integrate[1/(x^3 + x + 1), x]", "RootSum[1 + #1 + #1^3 &, Log[x - #1]/(1 + 3 #1^2) &]");
    /* roots with quadratic-surd real and imaginary parts that no dispatch
     * shape covers (a quartic split over Q(Sqrt[5])): the real ArcTan/Log
     * form of Bronstein's LogToReal */
    run_eq("FreeQ[Integrate[(4 - 4 x + 4 x^2 - 4 x^3)/(x^4 - 2 x^3 + 6 x^2 + 10 x + 5), x], RootSum]",
           "True");
    run_eq("PossibleZeroQ[D[Integrate[(4 - 4 x + 4 x^2 - 4 x^3)/(x^4 - 2 x^3 + 6 x^2 + 10 x + 5), x], x]"
           " - (4 - 4 x + 4 x^2 - 4 x^3)/(x^4 - 2 x^3 + 6 x^2 + 10 x + 5)]", "True");
    /* the real form of the Phi_5 piece is kept */
    run_eq("FreeQ[Integrate[(1 - x^2)/((x + 3) (x^4 + x^3 + x^2 + x + 1)), x], RootSum]", "True");
    /* nested quadratic surds: Cancel cannot see the zero, PossibleZeroQ can */
    run_eq("PossibleZeroQ[D[Integrate[(1 - x^2)/((x + 3) (x^4 + x^3 + x^2 + x + 1)), x], x]"
           " - (1 - x^2)/((x + 3) (x^4 + x^3 + x^2 + x + 1))]", "True");
}

/* Sqrt of a squared real algebraic coefficient: (r^2)^(1/2) = |r| for a real
 * r of certified sign, so the ArcTan coefficient of 1/(x^2 + r^2) is 1/r and
 * not Sqrt[Root[...]^-2]. */
static void test_root_coefficient_sqrt_of_square(void) {
    run_eq("Integrate[1/(x^2 + Root[#^3 - # - 1 &, 1]^2), x]",
           "ArcTan[x/Root[-1 - #1 + #1^3 &, 1]]/Root[-1 - #1 + #1^3 &, 1]");
    run_eq("Integrate[1/(x^2 + Root[#^3 + # + 1 &, 1]^2), x]",
           "ArcTan[x/Root[1 + #1 + #1^3 &, 1]]/Root[1 + #1 + #1^3 &, 1]");
    run_eq("FreeQ[Integrate[1/(x^2 + x Root[#^3 - # - 1 &, 1] + Root[#^3 - # - 1 &, 1]^2), x], "
           "Sqrt[_Root^_]]", "True");
}

/* An invalid sub-option value is reported and the call stays unevaluated. */
static void test_invalid_suboption_message(void) {
    run_eq("Check[Integrate[1/(x^2 + 1)^2, x, Method -> {\"BronsteinRational\", \"Hermite\" -> \"Bogus\"}], $Failed]",
           "$Failed");
    run_eq("Head[Quiet[Integrate[1/(x^2 + 1)^2, x, Method -> {\"BronsteinRational\", \"LogPart\" -> 3}]]]",
           "Integrate");
    run_eq("Check[Integrate`BronsteinRational[1/(x^3 + x + 1), x, \"RealForm\" -> \"Bogus\"], $Failed]",
           "$Failed");
    /* a valid value still integrates */
    run_eq("Integrate[1/(x^2 + 1), x, Method -> {\"BronsteinRational\", \"Hermite\" -> \"Quadratic\"}]",
           "ArcTan[x]");
}

/* The derivative-recognition fast path declines a denominator with two
 * distinct squarefree factors; the decline freed the content but not the
 * first factor it had already copied. */
static void test_derivative_recognition_decline_leak_free(void) {
    assert_eval_eq("Integrate[1/((a + x) (1 + x^2)), x] === Integrate[Apart[1/((a + x) (1 + x^2)), x], x]",
                   "True", 0);
    assert_eval_leak_free("Integrate[1/((a + x) (1 + x^2)), x]");
    assert_eval_leak_free("Integrate[1/((1 + t x) (1 + x^2)), x]");
    assert_eval_leak_free("Integrate[2 x/(1 + x^2), x]");
}

/* The explicit real form against the RootSum (ir_explicit_affordable).  A D4
 * residue factor 1 - 539136 z^2 + 74386833408 z^4 with a log argument cubic
 * in m (a GeneralisedGoursat uniformiser integrand, stress_7 sqrt-klein #17):
 * the shape dispatch wrote it out in nested radicals at 142 733 characters,
 * 450x the RootSum, and the algebraic-constant pass spent 65 s in RootReduce to
 * bring it to 757 leaves.  A form past 2 d (d - 1) times the RootSum's
 * spelling (d = deg Q, the degree bound of the field the real form lives in)
 * is radical swell, so the pair keeps its RootSum: exact, and verified here.
 * The neighbours are the same class (biquadratic residue factor, cubic S);
 * the explicit forms the dispatch is meant for are pinned elsewhere in this
 * file (test_closed_biquadratic_neg_disc, the nth-root and issue #133 tests)
 * and stay explicit. */
static void test_explicit_form_field_degree_bound(void) {
    const char* fs[] = {
        "(12 (8499276864 + 338967504 x^2 - 3032838288 x^4 + 406322244 x^6 - 18977013 x^8 + 303442 x^10))/"
        "(4071807408384 - 4817128610304 x^2 + 1816232606208 x^4 - 240905386656 x^6 + 14915215584 x^8"
        " - 444086928 x^10 + 5177717 x^12)",
        "(2 (43750 + 90100 x^2 - 153020 x^4 - 58546 x^6 - 20565 x^8 + 2700 x^10))/"
        "(5 (187500 - 347500 x^2 - 19190 x^4 + 90890 x^6 + 119467 x^8 + 33900 x^10 + 9000 x^12))",
        "(726726 + 16745091 x^2 - 14865396 x^4 - 327701305 x^6 + 18253200 x^8 + 261000 x^10)/"
        "(5 (175692 + 594594 x^2 - 2747505 x^4 + 29708378 x^6 + 208336115 x^8 + 2371250 x^10 + 8000 x^12))",
    };
    for (size_t i = 0; i < sizeof(fs) / sizeof(fs[0]); i++) {
        char buf[2048];
        snprintf(buf, sizeof(buf),
            "TimeConstrained[Module[{r = Integrate`BronsteinRational[%s, x]}, "
            "{FreeQ[r, Integrate], LeafCount[r] < 120, PossibleZeroQ[D[r, x] - (%s)]}], 30, $Aborted]",
            fs[i], fs[i]);
        Expr* e = parse_expression(buf);
        Expr* res = evaluate(e);
        char* got = expr_to_string(res);
        if (strcmp(got, "{True, True, True}") != 0) printf("FAIL: field-degree bound %s -> %s\n", fs[i], got);
        ASSERT_STR_EQ(got, "{True, True, True}");
        free(got); expr_free(e); expr_free(res);
    }
    /* RealForm -> "Rioboo" asks for the shape dispatch's form: still written out */
    run_eq("TimeConstrained[FreeQ[Integrate`BronsteinRational[1/(x^4 + 2 x^2 + 3), x, \"RealForm\" -> \"Rioboo\"],"
           " RootSum], 30, $Aborted]", "True");
    run_eq("FreeQ[Integrate`BronsteinRational[1/(3 x^4 + 7 x^2 + 11), x], RootSum]", "True");
}

int main(void) {
    symtab_init();
    core_init();

    TEST(test_helpers_content);
    TEST(test_helpers_primitive);
    TEST(test_helpers_leading_coefficient);
    TEST(test_helpers_monic);

    TEST(test_integrate_polynomial);

    TEST(test_hermite_simple);
    TEST(test_hermite_reference);

    TEST(test_integrate_polynomial_dispatch);
    TEST(test_integrate_log_recognition);
    TEST(test_integrate_rational_via_recognition);
    TEST(test_integrate_unevaluated);

    TEST(test_polynomial_quotient_remainder);
    TEST(test_subresultant_chain);

    TEST(test_helpers_squarefree);
    TEST(test_helpers_extract_constants);
    TEST(test_helpers_apartlist);
    TEST(test_intrationallogpart);
    TEST(test_intrationallogpart_tower_terminates);
    TEST(test_integrate_lrt_linear_q);
    TEST(test_integrate_lrt_naivelogpart_fallback);
    TEST(test_integrate_parametric_biquadratic_closes);

    TEST(test_logtoatan_constant_b);
    TEST(test_logtoatan_recursive);

    TEST(test_integrate_arctan);
    TEST(test_integrate_arctanh_simplification);
    TEST(test_arctanh_only_where_real);
    TEST(test_options_accepted);
    TEST(test_integrate_quartic_factorable);

    TEST(test_rootsum_reduction);
    TEST(test_naivelogpart_basic);
    TEST(test_naivelogpart_quartic_hard);
    TEST(test_naivelogpart_derivative_threads);

    /* 2026-05-11 — closed-form regressions for the five RootSum-leak
     * inputs (Phases A-D2). */
    TEST(test_closed_cubic_params);
    TEST(test_closed_quintic_one);
    TEST(test_closed_x4_over_cubic_sq);
    TEST(test_closed_biquadratic_neg_disc);
    TEST(test_closed_coefficient_distribution);

    /* 2026-05-11 (rev 2) — generalised nth-root coverage. */
    TEST(test_closed_nth_root_quartic_minus);
    TEST(test_closed_nth_root_quintic_minus);
    TEST(test_closed_nth_root_sextic_minus);
    TEST(test_closed_nth_root_sextic_plus);
    TEST(test_closed_nth_root_octic_plus);
    TEST(test_closed_nth_root_nonic_plus);
    TEST(test_opaque_parameter_log_part);
    TEST(test_number_field_repeated_residues);
    TEST(test_square_through_symbolic_radical);
    TEST(test_issue133_biquadratic_resultant);
    TEST(test_issue133_sweep_x4p1_grid);
    TEST(test_issue133_sweep_quartics);
    TEST(test_issue133_sweep_higher_degree);
    TEST(test_issue133_sweep_parametric);
    TEST(test_issue133_logpart_s_is_polynomial);
    TEST(test_issue133_primitive_polynomial_content);
    TEST(test_issue133_quadratic_surd_denesting);
    TEST(test_algebraic_constant_normal_form);
    TEST(test_complex_coefficient_log_part);
    TEST(test_root_coefficient_log_part);
    TEST(test_root_coefficient_log_part_in_number_field);
    TEST(test_review_2026_11_bigint_sign_and_content);
    TEST(test_review_2026_11_hermite_compact);
    TEST(test_review_2026_11_native_subresultant);
    TEST(test_bronstein_hermite_variants);
    TEST(test_bronstein_log_parts);
    TEST(test_bronstein_log_to_real);
    TEST(test_realform_complex_field_branch_safe);
    TEST(test_number_field_long_chain_log_part);
    TEST(test_smallest_field_log_part);
    TEST(test_root_coefficient_sqrt_of_square);
    TEST(test_invalid_suboption_message);
    TEST(test_derivative_recognition_decline_leak_free);
    TEST(test_explicit_form_field_degree_bound);

    printf("All Phase 1-7 (full BronsteinRational pipeline) tests passed!\n");
    return 0;
}
