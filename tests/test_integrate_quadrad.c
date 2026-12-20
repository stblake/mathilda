/* test_integrate_quadrad.c
 *
 * Tests for the quadratic-radicals (Euler) substitution
 * (Integrate`QuadraticRadicals, Method -> "QuadraticRadicals"; added 2026-06-06).
 * Correctness is asserted by the universal predicate
 * Simplify[D[Integrate[f, x], x] - f] === 0 rather than by fixed output
 * strings, so the tests survive surface-form changes.
 */

#include "core.h"
#include "test_utils.h"
#include "expr.h"
#include "eval.h"
#include "parse.h"
#include "symtab.h"

#include <stdio.h>
#include <string.h>

/* Assert that the evaluated `input` is an unevaluated call with head `head`
 * (used for strict no-match cases under the forced method). */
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

/* The Automatic cascade picks up quadratic radicals after the linear-radical
 * stage.  Each case differentiates back to the integrand. */
static void test_automatic_cascade(void) {
    /* a > 0 (Euler I): square-root in the denominator. */
    assert_eval_eq(
        "Simplify[D[Integrate[1/Sqrt[x^2 + 1], x], x] - 1/Sqrt[x^2 + 1]]", "0", 0);
    /* a < 0, c > 0, disc > 0 (Euler III): the arcsine family. */
    assert_eval_eq(
        "Simplify[D[Integrate[1/Sqrt[1 - x^2], x], x] - 1/Sqrt[1 - x^2]]", "0", 0);
    /* a > 0, real roots: the arccosh family. */
    assert_eval_eq(
        "Simplify[D[Integrate[1/Sqrt[x^2 - 1], x], x] - 1/Sqrt[x^2 - 1]]", "0", 0);
    /* Radical in the numerator. */
    assert_eval_eq(
        "Simplify[D[Integrate[Sqrt[x^2 + 1], x], x] - Sqrt[x^2 + 1]]", "0", 0);
    /* General irreducible quadratic with a non-unit, non-square leading term. */
    assert_eval_eq(
        "Simplify[D[Integrate[1/Sqrt[2 x^2 + 3 x + 5], x], x]"
        " - 1/Sqrt[2 x^2 + 3 x + 5]]", "0", 0);
}

/* Method plumbing: the option string and the explicit package head both route
 * to the routine and close the integrand. */
static void test_method_plumbing(void) {
    assert_eval_eq(
        "Simplify[D[Integrate[1/Sqrt[x^2 + x + 1], x,"
        " Method -> \"QuadraticRadicals\"], x] - 1/Sqrt[x^2 + x + 1]]", "0", 0);
    assert_eval_eq(
        "Simplify[D[Integrate`QuadraticRadicals[1/Sqrt[x^2 + x + 1], x], x]"
        " - 1/Sqrt[x^2 + x + 1]]", "0", 0);
    /* Rational factor multiplying the radical (a > 0). */
    assert_eval_eq(
        "Simplify[D[Integrate[1/(x Sqrt[x^2 + x + 1]), x,"
        " Method -> \"QuadraticRadicals\"], x] - 1/(x Sqrt[x^2 + x + 1])]", "0", 0);
}

/* Symbolic leading coefficient: Euler I with a Sqrt[a] constant. */
static void test_symbolic_coefficient(void) {
    assert_eval_eq(
        "Simplify[D[Integrate[1/Sqrt[a x^2 + 1], x], x] - 1/Sqrt[a x^2 + 1]]",
        "0", 0);
}

/* Strict: the forced method / explicit head returns unevaluated when the
 * integrand is not a rational function of square roots of one quadratic. */
static void test_strict_no_match(void) {
    /* Two distinct (linear) radicands — no degree-2 radical at all. */
    assert_head_unevaluated(
        "Integrate[Sqrt[x] + Sqrt[x + 1], x, Method -> \"QuadraticRadicals\"]",
        "Integrate");
    /* Cube root of a quadratic (denominator != 2). */
    assert_head_unevaluated(
        "Integrate`QuadraticRadicals[(x^2 + 1)^(1/3), x]",
        "Integrate`QuadraticRadicals");
    /* Square root of a cubic (radicand not degree 2). */
    assert_head_unevaluated(
        "Integrate`QuadraticRadicals[Sqrt[x^3 + 1], x]",
        "Integrate`QuadraticRadicals");
    /* A linear radical belongs to LinearRadicals, not here. */
    assert_head_unevaluated(
        "Integrate`QuadraticRadicals[Sqrt[x + 1], x]",
        "Integrate`QuadraticRadicals");
    /* No radical at all. */
    assert_head_unevaluated(
        "Integrate`QuadraticRadicals[Sin[x], x]",
        "Integrate`QuadraticRadicals");
    /* Free of x: nothing to substitute. */
    assert_head_unevaluated(
        "Integrate`QuadraticRadicals[5, x]",
        "Integrate`QuadraticRadicals");
}

/* Symbolic leading coefficient (Nasser, 2026-11-03).  Sqrt[(a x + c)^2 - 1] used
 * to come back WITHOUT its Log term (the Euler substitution's Sqrt[a^2] vs
 * (a^2)^(3/2) hid a repeated factor from the rational integrator), a
 * b-scaled radicand gave a bogus RootSum, and (k x + c)/Sqrt[1 - (k x + c)^2]
 * took 110 s to fail (radicand degree read as 0).  Checked numerically: a
 * dropped Log is exactly what a symbolic Simplify can be fooled about. */
static void test_symbolic_leading_coefficient(void) {
    const char* fs[] = {
        "Sqrt[a^2 x^2 + 2 a c x + c^2 - 1]",
        "Sqrt[a^2 b^4 x^2 + 2 a b^4 c x + b^4 c^2 - 1]",
        "Sqrt[4 a^2 b^6 x^2 + 8 a b^6 c x + 4 b^6 c^2 - 4 b^2]/(2 b^2)",
        "x Sqrt[-b^2 (4 - 4 a^2 b^4 x^2 - 8 a b^4 x c - 4 b^4 c^2)]",
        "(k x + c)/Sqrt[1 - (k x + c)^2]",
        "x^2 Sqrt[a x^2 + 1]",
        "Sqrt[a x^2 + b x + c]",
    };
    for (size_t i = 0; i < sizeof fs / sizeof fs[0]; i++) {
        char buf[1024];
        snprintf(buf, sizeof buf,
            "Module[{g = Integrate[%s, x]}, FreeQ[g, Integrate | RootSum] && "
            "Abs[N[(D[g, x] - (%s)) /. {a -> 13/10, b -> 7/10, c -> 2/5, k -> 9/10, "
            "x -> 21/100}]] < 10^-10]", fs[i], fs[i]);
        assert_eval_eq(buf, "True", 0);
    }
    /* the cancelled-Log closed form, directly */
    assert_eval_eq("Integrate[(k x + c)/Sqrt[1 - (k x + c)^2], x]",
                   "-Sqrt[1 - (c + k x)^2]/k", 0);
    /* textbook shape of the symbolic-a closed form */
    assert_eval_eq("Integrate[Sqrt[a x^2 + b x + c], x]",
        "((b + 2 a x) Sqrt[c + b x + a x^2])/(4 a) + ((-b^2 + 4 a c) "
        "Log[b + 2 a x + 2 Sqrt[a] Sqrt[c + b x + a x^2]])/(8 a^(3/2))", 0);
}

/* A numeric leading coefficient that is not a perfect square (c = 3/8, Sqrt[c]
 * = Sqrt[3/2]/2) enters the Euler substitution opaquely, like a symbolic one:
 * as a number-field generator it made the rational integrator miss a repeated
 * factor and answer Indeterminate for G&R 2.26x instances.  Each result must
 * differentiate back at the corpus check points. */
static void test_irrational_numeric_leading_coefficient(void) {
    const char* fs[] = {
        "(5/6 + 7/4 x + 3/8 x^2)^(3/2)/x^3",
        "(7/4 x + 3/8 x^2)^(3/2)/x^3",
        "1/(x^3 (5/6 + 7/4 x + 3/8 x^2)^(3/2))",
        "1/(x^3 (7/4 x + 3/8 x^2)^(3/2))",
        "(5/6 + 7/4 x + 3/8 x^2)^(-5/2)",
    };
    for (size_t i = 0; i < sizeof fs / sizeof fs[0]; i++) {
        char buf[1024];
        snprintf(buf, sizeof buf,
            "Module[{g = Integrate[%s, x]}, FreeQ[g, Integrate | RootSum | Indeterminate] && "
            "Max[Abs[N[Table[(D[g, x] - (%s)) /. x -> t, {t, {31/100, 77/100, 143/100}}]]]] < 10^-10]",
            fs[i], fs[i]);
        assert_eval_eq(buf, "True", 0);
    }
}

/* The Euler back-substitution u -> Sqrt[rad] - Sqrt[a] x is inserted by
 * ReplaceAll as given, so inside a held RootSum Function body an unevaluated
 * literal stays forever: x/(x^2 Sqrt[x^2 + 1] + 1) carried Sqrt[1] x.  The
 * substitution pieces are evaluated when built. */
static void test_backsubstitution_evaluated_in_held_body(void) {
    static const char* const fs[] = {
        "x/(x^2 Sqrt[x^2 + 1] + 1)", "1/(x^2 Sqrt[x^2 + 1] + 1)", "x/(x^2 Sqrt[4 x^2 + 1] + 1)" };
    char buf[1024];
    for (size_t i = 0; i < sizeof(fs) / sizeof(fs[0]); i++) {
        snprintf(buf, sizeof buf,
            "Module[{r = Integrate[%s, x, Method -> \"QuadraticRadicals\"]}, "
            "{FreeQ[r, Integrate], StringFreeQ[ToString[InputForm[r]], \"Sqrt[1]\" | \"Sqrt[4]\"], "
            "Chop[N[(D[r, x] - (%s)) /. x -> 37/100, 30], 10^-15]}]", fs[i], fs[i]);
        assert_eval_eq(buf, "{True, True, 0}", 0);
    }
}

/* Adversarial B08: k/Sqrt[c - x^2] with a numeric c <= 0 was written
 * k ArcSin[x/Sqrt[c]] = -I ArcSinh[x] (c = -1), an antiderivative only where
 * Sqrt[-1 - x^2] = I Sqrt[1 + x^2]: |F' - f| = 1.86 at x = 3/7 + 2 I/9.  The
 * answer must hold for complex x; ArcTan[x/Sqrt[c - x^2]] does, for every c. */
static void test_negative_constant_arcsin_branch(void) {
    static const char* const fs[] = { "1/Sqrt[-x^2 - 1]", "3/Sqrt[-x^2 - 5/2]", "1/Sqrt[I - x^2]" };
    char buf[1024];
    for (size_t i = 0; i < sizeof(fs) / sizeof(fs[0]); i++) {
        snprintf(buf, sizeof buf,
            "Module[{f = %s, F, h = 10^-20}, F = Integrate[f, x]; "
            "{FreeQ[F, Integrate], Max[Table[Abs[N[((F /. x -> p + h) - (F /. x -> p - h))/(2 h)"
            " - (f /. x -> p), 40]], {p, {3/7 + 2 I/9, 29/10 + I/31, -2/9 - 11 I/7, 1/3}}]] < 10^-15}]",
            fs[i]);
        assert_eval_eq(buf, "{True, True}", 0);
    }
    /* the form for a positive c is unchanged; c = -1 is Trager's form */
    assert_eval_eq("Integrate[1/Sqrt[4 - x^2], x] === ArcSin[x/2]", "True", 0);
    assert_eval_eq("Integrate[1/Sqrt[-x^2 - 1], x] === ArcTan[x/Sqrt[-1 - x^2]]", "True", 0);
}

/* Overnight 6 (B07 residual): a polynomial part above degree 12 over Sqrt[rad]
 * (numeric a, b, c) is reduced as a whole, Q(x) Sqrt[rad] + lambda I_0, the
 * coefficients of Q by a top-down recurrence.  (x^2 + 1)^(3001/2) took 46 s in
 * the Euler substitution (18059 leaves at n = 1001); now 0.5 s.  Checked at a
 * real and a complex point to 40 digits, and against NIntegrate. */
static void test_large_degree_polynomial_part(void) {
    static const char* const fs[] = { "(x^2 + 1)^(1001/2)", "(x^2 + 1)^(3001/2)", "(3 - x^2)^(31/2)",
                                      "(x^2 + 2 x + 5)^(41/2)/(x^2 + 2 x + 5)^3", "(x^30 + 7 x^3 - 2)/Sqrt[x^2 - x + 1]" };
    char buf[1024];
    for (size_t i = 0; i < sizeof(fs) / sizeof(fs[0]); i++) {
        snprintf(buf, sizeof buf,
            "Module[{f = %s, F}, F = TimeConstrained[Integrate[f, x, Method -> \"QuadraticRadicals\"], 60, $Failed];"
            " {FreeQ[F, Integrate | $Failed | RootSum], Max[Table[Abs[((D[F, x] - f)/f) /. x -> SetPrecision[p, 60]],"
            " {p, {37/19, 5/3 + 2 I/7}}]] < 10^-40}]", fs[i]);
        assert_eval_eq(buf, "{True, True}", 0);
    }
    assert_eval_eq("Module[{f = (x^2 + 1)^(201/2), F}, F = Integrate[f, x];"
                   " Abs[N[(F /. x -> 3/4) - (F /. x -> -1/2), 30]/NIntegrate[f, {x, -1/2, 3/4}, WorkingPrecision -> 40] - 1] < 10^-25]",
                   "True", 0);
}

/* Found by the cascade's differentiation check on stages 02-06 (2026-12-20):
 * the opaque sq = Sqrt[a] of the Euler substitution is generic, and at
 * sq^2 = a the generic u-antiderivative divided by zero, so these answered
 * Indeterminate (with Power::infy and Infinity::indet) under Automatic too.
 * The stage now declines a singular specialisation quietly, and the cascade's
 * check would drop such an answer anyway; Automatic answers from a later stage. */
static void test_generic_sqrt_specialisation(void) {
    static const char* const fs[] = {
        "(4 - 27 x + 16 x^2 + 12 x^3 - 8 Sqrt[3 - x + 3 x^2] - 2 x Sqrt[3 - x + 3 x^2]"
        " + 12 x^2 Sqrt[3 - x + 3 x^2] + 6 (3 - x + 3 x^2) + 4 x (3 - x + 3 x^2)"
        " + 4 (3 - x + 3 x^2)^(3/2))/(3 Sqrt[3 - x + 3 x^2] + 2 x Sqrt[3 - x + 3 x^2]"
        " + 2 (3 - x + 3 x^2))",
        "(-1 - 2 x - Sqrt[-1 + 2 x + 2 x^2])/(-1 + 2 x + 2 x^2 - Sqrt[-1 + 2 x + 2 x^2]"
        " + x Sqrt[-1 + 2 x + 2 x^2])" };
    char buf[2048];
    for (size_t i = 0; i < sizeof(fs) / sizeof(fs[0]); i++) {
        snprintf(buf, sizeof buf,
            "Module[{f = %s, F, P}, F = Integrate[f, x];"
            " P = Integrate[f, x, Method -> \"QuadraticRadicals\"];"
            " {FreeQ[F, Integrate | Indeterminate], PossibleZeroQ[D[F, x] - f],"
            " Head[P] === Integrate}]", fs[i]);
        assert_eval_eq(buf, "{True, True, True}", 0);
    }
    /* the check ran, and counted the stage's answers */
    assert_eval_eq("Head[Integrate`VerificationStats[]]", "List", 0);
    assert_eval_eq("Integrate[1/Sqrt[x^2 + 2 x + 2], x]; "
                   "Lookup[Association[Integrate`VerificationStats[]], \"04 QuadraticRadicals\"][[1, 2]] > 0",
                   "True", 0);
}

void test_integrate_quadrad(void) {
    symtab_init();
    core_init();

    TEST(test_automatic_cascade);
    TEST(test_method_plumbing);
    TEST(test_symbolic_coefficient);
    TEST(test_strict_no_match);
    TEST(test_symbolic_leading_coefficient);
    TEST(test_irrational_numeric_leading_coefficient);
    TEST(test_backsubstitution_evaluated_in_held_body);
    TEST(test_negative_constant_arcsin_branch);
    TEST(test_large_degree_polynomial_part);
    TEST(test_generic_sqrt_specialisation);

    printf("All Integrate QuadraticRadicals tests passed!\n");
}

int main(void) {
    test_integrate_quadrad();
    return 0;
}
