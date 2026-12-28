/* test_integrate_gaussian.c — polynomial times Gaussians (issue #270).
 *
 * integrate_gaussian.c completes the square once per exponent; the definite
 * driver pulls every variable-free factor (the x-free part of an exponent
 * included) out of the integral first.  Every closed form below is checked
 * against a 30-digit NIntegrate at sample parameter values, each within a time
 * bound the pre-fix cascade could not meet (the issue's integral took ~20 s,
 * the symbolic-coefficient sibling timed out at 60 s), and the issue's answer
 * is pinned structurally to the reference's form.
 */

#include "eval.h"
#include "parse.h"
#include "expr.h"
#include "symtab.h"
#include "core.h"
#include "print.h"
#include "test_utils.h"
#include <stdio.h>
#include <string.h>
#include <stdlib.h>
#include <stdbool.h>

static bool eval_is(const char* s, const char* expected) {
    Expr* e = parse_expression(s);
    Expr* r = evaluate(e);
    char* got = expr_to_string_fullform(r);
    bool ok = strcmp(got, expected) == 0;
    if (!ok) printf("  [%s] -> %s (expected %s)\n", s, got, expected);
    free(got); expr_free(r); expr_free(e);
    return ok;
}

/* Integrate[f, iter, opts] closes (no Integrate, no ConditionalExpression) in
 * under `secs` seconds and agrees with NIntegrate of f /. params to `tol`. */
static void assert_definite(const char* f, const char* iter, const char* opts,
                            const char* params, const char* tol, const char* secs) {
    char buf[3072];
    snprintf(buf, sizeof(buf),
        "Module[{tr = AbsoluteTiming[Integrate[%s, %s%s]], r, ref},"
        " r = tr[[2]];"
        " ref = NIntegrate[(%s) /. %s, %s, WorkingPrecision -> 30, PrecisionGoal -> 18];"
        " tr[[1]] < %s && FreeQ[r, Integrate] && FreeQ[r, ConditionalExpression] &&"
        " Abs[N[(r /. %s) - ref, 30]] < %s (1 + Abs[ref])]",
        f, iter, opts, f, params, iter, secs, params, tol);
    ASSERT_MSG(eval_is(buf, "True"), "Integrate[%s, %s%s]: expected a fast closed form matching NIntegrate", f, iter, opts);
}

/* The antiderivative is fast, Erf-based (no Integrate left) and
 * differentiates back to f at a sample point. */
static void assert_indefinite(const char* f, const char* point) {
    char buf[2048];
    snprintf(buf, sizeof(buf),
        "Module[{tr = AbsoluteTiming[Integrate[%s, x]], r},"
        " r = tr[[2]];"
        " tr[[1]] < 1 && FreeQ[r, Integrate] &&"
        " Quiet[Abs[N[(D[r, x] - (%s)) /. %s, 30]] < 10^-20]]", f, f, point);
    ASSERT_MSG(eval_is(buf, "True"), "Integrate[%s, x]: expected a fast antiderivative", f);
}

/* The issue's integral, its exact reference form, and its time. */
static void test_issue_270(void) {
    ASSERT(eval_is(
        "Integrate[(x + y) E^(-Pi ((x - 6)^2 + (y - 3)^2)), {x, 0, Infinity}] === "
        "Exp[-Pi (y - 3)^2] ((6 + y) (1 + Erf[6 Sqrt[Pi]])/2 + Exp[-36 Pi]/(2 Pi))", "True"));
    assert_definite("(x + y) E^(-Pi ((x - 6)^2 + (y - 3)^2))", "{x, 0, Infinity}", "",
                    "{y -> 13/10}", "10^-18", "1/2");
    /* the comparison integral of the report keeps its value */
    assert_definite("(x + y) E^(-(x - 6)^2)", "{x, 0, Infinity}", "", "{y -> 13/10}", "10^-18", "1/2");
}

/* Issue #276: a normalised first moment over a finite interval.  The
 * x-free denominator comes out before any method runs (v0.7510), so exact
 * and decimal endpoints both close fast; the exact answer equals the
 * reference's value. */
static void test_issue_276(void) {
    ASSERT(eval_is(
        "Simplify[Integrate[x (a + Exp[-(x - 3)^2])/(3 a + Sqrt[Pi] Erf[3]/2), {x, 0, 3}] - "
        "(-1 + 9 a + Exp[-9] + 3 Sqrt[Pi] Erf[3])/(6 a + Sqrt[Pi] Erf[3])] === 0", "True"));
    assert_definite("x (a + Exp[-(x - 3)^2])/(3 a + Sqrt[Pi] Erf[3]/2)", "{x, 0, 3}", "",
                    "{a -> 7/5}", "10^-18", "1/2");
    assert_definite("x (a + Exp[-(x - 3)^2])/(3 a + Sqrt[Pi] Erf[3]/2)", "{x, 0, 3}",
                    ", Assumptions -> a > 0", "{a -> 7/5}", "10^-18", "1/2");
    /* decimal endpoints: a closed form in a, matching NIntegrate to machine accuracy */
    assert_definite("x (a + Exp[-(x - 3)^2])/(3 a + Sqrt[Pi] Erf[3]/2)", "{x, 0., 3.}", "",
                    "{a -> 7/5}", "10^-12", "1/2");
    /* the same shape with other x-free normalisations and moments */
    assert_definite("x^2 (a + Exp[-(x - 3)^2])/(a^2 + Pi)", "{x, 0, 3}", "", "{a -> 7/5}", "10^-18", "1/2");
    assert_definite("x (b + Exp[-c (x - 1)^2])/(1 + b Erf[2])", "{x, -1, 2}", "",
                    "{b -> 3/4, c -> 5/2}", "10^-18", "1");
}

/* The nearby classes (the numbering of the issue's reply). */
static void test_classes(void) {
    const char* yv = "{y -> 13/10}";
    /* C02-C04: the coefficient in front of the square */
    assert_definite("(x + y) E^(-E ((x - 6)^2 + (y - 3)^2))", "{x, 0, Infinity}", "", yv, "10^-18", "1/2");
    assert_definite("(x + y) E^(-Sqrt[2] ((x - 1)^2 + (y - 3)^2))", "{x, 0, Infinity}", "", yv, "10^-18", "1/2");
    assert_definite("(x + y) E^(-a ((x - 6)^2 + (y - 3)^2))", "{x, 0, Infinity}", ", Assumptions -> a > 0",
                    "{y -> 13/10, a -> 7/5}", "10^-18", "1/2");
    /* C05: a cubic prefactor */
    assert_definite("(x^3 - 2 x + y) E^(-Pi (x - 1)^2)", "{x, 0, Infinity}", "", yv, "10^-18", "1/2");
    /* C06-C08: whole line, a finite interval, the other half-line */
    assert_definite("(x + y)^2 E^(-Pi ((x - 6)^2 + (y - 3)^2))", "{x, -Infinity, Infinity}", "", yv, "10^-18", "1/2");
    assert_definite("(x + y) E^(-Pi (x - 2)^2)", "{x, 1, 4}", "", yv, "10^-18", "1/2");
    assert_definite("(x + y) E^(-Pi ((x + 1)^2 + (y - 3)^2))", "{x, -Infinity, 0}", "", yv, "10^-18", "1/2");
    /* C09: a cross term in x and y */
    assert_definite("x E^(-(x - y)^2 - y^2)", "{x, -Infinity, Infinity}", "", yv, "10^-18", "1/2");
    /* C10-C11: the exponent expanded, and Exp[] for E^ */
    assert_definite("x E^(-Pi x^2 + 12 Pi x - 36 Pi - Pi y^2)", "{x, 0, Infinity}", "", yv, "10^-18", "1/2");
    assert_definite("x Exp[-Pi ((x - 1)^2 + y^2)]", "{x, 0, Infinity}", "", yv, "10^-18", "1/2");
    /* C12: two Gaussians completed as one square */
    assert_definite("E^(-(x - 1)^2) E^(-2 (x + y)^2)", "{x, -Infinity, Infinity}", "", yv, "10^-18", "1/2");
    ASSERT(eval_is("Integrate[E^(-(x - 1)^2) E^(-2 (x + y)^2), {x, -Infinity, Infinity}] === "
                   "Sqrt[Pi]/(Sqrt[3] E^(2 (1 + y)^2/3))", "True"));
    /* C13-C14: the Fourier transform, real forms */
    assert_definite("E^(-Pi x^2) Cos[b x]", "{x, -Infinity, Infinity}", ", Assumptions -> b > 0",
                    "{b -> 9/10}", "10^-18", "1/2");
    assert_definite("x E^(-(x - 1)^2) Sin[b x]", "{x, -Infinity, Infinity}", ", Assumptions -> b > 0",
                    "{b -> 9/10}", "10^-18", "1");
    ASSERT(eval_is("FreeQ[Integrate[x E^(-(x - 1)^2) Sin[b x], {x, -Infinity, Infinity}, "
                   "Assumptions -> b > 0], Complex]", "True"));
    ASSERT(eval_is("Integrate[E^(-x^2) Cos[b x], {x, 0, Infinity}] === Sqrt[Pi] E^(-b^2/4)/2", "True"));
    /* C15: times E^(c x) */
    assert_definite("E^(-Pi (x - 1)^2) Exp[c x]", "{x, -Infinity, Infinity}", "", "{c -> 3/4}", "10^-18", "1/2");
    /* C16: times Erf (closed by the existing stages; unchanged) */
    assert_definite("E^(-x^2) Erf[x]", "{x, 0, Infinity}", "", "{}", "10^-18", "1");
    /* C20: a symbolic shift */
    assert_definite("x E^(-Pi (x - s)^2)", "{x, 0, Infinity}", ", Assumptions -> Element[s, Reals]",
                    "{s -> 2/3}", "10^-18", "1/2");
    /* C21: a complex shift */
    ASSERT(eval_is("Integrate[x E^(-(x - 1 - 2 I)^2), {x, -Infinity, Infinity}] === (1 + 2 I) Sqrt[Pi]", "True"));
    /* C22: E^(a + b x - c x^2), the constant part of the exponent */
    assert_definite("E^(a + b x - c x^2)", "{x, -Infinity, Infinity}", ", Assumptions -> c > 0",
                    "{a -> 7/5, b -> 9/10, c -> 3/4}", "10^-18", "1/2");
    /* C23: an x-free base, c^u = E^(u Log[c]) */
    assert_definite("x^2 2^(-(x - 1)^2)", "{x, -Infinity, Infinity}", "", "{}", "10^-18", "1/2");
    /* C24: the two halves of a Cosh share one factor and recombine */
    ASSERT(eval_is("Integrate[E^(-Pi x^2) Cosh[x], {x, 0, Infinity}] === E^(1/(4 Pi))/2", "True"));
    /* C26: E as the coefficient, a cross term, a half-line */
    assert_definite("(x^2 + y) Exp[-E (x - y)^2 - y^2]", "{x, 0, Infinity}", "", yv, "10^-18", "1/2");
}

/* C17-C18: double integrals over the plane and the quadrant. */
static void test_multiple(void) {
    ASSERT(eval_is("Module[{tr = AbsoluteTiming[Integrate[(x + 1)^2 E^(-Pi (x^2 + y^2)), "
                   "{x, -Infinity, Infinity}, {y, -Infinity, Infinity}]]}, "
                   "tr[[1]] < 1 && tr[[2]] === 1 + 1/(2 Pi) || tr[[2]] === (1 + 2 Pi)/(2 Pi)]", "True"));
    ASSERT(eval_is("Module[{tr = AbsoluteTiming[Integrate[(x + y) E^(-(x - 1)^2 - (y - 2)^2), "
                   "{x, 0, Infinity}, {y, 0, Infinity}]]}, "
                   "tr[[1]] < 1 && Abs[N[tr[[2]] - NIntegrate[(x + y) E^(-(x - 1)^2 - (y - 2)^2), "
                   "{x, 0, Infinity}, {y, 0, Infinity}]]] < 10^-6]", "True"));
    ASSERT(eval_is("Integrate[E^(-(x - y)^2 - y^2), {y, -Infinity, Infinity}, {x, -Infinity, Infinity}]", "Pi"));
}

/* C19, C25: antiderivatives. */
static void test_indefinite(void) {
    assert_indefinite("(x + y) E^(-Pi ((x - 6)^2 + (y - 3)^2))", "{x -> 7/10, y -> 13/10}");
    ASSERT(eval_is("Integrate[(x + y) E^(-Pi ((x - 6)^2 + (y - 3)^2)), x] === "
                   "-E^(-Pi ((x - 6)^2 + (y - 3)^2))/(2 Pi) + (6 + y) Erf[Sqrt[Pi] (x - 6)]/(2 E^(Pi (y - 3)^2))",
                   "True"));
    assert_indefinite("x^2 E^(-a x^2 + b x)", "{x -> 7/10, a -> 7/5, b -> 9/10}");
    assert_indefinite("x^4 E^(-Sqrt[2] (x - 1)^2)", "{x -> 7/10}");
    assert_indefinite("x E^(x^2 + x)", "{x -> 7/10}");
    /* the classical forms are kept */
    ASSERT(eval_is("Integrate[E^(-x^2), x] === Sqrt[Pi] Erf[x]/2", "True"));
    ASSERT(eval_is("Integrate[E^(x^2), x] === Sqrt[Pi] Erfi[x]/2", "True"));
    ASSERT(eval_is("Integrate[x E^(-x^2), x] === -E^(-x^2)/2", "True"));
}

/* Divergent and conditional integrals. */
static void test_negative(void) {
    /* E^(+Pi (x - 6)^2) on a half-line: unevaluated, with Integrate::idiv */
    ASSERT(eval_is("Check[Integrate[E^(Pi (x - 6)^2), {x, 0, Infinity}], \"div\", Integrate::idiv]",
                   "\"div\""));
    ASSERT(eval_is("Head[Quiet[Integrate[x E^((x - 1)^2 + y), {x, -Infinity, Infinity}]]] === Integrate",
                   "True"));
    ASSERT(eval_is("Check[Integrate[E^(-a (x - 1)^2), {x, -Infinity, Infinity}, Assumptions -> a < 0],"
                   " \"div\", Integrate::idiv]", "\"div\""));
    /* an undecided sign: the condition is carried */
    ASSERT(eval_is("Integrate[E^(-a (x - 1)^2), {x, -Infinity, Infinity}] === "
                   "ConditionalExpression[Sqrt[Pi]/Sqrt[a], Re[a] > 0]", "True"));
    ASSERT(eval_is("Integrate[E^(-a (x - 1)^2 + c), {x, -Infinity, Infinity}] === "
                   "ConditionalExpression[E^c Sqrt[Pi]/Sqrt[a], Re[a] > 0]", "True"));
    /* the Fresnel line Re[A] == 0 is left to the stages that own it */
    ASSERT(eval_is("Integrate[E^(I x^2), {x, -Infinity, Infinity}] === (1 + I) Sqrt[Pi]/Sqrt[2]", "True"));
    /* out of class: a rational factor, a non-polynomial exponent */
    ASSERT(eval_is("Integrate[E^(-x^2)/x, {x, 1, Infinity}] === -ExpIntegralEi[-1]/2", "True"));
    ASSERT(eval_is("Integrate[E^(-x^3), {x, 0, Infinity}] === Gamma[1/3]/3", "True"));
}

int main(void) {
    core_init();
    TEST(test_issue_270);
    TEST(test_issue_276);
    TEST(test_classes);
    TEST(test_multiple);
    TEST(test_indefinite);
    TEST(test_negative);
    printf("All Gaussian integration tests passed.\n");
    return 0;
}
