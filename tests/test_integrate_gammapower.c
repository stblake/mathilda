/* test_integrate_gammapower.c — the incomplete-Gamma stage (integrate_gammapower.c).
 *
 * Two recognizers:
 *  - K x^p E^(a x^m), p SYMBOLIC, m a positive integer (the original stage);
 *  - K x^p T(c x^q), T in {Exp, Sin, Cos, Sinh, Cosh}, q an exact nonzero
 *    rational, s = (p+1)/q with 2s not an integer (v0.6588), through the
 *    branch-exact G(a) = -(1/q) x^(p+1) w^(-s) Gamma[s, w], w = -a x^q.
 *    Integrate[Sin[x^(3/2)], x] reached only the Meijer G tail before (3.6 s,
 *    a HypergeometricPFQ, close to that stage's 5 s budget); FriCAS answers it
 *    in Gamma functions.
 * Every answer is checked by differentiation at real points on both sides of 0
 * and at a complex point: the form needs no branch convention, so the residual
 * is zero everywhere, not only on x > 0.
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

/* Integrate[f, x] closes in under `secs` seconds to a Gamma form whose
 * derivative is f at x = 3/7, 2, -5/3 and 1 + I (to 10^-20 at 30 digits),
 * with any parameters at the given rules. */
static void assert_gamma(const char* f, const char* params, int secs) {
    char buf[2048];
    snprintf(buf, sizeof(buf),
        "Quiet[With[{t = AbsoluteTiming[Integrate[%s, x]]}, With[{F = t[[2]]},"
        " t[[1]] < %d && FreeQ[F, Integrate | HypergeometricPFQ] && !FreeQ[F, Gamma] &&"
        " And @@ (Abs[N[(D[F, x] - (%s)) /. %s /. x -> #, 30]] < 10^-20 & /@ {3/7, 2, -5/3, 1 + I})]]]",
        f, secs, f, params);
    ASSERT_MSG(eval_is(buf, "True"), "%s: expected a verified Gamma form", f);
}

static void test_trig_power(void) {
    /* the reported case, and its family */
    assert_gamma("Sin[x^(3/2)]", "{}", 2);
    assert_gamma("Cos[x^(3/2)]", "{}", 2);
    assert_gamma("x Sin[x^(3/2)]", "{}", 2);
    assert_gamma("5 Sqrt[x] Cos[x^(5/2)]", "{}", 2);
    assert_gamma("Sin[x^3]", "{}", 2);           /* was a 3.6 s HypergeometricPFQ */
    assert_gamma("Sin[x]/x^(1/3)", "{}", 2);
    /* hyperbolic and exponential kernels */
    assert_gamma("Sinh[x^(3/2)]", "{}", 2);
    assert_gamma("Cosh[3 x^(4/3)]", "{}", 2);
    assert_gamma("E^(x^(3/2))", "{}", 2);
    assert_gamma("E^(-2 x^(5/3))", "{}", 2);
    /* symbolic coefficient and symbolic power */
    assert_gamma("Sin[a x^(3/2)]", "{a -> 7/5}", 3);
    assert_gamma("x^n Sin[x^3]", "{n -> 2/7}", 3);
}

/* 2s an integer: the elementary / Fresnel / Erf / exponential-integral forms of
 * the later stages are kept (the stage declines). */
static void test_declines(void) {
    ASSERT_MSG(eval_is("Integrate[x^2 Sin[x^3], x]", "Times[Rational[-1, 3], Cos[Power[x, 3]]]"),
               "x^2 Sin[x^3] must stay elementary");
    ASSERT_MSG(eval_is("FreeQ[Integrate[Sin[x^2], x], Gamma] && !FreeQ[Integrate[Sin[x^2], x], FresnelS]", "True"),
               "Sin[x^2] must stay a Fresnel form");
    ASSERT_MSG(eval_is("FreeQ[Integrate[Sin[Sqrt[x]], x], Gamma | Integrate]", "True"),
               "Sin[Sqrt[x]] must stay elementary");
    ASSERT_MSG(eval_is("Integrate[E^(-x^2), x]", "Times[Rational[1, 2], Power[Pi, Rational[1, 2]], Erf[x]]"),
               "E^(-x^2) must stay an Erf form");
    /* s = 0: an exponential-integral case (SinIntegral in the full kernel) */
    ASSERT_MSG(eval_is("FreeQ[Quiet[Integrate[Sin[x]/x, x]], Gamma]", "True"), "Sin[x]/x is not this stage's");
    ASSERT_MSG(eval_is("FreeQ[Integrate[E^x/Sqrt[x], x], Gamma]", "True"), "E^x/Sqrt[x] must stay Erfi");
    /* two kernels, or a non-monomial argument: not this stage's shape */
    ASSERT_MSG(eval_is("FreeQ[Integrate[Sin[x^(3/2) + x], x], Gamma[_, _]]", "True"),
               "Sin[x^(3/2) + x] is not a monomial argument");
    /* the symbolic-exponent recognizer is unchanged */
    ASSERT_MSG(eval_is("Integrate[x^n E^(-x), x]", "Times[-1, Gamma[Plus[1, n], x]]"),
               "x^n E^(-x) keeps its form");
}

/* The symbolic-exponent recognizer x^p E^(a x^m) is branch-exact (v0.6956): its
 * answer differentiates back at a point in every sign quadrant of (a, x).  The
 * former -(1/m) (-a)^(-s) Gamma[s, -a x^m] held only under (-a x^m)^k ==
 * (-a)^k x^(m k): at a = -1, x = -2, k = 1/2 its derivative was -Sqrt[2] I
 * against Sqrt[2] I. */
static void test_symbolic_exponent_every_branch(void) {
    ASSERT_MSG(eval_is("Integrate[x^k E^(-a x), x] === -x^(1 + k) (a x)^(-1 - k) Gamma[1 + k, a x]", "True"),
               "x^k E^(-a x) takes the branch-exact form");
    const char* fs[] = { "x^k E^(-a x)", "x^k E^(a x)", "x^k E^(-a x^2)", "3 x^k E^(a x^3)", "x^k E^(-a x)/b", NULL };
    for (int i = 0; fs[i]; i++) {
        char buf[512];
        snprintf(buf, sizeof buf,
                 "With[{F = Integrate[%s, x]}, FreeQ[F, Integrate] && And @@ Flatten[Table["
                 "Chop[N[(D[F, x] - %s) /. {a -> sa, k -> 1/2, b -> 3, x -> sx}]] == 0,"
                 " {sa, {1, -1, I}}, {sx, {2, -2, 1 + I}}]]]", fs[i], fs[i]);
        if (!eval_is(buf, "True")) fprintf(stderr, "branch check failed: %s\n", fs[i]);
        ASSERT_MSG(eval_is(buf, "True"), "antiderivative differentiates back on every branch");
    }
}

/* Symbolic powers of transcendental functions skip the ParallelMixed stages in
 * the Automatic cascade (v0.6956): they declined after 10 s (Sin[l x]^n) and
 * 45-55 s (ArcSin[b x]^-k); now well inside a 3 s budget.  The elementary closes
 * of such powers are DerivativeDivides', earlier, and stay. */
static void test_symbolic_transcendental_powers_fast(void) {
    const char* slow[] = { "Sin[l x]^n", "Cos[b x]^k", "Log[l x]^k", "Tan[l x]^n", "ArcSin[b x]^(-k)", NULL };
    for (int i = 0; slow[i]; i++) {
        char buf[256];
        snprintf(buf, sizeof buf, "TimeConstrained[Head[Quiet[Integrate[%s, x]]], 3, $Aborted]", slow[i]);
        if (!eval_is(buf, "Integrate")) fprintf(stderr, "slow or wrong: %s\n", slow[i]);
        ASSERT_MSG(eval_is(buf, "Integrate"), "a symbolic transcendental power declines quickly");
    }
    ASSERT_MSG(eval_is("Integrate[Log[x]^n/x, x] === Log[x]^(1 + n)/(1 + n)", "True"), "Log[x]^n/x closes");
    ASSERT_MSG(eval_is("Integrate[Tan[x]^n Sec[x]^2, x] === Tan[x]^(1 + n)/(1 + n)", "True"), "Tan^n Sec^2 closes");
    ASSERT_MSG(eval_is("FreeQ[Integrate[Sin[x]^n Cos[x], x], Integrate]", "True"), "Sin^n Cos closes");
    ASSERT_MSG(eval_is("PossibleZeroQ[D[Integrate[Sin[x]^n Cos[x], x], x] - Sin[x]^n Cos[x]]", "True"),
               "Sin^n Cos differentiates back");
}

/* (a + b x)^p E^(c x) by the exact shift u = a + b x.  Sqrt[1 + x] E^(-x) took
 * 11 s and came back unevaluated while Sqrt[x] E^(-x) closed in 8 ms. */
static void test_shifted_base(void) {
    const char* fs[] = { "Sqrt[1 + x] E^(-x)", "Sqrt[1 + x] E^(-2 x)", "(a + b x)^(1/3) E^(c x + 1)",
                         "(a + b x)^k E^(-x)", "E^x/Sqrt[2 - x]", "k E^(-2 x) (3 + x)^(-3/2)", NULL };
    for (int i = 0; fs[i]; i++) {
        char buf[512];
        snprintf(buf, sizeof buf,
                 "TimeConstrained[With[{F = Integrate[%s, x]}, FreeQ[F, Integrate] && And @@ Table["
                 "Abs[N[(D[F, x] - %s) /. {a -> 13/10, b -> 3/5, c -> 2, k -> 1/3, x -> sx}, 20]] < 10^-12,"
                 " {sx, {7/10, -27/10, 1 + I}}]], 5, $Aborted]", fs[i], fs[i]);
        if (!eval_is(buf, "True")) fprintf(stderr, "shifted base failed: %s\n", fs[i]);
        ASSERT_MSG(eval_is(buf, "True"), "a shifted base closes and differentiates back");
    }
}

int main(void) {
    core_init();
    TEST(test_trig_power);
    TEST(test_declines);
    TEST(test_symbolic_exponent_every_branch);
    TEST(test_shifted_base);
    TEST(test_symbolic_transcendental_powers_fast);
    printf("All GammaPower integration tests passed.\n");
    return 0;
}
