/* test_alg_curves_forms.c - algebraic-curves package, wave W3 (normal forms).
 *
 * AlgebraicCurveParametrization / AlgebraicCurveImplicitization (round trips),
 * WeierstrassForm (forward and inverse maps verified on the curve), JInvariant
 * (known values: 37a, Fermat cubic, quartic models), HyperellipticCurveQ
 * (Noether's quadric count) and HyperellipticForm, the Laurent diagnostic,
 * messages, docstrings and leak checks.
 */
#include "expr.h"
#include "eval.h"
#include "core.h"
#include "symtab.h"
#include "parse.h"
#include "print.h"
#include "alg_curves.h"
#include "ac_internal.h"
#include "test_utils.h"
#include <stdlib.h>
#include <string.h>

#define EQ(in, out) assert_eval_eq(in, out, 0)

static void test_parametrization(void) {
    EQ("AlgebraicCurveParametrization[x^2 + y^2 - 1, {x, y}, t]",
       "{x -> -(2 t)/(1 + t^2), y -> (1 - t^2)/(1 + t^2)}");
    EQ("AlgebraicCurveParametrization[y^2 - x^3, {x, y}, t]", "{x -> t^2, y -> t^3}");
    EQ("AlgebraicCurveParametrization[y^3 - x^7, {x, y}, t]", "{x -> t^3, y -> t^7}");
    /* every parametrization lies on its curve */
    const char* curves[] = { "(x^2 + y^2)^2 - (x^2 - y^2)",
                             "y^2 - (x^2 - 2)^2 (x + 5)", "x y - 1", "y - x^3 + x", "(y^2 - x^3)^2 - x^7" };
    for (size_t i = 0; i < sizeof curves / sizeof curves[0]; i++) {
        char buf[512];
        snprintf(buf, sizeof buf,
                 "PossibleZeroQ[Together[(%s) /. AlgebraicCurveParametrization[%s, {x, y}, t]]]",
                 curves[i], curves[i]);
        assert_eval_eq(buf, "True", 0);
    }
    /* round trip through the implicitization */
    EQ("AlgebraicCurveImplicitization[{x, y} /. AlgebraicCurveParametrization[(x^2 + y^2)^2 - (x^2 - y^2), {x, y}, t], t, {x, y}]",
       "AlgebraicCurve[-x^2 + x^4 + y^2 + 2 x^2 y^2 + y^4, {x, y}]");
    EQ("AlgebraicCurveParametrization[x^2 + y^2 - 1, {x, y}, t, \"Point\" -> {0, 1}]",
       "{x -> (2 t)/(1 + t^2), y -> (-1 + t^2)/(1 + t^2)}");
    test_mute_messages();
    EQ("Check[AlgebraicCurveParametrization[y^2 - x^3 - x, {x, y}, t], failed]", "failed");   /* genus 1 */
    EQ("Check[AlgebraicCurveParametrization[x^2 + y^2 + 1, {x, y}, t], failed]", "failed");   /* no Q-point */
}

static void test_implicitization(void) {
    EQ("AlgebraicCurveImplicitization[{(1 - t^2)/(1 + t^2), 2 t/(1 + t^2)}, t, {x, y}]",
       "AlgebraicCurve[-1 + x^2 + y^2, {x, y}]");
    EQ("AlgebraicCurveImplicitization[{t^2, t^3}, t, {x, y}]", "AlgebraicCurve[-x^3 + y^2, {x, y}]");
    /* a non-proper parametrization gives the same curve */
    EQ("AlgebraicCurveImplicitization[{t^4, t^6}, t, {x, y}]", "AlgebraicCurve[-x^3 + y^2, {x, y}]");
    EQ("AlgebraicCurveImplicitization[{t, t^2 + 1}, t, {x, y}]", "AlgebraicCurve[-1 - x^2 + y, {x, y}]");
}

static void test_weierstrass(void) {
    EQ("WeierstrassForm[y^2 - x^3 - x, {x, y}, {u, v}]",
       "{v^2 == u + u^3, {u -> x, v -> y}, {x -> u, y -> v}}");
    EQ("WeierstrassForm[y^2 + y - x^3 + x, {x, y}, {u, v}][[1]]", "v^2 == 1/4 - u + u^3");
    EQ("WeierstrassForm[x^3 + y^3 - 1, {x, y}, {u, v}][[1]]", "v^2 == -27/4 + u^3");
    EQ("WeierstrassForm[y^2 - x^4 - 1, {x, y}, {u, v}][[1]]", "v^2 == -4 u + u^3");
    /* forward map: the image satisfies the model on the curve */
    EQ("Module[{w = WeierstrassForm[x^3 + y^3 + x y + 1, {x, y}, {u, v}]},"
       " PossibleZeroQ[PolynomialRemainder[Numerator[Together[(w[[1, 1]] - w[[1, 2]]) /. w[[2]]]], x^3 + y^3 + x y + 1, y]]]",
       "True");
    /* inverse map: the curve vanishes modulo the model */
    EQ("Module[{w = WeierstrassForm[x^3 + y^3 + x y + 1, {x, y}, {u, v}]},"
       " PossibleZeroQ[PolynomialRemainder[Numerator[Together[(x^3 + y^3 + x y + 1) /. w[[3]]]], w[[1, 1]] - w[[1, 2]], v]]]",
       "True");
    test_mute_messages();
    EQ("Check[WeierstrassForm[y^2 - x^5 - 1, {x, y}, {u, v}], failed]", "failed");              /* genus 2 */
}

static void test_jinvariant(void) {
    EQ("JInvariant[y^2 + y - x^3 + x, {x, y}]", "110592/37");      /* 37a */
    EQ("JInvariant[y^2 - x^3 - x, {x, y}]", "1728");
    EQ("JInvariant[x^3 + y^3 - 1, {x, y}]", "0");
    EQ("JInvariant[y^2 - x^3 - 1, {x, y}]", "0");
    EQ("JInvariant[y^2 - x^4 - 1, {x, y}]", "1728");                 /* quartic invariants */
    EQ("JInvariant[y^2 - x (x - 1) (x - 2), {x, y}]", "1728");
    EQ("JInvariant[y^2 - x^3 + 3 x - 3, {x, y}]", "-6912/5");      /* 1728 4 a^3/(4 a^3 + 27 b^2) */
}

static void test_hyperelliptic(void) {
    EQ("HyperellipticCurveQ[y^2 - x^5 - 1, {x, y}]", "True");
    EQ("HyperellipticCurveQ[y^2 - x^7 - x, {x, y}]", "True");
    EQ("HyperellipticCurveQ[y^3 + 2 x^3 y - x^7, {x, y}]", "True");   /* genus 2 */
    EQ("HyperellipticCurveQ[x^4 + y^4 - 1, {x, y}]", "False");        /* smooth quartic */
    EQ("HyperellipticCurveQ[x^3 y + y^3 + x, {x, y}]", "False");      /* Klein */
    EQ("HyperellipticCurveQ[y^2 - x^3 - x, {x, y}]", "False");        /* genus 1 */
    EQ("HyperellipticForm[y^2 - x^5 - 1, {x, y}, {u, v}]", "{v^2 == 1 + u^5, {u -> x, v -> y}}");
    EQ("HyperellipticForm[3 y^2 - 12 x^6 - 1, {x, y}, {u, v}]", "{v^2 == 3 + 36 u^6, {u -> x, v -> 3 y}}");
    test_mute_messages();
    EQ("Check[HyperellipticForm[x^4 + y^4 - 1, {x, y}, {u, v}], failed]", "failed");
}

static void test_laurent(void) {
    EQ("AlgebraicCurve[y^2 - x^3 - x, {x, y}][\"LaurentCoefficients\", {0, 1, 0}, x, {-3, 2}]",
       "{0, 1, 0, 0, 0, -1/3}");
    EQ("AlgebraicCurve[y^2 - x^3 - x, {x, y}][\"LaurentCoefficients\", {0, 0}, x, {-1, 3}]",
       "{0, 0, 0, 1, 0}");
}

static void test_docs(void) {
    const char* heads[] = { "AlgebraicCurveParametrization", "AlgebraicCurveImplicitization", "WeierstrassForm",
                            "JInvariant", "HyperellipticCurveQ", "HyperellipticForm" };
    for (size_t i = 0; i < sizeof heads / sizeof heads[0]; i++) {
        const char* doc = symtab_get_docstring(heads[i]);
        if (!doc || strlen(doc) < 250) {
            fprintf(stderr, "FAIL: docstring of %s is missing or short\n", heads[i]);
            abort();
        }
        char buf[256];
        snprintf(buf, sizeof buf, "MemberQ[Attributes[%s], Protected]", heads[i]);
        assert_eval_eq(buf, "True", 0);
    }
}

/* A check robust to bounded kernel caches: warm up, then no growth. */
static void leak_free_warm(const char* in) {
    (void)test_eval_live_delta(in, 16);
    int64_t d = test_eval_live_delta(in, 32);
    if (d != 0) {
        fprintf(stderr, "FAIL: %s leaks %lld bytes over 32\n", in, (long long)d);
        abort();
    }
    assert_symbols_stable(in, 4);
}

static void test_leaks(void) {
    test_mute_messages();
    ac_cache_clear();
    leak_free_warm("AlgebraicCurveParametrization[(x^2 + y^2)^2 - (x^2 - y^2), {x, y}, t]");
    leak_free_warm("AlgebraicCurveImplicitization[{t^2, t^3}, t, {x, y}]");
    leak_free_warm("WeierstrassForm[y^2 + y - x^3 + x, {x, y}, {u, v}]");
    leak_free_warm("JInvariant[y^2 - x^4 - 1, {x, y}]");
    leak_free_warm("HyperellipticCurveQ[x^4 + y^4 - 1, {x, y}]");
    leak_free_warm("HyperellipticForm[y^2 - x^5 - 1, {x, y}, {u, v}]");
    leak_free_warm("WeierstrassForm[y^2 - x^5 - 1, {x, y}, {u, v}]");
    /* benchmark 268: point-free JInvariant routes, failure paths, renamed parameter */
    leak_free_warm("JInvariant[3 x^3 + 4 y^3 + 5, {x, y}]");
    leak_free_warm("JInvariant[x^2 y^2 - x^2 - y^2 - 3, {x, y}]");
    leak_free_warm("AlgebraicCurveImplicitization[{Sin[t], t}, t, {x, y}]");
    leak_free_warm("AlgebraicCurveImplicitization[{a t^2, t^3}, t, {x, y}]");
    leak_free_warm("AlgebraicCurveParametrization[y^2 - x^3, {x, y}, x]");
    ac_cache_clear();
}

/* Benchmark 268 (stress test against AXIOM / FriCAS / PARI) regressions. */
static void test_stress_regressions(void) {
    /* a parameter named like a curve variable was substituted away ({x -> 1, y -> 1}) */
    EQ("AlgebraicCurveParametrization[y^2 - x^3, {x, y}, x]", "{x -> x^2, y -> x^3}");
    EQ("AlgebraicCurveParametrization[(x^2 + y^2)^2 - (x^2 - y^2), {x, y}, y]",
       "{x -> (1 - y^4)/(1 + 6 y^2 + y^4), y -> (-2 y + 2 y^3)/(1 + 6 y^2 + y^4)}");
    test_mute_messages();
    /* a non-rational X(t) became AlgebraicCurve[Resultant[...]]; symbolic coefficients an inert curve */
    EQ("Check[AlgebraicCurveImplicitization[{Sin[t], t}, t, {x, y}], failed]", "failed");
    EQ("Check[AlgebraicCurveImplicitization[{a t^2, t^3}, t, {x, y}], failed]", "failed");
    EQ("AlgebraicCurveImplicitization[{t^2, t^3}, t, {x, y}]", "AlgebraicCurve[-x^3 + y^2, {x, y}]");
    /* the arity message counts the call as written (f, {x, y} is two arguments) */
    EQ("Check[WeierstrassForm[y^2 - x^3 - 1, {x, y}], failed, WeierstrassForm::argt]", "failed");
    /* JInvariant without a rational point (values from PARI's ellfromeqn) */
    EQ("JInvariant[3 x^3 + 4 y^3 + 5, {x, y}]", "0");                         /* Selmer: no point */
    EQ("JInvariant[x^2 y^2 - x^2 - y^2 - 3, {x, y}]", "2048/3");               /* biquadratic      */
    EQ("JInvariant[x^3 + y^3 + x y - 1, {x, y}]", "-10218313/17576");
    EQ("JInvariant[x^2 y^2 - 2 x^2 + 3 y^2 + x y - 1, {x, y}]", "7916293657/1253094");
    EQ("JInvariant[x^2 y + y^2 x + x + y + 1 + x^3, {x, y}]", "32768/459");
    EQ("JInvariant[x^3 + 2 y^3 - 3 x y + x - 1, {x, y}]", "2657205/1546");
}

int main(void) {
    symtab_init();
    core_init();
#ifdef USE_FLINT
    TEST(test_parametrization);
    TEST(test_implicitization);
    TEST(test_weierstrass);
    TEST(test_jinvariant);
    TEST(test_hyperelliptic);
    TEST(test_stress_regressions);
    TEST(test_laurent);
    TEST(test_docs);
    TEST(test_leaks);
#endif
    ac_cache_clear();
    printf("All alg_curves forms tests passed!\n");
    return 0;
}
