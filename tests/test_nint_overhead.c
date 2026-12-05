/* Tests for the NIntegrate per-call overhead work and the per-call context.
 *
 *  - ni_body_nonoscillatory: the symbolic screen that lets a finite-range
 *    integral skip the oscillatory-endpoint probe.  It must say "cannot
 *    oscillate" only for real exp-log integrands (and never for a
 *    trigonometric, complex-exponential, x^x-type, unknown or black-box one).
 *  - the values of integrals that now skip the probe are unchanged, and the
 *    oscillatory endpoints the probe exists for are still found;
 *  - the per-call NiContext: an inner integral (iterated, or abandoned by
 *    TimeConstrained) leaves no state behind for the next or enclosing call.
 *  - a loose overhead bound for a trivial integral.
 *
 * Reference values: closed forms or mpmath (quad / quadosc at 30 digits).
 */

#include "core.h"
#include "eval.h"
#include "expr.h"
#include "parse.h"
#include "print.h"
#include "symtab.h"
#include "sym_names.h"
#include "test_utils.h"
#include "nint_internal.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static char* eval_str(const char* input) {
    Expr* p = parse_expression(input);
    ASSERT(p != NULL);
    Expr* e = evaluate(p);
    expr_free(p);
    char* s = expr_to_string(e);
    expr_free(e);
    return s;
}

static bool close_to(const char* input, const char* expected, double tol) {
    char buf[4096];
    snprintf(buf, sizeof buf,
             "N[Abs[Re[(%s) - (%s)]] + Abs[Im[(%s) - (%s)]]] < %.17g",
             input, expected, input, expected, tol);
    char* s = eval_str(buf);
    bool ok = (strcmp(s, "True") == 0);
    if (!ok) fprintf(stderr, "  close_to FAIL: |%s - (%s)| < %g  =>  %s\n",
                     input, expected, tol, s);
    free(s);
    return ok;
}

#define ASSERT_CLOSE(input, expected, tol)                                   \
    ASSERT_MSG(close_to((input), (expected), (tol)),                         \
               "%s ~= %s (tol %g)", (input), (expected), (tol))

#define ASSERT_TRUE_EXPR(input)                                              \
    do {                                                                     \
        char* _s = eval_str(input);                                          \
        ASSERT_MSG(strcmp(_s, "True") == 0, "%s => %s", (input), _s);        \
        free(_s);                                                            \
    } while (0)

/* The screen on the evaluated integrand, as ni_core_finite sees it. */
static bool nonosc(const char* body) {
    Expr* p = parse_expression(body);
    Expr* e = evaluate(p);
    expr_free(p);
    Expr* xs = expr_new_symbol("x");
    bool r = ni_body_nonoscillatory(e, xs->data.symbol.name);
    expr_free(xs);
    expr_free(e);
    return r;
}

static void test_screen_accepts_exp_log(void) {
    const char* yes[] = {
        "x", "x^2 + 3 x - 1", "1/(1 + x^2)", "Exp[-2 x^2]", "E^(-x) x^5",
        "Sqrt[x] Log[x]", "x^(1/3)", "x^(-9/10)", "2^x", "Pi^(x^2)",
        "Abs[x - 1/2]", "Log[1 + x^2]/x", "Exp[-1/x]/x^2", "1.5 x^2.5",
        "Exp[Exp[x]]", "(x - 2)^(1/2)", "Log[-x]", "Exp[Abs[Log[x]]]",
        "x^2 Exp[-x] + Log[x]^3", "EulerGamma x + GoldenRatio",
    };
    for (size_t i = 0; i < sizeof yes / sizeof *yes; i++)
        ASSERT_MSG(nonosc(yes[i]), "expected non-oscillatory: %s", yes[i]);
}

static void test_screen_keeps_probe(void) {
    const char* no[] = {
        "Sin[x]", "Cos[Log[x]/x]", "x Sin[1/x]", "Exp[I/x]", "E^(I x)",
        "x^I", "x^x", "x^(1/x)", "Exp[Log[x]/x]", "Exp[Sqrt[x - 2]/x]",
        "(-2)^(1/2 + 1/x)", "Exp[(-2)^(1/2)/x]", "(1 + I) x", "a x",
        "f[x]", "BesselJ[0, 1/x]", "AiryAi[-1/x]", "Gamma[x]",
        "Piecewise[{{x, x < 1/2}}, 1]", "Integrate[f[x, y], {y, 0, 1}]",
        "Exp[x Log[x]]", "Exp[Log[2] x]^I",
    };
    for (size_t i = 0; i < sizeof no / sizeof *no; i++)
        ASSERT_MSG(!nonosc(no[i]), "expected the probe to stay: %s", no[i]);
}

/* Integrals that now skip the probe: unchanged values. */
static void test_values_without_probe(void) {
    ASSERT_CLOSE("NIntegrate[x, {x, 0, 1}]", "1/2", 1e-14);
    ASSERT_CLOSE("NIntegrate[Exp[-x^2], {x, 0, 1}]",
                 "0.746824132812427025399467436132", 1e-13);
    ASSERT_CLOSE("NIntegrate[1/Sqrt[x], {x, 0, 1}]", "2", 1e-10);
    ASSERT_CLOSE("NIntegrate[x^(1/3) Log[x], {x, 0, 1}]", "-9/16", 1e-10);
    ASSERT_CLOSE("NIntegrate[Exp[-1/x]/x^2, {x, 0, 1}]",
                 "0.367879441171442321595523770161", 1e-12);
    ASSERT_CLOSE("NIntegrate[x y z, {x, 0, 1}, {y, 0, 1 - x}, {z, 0, 1 - x - y}]",
                 "1/720", 1e-14);
    ASSERT_CLOSE("NIntegrate[x y, {x, 0, 1}, {y, 0, 1 - x}]", "1/24", 1e-14);
    ASSERT_CLOSE("Total[Table[NIntegrate[Exp[-a x^2], {x, 0, 1}], {a, 1, 3}]]",
                 "Sum[Sqrt[Pi/a]/2 Erf[Sqrt[a]], {a, 1, 3}]", 1e-12);
    /* at WorkingPrecision (the MPFR oscillatory-endpoint screen) */
    ASSERT_CLOSE("NIntegrate[Exp[-x^2], {x, 0, 1}, WorkingPrecision -> 30]",
                 "Sqrt[Pi]/2 Erf[1]", 1e-26);
    ASSERT_TRUE_EXPR("Precision[NIntegrate[Exp[-x^2], {x, 0, 1}, "
                     "WorkingPrecision -> 30]] == 30");
}

/* The endpoints the probe exists for are still found. */
static void test_oscillatory_endpoints_still_found(void) {
    ASSERT_CLOSE("NIntegrate[Cos[Log[x]/x], {x, 0, 1}]",
                 "0.32473401260165490375", 1e-7);
    ASSERT_CLOSE("NIntegrate[Sin[1/x], {x, 0, 1}]",
                 "0.504067061906928371989856117741", 1e-7);
    ASSERT_CLOSE("NIntegrate[x^x, {x, 0, 1}]",
                 "0.783430510712134407059264386527", 1e-12);
    ASSERT_CLOSE("NIntegrate[Sin[1/(x (1 - x))], {x, 0, 1}]",
                 "-0.42056493771992560235", 1e-7);
}

/* NiContext: no state survives an abandoned or nested call. */
static void test_context_isolation(void) {
    /* x^x^x leaves the double range: the machine pass escalates to MPFR. */
    ASSERT_TRUE_EXPR("Head[NIntegrate[x^x^x, {x, 1, 2}]] === Real");
    /* abandoned by a timeout mid-run, then a fresh machine call */
    char* s = eval_str("TimeConstrained[NIntegrate[x^x^x, {x, 1, 6}, "
                       "WorkingPrecision -> 200], 0.05, $Aborted]");
    free(s);
    ASSERT_CLOSE("NIntegrate[1/(1 + x^2), {x, 0, 1}]", "Pi/4", 1e-14);
    ASSERT_TRUE_EXPR("MachineNumberQ[NIntegrate[1/(1 + x^2), {x, 0, 1}]]");
    ASSERT_TRUE_EXPR("Precision[NIntegrate[1/(1 + x^2), {x, 0, 1}, "
                     "WorkingPrecision -> 25]] == 25");
    /* an inner integral that times out inside an outer integrand: the outer
     * call keeps its own (machine) verdict */
    ASSERT_CLOSE("NIntegrate[y + 0 TimeConstrained[NIntegrate[x^x^x, {x, 1, 6}, "
                 "WorkingPrecision -> 100], 10^-6, 0], {y, 0, 1}]", "1/2", 1e-12);
    ASSERT_TRUE_EXPR("MachineNumberQ[NIntegrate[x, {x, 0, 1}]]");
    /* iterated integral whose inner integrals run at WorkingPrecision with a
     * machine-precision endpoint record each: the outer result is labelled
     * with the precision asked for */
    ASSERT_CLOSE("NIntegrate[x y, {x, 0, 1}, {y, 0, x}, WorkingPrecision -> 20]",
                 "1/8", 1e-16);
}

/* Loose bound: 200 trivial integrals well under a second even on a loaded
 * machine (about 1.6 ms of work at ~8 us each; it was ~70 us each). */
static void test_overhead_bound(void) {
    ASSERT_TRUE_EXPR("First[AbsoluteTiming[Table[NIntegrate[a x, {x, 0, 1}], "
                     "{a, 1, 200}]]] < 1.0");
}

int main(void) {
    symtab_init();
    core_init();

    TEST(test_screen_accepts_exp_log);
    TEST(test_screen_keeps_probe);
    TEST(test_values_without_probe);
    TEST(test_oscillatory_endpoints_still_found);
    TEST(test_context_isolation);
    TEST(test_overhead_bound);

    printf("\nAll nint_overhead_tests passed.\n");
    return 0;
}
