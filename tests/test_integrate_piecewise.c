/* test_integrate_piecewise.c
 *
 * Definite integration of piecewise integrands (integrate_piecewise.c):
 *   1. a breakpoint whose position against a symbolic bound (or a symbolic
 *      breakpoint against the bounds) is not decided is split on its four
 *      configurations, each integrated under its own condition, and the
 *      values combined into a Piecewise (issue #260);
 *   2. a reversed range is minus the forward one.
 * Values are also checked against NIntegrate at sample bounds on both sides
 * of every breakpoint.
 */
#include "core.h"
#include "test_utils.h"
#include "expr.h"
#include "eval.h"
#include "parse.h"
#include "symtab.h"
#include "message.h"
#include <stdio.h>
#include <string.h>

static void check_eq(const char* input, const char* expected) {
    Expr* p = parse_expression(input);
    ASSERT(p != NULL);
    Expr* r = evaluate(p);
    char* s = expr_to_string(r);
    if (strcmp(s, expected) != 0)
        fprintf(stderr, "FAIL: %s\n  expected: %s\n  actual:   %s\n", input, expected, s);
    ASSERT_STR_EQ(s, expected);
    free(s); expr_free(p); expr_free(r);
}

/* Integrate[f, {x, a, t}, opts] agrees with NIntegrate at each sample t. */
static void check_vs_numeric(const char* f, const char* a, const char* opts) {
    char buf[2048];
    snprintf(buf, sizeof(buf),
             "With[{r = Integrate[%s, {x, %s, t}%s]}, FreeQ[r, Integrate] && "
             "Max[Table[Abs[N[r /. t -> tv] - NIntegrate[%s, {x, %s, tv}]], "
             "{tv, {-2.5, -0.5, 0.5, 1.5, 2.5, 3.5}}]] < 10^-8]",
             f, a, opts, f, a);
    check_eq(buf, "True");
}

static void test_symbolic_bound_split(void) {
    /* the issue */
    check_eq("Integrate[UnitStep[1 - x], {x, 0, t}, Assumptions -> t > 0]",
             "Piecewise[{{1, 1 < t}}, t]");
    check_eq("Integrate[UnitStep[1 - x], {x, 0, t}]", "Piecewise[{{1, t > 1}}, t]");
    check_eq("Integrate[Piecewise[{{1, x < 1}}], {x, 0, t}, Assumptions -> t > 0]",
             "Piecewise[{{1, 1 < t}}, t]");
    check_eq("Integrate[UnitStep[x - 1], {x, 0, t}, Assumptions -> t > 0]",
             "Piecewise[{{-1 + t, 1 < t}}, 0]");
    /* two undecided breakpoints: one flat Piecewise */
    check_eq("Integrate[UnitStep[1 - x] + UnitStep[2 - x], {x, 0, t}, Assumptions -> t > 0]",
             "Piecewise[{{3, t > 2}, {1 + t, 1 < t}}, 2 t]");
    /* a symbolic breakpoint against numeric bounds */
    check_eq("Integrate[UnitStep[x - c], {x, 0, 3}]",
             "Piecewise[{{3 - c, 0 < c < 3}, {3, c <= 0}}, 0]");
    /* the class, against NIntegrate on every side of every breakpoint */
    check_vs_numeric("UnitStep[1 - x]", "0", "");
    check_vs_numeric("UnitStep[1 - x] + UnitStep[2 - x]", "0", "");
    check_vs_numeric("x UnitStep[2 - x]", "0", "");
    check_vs_numeric("Abs[x]", "-1", "");
    check_vs_numeric("Abs[x - 1]", "0", "");
    check_vs_numeric("Max[x, 1]", "0", "");
    check_vs_numeric("Min[x^2, 1]", "0", "");
    check_vs_numeric("Sign[x - 2] x", "1", "");
    check_vs_numeric("Piecewise[{{x, x < 1}, {2 - x, x < 2}}, 0]", "0", "");
}

static void test_reversed_range(void) {
    check_eq("Integrate[UnitStep[1 - x], {x, 3, 0}]", "-1");
    check_eq("Integrate[Abs[x], {x, 1, -1}]", "-1");
    check_eq("Integrate[Max[x, 2], {x, 3, 0}]", "-13/2");
}

/* Review 2026-12-30: If and Mod are read as Piecewise and Floor; a step
 * head of a non-linear argument jumps at the solutions of g == k (B12, B40,
 * B36, B06, B33). */
static void test_if_mod_nonlinear_steps(void) {
    /* If, Mod and non-linear step arguments (B12, B40, B36, B06, B33) */
    check_eq("Integrate[If[x > 1, x^2, 1], {x, 0, 2}]", "10/3");
    check_eq("Integrate[If[x^2 > 1/4, 1, 0], {x, -1, 1}]", "1");
    check_eq("Integrate[Mod[x, 1], {x, 0, 3}]", "3/2");
    check_eq("Integrate[Floor[x^2], {x, 0, 2}]", "5 - Sqrt[2] - Sqrt[3]");
    check_eq("Integrate[Floor[1/x], {x, 1/4, 1}]", "13/12");
    check_eq("Integrate[Mod[x^2, 2], {x, 0, 2}]", "-4/3 + 2 Sqrt[2]");
    /* a pole of the step argument on the range: no breakpoint set, unevaluated */
    check_eq("Integrate[Floor[1/x], {x, -1, 1}]", "Integrate[Floor[1/x], {x, -1, 1}]");
    /* the linearity probe g(0) of Floor[1/x] is muted: no Power::infy */
    check_eq("Check[Integrate[Floor[1/x], {x, 1/4, 1}], \"FAILED\"]", "13/12");
}

int main(void) {
    symtab_init();
    core_init();
    test_mute_messages();
    TEST(test_symbolic_bound_split);
    TEST(test_reversed_range);
    TEST(test_if_mod_nonlinear_steps);
    printf("All integrate_piecewise tests passed!\n");
    return 0;
}
