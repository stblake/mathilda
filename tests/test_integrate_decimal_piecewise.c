/* test_integrate_decimal_piecewise.c
 *
 * Regression tests for
 *   1. definite Integrate over an infinite range with decimal coefficients
 *      (rationalised on entry, integrated exactly, numericalised),
 *   2. Residue at an inexact pole of an inexact rational function,
 *   3. piecewise integrands (Abs/Sign/UnitStep/Boole/Piecewise/Max/Min) whose
 *      branch switch sits at a transcendental root that Solve returns only on
 *      its principal Lambert branch.
 * Expected values were computed with mpmath.quad split at the roots.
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

/* |expr - value| < tol */
static void check_near(const char* expr, const char* value, const char* tol) {
    char buf[1024];
    snprintf(buf, sizeof(buf), "Abs[N[%s] - (%s)] < %s", expr, value, tol);
    check_eq(buf, "True");
}

static void test_decimal_infinite(void) {
    check_near("Integrate[1/(x^2+1.5),{x,-Infinity,Infinity}]", "2.565099660", "10^-6");
    check_near("Integrate[1/(x^2+0.5),{x,0,Infinity}]", "2.221441469", "10^-6");
    check_near("Integrate[1/(1.08+x^2)^2,{x,-Infinity,Infinity}]", "1.39957", "10^-3");
    check_near("Integrate[Log[x]/(x^2+0.98),{x,0,Infinity}]", "-0.016028261", "10^-6");
    check_near("Integrate[1/(1+0.7 x^2),{x,-Infinity,Infinity}]", "3.755", "10^-3");
    check_near("Integrate[1/(x^2+1.5),{x,0,Infinity}]", "1.2825498", "10^-6");
}

/* Issue #306.  Before the switch the upper limit is t, afterwards it is 1.
 * Chop the symbolic result first.  Values from quadrature on the two ranges. */
static void test_decimal_step_chop(void) {
    check_eq("q[t_] = Integrate[(0.0 + 0.52999894000318 Sin[1.8867962264113207 (t-x)]"
             " Exp[-0.8 (t-x)]) UnitStep[1-x], {x,0,t}, Assumptions->Element[t,Reals]];"
             "p[t_] = Chop[q[t]]; FreeQ[p[t], Integrate]", "True");
    check_near("p[0.5]", "0.08962059478992495", "10^-10");
    check_near("q[3]", "-0.06302861583520024", "10^-10");
    check_near("p[3]", "-0.06302861583520024", "10^-10");
    check_eq("Clear[p,q]", "Null");
}

static void test_decimal_residue(void) {
    check_near("Im[Residue[1/(x^2+1.5),{x,I Sqrt[1.5]}]]", "-0.4082482905", "10^-8");
    check_near("Residue[x/(x^2-1.5),{x,Sqrt[1.5]}]", "0.5", "10^-8");
}

static void test_piecewise_roots(void) {
    check_near("Integrate[Abs[3^x-x-4],{x,0,3}]", "13.7963", "10^-3");
    check_near("Integrate[Abs[Exp[x]-5x+2],{x,0,3}]", "4.40551", "10^-4");
    check_near("Integrate[Abs[Exp[x]-x-2],{x,0,3}]", "10.1917", "10^-3");
    check_near("Integrate[Abs[Exp[x]-x-2],{x,-3,3}]", "11.9339", "10^-3");
    check_near("Integrate[Abs[Exp[2x]-x-3],{x,-2,2}]", "23.9615", "10^-3");
    check_near("Integrate[Abs[2^x-3x],{x,0,5}]", "14.8097", "10^-3");
    check_near("Integrate[Sign[Exp[x]-x-2],{x,0,3}]", "0.707614", "10^-4");
    check_near("Integrate[UnitStep[Exp[x]-x-2],{x,0,3}]", "1.85381", "10^-4");
    check_near("Integrate[Boole[Exp[x]-x-2>0],{x,0,3}]", "1.85381", "10^-4");
    check_near("Integrate[HeavisideTheta[Exp[x]-x-2],{x,0,3}]", "1.85381", "10^-4");
    check_near("Integrate[Piecewise[{{1,Exp[x]-x-2>0}},0],{x,0,3}]", "1.85381", "10^-4");
    check_near("Integrate[Max[x,Exp[x]-2],{x,0,3}]", "13.8886", "10^-3");
    check_near("Integrate[Min[x,Exp[x]-2],{x,0,3}]", "3.69693", "10^-4");
    /* closed-form roots keep working; an unsolvable root never gives a wrong value */
    check_near("Integrate[Abs[x Exp[x]-1],{x,0,2}]", "7.04979", "10^-4");
    check_eq("Integrate[Max[x,2],{x,0,3}]", "13/2");
    check_near("Integrate[Abs[Exp[x]-x^3-2],{x,0,3}]", "7.16446", "10^-3");
}

/* A regular exponential moment must also be defined at its lower bound. */
static void test_zero_endpoint(void) {
    check_eq("Check[Integrate[x^2 Exp[-a x-b x],{x,0,t}]/.t->0,$Failed]", "0");
    check_eq("cdf = Integrate[(24/125) Exp[-0.3 x y-0.8 x] x^2/"
             "Integrate[(24/125) Exp[-0.3 x y-0.8 x] x^2,{x,0,Infinity},"
             "GenerateConditions->False],{x,0,t}]; FreeQ[cdf,Integrate]", "True");
    check_near("Check[cdf/.{t->0,y->5},$Failed]", "0", "10^-12");
    check_near("cdf/.{t->1,y->5}", "1-Exp[-23/10] (1+23/10+(23/10)^2/2)", "10^-12");
    check_eq("Clear[cdf]", "Null");
}

int main(void) {
    symtab_init();
    core_init();
    test_mute_messages();
    TEST(test_zero_endpoint);
    TEST(test_decimal_infinite);
    TEST(test_decimal_step_chop);
    TEST(test_decimal_residue);
    TEST(test_piecewise_roots);
    printf("All integrate decimal/piecewise tests passed!\n");
    return 0;
}
