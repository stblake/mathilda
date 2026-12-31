/*
 * test_dsolve.c — correctness tests for symbolic DSolve (Phase 1, milestone M0).
 *
 * Covers the shared substrate (parse / verify / fit / assemble, both output
 * forms) and the first-order methods DSolve`Quadrature, DSolve`LinearFirstOrder
 * and DSolve`Separable, plus initial-value fitting.  Solutions are checked by
 * back-substitution (PossibleZeroQ of the residual / of the difference from the
 * known closed form) so printer-ordering does not make the tests brittle.
 */
#include "test_utils.h"
#include "eval.h"
#include "parse.h"
#include "expr.h"
#include "symtab.h"
#include "core.h"
#include "print.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* Evaluate `input` and assert it reduces to the symbol True. */
static void check_true(const char* input) {
    Expr* e = parse_expression(input);
    ASSERT_MSG(e != NULL, "Failed to parse: %s", input);
    Expr* v = evaluate(e);
    char* got = expr_to_string_fullform(v);
    ASSERT_MSG(strcmp(got, "True") == 0,
               "Expected True for %s\n    got: %s", input, got);
    free(got);
    expr_free(v);
    expr_free(e);
}

/* Evaluate `input` and assert its FullForm equals `expected`. */
static void check_form(const char* input, const char* expected) {
    Expr* e = parse_expression(input);
    ASSERT_MSG(e != NULL, "Failed to parse: %s", input);
    Expr* v = evaluate(e);
    char* got = expr_to_string_fullform(v);
    bool same = strcmp(got, expected) == 0;
    if (!same) {
        /* `expected` is written in input syntax: compare the evaluated
         * expressions, not two spellings of them.  A Function body is held, so
         * both sides have their bodies evaluated (canonical order) first. */
        Expr* pe0 = parse_expression(expected);
        if (pe0) {
            Expr* ve0 = evaluate(pe0);
            char* want = expr_to_string_fullform(ve0);
            same = strcmp(got, want) == 0;
            free(want);
            expr_free(ve0);
            expr_free(pe0);
        }
    }
    if (!same) {
        /* Apply builds the Function at evaluation time: a Function written in
         * the rule's right-hand side would be alpha-renamed by the rule. */
        const char* norm = ") /. Function[cfv_, cfb_] :> Apply[Function, {cfv, cfb}]";
        char* sides[2] = { NULL, NULL };
        const char* src[2] = { input, expected };
        for (int k = 0; k < 2; k++) {
            size_t len = strlen(src[k]) + strlen(norm) + 2;
            char* buf = malloc(len);
            snprintf(buf, len, "(%s%s", src[k], norm);
            Expr* pe = parse_expression(buf);
            free(buf);
            if (!pe) continue;
            Expr* ve = evaluate(pe);
            sides[k] = expr_to_string_fullform(ve);
            expr_free(ve);
            expr_free(pe);
        }
        same = sides[0] && sides[1] && strcmp(sides[0], sides[1]) == 0;
        free(sides[0]); free(sides[1]);
    }
    ASSERT_MSG(same,
               "Mismatch for %s\n    expected: %s\n    got:      %s", input, expected, got);
    free(got);
    expr_free(v);
    expr_free(e);
}

/* ---- general solutions satisfy the ODE (residual back-substitutes to 0) ---- */
static void t_linear_first_order_general(void) {
    check_true("PossibleZeroQ[(y'[x] + y[x] - a Sin[x]) /. "
               "DSolve[y'[x] + y[x] == a Sin[x], y, x][[1]]]");
}
static void t_linear_homogeneous_general(void) {
    check_true("PossibleZeroQ[(y'[x] - 3 y[x]) /. "
               "DSolve[y'[x] == 3 y[x], y, x][[1]]]");
}
static void t_separable_general(void) {
    check_true("PossibleZeroQ[(y'[x] + 3 y[x]^2) /. "
               "DSolve[y'[x] == -3 y[x]^2, y, x][[1]]]");
}
static void t_quadrature_second_order_general(void) {
    check_true("PossibleZeroQ[(y''[x] - 7) /. DSolve[y''[x] == 7, y, x][[1]]]");
}
static void t_quadrature_first_order_general(void) {
    check_true("PossibleZeroQ[(y'[x] - Cos[x]) /. DSolve[y'[x] == Cos[x], y, x][[1]]]");
}

/* ---- initial-value problems fit the constants ---- */
static void t_ivp_linear_homogeneous(void) {
    check_true("PossibleZeroQ[(y[x] /. DSolve[{y'[x] == 3 y[x], y[0] == 5}, y[x], x][[1]]) "
               "- 5 E^(3 x)]");
}
static void t_ivp_separable(void) {
    check_true("PossibleZeroQ[(y[x] /. DSolve[{y'[x] == -3 y[x]^2, y[1] == 2}, y[x], x][[1]]) "
               "- 2/(6 x - 5)]");
}
static void t_ivp_linear_sin(void) {
    /* y'+y==a Sin[x], y[0]==0 : solution is 0 at x=0 */
    check_true("PossibleZeroQ[(y[0] /. DSolve[{y'[x] + y[x] == a Sin[x], y[0] == 0}, y, x][[1]])]");
}

/* ---- output forms ---- */
static void t_pure_function_form(void) {
    check_true("MatchQ[DSolve[y'[x] == 3 y[x], y, x][[1, 1]], y -> _Function]");
}
static void t_applied_form(void) {
    check_true("MatchQ[DSolve[y'[x] == 3 y[x], y[x], x][[1, 1]], (y[x] -> _)]");
}

/* ---- named methods (DSolve`Method) match the cascade ---- */
static void t_method_quadrature(void) {
    check_true("PossibleZeroQ[(y'[x] - Cos[x]) /. DSolve`Quadrature[y'[x] == Cos[x], y, x][[1]]]");
}
static void t_method_linear(void) {
    check_true("PossibleZeroQ[(y'[x] + y[x] - x) /. "
               "DSolve`LinearFirstOrder[y'[x] + y[x] == x, y, x][[1]]]");
}
static void t_method_separable(void) {
    check_true("PossibleZeroQ[(y'[x] + 3 y[x]^2) /. "
               "DSolve`Separable[y'[x] == -3 y[x]^2, y, x][[1]]]");
}

/* ---- GeneratedParameters option renames the constant ---- */
static void t_generated_parameters(void) {
    check_true("FreeQ[DSolve[y'[x] == 3 y[x], y, x, GeneratedParameters -> k], C]");
}

/* ---- M1: Bernoulli / Homogeneous / Exact / Clairaut ---- */
static void t_bernoulli(void) {
    check_true("PossibleZeroQ[(y'[x] - y[x]^2 + y[x]) /. "
               "DSolve[y'[x] == y[x]^2 - y[x], y, x][[1]]]");
}
static void t_bernoulli_negative_n(void) {
    /* n = -1; also confirms robust exponent detection over a rational RHS */
    check_true("PossibleZeroQ[(y'[x] - (x^2 + y[x]^2)/(x y[x])) /. "
               "DSolve[y'[x] == (x^2 + y[x]^2)/(x y[x]), y, x][[1]]]");
}
/* M64: Bernoulli with an IRRATIONAL / transcendental constant exponent n.
 * Held out from the §2.2.37 corpus (3666 uses n = Pi, 3668 n = Sqrt[3]).
 * The substitution v = y^(1-n) is valid for any constant n != 1; the exponent
 * detector must not require a rational n.  Clean main DECLINES all three (it
 * read n off the whole-Q ratio, which Cancel cannot reduce for a Y^Pi kernel).
 * Each is chosen so the linearised reduction is elementary and fast: pinned
 * (isolates DSolve`Bernoulli) with constant then x-coefficient B, and the
 * automatic cascade on the non-autonomous form (which routes to Bernoulli,
 * not Separable). */
static void t_m64_bernoulli_irrational_exponent(void) {
    check_true("PossibleZeroQ[(y'[x] - y[x] - y[x]^Pi) /. "
               "DSolve`Bernoulli[y'[x] == y[x] + y[x]^Pi, y, x][[1]]]");
    check_true("PossibleZeroQ[(y'[x] - 2 y[x] - x y[x]^Pi) /. "
               "DSolve`Bernoulli[y'[x] == 2 y[x] + x y[x]^Pi, y, x][[1]]]");
    check_true("PossibleZeroQ[(y'[x] - 2 y[x] - x y[x]^Pi) /. "
               "DSolve[y'[x] == 2 y[x] + x y[x]^Pi, y, x][[1]]]");
}
static void t_homogeneous(void) {
    check_true("PossibleZeroQ[(y'[x] - (x - y[x])/(x + y[x])) /. "
               "DSolve[y'[x] == (x - y[x])/(x + y[x]), y, x][[1]]]");
}
static void t_exact(void) {
    check_true("PossibleZeroQ[(2 x y[x] + 1 + x^2 y'[x]) /. "
               "DSolve[2 x y[x] + 1 + x^2 y'[x] == 0, y, x][[1]]]");
}
static void t_exact_value(void) {
    check_true("PossibleZeroQ[(y[x] /. DSolve[2 x y[x] + 1 + x^2 y'[x] == 0, y[x], x][[1]]) "
               "- (C[1] - x)/x^2]");
}
static void t_clairaut_general(void) {
    check_true("PossibleZeroQ[(y[x] - x y'[x] - y'[x]^2) /. "
               "DSolve[y[x] == x y'[x] + y'[x]^2, y, x][[1]]]");
}
static void t_clairaut_singular(void) {
    /* with the option there are two branches; the singular one is -x^2/4 */
    check_form("Length[DSolve[y[x] == x y'[x] + y'[x]^2, y[x], x, "
               "IncludeSingularSolutions -> True]]", "2");
    check_true("PossibleZeroQ[(y[x] - x y'[x] - y'[x]^2) /. "
               "DSolve[y[x] == x y'[x] + y'[x]^2, y, x, IncludeSingularSolutions -> True][[2]]]");
}
static void t_method_bernoulli(void) {
    check_true("PossibleZeroQ[(y'[x] - y[x]^2 + y[x]) /. "
               "DSolve`Bernoulli[y'[x] == y[x]^2 - y[x], y, x][[1]]]");
}
static void t_method_exact(void) {
    check_true("PossibleZeroQ[(2 x y[x] + 1 + x^2 y'[x]) /. "
               "DSolve`Exact[2 x y[x] + 1 + x^2 y'[x] == 0, y, x][[1]]]");
}

/* ---- M2: linear constant-coefficient (homogeneous, inhomogeneous, BVP) ---- */
static void t_cc_inhomogeneous(void) {
    check_true("PossibleZeroQ[(y''[x] + 4 y[x] - 7) /. DSolve[y''[x] + 4 y[x] == 7, y, x][[1]]]");
}
static void t_cc_real_roots(void) {
    check_true("PossibleZeroQ[(y''[x] - 4 y[x]) /. DSolve[y''[x] - 4 y[x] == 0, y, x][[1]]]");
}
static void t_cc_complex_roots(void) {
    check_true("PossibleZeroQ[(y''[x] + 4 y'[x] + 5 y[x]) /. "
               "DSolve[y''[x] + 4 y'[x] + 5 y[x] == 0, y, x][[1]]]");
}
static void t_cc_third_order(void) {
    check_true("PossibleZeroQ[(y'''[x] + 4 y'[x] - 5 y[x]) /. "
               "DSolve[y'''[x] + 4 y'[x] == 5 y[x], y, x][[1]]]");
}
static void t_cc_repeated_root(void) {
    check_true("PossibleZeroQ[(y''[x] - 2 y'[x] + y[x]) /. "
               "DSolve[y''[x] - 2 y'[x] + y[x] == 0, y, x][[1]]]");
    /* a repeated root must give a second independent solution (x E^x) */
    check_true("Not[FreeQ[DSolve[y''[x] - 2 y'[x] + y[x] == 0, y, x][[1]], C[2]]]");
}
static void t_cc_ivp(void) {
    check_true("PossibleZeroQ[(y[x] /. DSolve[{y''[x] + 4 y[x] == 7, y[0] == 1, y'[0] == 2}, y[x], x][[1]]) "
               "- 1/4 (7 - 3 Cos[2 x] + 4 Sin[2 x])]");
}
static void t_cc_bvp(void) {
    check_true("PossibleZeroQ[(y[x] /. DSolve[{y''[x] + y[x] == 0, y[0] == 0, y[Pi/2] == 1}, y[x], x][[1]]) "
               "- Sin[x]]");
}

/* ---- M11: formal Linear BVP soundness (inconsistent -> {}, not general) ---- */
static void t_bvp_overdetermined(void) {
    /* y[0]==1 forces C1==1; y[Pi]==1 forces -C1==1: inconsistent -> {} (no solution),
     * NOT the silent unfitted general solution it used to return. */
    check_form("DSolve[{y''[x] + y[x] == 0, y[0] == 1, y[Pi] == 1}, y, x]", "List[]");
    check_form("Length[DSolve[{y''[x] + y[x] == 0, y[0] == 1, y[Pi] == 1}, y, x]]", "0");
    /* and the unfitted constants must be gone (would be present in the old behavior) */
    check_true("FreeQ[DSolve[{y''[x] + y[x] == 0, y[0] == 1, y[Pi] == 1}, y, x], C]");
}
static void t_bvp_underdetermined(void) {
    /* y[0]==0 and y[Pi]==0 both give C1==0; C2 stays free -> one branch with a free
     * amplitude constant (not {}, not a decline). */
    check_form("Head[DSolve[{y''[x] + y[x] == 0, y[0] == 0, y[Pi] == 0}, y, x]]", "List");
    check_form("Length[DSolve[{y''[x] + y[x] == 0, y[0] == 0, y[Pi] == 0}, y, x]]", "1");
    check_true("Not[FreeQ[DSolve[{y''[x] + y[x] == 0, y[0] == 0, y[Pi] == 0}, y, x], C[2]]]");
}
static void t_bvp_system_overdetermined(void) {
    /* coupled harmonic system with 3 conditions on a 2-constant general solution,
     * inconsistent (y[0]==1 & y[Pi]==1 clash) -> {}. */
    check_form("DSolve[{y'[x] == z[x], z'[x] == -y[x], y[0] == 1, y[Pi] == 1, z[0] == 0}, {y, z}, x]",
               "List[]");
}
static void t_bvp_undecided_keeps_general(void) {
    /* an IVP whose fit Solve can decide stays fitted; a *no-condition* solve stays
     * general (constants retained) -- guards against an over-eager {} on any solve
     * the fitter cannot decide.  IVP still fits, general solve keeps constants. */
    check_true("Not[FreeQ[DSolve[y''[x] + y[x] == 0, y, x], C[1]]]");
    check_true("PossibleZeroQ[(y[x] /. DSolve[{y'[x] + y[x] == 0, y[0] == 5}, y[x], x][[1]]) - 5 Exp[-x]]");
}
static void t_method_constcoeff(void) {
    check_true("PossibleZeroQ[(y''[x] - 4 y[x]) /. "
               "DSolve`LinearConstantCoefficients[y''[x] - 4 y[x] == 0, y, x][[1]]]");
}

/* ---- M3: Euler-Cauchy (equidimensional) ---- */
static void t_euler_complex(void) {
    check_true("PossibleZeroQ[(x^2 y''[x] + 4 x y'[x] + 7 y[x]) /. "
               "DSolve[x^2 y''[x] + 4 x y'[x] + 7 y[x] == 0, y, x][[1]]]");
}
static void t_euler_real(void) {
    check_true("PossibleZeroQ[(x^2 y''[x] - 2 y[x]) /. "
               "DSolve[x^2 y''[x] - 2 y[x] == 0, y, x][[1]]]");
}
static void t_euler_repeated(void) {
    check_true("PossibleZeroQ[(x^2 y''[x] - x y'[x] + y[x]) /. "
               "DSolve[x^2 y''[x] - x y'[x] + y[x] == 0, y, x][[1]]]");
    /* repeated root gives a Log[x] term (second constant present) */
    check_true("Not[FreeQ[DSolve[x^2 y''[x] - x y'[x] + y[x] == 0, y, x][[1]], C[2]]]");
}
static void t_euler_inhomogeneous(void) {
    check_true("PossibleZeroQ[(x^2 y''[x] - 2 y[x] - x^2) /. "
               "DSolve[x^2 y''[x] - 2 y[x] == x^2, y, x][[1]]]");
}
/* Complex-root inhomogeneous Euler: the x = e^t reduction to constant
 * coefficients solves it; the older x-domain variation of parameters hung on
 * the trig-of-Log products (regression for the reported x^2 y'' + y == x^2). */
static void t_euler_inhomogeneous_complex(void) {
    check_true("PossibleZeroQ[(x^2 y''[x] + y[x] - x^2) /. "
               "DSolve[x^2 y''[x] + y[x] == x^2, y, x][[1]]]");
    /* both fundamental (complex-root) modes are present */
    check_true("Not[FreeQ[DSolve[x^2 y''[x] + y[x] == x^2, y, x][[1]], C[2]]]");
    /* non-power forcing g(x) = Log[x] flows through the transformed solve */
    check_true("PossibleZeroQ[(x^2 y''[x] + 4 x y'[x] + 2 y[x] - Log[x]) /. "
               "DSolve[x^2 y''[x] + 4 x y'[x] + 2 y[x] == Log[x], y, x][[1]]]");
    /* an IVP fits both constants through the transformed general solution */
    check_true("PossibleZeroQ[(x^2 y''[x] + y[x] - x^2) /. "
               "DSolve[{x^2 y''[x] + y[x] == x^2, y[1] == 0, y'[1] == 0}, "
               "y, x][[1]]]");
}
/* Reported Euler-Cauchy corpus: forcing of every kind (power, resonant power,
 * double-resonant, 1/x, Log, x^2 e^x -> ExpIntegralEi, Sin[Log], x Log, third
 * order) and a shifted centre.  All checked by residual, since constant
 * absorption / phase combination make the surface form differ from Mathematica
 * while the solution is equivalent. */
static void t_euler_regression_corpus(void) {
    /* In[2]: resonant power r=2 (Log[x] term) */
    check_true("PossibleZeroQ[(x^2 y''[x] - 2 y[x] - x^2) /. "
               "DSolve[x^2 y''[x] - 2 y[x] == x^2, y, x][[1]]]");
    /* In[3]: non-resonant power forcing */
    check_true("PossibleZeroQ[(x^2 y''[x] - 2 x y'[x] + 2 y[x] - x^3) /. "
               "DSolve[x^2 y''[x] - 2 x y'[x] + 2 y[x] == x^3, y, x][[1]]]");
    /* In[4]: double resonance (repeated root r=2, forcing x^2) -> Log[x]^2 */
    check_true("PossibleZeroQ[(x^2 y''[x] - 3 x y'[x] + 4 y[x] - x^2) /. "
               "DSolve[x^2 y''[x] - 3 x y'[x] + 4 y[x] == x^2, y, x][[1]]]");
    check_true("Not[FreeQ[DSolve[x^2 y''[x] - 3 x y'[x] + 4 y[x] == x^2, y[x], x][[1]], "
               "Log[x]^2]]");
    /* In[5]: complex roots +-i, forcing 1/x */
    check_true("PossibleZeroQ[(x^2 y''[x] + x y'[x] + y[x] - 1/x) /. "
               "DSolve[x^2 y''[x] + x y'[x] + y[x] == 1/x, y, x][[1]]]");
    /* In[6]: complex roots, Log[x] forcing */
    check_true("PossibleZeroQ[(x^2 y''[x] + y[x] - Log[x]) /. "
               "DSolve[x^2 y''[x] + y[x] == Log[x], y, x][[1]]]");
    /* In[7]: real roots, x^2 e^x forcing -> ExpIntegralEi (x-domain VoP) */
    check_true("PossibleZeroQ[(x^2 y''[x] - 2 x y'[x] + 2 y[x] - x^2 Exp[x]) /. "
               "DSolve[x^2 y''[x] - 2 x y'[x] + 2 y[x] == x^2 Exp[x], y, x][[1]]]");
    check_true("Not[FreeQ[DSolve[x^2 y''[x] - 2 x y'[x] + 2 y[x] == x^2 Exp[x], y[x], x][[1]], "
               "ExpIntegralEi]]");
    /* In[8]: shifted Euler, centre -1 */
    check_true("PossibleZeroQ[((x+1)^2 y''[x] - 3 (x+1) y'[x] + 3 y[x] - x^2) /. "
               "DSolve[(x+1)^2 y''[x] - 3 (x+1) y'[x] + 3 y[x] == x^2, y, x][[1]]]");
    check_true("Not[FreeQ[DSolve[(x+1)^2 y''[x] - 3 (x+1) y'[x] + 3 y[x] == x^2, y[x], x][[1]], "
               "Log[1 + x]]]");
    /* In[9]: real roots, Sin[Log[x]] forcing */
    check_true("PossibleZeroQ[(x^2 y''[x] + 2 x y'[x] - 2 y[x] - Sin[Log[x]]) /. "
               "DSolve[x^2 y''[x] + 2 x y'[x] - 2 y[x] == Sin[Log[x]], y, x][[1]]]");
    /* In[10]: real roots, resonant x Log[x] forcing */
    check_true("PossibleZeroQ[(x^2 y''[x] + x y'[x] - y[x] - x Log[x]) /. "
               "DSolve[x^2 y''[x] + x y'[x] - y[x] == x Log[x], y, x][[1]]]");
    /* In[11]: third-order Euler, x^4 forcing (three constants) */
    check_true("PossibleZeroQ[(x^3 y'''[x] - 3 x^2 y''[x] + 6 x y'[x] - 6 y[x] - x^4) /. "
               "DSolve[x^3 y'''[x] - 3 x^2 y''[x] + 6 x y'[x] - 6 y[x] == x^4, y, x][[1]]]");
    check_true("Not[FreeQ[DSolve[x^3 y'''[x] - 3 x^2 y''[x] + 6 x y'[x] - 6 y[x] == x^4, y[x], x][[1]], "
               "C[3]]]");
}
static void t_method_euler(void) {
    check_true("PossibleZeroQ[(x^2 y''[x] - 2 y[x]) /. "
               "DSolve`EulerCauchy[x^2 y''[x] - 2 y[x] == 0, y, x][[1]]]");
}

/* ---- ExactODE: higher-order exact linear equations (total derivative) ---- */
static void t_method_exactode(void) {
    check_form("Head[DSolve`ExactODE[x y''[x] + y'[x] == 0, y, x]]", "List");
    check_true("PossibleZeroQ[(x y''[x] + y'[x]) /. "
               "DSolve`ExactODE[x y''[x] + y'[x] == 0, y, x][[1]]]");
}
static void t_exactode_more(void) {
    /* another exact 2nd-order homogeneous form */
    check_true("PossibleZeroQ[(x y''[x] + 3 y'[x]) /. "
               "DSolve[x y''[x] + 3 y'[x] == 0, y, x][[1]]]");
    /* inhomogeneous: the forcing is integrated into the first integral */
    check_true("PossibleZeroQ[(x y''[x] + y'[x] - x) /. "
               "DSolve[x y''[x] + y'[x] == x, y, x][[1]]]");
    /* 3rd-order doubly-exact: the recursion reduces order twice (three constants) */
    check_true("PossibleZeroQ[(x y'''[x] + y''[x]) /. "
               "DSolve[x y'''[x] + y''[x] == 0, y, x][[1]]]");
    check_true("Not[FreeQ[DSolve[x y'''[x] + y''[x] == 0, y, x][[1]], C[3]]]");
}
static void t_exactode_declines(void) {
    /* non-exact (Airy): the pinned method stays symbolic */
    check_form("Head[DSolve`ExactODE[y''[x] - x y[x] == 0, y[x], x]]", "DSolve`ExactODE");
    /* first-order is DSolve`Exact — out of scope (the order >= 2 guard) */
    check_form("Head[DSolve`ExactODE[y'[x] + y[x] == 0, y[x], x]]", "DSolve`ExactODE");
}
static void t_exactode_auto(void) {
    /* automatic cascade solves it (via ExactODE, after Euler declines) */
    check_form("Head[DSolve[x y''[x] + y'[x] == 0, y, x]]", "List");
    check_true("PossibleZeroQ[(x y''[x] + y'[x]) /. "
               "DSolve[x y''[x] + y'[x] == 0, y, x][[1]]]");
}

/* ---- M3: special-function recognizers (Airy / Bessel) ---- */
static void t_airy(void) {
    check_true("PossibleZeroQ[(y''[x] - x y[x]) /. DSolve[y''[x] - x y[x] == 0, y, x][[1]]]");
    check_true("Not[FreeQ[DSolve[y''[x] - x y[x] == 0, y[x], x], AiryAi[x]]]");
}
static void t_bessel(void) {
    /* v^2 = 4 -> v = 2; the residual reduces via Bessel recurrences that zero_test
     * cannot decide, so check the recognizer emitted the right heads structurally */
    check_true("Not[FreeQ[DSolve[x^2 y''[x] + x y'[x] + (x^2 - 4) y[x] == 0, y[x], x], BesselJ[2, x]]]");
    check_true("Not[FreeQ[DSolve[x^2 y''[x] + x y'[x] + (x^2 - 4) y[x] == 0, y[x], x], BesselY[2, x]]]");
}
static void t_bessel_modified(void) {
    check_true("Not[FreeQ[DSolve[x^2 y''[x] + x y'[x] - (x^2 + 1) y[x] == 0, y[x], x], BesselI[1, x]]]");
    check_true("Not[FreeQ[DSolve[x^2 y''[x] + x y'[x] - (x^2 + 1) y[x] == 0, y[x], x], BesselK[1, x]]]");
}
static void t_method_specialform(void) {
    check_true("PossibleZeroQ[(y''[x] - x y[x]) /. "
               "DSolve`SpecialFunctionForm[y''[x] - x y[x] == 0, y, x][[1]]]");
}
/* Bessel-reducible pure-power potential y'' + A x^m y == 0 -> Sqrt[x] Z(...).
 * y'' - x^4 y == 0 maps to the modified Bessel of order 1/6, argument x^3/3.
 * Verified numerically (the BesselI/BesselK residual is a recurrence identity that
 * zero_test cannot symbolically decide, so we check the emitted heads + a point). */
static void t_bessel_reducible(void) {
    check_form("Head[DSolve[y''[x] - x^4 y[x] == 0, y[x], x]]", "List");
    check_true("Not[FreeQ[DSolve[y''[x] - x^4 y[x] == 0, y[x], x], BesselI[1/6, 1/3 x^3]]]");
    check_true("Not[FreeQ[DSolve[y''[x] - x^4 y[x] == 0, y[x], x], BesselK[1/6, 1/3 x^3]]]");
    /* the oscillatory sign branch (A > 0) uses J/Y */
    check_true("Not[FreeQ[DSolve[y''[x] + x^6 y[x] == 0, y[x], x], BesselJ[1/8, 1/4 x^4]]]");
    check_true("Abs[N[(D[Sqrt[x] BesselI[1/6, x^3/3], {x,2}] - x^4 Sqrt[x] BesselI[1/6, x^3/3]) "
               "/. x -> 13/10]] < 1/1000000");
}
/* Hang guard: a high-degree rational potential must not drive Kovacic into an
 * unbounded Factor/Solve/Integrate; it declines fast (no closed form: the call
 * returns unevaluated -- the series fallback is opt-in).  If the degree gate
 * regresses this loops forever, so reaching the assertion at all is the real test. */
static void t_kovacic_highdegree_no_hang(void) {
    check_form("Head[DSolve[y''[x] + ((x^10 - 1)/(x^12 + 1)) y[x] == 0, y[x], x]]", "DSolve");
}

/* ---- hypergeometric recognizers: Kummer (1F1) / Gauss (2F1) ---- */
static void t_hypergeometric_kummer(void) {
    /* x y'' + (3/2 - x) y' - 2 y == 0 -> Hypergeometric1F1[2, 3/2, x] basis */
    check_true("PossibleZeroQ[(x y''[x] + (3/2 - x) y'[x] - 2 y[x]) /. "
               "DSolve[x y''[x] + (3/2 - x) y'[x] - 2 y[x] == 0, y, x][[1]]]");
    check_true("Not[FreeQ[DSolve[x y''[x] + (3/2 - x) y'[x] - 2 y[x] == 0, y[x], x], "
               "(HypergeometricPFQ | Hypergeometric0F1 | Hypergeometric1F1 | Hypergeometric2F1)]]");
}
/* Kummer behind an exponential: P = p0 + p1/x, Q = q0 + q1/x with q0 != 0 is
 * E^(lambda x) times a Kummer basis (lambda^2 + p0 lambda + q0 == 0).
 * x y'' - (x - 1) y' - x y == 0 (corpus 2.2.40-4000) has irrational lambda and
 * b == 1 (U partner); x y'' + (2 - 3x) y' + 2 x y == 0 is the degenerate
 * (ExpIntegralEi) partner behind E^x.  The residual is checked numerically at
 * three points (the 1F1/U residual is a contiguous relation). */
static void t_hypergeometric_kummer_shifted(void) {
    static const char* const lhs[] = {
        "x y''[x] - (x - 1) y'[x] - x y[x]",
        "x y''[x] + (2 - 3 x) y'[x] + 2 x y[x]",
    };
    char buf[1024];
    for (size_t i = 0; i < sizeof(lhs) / sizeof(lhs[0]); i++) {
        snprintf(buf, sizeof buf,
            "Module[{g}, g = y[x] /. DSolve[%s == 0, y[x], x][[1]]; "
            "Max[Abs[Table[N[((%s) /. y -> Function[x, Evaluate[g]]) "
            "/. {C[1] -> 1/3, C[2] -> 2/7, x -> x0}, 20], {x0, {1/2, 3, 7/3}}]]] < 10^-15]",
            lhs[i], lhs[i]);
        check_true(buf);
    }
    check_true("!FreeQ[DSolve[x y''[x] - (x - 1) y'[x] - x y[x] == 0, y[x], x], "
               "HypergeometricU[1/10 (5 - Sqrt[5]), 1, Sqrt[5] x]]");
}
/* Degenerate Kummer: when the 1F1 solution is a polynomial (b >= 1, a == -n, or
 * b <= 0, a - b + 1 == -n), HypergeometricU[a, b, z] is a constant multiple of it,
 * so the {1F1, U} basis is linearly DEPENDENT.  The recogniser must emit the
 * logarithmic ExpIntegralEi partner instead.  Each case checks: the residual is
 * zero, the Wronskian is the nonzero Abel value, and no U survives.  (Verified
 * symbolically via D -- never through N[HypergeometricU[-n, ...]].) */
static void t_hypergeometric_kummer_degenerate(void) {
    static const char* const cases[][2] = {
        /* {ODE lhs, expected Wronskian of {C[1], C[2]} parts} */
        { "x y''[x] + (1 - x) y'[x] + 2 y[x]",  "E^x/x" },          /* Laguerre L_2, b = 1 */
        { "x y''[x] + (1 - x) y'[x]",           "E^x/x" },          /* a = 0: {1, Ei}     */
        { "x y''[x] + (3 - x) y'[x] + 2 y[x]",  "E^x/(3 x^3)" },    /* b = 3, a = -2      */
        { "x y''[x] + (2 - 2 x) y'[x] + 4 y[x]", "E^(2 x)/(6 x^2)" }, /* scaled z = 2x     */
        { "x y''[x] + (1 + x) y'[x] - 2 y[x]",  "E^(-x)/x" },       /* s = -1             */
        { "x y''[x] + (-1 - x) y'[x] + 3 y[x]", "2/3 x E^x" },      /* b = -1, a' = -1    */
        { "x y''[x] - x y'[x] + 2 y[x]",        "1/2 E^x" },        /* b = 0,  a' = -1    */
    };
    char buf[1024];
    for (size_t i = 0; i < sizeof(cases) / sizeof(cases[0]); i++) {
        snprintf(buf, sizeof buf,
            "Module[{g, y1, y2}, g = y[x] /. DSolve[%s == 0, y[x], x][[1]]; "
            "y1 = g /. {C[1] -> 1, C[2] -> 0}; y2 = g /. {C[1] -> 0, C[2] -> 1}; "
            "FreeQ[g, HypergeometricU] && !FreeQ[g, ExpIntegralEi] && "
            "PossibleZeroQ[Together[(%s) /. y -> Function[x, Evaluate[g]]]] && "
            /* the Wronskian up to sign: which basis member C[1] multiplies is a
             * labelling (ReductionOfOrder gives C[2] + C[1] Ei for the a = 0 case) */
            "(PossibleZeroQ[Together[y1 D[y2, x] - D[y1, x] y2 - (%s)]] || "
            " PossibleZeroQ[Together[y1 D[y2, x] - D[y1, x] y2 + (%s)]])]",
            cases[i][0], cases[i][0], cases[i][1], cases[i][1]);
        check_true(buf);
    }
    /* the repro, verbatim */
    check_true("DSolve[x y''[x] + (1 - x) y'[x] + 2 y[x] == 0, y[x], x] === "
               "{{y[x] -> C[1] (1 - 2 x + 1/2 x^2) + C[2] (E^x (3/2 - 1/2 x) + "
               "ExpIntegralEi[x] (1 - 2 x + 1/2 x^2))}}");
    /* symbolic a stays on the generic {1F1, U} basis (no degeneracy decidable) */
    check_true("!FreeQ[DSolve[x y''[x] + (1 - x) y'[x] + k y[x] == 0, y[x], x], HypergeometricU]");
    /* a non-degenerate integer b (a = 1 > 0) keeps U independent: unchanged */
    check_true("FreeQ[DSolve[x y''[x] + (2 - x) y'[x] - y[x] == 0, y[x], x], ExpIntegralEi]");
}
static void t_hypergeometric_gauss(void) {
    /* x(1-x) y'' + (1/2 - 6 x) y' - 6 y == 0 -> Hypergeometric2F1[2, 3, 1/2, x] basis */
    check_true("PossibleZeroQ[(x (1 - x) y''[x] + (1/2 - 6 x) y'[x] - 6 y[x]) /. "
               "DSolve[x (1 - x) y''[x] + (1/2 - 6 x) y'[x] - 6 y[x] == 0, y, x][[1]]]");
    check_true("Not[FreeQ[DSolve[x (1 - x) y''[x] + (1/2 - 6 x) y'[x] - 6 y[x] == 0, y[x], x], "
               "(HypergeometricPFQ | Hypergeometric0F1 | Hypergeometric1F1 | Hypergeometric2F1)]]");
}
static void t_method_hypergeometric_kummer(void) {
    check_true("PossibleZeroQ[(x y''[x] + (3/2 - x) y'[x] - 2 y[x]) /. "
               "DSolve`SpecialFunctionForm[x y''[x] + (3/2 - x) y'[x] - 2 y[x] == 0, y, x][[1]]]");
}
static void t_hypergeometric_symbolic_a(void) {
    /* symbolic a is permitted because the exponent parameter b = 3/2 is numeric */
    check_true("Not[FreeQ[DSolve[x y''[x] + (3/2 - x) y'[x] - a y[x] == 0, y[x], x], "
               "(HypergeometricPFQ | Hypergeometric0F1 | Hypergeometric1F1 | Hypergeometric2F1)]]");
}
static void t_hypergeometric_gauss_symbolic_ab(void) {
    /* symbolic a, b permitted; exponent parameter c = 1/2 is numeric */
    check_true("Not[FreeQ[DSolve[x (1 - x) y''[x] + (1/2 - (a + b + 1) x) y'[x] - a b y[x] == 0, "
               "y[x], x], (HypergeometricPFQ | Hypergeometric0F1 | Hypergeometric1F1 | Hypergeometric2F1)]]");
}
static void t_hypergeometric_integer_declines(void) {
    /* integer exponent b = 2: no singular pFq lower-parameter branch
     * (1F1[a - 1, 0, x]) is emitted; Tricomi's U is the second solution */
    check_true("Module[{r = DSolve`SpecialFunctionForm[x y''[x] + (2 - x) y'[x] - 3 y[x] == 0, y, x]}, "
               "!FreeQ[r, HypergeometricU[3, 2, x]] && FreeQ[r, HypergeometricPFQ[_, {0}, _] | Hypergeometric1F1[_, 0, _]]]");
}

/* ---- M17: affine -> Gauss 2F1 for non-canonical regular singular points, and
 *      the Liouville normal-form pre-pass for Bessel/Airy with a y' term. ---- */

/* A Gauss-class equation whose two finite RSPs are {0, 2} (not the canonical
 * {0,1}): mapped affinely and solved as Hypergeometric2F1.  Numeric residual
 * check at an interior point (the 2F1 residual is a contiguous-relation identity
 * zero_test cannot discharge). */
static void t_m17_affine_gauss(void) {
    check_form("Head[DSolve`SpecialFunctionForm[x (x - 2) y''[x] + (2 x - 3) y'[x] + y[x] == 0, y[x], x]]", "List");
    check_true("Not[FreeQ[DSolve`SpecialFunctionForm[x (x - 2) y''[x] + (2 x - 3) y'[x] + y[x] == 0, y[x], x], "
               "(HypergeometricPFQ | Hypergeometric0F1 | Hypergeometric1F1 | Hypergeometric2F1)]]");
    check_true("Abs[N[(x (x - 2) y''[x] + (2 x - 3) y'[x] + y[x]) /. "
               "DSolve[x (x - 2) y''[x] + (2 x - 3) y'[x] + y[x] == 0, y, x][[1]] "
               "/. {C[1] -> 13/10, C[2] -> 7/10, x -> 3/5}]] < 1/1000000");
}
/* Gegenbauer at symbolic degree n and symbolic lambda: the F-homotopy pulls the
 * nonzero local exponents at x = +-1 to reach 2F1.  Kovacic owns the integer-n
 * cases; symbolic n is exactly the genuinely-hypergeometric residue. */
static void t_m17_gegenbauer_symbolic(void) {
    check_true("Not[FreeQ[DSolve[(1 - x^2) y''[x] - (2 lam + 1) x y'[x] + n (n + 2 lam) y[x] == 0, y[x], x], "
               "(HypergeometricPFQ | Hypergeometric0F1 | Hypergeometric1F1 | Hypergeometric2F1)]]");
    /* numeric residual on the ORIGINAL equation, all parameters instantiated */
    check_true("Abs[N[((1 - x^2) y''[x] - (2 lam + 1) x y'[x] + n (n + 2 lam) y[x]) /. "
               "DSolve[(1 - x^2) y''[x] - (2 lam + 1) x y'[x] + n (n + 2 lam) y[x] == 0, y, x][[1]] "
               "/. {C[1] -> 6/5, C[2] -> 4/5, n -> 23/10, lam -> 7/10, x -> 3/10}]] < 1/100000");
}
/* Associated Legendre at symbolic degree n and order m: declined by the ordinary-
 * Legendre row (mu != 0) and picked up as verifiable 2F1 by the affine/F-homotopy
 * row.  Ordinary Legendre (mu == 0) must still emit LegendreP. */
static void t_m17_associated_legendre(void) {
    check_true("Not[FreeQ[DSolve[(1 - x^2) y''[x] - 2 x y'[x] + (n (n + 1) - m^2/(1 - x^2)) y[x] == 0, y[x], x], "
               "(HypergeometricPFQ | Hypergeometric0F1 | Hypergeometric1F1 | Hypergeometric2F1)]]");
    check_true("Not[FreeQ[DSolve[(1 - x^2) y''[x] - 2 x y'[x] + n (n + 1) y[x] == 0, y[x], x], LegendreP]]");
}
/* Liouville normal-form pre-pass: y'' + (2/x) y' + y == 0 has no y'-free form
 * directly, but its normal form is z'' + z == 0 -> spherical Bessel; the recovered
 * solution is Sin[x]/x, Cos[x]/x (verified numerically). */
static void t_m17_normalform_bessel(void) {
    check_form("Head[DSolve`SpecialFunctionForm[y''[x] + (2/x) y'[x] + y[x] == 0, y[x], x]]", "List");
    check_true("Abs[N[(y''[x] + (2/x) y'[x] + y[x]) /. "
               "DSolve`SpecialFunctionForm[y''[x] + (2/x) y'[x] + y[x] == 0, y, x][[1]] "
               "/. {C[1] -> 13/10, C[2] -> 7/10, x -> 6/5}]] < 1/1000000");
}
/* A non-hypergeometric rational equation (only one finite RSP -> Bessel/confluent,
 * deg L != 2): the affine row declines rather than inventing a spurious 2F1. */
static void t_m17_affine_declines_confluent(void) {
    check_true("FreeQ[DSolve`SpecialFunctionForm[x^2 y''[x] + x y'[x] + (x^2 - 4) y[x] == 0, y[x], x], "
               "(HypergeometricPFQ | Hypergeometric0F1 | Hypergeometric1F1 | Hypergeometric2F1)]");
}

/* ---- M19: confluent / Whittaker -> 1F1 recogniser (single finite double pole +
 * rank-1 irregular point at infinity, emitted as Exp z^mu Hypergeometric1F1). ---- */

/* corpus 2.1.2-102: x^2 y'' + (c x^2 + b x + a) y == 0 (P == 0), symbolic a,b,c ->
 * verifiable 1F1; numeric residual with the parameters instantiated. */
static void t_m19_whittaker_confluent(void) {
    check_form("Head[DSolve`SpecialFunctionForm[x^2 y''[x] + (c x^2 + b x + a) y[x] == 0, y[x], x]]", "List");
    check_true("Not[FreeQ[DSolve[x^2 y''[x] + (c x^2 + b x + a) y[x] == 0, y[x], x], (HypergeometricPFQ | Hypergeometric0F1 | Hypergeometric1F1 | Hypergeometric2F1)]]");
    check_true("Abs[N[(x^2 y''[x] + (c x^2 + b x + a) y[x]) /. "
               "DSolve[x^2 y''[x] + (c x^2 + b x + a) y[x] == 0, y, x][[1]] "
               "/. {C[1] -> 6/5, C[2] -> 4/5, a -> 2/5, b -> 1/3, c -> -3/5, x -> 6/5}]] < 1/1000000");
}

/* Integer 2 mu (mu == 1 here) makes the two 1F1 partners dependent / a lower
 * parameter a non-positive integer -> a correct decline to the series fallback. */
static void t_m19_declines_integer_2mu(void) {
    check_true("FreeQ[DSolve`SpecialFunctionForm[y''[x] + (-1/4 + 1/x + (1/4 - 1)/x^2) y[x] == 0, y[x], x], "
               "HypergeometricPFQ]");
}

/* ---- DSolve`SpecialFunctionTransform (late slot): linear coefficients shifted to
 * the singular point + exponential factor -> Kummer/Bessel; degenerate Whittaker
 * (HypergeometricU partner); quadratic argument z = (x - x0)^2 (Weber / Hermite /
 * Whittaker in x^2); affine->Gauss with both orientations.  Each answer must be a
 * List whose residual vanishes numerically for the full solution AND for the C[2]
 * solution alone, the parameters instantiated. ---- */
#define SFT_RES(LHS, SUBS) \
    "Module[{s = DSolve[" LHS " == 0, y, x]}, Head[s] === List && " \
    "Abs[N[(" LHS ") /. s[[1]] /. " SUBS "]] < 1/1000000 && " \
    "Abs[N[(" LHS ") /. s[[1]] /. C[1] -> 0 /. " SUBS "]] < 1/1000000]"
static void t_sf_transform(void) {
    /* linear coefficients, singular point at -a (2.2.60-5938) */
    check_true(SFT_RES("(b2 x + a2) y[x] + (b1 x + a1) y'[x] + (x + a) y''[x]",
        "{C[1] -> 6/5, C[2] -> 4/5, a -> 1/3, a1 -> 2/7, a2 -> 3/5, b1 -> 5/4, b2 -> 1/6, x -> 9/10}"));
    /* degenerate Whittaker: b == 0, HypergeometricU partner (2.2.59-5887) */
    check_true(SFT_RES("(x + a) y[x] + x y''[x]",
        "{C[1] -> 6/5, C[2] -> 4/5, a -> 2/7, x -> 7/10}"));
    check_true("Not[FreeQ[DSolve[(x + a) y[x] + x y''[x] == 0, y[x], x], HypergeometricU]]");
    /* Weber (2.2.58-5748) and Hermite type (2.2.59-5831): quadratic argument */
    check_true(SFT_RES("(c x^2 + b x + a) y[x] + y''[x]",
        "{C[1] -> 6/5, C[2] -> 4/5, a -> 2/7, b -> 1/3, c -> 3/5, x -> 7/10}"));
    check_true(SFT_RES("c y[x] + (b x + a) y'[x] + y''[x]",
        "{C[1] -> 6/5, C[2] -> 4/5, a -> 2/7, b -> 1/3, c -> 3/5, x -> 7/10}"));
    /* Whittaker in x^2 (2.2.60-5987) */
    check_true(SFT_RES("-(c^2 x^4 + b^2 x^2 + a^2) y[x] + x y'[x] + x^2 y''[x]",
        "{C[1] -> 6/5, C[2] -> 4/5, a -> 2/7, b -> 1/3, c -> 3/5, x -> 7/10}"));
    /* affine->Gauss, exponents {0, 0} at t = 1: the other orientation */
    check_true("Module[{s = DSolve[4 t^2 (1 - t) Y''[t] + t (2 - 6 t) Y'[t] - a (a + 1) Y[t] == 0, Y, t]}, "
               "Head[s] === List && Abs[N[(4 t^2 (1 - t) Y''[t] + t (2 - 6 t) Y'[t] - a (a + 1) Y[t]) /. s[[1]] "
               "/. {C[1] -> 6/5, C[2] -> 4/5, a -> 2/7, t -> 3/10}]] < 1/1000000]");
    /* the triconfluent y'' + (x^4 + a1 x^2 + a0) y == 0 has no confluent row: declines */
    check_true("FreeQ[DSolve`SpecialFunctionTransform[(x^4 + a1 x^2 + a0) y[x] + y''[x] == 0, y, x], "
               "HypergeometricPFQ]");
}

/* ---- DSolve`RiemannP (three regular singular points -> Moebius + exponent shift ->
 * Gauss) and DSolve`RationalSubstitution (t = x^k, inversion at an irregular point).
 * Sampled at a COMPLEX x: the 2F1 argument can land on the real cut [1, oo).
 * Each answer must be a List whose residual vanishes for the full solution AND for
 * the C[2] solution alone, the parameters instantiated. ---- */
static void t_riemannp(void) {
    /* squared leading coefficient, Infinity the third point (2.2.63-6273) */
    check_true(SFT_RES("(x - a)^2 (x - b)^2 y''[x] - k^2 y[x]",
        "{C[1] -> 6/5, C[2] -> 4/5, a -> 2/7, b -> 3/5, k -> 1/3, x -> 3/10 + I/5}"));
    /* radical points +-I (2.2.61-6063) */
    check_true(SFT_RES("a^2 y[x] + x y'[x] + (x^2 + 1) y''[x]",
        "{C[1] -> 6/5, C[2] -> 4/5, a -> 2/7, x -> 3/10 + I/5}"));
    /* two finite points and an ordinary Infinity (2.2.63-6282) */
    check_true(SFT_RES("A y[x] + (c x^2 + b x + a)^2 y''[x]",
        "{C[1] -> 6/5, C[2] -> 4/5, A -> 1/3, a -> 2/7, b -> 3/5, c -> 1/6, x -> 3/10 + I/5}"));
    /* logarithmic case: a terminating 2F1 seeds a reduction of order (2.2.63-6223) */
    check_true(SFT_RES("-2 y[x] + (1 - x)^2 x y''[x]",
        "{C[1] -> 6/5, C[2] -> 4/5, x -> 3/10 + I/5}"));
    /* four singular points (HeunG): declines */
    check_true("Head[DSolve`RiemannP[(c1 x + c0) y[x] + (b2 x^2 + b1 x + b0) y'[x] + "
               "(a1 - x) (a2 - x) (a3 - x) y''[x] == 0, y, x]] =!= List");
}
static void t_ratsubst(void) {
    /* inversion at the irregular point 0 -> Kummer (2.2.62-6190) */
    check_true(SFT_RES("-y[x] + 2 x y'[x] + x^3 y''[x]",
        "{C[1] -> 6/5, C[2] -> 4/5, x -> 3/10 + I/5}"));
    /* (b x + a)^4 y'' + y == 0: inversion -> constant coefficients (2.2.63-6281) */
    check_true(SFT_RES("y[x] + (b x + a)^4 y''[x]",
        "{C[1] -> 6/5, C[2] -> 4/5, a -> 2/7, b -> 3/5, x -> 3/10 + I/5}"));
    /* symbolic power argument t = x^k (2.2.63-6294) */
    check_true(SFT_RES("(a2 + b2 x^k) y[x] + x (a1 + b1 x^k) y'[x] + x^2 (a0 + b0 x^k) y''[x]",
        "{C[1] -> 6/5, C[2] -> 4/5, a0 -> 2/7, a1 -> 3/5, a2 -> 1/6, b0 -> 5/4, b1 -> 2/9, "
        "b2 -> 3/7, k -> 5/2, x -> 3/10 + I/5}"));
    /* x -> -x symmetric, points 0, +-1, oo folded by t = x^2 (2.2.63-6211) */
    check_true(SFT_RES("c x y[x] + (b x^2 + a) y'[x] + x (1 - x^2) y''[x]",
        "{C[1] -> 6/5, C[2] -> 4/5, a -> 2/7, b -> 3/5, c -> 1/3, x -> 3/10 + I/5}"));
}

/* ---- M20: PolynomialShiftSubstitution (x-dependent-shift substitution ->
 * separable, implicit first integral).  Verified by the implicit-function rule
 * D[G,x] + D[G,y[x]]*RHS == 0 (branch-safe). ---- */

/* corpus 2.1.2-402: y' == x^2/2 + (1+x^2+x^3) Sqrt[x^3 - 6 y]; u = x^3 - 6 y. */
static void t_m20_polyshift_402(void) {
    check_form("Head[DSolve[y'[x] == x^2/2 + (1 + x^2 + x^3) Sqrt[x^3 - 6 y[x]], y, x][[1, 1]]]", "Equal");
    check_true("With[{g = (DSolve[y'[x] == x^2/2 + (1 + x^2 + x^3) Sqrt[x^3 - 6 y[x]], y, x][[1, 1, 1]] "
               "- C[1])}, Abs[N[(D[g, x] /. y'[x] -> (x^2/2 + (1 + x^2 + x^3) Sqrt[x^3 - 6 y[x]])) "
               "/. {x -> 6/5, y[x] -> 1/10}, 20]] < 1/1000000]");
}

/* corpus 2.1.2-371: symbolic parameter a, base Sqrt[a x^4 + 8 y]. */
static void t_m20_polyshift_371(void) {
    check_true("Head[DSolve[y'[x] == -(1/2) Sqrt[a] x^3 (Sqrt[a] + Sqrt[a] x - 2 Sqrt[a x^4 + 8 y[x]])/(1 + x), "
               "y, x][[1, 1]]] === Equal");
}

/* A radical base NONLINEAR in y (x + y^2) is outside the method's class -> not
 * claimed by PolynomialShiftSubstitution. */
static void t_m20_declines_nonlinear_base(void) {
    check_true("Head[DSolve`PolynomialShiftSubstitution[y'[x] == Sqrt[x + y[x]^2], y, x]] =!= List");
}

/* ---- M23: exact ODE with a radical potential -> implicit first integral ---- */
/* corpus 2.2.3-204: an EXACT ODE (M_y == N_x) whose potential
 *   F = 6 x^(3/2) y^(4/3) - 10 x^(6/5) y^(3/2)
 * carries fractional powers of y, so Solve[F == C[1], y] does not terminate.  The
 * explicit Exact entry is gated to a rational-in-y potential (ds_is_rational_in),
 * so this falls through to the implicit entry, which returns F(x, y[x]) == C[1]
 * verbatim (as Maple/Mathematica do).  Verified here by the implicit-function
 * rule: d/dx[F - C[1]] with y' -> -M/N must vanish. */
static void t_m23_exact_radical(void) {
    const char* ode = "9 Sqrt[x] y[x]^(4/3) - 12 x^(1/5) y[x]^(3/2) + "
                      "(8 x^(3/2) y[x]^(1/3) - 15 x^(6/5) Sqrt[y[x]]) y'[x] == 0";
    /* the branch is implicit (an Equal relation), not an explicit Rule */
    check_form("Head[DSolve[9 Sqrt[x] y[x]^(4/3) - 12 x^(1/5) y[x]^(3/2) + "
               "(8 x^(3/2) y[x]^(1/3) - 15 x^(6/5) Sqrt[y[x]]) y'[x] == 0, y, x][[1, 1]]]", "Equal");
    (void)ode;
    check_true("With[{g = DSolve[9 Sqrt[x] y[x]^(4/3) - 12 x^(1/5) y[x]^(3/2) + "
               "(8 x^(3/2) y[x]^(1/3) - 15 x^(6/5) Sqrt[y[x]]) y'[x] == 0, y, x][[1, 1, 1]] - C[1]}, "
               "Abs[N[(D[g, x] /. y'[x] -> "
               "-(9 Sqrt[x] y[x]^(4/3) - 12 x^(1/5) y[x]^(3/2))/"
               "(8 x^(3/2) y[x]^(1/3) - 15 x^(6/5) Sqrt[y[x]])) "
               "/. {x -> 13/10, y[x] -> 7/10}, 20]] < 1/1000000]");
    /* over-restriction guard: a rational-in-y exact ODE still solves EXPLICITLY
     * (an explicit Rule branch), so the gate never demotes an invertible case. */
    check_form("Head[DSolve[2 x y[x] + 1 + x^2 y'[x] == 0, y, x][[1, 1]]]", "Rule");
}

/* ---- M24: trig-power/product forcing via TrigReduce in UndeterminedCoefficients ---- */
/* corpus 2.2.4-326/362/363/365: a constant-coefficient linear ODE whose forcing is a
 * trig POWER or PRODUCT (Sin[x]^2, Cos[x]^3, Sin[3x] Sin[x], x Cos[x]^3) is not itself
 * a UC function, so it previously declined to the (hanging) variation-of-parameters
 * fallback.  UndeterminedCoefficients now TrigReduce-linearises the forcing into a sum
 * of first-harmonic sinusoids, each a UC function, so it solves tidily. */
static void t_m24_trig_power_forcing(void) {
    /* solved (an explicit Rule branch), not declined */
    check_form("Head[DSolve[y''[x]+y'[x]+y[x] == Sin[x]^2, y, x][[1, 1]]]", "Rule");
    /* residual back-substitutes to zero (Sin^2 forcing, and the resonant x Cos^3) */
    check_true("PossibleZeroQ[(y''[x]+y'[x]+y[x] - Sin[x]^2) /. "
               "DSolve[y''[x]+y'[x]+y[x] == Sin[x]^2, y, x][[1]]]");
    check_true("PossibleZeroQ[(y''[x]+y[x] - x Cos[x]^3) /. "
               "DSolve[y''[x]+y[x] == x Cos[x]^3, y, x][[1]]]");
}

/* ---- M24: numeric complex roots concretized so an IVP fits ---- */
/* corpus 2.2.4-312: y'''==y has complex cube roots the const-coeff basis emitted as
 * Re[-(-1)^(1/3)]/Im[-(-1)^(1/3)] (Re/Im do not auto-evaluate on a radical power),
 * which blocked the IVP constant-fit (the general solution leaked C[k]).
 * dsolve_homog_basis now ComplexExpands the real/imag parts of a NUMERIC complex root,
 * so the fit produces a fully-determined concrete solution. */
static void t_m24_complex_cuberoot_ivp(void) {
    /* one explicit branch, fully fitted -> no generated constant leaks */
    check_true("With[{s = DSolve[{y'''[x] == y[x], y[0] == 1, y'[0] == 0, y''[0] == 0}, y, x]}, "
               "MatchQ[s, {{y -> _Function}}] && FreeQ[s, C[_]]]");
    /* satisfies the ODE and the initial value y(0) == 1 */
    check_true("PossibleZeroQ[(y'''[x] - y[x]) /. "
               "DSolve[{y'''[x] == y[x], y[0] == 1, y'[0] == 0, y''[0] == 0}, y, x][[1]]]");
    check_true("With[{s = DSolve[{y'''[x] == y[x], y[0] == 1, y'[0] == 0, y''[0] == 0}, y, x][[1]]}, "
               "Abs[N[(y[0] /. s) - 1, 20]] < 1/1000000]");
}

/* ---- M52: symbolic-coefficient complex-root basis + UC declines non-UC forcing ---- */
/* corpus 2.2.32-3155: y''+a^2 y == Sec[a x] (symbolic a) shipped a WRONG answer.  Two
 * causes, both narrowly fixed: (1) dsolve_homog_basis realified the pure-imaginary root
 * pair as Exp[Re x](Cos,Sin)[Im x] with Re/Im UNEVALUATED for a symbolic root (not back-
 * substitutable) -> now beta = Sqrt[-r^2] by field arithmetic (PowerExpand), giving the
 * real Cos[a x]/Sin[a x] basis; (2) UndeterminedCoefficients ACCEPTED the non-UC Sec
 * forcing (y_p = Sec[a x]/a^2) because its residual zero-test gate hit a symbolic false
 * positive -> now Simplify before the gate makes it decline to variation of parameters. */
static void t_m52_symbolic_complex_root(void) {
    /* homogeneous basis back-substitutes for a symbolic coefficient */
    check_true("PossibleZeroQ[(y''[x] + a^2 y[x]) /. "
               "DSolve[y''[x] + a^2 y[x] == 0, y, x][[1]]]");
    /* the flagship nonhomogeneous case is now CORRECT (was Sec[a x]/a^2 + Re/Im mush) */
    check_true("PossibleZeroQ[Simplify[(y''[x] + a^2 y[x] - Sec[a x]) /. "
               "DSolve[y''[x] + a^2 y[x] == Sec[a x], y, x][[1]]]]");
    /* UndeterminedCoefficients DECLINES the non-UC Sec forcing (stays unevaluated) */
    check_true("SameQ[Head[DSolve`UndeterminedCoefficients[y''[x] + a^2 y[x] == Sec[a x], y, x]], "
               "DSolve`UndeterminedCoefficients]");
    /* genuine UC forcings still solve for a symbolic coefficient (poly + resonance) */
    check_true("PossibleZeroQ[Simplify[(y''[x] + a^2 y[x] - x) /. "
               "DSolve[y''[x] + a^2 y[x] == x, y, x][[1]]]]");
    check_true("PossibleZeroQ[Simplify[(y''[x] + a^2 y[x] - Cos[a x]) /. "
               "DSolve[y''[x] + a^2 y[x] == Cos[a x], y, x][[1]]]]");
}

/* ---- M25: exact ODE -> Erf closed form (verify no longer spins) ---- */
/* corpus 2.2.5-428: y''+x y'+y==0 is exact, reducing to the first-order linear
 * y'+x y==C[2] whose integrating-factor solution carries Erf[-I x/Sqrt[2]].  The
 * closed form was produced correctly, but dsolve_verify_body's zero_test spun on
 * the Gaussian x Erf residual (E^(-x^2/2) . E^(x^2/2) products that never combine
 * defeat the numeric precision ladder), so the
 * whole solve timed out.  The verify now ExpandAll-normalises an Erf/Erfi residual
 * first, so the exact closed form returns.  (PZQ in this test likewise ExpandAlls
 * to sidestep the same standing zero_test limitation.) */
static void t_m25_exact_erf(void) {
    /* returns an explicit closed-form Rule branch (not a timeout / decline) */
    check_form("Head[DSolve[y''[x]+x y'[x]+y[x]==0, y, x][[1, 1]]]", "Rule");
    /* the Erf solution back-substitutes to zero */
    check_true("PossibleZeroQ[ExpandAll[(y''[x]+x y'[x]+y[x]) /. "
               "DSolve[y''[x]+x y'[x]+y[x]==0, y, x][[1]]]]");
}

/* ---- M25: Kovacic must return a fundamental set (independence guard) ---- */
/* corpus 2.2.5-482: 2x y''+(1-2x^2)y'-4x y==0 has ONE Liouvillian solution
 * Sqrt[x] E^(x^2/2); its reduction-of-order second solution is non-elementary.
 * Kovacic's coincident-exponent path collapsed to the rank-deficient
 * (C[1]+C[2]) Sqrt[x] E^(x^2/2) -- it verifies but is not a general solution.
 * The new independence guard rejects a degenerate basis.  The series fallback is
 * now opt-in (Method -> "FrobeniusSeries"), so the automatic call must NOT ship the
 * degenerate closed form -- it stays unevaluated -- while the pinned series is the
 * correct two-parameter solution. */
static void t_m25_kovacic_fundamental_set(void) {
    /* automatic: no rank-deficient (C[1]+C[2]) Sqrt[x] E^(x^2/2) answer -- either
     * unevaluated or a genuine two-parameter (independent-basis) solution */
    check_true("With[{s = DSolve[2 x y''[x]+(1-2 x^2) y'[x]-4 x y[x]==0, y, x]}, "
               "Head[s] === DSolve || With[{b = y[x] /. s[[1]]}, "
               "!PossibleZeroQ[D[D[b, C[1]]/D[b, C[2]], x] /. x -> 7/10]]]");
    /* pinned series: the two basis solutions (coeffs of C[1], C[2]) are linearly
     * independent -- their ratio is non-constant. */
    check_true("With[{b = y[x] /. DSolve[2 x y''[x]+(1-2 x^2) y'[x]-4 x y[x]==0, y, x, "
               "Method -> \"FrobeniusSeries\"][[1]]}, "
               "!PossibleZeroQ[D[Normal[D[b, C[1]]]/Normal[D[b, C[2]]], x]]]");
    check_true("With[{s = DSolve[2 x y''[x]+(1-2 x^2) y'[x]-4 x y[x]==0, y, x, "
               "Method -> \"FrobeniusSeries\"]}, "
               "MatchQ[s, {{y -> _Function}}] && !FreeQ[s, SeriesData]]");
}

/* ---- M25: transcendental-coefficient Frobenius at a regular singular point ---- */
/* corpus 2.2.5-463/490: x^2 y''+6 Sin[x] y'+6 y==0 and 2x^2 y''+Sin[x] y'-Cos[x] y==0
 * are regular singular at x=0, but forming xP = x*P leaves a removable singularity
 * (6 Sin[x]/x is 6 at 0 but substitutes to 6 Sin[0]/0 = Indeterminate), so the
 * indicial roots came out garbage and Frobenius declined.  frobenius_regsing now
 * Taylor-normalises xP and x^2 Q first, so an analytic transcendental coefficient
 * is handled and a verified Frobenius series is returned. */
static void t_m25_transcendental_frobenius(void) {
    /* both return a Frobenius series when one is requested (they previously
     * declined); the automatic cascade never returns a series */
    check_true("With[{s = DSolve[x^2 y''[x]+6 Sin[x] y'[x]+6 y[x]==0, y, x, "
               "Method -> \"FrobeniusSeries\"]}, "
               "MatchQ[s, {{y -> _Function}}] && !FreeQ[s, SeriesData]]");
    check_true("With[{s = DSolve[2 x^2 y''[x]+Sin[x] y'[x]-Cos[x] y[x]==0, y, x, "
               "Method -> \"FrobeniusSeries\"]}, "
               "MatchQ[s, {{y -> _Function}}] && !FreeQ[s, SeriesData]]");
    check_true("FreeQ[DSolve[x^2 y''[x]+6 Sin[x] y'[x]+6 y[x]==0, y, x], SeriesData]");
    /* correctness anchor: the 490 series back-substitutes to ~0 near x=0 */
    check_true("With[{b = Normal[y[x] /. DSolve[2 x^2 y''[x]+Sin[x] y'[x]-Cos[x] y[x]==0, y, x, "
               "Method -> \"FrobeniusSeries\"][[1]]] "
               "/. {C[1] -> 13/10, C[2] -> 7/10}}, "
               "Abs[N[(2 x^2 D[b, {x,2}] + Sin[x] D[b, x] - Cos[x] b) /. x -> 1/10, 30]] < 1/100000]");
}

/* ---- M26: distribution value rules + DiracDelta sifting + Leibniz FTC ---- */
static void t_m26_distributions(void) {
    /* HeavisideTheta has a value on definite-sign numeric arguments only */
    check_form("HeavisideTheta[0]", "HeavisideTheta[0]");
    check_form("HeavisideTheta[3]", "1");
    check_form("HeavisideTheta[-2]", "0");
    check_form("HeavisideTheta[3 Pi]", "1");
    check_form("DiracDelta[3]", "0");
    check_form("DiracDelta[-2]", "0");
    /* HeavisideTheta' = DiracDelta */
    check_form("D[HeavisideTheta[t], t]", "DiracDelta[t]");
    /* DiracDelta sifting under a definite integral (interior + endpoint) */
    check_form("Integrate[DiracDelta[t - 1] f[t], {t, 0, 3}]", "f[1]");
    check_true("PossibleZeroQ[Integrate[DiracDelta[t - 5] f[t], {t, 0, 3}]]");   /* outside -> 0 */
    /* variable-limit Leibniz rule: D[Integrate[e,{u,0,t}],t] = e|_{u=t} */
    check_form("D[Integrate[h[u], {u, 0, t}], t]", "h[t]");
    check_true("PossibleZeroQ[D[Integrate[g[u] Sin[t - u], {u, 0, t}], t] "
               "- Integrate[g[u] Cos[t - u], {u, 0, t}]]");
}

/* ---- M26: constant-coefficient ODE with a DiracDelta impulse forcing ---- */
/* corpus 2.2.6-564: x''+4x==DiracDelta[t], x(0)=x'(0)=0 -> the causal impulse
 * response (1/2) Sin[2t] HeavisideTheta[t] (Green's function via the definite
 * variation-of-parameters convolution + the sifting property). */
static void t_m26_impulse_forcing(void) {
    check_form("Head[DSolve[{y''[t]+4 y[t]==DiracDelta[t], y[0]==0, y'[0]==0}, y, t][[1,1]]]",
               "Rule");
    /* value pinned numerically at t=1 (post-impulse): (1/2) Sin[2] */
    check_true("Abs[N[(y[t] /. DSolve[{y''[t]+4 y[t]==DiracDelta[t], y[0]==0, y'[0]==0}, "
               "y, t][[1]]) /. t -> 1] - 1/2 Sin[2]] < 1/1000000");
    /* shifted impulse response starts at t=Pi (0 before, nonzero after) */
    check_true("PossibleZeroQ[(y[t] /. DSolve[{y''[t]+4 y[t]==DiracDelta[t - Pi], y[0]==0, "
               "y'[0]==0}, y, t][[1]]) /. t -> 1]");   /* t=1 < Pi -> 0 */
}

/* ---- M26: constant-coefficient ODE with an ARBITRARY forcing f(t) ---- */
/* corpus 2.2.6-561..563/572..575: x''+..==f(t), zero ICs -> the Duhamel
 * convolution Integrate[G(t,s) f(s), {s,0,t}].  Verified by a concrete probe:
 * with f -> Cos[3 #] the convolution closes and back-substitutes to 0. */
static void t_m26_general_forcing(void) {
    /* an explicit branch carrying the (unevaluated) convolution integral */
    check_true("With[{b = y[t] /. DSolve[{y''[t]+4 y[t]==f[t], y[0]==0, y'[0]==0}, y, t][[1]]}, "
               "MatchQ[b, _] && !FreeQ[b, Integrate] && FreeQ[b, C]]");
    /* probe verify (distinct complex roots): residual reduces to exactly 0 */
    check_true("With[{b = (y[t] /. DSolve[{y''[t]+4 y[t]==f[t], y[0]==0, y'[0]==0}, y, t][[1]]) "
               "/. f -> (Cos[3 #] &)}, PossibleZeroQ[Simplify[D[b, {t,2}] + 4 b - Cos[3 t]]]]");
    /* real-root kernel must not hang and must probe-verify (f -> t) */
    check_true("With[{b = (y[t] /. DSolve[{y''[t]+6 y'[t]+8 y[t]==f[t], y[0]==0, y'[0]==0}, y, t][[1]]) "
               "/. f -> (# &)}, PossibleZeroQ[Simplify[D[b, {t,2}] + 6 D[b, t] + 8 b - t]]]");
    /* v0.6502: the fit used to substitute t -> 0 into the indefinite integrals of
     * the general solution, variable slot included -- Integrate[(-I/4) f[0], 0], an
     * integral with respect to 0 -- and the residual-only probes above could not
     * see it (those terms are constants times homogeneous solutions).  The
     * integrals are now rebased at the condition point (Duhamel form): none is
     * taken with respect to a non-symbol, and the CONDITIONS hold. */
    check_true("FreeQ[DSolve[{y''[t]+4 y[t]==f[t], y[0]==0, y'[0]==0}, y, t], "
               "Integrate[_, v_ /; !MatchQ[v, _Symbol | _List]]]");
    check_true("!FreeQ[DSolve[{y''[t]+4 y[t]==f[t], y[0]==0, y'[0]==0}, y, t], Integrate[_, {_, 0, t}]]");
    check_true("With[{b = (y[t] /. DSolve[{y''[t]+4 y[t]==f[t], y[0]==0, y'[0]==0}, y, t][[1]]) "
               "/. f -> (Exp[#] &)}, AllTrue[Simplify[{D[b, {t,2}] + 4 b - Exp[t], b /. t -> 0, "
               "D[b, t] /. t -> 0}], PossibleZeroQ]]");
    /* nonzero initial values */
    check_true("With[{b = (y[t] /. DSolve[{y''[t]+4 y[t]==f[t], y[0]==1, y'[0]==3}, y, t][[1]]) "
               "/. f -> (# &)}, Simplify[{D[b, {t,2}] + 4 b - t, b /. t -> 0, D[b, t] /. t -> 0}] "
               "=== {0, 1, 3}]");
    /* ...and the constant-coefficient method answers it ITSELF (it used to
     * decline such an IVP, sending it past every budget-bounded method of the
     * cascade -- the load-dependent t_m26 timeout on CI) */
    check_true("With[{r = DSolve`LinearConstantCoefficients[{y''[t]+4 y[t]==f[t], y[0]==0, "
               "y'[0]==0}, y, t]}, ListQ[r] && With[{b = (y[t] /. r[[1]]) /. f -> (Exp[#] &)}, "
               "AllTrue[Simplify[{D[b, {t,2}] + 4 b - Exp[t], b /. t -> 0, D[b, t] /. t -> 0}], "
               "PossibleZeroQ]]]");
    check_true("First[AbsoluteTiming[DSolve[{y''[t]+9 y[t]==g[t], y[0]==0, y'[0]==0}, y, t]]] < 5");
    /* a BVP: conditions at two points, the rebased integrals evaluate at both */
    check_true("With[{b = (y[t] /. DSolve[{y''[t]+y[t]==f[t], y[0]==0, y[1]==0}, y, t][[1]]) "
               "/. f -> (#^2 &)}, AllTrue[Simplify[{D[b, {t,2}] + b - t^2, b /. t -> 0, b /. t -> 1}], "
               "PossibleZeroQ]]");
}

/* ---- M27: corpus harness now VERIFIES systems (back-substitution) ---- */
/* A constant-coefficient system solves and both equations back-substitute to ~0
 * -- exactly what the M27 corpus harness now checks for a system.  The second
 * case (eigenvalues -10, -100) previously HUNG: dsolve_linsys_tidy Simplify-ed a
 * body that is a sum of exponentials with widely-separated real decay rates, and
 * Simplify's zero-test spins on Exp[-10 t] against Exp[-100 t].  tidy now Expands
 * any exponential body instead of Simplifying it. */
static void t_m27_system_verify(void) {
    check_true("MatchQ[DSolve[{x'[t]==3 x[t]-2 y[t], y'[t]==2 x[t]+y[t]}, {x,y}, t], "
               "{{x -> _Function, y -> _Function}}]");
    check_true("With[{s = DSolve[{x'[t]==-50 x[t]+20 y[t], y'[t]==100 x[t]-60 y[t]}, {x,y}, t][[1]]}, "
               "Max[Abs[N[{(x'[t]-(-50 x[t]+20 y[t])), (y'[t]-(100 x[t]-60 y[t]))} /. s "
               "/. {C[1]->7/10, C[2]->13/10, t->3/10}, 20]]] < 1/1000000]");
}

/* ---- M27: Solve must mint a FRESH periodicity index (no C[1] collision) ---- */
/* corpus 2.2.7-684: y'=2x Sec[y].  DSolve`Separable feeds Solve an equation that
 * already carries the integration constant C[1]; Solve reused C[1] as the 2 Pi k
 * inverse-trig periodicity index, so once its Element[C[1],Integers] constraint
 * was dropped the shared C[1] shifted y by a non-multiple of 2 Pi -- a WRONG
 * answer (masked as UNEVAL by the verifier's leaked->UNFIT rule).  solveinv now
 * SEEDS its mint counter past every C[k] already in the equation, and
 * dsolve_extract_solutions collapses the integer family (Element[C[k],Integers])
 * to its principal branch, so the solution is correct at a CONTINUOUS constant. */
static void t_m27_separable_inverse_constant(void) {
    check_true("With[{s = DSolve[y'[x]==2 x Sec[y[x]], y, x][[1]]}, "
               "Abs[N[(y'[x]-2 x Sec[y[x]]) /. s /. {C[1]->7/10, x->13/10}, 30]] < 1/1000000]");
}

/* ---- M27: the family collapse must NOT eat the integration constant ---- */
/* corpus 2.2.7-695: y'=3x^2(1+y^2), y(0)=1 -> Tan[x^3+Pi/4].  The Tan/ArcTan
 * inversion condition is a RANGE on x^3+C[1] (not Element[_,Integers]); collapsing
 * every C[k] in a condition would zero the integration constant and break the IVP
 * fit.  The collapse is scoped to Element[C[k],Integers] only, so the IC holds. */
static void t_m27_ivp_family_intact(void) {
    check_true("With[{s = DSolve[{y'[x]==3 x^2 (1+y[x]^2), y[0]==1}, y, x][[1]]}, "
               "Abs[N[(y[0] /. s) - 1, 20]] < 1/1000000 && "
               "Abs[N[(y'[x]-3 x^2 (1+y[x]^2)) /. s /. x->2/10, 20]] < 1/1000000]");
    check_true("FreeQ[DSolve[{y'[x]==3 x^2 (1+y[x]^2), y[0]==1}, y, x], C[_]]");
}

/* ---- M28: Bernoulli must decline FAST on a transcendental-in-y RHS ---- */
/* corpus 2.2.8-757: 2 x Sin[y] Cos[y] y' == 4 x^2 + Sin[y]^2 reduces (u = Sin[y]^2)
 * to the linear u' - u/x == 4 x, which Linearizable solves instantly.  But the RHS,
 * solved for y', is a rational function of Sin[y]/Cos[y] -- transcendental in y, not
 * the Bernoulli form A(x) y + B(x) y^n -- and the Bernoulli exponent detector spun on
 * it for seconds (derivative + Cancel + free-of on a trig mess), timing out the whole
 * cascade before Linearizable was reached ($Aborted).  dsolve_bernoulli.c now declines
 * immediately when y appears inside a non-Power function or a power exponent. */
static void t_m28_bernoulli_hang_trig_substitution(void) {
    /* solves explicitly now (the cascade reaches Linearizable instead of $Aborted) */
    check_form("Head[DSolve[2 x Sin[y[x]] Cos[y[x]] y'[x] == 4 x^2 + Sin[y[x]]^2, y, x][[1, 1]]]", "Rule");
    /* the solution back-substitutes to zero (numeric, C[1] and x instantiated) */
    check_true("With[{s = DSolve[2 x Sin[y[x]] Cos[y[x]] y'[x] == 4 x^2 + Sin[y[x]]^2, y, x][[1]] /. C[1] -> 1}, "
               "Abs[N[(2 x Sin[y[x]] Cos[y[x]] y'[x] - (4 x^2 + Sin[y[x]]^2)) /. s /. x -> 13/10, 20]] < 1/1000000]");
    /* forward-generator: the general a-coefficient family solves too (not overfit to a==4) */
    check_form("Head[DSolve[2 x Sin[y[x]] Cos[y[x]] y'[x] == 9 x^2 + Sin[y[x]]^2, y, x][[1, 1]]]", "Rule");
    /* over-restriction guard: a GENUINE Bernoulli (2.2.8-752, F = y - E^(-2x)/(2x) y^3)
     * is algebraic in y, so the new gate never fires and it still solves. */
    check_form("Head[DSolve[2 y'[x] x + y[x]^3 E^(-2 x) == 2 y[x] x, y, x][[1, 1]]]", "Rule");
}

/* ---- M29: Sec-forcing VoP solution verifies via piecewise Floor derivative ---- */
/* corpus 2.2.9-898: y'' + 9y == 2 Sec[3x] is solved by variation of parameters and
 * its solution carries a Floor[...] branch-tracking term.  Before M29 D[Floor[u],x]
 * returned an inert Derivative[1][Floor][u], so the ODE residual never numericized
 * and the corpus harness passed 898 only under the "non-numericizable => trust
 * DSolve" path.  With piecewise rounding-function derivatives (deriv.c) the residual
 * reduces to a genuine numeric ~0. */
static void t_m29_sec_floor_verifies(void) {
    /* the Floor derivative numericizes to 0 off the integer jump set (bare + chain) */
    check_true("PossibleZeroQ[N[D[Floor[x], x] /. x -> 11/10]]");
    check_true("PossibleZeroQ[N[D[Floor[3 x], x] /. x -> 7/10]]");
    /* 898 solves and its residual back-substitutes to a numeric zero (not UNK) */
    check_form("Head[DSolve[y''[x] + 9 y[x] == 2 Sec[3 x], y, x]]", "List");
    check_true("With[{s = DSolve[y''[x] + 9 y[x] == 2 Sec[3 x], y, x][[1]] /. {C[1] -> 13/10, C[2] -> 7/10}}, "
               "Abs[N[(y''[x] + 9 y[x] - 2 Sec[3 x]) /. s /. x -> 11/10, 20]] < 1/1000000]");
    /* anti-overfit: a sibling Sec-forced equation solves and verifies too */
    check_form("Head[DSolve[y''[x] + 4 y[x] == Sec[2 x], y, x]]", "List");
    check_true("With[{s = DSolve[y''[x] + 4 y[x] == Sec[2 x], y, x][[1]] /. {C[1] -> 13/10, C[2] -> 7/10}}, "
               "Abs[N[(y''[x] + 4 y[x] - Sec[2 x]) /. s /. x -> 11/10, 20]] < 1/1000000]");
}

/* ---- M30: forced linear system with an irrational spectrum (no Integrate blow-up) ---- */
/* corpus 2.2.10-924: {x'==2x+4y+3E^t, y'==5x-y-t^2} has eigenvalues (1+-Sqrt[89])/2.
 * The variation-of-parameters integral Integrate[E^{-lambda t} t^m] rationalised the
 * 1/lambda^k coefficient into a hundreds-of-digit integer and ran >90 s.  dsolve_linsys
 * now abstracts a REAL-irrational eigenvalue to a fresh symbol before the integral (and
 * Simplifies the algebraic coefficients, safe once the exponents are symbolic), then
 * substitutes the eigenvalue back -- fast and exact.  Complex spectra stay concrete. */
static void t_m30_linsys_irrational_forcing(void) {
    /* 924 itself: solved, and both residuals back-substitute to ~0 */
    check_true("MatchQ[DSolve[{x'[t]==2 x[t]+4 y[t]+3 E^t, y'[t]==5 x[t]-y[t]-t^2}, {x,y}, t], "
               "{{x -> _Function, y -> _Function}}]");
    check_true("With[{s = DSolve[{x'[t]==2 x[t]+4 y[t]+3 E^t, y'[t]==5 x[t]-y[t]-t^2}, {x,y}, t][[1]]}, "
               "Max[Abs[N[{(x'[t]-(2 x[t]+4 y[t]+3 E^t)), (y'[t]-(5 x[t]-y[t]-t^2))} /. s "
               "/. {C[1]->7/10, C[2]->13/10, t->3/10}, 20]]] < 1/1000000]");
    /* anti-overfit: a DIFFERENT 2x2 forced system with an irrational spectrum
     * (+-Sqrt[5]) and mixed exp/polynomial forcing solves and verifies too */
    check_true("With[{s = DSolve[{x'[t]==x[t]+4 y[t]+E^t, y'[t]==x[t]-y[t]+t}, {x,y}, t][[1]]}, "
               "Max[Abs[N[{(x'[t]-(x[t]+4 y[t]+E^t)), (y'[t]-(x[t]-y[t]+t))} /. s "
               "/. {C[1]->7/10, C[2]->13/10, t->3/10}, 20]]] < 1/1000000]");
    /* regression guard: a COMPLEX-spectrum forced system (924's sibling in the
     * corpus, 2.2.10-927, spectrum {2,-1+-I,0}) must stay concrete and still solve */
    check_true("MatchQ[DSolve[{x1'[t]==x2[t]+x3[t]+1, x2'[t]==x3[t]+x4[t]+t, "
               "x3'[t]==x1[t]+x4[t]+t^2, x4'[t]==x1[t]+x2[t]+t^3}, {x1,x2,x3,x4}, t], "
               "{{x1 -> _Function, x2 -> _Function, x3 -> _Function, x4 -> _Function}}]");
}

/* ---- M30: Kovacic closes an INHOMOGENEOUS variable-coefficient ODE ---- */
/* corpus 2.2.10-907: (x^2-1)y''-2x y'+2y == x^2-1 (Legendre-type) declined -- the
 * Kovacic solver handled only the homogeneous equation.  It now accepts a forcing
 * (dsolve_second_order_PQ_forced), de-obfuscates the fundamental set it recovers
 * (Sqrt[-1+x^2]E^(-1/2 Log[1+x]+3/2 Log[-1+x]) -> the clean {x,(x-1)^2}), and adds the
 * particular solution by variation of parameters, re-verifying the full solution. */
static void t_m30_kovacic_inhomogeneous(void) {
    /* 907: an explicit closed-form branch (not a decline), residual ~0 */
    check_form("Head[DSolve[(x^2-1) y''[x]-2 x y'[x]+2 y[x] == x^2-1, y, x][[1, 1]]]", "Rule");
    check_true("With[{s = DSolve[(x^2-1) y''[x]-2 x y'[x]+2 y[x] == x^2-1, y, x][[1]] "
               "/. {C[1]->6/5, C[2]->3/5}}, "
               "Abs[N[((x^2-1) y''[x]-2 x y'[x]+2 y[x] - (x^2-1)) /. s /. x->7/10, 20]] < 1/1000000]");
    /* anti-overfit: the SAME operator with a different forcing (== x) also closes */
    check_form("Head[DSolve[(x^2-1) y''[x]-2 x y'[x]+2 y[x] == x, y, x][[1, 1]]]", "Rule");
    check_true("With[{s = DSolve[(x^2-1) y''[x]-2 x y'[x]+2 y[x] == x, y, x][[1]] "
               "/. {C[1]->6/5, C[2]->3/5}}, "
               "Abs[N[((x^2-1) y''[x]-2 x y'[x]+2 y[x] - x) /. s /. x->7/10, 20]] < 1/1000000]");
    /* regression: the homogeneous equation still solves (unchanged path) */
    check_form("Head[DSolve[(x^2-1) y''[x]-2 x y'[x]+2 y[x] == 0, y, x]]", "List");
}

/* ---- M31: coupled DAG constant system — multi-term exponential forcing ---- */
/* corpus 2.2.11-1014: {x1'=2x1, x2'=-7x1+9x2+7x3, x3'=2x3} is a DAG (x1,x3 sources,
 * x2 sink) solved by TriangularSystem, which peels x1,x3 and hands the scalar engine
 * x2' = 9 x2 + 7(C[k]-C[j])E^{2x}.  The integrating-factor integrand mu*q =
 * E^{-9x}(7 C[k]E^{2x} - 7 C[j]E^{2x}) was passed to Integrate UN-combined, driving
 * the exponential-substitution path to a 55 s, branch-WRONG (-1)^(1/9) antiderivative
 * (kept because its residual is zero-test-undecidable).  Root fix in Integrate:
 * integrate.c:try_linearity now distributes a product over a sum factor (c(g+h)->cg+ch),
 * so the exponentials collapse to E^{-7x} (the clean single-product path) -- fast and
 * correct.  (The direct Integrate bug is guarded in test_integrate_dispatch.c.) */
static void t_m31_triangular_exp_forcing(void) {
    /* 1014 itself: solves; both the wrong branch and the slowness are gone (residual ~0) */
    check_true("And @@ (PossibleZeroQ /@ ({x1'[x]-2 x1[x], x2'[x]-(-7 x1[x]+9 x2[x]+7 x3[x]), x3'[x]-2 x3[x]} /. "
               "DSolve[{x1'[x]==2 x1[x], x2'[x]==-7 x1[x]+9 x2[x]+7 x3[x], x3'[x]==2 x3[x]}, {x1,x2,x3}, x][[1]]))");
    /* the peeled scalar equation in residual form with multi-term exponential forcing
     * (the exact shape TriangularSystem feeds) must solve clean -- a branch-wrong
     * antiderivative would make this residual nonzero */
    check_true("With[{s = DSolve[x2'[x] - (-7 a E^(2 x) + 9 x2[x] + 7 b E^(2 x)) == 0, x2, x][[1]]}, "
               "Abs[N[(x2'[x] - (-7 a E^(2 x) + 9 x2[x] + 7 b E^(2 x))) /. s "
               "/. {C[1]->7/10, a->3/10, b->9/10, x->6/5}, 20]] < 1/1000000]");
    /* anti-overfit: a DIFFERENT DAG constant system (other eigenvalues/forcing) */
    check_true("And @@ (PossibleZeroQ /@ ({x1'[x]-3 x1[x], x2'[x]-(2 x1[x]+5 x2[x]-4 x3[x]), x3'[x]-3 x3[x]} /. "
               "DSolve[{x1'[x]==3 x1[x], x2'[x]==2 x1[x]+5 x2[x]-4 x3[x], x3'[x]==3 x3[x]}, {x1,x2,x3}, x][[1]]))");
}

/* ---- M31: 4x4 constant system with large eigenvalues — answer is correct ---- */
/* corpus 2.2.11-1001: spectrum {16,32,48,64}; the matrix-exponential solution is
 * CORRECT (Simplify[residual]==0) but back-substitutes to a difference of E^{64x}-scale
 * terms that the corpus prelude's 20-digit numeric sweep at x~1.1..3 misread as nonzero
 * (catastrophic cancellation -> UNEVAL).  The solver was never wrong; the shared
 * verifier now re-checks a not-small sample at 200-digit precision.  This guards that
 * the solution is genuinely correct: residual ~0 at a small point (no cancellation noise). */
static void t_m31_linsys_large_eigenvalue(void) {
    check_true("MatchQ[DSolve[{x1'[x]==47 x1[x]-8 x2[x]+5 x3[x]-5 x4[x], x2'[x]==-10 x1[x]+32 x2[x]+18 x3[x]-2 x4[x], "
               "x3'[x]==139 x1[x]-40 x2[x]-167 x3[x]-121 x4[x], x4'[x]==-232 x1[x]+64 x2[x]+360 x3[x]+248 x4[x]}, {x1,x2,x3,x4}, x], "
               "{{x1 -> _Function, x2 -> _Function, x3 -> _Function, x4 -> _Function}}]");
    check_true("With[{s = DSolve[{x1'[x]==47 x1[x]-8 x2[x]+5 x3[x]-5 x4[x], x2'[x]==-10 x1[x]+32 x2[x]+18 x3[x]-2 x4[x], "
               "x3'[x]==139 x1[x]-40 x2[x]-167 x3[x]-121 x4[x], x4'[x]==-232 x1[x]+64 x2[x]+360 x3[x]+248 x4[x]}, {x1,x2,x3,x4}, x][[1]]}, "
               "Max[Abs[N[{x1'[x]-(47 x1[x]-8 x2[x]+5 x3[x]-5 x4[x]), x2'[x]-(-10 x1[x]+32 x2[x]+18 x3[x]-2 x4[x]), "
               "x3'[x]-(139 x1[x]-40 x2[x]-167 x3[x]-121 x4[x]), x4'[x]-(-232 x1[x]+64 x2[x]+360 x3[x]+248 x4[x])} /. s "
               "/. {C[1]->7/10, C[2]->9/10, C[3]->11/10, C[4]->13/10, x->1/10}, 30]]] < 1/1000000]");
}

/* ---- M32: §2.2.12 fixes (IVP fitter / Separable implicit / Integrate Erf variable) ---- */
static void t_m32_ivp_unsatisfiable_branch_dropped(void) {
    /* 1147 (was a WRONG answer): Sin[2x]+Cos[3y]y'==0, y[Pi/2]==0.  The "+" inverse branch
     * cannot pass through the initial point; it must be DROPPED, not emitted with an Undefined
     * constant.  Every returned branch is free of Undefined and C[_] and back-substitutes ~0. */
    check_true("With[{s = DSolve[{Sin[2 x] + Cos[3 y[x]] y'[x] == 0, y[Pi/2] == 0}, y, x]}, "
               "MatchQ[s, {__List}] && FreeQ[s, Undefined | C[_]] && "
               "AllTrue[s, Abs[N[(Sin[2 x] + Cos[3 y[x]] y'[x]) /. # /. x -> 13/10, 20]] < 1/10^6 &]]");
    /* 1143: the unsatisfiable -Sqrt branch drops, the +Sqrt fits to (-1+Sqrt[4x^2-15])/2 */
    check_true("With[{s = DSolve[{y'[x] == (2 x)/(1 + 2 y[x]), y[2] == 0}, y, x]}, "
               "MatchQ[s, {__List}] && FreeQ[s, C[_]] && "
               "AllTrue[s, PossibleZeroQ[(y[x] /. #) - (-1 + Sqrt[4 x^2 - 15])/2] &]]");
    /* 1138: a negative initial value needs the -Sqrt sign Bernoulli now also emits */
    check_true("With[{s = DSolve[{y'[x] == (1 - 2 x)/y[x], y[1] == -2}, y, x]}, "
               "MatchQ[s, {__List}] && FreeQ[s, C[_]] && "
               "AllTrue[s, (N[y[1] /. #, 20] < 0) && "
               "Abs[N[(y'[x] - (1 - 2 x)/y[x]) /. # /. x -> 6/5, 20]] < 1/10^6 &]]");
}
static void t_m32_bvp_underdetermined_keeps_constant(void) {
    /* REGRESSION GUARD: an under-determined BVP (the two BCs are dependent) must KEEP the free
     * constant -- the fitter drop must not discard y == C[2] Sin[x]. */
    check_true("Not[FreeQ[DSolve[{y''[x] + y[x] == 0, y[0] == 0, y[Pi] == 0}, y, x], C[2]]]");
}
static void t_m32_root_form_ivp(void) {
    /* 1149: cubic-in-y separable IVP -> the explicit Root branch cannot be C-fit, so the implicit
     * first integral fits C = G(x0,y0) with no inversion (fully fitted, no leftover constant). */
    check_true("With[{s = DSolve[{y'[x] == (3 x^2 + 1)/(-6 y[x] + 3 y[x]^2), y[0] == 1}, y, x]}, "
               "MatchQ[s, {__List}] && FreeQ[s, C[_]]]");
}
static void t_m32_separable_implicit_and_widened(void) {
    /* 1173: Cot[t]y/(1+y) -- elementary but non-invertible -> implicit first integral */
    check_true("MatchQ[DSolve[y'[t] == (Cot[t] y[t])/(1 + y[t]), y, t], {__List}]");
    /* 1186: autonomous, non-elementary y-integral -> implicit relation carrying the unevaluated
     * Integrate (verified by the implicit-function rule). */
    check_true("MatchQ[DSolve[y'[x] == -((2 ArcTan[y[x]])/(1 + y[x]^2)), y, x], {__List}]");
}
static void t_m32_integrate_erf_variable(void) {
    /* Integrate's Gaussian->Erf recognizer emitted a literal x for EVERY variable; now it threads
     * the real integration variable (fixed the non-x-variable Bernoulli solves 1182/1190). */
    check_true("FreeQ[Integrate[E^(a^2/2), a], x] && Not[FreeQ[Integrate[E^(a^2/2), a], a]]");
    check_true("PossibleZeroQ[D[Integrate[E^(t^2/2), t], t] - E^(t^2/2)]");
    /* regression: the x-variable case is unchanged */
    check_true("Not[FreeQ[Integrate[E^(x^2/2), x], x]]");
}

/* ---- M33: §2.2.13 exact-method robustness + IVP fall-through ----
 * Implicit first integrals are verified by the implicit-function rule: for an
 * exact M + N y' == 0 the returned relation G(x,y) == C has G_x = mu M, G_y = mu N,
 * so M + N(-G_x/G_y) == 0 identically -- checked here with PossibleZeroQ. */
/* Drift fixes, 2026-10-26.
 * IVP at a basis singularity: y'' + x y' - 2 y == 0's basis carries
 * (x^2/2)^(1/4)/Sqrt[x], a removable 0 * ComplexInfinity at x = 0, and the fit
 * read the conditions as inconsistent ({} -- "no solution") since v0.461 (a literal
 * False makes a linear system inconsistent); it now evaluates the PowerExpanded
 * body there.  An integrating factor whose exponent cancels against the forcing's
 * (E^(-Cos^2) E^(-Sin^2) = 1/E) no longer spins Integrate, and Exact integrates a
 * mu(x) coefficient that only LOOKS Y-dependent (2 Tan[x] spelled with Y). */
static void t_drift_ivp_singular_basis_and_exponents(void) {
    check_true("Module[{f = y /. DSolve[{y''[x] + x y'[x] - 2 y[x] == 0, y[0] == 1, y'[0] == 0}, y, x][[1]]}, "
               "Chop[N[{f[1/2] - 5/4, f[2] - 5}, 30]] == {0, 0}]");
    check_true("Module[{f = y /. DSolve[{y''[x] + x y'[x] + 2 y[x] == 0, y[0] == 0, y'[0] == 1}, y, x][[1]]}, "
               "Chop[N[f[1] - E^(-1/2), 30]] == 0]");
    check_true("TimeConstrained[DSolve[y'[x] + 2 Cos[x] Sin[x] y[x] == E^(-Sin[x]^2), y, x], 10, $Aborted] "
               "=!= $Aborted && FreeQ[DSolve[y'[x] + 2 Cos[x] Sin[x] y[x] == E^(-Sin[x]^2), y, x], Integrate]");
    check_true("Module[{s = TimeConstrained[DSolve[y[x]^2 + y'[x] (Cos[x]^2 + Sin[2 x] y[x]) == 0, y, x], 20, $Aborted]}, "
               "Head[s] === List && Length[s] >= 1 && AllTrue[s, Chop[N[(y[x]^2 + y'[x] (Cos[x]^2 + Sin[2 x] y[x])) "
               "/. # /. {C[1] -> 2/7, x -> 3/10}, 30]] == 0 &]]");
}

static void t_m33_exact_transcendental(void) {
    /* 1201: exact with an E^(x y) coefficient -- Integrate[M,x] comes back in a Tan
     * half-angle form, so the potential is built from the OTHER coefficient (Path 2). */
    check_true("With[{G = DSolve[2 x - 2 E^(y[x] x) Sin[2 x] + E^(y[x] x) Cos[2 x] y[x] "
               "+ (-3 + E^(y[x] x) x Cos[2 x]) y'[x] == 0, y, x][[1,1,1]] /. y[x] -> Y}, "
               "PossibleZeroQ[(2 x - 2 E^(Y x) Sin[2 x] + E^(Y x) Cos[2 x] Y) "
               "+ (-3 + E^(Y x) x Cos[2 x]) (-D[G, x]/D[G, Y])]]");
    /* 1233: y' == P/Q with a NEGATIVE exponential E^(-x); cleared by the SYNTACTIC
     * denominator (Together would mis-factor E^(-x) as a spurious E^x). */
    check_true("With[{G = DSolve[y'[x] == (-E^(2 y[x]) Cos[x] + Cos[y[x]] E^(-x))/"
               "(2 E^(2 y[x]) Sin[x] - Sin[y[x]] E^(-x)), y, x][[1,1,1]] /. y[x] -> Y}, "
               "PossibleZeroQ[(E^(2 Y) Cos[x] - Cos[Y] E^(-x)) "
               "+ (2 E^(2 Y) Sin[x] - Sin[Y] E^(-x)) (-D[G, x]/D[G, Y])]]");
}
static void t_m33_exact_rational_clear(void) {
    /* 1216 (1/x,1/y poles, cleared via Together) and 1238 (y'==-P/Q polynomial):
     * cleared to an exact polynomial form -> Root-form explicit branches.  Mathilda
     * cannot differentiate a Root w.r.t. its parameter, so verify each branch lies on
     * the exact first integral F(x,y) == C (with C fixed to a generic value). */
    check_true("With[{s = DSolve[3 x + 6/y[x] + (x^2/y[x] + 3 y[x]/x) y'[x] == 0, y, x] "
               "/. C[1] -> 5}, MatchQ[s, {__List}] && AllTrue[s, Abs[N[(x^3 y[x] + 3 x^2 "
               "+ y[x]^3 - 5) /. # /. x -> 7/5, 20]] < 1/10^6 &]]");
    check_true("With[{s = DSolve[(-4 + 6 y[x] x + 2 y[x]^2)/(3 x^2 + 4 y[x] x + 3 y[x]^2) "
               "+ y'[x] == 0, y, x] /. C[1] -> 5}, MatchQ[s, {__List}] && AllTrue[s, "
               "Abs[N[(-4 x + 3 x^2 y[x] + 2 x y[x]^2 + y[x]^3 - 5) /. # /. x -> 7/5, 20]] "
               "< 1/10^6 &]]");
}
static void t_m33_exact_mu_trig(void) {
    /* 1214: exact via mu(y) = Sin y -- mu(y) is now tried even when mu(x)'s free-of
     * test mis-decides; and the implicit verify combines over a common denominator so
     * the telescoping Csc/Cot residual is not false-NEGATIVED by the numeric zero-test. */
    check_true("With[{G = DSolve[E^x + (E^x Cot[y[x]] + 2 Csc[y[x]] y[x]) y'[x] == 0, y, x]"
               "[[1,1,1]] /. y[x] -> Y}, PossibleZeroQ[E^x + "
               "(E^x Cot[Y] + 2 Csc[Y] Y) (-D[G, x]/D[G, Y])]]");
}
static void t_m33_exact_homogeneous_ivp_fallthrough(void) {
    /* 1205/1231: exact-AND-homogeneous IVPs.  Homogeneous runs first and returns a
     * transcendental log-form whose constant does not inverse-fit (Solve bubbles back);
     * dsolve_run now DECLINES that undecided IVP fit (FIT_UNDECIDED) so the cascade
     * reaches Exact, whose polynomial first integral fits the IC cleanly. */
    check_true("With[{s = DSolve[{2 x - y[x] + (-x + 2 y[x]) y'[x] == 0, y[1] == 3}, y, x]}, "
               "MatchQ[s, {__List}] && FreeQ[s, C[_]] && AllTrue[s, (Abs[N[y[1] /. #, 20] - 3] "
               "< 1/10^6) && Abs[N[(2 x - y[x] + (-x + 2 y[x]) y'[x]) /. # /. x -> 8/5, 20]] "
               "< 1/10^6 &]]");
    check_true("With[{s = DSolve[{x + y[x] + (x + 2 y[x]) y'[x] == 0, y[2] == 3}, y, x]}, "
               "MatchQ[s, {__List}] && FreeQ[s, C[_]] && AllTrue[s, Abs[N[y[2] /. #, 20] - 3] "
               "< 1/10^6 &]]");
    /* regression guard: a genuinely UNDER-determined BVP still keeps its free constant
     * (the fit SUCCEEDS with a residual C -- distinct from an undecided fit). */
    check_true("MatchQ[DSolve[{y''[x] + y[x] == 0, y[0] == 0, y[Pi] == 0}, y, x], "
               "{{y -> Function[{x}, _. C[2] Sin[x]]}}]");
}

/* ---- M4: systems of ODEs ---- */
static void t_sys_decoupled(void) {
    check_true("And @@ (PossibleZeroQ /@ ({y'[x] - x^2 y[x], z'[x] - 5 z[x]} /. "
               "DSolve[{y'[x] == x^2 y[x], z'[x] == 5 z[x]}, {y, z}, x][[1]]))");
}
static void t_sys_real_eigenvalues(void) {
    check_true("And @@ (PossibleZeroQ /@ ({y'[x] - z[x], z'[x] - y[x]} /. "
               "DSolve[{y'[x] == z[x], z'[x] == y[x]}, {y, z}, x][[1]]))");
}
static void t_sys_complex_ivp(void) {
    /* eigenvalues +-i -> real Cos/Sin form, plus initial conditions */
    check_true("And @@ (PossibleZeroQ /@ ({y'[x] - (y[x] - 2 z[x]), z'[x] - (y[x] - z[x])} /. "
               "DSolve[{y'[x] == y[x] - 2 z[x], z'[x] == y[x] - z[x], y[0] == 1, z[0] == 4}, {y, z}, x][[1]]))");
    check_true("PossibleZeroQ[((y[x] /. DSolve[{y'[x] == y[x] - 2 z[x], z'[x] == y[x] - z[x], "
               "y[0] == 1, z[0] == 4}, {y[x], z[x]}, x][[1]]) /. x -> 0) - 1]");
}
static void t_sys_constant_forcing(void) {
    check_true("And @@ (PossibleZeroQ /@ ({y'[x] - z[x], z'[x] - (-y[x] + 1)} /. "
               "DSolve[{y'[x] == z[x], z'[x] == -y[x] + 1}, {y, z}, x][[1]]))");
}

/* ---- M8: general linear systems (defective / singular / triangular) ---- */
static void t_sys_defective_singular(void) {
    /* the reported case: coupled, A={{0,0},{-1,0}} is defective (one Jordan
     * block, eigenvalue 0 doubled) AND singular.  Old eigen-only linsys and
     * DecoupleSystem both declined; matrix exponential / triangular solve it. */
    check_form("Head[DSolve[{y'[t] + 1 == 1, x'[t] + y[t] == 0}, {y[t], x[t]}, t]]", "List");
    check_true("And @@ (PossibleZeroQ /@ ({y'[x], x'[x] + y[x]} /. "
               "DSolve[{y'[x] == 0, x'[x] + y[x] == 0}, {y, x}, x][[1]]))");
}
static void t_sys_defective_nontriangular(void) {
    /* eigenvalue 2 doubled, defective, NOT triangular -> x^k e^{2x} via Jordan */
    check_true("And @@ (PossibleZeroQ /@ ({u'[x] - (u[x] - v[x]), v'[x] - (u[x] + 3 v[x])} /. "
               "DSolve[{u'[x] == u[x] - v[x], v'[x] == u[x] + 3 v[x]}, {u, v}, x][[1]]))");
}
static void t_sys_triangular_varcoeff(void) {
    /* coupled-but-triangular at variable coefficient (matrix exponential cannot
     * reach this; TriangularSystem forward-substitution does). */
    check_form("Head[DSolve[{y'[x] == y[x]/x, z'[x] == y[x]}, {y, z}, x]]", "List");
    check_true("And @@ (PossibleZeroQ /@ ({y'[x] - y[x]/x, z'[x] - y[x]} /. "
               "DSolve[{y'[x] == y[x]/x, z'[x] == y[x]}, {y, z}, x][[1]]))");
}
static void t_sys_singular_forcing(void) {
    /* singular A with forcing -> variation of parameters (subsumes -A^{-1}b,
     * which does not exist for singular A). */
    check_true("And @@ (PossibleZeroQ /@ ({y'[x] - 1, x'[x] + y[x]} /. "
               "DSolve[{y'[x] == 1, x'[x] + y[x] == 0}, {y, x}, x][[1]]))");
}
static void t_sys_triangular_ivp(void) {
    /* triangular variable-coefficient IVP: y=2x, z=x^2-1 at x=1 */
    check_true("PossibleZeroQ[(z[x] /. DSolve[{y'[x] == y[x]/x, z'[x] == y[x], "
               "y[1] == 2, z[1] == 0}, {y[x], z[x]}, x][[1]]) - (x^2 - 1)]");
}

/* ---- M11: LinearSystemVarCoeff (scalar-factor A(x)=f(x)B, genuinely coupled) ---- */
static void t_sys_varcoeff_coupled(void) {
    /* A = (1/x){{2,1},{1,2}}, eigenvalues 1,3 -> x^1, x^3 modes.  Genuinely coupled,
     * non-triangular, variable-coefficient: neither DecoupleSystem, TriangularSystem,
     * nor the constant-A LinearFirstOrderSystem reaches it. */
    check_form("Head[DSolve[{y'[x] == (2 y[x] + z[x])/x, z'[x] == (y[x] + 2 z[x])/x}, {y, z}, x]]", "List");
    check_true("And @@ (PossibleZeroQ /@ ({y'[x] - (2 y[x] + z[x])/x, z'[x] - (y[x] + 2 z[x])/x} /. "
               "DSolve[{y'[x] == (2 y[x] + z[x])/x, z'[x] == (y[x] + 2 z[x])/x}, {y, z}, x][[1]]))");
}
static void t_sys_varcoeff_complex(void) {
    /* f = x, A = x{{0,1},{-1,0}}, complex spectrum -> real Cos/Sin of tau = x^2/2 */
    check_true("And @@ (PossibleZeroQ /@ ({y'[x] - x z[x], z'[x] + x y[x]} /. "
               "DSolve[{y'[x] == x z[x], z'[x] == -x y[x]}, {y, z}, x][[1]]))");
    /* the realified body is genuinely Cos[x^2/2]/Sin[x^2/2] (no Arg/Abs leak) */
    check_true("FreeQ[DSolve[{y'[x] == x z[x], z'[x] == -x y[x]}, {y, z}, x], Arg | Abs]");
}
static void t_sys_varcoeff_forced(void) {
    /* forced: A=(1/x){{2,1},{1,2}}, b={1,0}; VoP integral produces Log[x] terms,
     * which must NOT get split into Log[Abs[x]]+I Arg[x] by the realifier. */
    check_form("Head[DSolve[{y'[x] == (2 y[x] + z[x])/x + 1, z'[x] == (y[x] + 2 z[x])/x}, {y, z}, x]]", "List");
    check_true("And @@ (PossibleZeroQ /@ ({y'[x] - ((2 y[x] + z[x])/x + 1), z'[x] - (y[x] + 2 z[x])/x} /. "
               "DSolve[{y'[x] == (2 y[x] + z[x])/x + 1, z'[x] == (y[x] + 2 z[x])/x}, {y, z}, x][[1]]))");
}
static void t_sys_varcoeff_pinned_decline(void) {
    /* pinned method entry solves the coupled varcoeff system */
    check_form("Head[DSolve`LinearSystemVarCoeff[{y'[x] == (2 y[x] + z[x])/x, "
               "z'[x] == (y[x] + 2 z[x])/x}, {y, z}, x]]", "List");
    /* declines a CONSTANT-A system (that is LinearFirstOrderSystem's job) */
    check_form("Head[DSolve`LinearSystemVarCoeff[{y'[x] == 2 y[x] + z[x], "
               "z'[x] == y[x] + 2 z[x]}, {y, z}, x]]", "DSolve`LinearSystemVarCoeff");
    /* declines a non-scalar-factor A = {{1/x, 1}, {0, 1/x}} (not f(x)*constant) */
    check_form("Head[DSolve`LinearSystemVarCoeff[{y'[x] == y[x]/x + z[x], "
               "z'[x] == z[x]/x}, {y, z}, x]]", "DSolve`LinearSystemVarCoeff");
}

/* ---- M11: Sturm-Liouville DSolve`EigenvalueProblem (pinned first cut) ---- */
/* Verify by extracting the eigenvalue and eigenfunction, substituting the family
 * index C[1]->3 and amplitude C[2]->1, and checking the ODE + both BC residuals
 * vanish (PossibleZeroQ of exact Sin/Cos at integer multiples of Pi). */
static void t_eig_dirichlet(void) {
    check_form("Head[DSolve`EigenvalueProblem[{y''[x] + w y[x] == 0, y[0] == 0, y[Pi] == 0}, y, x]]", "List");
    check_true("Module[{s = DSolve`EigenvalueProblem[{y''[x] + w y[x] == 0, y[0] == 0, y[Pi] == 0}, y, x][[1]], lam, yf}, "
        "lam = First[w /. s[[1]]] /. C[1] -> 3; yf = (y /. s[[2]]) /. {C[1] -> 3, C[2] -> 1}; "
        "PossibleZeroQ[yf''[x] + lam yf[x]] && PossibleZeroQ[yf[0]] && PossibleZeroQ[yf[Pi]]]");
    /* eigenvalue family is n^2 on [0,Pi] */
    check_true("(First[w /. DSolve`EigenvalueProblem[{y''[x] + w y[x] == 0, y[0] == 0, y[Pi] == 0}, y, x][[1,1]]] "
        "/. C[1] -> 4) === 16");
}
static void t_eig_neumann(void) {
    check_true("Module[{s = DSolve`EigenvalueProblem[{y''[x] + w y[x] == 0, y'[0] == 0, y'[Pi] == 0}, y, x][[1]], lam, yf}, "
        "lam = First[w /. s[[1]]] /. C[1] -> 3; yf = (y /. s[[2]]) /. {C[1] -> 3, C[2] -> 1}; "
        "PossibleZeroQ[yf''[x] + lam yf[x]] && PossibleZeroQ[yf'[0]] && PossibleZeroQ[yf'[Pi]]]");
}
static void t_eig_mixed(void) {
    /* Dirichlet at 0, Neumann at 1: half-integer family, eigenfunction Sin */
    check_true("Module[{s = DSolve`EigenvalueProblem[{y''[x] + w y[x] == 0, y[0] == 0, y'[1] == 0}, y, x][[1]], lam, yf}, "
        "lam = First[w /. s[[1]]] /. C[1] -> 3; yf = (y /. s[[2]]) /. {C[1] -> 3, C[2] -> 1}; "
        "PossibleZeroQ[yf''[x] + lam yf[x]] && PossibleZeroQ[yf[0]] && PossibleZeroQ[yf'[1]]]");
    /* Neumann at 0, Dirichlet at Pi: eigenfunction Cos */
    check_true("Module[{s = DSolve`EigenvalueProblem[{y''[x] + w y[x] == 0, y'[0] == 0, y[Pi] == 0}, y, x][[1]], lam, yf}, "
        "lam = First[w /. s[[1]]] /. C[1] -> 3; yf = (y /. s[[2]]) /. {C[1] -> 3, C[2] -> 1}; "
        "PossibleZeroQ[yf''[x] + lam yf[x]] && PossibleZeroQ[yf'[0]] && PossibleZeroQ[yf[Pi]]]");
}
static void t_eig_no_misfire(void) {
    /* an ordinary IVP (inhomogeneous conditions) is NOT an eigenvalue problem */
    check_form("Head[DSolve`EigenvalueProblem[{y''[x] + w y[x] == 0, y[0] == 1, y'[0] == 0}, y, x]]",
               "DSolve`EigenvalueProblem");
    /* no free eigenparameter (coefficient is the number 1, not a symbol) */
    check_form("Head[DSolve`EigenvalueProblem[{y''[x] + y[x] == 0, y[0] == 0, y[Pi] == 0}, y, x]]",
               "DSolve`EigenvalueProblem");
}

/* ---- M4: reduction of order (2nd-order missing y) ---- */
static void t_reduce_order(void) {
    check_true("PossibleZeroQ[(y''[x] - y'[x]^2) /. DSolve[y''[x] == y'[x]^2, y, x][[1]]]");
    /* two independent constants (order preserved) */
    check_true("Not[FreeQ[DSolve[y''[x] == y'[x]^2, y, x][[1]], C[2]]]");
}

/* stress helper: assert DSolve[eqn, y, x] actually solves (does not decline) and
 * that its solution back-substitutes the residual to zero.  Checking Head is
 * essential: a declined DSolve leaves [[1]] symbolic, so the residual would not
 * substitute and PossibleZeroQ would return True vacuously. */
static void check_solves(const char* eqn, const char* residual) {
    char buf[640];
    snprintf(buf, sizeof(buf), "Head[DSolve[%s, y, x]]", eqn);
    check_form(buf, "List");
    snprintf(buf, sizeof(buf),
             "PossibleZeroQ[(%s) /. DSolve[%s, y, x][[1]]]", residual, eqn);
    check_true(buf);
}

/* Pinned-method solve check for an elementary method (Kovacic): Head===List then
 * the residual back-substitutes to zero.  `residual` is the ODE lhs (== 0). */
static void check_method(const char* method, const char* eqn, const char* residual) {
    char buf[900];
    snprintf(buf, sizeof(buf), "Head[%s[%s, y, x]]", method, eqn);
    check_form(buf, "List");
    snprintf(buf, sizeof(buf), "PossibleZeroQ[(%s) /. %s[%s, y, x][[1]]]", residual, method, eqn);
    check_true(buf);
}

/* Series-solution check: extract the SeriesData body (b = y[x] /. sol) and verify
 * the ODE `ode_of_b` (written with b, D[b,x], D[b,{x,2}]) is O[x]^k.  Going through
 * the body directly is required because Derivative[k][Function[{x}, SeriesData]] is
 * not reduced by the evaluator. */
/* The residual of a truncated series is a SeriesData that vanishes to its
 * order; Normal turns that into 0 (PossibleZeroQ of the SeriesData itself is
 * False in the reference, as for any unevaluated head). */
static void check_series(const char* method, const char* eqn, const char* ode_of_b) {
    char buf[900];
    snprintf(buf, sizeof(buf), "Head[%s[%s, y, x]]", method, eqn);
    check_form(buf, "List");
    snprintf(buf, sizeof(buf),
             "PossibleZeroQ[Normal[Module[{b = y[x] /. %s[%s, y, x][[1]]}, %s]]]", method, eqn, ode_of_b);
    check_true(buf);
}

/* ---- M5: NormalForm ---- */
static void t_normalform_bessel(void) {
    /* Bessel nu=2: y'' + (1/x) y' + (1 - 4/x^2) y == 0 -> r = -1 + 15/(4 x^2), w = 1/Sqrt[x] */
    check_true("PossibleZeroQ[DSolve`NormalForm[x^2 y''[x] + x y'[x] + (x^2 - 4) y[x] == 0, y, x][[1]] "
               "- (-1 + 15/(4 x^2))]");
    check_true("PossibleZeroQ[DSolve`NormalForm[x^2 y''[x] + x y'[x] + (x^2 - 4) y[x] == 0, y, x][[2]] "
               "- 1/Sqrt[x]]");
}
static void t_normalform_const(void) {
    /* y'' + 2 y' + y == 0 -> r == 0, w == E^(-x) */
    check_true("PossibleZeroQ[DSolve`NormalForm[y''[x] + 2 y'[x] + y[x] == 0, y, x][[1]]]");
    check_true("PossibleZeroQ[DSolve`NormalForm[y''[x] + 2 y'[x] + y[x] == 0, y, x][[2]] - E^(-x)]");
}
static void t_normalform_declines(void) {
    /* not a homogeneous 2nd-order linear ODE: stays symbolic */
    check_form("Head[DSolve`NormalForm[y'[x] + y[x] == 0, y, x]]", "DSolve`NormalForm");
    check_form("Head[DSolve`NormalForm[y''[x] + y[x]^2 == 0, y, x]]", "DSolve`NormalForm");
}

/* ---- M5: Kovacic (Cases 1 & 2) ---- */
static void t_kovacic_case1_exp(void) {
    /* z'' = (1 + x^2) z -> Exp[x^2/2] family (Case 1, polynomial omega) */
    check_method("DSolve`Kovacic", "y''[x] - (1 + x^2) y[x] == 0", "D[y[x],{x,2}] - (1 + x^2) y[x]");
}
static void t_kovacic_apparent_singularity(void) {
    /* z'' = (x^2 + 3) z -> x Exp[x^2/2]: an apparent singularity (polynomial P factor) */
    check_method("DSolve`Kovacic", "y''[x] - (x^2 + 3) y[x] == 0", "D[y[x],{x,2}] - (x^2 + 3) y[x]");
}
static void t_kovacic_case1_pole(void) {
    /* z'' = (2/x^2) z -> x^2, 1/x (Case 1, order-2 pole) */
    check_method("DSolve`Kovacic", "y''[x] - (2/x^2) y[x] == 0", "D[y[x],{x,2}] - (2/x^2) y[x]");
}
static void t_kovacic_case2(void) {
    /* z'' = (x/4 + 5/(16 x^2)) z -> x^(-1/4) Exp[+-x^(3/2)/3] (Case 2, degree-2 algebraic) */
    check_method("DSolve`Kovacic", "y''[x] - (x/4 + 5/(16 x^2)) y[x] == 0",
                 "D[y[x],{x,2}] - (x/4 + 5/(16 x^2)) y[x]");
}
static void t_kovacic_auto_closed_form(void) {
    /* the automatic cascade prefers Kovacic's closed form over a series */
    check_form("FreeQ[DSolve[y''[x] - (x^2 + 3) y[x] == 0, y, x], SeriesData]", "True");
    check_form("Head[DSolve[y''[x] - (x^2 + 3) y[x] == 0, y, x]]", "List");
}
static void t_kovacic_declines(void) {
    /* Bessel is not Liouvillian: Kovacic declines (Case 2 must not false-positive) */
    check_form("Head[DSolve`Kovacic[x^2 y''[x] + x y'[x] + (x^2 - 4) y[x] == 0, y, x]]", "DSolve`Kovacic");
}

/* ---- Case 1c: apparent singularities for rational r (Legendre / Chebyshev /
 *      Gegenbauer): the classical monic-P completion over the pole exponents ---- */
static void t_kovacic_legendre1(void) {
    /* Legendre n=1: (1-x^2)y'' - 2x y' + 2y == 0 -> C[1] x + C[2](1 - x ArcTanh[x]) */
    check_method("DSolve`Kovacic", "(1 - x^2) y''[x] - 2 x y'[x] + 2 y[x] == 0",
                 "(1 - x^2) D[y[x],{x,2}] - 2 x D[y[x],x] + 2 y[x]");
}
static void t_kovacic_legendre2(void) {
    /* Legendre n=2: (1-x^2)y'' - 2x y' + 6y == 0 (first solution ∝ P_2) */
    check_method("DSolve`Kovacic", "(1 - x^2) y''[x] - 2 x y'[x] + 6 y[x] == 0",
                 "(1 - x^2) D[y[x],{x,2}] - 2 x D[y[x],x] + 6 y[x]");
}
static void t_kovacic_chebyshev2(void) {
    /* Chebyshev n=2: (1-x^2)y'' - x y' + 4y == 0 (first solution ∝ T_2) */
    check_method("DSolve`Kovacic", "(1 - x^2) y''[x] - x y'[x] + 4 y[x] == 0",
                 "(1 - x^2) D[y[x],{x,2}] - x D[y[x],x] + 4 y[x]");
}
static void t_kovacic_complex_poles(void) {
    /* poles at ±i: z'' == ((3 + 2 x^2)/(1 + x^2)^2) z -> x Sqrt[1+x^2] & Sqrt[1+x^2](1 + x ArcTan[x]) */
    check_method("DSolve`Kovacic", "y''[x] - ((3 + 2 x^2)/(1 + x^2)^2) y[x] == 0",
                 "D[y[x],{x,2}] - ((3 + 2 x^2)/(1 + x^2)^2) y[x]");
}
static void t_kovacic_legendre_auto_closed_form(void) {
    /* the automatic cascade returns Legendre's closed form, not a truncated series */
    check_form("FreeQ[DSolve[(1 - x^2) y''[x] - 2 x y'[x] + 2 y[x] == 0, y, x], SeriesData]", "True");
    check_form("Head[DSolve[(1 - x^2) y''[x] - 2 x y'[x] + 2 y[x] == 0, y, x]]", "List");
}
static void t_kovacic_case2_complex_pole_no_hang(void) {
    /* (x^3+1)y'' + x y' + y == 0: r has a complex-conjugate pole pair; no Liouvillian
     * solution.  Case 1c declines fast and the Case-2 guard skips the σ-solve that
     * used to hang, so DSolve returns (unevaluated -- the series fallback is opt-in)
     * rather than spinning.  The test passing at all is the no-hang assertion. */
    check_form("Head[DSolve[(x^3 + 1) y''[x] + x y'[x] + y[x] == 0, y, x]]", "DSolve");
}

/* ---- OperatorFactor: higher-order linear-operator factoring + DFactor ---- */
static void t_method_operfactor(void) {
    /* shifted-Euler at x=1 (pole != 0, so EulerCauchy declines): OperatorFactor's
       unique niche.  L = (D-1/(x-1))(D-2/(x-1))(D-4/(x-1)), cleared of (x-1)^3. */
    check_method("DSolve`OperatorFactor",
        "(x-1)^3 y'''[x] - 7 (x-1)^2 y''[x] + 18 (x-1) y'[x] - 18 y[x] == 0",
        "(x-1)^3 y'''[x] - 7 (x-1)^2 y''[x] + 18 (x-1) y'[x] - 18 y[x]");
    /* three arbitrary constants present (a full order-3 general solution) */
    check_true("Not[FreeQ[DSolve`OperatorFactor["
        "(x-1)^3 y'''[x] - 7 (x-1)^2 y''[x] + 18 (x-1) y'[x] - 18 y[x] == 0, y, x], C[3]]]");
}
static void t_operfactor_more(void) {
    /* constant-coefficient order 3: (D-1)(D-2)(D-3) */
    check_method("DSolve`OperatorFactor",
        "y'''[x] - 6 y''[x] + 11 y'[x] - 6 y[x] == 0",
        "y'''[x] - 6 y''[x] + 11 y'[x] - 6 y[x]");
    /* order 4: (D-1)(D-2)(D-3)(D-4) */
    check_method("DSolve`OperatorFactor",
        "y''''[x] - 10 y'''[x] + 35 y''[x] - 50 y'[x] + 24 y[x] == 0",
        "y''''[x] - 10 y'''[x] + 35 y''[x] - 50 y'[x] + 24 y[x]");
    /* resonant repeated shifted-Euler factor (secular Log term in the basis) */
    check_method("DSolve`OperatorFactor",
        "(x-1)^3 y'''[x] - 5 (x-1)^2 y''[x] + 10 (x-1) y'[x] - 10 y[x] == 0",
        "(x-1)^3 y'''[x] - 5 (x-1)^2 y''[x] + 10 (x-1) y'[x] - 10 y[x]");
}
static void t_operfactor_ivp(void) {
    check_form("Head[DSolve[{y'''[x] - 6 y''[x] + 11 y'[x] - 6 y[x] == 0, "
               "y[0]==0, y'[0]==0, y''[0]==2}, y[x], x]]", "List");
}
static void t_operfactor_declines(void) {
    /* order-3 with no rational first-order factor (Airy-type) stays symbolic */
    check_form("Head[DSolve`OperatorFactor[y'''[x] - x y[x] == 0, y[x], x]]", "DSolve`OperatorFactor");
    /* order 2 belongs to Kovacic; the n>=3 guard declines */
    check_form("Head[DSolve`OperatorFactor[y''[x] - x y[x] == 0, y[x], x]]", "DSolve`OperatorFactor");
}
static void t_dfactor(void) {
    /* factor the constant operator into three first-order factors {Dx-1,Dx-2,Dx-3} */
    check_form("Length[DSolve`DFactor[y'''[x] - 6 y''[x] + 11 y'[x] - 6 y[x] == 0, y[x], x]]", "3");
    /* reconstruct: applying the Dx-factors (innermost first, i.e. in list order) to
       a concrete test function must reproduce the operator applied to it. */
    check_true("Module[{fs = DSolve`DFactor[y'''[x] - 6 y''[x] + 11 y'[x] - 6 y[x] == 0, y[x], x], "
               "tf = Exp[x] + x^4, recon, opv}, "
               "recon = Fold[Function[{w, f}, D[w, x] + (f /. Dx -> 0) w], tf, fs]; "
               "opv = D[tf,{x,3}] - 6 D[tf,{x,2}] + 11 D[tf,x] - 6 tf; "
               "PossibleZeroQ[recon - opv]]");
}
static void t_operfactor_auto(void) {
    /* the shifted-Euler flagship solves through the automatic cascade slot */
    check_solves("(x-1)^3 y'''[x] - 7 (x-1)^2 y''[x] + 18 (x-1) y'[x] - 18 y[x] == 0",
                 "(x-1)^3 y'''[x] - 7 (x-1)^2 y''[x] + 18 (x-1) y'[x] - 18 y[x]");
}

/* ---- M5: Frobenius / PowerSeries ---- */
static void t_powerseries_ordinary(void) {
    /* pinned power series about the ordinary point 0 for y'' + y == 0 (cos/sin) */
    check_series("DSolve`PowerSeries", "y''[x] + y[x] == 0", "D[b,{x,2}] + b");
}
static void t_powerseries_auto(void) {
    /* the automatic cascade never returns a truncated series: an analytic-but-non-
     * closed-form coefficient stays unevaluated (Nasser's v0.354 report) ... */
    check_form("Head[DSolve[y''[x] + Sin[x] y[x] == 0, y, x]]", "DSolve");
    /* ... while Method -> "PowerSeries" still gives the series on request */
    check_form("Head[DSolve[y''[x] + Sin[x] y[x] == 0, y, x, Method -> \"PowerSeries\"]]", "List");
    check_true("PossibleZeroQ[Normal[Module[{b = y[x] /. DSolve[y''[x] + Sin[x] y[x] == 0, y, x, "
               "Method -> \"PowerSeries\"][[1]]}, D[b,{x,2}] + Sin[x] b]]]");
}
static void t_frobenius_regsing_distinct(void) {
    /* 4 x y'' + 2 y' + y == 0: regular singular, roots 0 & 1/2 (cos/sin of Sqrt[x]) */
    check_series("DSolve`FrobeniusSeries", "4 x y''[x] + 2 y'[x] + y[x] == 0",
                 "4 x D[b,{x,2}] + 2 D[b,x] + b");
}
static void t_frobenius_regsing_log(void) {
    /* x y'' + y' == 0: regular singular, double root 0 -> {1, Log[x]} (Log solution) */
    check_series("DSolve`FrobeniusSeries", "x y''[x] + y'[x] == 0", "x D[b,{x,2}] + D[b,x]");
    check_true("Not[FreeQ[DSolve`FrobeniusSeries[x y''[x] + y'[x] == 0, y, x], Log]]");
}
static void t_frobenius_declines_irregular(void) {
    /* essential singularity at 0: series fallback declines */
    check_form("Head[DSolve`FrobeniusSeries[y''[x] + Exp[1/x] y[x] == 0, y, x]]", "DSolve`FrobeniusSeries");
}

/* ---- 1a: FirstOrderSubstitution — y'==F(a x + b y + c) ---- */
static void t_fos_quadratic(void) {
    check_true("PossibleZeroQ[(y'[x] - (x + y[x])^2) /. "
               "DSolve[y'[x] == (x + y[x])^2, y, x][[1]]]");
    check_form("Head[DSolve[y'[x] == (x + y[x])^2, y, x]]", "List");
}
static void t_fos_shifted(void) {
    check_true("PossibleZeroQ[(y'[x] - (x + y[x] + 1)^2) /. "
               "DSolve[y'[x] == (x + y[x] + 1)^2, y, x][[1]]]");
}
static void t_fos_distinct_coeff(void) {
    /* combination 2y - x: ratio r = -1/2 recovered after a common factor cancels */
    check_true("PossibleZeroQ[(y'[x] - (2 y[x] - x)^2) /. "
               "DSolve[y'[x] == (2 y[x] - x)^2, y, x][[1]]]");
}
static void t_fos_method(void) {
    check_true("PossibleZeroQ[(y'[x] - (x + y[x])^2) /. "
               "DSolve`FirstOrderSubstitution[y'[x] == (x + y[x])^2, y, x][[1]]]");
}
static void t_lie_abaco2_similar(void) {
    /* Sqrt[x+y]: FirstOrderSubstitution/Separable cannot invert the antiderivative,
     * and the rational Lie heuristics (abaco1_simple/linear/abaco1_product) decline,
     * but abaco2_similar (Cheb-Terrab & Roche §4.3) finds the symmetry
     * [F(x), H(x)] = [1, -1] and returns the verified implicit first integral
     * x - 2 Sqrt[x+y] + 2 Log[1 + Sqrt[x+y]] == C[1] — coverage the rational-only
     * heuristics lack.  Needs init.m (the antiderivative uses a CRC table rule). */
    check_true("Head[DSolve`LieSymmetry[y'[x] == Sqrt[x + y[x]], y, x][[1,1]]] === Equal");
    check_true("Head[DSolve[y'[x] == Sqrt[x + y[x]], y[x], x][[1,1]]] === Equal");
    check_true("PossibleZeroQ[Module[{eq = DSolve[y'[x] == Sqrt[x + y[x]], y[x], x][[1,1]]}, "
               "D[eq[[1]] - eq[[2]], x] /. y'[x] -> Sqrt[x + y[x]]]]");
}
static void t_fos_stress(void) {
    char eqn[256], res[256];
    int ks[] = {1, 2}, as[] = {1, 2}, cs[] = {-1, 0, 1, 2};
    for (size_t ki = 0; ki < 2; ki++)
        for (size_t ai = 0; ai < 2; ai++)
            for (size_t ci = 0; ci < 4; ci++) {
                int k = ks[ki], a = as[ai], c = cs[ci];
                snprintf(eqn, sizeof(eqn), "y'[x] == %d (%d x + %d y[x] + %d)^2", k, a, a, c);
                snprintf(res, sizeof(res), "y'[x] - %d (%d x + %d y[x] + %d)^2", k, a, a, c);
                check_solves(eqn, res);
            }
    int ms[] = {2, 3, 4};                       /* distinct x/y coefficients, r=m */
    for (size_t mi = 0; mi < 3; mi++) {
        snprintf(eqn, sizeof(eqn), "y'[x] == (%d x + y[x])^2", ms[mi]);
        snprintf(res, sizeof(res), "y'[x] - (%d x + y[x])^2", ms[mi]);
        check_solves(eqn, res);
    }
}

/* ---- 1a: Riccati — y'==q0(x)+q1(x) y+q2(x) y^2 (linearise y=-u'/(q2 u)) ---- */
static void t_method_riccati(void) {
    /* from-spectrum r=-1,-2: q1=r1+r2=-3, q0=r1 r2=2 -> elementary (Tanh) */
    check_method("DSolve`Riccati", "y'[x] == 2 - 3 y[x] + y[x]^2",
                 "y'[x] - (2 - 3 y[x] + y[x]^2)");
}
static void t_riccati_more(void) {
    /* r=2,3 (elementary) */
    check_method("DSolve`Riccati", "y'[x] == 6 + 5 y[x] + y[x]^2",
                 "y'[x] - (6 + 5 y[x] + y[x]^2)");
    /* genuine Riccati whose linearisation is the Airy equation u''==-x u: the
     * body is an AiryAi/AiryBi ratio, verified by numeric PossibleZeroQ sampling */
    check_solves("y'[x] == y[x]^2 + x", "y'[x] - (y[x]^2 + x)");
    /* variable-coefficient q2=x: u'' - (1/x) u' + x^2 u == 0 */
    check_form("Head[DSolve[y'[x] == x + x y[x]^2, y, x]]", "List");
    /* q2==0 is linear, not Riccati: the pinned method declines (stays symbolic) */
    check_form("Head[DSolve`Riccati[y'[x] == x + y[x], y[x], x]]", "DSolve`Riccati");
}
static void t_ivp_riccati(void) {
    /* logistic-type IVP: y'==y^2-y, y[0]==1/2 -> y == 1/(1+E^x) */
    check_form("Head[DSolve[{y'[x] == y[x]^2 - y[x], y[0] == 1/2}, y, x]]", "List");
    /* value at x=0 is 1/2 (constant fitted) */
    check_true("PossibleZeroQ[((y[x] /. DSolve[{y'[x] == y[x]^2 - y[x], y[0] == 1/2}, y, x][[1]]) "
               "/. x -> 0) - 1/2]");
    /* residual back-substitutes to zero */
    check_true("PossibleZeroQ[(y'[x] - (y[x]^2 - y[x])) /. "
               "DSolve[{y'[x] == y[x]^2 - y[x], y[0] == 1/2}, y, x][[1]]]");
}

/* ---- 1d: AutonomousReduction — y''==f(y, y') missing x ---- */
static void t_auto_exp(void) {
    check_true("PossibleZeroQ[(y[x] y''[x] - y'[x]^2) /. "
               "DSolve[y[x] y''[x] == y'[x]^2, y, x][[1]]]");
    /* order preserved: a second independent constant is present */
    check_true("Not[FreeQ[DSolve[y[x] y''[x] == y'[x]^2, y, x][[1]], C[2]]]");
}
static void t_auto_power(void) {
    check_true("PossibleZeroQ[(2 y[x] y''[x] - y'[x]^2) /. "
               "DSolve[2 y[x] y''[x] == y'[x]^2, y, x][[1]]]");
}
static void t_auto_reciprocal(void) {
    check_true("PossibleZeroQ[(y[x] y''[x] - 2 y'[x]^2) /. "
               "DSolve[y[x] y''[x] == 2 y'[x]^2, y, x][[1]]]");
}
static void t_auto_method(void) {
    check_true("PossibleZeroQ[(y[x] y''[x] - y'[x]^2) /. "
               "DSolve`AutonomousReduction[y[x] y''[x] == y'[x]^2, y, x][[1]]]");
}
static void t_auto_elliptic_implicit(void) {
    /* y''==2y^3 reduces to an elliptic quadrature (non-elementary); the explicit
     * autonomous method cannot close it, but the M59 implicit companion returns the
     * inert first integral Inactive[Integrate][1/Sqrt[C[2]+y^4], y[x]] - x == C[1]
     * (verified, no spin).  (The full cascade prefers the M56 polynomial first
     * integral y'^2/12 - y^4/12 == C[1]; the pinned autonomous method gives the
     * quadrature form here.) */
    check_true("With[{s = DSolve`AutonomousReduction[y''[x] == 2 y[x]^3, y[x], x]}, "
               "Head[s] === List && Length[s] >= 1 && !FreeQ[s, Inactive[Integrate]]]");
}

/* ---- M58: AutonomousReduction lifted to any order n >= 2 ---- */

/* 3rd-order autonomous y y'''==y'y'': reduces (p=y'(y)) to a 2nd-order ODE in p(y)
 * whose solution p=Sqrt[C[1]y^2+C[2]] gives an ELEMENTARY stage-2 quadrature, so the
 * full 3-constant solution closes and back-substitutes. */
static void t_m58_order3(void) {
    check_true("With[{s = DSolve`AutonomousReduction[y[x] y'''[x] == y'[x] y''[x], y, x]}, "
               "Head[s] === List && Length[s] >= 1 && "
               "PossibleZeroQ[(y[x] y'''[x] - y'[x] y''[x]) /. s[[1]]]]");
    /* order preserved: a third independent constant is present */
    check_true("Not[FreeQ[DSolve`AutonomousReduction[y[x] y'''[x] == y'[x] y''[x], y, x][[1]], C[3]]]");
    /* automatic dispatch reaches it too */
    check_true("Head[DSolve[y[x] y'''[x] == y'[x] y''[x], y, x]] === List");
}

/* M59: a 3rd-order autonomous case whose reduced p carries a Log (2 y y'''==y')
 * has a NON-elementary stage-2 quadrature, so the implicit companion returns the
 * INERT first integral Inactive[Integrate][1/p, y[x]] - x == C[1] (no 45 s spin). */
static void t_m59_implicit_firstintegral(void) {
    check_true("With[{s = DSolve`AutonomousReduction[2 y[x] y'''[x] == y'[x], y[x], x]}, "
               "Head[s] === List && Length[s] >= 1 && !FreeQ[s, Inactive[Integrate]]]");
}
static void t_auto_stress(void) {
    char eqn[256], res[256];
    int ab[][2] = {{1, 1}, {1, 2}, {2, 1}, {1, 3}, {3, 1}};
    for (size_t i = 0; i < 5; i++) {
        int a = ab[i][0], b = ab[i][1];
        snprintf(eqn, sizeof(eqn), "%d y[x] y''[x] == %d y'[x]^2", a, b);
        snprintf(res, sizeof(res), "%d y[x] y''[x] - %d y'[x]^2", a, b);
        check_solves(eqn, res);
    }
}

/* ---- M6: first-order linear PDEs (method of characteristics) ----
 * Verified with a concrete arbitrary function (C[1][z_] :> Sin[z]) after
 * reducing the Function application, to avoid a pre-existing evaluator crash on
 * D[Function[{x,y}, ...C[1]...]][x,y]. */
static void t_pde_transport(void) {
    check_true("With[{uc = (u[t,x] /. DSolve[D[u[t,x],t] + c D[u[t,x],x] == 0, u, {t,x}][[1]]) "
               "/. C[1][z_] :> Sin[z]}, PossibleZeroQ[D[uc,t] + c D[uc,x]]]");
}
static void t_pde_forcing(void) {
    check_true("With[{uc = (u[x,y] /. DSolve[3 D[u[x,y],x] + 5 D[u[x,y],y] == x, u, {x,y}][[1]]) "
               "/. C[1][z_] :> Sin[z]}, PossibleZeroQ[3 D[uc,x] + 5 D[uc,y] - x]]");
}
static void t_pde_zeroth_order(void) {
    check_true("With[{uc = (u[x,y] /. DSolve[D[u[x,y],x] + 3 D[u[x,y],y] + u[x,y] == 1, u, {x,y}][[1]]) "
               "/. C[1][z_] :> Sin[z]}, PossibleZeroQ[D[uc,x] + 3 D[uc,y] + uc - 1]]");
}

/* ---- M6 (Phase 2): second-order constant-coefficient linear PDE (operator
 * factoring).  Verified with two distinct concrete arbitrary functions
 * (C[1] -> Sin, C[2] -> Cos/Exp) reducing the Function application. ---- */
static void t_pde2_wave(void) {
    /* wave / d'Alembert: u_tt == c^2 u_xx -> C[1][x - c t] + C[2][x + c t] */
    check_true("With[{uc = (u[t,x] /. DSolve[D[u[t,x],{t,2}] == c^2 D[u[t,x],{x,2}], u, {t,x}][[1]]) "
               "/. {C[1] -> Sin, C[2] -> Cos}}, PossibleZeroQ[D[uc,{t,2}] - c^2 D[uc,{x,2}]]]");
}
static void t_pde2_laplace(void) {
    /* elliptic: complex-characteristic form C[1][y - I x] + C[2][y + I x] */
    check_true("With[{uc = (u[x,y] /. DSolve[D[u[x,y],{x,2}] + D[u[x,y],{y,2}] == 0, u, {x,y}][[1]]) "
               "/. {C[1] -> Sin, C[2] -> Cosh}}, PossibleZeroQ[D[uc,{x,2}] + D[uc,{y,2}]]]");
}
static void t_pde2_mixed(void) {
    /* pure mixed u_xy == 0 -> C[1][x] + C[2][y] */
    check_true("With[{uc = (u[x,y] /. DSolve[D[u[x,y],x,y] == 0, u, {x,y}][[1]]) "
               "/. {C[1] -> Exp, C[2] -> Sin}}, PossibleZeroQ[D[uc,x,y]]]");
}
static void t_pde2_repeated(void) {
    /* repeated root (parabolic): (D_x - D_y)^2 u == 0 -> C[1][w] + x C[2][w] */
    check_true("With[{uc = (u[x,y] /. DSolve[D[u[x,y],{x,2}] - 2 D[u[x,y],x,y] + D[u[x,y],{y,2}] == 0, "
               "u, {x,y}][[1]]) /. {C[1] -> Exp, C[2] -> Sin}}, "
               "PossibleZeroQ[D[uc,{x,2}] - 2 D[uc,x,y] + D[uc,{y,2}]]]");
}
static void t_pde2_distinct_asymmetric(void) {
    /* distinct rational roots (-2, -1/2): 2 u_xx + 5 u_xy + 2 u_yy == 0 */
    check_true("With[{uc = (u[x,y] /. DSolve[2 D[u[x,y],{x,2}] + 5 D[u[x,y],x,y] + 2 D[u[x,y],{y,2}] == 0, "
               "u, {x,y}][[1]]) /. {C[1] -> Sin, C[2] -> Exp}}, "
               "PossibleZeroQ[2 D[uc,{x,2}] + 5 D[uc,x,y] + 2 D[uc,{y,2}]]]");
}
static void t_pde2_pinned_and_declines(void) {
    /* pinned method solves the wave equation */
    check_true("With[{uc = (u[t,x] /. DSolve`PDELinearSecondOrder[D[u[t,x],{t,2}] == 4 D[u[t,x],{x,2}], "
               "u, {t,x}][[1]]) /. {C[1] -> Sin, C[2] -> Cos}}, "
               "PossibleZeroQ[D[uc,{t,2}] - 4 D[uc,{x,2}]]]");
    /* the 2nd-order method declines a first-order PDE (head stays symbolic) */
    check_form("Head[DSolve`PDELinearSecondOrder[D[u[x,y],x] + D[u[x,y],y] == 0, u, {x,y}]]",
               "DSolve`PDELinearSecondOrder");
    /* it declines a scalar ODE too */
    check_form("Head[DSolve`PDELinearSecondOrder[y''[x] == y[x], y, x]]",
               "DSolve`PDELinearSecondOrder");
    /* a first-order PDE still solves via the auto cascade (pde1) */
    check_true("With[{uc = (u[x,y] /. DSolve[D[u[x,y],x] + 3 D[u[x,y],y] == 0, u, {x,y}][[1]]) "
               "/. C[1][z_] :> Sin[z]}, PossibleZeroQ[D[uc,x] + 3 D[uc,y]]]");
}

/* ---- M6 (Phase 2): separation of variables — DSolve`SeparationOfVariables
 * (pinned-only). Product mode u = X(v1) Y(v2), back-substitution verified. ---- */
static void t_pdesep(void) {
    /* heat equation u_t == u_xx -> product mode, residual zero */
    check_true("With[{r = DSolve`SeparationOfVariables[D[u[x,t],t] == D[u[x,t],{x,2}], u, {x,t}]}, "
               "Head[r] === List && r =!= {} && "
               "PossibleZeroQ[(D[#,t] - D[#,{x,2}]) &[u[x,t] /. r[[1]]]]]");
    /* heat with a symbolic diffusivity k */
    check_true("With[{r = DSolve`SeparationOfVariables[D[u[x,t],t] == k D[u[x,t],{x,2}], u, {x,t}]}, "
               "Head[r] === List && PossibleZeroQ[(D[#,t] - k D[#,{x,2}]) &[u[x,t] /. r[[1]]]]]");
    /* Helmholtz-type u_xx + u_yy + u == 0 (both sides 2nd order; has a u term) */
    check_true("With[{r = DSolve`SeparationOfVariables[D[u[x,y],{x,2}] + D[u[x,y],{y,2}] + u[x,y] == 0, "
               "u, {x,y}]}, PossibleZeroQ[(D[#,{x,2}] + D[#,{y,2}] + #) &[u[x,y] /. r[[1]]]]]");
    /* declines a mixed-derivative term (pde2 territory) */
    check_form("Head[DSolve`SeparationOfVariables[D[u[x,y],x,y] == 0, u, {x,y}]]",
               "DSolve`SeparationOfVariables");
    /* declines inhomogeneous forcing */
    check_form("Head[DSolve`SeparationOfVariables[D[u[x,t],t] - D[u[x,t],{x,2}] == 1, u, {x,t}]]",
               "DSolve`SeparationOfVariables");
    /* declines an ODE-in-disguise (no v2 derivative) */
    check_form("Head[DSolve`SeparationOfVariables[D[u[x,t],{x,2}] == 0, u, {x,t}]]",
               "DSolve`SeparationOfVariables");
}

/* ---- M6 (Phase 2): PDEClassify — discriminant B^2 - 4 A C of the principal part. */
static void t_pdeclassify(void) {
    check_form("PDEClassify[D[u[t,x],{t,2}] == 4 D[u[t,x],{x,2}], u, {t,x}]", "\"Hyperbolic\"");
    check_form("PDEClassify[D[u[x,y],{x,2}] + D[u[x,y],{y,2}] == 0, u, {x,y}]", "\"Elliptic\"");
    check_form("PDEClassify[D[u[x,t],t] == D[u[x,t],{x,2}], u, {x,t}]", "\"Parabolic\"");
    /* mixed term u_xy: Δ = 1 > 0 -> Hyperbolic */
    check_form("PDEClassify[D[u[x,y],x,y] == 0, u, {x,y}]", "\"Hyperbolic\"");
    /* only the principal part matters: lower-order terms do not change the type */
    check_form("PDEClassify[D[u[x,y],{x,2}] + D[u[x,y],{y,2}] + D[u[x,y],x] + u[x,y] == 0, u, {x,y}]",
               "\"Elliptic\"");
    /* mixed-type / parameter-dependent discriminant (Tricomi) stays unevaluated */
    check_form("Head[PDEClassify[y D[u[x,y],{x,2}] + D[u[x,y],{y,2}] == 0, u, {x,y}]]", "PDEClassify");
    /* a first-order PDE has no principal 2nd-order part -> unevaluated */
    check_form("Head[PDEClassify[D[u[x,y],x] + D[u[x,y],y] == 0, u, {x,y}]]", "PDEClassify");
}

/* ---- M6 (Phase 2): wave-equation IVP by d'Alembert's formula (DSolve auto +
 * pinned DSolve`WaveDAlembert).  Concrete data is fully back-substitution
 * verified; undefined data is checked at the displacement condition (the velocity
 * integral over a zero-width interval vanishes). ---- */
static void t_wave_dalembert(void) {
    /* f = Sin, g = 0, c = 2: u = (Sin[x-2t] + Sin[x+2t])/2, verified */
    check_true("With[{b = u[x,t] /. DSolve[{D[u[x,t],{t,2}] == 4 D[u[x,t],{x,2}], "
               "u[x,0] == Sin[x], Derivative[0,1][u][x,0] == 0}, u, {x,t}][[1]]}, "
               "PossibleZeroQ[D[b,{t,2}] - 4 D[b,{x,2}]] && PossibleZeroQ[(b /. t->0) - Sin[x]] "
               "&& PossibleZeroQ[D[b,t] /. t->0]]");
    /* f = 0, g = Sin, c = 1: pure velocity, verified */
    check_true("With[{b = u[x,t] /. DSolve[{D[u[x,t],{t,2}] == D[u[x,t],{x,2}], "
               "u[x,0] == 0, Derivative[0,1][u][x,0] == Sin[x]}, u, {x,t}][[1]]}, "
               "PossibleZeroQ[D[b,{t,2}] - D[b,{x,2}]] && PossibleZeroQ[b /. t->0] "
               "&& PossibleZeroQ[(D[b,t] /. t->0) - Sin[x]]]");
    /* undefined f, g (auto-dispatch): solved, and the displacement IC holds */
    check_true("With[{r = DSolve[{D[u[x,t],{t,2}] == c^2 D[u[x,t],{x,2}], u[x,0] == f[x], "
               "Derivative[0,1][u][x,0] == g[x]}, u, {x,t}]}, Head[r] === List && r =!= {} && "
               "PossibleZeroQ[((u[x,t] /. r[[1]]) /. t->0) - f[x]]]");
    /* pinned method solves the same */
    check_true("With[{b = u[x,t] /. DSolve`WaveDAlembert[{D[u[x,t],{t,2}] == D[u[x,t],{x,2}], "
               "u[x,0] == Cos[x], Derivative[0,1][u][x,0] == 0}, u, {x,t}][[1]]}, "
               "PossibleZeroQ[D[b,{t,2}] - D[b,{x,2}]] && PossibleZeroQ[(b /. t->0) - Cos[x]]]");
    /* declines an elliptic equation with 'ICs' (not a wave) */
    check_form("Head[DSolve`WaveDAlembert[{D[u[x,y],{x,2}] + D[u[x,y],{y,2}] == 0, "
               "u[x,0] == f[x], Derivative[0,1][u][x,0] == g[x]}, u, {x,y}]]",
               "DSolve`WaveDAlembert");
    /* declines the bare wave equation (no initial conditions, neq == 1) */
    check_form("Head[DSolve`WaveDAlembert[D[u[x,t],{t,2}] == c^2 D[u[x,t],{x,2}], u, {x,t}]]",
               "DSolve`WaveDAlembert");
    /* v0.6498: declines (never solves as homogeneous) a FORCED wave equation and
     * one with a higher space derivative.  These returned the homogeneous
     * d'Alembert answer -- wrong answers caught by the PDE corpus (pde-381,
     * pde-391). */
    check_form("Head[DSolve`WaveDAlembert[{D[u[x,t],{t,2}] == 4 D[u[x,t],{x,2}] + Cos[t], "
               "u[x,0] == Sin[x], Derivative[0,1][u][x,0] == Cos[x]}, u, {x,t}]]",
               "DSolve`WaveDAlembert");
    check_form("Head[DSolve`WaveDAlembert[{D[u[x,t],{t,2}] == D[u[x,t],{x,2}] + m, "
               "u[x,0] == Sin[x], Derivative[0,1][u][x,0] == 0}, u, {x,t}]]",
               "DSolve`WaveDAlembert");
    check_form("Head[DSolve`WaveDAlembert[{D[u[x,t],{t,2}] == D[u[x,t],{x,2}] - D[u[x,t],{x,4}], "
               "u[x,0] == f[x], Derivative[0,1][u][x,0] == 0}, u, {x,t}]]",
               "DSolve`WaveDAlembert");
    /* ...and DSolve as a whole returns no wrong closed form for it */
    check_true("With[{r = DSolve[{D[u[x,t],{t,2}] == 4 D[u[x,t],{x,2}] + Cos[t], u[x,0] == Sin[x], "
               "Derivative[0,1][u][x,0] == Cos[x]}, u[x,t], {x,t}]}, Head[r] === DSolve || "
               "With[{b = u[x,t] /. r[[1]]}, PossibleZeroQ[D[b,{t,2}] - 4 D[b,{x,2}] - Cos[t]]]]");
}

/* A Riccati initial-value problem at a point where the general family is
 * singular term by term (Sqrt[x] Bessel[1/4, x^2/2] at 0): the fitted constant
 * was right for x > 0 only.  Values at +-3/10 are NDSolve's. */
static void t_riccati_ivp_both_sides(void) {
    check_true("With[{f = y /. First[DSolve[{y'[t] == t^2 + y[t]^2, y[0] == 1}, y, t]]},"
               " f[0] === 1 && Abs[N[f[3/10]] - 1.43967] < 10^-5 && Abs[N[f[-3/10]] - 0.761219] < 10^-5]");
    check_true("With[{f = y /. First[DSolve[{y'[t] == t^2 + y[t]^2, y[0] == 0}, y, t]]},"
               " f[0] === 0 && Abs[N[f[3/10]] - 0.00900347] < 10^-7 && Abs[N[f[-3/10]] + 0.00900347] < 10^-7]");
    check_true("With[{f = y /. First[DSolve[{y'[x] == x^2 - y[x]^2, y[0] == 1}, y, x]]},"
               " f[0] === 1 && Abs[N[f[3/10]] - 0.777238] < 10^-5 && Abs[N[f[-3/10]] - 1.41748] < 10^-5]");
    /* a regular initial point keeps the fitted Bessel family */
    check_true("With[{f = y /. First[DSolve[{y'[t] == t^2 + y[t]^2, y[1] == 1}, y, t]]},"
               " !FreeQ[f, BesselJ] && Abs[N[f[1]] - 1] < 10^-10]");
}

/* x is linear in y: the first integral of the swapped equation is fitted to the
 * condition, where the explicit branches (C[1] + Log[x]) have no value at 0. */
static void t_inverse_orientation_ivp(void) {
    check_true("DSolve[{(2 Sin[y[x]] - x) y'[x] == Tan[y[x]], y[0] == 0}, y, x]"
               " === {{Cos[y[x]]^2 + x Sin[y[x]] == 1}}");
    check_true("DSolve[{(2 Sin[y[x]] - x) y'[x] == Tan[y[x]], y[0] == Pi/2}, y, x]"
               " === {{Cos[y[x]]^2 + x Sin[y[x]] == 0}}");
}

/* ---- M6 (Phase 2): heat-equation Cauchy problem by the heat kernel (DSolve auto
 * + pinned DSolve`HeatKernel).  The Gaussian convolution is nonelementary, so the
 * solution is the unevaluated heat-kernel integral; the kernel itself is verified
 * to solve the PDE (which the method checks internally). ---- */
static void t_heat_kernel(void) {
    /* auto-dispatch: solved (List), heat-kernel convolution present, no decline */
    check_true("With[{r = DSolve[{D[u[x,t],t] == k D[u[x,t],{x,2}], u[x,0] == f[x]}, u, {x,t}]}, "
               "Head[r] === List && r =!= {} && FreeQ[r, DSolve] && !FreeQ[r, Integrate]]");
    /* pinned method, same */
    check_true("With[{r = DSolve`HeatKernel[{D[u[x,t],t] == D[u[x,t],{x,2}], u[x,0] == f[x]}, u, {x,t}]}, "
               "Head[r] === List && FreeQ[r, DSolve] && !FreeQ[r, Integrate]]");
    /* the heat kernel (verified internally) solves the PDE */
    check_true("With[{g = 1/(2 Sqrt[Pi k t]) Exp[-(x-y)^2/(4 k t)]}, "
               "PossibleZeroQ[D[g,t] - k D[g,{x,2}]]]");
    /* declines the backward heat equation (k < 0, ill-posed) */
    /* step data closes with no convergence condition, for a symbolic and a
     * compound diffusivity too (pde-96), and is the solution at a sample point:
     * k E^(s^2 t/2 + x - 1) (1 + Erf[(s^2 t + x)/Sqrt[2 s^2 t]])/2 */
    check_true("With[{v = u[x,t] /. First[DSolve[{D[u[x,t],t] == D[u[x,t],{x,2}], u[x,0] == HeavisideTheta[x]}, u[x,t], {x,t}]]},"
               " FreeQ[v, ConditionalExpression | Integrate] &&"
               " PossibleZeroQ[v - (1 + Erf[x/(2 Sqrt[t])])/2]]");
    check_true("With[{v = u[x,t] /. First[DSolve[{D[u[x,t],t] == s^2 D[u[x,t],{x,2}]/2, u[x,0] == k Exp[x - 1] HeavisideTheta[x]},"
               " u[x,t], {x,t}, Assumptions -> k > 0]]}, FreeQ[v, ConditionalExpression | Integrate | Abs] &&"
               " Abs[N[(v - k E^(s^2 t/2 + x - 1) (1 + Erf[(s^2 t + x)/Sqrt[2 s^2 t]])/2)"
               " /. {k -> 2, s -> -3/2, t -> 1/3, x -> 1/4}, 20]] < 10^-15]");
    check_form("Head[DSolve`HeatKernel[{D[u[x,t],t] == -D[u[x,t],{x,2}], u[x,0] == f[x]}, u, {x,t}]]",
               "DSolve`HeatKernel");
    /* declines a second-order-in-time (wave) equation with one condition */
    check_form("Head[DSolve`HeatKernel[{D[u[x,t],{t,2}] == D[u[x,t],{x,2}], u[x,0] == f[x]}, u, {x,t}]]",
               "DSolve`HeatKernel");
    /* declines advection-diffusion (a u_x term is present) */
    check_form("Head[DSolve`HeatKernel[{D[u[x,t],t] == D[u[x,t],{x,2}] + D[u[x,t],x], u[x,0] == f[x]}, u, {x,t}]]",
               "DSolve`HeatKernel");
    /* v0.6498: declines a forced heat equation and one with a higher space
     * derivative -- both used to get the homogeneous heat-kernel answer. */
    check_form("Head[DSolve`HeatKernel[{D[u[x,t],t] == D[u[x,t],{x,2}] + Sin[x], u[x,0] == f[x]}, u, {x,t}]]",
               "DSolve`HeatKernel");
    check_form("Head[DSolve`HeatKernel[{D[u[x,t],t] == D[u[x,t],{x,2}] + D[u[x,t],{x,4}], u[x,0] == f[x]}, u, {x,t}]]",
               "DSolve`HeatKernel");
}

/* Pinned system + PDE method builtins: each is REPL-callable as DSolve`<Name>[...]
 * (M8 systems, M6 PDE), verified by back-substitution, and declines a wrong-shape
 * input (no silent wrong answer). */
static void t_sys_pde_pinned_methods(void) {
    /* DecoupleSystem: independent equations */
    check_true("And @@ (PossibleZeroQ /@ ({y'[x] - y[x], z'[x] - 2 z[x]} /. "
               "DSolve`DecoupleSystem[{y'[x] == y[x], z'[x] == 2 z[x]}, {y, z}, x][[1]]))");
    /* TriangularSystem: DAG (z depends on y, y independent) */
    check_true("And @@ (PossibleZeroQ /@ ({y'[x], z'[x] + y[x]} /. "
               "DSolve`TriangularSystem[{y'[x] == 0, z'[x] + y[x] == 0}, {y, z}, x][[1]]))");
    /* LinearFirstOrderSystem: coupled constant matrix -> real Cos/Sin */
    check_true("And @@ (PossibleZeroQ /@ ({y'[x] - z[x], z'[x] + y[x]} /. "
               "DSolve`LinearFirstOrderSystem[{y'[x] == z[x], z'[x] == -y[x]}, {y, z}, x][[1]]))");
    /* PDELinearFirstOrder pinned, verified via a concrete C[1] */
    check_true("With[{uc = (u[x,y] /. DSolve`PDELinearFirstOrder[D[u[x,y],x] + 3 D[u[x,y],y] "
               "+ u[x,y] == 1, u, {x,y}][[1]]) /. C[1][z_] :> Sin[z]}, "
               "PossibleZeroQ[D[uc,x] + 3 D[uc,y] + uc - 1]]");
    /* the PDE method declines a scalar ODE (head stays symbolic) */
    check_form("Head[DSolve`PDELinearFirstOrder[y'[x] == y[x], y, x]]", "DSolve`PDELinearFirstOrder");
}

/* ---- M6: first-order nonlinear PDEs — PDEQuasilinear (Lagrange) ---- */
static void t_pde_quasilinear(void) {
    /* semilinear, variable coefficients: x u_x + y u_y == u -> x C[1][y/x]. */
    check_true("With[{uc = (u[x,y] /. DSolve[x D[u[x,y],x] + y D[u[x,y],y] == u[x,y], "
               "u, {x,y}][[1]]) /. C[1][z_] :> Sin[z]}, "
               "PossibleZeroQ[x D[uc,x] + y D[uc,y] - uc]]");
    /* semilinear needing y expressed along the characteristic: u_x + x u_y == y. */
    check_true("With[{uc = (u[x,y] /. DSolve[D[u[x,y],x] + x D[u[x,y],y] == y, "
               "u, {x,y}][[1]]) /. C[1][z_] :> Sin[z]}, "
               "PossibleZeroQ[D[uc,x] + x D[uc,y] - y]]");
    /* conservation law (inviscid Burgers) is IMPLICIT: {{ G == C[1][u] }}. */
    check_true("Head[DSolve[u[x,y] D[u[x,y],x] + D[u[x,y],y] == 0, u, {x,y}][[1,1]]] === Equal");
    /* verify the implicit relation by implicit differentiation (C[1] pinned to #^2):
     * with Psi(x,y,U) = G - U^2, u_x = -Psi_x/Psi_U, u_y = -Psi_y/Psi_U. */
    check_true("Module[{rel, Psi}, "
               "rel = DSolve[u[x,y] D[u[x,y],x] + D[u[x,y],y] == 0, u, {x,y}][[1,1]] /. C[1] -> (#^2 &); "
               "Psi = (rel[[1]] - rel[[2]]) /. u[x,y] -> U; "
               "PossibleZeroQ[(U (-D[Psi,x]/D[Psi,U]) + (-D[Psi,y]/D[Psi,U])) /. U -> u[x,y]]]");
    /* pinned builtin solves a constant-coefficient linear PDE too (a superset). */
    check_true("With[{uc = (u[x,y] /. DSolve`PDEQuasilinear[D[u[x,y],x] + 2 D[u[x,y],y] == 0, "
               "u, {x,y}][[1]]) /. C[1][z_] :> Cos[z]}, PossibleZeroQ[D[uc,x] + 2 D[uc,y]]]");
    /* declines a scalar ODE */
    check_form("Head[DSolve`PDEQuasilinear[y'[x] == y[x], y, x]]", "DSolve`PDEQuasilinear");
    /* a genuinely quasilinear non-conservation form (R != 0, once declined) is
     * solved by Lagrange's method since v0.6951: an implicit relation that
     * satisfies the PDE by implicit differentiation (C[1] pinned to #^2) */
    check_true("Module[{rel, Psi}, "
               "rel = DSolve`PDEQuasilinear[u[x,y] D[u[x,y],x] + D[u[x,y],y] == u[x,y], u, {x,y}][[1,1]]"
               " /. C[1] -> (#^2 &); "
               "Psi = (rel[[1]] - rel[[2]]) /. u[x,y] -> U; "
               "PossibleZeroQ[Together[(U (-D[Psi,x]/D[Psi,U]) + (-D[Psi,y]/D[Psi,U]) - U) /. U -> u[x,y]]]]");
}

/* ---- M6: PDE Clairaut — complete integral + singular envelope ---- */
static void t_pde_clairaut(void) {
    /* u == x u_x + y u_y + u_x u_y -> complete integral C[1] C[2] + C[1] x + C[2] y. */
    check_true("With[{uc = u[x,y] /. DSolve[u[x,y] == x D[u[x,y],x] + y D[u[x,y],y] + "
               "D[u[x,y],x] D[u[x,y],y], u, {x,y}][[1]]}, "
               "PossibleZeroQ[uc - (x D[uc,x] + y D[uc,y] + D[uc,x] D[uc,y])]]");
    /* IncludeSingularSolutions adds the envelope (u = -x y); EVERY branch verifies. */
    check_true("And @@ Map[Function[br, With[{uc = u[x,y] /. br}, "
               "PossibleZeroQ[uc - (x D[uc,x] + y D[uc,y] + D[uc,x] D[uc,y])]]], "
               "DSolve[u[x,y] == x D[u[x,y],x] + y D[u[x,y],y] + D[u[x,y],x] D[u[x,y],y], "
               "u, {x,y}, IncludeSingularSolutions -> True]]");
    check_true("Length[DSolve[u[x,y] == x D[u[x,y],x] + y D[u[x,y],y] + D[u[x,y],x] D[u[x,y],y], "
               "u, {x,y}, IncludeSingularSolutions -> True]] == 2");
    /* pinned builtin with a different f (u_x^2), and declines a scalar ODE. */
    check_true("With[{uc = u[x,y] /. DSolve`PDEClairaut[u[x,y] == x D[u[x,y],x] + y D[u[x,y],y] "
               "+ D[u[x,y],x]^2, u, {x,y}][[1]]}, "
               "PossibleZeroQ[uc - (x D[uc,x] + y D[uc,y] + D[uc,x]^2)]]");
    check_form("Head[DSolve`PDEClairaut[y'[x] == y[x], y, x]]", "DSolve`PDEClairaut");
}

/* ---- M6: 2nd-order constant-coeff PDE with lower-order terms (operator
 * factoring → exponential-damped arbitrary functions) ---- */
static void t_pde2_lower_order(void) {
    /* distortionless telegraph u_tt − c² u_xx + a u_t + (a²/4) u == 0
     * → e^{−a t/2}(C[1][x+c t] + C[2][x−c t]) */
    check_true("With[{uc = (u[t,x] /. DSolve[D[u[t,x],{t,2}] == c^2 D[u[t,x],{x,2}] "
               "- a D[u[t,x],t] - (a^2/4) u[t,x], u, {t,x}][[1]]) /. {C[1] -> Sin, C[2] -> Cos}}, "
               "PossibleZeroQ[D[uc,{t,2}] - (c^2 D[uc,{x,2}] - a D[uc,t] - (a^2/4) uc)]]");
    /* pure-mixed with a lower-order term: u_xy + u_x == 0 → C[1][y] + e^{−y} C[2][x] */
    check_true("With[{uc = (u[x,y] /. DSolve[D[u[x,y],x,y] + D[u[x,y],x] == 0, u, {x,y}][[1]]) "
               "/. {C[1] -> Sin, C[2] -> Cos}}, PossibleZeroQ[D[uc,x,y] + D[uc,x]]]");
    /* a damped convection case (distinct λ, equal m): u_tt − u_xx + 2 u_t + u == 0 */
    check_true("With[{uc = (u[t,x] /. DSolve[D[u[t,x],{t,2}] - D[u[t,x],{x,2}] + 2 D[u[t,x],t] "
               "+ u[t,x] == 0, u, {t,x}][[1]]) /. {C[1] -> Sin, C[2] -> Cos}}, "
               "PossibleZeroQ[D[uc,{t,2}] - D[uc,{x,2}] + 2 D[uc,t] + uc]]");
    /* pinned builtin; regression: a principal-part-only equation is unchanged;
     * a non-factorable general telegraph declines (stays symbolic) */
    check_true("MatchQ[DSolve`PDELinearSecondOrder[D[u[t,x],{t,2}] == c^2 D[u[t,x],{x,2}] "
               "- a D[u[t,x],t] - (a^2/4) u[t,x], u, {t,x}], {{u -> _Function}}]");
    check_form("Head[DSolve[D[u[t,x],{t,2}] == D[u[t,x],{x,2}] - 3 D[u[t,x],t] - u[t,x], u, {t,x}]]",
               "DSolve");
}

/* ---- M6: Charpit's method — first-order fully nonlinear PDE, standard forms ---- */
static void t_pde_charpit(void) {
    /* Type I  F(p,q):  p^2 + q^2 == 1  (explicit, two branches, each verified) */
    check_true("And @@ Map[Function[br, With[{uc = u[x,y] /. br}, "
               "PossibleZeroQ[D[uc,x]^2 + D[uc,y]^2 - 1]]], "
               "DSolve[D[u[x,y],x]^2 + D[u[x,y],y]^2 == 1, u, {x,y}]]");
    /* Type III separable  p^2 - q^2 == x - y  (explicit) */
    check_true("With[{uc = u[x,y] /. DSolve[D[u[x,y],x]^2 - D[u[x,y],y]^2 == x - y, u, {x,y}][[1]]}, "
               "PossibleZeroQ[D[uc,x]^2 - D[uc,y]^2 - (x - y)]]");
    /* Type II  F(u,p,q):  p q == u  (implicit relation, verified by implicit diff) */
    check_true("Head[DSolve[D[u[x,y],x] D[u[x,y],y] == u[x,y], u, {x,y}][[1,1]]] === Equal");
    check_true("Module[{rel, Psi}, "
               "rel = DSolve[D[u[x,y],x] D[u[x,y],y] == u[x,y], u, {x,y}][[1,1]]; "
               "Psi = (rel[[1]] - rel[[2]]) /. u[x,y] -> U; "
               "PossibleZeroQ[((-D[Psi,x]/D[Psi,U]) (-D[Psi,y]/D[Psi,U]) - U) /. U -> u[x,y]]]");
    /* pinned builtin; declines a scalar ODE and a linear (non-Charpit) PDE */
    check_true("With[{uc = u[x,y] /. DSolve`PDECharpit[D[u[x,y],x]^2 + D[u[x,y],y]^2 == 4, u, {x,y}][[1]]}, "
               "PossibleZeroQ[D[uc,x]^2 + D[uc,y]^2 - 4]]");
    check_form("Head[DSolve`PDECharpit[y'[x] == y[x], y, x]]", "DSolve`PDECharpit");
    check_form("Head[DSolve`PDECharpit[D[u[x,y],x] + D[u[x,y],y] == 0, u, {x,y}]]",
               "DSolve`PDECharpit");
}

/* ---- DSolve is NOT HoldAll: an equation stored in a variable must solve ---- */
static void t_not_holdall(void) {
    check_true("FreeQ[Attributes[DSolve], HoldAll]");
    check_true("Module[{dseq = y'[x] + y[x] == a Sin[x]}, "
               "Head[DSolve[dseq, y, x]] === List]");
    check_true("Module[{dseq = y'[x] + y[x] == a Sin[x]}, "
               "PossibleZeroQ[(y'[x] + y[x] - a Sin[x]) /. DSolve[dseq, y, x][[1]]]]");
}

/* ---- unsupported equations stay symbolic (declined, not wrong) ---- */
static void t_declines_unsupported(void) {
    /* an irregular singular point (essential singularity at 0) is beyond the
     * series fallback and has no Liouvillian solution: DSolve stays symbolic.
     * (y'' + Sin[x] y == 0 now returns a power series — see t_powerseries_auto.) */
    check_form("Head[DSolve[y''[x] + Exp[1/x] y[x] == 0, y[x], x]]", "DSolve");
}

/* ---- M9: backfill unit + pinned-method coverage for thin methods ---- */

/* Homogeneous: was one auto-DSolve case; add a pinned-method test, two more
 * in-domain forms (y=v x separates and inverts), and an IVP. */
static void t_method_homogeneous(void) {
    check_true("PossibleZeroQ[(y'[x] - (x - y[x])/(x + y[x])) /. "
               "DSolve`Homogeneous[y'[x] == (x - y[x])/(x + y[x]), y, x][[1]]]");
}
static void t_homogeneous_more(void) {
    check_solves("y'[x] == (2 x - y[x])/(x + y[x])", "y'[x] - (2 x - y[x])/(x + y[x])");
    check_solves("y'[x] == y[x]/x + (y[x]/x)^2", "y'[x] - (y[x]/x + (y[x]/x)^2)");
}
static void t_ivp_homogeneous(void) {
    check_form("Head[DSolve[{y'[x] == (x - y[x])/(x + y[x]), y[1] == 1}, y, x]]", "List");
    check_true("PossibleZeroQ[(y'[x] - (x - y[x])/(x + y[x])) /. "
               "DSolve[{y'[x] == (x - y[x])/(x + y[x]), y[1] == 1}, y, x][[1]]]");
}

/* ReductionOfOrder: was one auto case; add a pinned-method test + two more
 * missing-y forms of the shape y'' == f(x) y'. */
static void t_method_reduce_order(void) {
    check_true("PossibleZeroQ[(y''[x] - y'[x]^2) /. "
               "DSolve`ReductionOfOrder[y''[x] == y'[x]^2, y, x][[1]]]");
    check_true("Not[FreeQ[DSolve`ReductionOfOrder[y''[x] == y'[x]^2, y, x][[1]], C[2]]]");
}
static void t_reduce_order_more(void) {
    check_method("DSolve`ReductionOfOrder", "y''[x] == y'[x]/x", "y''[x] - y'[x]/x");
    check_method("DSolve`ReductionOfOrder", "y''[x] == 2 y'[x]", "y''[x] - 2 y'[x]");
}

/* Clairaut: was general + singular; add a pinned-method test and three more
 * f(y') forms. */
static void t_method_clairaut(void) {
    check_true("PossibleZeroQ[(y[x] - x y'[x] - y'[x]^2) /. "
               "DSolve`Clairaut[y[x] == x y'[x] + y'[x]^2, y, x][[1]]]");
}
static void t_clairaut_more(void) {
    check_method("DSolve`Clairaut", "y[x] == x y'[x] + 1/y'[x]", "y[x] - x y'[x] - 1/y'[x]");
    check_method("DSolve`Clairaut", "y[x] == x y'[x] + Sqrt[1 + y'[x]^2]",
                 "y[x] - x y'[x] - Sqrt[1 + y'[x]^2]");
    check_method("DSolve`Clairaut", "y[x] == x y'[x] - Log[y'[x]]", "y[x] - x y'[x] + Log[y'[x]]");
}

/* ---- 1a: Lagrange / d'Alembert (parametric general solution) ---- */
/* Verify a parametric solution sol = {x->Function[{t},X], y->Function[{t},Y]}:
 * substitute x->X(t), y[x]->Y(t), y'[x]->Y'(t)/X'(t) into `resid` (the ODE lhs,
 * written in x, y[x], y'[x]) and require PossibleZeroQ. */
static void check_lagrange(const char* method, const char* eqn, const char* resid) {
    char buf[1200];
    snprintf(buf, sizeof(buf), "Head[%s[%s, y, x]]", method, eqn);
    check_form(buf, "List");
    snprintf(buf, sizeof(buf),
        "Module[{s = %s[%s, y, x][[1]], X, Y, yp}, "
        "X = (x /. s)[t]; Y = (y /. s)[t]; yp = D[Y,t]/D[X,t]; "
        "PossibleZeroQ[(%s) /. {Derivative[1][y][x] -> yp, y[x] -> Y, x -> X}]]",
        method, eqn, resid);
    check_true(buf);
}
static void t_method_lagrange(void) {
    /* y == 2 x y' + (y')^2 : phi=2p, psi=p^2 -> rational parametric (decidable) */
    check_lagrange("DSolve`Lagrange", "y[x] == 2 x y'[x] + (y'[x])^2",
                   "y[x] - (2 x y'[x] + (y'[x])^2)");
}
static void t_lagrange_more(void) {
    /* phi=2p, psi=p^3 */
    check_lagrange("DSolve`Lagrange", "y[x] == 2 x y'[x] + (y'[x])^3",
                   "y[x] - (2 x y'[x] + (y'[x])^3)");
    /* phi constant (=1), psi nonlinear (p^2): still Lagrange, transcendental (Log) */
    check_lagrange("DSolve`Lagrange", "y[x] == x + (y'[x])^2",
                   "y[x] - (x + (y'[x])^2)");
    /* automatic dispatch reaches it too */
    check_form("Head[DSolve[y[x] == 2 x y'[x] + (y'[x])^2, y, x]]", "List");
}
static void t_lagrange_declines(void) {
    /* Clairaut (phi==p) is owned by DSolve`Clairaut, not Lagrange */
    check_form("Head[DSolve`Lagrange[y[x] == x y'[x] + (y'[x])^2, y, x]]", "DSolve`Lagrange");
    /* genuinely linear in y' (phi const, psi affine): owned by LinearFirstOrder */
    check_form("Head[DSolve`Lagrange[y'[x] + y[x] == x, y, x]]", "DSolve`Lagrange");
    /* a parametric IVP is deferred (Lagrange never ignores the condition); the
     * implicit relation answers it, and it meets y[1] == 0 */
    check_form("With[{r = DSolve[{y[x] == 2 x y'[x] + (y'[x])^2, y[1] == 0}, y, x]}, "
               "Head[r] === List && FreeQ[r, Function] && FreeQ[r, Infinity] && "
               "TrueQ[r[[1, 1]] /. {y[x] -> 0, x -> 1}]]", "True");
}
static void t_lagrange_singular(void) {
    /* y == x (y')^2 + (y')^3: phi(p)=p^2, roots of phi(p)=p are p=0,1 -> singular
     * lines y=0 and y=x+1, emitted alongside the parametric general branch. */
    check_true("Length[DSolve[y[x] == x (y'[x])^2 + (y'[x])^3, y, x, "
               "IncludeSingularSolutions -> True]] == 3");
    check_true("Module[{sing = Select[DSolve[y[x] == x (y'[x])^2 + (y'[x])^3, y, x, "
               "IncludeSingularSolutions -> True], Length[#] == 1 &]}, "
               "Length[sing] == 2 && And @@ (PossibleZeroQ /@ "
               "((y[x] - (x (y'[x])^2 + (y'[x])^3)) /. sing))]");
    /* default (no option): general parametric branch only */
    check_true("Length[DSolve[y[x] == x (y'[x])^2 + (y'[x])^3, y, x]] == 1");
}

/* ParametricQuadrature: x or y missing, not solvable for y' (parametric answer). */
static void t_paramquad(void) {
    check_lagrange("DSolve`ParametricQuadrature", "Sin[y'[x]] + y'[x] == x",
                   "Sin[y'[x]] + y'[x] - x");
    check_lagrange("DSolve`ParametricQuadrature", "y'[x]^3 - a x y'[x] + x^3 == 0",   /* p = t x */
                   "y'[x]^3 - a x y'[x] + x^3");
    check_lagrange("DSolve`ParametricQuadrature", "E^(y'[x] - y[x]) - y'[x]^2 + 1 == 0",  /* x-free */
                   "E^(y'[x] - y[x]) - y'[x]^2 + 1");
    /* automatic dispatch reaches it */
    check_form("Head[DSolve[Log[y'[x]] + x y'[x] + a == 0, y, x]]", "List");
    /* both variables present: not this method */
    check_form("Head[DSolve`ParametricQuadrature[y'[x]^3 == x + y[x], y, x]]",
               "DSolve`ParametricQuadrature");
}
/* NthAlgebraic binomial-separable form y'^n == A(x) B(y), non-elementary y-integral:
 * the n first integrals, verified by the implicit-function rule. */
static void t_nth_algebraic_binomial(void) {
    check_true("Length[DSolve[y'[x]^3 + f[x] (y[x] - a)^2 (y[x] - b)^2 == 0, y, x]] == 3");
    check_true("Length[DSolve[y'[x]^4 == (y[x] - a)^3 (y[x] - b)^2, y, x]] == 4");
    check_true("Module[{r = DSolve[y'[x]^4 == (y[x] - a)^3 (y[x] - b)^2, y, x]}, "
               "And @@ (PossibleZeroQ[(y'[x]^4 - (y[x] - a)^3 (y[x] - b)^2) /. "
               "Derivative[1][y][x] -> (-D[#[[1, 1]] /. y[x] -> Y, x]/D[#[[1, 1]] /. y[x] -> Y, Y] /. Y -> y[x])] & /@ r)]");
}
/* Clairaut in a transcendental spelling: y - x y' only enters through F(y - x y', y'). */
static void t_clairaut_shift(void) {
    check_method("DSolve`Clairaut", "(1 + y'[x]^2) Sin[x y'[x] - y[x]]^2 == 1",
                 "(1 + y'[x]^2) Sin[x y'[x] - y[x]]^2 - 1");
}
/* SolvableForX's automatic slot: a linear induced y(p) ODE. */
static void t_solvableforx_linear(void) {
    check_form("Head[DSolve[y[x]^2 y'[x]^3 - x y'[x] + y[x] == 0, y, x]]", "List");
    check_lagrange("DSolve`SolvableForX", "y[x]^2 y'[x]^3 - x y'[x] + y[x] == 0",
                   "y[x]^2 y'[x]^3 - x y'[x] + y[x]");
}

/* PowerSeries: was ordinary + auto; add two more ordinary-point forms. */
static void t_powerseries_more(void) {
    check_series("DSolve`PowerSeries", "y''[x] + x y'[x] + y[x] == 0",
                 "D[b,{x,2}] + x D[b,x] + b");
    check_series("DSolve`PowerSeries", "y''[x] - x y[x] == 0", "D[b,{x,2}] - x b");
}

/* Homogeneous now inverts the pure-log (algebraic) family via exponentiation:
 * the exponentiated relation is algebraic and Solve returns Root branches (see
 * dsolve_homogeneous.c homog_exp_log_invert).  The transcendental (ArcTan) family
 * still declines — it has no explicit inverse. */
static void t_homogeneous_algebraic(void) {
    check_method("DSolve`Homogeneous", "y'[x] == (x + 2 y[x])/(2 x + y[x])",
                 "y'[x] - (x + 2 y[x])/(2 x + y[x])");
    check_method("DSolve`Homogeneous", "y'[x] == (2 x + y[x])/(x + 2 y[x])",
                 "y'[x] - (2 x + y[x])/(x + 2 y[x])");
    /* the transcendental case (x+y)/(x-y) has no explicit inverse; it is returned
     * as an implicit first integral instead of declining — see t_homogeneous_implicit. */
}

/* ReductionOfOrder now accepts a correct-but-unsimplified antiderivative (its
 * D[yint]-p guard falls back to PossibleZeroQ), so the autonomous a+b(y')^2 and
 * the Riccati-in-p c x (y')^2 families solve. */
static void t_reduce_order_riccati(void) {
    check_method("DSolve`ReductionOfOrder", "y''[x] == 1 + y'[x]^2", "y''[x] - 1 - y'[x]^2");
    check_method("DSolve`ReductionOfOrder", "y''[x] == -2 x y'[x]^2", "y''[x] + 2 x y'[x]^2");
}

/* The transcendental (ArcTan log-spiral) homogeneous family has no explicit
 * inverse and is returned as the implicit first integral G(x,y[x]) == C[1] (an
 * Equal, not a y[x] -> rule).  Verify by implicit differentiation: from
 * d/dx[G == C] the ODE forces G_x + G_y y'[x] == 0, so substituting the ODE RHS
 * for y'[x] must vanish. */
static void check_implicit(const char* rhs) {
    char buf[768];
    snprintf(buf, sizeof(buf), "Head[DSolve[y'[x] == %s, y, x][[1,1]]] === Equal", rhs);
    check_true(buf);
    snprintf(buf, sizeof(buf),
        "PossibleZeroQ[Module[{eq = DSolve[y'[x] == %s, y, x][[1,1]]}, "
        "D[eq[[1]] - eq[[2]], x] /. y'[x] -> (%s)]]", rhs, rhs);
    check_true(buf);
}
/* Like check_implicit but for a PINNED method: method[y'==rhs,y,x] returns the
 * implicit first integral {{G==C[1]}}; verify by implicit differentiation. */
static void check_pinned_implicit(const char* method, const char* rhs) {
    char buf[900];
    snprintf(buf, sizeof(buf), "Head[%s[y'[x] == %s, y, x][[1,1]]] === Equal", method, rhs);
    check_true(buf);
    snprintf(buf, sizeof(buf),
        "PossibleZeroQ[Module[{eq = %s[y'[x] == %s, y, x][[1,1]]}, "
        "D[eq[[1]] - eq[[2]], x] /. y'[x] -> (%s)]]", method, rhs, rhs);
    check_true(buf);
}
static void t_homogeneous_implicit(void) {
    check_implicit("(x + y[x])/(x - y[x])");
    check_implicit("(x + y[x])/(2 x + y[x])");
    check_implicit("(3 x + y[x])/(x + 2 y[x])");
    /* IVP fits the constant: the relation passes through (1, 0) */
    check_true("PossibleZeroQ[Module[{eq = DSolve[{y'[x] == (x + y[x])/(x - y[x]), y[1] == 0}, "
               "y, x][[1,1]]}, (eq[[1]] - eq[[2]]) /. {x -> 1, y[x] -> 0}]]");
    /* the pinned method also returns the implicit form when no explicit inverse exists */
    check_true("Head[DSolve`Homogeneous[y'[x] == (x + y[x])/(x - y[x]), y, x][[1,1]]] === Equal");
}

/* ---- 1a: Chini / Abel (implicit first integral, reducible-to-autonomous) ---- */
static void t_method_chini(void) {
    /* f=x^2, n=3, B=0, C=1 -> u'=u^3+1, u = x y ; implicit first integral */
    check_implicit("x^2 y[x]^3 - y[x]/x + 1/x");
    check_true("Head[DSolve`Chini[y'[x] == x^2 y[x]^3 - y[x]/x + 1/x, y, x][[1,1]]] === Equal");
}
/* Issue #137: a LOCALLY constant reduced coefficient.  With h = 1/Sqrt[x^2] the
 * reduction gives C = x/Sqrt[x^2] (a sign); integrating 1/(u^3 + C) in u with
 * that C in place let the integrator fold a factor x into the Log (constant in
 * u, not in x), leaving a residual of -1/(6x).  Both reductions, auto + pinned. */
static void t_chini_locally_constant_coef(void) {
    check_implicit("x^2 y[x]^3 - y[x]/x + 1/Sqrt[x^2]");
    check_implicit("x^2 y[x]^3 - y[x]/x - 1/Sqrt[x^2]");
    check_pinned_implicit("DSolve`Chini", "x^2 y[x]^3 - y[x]/x + 1/Sqrt[x^2]");
    /* reduction (b): c = R/P = -x/Sqrt[x^2] */
    check_pinned_implicit("DSolve`Chini", "x E^(2 x) y[x]^3 - y[x] - Sqrt[x^2] E^-x");
}
static void t_chini_more(void) {
    /* n=4: f=x^3 -> f^(1/3)=x, u'=u^4+1 */
    check_implicit("x^3 y[x]^4 - y[x]/x + 1/x");
    /* radical reduction (f=x, n=3 -> Sqrt[x]) still verifies */
    check_implicit("x y[x]^3 - (1/(2 x)) y[x] + 1/Sqrt[x]");
    /* declines: non-reducible (h not matched), and Riccati n=2 */
    check_form("Head[DSolve`Chini[y'[x] == x y[x]^3 + y[x] + x, y, x]]", "DSolve`Chini");
    check_form("Head[DSolve`Chini[y'[x] == y[x]^2 + x, y, x]]", "DSolve`Chini");
}
static void t_method_abel(void) {
    /* the f=x^2 Chini above, shifted by z = y + 1, introduces the y^2 term */
    check_implicit("x^2 y[x]^3 + 3 x^2 y[x]^2 + (3 x^2 - 1/x) y[x] + x^2");
    check_true("Head[DSolve`Abel[y'[x] == x^2 y[x]^3 + 3 x^2 y[x]^2 + (3 x^2 - 1/x) y[x] + x^2, "
               "y, x][[1,1]]] === Equal");
    /* Abel declines a Chini (f2 == 0) — DSolve`Chini owns that */
    check_form("Head[DSolve`Abel[y'[x] == x^2 y[x]^3 - y[x]/x + 1/x, y, x]]", "DSolve`Abel");
}

/* ---- 1a: Lie point-symmetry (heuristic; M10 L1: abaco1_simple) ---- */
/* Like check_implicit but pins DSolve`LieSymmetry: the abaco1_simple ansatze
 * overlap linear/separable, which the automatic cascade claims first, so the
 * method must be exercised through its own builtin. */
static void check_lie_implicit(const char* rhs) {
    char buf[768];
    snprintf(buf, sizeof(buf),
             "Head[DSolve`LieSymmetry[y'[x] == %s, y, x][[1,1]]] === Equal", rhs);
    check_true(buf);
    snprintf(buf, sizeof(buf),
        "PossibleZeroQ[Module[{eq = DSolve`LieSymmetry[y'[x] == %s, y, x][[1,1]]}, "
        "D[eq[[1]] - eq[[2]], x] /. y'[x] -> (%s)]]", rhs, rhs);
    check_true(buf);
}
static void t_method_lie(void) {
    /* case A (linear): xi=0, eta=Exp[Integrate[omega_y, x]] */
    check_lie_implicit("y[x]/x + x");
    /* case B/C (separable): omega_x/omega or omega_y/omega free of the other var */
    check_lie_implicit("x y[x]^2");
    /* another linear, non-elementary-looking integrating factor Exp[-x^2] */
    check_lie_implicit("2 x y[x] + x");
    /* alias resolves to the same method */
    check_true("Head[DSolve`LieGroup[y'[x] == y[x]/x + x, y, x][[1,1]]] === Equal");
}
static void t_lie_declines(void) {
    /* Riccati y' == y^2 + x has no abaco1_simple / affine symmetry: the method
     * declines (no wrong answer, head stays symbolic). */
    check_form("Head[DSolve`LieSymmetry[y'[x] == y[x]^2 + x, y, x]]", "DSolve`LieSymmetry");
}
/* Regression: an omega carrying an UNDEFINED function of both variables used to hang
 * the quadrature heuristics (the classifier / free-of / zero-test ops balloon on the
 * transcendental derivatives of an arbitrary function).  It must now decline promptly:
 * the rational/algebraic ansatze are skipped, abaco2_unique_* reads the symmetry off
 * R = M_y/M_x but the Lie quadrature is non-elementary, so the whole method declines
 * with no inert head.  (If this regresses it HANGS — a ctest timeout catches it.) */
static void t_lie_undefined_function_declines(void) {
    /* user-reported form: no elementary [G(y),F(x)] symmetry -> declines */
    check_form("Head[DSolve`LieSymmetry[y'[x] == Tan[ArcTan[y[x]] + F[x^2 + y[x]^2]], "
               "y, x]]", "DSolve`LieSymmetry");
    /* Cheb-Terrab & Roche Eq 70: symmetry [y,-x] exists but its quadrature
     * int 1/(a^2 - sin a) da is non-elementary, so the method declines (no inert
     * integral head), matching the documented arbitrary-function policy */
    check_form("Head[DSolve`LieSymmetry[y'[x] == -Tan[ArcTan[x/y[x]] + H[x^2 + y[x]^2]], "
               "y, x]]", "DSolve`LieSymmetry");
    /* full cascade also declines cleanly (head stays DSolve) */
    check_form("Head[DSolve[y'[x] == Tan[ArcTan[y[x]] + F[x^2 + y[x]^2]], y[x], x]]",
               "DSolve");
}
/* L2 `linear` heuristic (affine symmetry): the linear-coefficients class
 * y' == (a1 x + b1 y + c1)/(a2 x + b2 y + c2).  The deterministic
 * DSolve`LinearCoefficients (M9) now claims this class in the AUTOMATIC cascade
 * with an explicit (Root-form) solution, so exercise Lie's `linear` heuristic
 * through its pinned builtin, which returns the implicit first integral. */
static void t_lie_linear_coefficients(void) {
    check_pinned_implicit("DSolve`LieSymmetry", "(x + 2 y[x] - 4)/(2 x + y[x] - 5)");
    check_pinned_implicit("DSolve`LieSymmetry", "(2 x + 3 y[x] - 1)/(3 x + 2 y[x] + 2)");
}
/* L3 `bivariate` heuristic: a genuinely degree-2 polynomial symmetry
 * (xi = x^2, eta = x y) where NO affine (`linear`) or one-variable
 * (`abaco1_simple`) symmetry exists, so `bivariate` is the ONLY heuristic that
 * can solve these — not a vacuous pass through an earlier one.  (Verified in the
 * REPL: the degree-1 determining NullSpace is trivial and every abaco1_simple
 * ratio depends on both x and y.)  Both ODEs are members of the family
 * omega = y/x + A(y/x)/x, whose symmetry is (x^2, x y). */
static void t_lie_bivariate(void) {
    check_pinned_implicit("DSolve`LieSymmetry", "-1/x + y[x]/x + y[x]^2/x^3");
    check_pinned_implicit("DSolve`LieSymmetry", "y[x]/x^2 + y[x]/x + y[x]^2/x^3");
    /* alias resolves to the same method on a bivariate-only ODE */
    check_true("Head[DSolve`LieGroup[y'[x] == -1/x + y[x]/x + y[x]^2/x^3, y, x]"
               "[[1,1]]] === Equal");
}
/* `abaco1_product` (Cheb-Terrab & Roche 1998, §4.1): the symmetry [F(x) G(y), 0]
 * (and its inverse [0, F(x) G(y)]) — a rational-but-non-polynomial infinitesimal
 * (here xi = y/x) that the polynomial `linear`/`bivariate` ansatze miss.  These are
 * members of the invariant family omega = f_x/(g(y) f(x) + J(y)); the inhomogeneous
 * J(y) breaks the scaling symmetry so `abaco1_simple`/`linear`/`bivariate` all
 * decline (verified in the REPL: the full cascade returns unevaluated on each), and
 * abaco1_product — last in the chain — is the only heuristic that solves them. */
static void t_lie_abaco1_product(void) {
    /* direct [F(x) G(y), 0]: xi = y/x, omega = 2 x y/(x^2 + P(y)) from f = x^2/2,
     * g = 1/y (symmetry is independent of the invariant family's J(y)).  The chosen
     * y^4 forms of P admit NO polynomial symmetry of degree <= 3 and no one-variable
     * symmetry (verified in the REPL: deg-1/2/3 determining NullSpace empty, every
     * abaco1_simple ratio depends on both x and y), so `linear`/`bivariate`/
     * `abaco1_simple` all decline and abaco1_product is the only heuristic that
     * solves them. */
    check_pinned_implicit("DSolve`LieSymmetry", "2 x y[x]/(x^2 + 2 y[x]^4 + 2)");
    check_pinned_implicit("DSolve`LieSymmetry", "2 x y[x]/(x^2 + 2 y[x]^4 - 3)");
    /* inverse pattern [0, F(x) G(y)] via the inverse ODE (also fully isolating) */
    check_pinned_implicit("DSolve`LieSymmetry", "(y[x]^2 + 2 x^4 + 2)/(2 x y[x])");
    /* alias resolves to the same method */
    check_true("Head[DSolve`LieGroup[y'[x] == 2 x y[x]/(x^2 + 2 y[x]^4 + 2), y, x]"
               "[[1,1]]] === Equal");
}
/* `function_sum` (Cheb-Terrab & Roche §4.2): the additive symmetry [F(x)+G(y), 0].
 * These omega are members of the §4.2 invariant family (F=1/x, G=y with J=0 and J=1/y),
 * whose 1/omega is transcendental (Log) so every rational Lie heuristic
 * (abaco1_simple/linear/abaco1_product) declines and function_sum is the first (and
 * only) to solve them — verified in the REPL via per-heuristic attribution, so the pass
 * is not vacuous.  The classifying quantity is the *rational* factor
 * omega.d^2/dx^2(1/omega) = F''/(F+G); the leading omega cancels the transcendental
 * part.  Verified by implicit differentiation.  (The F=1/x^2 ArcTan member also solves
 * and verifies in the REPL but its verify is ~7 s, so it is omitted from the suites.) */
static void t_lie_function_sum(void) {
    check_pinned_implicit("DSolve`LieSymmetry",
        "(x y[x]^3)/(-1 + x y[x] + x^2 y[x]^2 - 2 Log[1 + x y[x]] "
        "- 2 x y[x] Log[1 + x y[x]])");
    check_pinned_implicit("DSolve`LieSymmetry",
        "(x y[x]^3)/(-1 + y[x]^2 + x y[x]^3 + x y[x] + x^2 y[x]^2 "
        "- 2 Log[1 + x y[x]] - 2 x y[x] Log[1 + x y[x]])");
    /* alias resolves to the same method */
    check_true("Head[DSolve`LieGroup[y'[x] == (x y[x]^3)/(-1 + x y[x] + x^2 y[x]^2 "
               "- 2 Log[1 + x y[x]] - 2 x y[x] Log[1 + x y[x]]), y, x][[1,1]]] === Equal");
}
/* `abaco2_unique_unknown` (Cheb-Terrab & Roche §4.4.1): the symmetries [F(x),G(y)] /
 * [G(y),F(x)], found from a non-integer power (here (x^2+y^2)^p) of both variables in
 * omega.  For omega = (x/y)(x^2+y^2)^p the mapping M = (x^2+y^2)^p gives R = M_y/M_x =
 * y/x (the p and the power cancel), x-factor 1/x, and the symmetry [1/x, -1/y].  The
 * irrational omega makes every rational heuristic decline; abaco2_similar declines too
 * (verified via attribution: abaco2_unique_unknown fires), so the pass is not vacuous.
 * Verified by implicit differentiation. */
static void t_lie_abaco2_unique_unknown(void) {
    check_pinned_implicit("DSolve`LieSymmetry", "(x/y[x]) (x^2 + y[x]^2)^(1/3)");
    check_pinned_implicit("DSolve`LieSymmetry", "(x/y[x]) Sqrt[x^2 + y[x]^2]");
    check_pinned_implicit("DSolve`LieSymmetry", "(x/y[x]) (2 x^2 + y[x]^2)^(1/3)");
    /* alias resolves to the same method */
    check_true("Head[DSolve`LieGroup[y'[x] == (x/y[x]) (x^2 + y[x]^2)^(1/3), y, x]"
               "[[1,1]]] === Equal");
}
/* `abaco2_unique_unknown` §4.4.1 "differential invariant of order zero" extension
 * (Cheb-Terrab & Roche Eqs 73-81): the order-zero candidates [-R,1] / [1,-R] / [1,-1/R]
 * built directly from R = M_y/M_x without a separability test.  Kamke's first order
 * ODE 433, (x y' + y + 2x)^2 == 4(x y + x^2 + a), has the mapping M = Sqrt[x y + x^2 + a]
 * whose ratio R = x/(2x+y) does NOT separate by product, so only the order-zero
 * candidate [1, -R] finds the symmetry -> first integral x - Sqrt[x^2 + x y + a] == C[1]
 * (verified by implicit differentiation on the isolated y'-branch). */
static void t_lie_abaco2_order_zero(void) {
    check_pinned_implicit("DSolve`LieSymmetry",
        "(-y[x] - 2 x + 2 Sqrt[x y[x] + x^2 + 1])/x");
    check_pinned_implicit("DSolve`LieSymmetry",
        "(-y[x] - 2 x - 2 Sqrt[x y[x] + x^2 + 1])/x");   /* the other branch */
}
/* `chi` (Cheb-Terrab, Duarte & da Mota, CPC 101 1997, 5th algorithm): the
 * eta = xi omega + chi reformulation, with chi from a rich-basis (transcendental atoms
 * of omega) determining system — the one heuristic whose chi may be a genuine
 * transcendental beyond `bivariate`'s polynomial reach.  Kamke's first order ODE 357,
 * x y' ln(x) sin(y) + cos(y)(1 - x cos(y)) == 0, has the symmetry
 * [0, cos(y)^2/(ln(x) sin(y))] -> first integral -x + Log[x] Sec[y[x]] == C[1] (which
 * no earlier heuristic finds: omega is trig, so the rational/algebraic ansatze are
 * skipped and there is no [F(x),G(y)] kernel).  Verified by implicit differentiation. */
static void t_lie_chi(void) {
    check_pinned_implicit("DSolve`LieSymmetry",
        "-Cos[y[x]] (1 - x Cos[y[x]])/(x Log[x] Sin[y[x]])");
    /* alias resolves to the same method */
    check_true("Head[DSolve`LieGroup[y'[x] == -Cos[y[x]] (1 - x Cos[y[x]])/"
               "(x Log[x] Sin[y[x]]), y, x][[1,1]]] === Equal");
}
/* Chini reduction (b): linear-term removal y = e^(int g) w -> separable, for the
 * sub-class where reduction (a) (B,C constant) fails.  y' == x E^(2x) y^3 - y -
 * x E^-x -> w' == x(w^3 - 1) via y = E^-x w; implicit first integral. */
static void t_chini_linremoval(void) {
    check_implicit("-x Exp[-x] - y[x] + x Exp[2 x] y[x]^3");
    check_true("Head[DSolve`Chini[y'[x] == -x Exp[-x] - y[x] + x Exp[2 x] y[x]^3, "
               "y, x][[1,1]]] === Equal");
    /* the pure-Bernoulli variant with the E^(2x) coefficient (previously mis-
     * classified by the pre-simplify guard) now solves */
    check_form("Head[DSolve[y'[x] == x Exp[2 x] y[x]^3 - y[x], y, x]]", "List");
}
/* Exact via mu = x^a y^b integrating factor (constant exponents): the equation
 * (x y - 2 x) y' == y - y^2 + 3 x^2 y^3 is exact under mu = x^-2 y^-3. */
static void t_exact_xayb(void) {
    check_form("Head[DSolve[(x y[x] - 2 x) y'[x] == y[x] - y[x]^2 + 3 x^2 y[x]^3, y, x]]", "List");
    /* Function-form solve so y'[x] is rewritten; residual back-substitutes to 0 */
    check_true("PossibleZeroQ[((x y[x] - 2 x) y'[x] - (y[x] - y[x]^2 + 3 x^2 y[x]^3)) /. "
               "DSolve[(x y[x] - 2 x) y'[x] == y[x] - y[x]^2 + 3 x^2 y[x]^3, y, x][[1]]]");
    check_form("Head[DSolve`Exact[(x y[x] - 2 x) y'[x] == y[x] - y[x]^2 + 3 x^2 y[x]^3, y, x]]", "List");
    /* a non-x^a y^b equation: the exact method now finds the integrating
     * factor 1/Sqrt[y^4+1], giving the implicit solution
     * -x + Integrate[1/Sqrt[y^4+1], y] == C[1] (an EllipticF).  What matters is
     * that no WRONG answer comes back: the y-derivative of the implicit
     * relation's y-part must be exactly 1/Sqrt[y^4+1]. */
    check_true("Module[{e = DSolve`Exact[y'[x] == Sqrt[y[x]^4 + 1], y, x][[1, 1]], g, u}, "
               "g = (e[[1]] /. y[x] -> u) + x; "
               "FreeQ[g, x] && PossibleZeroQ[D[g, u] - 1/Sqrt[u^4 + 1]]]");
}

/* ---- M9: SymPy deterministic parity gaps ---- */

/* Every branch of a (possibly multi-branch) result back-substitutes to zero.
 * The second DSolve argument is `y` (Function form) so y'[x] substitutes too. */
static void check_all_branches(const char* call, const char* resid) {
    char buf[1024];
    snprintf(buf, sizeof(buf), "Head[%s] === List", call);
    check_true(buf);                                /* non-vacuous: it actually solved */
    snprintf(buf, sizeof(buf),
             "And @@ Map[PossibleZeroQ[(%s) /. #] &, %s]", resid, call);
    check_true(buf);
}

/* Factorable: (y'-y)(y'+y)==0 splits into y'==y and y'==-y. */
static void t_method_factorable(void) {
    check_all_branches(
        "DSolve`Factorable[(y'[x] - y[x]) (y'[x] + y[x]) == 0, y, x]",
        "(y'[x] - y[x]) (y'[x] + y[x])");
    /* automatic cascade claims it too (Factorable runs at the front) */
    check_all_branches(
        "DSolve[(y'[x] - y[x]) (y'[x] + y[x]) == 0, y, x]",
        "(y'[x] - y[x]) (y'[x] + y[x])");
}
static void t_factorable_more(void) {
    /* three linear factors, distinct spectra */
    check_all_branches(
        "DSolve`Factorable[(y'[x] - y[x]) (y'[x] - 2 y[x]) (y'[x] + y[x]) == 0, y, x]",
        "(y'[x] - y[x]) (y'[x] - 2 y[x]) (y'[x] + y[x])");
    /* a product mixing a linear-inhomogeneous factor */
    check_all_branches(
        "DSolve`Factorable[(y'[x] - x) (y'[x] + y[x]) == 0, y, x]",
        "(y'[x] - x) (y'[x] + y[x])");
}
static void t_factorable_declines(void) {
    /* irreducible (a single differential factor) — Factorable declines */
    check_form("Head[DSolve`Factorable[y'[x] + y[x] == 0, y, x]]", "DSolve`Factorable");
    /* a Sqrt[y] coefficient is non-polynomial in the funcapps: declines, no hang */
    check_form("Head[DSolve`Factorable[y'[x] == 2 Sqrt[y[x]], y, x]]", "DSolve`Factorable");
    /* a pure-function factor (y itself) is not a differential factor: p p' == p^2/y
     * has one genuine factor, so Factorable declines (AutonomousReduction owns it) */
    check_form("Head[DSolve`Factorable[p[y] p'[y] == p[y]^2/y, p, y]]", "DSolve`Factorable");
}

/* NthAlgebraic: algebraic of degree >= 2 in the top derivative. */
static void t_method_nth_algebraic(void) {
    /* (y')^2 == 4 y  ->  y == (x + C)^2 (two sign branches) */
    check_all_branches(
        "DSolve`NthAlgebraic[(y'[x])^2 == 4 y[x], y, x]",
        "(y'[x])^2 - 4 y[x]");
}
static void t_nth_algebraic_more(void) {
    /* branches free of y integrate directly (Quadrature): (y')^2 == 2
     * -> y' == +/- Sqrt[2] -> y == +/- Sqrt[2] x + C[1] (irreducible over Q, so
     * this is NthAlgebraic's alone, not Factorable's) */
    check_all_branches(
        "DSolve`NthAlgebraic[(y'[x])^2 == 2, y, x]",
        "(y'[x])^2 - 2");
    /* automatic cascade: (y')^2 == 4 y is claimed by NthAlgebraic at the front */
    check_all_branches(
        "DSolve[(y'[x])^2 == 4 y[x], y, x]",
        "(y'[x])^2 - 4 y[x]");
}
static void t_nth_algebraic_declines(void) {
    /* linear in the top derivative (the normal case) -> the specialists own it */
    check_form("Head[DSolve`NthAlgebraic[y''[x] + y[x] == 0, y, x]]", "DSolve`NthAlgebraic");
    check_form("Head[DSolve`NthAlgebraic[y'[x] + y[x] == 0, y, x]]", "DSolve`NthAlgebraic");
}

/* LinearCoefficients: y' == (a1 x+b1 y+c1)/(a2 x+b2 y+c2). */
static void t_method_lincoeff(void) {
    /* det != 0 -> explicit (Root-form) branches; verify against the cleared eqn */
    check_all_branches(
        "DSolve`LinearCoefficients[y'[x] == (x + 2 y[x] - 4)/(2 x + y[x] - 5), y, x]",
        "y'[x] (2 x + y[x] - 5) - (x + 2 y[x] - 4)");
    /* det == 0 (parallel) -> separable, implicit first integral */
    check_pinned_implicit("DSolve`LinearCoefficients",
                          "(x + y[x] + 1)/(2 x + 2 y[x] - 1)");
}
static void t_lincoeff_more(void) {
    /* a second det != 0 example (previously unsolved by any deterministic method) */
    check_all_branches(
        "DSolve`LinearCoefficients[y'[x] == (2 x + 3 y[x] - 1)/(3 x + 2 y[x] + 2), y, x]",
        "y'[x] (3 x + 2 y[x] + 2) - (2 x + 3 y[x] - 1)");
    /* det != 0 log-spiral (no explicit inverse) -> implicit first integral */
    check_pinned_implicit("DSolve`LinearCoefficients",
                          "(x + y[x] + 1)/(x - y[x] + 3)");
    /* the automatic cascade also solves it */
    check_form("Head[DSolve[y'[x] == (x + 2 y[x] - 4)/(2 x + y[x] - 5), y, x]]", "List");
}
static void t_lincoeff_declines(void) {
    /* nonlinear (y^2) -> not a ratio of affine forms */
    check_form("Head[DSolve`LinearCoefficients[y'[x] == y[x]^2 + x, y, x]]",
               "DSolve`LinearCoefficients");
    /* no y-coupling (a pure quadrature) */
    check_form("Head[DSolve`LinearCoefficients[y'[x] == x, y, x]]",
               "DSolve`LinearCoefficients");
}

/* AlmostLinear: f(x)g(y) y' + k(x)l(y) + m(x) == 0.  2 y y' + y^2 - x == 0
 * (u = y^2 -> u' + u == x) is the flagship. */
static void t_method_almostlinear(void) {
    check_all_branches("DSolve`AlmostLinear[2 y[x] y'[x] + y[x]^2 - x == 0, y, x]",
                       "2 y[x] y'[x] + y[x]^2 - x");
    /* automatic cascade also solves it */
    check_all_branches("DSolve[2 y[x] y'[x] + y[x]^2 - x == 0, y, x]",
                       "2 y[x] y'[x] + y[x]^2 - x");
}
static void t_almostlinear_declines(void) {
    /* nonlinear in y' -> not almost-linear */
    check_form("Head[DSolve`AlmostLinear[y'[x]^2 == y[x], y, x]]", "DSolve`AlmostLinear");
}

/* SeparableReduced: x y'/y == G(x^n y).  y' == y^2/(1 + x y) -> w = x y,
 * implicit first integral (verified by implicit differentiation). */
static void t_method_sepreduced(void) {
    check_pinned_implicit("DSolve`SeparableReduced", "y[x]^2/(1 + x y[x])");
}
static void t_sepreduced_declines(void) {
    /* x r_x/(y r_y) is not constant -> not the x^n y form */
    check_form("Head[DSolve`SeparableReduced[y'[x] == x^2 + y[x], y, x]]",
               "DSolve`SeparableReduced");
}

/* Liouville: y'' + g(y)(y')^2 + h(x)y' == 0 (both y and x present). */
static void t_method_liouville(void) {
    /* g = 1/y, h = 1/x  ->  Exp[G]=y, EG=y^2/2; EH=Log[x]; y^2/2 == C[1]Log[x]+C[2] */
    check_all_branches(
        "DSolve`Liouville[y''[x] + (y'[x])^2/y[x] + y'[x]/x == 0, y, x]",
        "y''[x] + (y'[x])^2/y[x] + y'[x]/x");
    /* automatic cascade also solves it (missing-y/missing-x reductions decline) */
    check_all_branches(
        "DSolve[y''[x] + (y'[x])^2/y[x] + y'[x]/x == 0, y, x]",
        "y''[x] + (y'[x])^2/y[x] + y'[x]/x");
}
static void t_liouville_declines(void) {
    /* linear -> not a Liouville nonlinearity */
    check_form("Head[DSolve`Liouville[y''[x] + y[x] == 0, y, x]]", "DSolve`Liouville");
    /* g == 0 (no (y')^2 term) is ReductionOfOrder's, not Liouville's */
    check_form("Head[DSolve`Liouville[y''[x] + y'[x]/x == 0, y, x]]", "DSolve`Liouville");
}

/* UndeterminedCoefficients: tidy particular for UC forcing of a const-coeff ODE. */
static void t_method_undetcoeff(void) {
    check_all_branches("DSolve`UndeterminedCoefficients[y''[x] + y[x] == x^2, y, x]",
                       "y''[x] + y[x] - x^2");
    check_all_branches("DSolve`UndeterminedCoefficients[y''[x] + y[x] == Sin[2 x], y, x]",
                       "y''[x] + y[x] - Sin[2 x]");
    /* resonance: forcing coincides with a homogeneous mode -> x-multiplied trial */
    check_all_branches("DSolve`UndeterminedCoefficients[y''[x] - y[x] == Exp[x], y, x]",
                       "y''[x] - y[x] - Exp[x]");
    check_all_branches("DSolve`UndeterminedCoefficients[y''[x] + y[x] == Cos[x], y, x]",
                       "y''[x] + y[x] - Cos[x]");
    /* sum of terms (superposition) */
    check_all_branches("DSolve`UndeterminedCoefficients[y''[x] + y[x] == x + Exp[2 x], y, x]",
                       "y''[x] + y[x] - x - Exp[2 x]");
    /* automatic cascade claims it too (before constcoeff) */
    check_all_branches("DSolve[y''[x] + y[x] == x^2, y, x]", "y''[x] + y[x] - x^2");
}
static void t_undetcoeff_declines(void) {
    /* variable coefficients -> not this method (Euler/other own it) */
    check_form("Head[DSolve`UndeterminedCoefficients[x y''[x] + y[x] == x, y, x]]",
               "DSolve`UndeterminedCoefficients");
    /* non-UC forcing (Log) -> declines; constcoeff's var-params handles it */
    check_form("Head[DSolve`UndeterminedCoefficients[y''[x] + y[x] == Log[x], y, x]]",
               "DSolve`UndeterminedCoefficients");
    /* homogeneous (g == 0) is left to LinearConstantCoefficients */
    check_form("Head[DSolve`UndeterminedCoefficients[y''[x] + y[x] == 0, y, x]]",
               "DSolve`UndeterminedCoefficients");
}

/* FirstOrderPowerSeries: y' == F(x, y) about x0 = 0, truncated SeriesData.
 * The truncated residual is O[x]^N, so Normal[residual] == 0. */
static void t_method_first_order_series(void) {
    check_true("Head[DSolve`FirstOrderPowerSeries[y'[x] == x + y[x], y, x]] === List");
    check_true("PossibleZeroQ[Normal[(y'[x] - x - y[x]) /. "
               "DSolve`FirstOrderPowerSeries[y'[x] == x + y[x], y, x][[1]]]]");
    /* nonlinear -> genuinely new coverage (no closed form) */
    check_true("PossibleZeroQ[Normal[(y'[x] - x - y[x]^2) /. "
               "DSolve`FirstOrderPowerSeries[y'[x] == x + y[x]^2, y, x][[1]]]]");
    /* pinned-only: the automatic cascade does NOT auto-apply it, so a first-order
     * ODE with no closed form stays unevaluated (matching Mathematica / SymPy).
     * y' == x^2 + y^3 has no elementary/Lie closed form (the whole cascade declines)
     * yet has an ordinary point at 0, so FirstOrderPowerSeries alone closes it.
     * (Sqrt[x+y] used to serve here but now solves via Lie/abaco2_similar.) */
    check_true("Head[DSolve`FirstOrderPowerSeries[y'[x] == x^2 + y[x]^3, y, x]] === List");
    check_form("Head[DSolve[y'[x] == x^2 + y[x]^3, y[x], x]]", "DSolve");
}
/* Series methods expand about the INITIAL-CONDITION point.  A series about 0
 * fitted to y[1] == 1 was a wrong answer: y' == 2y gave the constant 45/331 (1
 * over the degree-6 Taylor polynomial of E^(2x) at 1) instead of E^-2.  Each
 * series is compared with the exact solution's Series about the same point. */
static void t_series_ic_point(void) {
    /* first order, x0 = 1: exactly Series[E^(2(x-1)), {x, 1, 6}] */
    check_true("(y[x] /. DSolve[{y'[x] == 2 y[x], y[1] == 1}, y[x], x, "
               "Method -> \"FirstOrderPowerSeries\"][[1]]) === Series[E^(2 (x - 1)), {x, 1, 6}]");
    check_true("With[{s = y[x] /. DSolve[{y'[x] == 2 y[x], y[1] == 1}, y[x], x, "
               "Method -> \"FirstOrderPowerSeries\"][[1]]}, MatchQ[s, SeriesData[x, 1, _, 0, 7, 1]] && "
               "PossibleZeroQ[Normal[s - Series[E^(2 (x - 1)), {x, 1, 6}]]]]");
    /* nonlinear first order at x0 = 1: y' == y^2, y(1) == 1 is 1/(2 - x) */
    check_true("PossibleZeroQ[Normal[(y[x] /. DSolve[{y'[x] == y[x]^2, y[1] == 1}, y[x], x, "
               "Method -> \"FirstOrderPowerSeries\"][[1]]) - Series[1/(2 - x), {x, 1, 6}]]]");
    /* nonlinear, no closed form: centred at 1 with a_0 = 1, residual O[x - 1]^6 */
    check_true("With[{s = DSolve[{y'[x] == x + y[x]^2, y[1] == 1}, y, x, "
               "Method -> \"FirstOrderPowerSeries\"][[1]]}, MatchQ[y[x] /. s, "
               "SeriesData[x, 1, {1, 2, 5/2, __}, 0, 7, 1]] && "
               "PossibleZeroQ[Normal[(y'[x] - x - y[x]^2) /. s]]]");
    /* a pole at 0 no longer matters when the condition is at an ordinary 1 */
    check_true("PossibleZeroQ[Normal[(y[x] /. DSolve[{y'[x] == y[x]/x, y[1] == 3}, y[x], x, "
               "Method -> \"FirstOrderPowerSeries\"][[1]]) - Series[3 x, {x, 1, 6}]]]");
    /* second order PowerSeries, ICs at x0 = 2: Cos[x-2] + 3 Sin[x-2] */
    check_true("With[{s = y[x] /. DSolve[{y''[x] + y[x] == 0, y[2] == 1, y'[2] == 3}, y[x], x, "
               "Method -> \"PowerSeries\"][[1]]}, MatchQ[s, SeriesData[x, 2, __]] && "
               "PossibleZeroQ[Normal[s - Series[Cos[x - 2] + 3 Sin[x - 2], {x, 2, 6}]]]]");
    /* variable coefficient at x0 = 2 (exact solution non-elementary): residual vanishes */
    check_true("With[{s = DSolve[{y''[x] - x y'[x] - y[x] == 0, y[2] == 1, y'[2] == 0}, y, x, "
               "Method -> \"PowerSeries\"][[1]]}, MatchQ[y[x] /. s, "
               "SeriesData[x, 2, {1, 0, 1/2, 1/3, __}, 0, 7, 1]] && "
               "PossibleZeroQ[Normal[(y''[x] - x y'[x] - y[x]) /. s]]]");
    /* FrobeniusSeries with ICs at an ORDINARY x0 = 1 (0 is regular singular):
     * the Taylor series about 1, y''(1) == -1/4 */
    check_true("MatchQ[y[x] /. DSolve[{4 x y''[x] + 2 y'[x] + y[x] == 0, y[1] == 1, y'[1] == 0}, "
               "y[x], x, Method -> \"FrobeniusSeries\"][[1]], SeriesData[x, 1, {1, 0, -1/8, __}, 0, 7, 1]]");
    /* ICs at a SINGULAR x0 = 1: no series is built there, and one about any
     * other point cannot be fitted at 1 -> declines (was a series about 0) */
    check_form("Head[DSolve[{(x - 1)^2 y''[x] + (x - 1) y'[x] - y[x]/4 == 0, y[1] == 0, "
               "y'[1] == 1}, y[x], x, Method -> \"FrobeniusSeries\"]]", "DSolve");
    /* conditions at different points: decline with DSolve::serpt (Check sees it) */
    check_true("Check[DSolve[{y''[x] + y[x] == 0, y[0] == 1, y'[1] == 0}, y[x], x, "
               "Method -> \"PowerSeries\"], fail] === fail");
    check_form("Head[Quiet[DSolve[{y''[x] + y[x] == 0, y[0] == 1, y'[1] == 0}, y[x], x, "
               "Method -> \"PowerSeries\"]]]", "DSolve");
    check_form("Head[Quiet[DSolve[{y'[x] == 2 y[x], y[0] == 1, y[1] == 2}, y[x], x, "
               "Method -> \"FirstOrderPowerSeries\"]]]", "DSolve");
    /* x0 = 0 unchanged */
    check_true("(y[x] /. DSolve[{y'[x] == 2 y[x], y[0] == 3}, y[x], x, "
               "Method -> \"FirstOrderPowerSeries\"][[1]]) === Series[3 E^(2 x), {x, 0, 6}]");
    check_true("(y[x] /. DSolve[{y''[x] + y[x] == 0, y[0] == 1, y'[0] == 2}, y[x], x, "
               "Method -> \"PowerSeries\"][[1]]) === Series[Cos[x] + 2 Sin[x], {x, 0, 6}]");
}
static void t_first_order_series_declines(void) {
    /* x0 = 0 is a pole of F (not ordinary) -> declines */
    check_form("Head[DSolve`FirstOrderPowerSeries[y'[x] == y[x]/x, y, x]]",
               "DSolve`FirstOrderPowerSeries");
}

/* Regression: heap double-free in the Risch-Norman monomial enumerator
 * (enumerate_monomials cap-cleanup, formerly in intrischnorman.c) reached via the Lie
 * first-integral quadrature. Pre-fix these corrupted the heap and crashed.
 * The assertion is that evaluation completes (a crash aborts the binary) and
 * returns either a solution (_List) or a clean decline (_DSolve); a generalized
 * family exercises the same path so the guard is not overfit to one input. */
/* M34 (§2.2.14) — the four fixes' flagship corpus cases; forward-generator grids
 * live in test_dsolve_m34_stress.c.  Each wraps DSolve in TimeConstrained so a
 * regression that re-introduces a hang FAILS (=== $Aborted) rather than stalls. */
static void t_m34_corpus_cases(void) {
    /* 1337 — VoP verify short-circuit: the -Cos Log[Sec+Tan] answer's residual
     * spins zero_test; the numeric-zero verify keeps it. */
    check_true("Abs[N[(y''[x] + y[x] - Tan[x]) /. TimeConstrained[DSolve[y''[x] + y[x] == "
               "Tan[x], y, x], 8, $Aborted][[1]] /. {C[1] -> 13/10, C[2] -> 7/10, x -> 1/2}, 20]] < 10^-6");
    /* 1350 — forced Bessel operator, arbitrary g: inert-Integrate VoP integral form. */
    check_true("Head[TimeConstrained[DSolve[x^2 y''[x] + x y'[x] + (x^2 - 1/4) y[x] == g[x], "
               "y, x], 8, $Aborted]] === List");
    /* 1384 — 2nd-order exact -> Frobenius series IVP, fit at x=0 (series on request;
     * MatchQ guards against a vacuous FreeQ on an unevaluated call). */
    check_true("With[{s = TimeConstrained[DSolve[{y''[x] + Sin[x] y'[x] + Cos[x] y[x] == 0, "
               "y[0] == 0, y'[0] == 1}, y, x, Method -> \"PowerSeries\"], 8, $Aborted]}, "
               "MatchQ[s, {{_Rule}}] && FreeQ[s, C[_]]]");
    /* 1385 — IC-point transcendental Taylor series (on request). */
    check_true("With[{s = TimeConstrained[DSolve[{x^2 y''[x] + (x + 1) y'[x] + 3 Log[x] y[x] == 0, "
               "y[1] == 2, y'[1] == 0}, y, x, Method -> \"PowerSeries\"], 8, $Aborted]}, "
               "MatchQ[s, {{_Rule}}] && FreeQ[s, C[_]]]");
    /* 1392 — cubic-coefficient Heun: Kovacic declines the complex poles promptly; the
     * automatic call stays unevaluated and the series comes on request. */
    check_true("Head[TimeConstrained[DSolve[(x^3 + 1) y''[x] + 4 x y'[x] + y[x] == 0, y, x], "
               "8, $Aborted]] === DSolve");
    check_true("Head[TimeConstrained[DSolve[(x^3 + 1) y''[x] + 4 x y'[x] + y[x] == 0, y, x, "
               "Method -> \"PowerSeries\"], 8, $Aborted]] === List");
}

/* M35 — DSolve`PiecewiseForcing (§2.2.15): linear IVPs with piecewise/step/Heaviside
 * forcing, solved by interval continuation into a verified Piecewise closed form. */
static void t_m35_piecewise_forcing(void) {
    /* 1492 — step forcing {1 on [0,Pi), 0 after}: a genuine Integrate-free Piecewise,
     * verified in the SECOND interval (forcing 0) and at the IC (was an inert
     * Integrate[Piecewise[..]*Cos,t] before M35). */
    check_true("FreeQ[TimeConstrained[DSolve[{y''[t] + 4 y[t] == Piecewise[{{1, 0 <= t < Pi}, "
               "{0, Pi <= t}}, 0], y[0] == 1, y'[0] == 0}, y, t], 15, $Aborted], Integrate]");
    check_true("Module[{b}, b = y[t] /. DSolve[{y''[t] + 4 y[t] == Piecewise[{{1, 0 <= t < Pi}, "
               "{0, Pi <= t}}, 0], y[0] == 1, y'[0] == 0}, y, t][[1]]; "
               "!FreeQ[b, Piecewise] && Abs[N[(D[b, {t, 2}] + 4 b) /. t -> 4]] < 10^-6 && "
               "Abs[N[b /. t -> 0] - 1] < 10^-6]");
    /* 1497 — UnitStep forcing Sin[t] - UnitStep[t-2Pi] Sin[t]: the residual carries a
     * UnitStep, which the distributional-keep verify accepts (zero_test spuriously
     * rejected it before). Verified in the second interval (t > 2Pi, forcing 0). */
    check_true("Module[{b}, b = y[t] /. DSolve[{y''[t] + 4 y[t] == Sin[t] - UnitStep[t - 2 Pi] Sin[t], "
               "y[0] == 0, y'[0] == 0}, y, t][[1]]; FreeQ[b, Integrate] && "
               "Abs[N[(D[b, {t, 2}] + 4 b) /. t -> 7]] < 10^-6]");
    /* 1494 — three-piece triangular pulse: residual verified in the MIDDLE interval
     * [1,2) where the forcing is 2-t (exercises the continuity handoff at both ends). */
    check_true("Module[{b}, b = y[t] /. DSolve[{y''[t] + y[t] == Piecewise[{{t, 0 <= t < 1}, "
               "{2 - t, 1 <= t < 2}, {0, 2 <= t}}, 0], y[0] == 1, y'[0] == 0}, y, t][[1]]; "
               "Abs[N[(D[b, {t, 2}] + b - (2 - t)) /. t -> 3/2]] < 10^-6]");
    /* 1499 — damped ramp (UnitStep) forcing on y''+y'+5/4 y: genuine closed form. */
    check_true("FreeQ[TimeConstrained[DSolve[{y''[t] + y'[t] + 5/4 y[t] == "
               "t - UnitStep[t - Pi/2] (t - Pi/2), y[0] == 0, y'[0] == 0}, y, t], 15, $Aborted], Integrate]");
    /* Gate: a SMOOTH nonhomogeneous IVP is NOT piecewise-solved (falls through to
     * UndeterminedCoefficients) — the method fires only on step/piecewise forcing. */
    check_true("FreeQ[DSolve[{y''[t] + w^2 y[t] == Cos[2 t], y[0] == 1, y'[0] == 0}, y, t], Piecewise]");
}

static void t_m36_separable_cubic_log(void) {
    /* 2.2.16-1590 — cubic-in-y separable: Integrate[1/((1+y)(y-1)(y-2)), y] is a sum
     * of THREE distinct logs, which ds_solve cannot invert to y (it churns).  The
     * explicit Separable path now declines a >=3-log relation and the implicit first-
     * integral twin returns G(x,y) == C[1].  Verified here by the implicit-function
     * rule: the total x-derivative of G, with y' replaced by the ODE, is zero. */
    check_true("Module[{r, g}, r = DSolve[y'[x] == -((1 + y[x]) (-1 + y[x]) (y[x] - 2))/(x + 1), y, x]; "
               "MatchQ[r, {{_Equal}}] && (g = r[[1, 1, 1]] - r[[1, 1, 2]]; "
               "PossibleZeroQ[(D[g, x] /. Derivative[1][y][x] -> "
               "-((1 + y[x]) (-1 + y[x]) (y[x] - 2))/(x + 1))])]");
    /* IVP: the constant is fitted (C = G(x0, y0), no inversion), so no C[k] remains. */
    check_true("FreeQ[DSolve[{y'[x] == -((1 + y[x]) (-1 + y[x]) (y[x] - 2))/(x + 1), "
               "y[1] == 0}, y, x], C[_]]");
    /* Anti-overfit: a DIFFERENT cubic-log separable also solves implicitly. */
    check_true("MatchQ[DSolve[y'[x] == (y[x] (y[x] - 1) (y[x] - 3))/x, y, x], {{_Equal}}]");
    /* Regression: a TWO-log (logistic) separable stays on the EXPLICIT path — the
     * >=3-log gate does not over-fire and swallow invertible relations. */
    check_true("MatchQ[DSolve[y'[x] == (y[x]^2 - 1)/x, y, x], {{_Rule}}]");
}

static void t_m37_fractional_power_branch(void) {
    /* §2.2.17 — fractional-power first-order IVPs whose wrong principal-root / spurious
     * fitted-constant branch used to be shipped as a corpus FAIL.  The verifying-root
     * fitter + the numeric branch filters now select a branch that back-substitutes to
     * zero.  Checked at an in-domain point (the closed forms are real only on the
     * sub-interval containing the IC — √y, (y-1)^(1/3) flip sign past a pole). */
    /* 1638: Bernoulli √y IVP -> y=(2E^x-1)^2, NOT the spurious constant y=1. */
    check_true("PossibleZeroQ[((y'[x]-2 y[x]-2 Sqrt[y[x]]) /. "
               "DSolve[{y'[x]-2 y[x]==2 Sqrt[y[x]], y[0]==1}, y, x][[1]]) /. x->1/2]");
    /* 1641: √y, wrong-sign branch rejected. */
    check_true("PossibleZeroQ[((y'[x]-y[x]-x Sqrt[y[x]]) /. "
               "DSolve[{y'[x]-y[x]==x Sqrt[y[x]], y[0]==4}, y, x][[1]]) /. x->1/3]");
    /* 1636: Bernoulli y^(3/2) IVP (solves to a verifiable implicit ArcCoth relation). */
    check_true("MatchQ[DSolve[{y'[x]-y[x] x==y[x]^(3/2) x, y[1]==4}, y, x], {{_Equal}} | {{_Rule}}]");
    /* 1622: cube-root general solution -> the real branch (1+x^3); the spurious complex
     * twin is dropped, so every returned branch back-substitutes to zero for x>0.  The
     * constant is instantiated (C[1] -> 7/10) so the check is decided: PossibleZeroQ
     * does not sample a C[k] application, and an unsampled residue reads as True. */
    check_true("Module[{s = DSolve[y'[x]==3 x (-1+y[x])^(1/3), y, x]}, "
               "Head[s]===List && Length[s]>=1 && "
               "AllTrue[s, PossibleZeroQ[((y'[x]-3 x (-1+y[x])^(1/3)) /. #[[1]]) /. "
               "{x->3/2, C[1] -> 7/10}] &]]");
}

static void t_m37_abel_air(void) {
    /* §2.2.17-1604/1607/1606/1676 — Abel-2nd-kind / rational-in-y forms solved by
     * DSolve`AbelAIR (scaling u=y/s -> separable), returned as an implicit first integral
     * and verified by the implicit-function rule: the total x-derivative of G, with y'
     * replaced by the ODE, is identically zero. */
    /* 1604 (class B): y' + y == 2x E^-x/(1+E^x y); 1607 (class A):
     * y' - 2y == x E^2x/(1 - y E^-2x).  The relation is quadratic in y, so DSolve
     * may also return it solved -- two explicit branches, each checked by its
     * residual at a fixed constant and three points. */
    static const char* const abel[][2] = {
        { "y'[x]+y[x]==(2 x E^(-x))/(1+E^x y[x])", "(2 x E^(-x))/(1+E^x y[x]) - y[x]" },
        { "y'[x]-2 y[x]==(x E^(2 x))/(1-y[x] E^(-2 x))", "(x E^(2 x))/(1-y[x] E^(-2 x)) + 2 y[x]" },
    };
    char buf[1024];
    for (size_t i = 0; i < sizeof(abel) / sizeof(abel[0]); i++) {
        snprintf(buf, sizeof buf,
            "Module[{r, g, f}, f = %s; r = DSolve[%s, y, x]; "
            "Which[MatchQ[r, {{_Equal}}], (g = r[[1,1,1]] - r[[1,1,2]]; "
            "PossibleZeroQ[D[g, x] /. Derivative[1][y][x] -> f]), "
            "MatchQ[r, {{_Rule}, {_Rule}}], AllTrue[Flatten[Table[N[(D[y[x], x] - f) /. br "
            "/. {C[1] -> 3/7, x -> x0}, 20], {br, r}, {x0, {1/3, 2, 5/2}}]], Abs[#] < 10^-15 &], "
            "True, False]]",
            abel[i][1], abel[i][0]);
        check_true(buf);
    }
    /* 1606 (squared denominator (E^x+y)^2): the degree-2 linear-factor branch. */
    check_true("MatchQ[DSolve[y'[x]-y[x]==((x+1) E^(4 x))/((E^x+y[x])^2), y, x], {{_Equal}}]");
    /* Anti-overfit: a DIFFERENT scaling-reducible Abel-2nd-kind form, (y+x)y' == y + x^2/(y+x). */
    check_true("MatchQ[DSolve`AbelAIR[(y[x]+x) y'[x]==y[x]+x^2/(y[x]+x), y, x], {{_Equal}}]");
    /* Regression: a genuine Riccati (polynomial-in-y denominator free of y) is NOT claimed
     * by AbelAIR -- it declines so Riccati/Chini keep it. */
    check_true("MatchQ[DSolve`AbelAIR[y'[x]==x^2+y[x]^2, y, x], DSolve`AbelAIR[__]]");
}

static void t_m38_forced_decay_wronskian(void) {
    /* §2.2.18-1763: y'' + 4x y' + (4x^2+2) y == 8 E^(-x(x+2)).  Homogeneous set
     * (C1 + C2 x) E^(-x^2); its Wronskian E^(-2x^2) DECAYS, which zero_test's decay
     * false-positive (PossibleZeroQ[E^(-2x^2)] === True) read as identically zero.
     * That corrupted two gates: the Wronskian nonzero-check in
     * dsolve_variation_of_parameters (-> VoP declined) and Kovacic's forcing
     * detection (a decaying forcing read as homogeneous -> dropped the particular,
     * shipping a homogeneous-only WRONG answer masked as UNEVAL by the corpus
     * prelude's leaked-C[k] leniency).  ds_is_structural_zero (Expand[.]===0) gates
     * both now, so Kovacic adds the VoP particular 2 E^(-x^2-2x).  Verified by
     * numeric back-substitution at x=-1, where the forcing is O(1) (8e): a
     * dropped-forcing answer's residual there is large, not ~0. */
    check_true("Module[{s,r}, s=DSolve[y''[x]+4 y'[x] x+(4 x^2+2) y[x]==8 E^(-x (x+2)), y, x]; "
               "MatchQ[s,{{_Rule}}] && (r=(y''[x]+4 y'[x] x+(4 x^2+2) y[x]-8 E^(-x (x+2)))"
               "/.s[[1]]/.{C[1]->1,C[2]->1}; Abs[N[r /. x->-1]] < 1/1000000)]");
    /* The particular is actually present (not homogeneous-only): with both generated
     * constants zeroed the solution is the nonzero particular 2 E^(-x^2-2x) (=2e at x=-1). */
    check_true("Module[{s,p}, s=DSolve[y''[x]+4 y'[x] x+(4 x^2+2) y[x]==8 E^(-x (x+2)), y, x]; "
               "p=(y[x]/.s[[1]]/.{C[1]->0,C[2]->0}); Abs[N[p /. x->-1]] > 1]");
    /* Anti-overfit: a DIFFERENT decaying-Wronskian forced 2nd-order equation --
     * y'' + 2x y' + (x^2+1) y == E^(-x^2/2-x), homogeneous (C1+C2 x)E^(-x^2/2),
     * Wronskian E^(-x^2) (also decaying). */
    check_true("Module[{s,r}, s=DSolve[y''[x]+2 y'[x] x+(x^2+1) y[x]==E^(-x^2/2-x), y, x]; "
               "MatchQ[s,{{_Rule}}] && (r=(y''[x]+2 y'[x] x+(x^2+1) y[x]-E^(-x^2/2-x))"
               "/.s[[1]]/.{C[1]->1,C[2]->1}; Abs[N[r /. x->-1]] < 1/1000000)]");
    /* Regression: the homogeneous equation still solves (fast, correct) -- the fix
     * only changes forcing/Wronskian gating, not the homogeneous Kovacic path. */
    check_true("MatchQ[DSolve[y''[x]+4 y'[x] x+(4 x^2+2) y[x]==0, y, x], {{_Rule}}]");
}

/* ---- M39: DSolve`VariationOfParameters (transcendental nonhomogeneous backstop) ---- */
static void t_m39_nonhomog_vop(void) {
    /* §2.2.19-1822: Sin[x] y'' + (2Sin-Cos) y' + (Sin-Cos) y == E^-x.  The
     * homogeneous set {E^-x, E^-x Cos[x]} is found by ChangeOfVariable (t=Tan[x]);
     * the transcendental coefficients keep Kovacic/Euler out, and none of the
     * closed-form methods carries the forcing.  The VoP backstop solves the
     * homogeneous, normalises the fundamental set (Simplify then PowerExpand, which
     * reduces the 1/Sqrt[Sec^2 x] radicals ChangeOfVariable leaves), and adds the
     * particular yp = -E^-x Sin[x].  Verified numerically at x=1 (forcing O(1)). */
    check_true("Module[{s,r}, s=DSolve[Sin[x] y''[x]+(2 Sin[x]-Cos[x]) y'[x]"
               "+(-Cos[x]+Sin[x]) y[x]==E^(-x), y, x]; MatchQ[s,{{_Rule}}] && "
               "(r=(Sin[x] y''[x]+(2 Sin[x]-Cos[x]) y'[x]+(-Cos[x]+Sin[x]) y[x]-E^(-x))"
               "/.s[[1]]/.{C[1]->1,C[2]->1}; Abs[N[r /. x->1]] < 1/1000000)]");
    /* The particular is genuinely present (not homogeneous-only): both constants
     * zeroed leaves the nonzero -E^-x Sin[x]. */
    check_true("Module[{s,p}, s=DSolve[Sin[x] y''[x]+(2 Sin[x]-Cos[x]) y'[x]"
               "+(-Cos[x]+Sin[x]) y[x]==E^(-x), y, x]; "
               "p=(y[x]/.s[[1]]/.{C[1]->0,C[2]->0}); Abs[N[p /. x->1]] > 1/100]");
    /* Anti-overfit: a DIFFERENT forcing (E^-x Cos[x]) on the same transcendental
     * operator, not in the corpus -- still closes through the VoP backstop. */
    check_true("Module[{s,r}, s=DSolve[Sin[x] y''[x]+(2 Sin[x]-Cos[x]) y'[x]"
               "+(-Cos[x]+Sin[x]) y[x]==E^(-x) Cos[x], y, x]; MatchQ[s,{{_Rule}}] && "
               "(r=(Sin[x] y''[x]+(2 Sin[x]-Cos[x]) y'[x]+(-Cos[x]+Sin[x]) y[x]-E^(-x) Cos[x])"
               "/.s[[1]]/.{C[1]->1,C[2]->1}; Abs[N[r /. x->1]] < 1/1000000)]");
    /* The backstop is gated to TRANSCENDENTAL coefficients: a rational-coefficient
     * nonhomogeneous equation (Kovacic's domain) is declined by the pinned method. */
    check_true("!MatchQ[DSolve`VariationOfParameters[4 x^2 y''[x]-4 y'[x] x"
               "+(-16 x^2+3) y[x]==8 x^(5/2), y, x], {{_Rule}}]");
}

static void t_rischnorman_enum_cap_no_crash(void) {
    check_true("MatchQ[DSolve[x^2 - 1 + (y[x]^2 x^2 + x^3 + x) y'[x] == 0, "
               "y[x], x], _List | _DSolve]");
    check_true("MatchQ[DSolve[x^3 - 1 + (y[x]^2 x^2 + x^3 + x) y'[x] == 0, "
               "y[x], x], _List | _DSolve]");
    check_true("MatchQ[DSolve[2 x^2 - 3 + (y[x]^2 x^2 + x^3 + 2 x) y'[x] == 0, "
               "y[x], x], _List | _DSolve]");
    check_true("MatchQ[DSolve[x^4 - 1 + (y[x]^2 x^4 + x^5 + x) y'[x] == 0, "
               "y[x], x], _List | _DSolve]");
    /* direct multi-kernel Risch-Norman integrands drive a large basis */
    check_true("MatchQ[Integrate[Exp[x] Log[x] Sin[x], x], _]");
    check_true("MatchQ[Integrate[x^3 Exp[x] Log[x]^2 Sin[x], x], _]");
}

/* First-order linear ODEs with trig/elementary coefficients, which route
 * through the integrating-factor solver mu = PowerExpand[Simplify[Exp[Int p]]].
 * Pre-fix these hung (mu = Exp[messy Int Tan] left an un-collapsed
 * Sqrt[Sec^2]/rational-trig integrand that spun in Integrate).  Verified by
 * back-substitution residual. */
static void t_trig_coeff_linear_first_order(void) {
    check_true("PossibleZeroQ[(y'[x] + Tan[x] y[x] - 3 Cos[x]^2) /. "
               "DSolve[y'[x] + Tan[x] y[x] == 3 Cos[x]^2, y, x][[1]]]");
    check_true("PossibleZeroQ[(y'[x] - Tan[x] y[x] - Cos[x]) /. "
               "DSolve[y'[x] - Tan[x] y[x] == Cos[x], y, x][[1]]]");
    check_true("PossibleZeroQ[(y'[x] + Cot[x] y[x] - Csc[x]) /. "
               "DSolve[y'[x] + Cot[x] y[x] == Csc[x], y, x][[1]]]");
    check_true("PossibleZeroQ[(y'[x] + Tanh[x] y[x] - 1) /. "
               "DSolve[y'[x] + Tanh[x] y[x] == 1, y, x][[1]]]");
}

/* First-order ODEs linearizable by u = phi(y) (DSolve`Linearizable): reduce to
 * a linear/Bernoulli equation in u, solve, map back y = phi^{-1}(u).  Verified
 * by back-substitution (y -> Function so y'[x] resolves). */
static void t_linearizable_first_order(void) {
    /* Log-family -> linear in Log[y] */
    /* C[1] instantiated so the check is decided: PossibleZeroQ does not sample a
     * C[k] application (an unsampled residue reads as True), and with a plain symbol in
     * its place the sampler's large draws put E^(E^x (C[1] + x)) beyond its ladder. */
    /* A branch ODE (Log[y]): y = E^w solves it where Log[E^w] = w, the
     * principal region |Im w| < Pi, not for every complex x, so the check is
     * the DSolve verifier's policy -- PossibleZeroQ, then PossibleZeroQ of the
     * PowerExpand'ed residual. */
    check_true("With[{r = (y'[x] - y[x](Exp[x] + Log[y[x]])) /. "
               "DSolve[y'[x] == y[x](Exp[x] + Log[y[x]]), y, x][[1]] /. C[1] -> 1/3}, "
               "PossibleZeroQ[r] || PossibleZeroQ[PowerExpand[r]]]");
    /* Exp-family -> linear in Exp[y] */
    check_true("PossibleZeroQ[(y'[x] - Exp[x - y[x]](Exp[x] - Exp[y[x]])) /. "
               "DSolve[y'[x] == Exp[x - y[x]](Exp[x] - Exp[y[x]]), y, x][[1]]]");
    /* Sin-family -> linear in Sin[y] */
    check_true("PossibleZeroQ[(y'[x] - Tan[y[x]]/(x+1) - (x+1) Exp[x] Sec[y[x]]) /. "
               "DSolve[y'[x] - Tan[y[x]]/(x+1) == (x+1) Exp[x] Sec[y[x]], y, x][[1]]]");
    /* Sin-family -> Bernoulli in Sin[y] */
    check_true("PossibleZeroQ[(y'[x] Cos[y[x]] - Cos[x] Sin[y[x]]^2 - Sin[y[x]]) /. "
               "DSolve[y'[x] Cos[y[x]] - Cos[x] Sin[y[x]]^2 - Sin[y[x]] == 0, y, x][[1]]]");
    /* Cos-family -> Bernoulli in Cos[y], with a Log[x] coefficient */
    check_true("PossibleZeroQ[(y'[x] - (-2 Cos[y[x]] + x^3 Cos[2 y[x]] Log[x] + x^3 Log[x])"
               "/(2 Sin[y[x]] Log[x] x)) /. "
               "DSolve[y'[x] == (-2 Cos[y[x]] + x^3 Cos[2 y[x]] Log[x] + x^3 Log[x])"
               "/(2 Sin[y[x]] Log[x] x), y, x][[1]]]");
}

/* M12: DSolve`SecondOrderSymmetry — nonlinear second-order Lie point symmetry.
 * Verified NUMERICALLY (the solutions carry logs/radicals PossibleZeroQ cannot
 * decide; lie2 itself relies on a numeric back-substitution guard). */
static void t_second_order_symmetry(void) {
    /* projective symmetry [x,y],[x^2,xy] — Cheb-Terrab et al. Eq.3 */
    check_true("With[{s=DSolve[x^3 y''[x]==(y[x]-x y'[x])^2, y, x]}, "
               "Head[s]===List && Abs[N[(x^3 y''[x]-(y[x]-x y'[x])^2) /. s[[1]] "
               "/. {C[1]->7/5,C[2]->3/4} /. x->13/10, 14]] < 10^-6]");
    /* separable-scaling symmetry [x,0],[0,y] (N5) */
    check_true("With[{s=DSolve[2 x^2 y''[x] y[x]+y[x]^2==x^2 y'[x]^2, y, x]}, "
               "Head[s]===List && Abs[N[(2 x^2 y''[x] y[x]+y[x]^2-x^2 y'[x]^2) /. s[[1]] "
               "/. {C[1]->9/7,C[2]->2/5} /. x->8/5, 14]] < 10^-6]");
    /* pinned method solves; declines a linear ODE (its domain is nonlinear) */
    check_form("Head[DSolve`SecondOrderSymmetry[x^3 y''[x]==(y[x]-x y'[x])^2, y, x]]", "List");
    check_true("Head[DSolve`SecondOrderSymmetry[y''[x]+y[x]==0, y, x]] =!= List");
}

/* M14: DSolve`ChangeOfVariable — transcendental-coefficient 2nd-order linear ODE
 * rationalized by t = phi(x) (Cos/Sin/Tan), e.g. Legendre via t = Cos[x]. */
static void t_change_of_variable(void) {
    /* y'' + Cot[x] y' + k(k+1) y == 0  --(t=Cos[x])-->  Legendre; check C-coeffs vanish */
    check_true("With[{s=DSolve[y''[x]+Cot[x] y'[x]+6 y[x]==0, y, x]}, "
               "Head[s]===List && Module[{r=Simplify[(y''[x]+Cot[x] y'[x]+6 y[x]) /. s[[1]]]}, "
               "Abs[N[Coefficient[r,C[1]] /. x->13/10, 12]] < 10^-5 && "
               "Abs[N[Coefficient[r,C[2]] /. x->13/10, 12]] < 10^-5]]");
    check_form("Head[DSolve`ChangeOfVariable[y''[x]+Cot[x] y'[x]+6 y[x]==0, y, x]]", "List");
    /* declines an already-rational ODE (owned by the direct methods) */
    check_true("Head[DSolve`ChangeOfVariable[y''[x]+y[x]==0, y, x]] =!= List");
}

/* Higher-order linear ODEs whose input form hides their class, fixed by
 * dsolve_linear_normalize: a rational RHS solved for the top derivative clears to
 * Euler form; a common coefficient factor divides out to constant-coefficient. */
static void t_linear_coeff_normalization(void) {
    /* #95: y''' == (24x+24y)/x^3  -> Euler x^3 y''' - 24 y == 24 x */
    check_true("PossibleZeroQ[(y'''[x] - (24 x + 24 y[x])/x^3) /. "
               "DSolve[y'''[x] == (24 x + 24 y[x])/x^3, y, x][[1]]]");
    /* #96: x(y'''+2y''-y'-2y) == 1 -> const-coeff y'''+2y''-y'-2y == 1/x */
    check_true("PossibleZeroQ[(x y'''[x]+2 y''[x] x-y'[x] x-2 y[x] x-1) /. "
               "DSolve[x y'''[x]+2 y''[x] x-y'[x] x-2 y[x] x==1, y, x][[1]]]");
    /* common factor -> const-coeff (2nd order) */
    check_true("PossibleZeroQ[(x y''[x]+3 x y'[x]+2 x y[x]-1) /. "
               "DSolve[x y''[x]+3 x y'[x]+2 x y[x]==1, y, x][[1]]]");
}

/* Variable-coefficient first-order linear systems: the scalar-factor class
 * A(t) = f(t) B (extract_Ab now admits a t-dependent leading coefficient) and
 * the 2x2 commutative class A = a(t) I + b(t) K0 (DSolve`LinearSystemCommutative:
 * rotation / hyperbolic / nilpotent).  Verified by back-substitution residual. */
static void t_system_varcoeff(void) {
    /* scalar-factor A = (1/t) B */
    check_true("PossibleZeroQ[(t x'[t] + y[t]) /. "
               "DSolve[{t x'[t]+y[t]==0, t y'[t]+x[t]==0}, {x,y}, t][[1]]]");
    /* scalar-factor with forcing */
    check_true("PossibleZeroQ[(t x'[t]+2 x[t]-2 y[t]-t) /. "
               "DSolve[{t x'[t]+2 x[t]-2 y[t]==t, t y'[t]+x[t]+5 y[t]==t^2}, "
               "{x,y}, t][[1]]]");
    /* commutative hyperbolic K0^2 = I */
    check_true("PossibleZeroQ[(x'[t]+x[t]-t y[t]) /. "
               "DSolve[{x'[t]==-x[t]+t y[t], y'[t]==t x[t]-y[t]}, {x,y}, t][[1]]]");
    /* commutative rotation K0^2 = -I */
    check_true("PossibleZeroQ[(x'[t]-x[t] Cos[t]+Sin[t] y[t]) /. "
               "DSolve[{x'[t]==x[t] Cos[t]-Sin[t] y[t], y'[t]==x[t] Sin[t]+y[t] Cos[t]}, "
               "{x,y}, t][[1]]]");
    /* commutative rotation with a = 1/t */
    check_true("PossibleZeroQ[(x'[t]-x[t]/t-y[t]) /. "
               "DSolve[{x'[t]==x[t]/t+y[t], y'[t]==-x[t]+y[t]/t}, {x,y}, t][[1]]]");
}

/* 2-D autonomous (nonlinear) systems via the phase-plane reduction
 * (DSolve`AutonomousSystem): solve the orbit dy/dx==g/f, reconstruct x(t).
 * Verified by back-substitution; radical-orbit systems must decline (not crash). */
static void t_system_autonomous(void) {
    /* orbit y = C x -> exponential */
    check_true("PossibleZeroQ[(x'[t] - y[t]) /. "
               "DSolve[{x'[t]==y[t], y'[t]==y[t]^2/x[t]}, {x,y}, t][[1]]]");
    check_true("PossibleZeroQ[(y'[t] - y[t]^2/x[t]) /. "
               "DSolve[{x'[t]==y[t], y'[t]==y[t]^2/x[t]}, {x,y}, t][[1]]]");
    /* orbit x y = C */
    check_true("PossibleZeroQ[(x'[t] + 1/y[t]) /. "
               "DSolve[{x'[t]==-1/y[t], y'[t]==1/x[t]}, {x,y}, t][[1]]]");
    /* orbit y = C x, Sqrt reconstruction */
    check_true("PossibleZeroQ[(x'[t] - 1/y[t]) /. "
               "DSolve[{x'[t]==1/y[t], y'[t]==1/x[t]}, {x,y}, t][[1]]]");
    /* radical orbit -> declines cleanly, no crash (returns unevaluated) */
    check_true("MatchQ[DSolve[{x'[t]==y[t]/(x[t]-y[t]), y'[t]==x[t]/(x[t]-y[t])}, "
               "{x[t],y[t]}, t], _DSolve | _List]");
}

/* Higher-order coupled linear ODE systems via state augmentation
 * (DSolve`SystemReduce).  Verified by back-substitution into the ORIGINAL
 * higher-order equations.  Covers: pure 2nd-order coupled, mixed order (one
 * function 2nd, one 1st), a complex/mixed spectrum, and a forced system
 * (variation of parameters). */
static void t_system_higher_order(void) {
    /* pure 2nd order, x''=4y, y''=4x (spectrum +/-2, +/-2i) */
    check_true("PossibleZeroQ[(x''[t] - 4 y[t]) /. "
               "DSolve[{x''[t]==4 y[t], y''[t]==4 x[t]}, {x,y}, t][[1]]]");
    check_true("PossibleZeroQ[(y''[t] - 4 x[t]) /. "
               "DSolve[{x''[t]==4 y[t], y''[t]==4 x[t]}, {x,y}, t][[1]]]");
    /* mixed order: x is 2nd order, y is 1st order */
    check_true("PossibleZeroQ[(x''[t]+x'[t]+y'[t]-2 y[t]) /. "
               "DSolve[{x''[t]+x'[t]+y'[t]-2 y[t]==0, x'[t]+x[t]-y'[t]==0}, "
               "{x,y}, t][[1]]]");
    check_true("PossibleZeroQ[(x'[t]+x[t]-y'[t]) /. "
               "DSolve[{x''[t]+x'[t]+y'[t]-2 y[t]==0, x'[t]+x[t]-y'[t]==0}, "
               "{x,y}, t][[1]]]");
    /* forced 2nd-order system (variation of parameters) */
    check_true("PossibleZeroQ[(x''[t]-4 y[t]-Exp[t]) /. "
               "DSolve[{x''[t]==4 y[t]+Exp[t], y''[t]==4 x[t]-Exp[t]}, "
               "{x,y}, t][[1]]]");
    /* the number of arbitrary constants equals the total order (2+2 = 4) */
    check_true("Length[Union[Cases[DSolve[{x''[t]==2 x[t]-3 y[t], "
               "y''[t]==x[t]-2 y[t]}, {x[t],y[t]}, t], C[_], Infinity]]] == 4");
}

/* ---- M18: DSolve`ReducibleIntegratingFactor (2nd-order integrating factor) ---- */

/* mu(x,y) Case A (Section 2.1): Phi degree-2 poly in y', closed-form mu.
 * y y' + y'' == 1  has mu = 1 -> first integral y' - x + y^2/2 == C[1] (Riccati)
 * -> Airy.  Verified numerically on the original 2nd-order residual. */
static void t_m18_mu_xy_caseA(void) {
    check_form("Head[DSolve`ReducibleIntegratingFactor[y[x] y'[x] + y''[x] == 1, y[x], x]]",
               "List");
    check_true("Abs[N[(y[x] y'[x] + y''[x] - 1) /. "
               "DSolve`ReducibleIntegratingFactor[y[x] y'[x] + y''[x] == 1, y, x][[1]] "
               "/. {C[1] -> 13/10, C[2] -> 7/10, x -> 6/5}]] < 1/1000000");
    /* an arbitrary-coefficient generalization y'' - k y y' == c also closes */
    check_true("Abs[N[(y''[x] - y[x] y'[x] - 6) /. "
               "DSolve`ReducibleIntegratingFactor[y''[x] - y[x] y'[x] == 6, y, x][[1]] "
               "/. {C[1] -> 11/10, C[2] -> 3/5, x -> 7/5}]] < 1/1000000");
}

/* mu(x,y) Case B (Section 2.1, 2.18-2.21): the linear-nu-ODE subcase, with
 * transcendental (Coth) coefficients.  -(y'^2/y^2)+y''/y+2Coth[2x]y'/y == 2.
 * The correct answer needs TrigToExp[Coth] (fixed) and a numeric verify since the
 * residual carries ArcTanh/Log terms zero_test cannot discharge. */
static void t_m18_mu_xy_caseB(void) {
    check_true("With[{sol = DSolve`ReducibleIntegratingFactor["
               "-(y'[x]^2/y[x]^2)+(y''[x]/y[x])+(2 Coth[2 x] y'[x]/y[x]) == 2, y, x]}, "
               "Head[sol] === List && Length[sol] >= 1 && "
               "Abs[N[(-(y'[x]^2/y[x]^2)+(y''[x]/y[x])+(2 Coth[2 x] y'[x]/y[x]) - 2) /. "
               "sol[[1]] /. {C[1] -> 13/10, C[2] -> 7/10, x -> 3/5}, 20]] < 10^-6]");
}

/* The method is auto-dispatched (not only pinned): DSolve solves case 14. */
static void t_m18_auto_dispatch(void) {
    check_true("With[{sol = DSolve["
               "-(y'[x]^2/y[x]^2)+(y''[x]/y[x])+(2 Coth[2 x] y'[x]/y[x]) == 2, y, x]}, "
               "Head[sol] === List && Length[sol] >= 1]");
}

/* Linearity gate: a LINEAR 2nd-order ODE is not the method's domain -> the pinned
 * method declines (returns unevaluated), so the linear specialists own it and the
 * Case-B nu-ODE recursion terminates. */
static void t_m18_declines_linear(void) {
    check_form("Head[DSolve`ReducibleIntegratingFactor[y''[x] + y[x] == 0, y[x], x]]",
               "DSolve`ReducibleIntegratingFactor");
    check_form("Head[DSolve`ReducibleIntegratingFactor[y''[x] + (2/x) y'[x] + y[x] == 0, y[x], x]]",
               "DSolve`ReducibleIntegratingFactor");
}

/* Regression for the TrigToExp[Coth] sign bug this wave surfaced (denominator was
 * E^-x - E^x, i.e. -Coth).  Guard it directly so it cannot silently return. */
static void t_m18_trigtoexp_coth(void) {
    check_true("PossibleZeroQ[ExpToTrig[TrigToExp[Coth[z]]] - Coth[z]]");
    check_true("Abs[N[TrigToExp[Coth[2 z]] /. z -> 7/10] - N[Coth[7/5]]] < 1/1000000");
}

/* ---- M54: Kovacic Q==0 early-decline (no churn on a y-free 2nd-order ODE) ---- */
/* corpus 2.2.33-3256: (1-x^2)y''+x y'==1 has no y-term (Q==0), so it is first order in
 * y' and belongs to ReductionOfOrder.  DSolve`Kovacic ran first and CHURNED to its 5 s
 * wall-clock budget before declining, starving the cascade past the 8 s corpus bound
 * (ReductionOfOrder solves it in ~0.05 s).  The Q==0 gate (dsolve_kovacic.c) declines
 * immediately, so the equation now solves.  Guards: Kovacic declines (Q==0), the full
 * solve succeeds and back-substitutes, and a genuine Kovacic case (Q!=0) still solves. */
static void t_m54_kovacic_missing_y_no_churn(void) {
    /* Kovacic declines the y-free equation immediately (Head stays unevaluated) */
    check_true("SameQ[Head[DSolve`Kovacic[(1-x^2) y''[x] + x y'[x] == 1, y, x]], DSolve`Kovacic]");
    /* the full cascade now solves it (via ReductionOfOrder) and it back-substitutes */
    check_true("PossibleZeroQ[Simplify[((1-x^2) y''[x] + x y'[x] - 1) /. "
               "DSolve[(1-x^2) y''[x] + x y'[x] == 1, y, x][[1]]]]");
    /* a genuine Kovacic case (nonzero y-term) is untouched by the gate */
    check_true("MatchQ[DSolve`Kovacic[z''[x] == (x^2+3) z[x], z, x], {{_}}]");
}

/* M55 -- generalised power-potential recogniser (DSolve`SpecialFunctionForm):
 * y'' + A x^m y == 0 (single power -> Bessel) and y'' + (alpha x^(2c)+beta x^(c-1)) y == 0
 * (two-term -> Coulomb/Whittaker -> Hypergeometric1F1), at SYMBOLIC exponent.  The
 * residuals carry symbolic-exponent special functions that Simplify/zero_test cannot
 * discharge, so every branch is verified NUMERICALLY (Head === List first so a decline
 * cannot pass vacuously). */
static void t_m55_generalized_power_potential(void) {
    /* single power, symbolic exponent n (was garbage 0^n / ComplexInfinity from the
     * series fallback; now Sqrt[x] Bessel_{1/(n+2)}) */
    check_true("With[{s = DSolve[y''[x] + x^n y[x] == 0, y, x]}, "
               "Head[s] === List && Length[s] >= 1 && "
               "Abs[N[(y''[x] + x^n y[x]) /. s[[1]] /. "
               "{n -> 7/3, C[1] -> 12/10, C[2] -> 7/10, x -> 6/10}, 20]] < 10^-6]");
    /* two-term (2.1.2-434): Coulomb/Whittaker -> 1F1, symbolic exponent c */
    check_true("With[{s = DSolve[y''[x] + (a x^(2 c) + b x^(c - 1)) y[x] == 0, y, x]}, "
               "Head[s] === List && Length[s] >= 1 && "
               "Abs[N[(y''[x] + (a x^(2 c) + b x^(c - 1)) y[x]) /. s[[1]] /. "
               "{a -> -1, b -> 2, c -> 3, C[1] -> 12/10, C[2] -> 7/10, x -> 7/10}, 20]] < 10^-6]");
    /* the exponent symbol named `n` must NOT hang: guards the ds_residual_numeric_zero /
     * zero_test precision-ladder fix (2.1.2-792) */
    check_true("With[{s = DSolve[y''[x] + (a x^(2 n) + b x^(n - 1)) y[x] == 0, y, x]}, "
               "Head[s] === List && Length[s] >= 1 && "
               "Abs[N[(y''[x] + (a x^(2 n) + b x^(n - 1)) y[x]) /. s[[1]] /. "
               "{a -> 1, b -> 1, n -> 2, C[1] -> 12/10, C[2] -> 7/10, x -> 5/10}, 20]] < 10^-6]");
    /* y'-carrying member (2.1.2-803) via the Liouville normal-form pre-pass */
    check_true("With[{s = DSolve[y''[x] + a x^n y'[x] + b x^(n - 1) y[x] == 0, y, x]}, "
               "Head[s] === List && Length[s] >= 1 && "
               "Abs[N[(y''[x] + a x^n y'[x] + b x^(n - 1) y[x]) /. s[[1]] /. "
               "{a -> 1, b -> 2, n -> 3, C[1] -> 12/10, C[2] -> 7/10, x -> 6/10}, 20]] < 10^-6]");
}

/* ---- M56: DSolve`ReducibleFirstIntegral (mu(x,y') integrating factors) ---- *
 * Cheb-Terrab & Roche 1999 Section 2.2, Lemma 3 Cases A/C/D.  The answer is a
 * reduction-of-order first integral {{ R(x, y[x], y'[x]) == C[1] }} (one constant,
 * carries y'[x]); verified INTRINSICALLY (D[R,x] with y''->Phi vanishes), since the
 * corpus verifier trusts an implicit branch on symbolic self-verification. */

/* Case A (2.36-2.40) — Kamke 226: y'' == (x^2 y y' + x y^2)/y' -> mu == y',
 * first integral y'^2/2 - x^2 y^2/2 == C[1]. */
static void t_m56_mu_xyp_caseA(void) {
    /* pinned method returns a single {R == C[1]} that contains y'[x] */
    check_form("Head[DSolve`ReducibleFirstIntegral[y''[x] == (x^2 y[x] y'[x] + x y[x]^2)/y'[x], y[x], x]]",
               "List");
    check_true("With[{s = DSolve`ReducibleFirstIntegral[y''[x] == (x^2 y[x] y'[x] + x y[x]^2)/y'[x], y, x]}, "
               "MatchQ[s[[1, 1]], _Equal] && Not[FreeQ[s[[1, 1, 1]], Derivative[1][y][x]]] && "
               "Abs[N[((D[s[[1, 1, 1]], x] /. Derivative[2][y][x] -> (x^2 y[x] y'[x] + x y[x]^2)/y'[x]) "
               "/. {y[x] -> 9/10, Derivative[1][y][x] -> 7/5, x -> 6/5}), 20]] < 10^-6]");
}

/* Case C (2.41-2.50) — Kamke 136 instance: y'' == (1 + y'^2)/(x - y) ->
 * mu == (y'-1)/(1+y'^2). */
static void t_m56_mu_xyp_caseC(void) {
    check_true("With[{s = DSolve`ReducibleFirstIntegral[y''[x] == (1 + y'[x]^2)/(x - y[x]), y, x]}, "
               "Head[s] === List && Length[s] >= 1 && Not[FreeQ[s[[1, 1, 1]], Derivative[1][y][x]]] && "
               "Abs[N[((D[s[[1, 1, 1]], x] /. Derivative[2][y][x] -> (1 + y'[x]^2)/(x - y[x])) "
               "/. {y[x] -> 3/10, Derivative[1][y][x] -> 6/5, x -> 8/5}), 20]] < 10^-6]");
}

/* Case D (2.57-2.64, narrow family) — Kamke 66: y'' == a(c + b x + y)(1 + y'^2)^(3/2)
 * -> mu == (b + y')/(a(1 + y'^2)^(3/2)). */
static void t_m56_mu_xyp_caseD(void) {
    check_true("With[{s = DSolve`ReducibleFirstIntegral["
               "y''[x] == a (c + b x + y[x]) (1 + y'[x]^2)^(3/2), y, x]}, "
               "Head[s] === List && Length[s] >= 1 && Not[FreeQ[s[[1, 1, 1]], Derivative[1][y][x]]] && "
               "Abs[N[((D[s[[1, 1, 1]], x] /. Derivative[2][y][x] -> a (c + b x + y[x]) (1 + y'[x]^2)^(3/2)) "
               "/. {a -> 3/5, b -> 7/10, c -> 2/5, y[x] -> 9/10, Derivative[1][y][x] -> 7/5, x -> 6/5}), 20]] < 10^-6]");
}

/* Auto-dispatch: a first integral still carries y'[x] -- a reduction of order, not
 * a solution -- so the automatic cascade never returns one (Nasser's v0.354
 * report); it is reached through Method -> "ReducibleFirstIntegral". */
static void t_m56_auto_dispatch(void) {
    check_true("With[{s = DSolve[y''[x] == (x^2 y[x] y'[x] + x y[x]^2)/y'[x], y, x]}, "
               "Head[s] === DSolve || FreeQ[s, Derivative]]");
    check_true("With[{s = DSolve[y''[x] == (x^2 y[x] y'[x] + x y[x]^2)/y'[x], y, x, "
               "Method -> \"ReducibleFirstIntegral\"]}, "
               "Head[s] === List && Length[s] >= 1 && MatchQ[s[[1, 1]], _Equal] && "
               "!FreeQ[s, Derivative[1][y][x]]]");
}

/* Gates: a LINEAR ODE and an IVP both decline the first-integral method
 * (returns unevaluated), so it never fabricates a reduction it cannot fit. */
static void t_m56_declines_linear_and_ivp(void) {
    check_form("Head[DSolve`ReducibleFirstIntegral[y''[x] == y[x], y[x], x]]",
               "DSolve`ReducibleFirstIntegral");
    check_form("Head[DSolve`ReducibleFirstIntegral["
               "{y''[x] == (x^2 y[x] y'[x] + x y[x]^2)/y'[x], y[0] == 1, y'[0] == 2}, y[x], x]]",
               "DSolve`ReducibleFirstIntegral");
}

/* ---- M57: SolvableForY / SolvableForX (the "dp" differentiation method) ---- */

/* 2.1.2-347 at n=3: x^2 y'^3 - 3 x y' + y == 0.  Here y = 3 x y' - x^2 y'^3 is NOT
 * affine in x (so Lagrange declines); SolvableForY isolates y, differentiates, and
 * recurses on the induced separable ODE -> parametric {x->Function, y->Function}. */
static void t_m57_solvablefory(void) {
    /* pinned method returns a parametric branch with x-> and y-> rules */
    check_true("Module[{s = DSolve`SolvableForY[x^2 (y'[x])^3 - 3 x y'[x] + y[x] == 0, y[x], x]}, "
               "Head[s] === List && Length[s] >= 1 && MatchQ[Sort[First /@ s[[1]]], {x, y}]]");
    /* automatic dispatch + numeric back-substitution on the ORIGINAL equation */
    check_true("Module[{s = DSolve[x^2 (y'[x])^3 - 3 x y'[x] + y[x] == 0, y[x], x], xf, yf}, "
               "Head[s] === List && Length[s] >= 1 && (xf = x /. s[[1]]; yf = y /. s[[1]]; "
               "Max[Table[Abs[N[(x^2 (y'[x])^3 - 3 x y'[x] + y[x]) /. {"
               "y'[x] -> (D[yf[t], t]/D[xf[t], t] /. t -> t0), y[x] -> yf[t0], x -> xf[t0]} "
               "/. C[1] -> 3/5, 20]], {t0, {7/10, 6/5, 19/10}}]] < 10^-5)]");
}

/* Gates: a 2nd-order ODE declines (max_order gate); a transcendental-in-y ODE
 * declines fast (PolynomialQ gate) rather than spinning the recursion. */
static void t_m57_gates(void) {
    check_form("Head[DSolve`SolvableForY[y''[x] + y[x] == 0, y[x], x]]",
               "DSolve`SolvableForY");
    check_form("Head[DSolve`SolvableForY[y'[x] == Sin[x y[x]], y[x], x]]",
               "DSolve`SolvableForY");
}

/* SolvableForX (opt-in mirror): x = y y' + y'^2 (x - y y' - y'^2 == 0) solves for x
 * and recurses on the induced y(p) ODE; verified numerically on the original. */
static void t_m57_solvableforx(void) {
    check_true("Module[{s = DSolve`SolvableForX[x - y[x] y'[x] - (y'[x])^2 == 0, y[x], x], xf, yf}, "
               "Head[s] === List && Length[s] >= 1 && (xf = x /. s[[1]]; yf = y /. s[[1]]; "
               "Max[Table[Abs[N[(x - y[x] y'[x] - (y'[x])^2) /. {"
               "y'[x] -> (D[yf[t], t]/D[xf[t], t] /. t -> t0), y[x] -> yf[t0], x -> xf[t0]} "
               "/. C[1] -> 3/5, 20]], {t0, {8/10, 13/10, 2}}]] < 10^-5)]");
}

/* ---- M60: GeneralizedAiry + OperatorFactor at order 2 + the adjoint peel ---- */

/* y''' == x y (2.1.2-230/292/311/1201): the n-th order pure-power potential, whose
 * fundamental set is x^j 0F_{n-1}(; {1+(j-i)/p}; A x^p/p^n), p = m+n. */
static void t_m60_generalized_airy(void) {
    check_true("Module[{s = DSolve`GeneralizedAiry[y'''[x] == x y[x], y, x]}, "
               "Head[s] === List && Length[s] >= 1 && !FreeQ[s, HypergeometricPFQ]]");
    check_true("Module[{s = DSolve[y'''[x] == x y[x], y, x], f}, "
               "Head[s] === List && (f = y /. s[[1]]; "
               "Max[Table[Abs[N[(D[f[x], {x, 3}] - x f[x]) /. "
               "{C[1] -> 6/10, C[2] -> 13/10, C[3] -> 7/10} /. x -> xv, 25]], "
               "{xv, {6/10, 11/10, 17/10}}]] < 10^-8)]");
}

/* The depression gauge y = w u, w = Exp[-Integrate[c[n-1]/n]]: 2.1.2-241/604
 * x y''' + 3 y'' == A x^2 y  is  u''' == A x u  under w = 1/x. */
static void t_m60_genairy_gauge(void) {
    check_true("Module[{s = DSolve[x y'''[x] + 3 y''[x] - x^2 y[x] == 0, y, x], f}, "
               "Head[s] === List && (f = y /. s[[1]]; "
               "Max[Table[Abs[N[(x D[f[x], {x, 3}] + 3 D[f[x], {x, 2}] - x^2 f[x]) /. "
               "{C[1] -> 3/5, C[2] -> 7/10, C[3] -> 9/10} /. x -> xv, 25]], "
               "{xv, {6/10, 11/10, 17/10}}]] < 10^-8)]");
}

/* 2.1.2-595: SYMBOLIC coefficient and exponent, y''' == a x^b y. */
static void t_m60_genairy_symbolic(void) {
    check_true("Module[{s = DSolve[y'''[x] - a x^b y[x] == 0, y, x]}, "
               "Head[s] === List && Length[s] >= 1 && !FreeQ[s, HypergeometricPFQ]]");
}

/* Gates: a non-power potential, a degenerate (logarithmic) exponent pattern where the
 * 0F_{n-1} lower parameter would be a non-positive integer (2.1.2-1204), and order 2. */
static void t_m60_genairy_gates(void) {
    check_form("Head[DSolve`GeneralizedAiry[y'''[x] - Sin[x] y[x] == 0, y, x]]",
               "DSolve`GeneralizedAiry");
    check_form("Head[DSolve`GeneralizedAiry[x y'''[x] + y[x] == 0, y, x]]",
               "DSolve`GeneralizedAiry");
    check_form("Head[DSolve`GeneralizedAiry[y''[x] - x y[x] == 0, y, x]]",
               "DSolve`GeneralizedAiry");
}

/* OperatorFactor now runs at order 2 (after Kovacic declines), so a rational
 * first-order right factor gives a CLOSED FORM where the cascade used to emit a
 * truncated Frobenius series.  This is the 2.1.2-253 quotient. */
static void t_m60_operfactor_order2(void) {
    check_true("Module[{s = DSolve`OperatorFactor["
               "x^2 (1+x) y''[x] + 2 x (2+x) y'[x] + 2 y[x] == 0, y, x]}, "
               "Head[s] === List && Length[s] >= 1]");
    check_true("FreeQ[DSolve[x^2 (1+x) y''[x] + 2 x (2+x) y'[x] + 2 y[x] == 0, y, x], "
               "SeriesData]");
}

/* Consequence at order 3: 2.1.2-250 and -253, fully factorable operators whose peel
 * previously stalled on a series quotient. */
static void t_m60_operfactor_order3(void) {
    check_true("Module[{s = DSolve[-12 y[x] + 3 (2 x^2+1) y''[x] + x (x^2+1) y'''[x] == 0, y, x], f}, "
               "Head[s] === List && (f = y /. s[[1]]; "
               "Max[Table[Abs[N[(-12 f[x] + 3 (2 x^2+1) D[f[x], {x, 2}] "
               "+ x (x^2+1) D[f[x], {x, 3}]) /. {C[1] -> 3/5, C[2] -> 7/10, C[3] -> 9/10} "
               "/. x -> xv, 25]], {xv, {6/10, 11/10, 17/10}}]] < 10^-8)]");
}

/* The adjoint (left-factor) peel: L = (D + 1/x) o (D^2 - x) has no first-order RIGHT
 * factor (Airy is irreducible), so DFactor reaches it only through the adjoint and
 * reports the order-2 right factor plus the first-order left factor (emitted last). */
static void t_m60_dfactor_left(void) {
    check_true("Module[{lhs = D[D[y[x], {x, 2}] - x y[x], x] "
               "+ (1/x) (D[y[x], {x, 2}] - x y[x]), f, q, sf, qy}, "
               "f = DSolve`DFactor[lhs == 0, y[x], x]; "
               "Head[f] === List && Length[f] == 2 && !FreeQ[f[[1]], Dx^2] && "
               "(q = f[[1]]; sf = Simplify[f[[2]] - Dx]; "
               "qy = Sum[Coefficient[q, Dx, k] D[y[x], {x, k}], {k, 0, 2}]; "
               "TrueQ[Simplify[D[qy, x] + sf qy - lhs] == 0])]");
    /* an operator irreducible both ways stays a single inert remainder */
    check_true("Module[{f = DSolve`DFactor[y'''[x] + x y[x] == 0, y[x], x]}, "
               "Head[f] === List && Length[f] == 1]");
}

/* The peel carries forcing (OperatorFactor used to decline every inhomogeneous ODE). */
static void t_m60_operfactor_forced(void) {
    check_true("Module[{s = DSolve[D[y'[x] - (2/x) y[x], x] - (1/x) (y'[x] - (2/x) y[x]) == x, "
               "y, x], f}, Head[s] === List && (f = y /. s[[1]]; "
               "Max[Table[Abs[N[(D[D[f[x], x] - (2/x) f[x], x] "
               "- (1/x) (D[f[x], x] - (2/x) f[x]) - x) /. {C[1] -> 3/5, C[2] -> 7/10} "
               "/. x -> xv, 25]], {xv, {6/10, 11/10, 17/10}}]] < 10^-8)]");
}

/* The generalised Bessel row Q = A x^m + B x^(-2) -> Sqrt[x] Z_nu(kappa x^((m+2)/2)),
 * nu = Sqrt[1-4B]/(m+2) — the shape the adjoint peel hands back (2.1.2-294's quotient),
 * which the Whittaker two-term condition misses.  Complex nu is admissible. */
static void t_m60_bessel_inverse_power(void) {
    check_true("Module[{s = DSolve[y''[x] + (1 + x)/x^2 y[x] == 0, y, x]}, "
               "Head[s] === List && Length[s] >= 1 && !FreeQ[s, BesselJ]]");
    check_true("Module[{s = DSolve[y''[x] + (1 + x)/x^2 y[x] == 0, y, x], f}, "
               "Head[s] === List && (f = y /. s[[1]]; "
               "Max[Table[Abs[N[(D[f[x], {x, 2}] + (1 + x)/x^2 f[x]) /. "
               "{C[1] -> 3/5, C[2] -> 7/10} /. x -> xv, 25]], "
               "{xv, {6/10, 11/10, 17/10}}]] < 10^-8)]");
    /* the classical Bessel equation is unchanged */
    check_true("Module[{s = DSolve[y''[x] + y'[x]/x + (1 - 4/x^2) y[x] == 0, y, x]}, "
               "Head[s] === List && !FreeQ[s, BesselJ]]");
}

/* ---- M61: the inert (Inactive[Integrate]) variation-of-parameters particular ---- */

/* Verify an answer whose particular carries Inactive[Integrate], WITHOUT relying on
 * the method's own gate.  Substituting into the ODE leaves a form that is linear in
 * the surviving inert integrals; replacing each by a free symbol and requiring every
 * coefficient of that linear form to vanish is the whole correctness statement (the
 * identity must hold for an arbitrary value of each antiderivative).  Sample points
 * and precision differ from the in-method gate, so this is an independent check. */
/* A later Integrate stage may close the quadrature (Bessel x power ->
 * HypergeometricPFQ); a closed answer is checked by its residual at the same
 * points and precision instead. */
#define M61_VERIFY(ode, residual)                                                    \
    "Module[{s = DSolve[" ode ", y, x], b, r, zs, pieces, i},"                       \
    "  Head[s] === List && Length[s] >= 1 && FreeQ[s, SeriesData] &&"                \
    "  If[FreeQ[s, Inactive],"                                                       \
    "   b = s[[1]][[1]][[2]][[2]]; r = " residual ";"                                \
    "   Max[Table[Abs[N[r /. {C[1] -> 17/13, C[2] -> -23/19} /. x -> pt, 40]],"     \
    "             {pt, {23/50, 91/100, 157/100, 211/100}}]] < 10^-25,"               \
    "  (b = s[[1]][[1]][[2]][[2]];"                                                  \
    "   r = " residual ";"                                                           \
    "   zs = Reverse@SortBy[DeleteDuplicates@Cases[r, Inactive[Integrate][__], {0, Infinity}], LeafCount];" \
    "   Length[zs] >= 1 &&"                                                          \
    "   (For[i = 1, i <= Length[zs], i++,"                                           \
    "        r = r /. zs[[i]] -> ToExpression[\"m61z\" <> ToString[i]]];"            \
    "    FreeQ[r, Inactive] &&"                                                      \
    "    (pieces = Join[{r /. Table[ToExpression[\"m61z\" <> ToString[i]] -> 0,"      \
    "                               {i, Length[zs]}]},"                              \
    "                   Table[Coefficient[r, ToExpression[\"m61z\" <> ToString[i]]]," \
    "                         {i, Length[zs]}]];"                                    \
    "     Max[Table[Max[Table[Abs[N[p /. {C[1] -> 17/13, C[2] -> -23/19} /. x -> pt,"\
    "                             40]],"                                             \
    "                        {pt, {23/50, 91/100, 157/100, 211/100}}]],"             \
    "               {p, pieces}]] < 10^-25)))]]"

/* The flagship: a 2nd-order linear ODE at a singular point whose Bessel homogeneous
 * set makes the variation-of-parameters quadratures non-elementary (§2.2.34-3387). */
static void t_m61_inert_vop_bessel(void) {
    check_true(M61_VERIFY("x y''[x] + 3 y'[x] - y[x] == x",
                          "x D[b, {x, 2}] + 3 D[b, x] - b - x"));
    /* the answer must be a closed form, never a truncated series */
    check_true("FreeQ[DSolve[x y''[x] + 3 y'[x] - y[x] == x, y, x], SeriesData]");
}

/* The same mechanism across the rest of the family: BesselI/K, a complex Bessel
 * order, and a y'-free equation (§2.2.34-3389/3392/3395). */
static void t_m61_inert_vop_family(void) {
    check_true(M61_VERIFY("x y''[x] + y'[x] - 2 y[x] x == x^2",
                          "x D[b, {x, 2}] + D[b, x] - 2 b x - x^2"));
    check_true(M61_VERIFY("x^2 y''[x] + x y'[x] + (x + 12) y[x] == x^2 + x",
                          "x^2 D[b, {x, 2}] + x D[b, x] + (x + 12) b - x^2 - x"));
    check_true(M61_VERIFY("9 x^2 y''[x] + (3 x + 2) y[x] == x^4 + x^2",
                          "9 x^2 D[b, {x, 2}] + (3 x + 2) b - x^4 - x^2"));
}

/* An inert integral over a TRUNCATED SERIES basis would be meaningless, so the mode
 * must never fire when the homogeneous set is a Frobenius/log series.  Held by
 * construction — the homogeneous part is solved by the pinned SpecialFunctionForm,
 * which returns closed forms only — and pinned here as a test (§2.2.34-3393/3394). */
static void t_m61_inert_declines_series_basis(void) {
    check_true("FreeQ[DSolve[x^2 (x + 1) y''[x] + x (x^2 + 3) y'[x] + y[x] "
               "== -2 x^2 + x, y, x], Inactive]");
    check_true("FreeQ[DSolve[3 x^2 (x + 1) y''[x] + x (5 - x) y'[x] "
               "+ (2 x^2 - 1) y[x] == -x^3, y, x], Inactive]");
}

/* An inert particular has no value at a point, so its constants cannot be fitted:
 * returning the unfitted general solution for an IVP would look solved and not be. */
static void t_m61_inert_declines_ivp(void) {
    check_true("FreeQ[DSolve[{x y''[x] + 3 y'[x] - y[x] == x, y[1] == 2, y'[1] == 0}, "
               "y, x], Inactive]");
}

/* The byte-identity guard: where the quadratures DO close the answer must be
 * unchanged, including when the antiderivative is a NAMED non-elementary function.
 * 3390's particular carries ExpIntegralEi and must stay elementary-path. */
static void t_m61_elementary_particular_unchanged(void) {
    check_true("Module[{s = DSolve[x y''[x] - x y'[x] + y[x] == x^3, y, x]}, "
               "Head[s] === List && FreeQ[s, Inactive] && !FreeQ[s, ExpIntegralEi]]");
    check_true("Module[{s = DSolve[y''[x] + y[x] == x^2, y, x]}, "
               "Head[s] === List && FreeQ[s, Inactive]]");
    check_true("Module[{s = DSolve[x^2 y''[x] - 3 x y'[x] + 4 y[x] == x^3, y, x]}, "
               "Head[s] === List && FreeQ[s, Inactive]]");
    /* a homogeneous equation must never acquire a particular (no closed form is
     * found for this Bessel-type equation, so it stays unevaluated now that the
     * series fallback is opt-in) */
    check_true("Module[{s = DSolve[x y''[x] + 3 y'[x] - y[x] == 0, y, x]}, "
               "Head[s] === DSolve || (Head[s] === List && FreeQ[s, Inactive])]");
}

/* The whole design rests on the FTC rule for the inert head and on Activate being
 * able to undo the inertness; guard both. */
static void t_m61_inactive_ftc_contract(void) {
    check_true("D[Inactive[Integrate][f[x], x], x] === f[x]");
    /* (x y'' + 3 y' - y == x, the original witness, now closes in Bessel form --
     * a correct particular, residual 0 -- so it no longer exercises the inert path.) */
    check_true("Module[{s = DSolve[x y''[x] + y'[x] - 2 y[x] x == x^2, y, x]}, "
               "Head[s] === List && !FreeQ[s, Inactive] && !FreeQ[Activate[s], Integrate]]");
}

/* The autonomous reduction's stage-1 constant is determined exactly by the point
 * conditions (p(y0) == y'(x0)), and fitting it BEFORE judging the stage-2 quadrature
 * turns a symbolic-parameter integrand the spin guard rejects into an elementary one. */
static void t_m61_autonomous_ivp_constant_fit(void) {
    check_form("DSolve[{y''[x] + 2 y[x] y'[x] == 0, y[0] == 0, y'[0] == 1}, y, x]",
               "{{y -> Function[{x}, Tanh[x]]}}");
    /* the general solution is untouched: two constants, and no inert integral */
    check_true("Module[{s = DSolve[y''[x] + 2 y[x] y'[x] == 0, y, x]}, "
               "Head[s] === List && FreeQ[s, Inactive] && !FreeQ[s, C[2]]]");
    /* a BVP (two conditions at different points) must NOT be fitted this way */
    check_true("Module[{s = DSolve[{y''[x] + 2 y[x] y'[x] == 0, y[0] == 0, y[1] == 1}, y, x]}, "
               "Head[s] === List]");
    /* a control IVP that already closed must be unchanged */
    check_form("DSolve[{y''[x] == -y[x], y[0] == 0, y'[0] == 1}, y, x]",
               "{{y -> Function[{x}, Sin[x]]}}");
}

/* When the stage-2 quadrature stays non-elementary the relation is still FITTED, and
 * the inert integral is written in DEFINITE form.  The indefinite form could not be
 * fitted at all: `y[x] -> y0` is a blind ReplaceAll, so it rewrote the integration
 * VARIABLE too and produced `Inactive[Integrate][1, 0]` -- a meaningless expression
 * that, once no free constant remained, looked like a solved answer. */
static void t_m61_autonomous_implicit_definite_fit(void) {
    /* the quadrature Integrate[1/Sqrt[2/3 (y^3 - 1)], y] now closes (EllipticF), so the
     * fitted relation is a closed form; an inert integral, when present, must be the
     * definite one.  Verified intrinsically: G(x, y) == 0 gives y' = -G_x/G_y, and
     * y'' = y' d(y')/dy must equal y^2; the condition y(0) == 1 must hold. */
    check_true("Module[{s = DSolve[{y''[x] == y[x]^2, y[0] == 1, y'[0] == 0}, y, x], l, p}, "
               "Head[s] === List && FreeQ[s, C[_Integer]] && "
               "MatchQ[Cases[s, Inactive[Integrate][_, _], {0, Infinity}], "
               "{Inactive[Integrate][_, {_, _, _}] ...}] && "
               "(!FreeQ[s, Inactive] || "
               "(l = (s[[1, 1, 1]] - s[[1, 1, 2]]) /. y[x] -> Y; p = -D[l, x]/D[l, Y]; "
               "Abs[N[(p D[p, Y] - Y^2) /. {Y -> 3/2, x -> 0}, 20]] < 10^-8 && "
               "Abs[N[l /. {Y -> 1, x -> 0}, 20]] < 10^-8))]");
    /* the Leibniz rule for the inert definite head is what makes that verifiable */
    check_form("D[Inactive[Integrate][f[t], {t, a, x}], x]", "f[x]");
    check_form("D[Inactive[Integrate][f[t], {t, 0, y[x]}], x]",
               "Derivative[1][y][x] f[y[x]]");
}

/* A separable IVP whose regular family provably cannot reach the initial point: the
 * method divided out the root of h(y) = y^2, so no finite constant makes 1/(C - x^3/3)
 * vanish.  The equilibrium y == y0 is the solution, and we used to ship the family
 * with its constant unfitted. */
static void t_m61_separable_singular_ivp(void) {
    check_form("DSolve[{y'[x] == x^2 y[x]^2, y[1] == 0}, y, x]",
               "{{y -> Function[{x}, 0]}}");
    /* the general solution is untouched */
    check_true("Module[{s = DSolve[y'[x] == x^2 y[x]^2, y, x]}, "
               "Head[s] === List && !FreeQ[s, C[1]]]");
    /* IVPs the family CAN fit must not gain a duplicate branch, and the genuinely
     * non-unique Sqrt case must still return only Mathematica's answer */
    check_form("DSolve[{y'[x] == y[x], y[0] == 0}, y, x]",  "{{y -> Function[{x}, 0]}}");
    check_form("DSolve[{y'[x] == Sqrt[y[x]], y[0] == 0}, y, x]",
               "{{y -> Function[{x}, 1/4 x^2]}}");
    check_form("DSolve[{y'[x] == y[x] (1 - y[x]), y[0] == 1}, y, x]",
               "{{y -> Function[{x}, 1]}}");
}

/* A first-order IVP whose unique solution is the TANGENT LINE at the initial point
 * (dsolve_tangentline.c).  The line is an invariant curve the general-solution
 * methods divide out, so their families cannot reach the point.  Before this stage
 * the first three came back unevaluated (and earlier still as implicit relations
 * "fitted" to -Infinity); the fourth shipped its Riccati family unfitted. */
static void t_tangent_line_ivp(void) {
    /* equilibria: Log[1] == 0, Log[1 + 0^2] == 0 */
    check_form("DSolve[{y'[x] == x Log[y[x]], y[1] == 1}, y, x]", "{{y -> Function[{x}, 1]}}");
    check_form("DSolve[{y'[x] == Log[1 + y[x]^2], y[0] == 0}, y, x]",
               "{{y -> Function[{x}, 0]}}");
    /* a non-constant invariant line: u = x - y has the equilibrium u == 1 */
    check_form("DSolve[{y'[x] == Sqrt[x - y[x]], y[2] == 1}, y, x]",
               "{{y -> Function[{x}, -1 + x]}}");
    check_form("DSolve[{y'[x] == Sqrt[x - y[x]], y[a] == a - 1}, y, x]",
               "{{y -> Function[{x}, -1 + x]}}");
    /* the singular-IVP fallback: Riccati family x + 1/(-x - C[1]) cannot meet y(0) == 0 */
    check_form("DSolve[{y'[x] == 1 + (y[x] - x)^2, y[0] == 0}, y, x]",
               "{{y -> Function[{x}, x]}}");
    /* the tangent line is NOT a solution here: no line is invented */
    check_true("FreeQ[DSolve[{y'[x] == x Log[y[x]], y[1] == 2}, y, x], "
               "y -> Function[{x}, _?(PolynomialQ[#, x] &)]]");
    /* non-Lipschitz point: Sqrt[y] at y == 0 is not unique, the stage stays out and
     * the existing answer is unchanged */
    check_form("DSolve[{y'[x] == Sqrt[y[x]], y[0] == 0}, y, x]",
               "{{y -> Function[{x}, 1/4 x^2]}}");
    /* general solutions are untouched */
    check_true("Module[{s = DSolve[y'[x] == x Log[y[x]], y, x]}, "
               "Head[s] =!= List || !FreeQ[s, C[1]]]");
}

/* Separable first integral with a y-integral that does not close.  The split read
 * g = F(x, 2) = Log[5] for the autonomous y' == Log[1 + y^2] (the structural split
 * required factors on BOTH sides), and the IVP fit substituted y[x] -> 1 into the
 * ACTIVE unevaluated Integrate's variable slot, shipping `Integrate[c, 1]`. */
static void t_implicit_ivp_active_integral(void) {
    check_form("DSolve[y'[x] == Log[1 + y[x]^2], y, x]",
               "{{-x + Integrate[1/Log[1 + y[x]^2], y[x]] == C[1]}}");
    check_true("Module[{s = DSolve[{y'[x] == Log[1 + y[x]^2], y[0] == 1}, y, x]}, "
               "Head[s] === List && FreeQ[s, Integrate[_, _?NumericQ]] && "
               "!FreeQ[s, Inactive[Integrate][_, {_, 1, y[x]}]] && FreeQ[s, C[_]]]");
    /* the fitted relation still differentiates back to the ODE (Leibniz rule) */
    check_true("Module[{s = DSolve[{y'[x] == Log[1 + y[x]^2], y[0] == 1}, y, x], r}, "
               "r = D[s[[1, 1, 1]] - s[[1, 1, 2]], x] /. Derivative[1][y][x] -> Log[1 + y[x]^2]; "
               "PossibleZeroQ[Activate[r]]]");
}

/* A Clairaut equation written NONLINEARLY in y.  `Clairaut` declined on the
 * nonlinearity and `SolvableForY` discards the family on purpose (for a Clairaut
 * equation its denominator p - dG/dx vanishes identically), so nobody owned it. */
static void t_m61_clairaut_quadratic_in_y(void) {
    check_true("Module[{s = DSolve[(-x y'[x] + y[x])^2 == 1 + y'[x]^2, y, x], f, r},"
               " Head[s] === List && Length[s] == 2 &&"
               " AllTrue[s, (f = y /. #;"
               "   r = (-x f'[x] + f[x])^2 - 1 - f'[x]^2 /. C[1] -> 7/5;"
               "   Max[Table[Abs[N[r /. x -> pt, 30]], {pt, {3/10, 11/10, 19/10}}]] < 10^-20) &]]");
    /* the linear-in-y path is byte-identical */
    check_form("DSolve`Clairaut[y[x] == x y'[x] + y'[x]^2, y, x]",
               "{{y -> Function[{x}, C[1]^2 + C[1] x]}}");
    check_form("DSolve[y[x] == x y'[x] + 1/y'[x], y, x]",
               "{{y -> Function[{x}, 1/C[1] + C[1] x]}}");
    /* the envelope still comes out under IncludeSingularSolutions */
    check_true("Module[{s = DSolve[y[x] == x y'[x] + y'[x]^2, y, x, "
               "IncludeSingularSolutions -> True]}, Length[s] == 2]");
}

/* Two latency root causes, both with reach well beyond the corpus that found them. */
static void t_m61_bounded_latency(void) {
    /* The parametric verify substituted an UNCANCELLED dY/dX into a residual that
     * cubes it, and zero_test's canonicalisation of the degree-exploded rational did
     * not return (> 120 s).  Together[dY/dX] collapses it first. */
    check_true("MatchQ[TimeConstrained[DSolve[x y'[x]^3 == y[x] y'[x] + 1, y, x], 8, "
               "$Aborted], {{Rule[x, _Function], Rule[y, _Function]}}]");
    /* NthAlgebraic is the SECOND method tried on every scalar ODE and its per-root
     * recursion was an unbounded DSolve whose implicit results it then discards. */
    check_true("TimeConstrained[DSolve[(-x y'[x] + y[x])^2 == 1 + y'[x]^2, y, x], 8, "
               "$Aborted] =!= $Aborted");
    /* its own targets still solve (the sign branches (C[1] -+ x)^2 are one family
     * under C[1] -> -C[1], so one or two branches may come back; each must verify) */
    check_all_branches("DSolve`NthAlgebraic[y'[x]^2 == 4 y[x], y, x]", "y'[x]^2 - 4 y[x]");
}


/* ---- M62 (§2.2.35, v0.253) ------------------------------------------------- */

/* TimeConstrained is an UPPER bound, nesting included.  Both enforcement layers used
 * to refund the inner call's time to the outer budget, so a nested 60 s inside a 1 s
 * ran to completion.  The assertion is that each form ABORTS, which it can only do if
 * the outer budget actually fired. */
static void t_m62_timeconstrained_clamps(void) {
    check_true("TimeConstrained[TimeConstrained[Do[Sin[1.0], {200000000}], 60, $Aborted], 1, "
               "$Aborted] === $Aborted");
    /* a shorter inner budget still wins */
    check_true("TimeConstrained[TimeConstrained[Do[Sin[1.0], {200000000}], 1, $Aborted], 60, "
               "$Aborted] === $Aborted");
    /* and a budget never truncates what fits inside it */
    check_true("TimeConstrained[Integrate[x^2, x], 30, $Aborted] === x^3/3");
}

/* An order-n general solution must carry exactly n DISTINCT constants.  ExactODE's
 * first-integral placeholder was one shared private symbol, so a DOUBLY-exact equation
 * merged the outer and inner constants and x y''' + 2 y'' == A x came back with two:
 * an incomplete family, whose residual is still exactly zero, so nothing but a count
 * can see it. */
static void t_m62_exactode_constant_count(void) {
    check_true("Length[Union[Cases[DSolve[x y'''[x] + 2 y''[x] == A x, y, x], C[_], Infinity]]] == 3");
    check_true("Length[Union[Cases[DSolve[x y'''[x] + 2 y''[x] == 0, y, x], C[_], Infinity]]] == 3");
    check_true("Module[{s = First[DSolve[x y'''[x] + 2 y''[x] == A x, y, x]]}, "
               "PossibleZeroQ[Simplify[(x y'''[x] + 2 y''[x] - A x) /. s]]]");
}

/* Integrate: x^p E^(a x^m) with p SYMBOLIC closes as an incomplete Gamma.  The general
 * stages did not decline on this shape, they searched (12.9 s per integral), which was
 * the whole cost of DSolve[y'' - y == x^n]. */
static void t_m62_gammapower(void) {
    check_form("Integrate[x^n E^(-x), x]", "-Gamma[1 + n, x]");
    check_true("FreeQ[Integrate[x^n E^(-x^2), x], Integrate]");
    check_true("PossibleZeroQ[Simplify[PowerExpand[D[Integrate[x^n E^x, x], x] - x^n E^x]]]");
    /* a NUMERIC exponent keeps its elementary / Erf answer */
    check_true("FreeQ[Integrate[x^2 E^(-x), x], Gamma]");
    check_true("FreeQ[Integrate[E^(-x^2), x], Gamma]");
    check_true("FreeQ[DSolve[y''[x] - y[x] == x^n, y, x], Integrate]");
}

/* A constant nested inside a Log is fitted by the sequential SCALAR-form fallback:
 * Solve's list form, which every multi-constant fit uses, cannot invert it, and the
 * whole method used to decline with its general solution already in hand. */
static void t_m62_sequential_constant_fit(void) {
    check_true("FreeQ[DSolve[{y''[x] + y'[x]^2 + y'[x] == 0, y[0] == 0, y'[0] == 1}, y, x], C]");
    /* the fitted answer meets the ODE and both conditions (it is Log[2 - E^(-x)]
     * for x > -Log[2], spelled -I Pi + Log[-2 + E^(-x)] when the general solution
     * carries Log[E^(-x) - C[1]]) */
    check_true("Module[{f = y /. DSolve[{y''[x] + y'[x]^2 + y'[x] == 0, y[0] == 0, y'[0] == 1}, "
               "y, x][[1]]}, Chop[N[{f[0], f'[0] - 1, f''[1/2] + f'[1/2]^2 + f'[1/2], "
               "f[1] - Log[2 - E^(-1)]}, 30]] == {0, 0, 0, 0}]");
    /* under-determined: exactly one constant survives */
    check_true("Length[Union[Cases[DSolve[{y''[x] + y'[x]^2 + y'[x] == 0, y[0] == 0}, y, x], "
               "C[_], Infinity]]] == 1");
    /* the fits the list form already handled are unchanged */
    check_form("DSolve[{y''[x] + y[x] == 0, y[0] == 0, y[Pi/2] == 1}, y, x]",
               "{{y -> Function[{x}, Sin[x]]}}");
    check_form("DSolve[{y''[x] + y[x] == 0, y[0] == 0, y[Pi] == 1}, y, x]", "{}");
}

/* ExactODE also detects a NONLINEAR total derivative, by peeling it over the jet
 * variables.  2 y y''' + 2(y+3y')y'' + 2 y'^2 has first integral (y^2)'' + (y^2)'. */
static void t_m62_nonlinear_exact(void) {
    check_true("Head[TimeConstrained[DSolve[2 y[x] y'''[x] + 2 (y[x] + 3 y'[x]) y''[x] "
               "+ 2 y'[x]^2 == Sin[x], y, x], 8, $Aborted]] === List");
    /* Verified, not pinned to a spelling: (y^2)'' == 0 has the family y = Sqrt[linear],
     * and which method claims it (hence whether it comes back as one branch or a +/-
     * pair, simplified or not) is a cascade-ordering detail. */
    check_true("Module[{s = DSolve[2 y[x] y''[x] + 2 y'[x]^2 == 0, y, x]}, "
               "Head[s] === List && Length[s] >= 1 && "
               "And @@ (PossibleZeroQ[Simplify[(2 y[x] y''[x] + 2 y'[x]^2) /. #]] & /@ s)]");
    /* not a total derivative -> declines */
    check_true("Head[DSolve`ExactODE[y''[x] + y[x]^2 == 0, y, x]] =!= List");
    /* an IVP is left to the specialists, which answer it better */
    check_form("DSolve[{y''[x] + 2 y[x] y'[x] == 0, y[0] == 0, y'[0] == 1}, y, x]",
               "{{y -> Function[{x}, Tanh[x]]}}");
}

/* The nonlinear peel is a general backstop, so its cascade slot is LAST before the
 * series fallbacks: from an earlier slot it preempted methods that answer the same
 * equations directly and far faster (2.1.2-1143 0.08 s -> 9.96 s for the identical
 * answer; 2.1.2-1168 5.2 s -> 7.4 s, across an 8 s budget). */
static void t_m62_peel_slot_latency(void) {
    check_true("MatchQ[TimeConstrained[DSolve[y[x] y'''[x] == y'[x] y''[x], y, x], 3, $Aborted], "
               "{{Rule[y, _Function]}}]");
    check_true("TimeConstrained[DSolve[y[x]^2 y'''[x] == (y'[x])^3, y, x], 8, $Aborted] =!= $Aborted");
}

/* AutonomousReduction: every stage-1 branch, the divided reduced ODE, implicit stage-1
 * relations solved for p, and the provably elliptic quadrature claimed early. */
static void t_autonomous_branches_elliptic(void) {
    /* y'' == cubic: both +-Sqrt branches, inert elliptic quadrature, fast */
    check_true("Length[DSolve[y''[x] == a0 + a1 y[x] + a2 y[x]^2 + a3 y[x]^3, y[x], x]] == 2");
    check_true("First[Timing[DSolve[y''[x] == a + b y[x] + 2 y[x]^3, y[x], x]]] < 2");
    /* p p' + f p^2 + g == 0 is Bernoulli once divided by p (arbitrary f, g) */
    check_true("Length[DSolve[g[y[x]] + f[y[x]] y'[x]^2 + y''[x] == 0, y[x], x]] == 2");
    /* p p' + f p + g p^2 == 0 is LINEAR once divided by p */
    check_form("Head[DSolve[f[y[x]] y'[x] + g[y[x]] y'[x]^2 + y''[x] == 0, y[x], x]]", "List");
    /* implicit stage 1 (-a y^2/2 - 1/Sqrt[1 + p^2] == C) solved for p */
    check_form("Head[DSolve[y''[x] == a y[x] (1 + y'[x]^2)^(3/2), y[x], x]]", "List");
    /* the singular stage-1 solution p == b +- I (radicand zero) is not an answer */
    check_true("FreeQ[DSolve[y''[x] == a y[x] (1 + (b - y'[x])^2)^(3/2), y[x], x], "
               "Complex[_, _]]");
}

/* ScalingReduction: homogeneous in y (u = y'/y) and isobaric (y = x^k u(Log[x])). */
static void t_scaling_reduction(void) {
    /* y-homogeneous with arbitrary coefficients: u' == g + f u (linear) */
    check_form("Head[DSolve`ScalingReduction[y[x] y''[x] == g[x] y[x]^2 + f[x] y[x] y'[x] + "
               "y'[x]^2, y, x]]", "List");
    /* y-homogeneous, constant coefficients: verified explicit answer */
    check_true("Module[{r = DSolve`ScalingReduction[y[x] y''[x] == 3 y[x]^2 + 2 y[x] y'[x] + "
               "2 y'[x]^2, y, x]}, ListQ[r] && And @@ (PossibleZeroQ[(y[x] y''[x] - 3 y[x]^2 - "
               "2 y[x] y'[x] - 2 y'[x]^2) /. #] & /@ r)]");
    /* isobaric k = 1: x^3 y'' == a (x y' - y)^2 */
    check_true("Module[{r = DSolve[x^3 y''[x] == a (x y'[x] - y[x])^2, y, x]}, ListQ[r] && "
               "And @@ (PossibleZeroQ[Together[(x^3 y''[x] - a (x y'[x] - y[x])^2) /. #]] & /@ r)]");
    /* isobaric k = -1/2: Lane-Emden index 5, inert elliptic relation in Sqrt[x] y */
    check_true("Module[{r = DSolve[x y''[x] + 2 y'[x] + x y[x]^5 == 0, y[x], x]}, "
               "Length[r] == 2 && !FreeQ[r, Log[x]] && !FreeQ[r, Sqrt[x] y[x]]]");
    /* translation along (1, 1): v = y - x makes it autonomous.  The v-equation's
     * separable stage now closes (its quadrature carries the stage-1 C[2], which the
     * integrator only reads as a parameter once symbolized), so the answer is the
     * explicit two-constant family y = -C[1] - 1/(C[2] (x + C[1])), verified by
     * back-substitution, where it used to be the two implicit relations in -x + y[x]
     * (and then nothing at all once the sub-solve outran its budget). */
    check_true("Module[{r = DSolve[2 y'[x] (y'[x] + 1) + (x - y[x]) y''[x] == 0, y[x], x]}, "
               "ListQ[r] && r =!= {} && !FreeQ[r, C[2]] && AllTrue[r, "
               "PossibleZeroQ[Together[(2 y'[x] (y'[x] + 1) + (x - y[x]) y''[x]) /. "
               /* Function @@ builds the Function AFTER the slot is filled: a literal
                * Function[{x}, ...] inside the slot function would have its x renamed
                * apart from the x the solution carries (capture avoidance, audit
                * Function#2), and the back-substitution would test nothing. */
               "y -> Function @@ {{x}, y[x] /. #}]] &]]");
    /* translation along (b, -a), reached ahead of the heuristic searches */
    check_true("ListQ[TimeConstrained[DSolve[(a x + b y[x]) y'[x]^3 + y''[x] == 0, y[x], x], "
               "120, $Aborted]]");
    /* not scale-invariant: declined */
    check_form("Head[DSolve`ScalingReduction[y''[x] == y[x]^2 + x, y, x]]",
               "DSolve`ScalingReduction");
}

/* Liouville implicit companion: non-closing / arbitrary quadratures kept inert. */
static void t_liouville_implicit(void) {
    check_form("Head[DSolve[f[x] y'[x] + g[y[x]] y'[x]^2 + y''[x] == 0, y[x], x]]", "List");
    check_true("!FreeQ[DSolve`Liouville[x y'[x] + y[x] y'[x]^2 + y''[x] == 0, y, x], Erf]");
}

/* ---- Nasser's v0.354 report: an automatic DSolve returns only solutions ---- *
 * (1) a linear ODE with no closed form found must not come back as a truncated
 * power series; (2) a speculative sub-solve's Integrate::nonelem must not leak;
 * (3-7) an autonomous 2nd-order ODE must not come back as a first integral still
 * carrying y' -- the autonomous reduction finishes it to a relation in x and y
 * alone (closed form when the quadrature is elementary, else inert).
 *
 * nasser_implicit_ok checks every branch of a {{G == C[1]}, ...} answer (p == +-Sqrt[...]
 * gives two) intrinsically: G(x, y) == C[1]
 * gives y' = p = -G_x/G_y (an inert Integrate[f, y] contributes f to G_y, by the
 * FTC) and y'' = p dp/dy; the ODE residual `res` (in Y, p, pp) must vanish at a
 * sample point.  Check[] must not fire: probe diagnostics are not user events. */
static void nasser_implicit_ok(const char* ode, const char* res, const char* sample) {
    char buf[1600];
    snprintf(buf, sizeof(buf),
        "With[{s = Check[DSolve[%s, y[x], x], $Failed]}, "
        "MatchQ[s, {{_Equal}..}] && FreeQ[s, Derivative] && FreeQ[s, SeriesData] && "
        "And @@ Table[Module[{l = s[[$bi, 1, 1]] /. y[x] -> Y, ly, p, pp}, "
        "ly = D[l /. Inactive[Integrate][_, Y] :> 0, Y] + "
        "Total[Cases[l, Inactive[Integrate][f_, Y] :> f, {0, Infinity}]]; "
        "p = -D[l, x]/ly; pp = p D[p, Y]; "
        "Abs[N[(%s) /. %s, 30]] < 10^-8], {$bi, Length[s]}]]", ode, res, sample);
    check_true(buf);
}
static void t_nasser_no_series(void) {
    /* Never a series answer.  Since SpecialFunctionTransform (linear coefficients
     * -> Kummer after the shift x -> x - 1/3) it is a verified closed form; an
     * unevaluated DSolve is the other admissible outcome. */
    check_true("With[{s = Check[DSolve[(3 x - 1) y''[x] - (3 x + 2) y'[x] + (6 x - 8) y[x] == 0, "
               "y, x], $Failed]}, Head[s] === DSolve || (FreeQ[s, SeriesData] && "
               "Abs[N[((3 x - 1) y''[x] - (3 x + 2) y'[x] + (6 x - 8) y[x]) /. s[[1]] "
               "/. {C[1] -> 6/5, C[2] -> 4/5, x -> 7/10}]] < 10^-8)]");
}
static void t_nasser_no_nonelem_leak(void) {
    check_true("Head[Check[DSolve[D[y'[x]/y[x], x] + 2 a Coth[y'[x]/y[x]] == 2 a^2, "
               "y[x], x], $Failed]] =!= $Failed");
    /* Liouville's explicit quadratures are probes: the method declines when one
     * does not close, so its Integrate::nonelem must not surface (v0.6764).  It
     * reached the user whenever an earlier method declined -- on Linux CI, for
     * the equation below, every run. */
    check_true("Check[DSolve`Liouville[3 (1 - y[x]) y[x] y''[x] == 2 (1 - 2 y[x]) y'[x]^2, y, x], "
               "$Failed] =!= $Failed");
}
static void t_nasser_autonomous_no_yprime(void) {
    nasser_implicit_ok("y''[x] + y[x]^3 == 0",
                       "pp + Y^3", "{Y -> 7/10, C[2] -> 13/10}");
    nasser_implicit_ok("y[x] y''[x] == b + a y'[x]^2", "Y pp - b - a p^2",
                       "{Y -> 7/10, C[2] -> 13/10, a -> 3/10, b -> 2/5}");
    nasser_implicit_ok("1 + y'[x]^2 + 2 y[x] y''[x] == 0", "1 + p^2 + 2 Y pp",
                       "{Y -> 7/10, C[2] -> 13/10}");
    nasser_implicit_ok("y[x]^2 y''[x] == a", "Y^2 pp - a",
                       "{Y -> 7/10, C[2] -> 13/10, a -> 3/10}");
    nasser_implicit_ok("3 (1 - y[x]) y[x] y''[x] == 2 (1 - 2 y[x]) y'[x]^2",
                       "3 (1 - Y) Y pp - 2 (1 - 2 Y) p^2", "{Y -> 7/10, C[2] -> 13/10}");
}
/* The SeriesData display splices a product coefficient into one flat Times, so a
 * negative compound coefficient prints as " - " (not "+ -1/6 (...)"). */
static void t_nasser_series_sign_display(void) {
    check_true("StringFreeQ[ToString[DSolve[(3 x - 1) y''[x] - (3 x + 2) y'[x] + (6 x - 8) y[x] == 0, "
               "y[x], x, Method -> \"PowerSeries\"]], \"+ -\"]");
}

/* ---- step / impulse forcing with a SYMBOLIC breakpoint ---- */
/* Integrate now closes g(t) UnitStep[t - a] (continuous antiderivative) and
 * g(t) DiracDelta[t - a] (sifting) indefinitely, so the integrating-factor form
 * is a closed form valid across the breakpoint: no causal convolution integral,
 * no leaked DSolve`vpS dummy.  Targets are the reference system's answers. */
/* A step-forced integrating-factor solution is collected by its steps, not
 * left over the common denominator E^t. */
static void t_step_forcing_collected(void) {
    check_true("(y[t] /. DSolve[{y'[t] + y[t] == UnitStep[t - 1], y[0] == 0}, y[t], t][[1]]) === "
               "(1 - E^(1 - t)) UnitStep[-1 + t]");
    check_true("With[{s = DSolve[{y'[t] + 2 y[t] == 3 UnitStep[t - 2], y[0] == 1}, y[t], t]}, "
               "Count[y[t] /. s[[1]], UnitStep[-2 + t], Infinity] == 1 && PossibleZeroQ[(y[t] /. s[[1]]) - "
               "(E^(-2 t) + 3/2 (1 - E^(4 - 2 t)) UnitStep[t - 2])]]");
}

static void t_step_impulse_symbolic_breakpoint(void) {
    check_true("With[{s = DSolve[{y'[t] + y[t] == UnitStep[t - a], y[0] == 0}, y[t], t]}, "
               "FreeQ[s, Integrate] && PossibleZeroQ[(y[t] /. s[[1]]) - "
               "(-UnitStep[-a] + E^a UnitStep[-a] - E^a UnitStep[t - a] + E^t UnitStep[t - a])/E^t]]");
    check_true("With[{s = DSolve[{y'[t] + y[t] == DiracDelta[t - a], y[0] == 0}, y[t], t]}, "
               "FreeQ[s, Integrate] && PossibleZeroQ[(y[t] /. s[[1]]) + "
               "E^(a - t) (HeavisideTheta[-a] - HeavisideTheta[t - a])]]");
    /* a decreasing step */
    check_true("With[{s = DSolve[{y'[t] + y[t] == UnitStep[a - t], y[0] == 0}, y[t], t]}, "
               "FreeQ[s, Integrate] && Abs[N[(y[t] /. s[[1]]) /. {a -> 2, t -> 1}] - "
               "(1 - E^-1)] < 1/10^10 && Abs[N[(y[t] /. s[[1]]) /. {a -> 1, t -> 3}] - "
               "(E^1 - 1) E^-3] < 1/10^10]");
}

/* ---- a piecewise-constant forcing is not a constant ---- */
/* ds_free_of read UnitStep[t - a] as t-free (its classical derivative is zero off
 * the breakpoint), so UndeterminedCoefficients returned y_p == UnitStep[t - a]
 * for y'' + y == UnitStep[t - a]: discontinuous at a, not a solution.  The
 * correct particular is (1 - Cos[t - a]) UnitStep[t - a]. */
static void t_step_forcing_not_constant(void) {
    check_true("PossibleZeroQ[(y[t] /. DSolve[y''[t] + y[t] == UnitStep[t - a], y[t], t][[1]] "
               "/. {C[1] -> 0, C[2] -> 0}) - (1 - Cos[t - a]) UnitStep[t - a]]");
    /* IVP: y = (1 - Cos[t - a]) UnitStep[t - a] for a > 0, 1 - Cos[t] for a < 0
     * (the reference's two ConditionalExpression branches), with no
     * Piecewise[{{Indeterminate, ..}}] step-derivative residue in the constants. */
    check_true("With[{s = DSolve[{y''[t] + y[t] == UnitStep[t - a], y[0] == 0, y'[0] == 0}, "
               "y[t], t]}, FreeQ[s, Indeterminate] && "
               "Abs[N[(y[t] /. s[[1]]) /. {a -> 1, t -> 3}] - (1 - Cos[2])] < 1/10^10 && "
               "Abs[N[(y[t] /. s[[1]]) /. {a -> 1, t -> 1/2}]] < 1/10^10 && "
               "Abs[N[(y[t] /. s[[1]]) /. {a -> -1, t -> 2}] - (1 - Cos[2])] < 1/10^10]");
    /* 2.2.16-1503: a step PULSE samples to zero almost everywhere, and the
     * numeric zero test read the forcing as homogeneous -> the wrong u == 0.
     * Reference values from NDSolve at k = 2: u(2) = 0.234986, u(4) = 1.386579. */
    check_true("With[{s = DSolve[{u''[t] + u'[t]/4 + u[t] == k (UnitStep[t - 3/2] - "
               "UnitStep[t - 5/2]), u[0] == 0, u'[0] == 0}, u, t]}, FreeQ[s, Integrate] && "
               "Abs[N[(u[2] /. s[[1]]) /. k -> 2] - 0.234986] < 1/10^4 && "
               "Abs[N[(u[4] /. s[[1]]) /. k -> 2] - 1.386579] < 1/10^4]");
}

/* ---- answers come back in their clean form (Nasser 4175 / 4408 / 4009) ---- */
static void t_clean_answer_forms(void) {
    /* E^x (Cos^2 + Sin^2) is E^x */
    check_true("With[{s = DSolve[{2 y1'[x] + y2'[x] - 4 y1[x] - y2[x] == E^x, "
               "y1'[x] + 3 y1[x] + y2[x] == 0}, {y1, y2}, x]}, "
               "FreeQ[s, Cos[x]^2] && FreeQ[s, Sin[x]^2]]");
    /* Cosh[y^2] + Sinh[y^2] is E^(y^2) */
    check_true("With[{s = DSolve[y'[x] == 1/(y[x] x + x^3 y[x]^3), y, x]}, "
               "FreeQ[s, Cosh] && FreeQ[s, Sinh] && !FreeQ[s, E^(y[x]^2)]]");
    /* the Whittaker recovery factor E^(x/2)/Sqrt[x] cancels into the basis */
    check_true("With[{s = DSolve[x^2 y''[x] + x (1 - x) y'[x] - 7 y[x] == 0, y, x]}, "
               "FreeQ[s, E] && FreeQ[s, Log] && !FreeQ[s, x^Sqrt[7]] && !FreeQ[s, x^(-Sqrt[7])]]");
}

/* ---- reduction of order with inert quadratures (§2.2.59/60) ---- */

/* Residual of an inert answer with every Inactive[Integrate] replaced by a free
 * symbol AFTER differentiation must vanish identically (exact Together) -- the
 * independent statement of the fundamental-theorem construction.  The body is
 * bound to `kb` (not `b`: the equations carry a parameter b). */
#define KS_EXACT(ode, residual)                                                      \
    "Module[{s = DSolve[" ode ", y, x], kb, r, zs, i},"                              \
    "  Head[s] === List && Length[s] >= 1 && !FreeQ[s, Inactive] &&"                 \
    "  (kb = s[[1]][[1]][[2]][[2]]; r = " residual ";"                               \
    "   zs = Reverse@SortBy[DeleteDuplicates@Cases[r, Inactive[Integrate][__], {0, Infinity}], LeafCount];" \
    "   For[i = 1, i <= Length[zs], i++,"                                            \
    "       r = r /. zs[[i]] -> ToExpression[\"ksz\" <> ToString[i]]];"              \
    "   FreeQ[r, Inactive] && Together[r] === 0)]"

static void t_known_solution_reduction(void) {
    /* y1 = 1/x with an ARBITRARY coefficient f (§2.2.60-5933) */
    check_true(KS_EXACT("x y''[x] + (2 + f[x] x) y'[x] + f[x] y[x] == 0",
                        "x D[kb, {x, 2}] + (2 + f[x] x) D[kb, x] + f[x] kb"));
    /* y1 = E^(b x), symbolic rate (§2.2.60-5968) */
    check_true(KS_EXACT("x^2 y''[x] + a y'[x] - b (b x^2 + a) y[x] == 0",
                        "x^2 D[kb, {x, 2}] + a D[kb, x] - b (b x^2 + a) kb"));
    /* forced, y1 = x (§2.2.59-5836): the particular closes to 1 */
    check_true(M61_VERIFY("y''[x] - x^2 y'[x] + x y[x] == x",
                          "D[b, {x, 2}] - x^2 D[b, x] + x b - x"));
}

/* missing y: the second quadrature is held inert, and no Integrate::nonelem
 * escapes the internal probe (§2.2.59-5880) */
static void t_reduce_order_inert(void) {
    check_true("Check[Module[{s = DSolve[f[x] y'[x] + y''[x] == 0, y, x]}, "
               "Head[s] === List && !FreeQ[s, Inactive[Integrate]]], False]");
    /* a radical trigonometric integrating factor is rationalised (§2.2.59-5857) */
    check_true("Module[{s = TimeConstrained[DSolve[(Cot[x] + Csc[x]) y'[x] + y''[x] == "
               "1 + a Csc[x], y, x], 30, $Aborted]}, Head[s] === List]");
    /* EulerCauchy on a constant leading coefficient declines silently */
    check_true("Check[Head[DSolve`EulerCauchy[(Cot[x] + Csc[x]) y'[x] + y''[x] == 1, y, x]] "
               "=!= List, False]");
}

/* ---- Nasser's 2026-11-03 report ---- */
/* Conditions given as a nested list {ode, {ic...}} are flattened, not dropped. */
static void t_nasser_nested_ic_list(void) {
    check_form("DSolve[{y'[x] == 2 x + 1, {y[0] == 3}}, y[x], x]",
               "{{y[x] -> 3 + x + x^2}}");
    check_true("FreeQ[DSolve[{x''[t] == 1/(1 + t)^3, {x[0] == 0, x'[0] == 0}}, x, t], C]");
    check_true("PossibleZeroQ[(x[t] /. DSolve[{x''[t] == 1/(1 + t)^3, "
               "{x[0] == 0, Derivative[1][x][0] == 0}}, x, t][[1]]) - (t/2 - 1/2 + 1/(2 (1 + t)))]");
    check_form("DSolve[{x^3 y'''[x] - 3 x^2 y''[x] + 6 x y'[x] - 6 y[x] == 0, "
               "{y[1] == 6, y'[1] == 14, y''[1] == 22}}, y, x]",
               "{{y -> Function[{x}, x + 2 x^2 + 3 x^3]}}");
    /* deeper nesting flattens too */
    check_form("DSolve[{{y'[x] == 2 x + 1}, {{y[0] == 3}}}, y[x], x]",
               "{{y[x] -> 3 + x + x^2}}");
}
/* SymmetricSquare's answer tidied: x^(2 (1/2 + a/2))/x -> x^a. */
static void t_nasser_symsquare_tidy(void) {
    check_form("DSolve[(1 - a^2) x y'[x] + 3 x^2 y''[x] + x^3 y'''[x] == 0, y, x]",
               "{{y -> Function[{x}, x^a C[1] + C[2] + C[3]/x^a]}}");
    check_true("Module[{s = DSolve[{(1 - a^2) x y'[x] + 3 x^2 y''[x] + x^3 y'''[x] == 0, "
               "{y[1] == 6, y'[1] == 14, y''[1] == 22}}, y, x]}, FreeQ[s, C] && "
               "PossibleZeroQ[(y[1] /. s[[1]]) - 6] && PossibleZeroQ[(y'[1] /. s[[1]]) - 14]]");
}
/* LowerDerivativeReduction: every branch, radical cleanup, Cauchy quadrature. */
static void t_nasser_lower_reduce(void) {
    /* the curvature equation: circles */
    check_true("Module[{ode = (1 + y'[x]^2) y'''[x] - 3 y'[x] y''[x]^2, s}, "
               "s = DSolve[ode == 0, y, x]; Length[s] >= 1 && FreeQ[s, DSolve | Integrate] && "
               "Abs[N[ode /. s[[1]] /. {C[1] -> 3/10, C[2] -> 7/10, C[3] -> 11/10, x -> 2/5}]] < 10^-10]");
    /* y'' y''' == a Sqrt[1 + b^2 y''^2]: two closed branches */
    check_true("Module[{ode = y''[x] y'''[x] - a Sqrt[1 + b^2 y''[x]^2], s}, "
               "s = DSolve[ode == 0, y, x]; Length[s] == 2 && FreeQ[s, DSolve | Integrate] && "
               "AllTrue[s, Abs[N[ode /. # /. {a -> 13/10, b -> 7/10, C[1] -> 3/10, C[2] -> 7/10, "
               "C[3] -> 11/10, x -> 2/5}]] < 10^-10 &]]");
    /* no Solve::nongen leaks from the separable inversion */
    check_true("Check[DSolve[q'[x] q[x] == a Sqrt[1 + b^2 q[x]^2], q, x]; True, False]");
}
/* k y'' == (1 + y'^2)^(3/2): y'/Sqrt[1 + y'^2] == (x + c)/k, so y' == u/Sqrt[1 - u^2]
 * with u == (x + c)/k for EVERY k -- the other root of the squared relation solves it
 * nowhere -- and y == C[2] - k Sqrt[1 - u^2] (convex for k > 0, concave for k < 0).
 * This used to come back as +Sqrt[k^2 - (x + c)^2], the k < 0 circle, for every k:
 * Solve returned both roots and the real-grid branch filter kept the one valid on
 * the grid's cut.  Checked: one branch, its residual zero at a real point inside the
 * domain for k of both signs, and the IVP y(0) == y'(0) == 0 is k - Sqrt[k^2 - x^2]
 * (sign k), whose sequential constant fit has to keep y(0) == 0 true. */
static void t_curvature_generic_branch(void) {
    check_true("Module[{s = DSolve[k y''[x] == (1 + y'[x]^2)^(3/2), y, x], r}, "
               "Length[s] == 1 && (r = (k y''[x] - (1 + y'[x]^2)^(3/2)) /. s[[1]]; "
               "AllTrue[{1, 2, -1, -2, 1/3}, "
               "Abs[N[r /. {k -> #, C[1] -> 1 - 1/(5 #), C[2] -> 0, x -> 1/2}]] < 10^-12 && "
               "Im[N[y'[1/2] /. s[[1]] /. {k -> #, C[1] -> 1 - 1/(5 #)}]] == 0 &])]");
    check_form("DSolve[{y''[x] == (1 + y'[x]^2)^(3/2), y[0] == 0, y'[0] == 0}, y, x]",
               "{{y -> Function[{x}, 1 - Sqrt[2 (1 + x) - (1 + x)^2]]}}");
    check_form("DSolve[{-y''[x] == (1 + y'[x]^2)^(3/2), y[0] == 0, y'[0] == 0}, y, x]",
               "{{y -> Function[{x}, -1 + Sqrt[2 (1 - x) - (1 - x)^2]]}}");
    check_true("Module[{s = DSolve[{2 y''[x] == (1 + y'[x]^2)^(3/2), y[0] == 0, y'[0] == 0}, "
               "y, x]}, Length[s] == 1 && PossibleZeroQ[(y[x] /. s[[1]]) - (2 - Sqrt[4 - x^2])]]");
}

/* #171: a DECIMAL characteristic polynomial.  The root of lam^2 + 1.3066666666666666
 * leaves a 2.2e-16 residual, which the exact zero test calls nonzero, so every root
 * had multiplicity 0 and LinearConstantCoefficients dropped its basis (the cascade
 * then returned a Bessel form singular at t = 0 and the IVP came back {}). */
static void t_decimal_constcoeff_roots(void) {
    check_true("Module[{s = DSolve[{y''[t] + 1.3066666666666666 y[t] == 0, y[0] == 0.4, "
               "y'[0] == 0.3}, y[t], t]}, Length[s] == 1 && FreeQ[s, BesselJ] && "
               "Abs[(y[t] /. s[[1]] /. t -> 0.7) - (0.4 Cos[1.1430952132988164 0.7] + "
               "0.2624453295839119 Sin[1.1430952132988164 0.7])] < 10^-9]");
    check_true("Module[{s = DSolve[y''[t] + 1.3 y[t] == 0, y[t], t]}, Length[s] == 1 && "
               "FreeQ[s, BesselJ] && !FreeQ[s, Cos]]");
    check_true("Module[{s = DSolve[y''[t] - 1.3 y[t] == 0, y[t], t]}, Length[s] == 1 && "
               "FreeQ[s, BesselJ]]");
    check_true("Module[{s = DSolve[y''[t] + 0.3 y'[t] + 1.7 y[t] == 0, y[t], t]}, "
               "Length[s] == 1 && FreeQ[s, BesselJ]]");
}

/* Decimal resonance, decimal linear systems (constants C[k]; a Jordan block at a
 * double eigenvalue that numerics computes as 2 +- 1e-8) and decimal Riccati: the
 * solutions are checked by residual at a point, not by printed form. */
static void t_decimal_resonance_and_systems(void) {
    check_true("Module[{s = DSolve[y''[x] + 1.8 y'[x] - 0.88 y[x] == Exp[0.4 x], y[x], x], f}, "
               "f = y[x] /. s[[1]]; Length[s] == 1 && "
               "Abs[(D[f,{x,2}] + 1.8 D[f,x] - 0.88 f - Exp[0.4 x]) /. {C[1]->0.7, C[2]->-1.3, x->0.9}] < 10^-9 && "
               "Abs[(f /. {C[1]->0, C[2]->0, x->1.}) - 0.0295858 E^0.4 8.] < 10^-3]");
    check_true("Module[{s = DSolve[y''[x] + 0.2 y'[x] + 0.01 y[x] == Exp[-0.1 x], y[x], x], f}, "
               "f = y[x] /. s[[1]]; Abs[(D[f,{x,2}] + 0.2 D[f,x] + 0.01 f - Exp[-0.1 x]) /. "
               "{C[1]->0.7, C[2]->-1.3, x->0.9}] < 10^-9]");
    check_true("Module[{s = DSolve[y''[x] - 0.4 y'[x] + 0.04 y[x] == Exp[0.2 x], y[x], x], f}, "
               "f = y[x] /. s[[1]]; Abs[(D[f,{x,2}] - 0.4 D[f,x] + 0.04 f - Exp[0.2 x]) /. "
               "{C[1]->0.7, C[2]->-1.3, x->0.9}] < 10^-9]");
    check_true("Module[{s = DSolve[y'''[x] - 3.79 y'[x] + 2.31 y[x] == Exp[1.5 x], y[x], x], f}, "
               "f = y[x] /. s[[1]]; Abs[(D[f,{x,3}] - 3.79 D[f,x] + 2.31 f - Exp[1.5 x]) /. "
               "{C[1]->0.7, C[2]->-1.3, C[3]->0.4, x->0.9}] < 10^-9]");
    check_true("Module[{s = DSolve[{x'[t] == 2.0 x[t] + y[t], y'[t] == 2.0 y[t]}, {x[t], y[t]}, t], "
               "xs, ys}, xs = x[t] /. s[[1]]; ys = y[t] /. s[[1]]; FreeQ[s, sysK] && !FreeQ[s, C[2]] && "
               "Abs[(D[xs, t] - 2.0 xs - ys) /. {C[1]->0.7, C[2]->0.2, t->0.3}] < 10^-9]");
    check_true("Module[{s = DSolve[{x'[t] == 1.5 x[t] + y[t], y'[t] == 0.5 y[t]}, {x[t], y[t]}, t]}, "
               "FreeQ[s, sysK] && !FreeQ[s, C[2]]]");
    check_true("Module[{s = DSolve[{x'[t] == 3.0 x[t] - y[t], y'[t] == x[t] + y[t], x[0] == 1, y[0] == 2}, "
               "{x[t], y[t]}, t]}, Abs[(x[t] /. s[[1]] /. t -> 0.5) - E^1. (1 - 0.5)] < 10^-6 && "
               "Abs[(y[t] /. s[[1]] /. t -> 0.5) - E^1. (2 - 0.5)] < 10^-6]");
    check_true("Module[{s = DSolve[y'[x] == 0.39 y[x] + 1.19 y[x]^2, y[x], x], f}, "
               "f = y[x] /. s[[1]]; Length[s] == 1 && Abs[(D[f,x] - 0.39 f - 1.19 f^2) /. "
               "{C[1]->0.7, x->0.9}] < 10^-9]");
}

/* The exact third-order ODE: no messages, and a combined held integrand. */
static void t_nasser_exact_inert_tidy(void) {
    check_true("Module[{ode = Sin[x] y[x] - 2 Cos[x] y'[x] - Sin[x] y''[x] + y'''[x] == Log[x], s}, "
               "s = Check[DSolve[ode, y, x], $Failed]; s =!= $Failed && "
               "!FreeQ[s, E^Cos[x] x^2 (-3 + 2 Log[x])]]");
}

/* E^(a + q Log[w]) == E^a w^q (the principal power), so an exponential or
 * hyperbolic of a logarithmic argument is algebraic.  The homogeneous quadrature
 * ArcSinh[y/x] == Log[x] + C[1] left y == x Sinh[C[1] + Log[x]], whose residual
 * x Cosh[u] - Sqrt[x^2 Cosh[u]^2] is not zero over C, and so failed the corpus
 * verifier (PossibleZeroQ, then PossibleZeroQ of PowerExpand) although the
 * solution is the polynomial (E^(2 C[1]) x^2 - 1)/(2 E^C[1]).  Section 2.2.8-741,
 * 2.2.37-3640, 2.2.37-3652. */
static void t_exp_log_answer_algebraic(void) {
    /* the general solution is algebraic: no Sinh, no Log */
    check_true("Module[{s = DSolve[x y'[x] == y[x] + Sqrt[x^2 + y[x]^2], y, x]}, "
               "FreeQ[s, Sinh | Log] && "
               "PossibleZeroQ[PowerExpand[Map[Factor, x D[y[x], x] - y[x] - Sqrt[x^2 + y[x]^2] "
               "/. s[[1]], {0, Infinity}]]]]");
    check_true("FreeQ[DSolve[x y'[x] - y[x] == Sqrt[9 x^2 + y[x]^2], y, x], Sinh | Log]");
    /* the IVP: C[1] == -ArcSinh[4/3] - Log[3] is a logarithm, E^C[1] == 1/9 */
    check_true("Module[{s = DSolve[{y'[x] == (y[x] - Sqrt[x^2 + y[x]^2])/x, y[3] == 4}, y, x]}, "
               "Length[s] == 1 && FreeQ[s, Sinh | Log | ArcSinh] && "
               "Expand[(y[x] /. s[[1]]) - (81 - x^2)/18] === 0]");
}

/* An integrating factor Exp[Integrate[r, x]] of a sum of logarithms is used in
 * its algebraic form: the exact potential of y^2 (x y' + y) Sqrt[x^4 + 1] == x
 * spent seconds on Integrate[E^(1/2 Log[x^4] - 1/2 Log[1 + x^4]) M, x] and
 * declined; with x^2/Sqrt[1 + x^4] it closes.  Section 2.2.8-753. */
static void t_integrating_factor_algebraic(void) {
    check_true("Module[{s = TimeConstrained[DSolve[y[x]^2 (y'[x] x + y[x]) Sqrt[x^4 + 1] == x, "
               "y, x], 30, $Aborted]}, ListQ[s] && Length[s] == 3 && "
               "AllTrue[s, PossibleZeroQ[(y[x]^2 (y'[x] x + y[x]) Sqrt[x^4 + 1] - x) /. #] &]]");
    check_true("Module[{s = TimeConstrained[DSolve[y[x] (y'[x] x + y[x]) Sqrt[x^2 + 1] == x, "
               "y, x], 30, $Aborted]}, ListQ[s] && Length[s] == 2 && "
               "AllTrue[s, PossibleZeroQ[(y[x] (y'[x] x + y[x]) Sqrt[x^2 + 1] - x) /. #] &]]");
}

/* An undetermined-coefficients particular A Cos[10 t] + B Sin[10 t] is accepted
 * once its residual EXPANDS to 0, and a tidier rewrite is checked with the zero
 * test, not Simplify: Simplify of the two residuals cost ~4 s, and the section
 * 2.2.10-915 record timed out under load. */
static void t_undetcoeff_residual_expand(void) {
    check_true("Module[{s = TimeConstrained[DSolve[2 x''[t] + 2 x'[t] + x[t] == 3 Sin[10 t], "
               "x, t], 3, $Aborted]}, ListQ[s] && "
               "PossibleZeroQ[(2 x''[t] + 2 x'[t] + x[t] - 3 Sin[10 t]) /. s[[1]]]]");
    check_true("Module[{s = TimeConstrained[DSolve[y''[t] + 3 y'[t] + 2 y[t] == t^2 Cos[12 t], "
               "y, t], 5, $Aborted]}, ListQ[s] && "
               "PossibleZeroQ[(y''[t] + 3 y'[t] + 2 y[t] - t^2 Cos[12 t]) /. s[[1]]]]");
}

/* Issue #161: a solver reads an equation between lists as the equations
 * between their elements -- {a, b} == {c, d} is a == c && b == d, recursively,
 * a non-list member broadcast, lists of unequal length False.  Expected values
 * are the reference kernel's answers. */
static void t_list_equations_thread(void) {
    check_form("DSolve[{x'[t], y'[t]} == {y[t], -x[t]}, {x, y}, t]",
               "{{x -> Function[{t}, C[1]*Cos[t] + C[2]*Sin[t]], y -> Function[{t}, C[2]*Cos[t] - C[1]*Sin[t]]}}");
    check_form("DSolve[{{x'[t], y'[t]} == {y[t], -x[t]}, {x[0], y[0]} == {0, 1}}, {x, y}, t]",
               "{{x -> Function[{t}, Sin[t]], y -> Function[{t}, Cos[t]]}}");
}

/* Issue #189: a symbolic oscillator is written with Cos/Sin at a real-looking
 * frequency (the roots +-Sqrt[-k m]/m never paired as conjugates), and a
 * conjugate pair takes the positive frequency (+C[2] Sin[t], not -C[2] Sin[t]).
 * A visibly complex frequency (y'''' == -k y) and a growth pair keep exponentials. */
static void t_issue189_symbolic_oscillator(void) {
    check_form("DSolve[y''[t] == -k/m y[t], y[t], t]",
               "{{y[t] -> C[1] Cos[(Sqrt[k] t)/Sqrt[m]] + C[2] Sin[(Sqrt[k] t)/Sqrt[m]]}}");
    check_form("DSolve[y''[t] == -y[t], y[t], t]",
               "{{y[t] -> C[1] Cos[t] + C[2] Sin[t]}}");
    check_form("DSolve[y''[t] + 2 y'[t] + 5 y[t] == 0, y[t], t]",
               "{{y[t] -> C[1] Cos[2 t]/E^t + C[2] Sin[2 t]/E^t}}");
    check_form("DSolve[{y''[t] == -k/m y[t], y[0] == 1, y'[0] == 0}, y[t], t]",
               "{{y[t] -> Cos[(Sqrt[k] t)/Sqrt[m]]}}");
    check_form("DSolve[y''[t] == k y[t], y[t], t]",
               "{{y[t] -> C[1]/E^(Sqrt[k] t) + E^(Sqrt[k] t) C[2]}}");
    check_form("DSolve[y''''[t] == -k y[t], y[t], t]",
               "{{y[t] -> E^(-I (-k)^(1/4) t) C[1] + E^(I (-k)^(1/4) t) C[2] + C[3]/E^((-k)^(1/4) t) + E^((-k)^(1/4) t) C[4]}}");
}

/* Issue #191: a decimal first-order IVP whose quadrature is non-elementary.
 * The decimal equation is solved through its exact form and the answer
 * numericalised; N of the settled Integrate used to re-run the integrator on
 * E^Cos[K] spelled 2.718281828459045^Cos[K] (rationalised to a different,
 * harder integrand) for ~70 s before returning it unchanged.  The answer is
 * unchanged; the 15 s bounds are loose (1.8-2 s measured, 70 s and 12 s before). */
static void t_issue191_decimal_nonelementary_ivp(void) {
    check_true("MatchQ[TimeConstrained[Quiet[DSolve[{y'[t] == Exp[Cos[t]] - 0.5, y[0] == 2}, y[t], t]], "
               "15, $Aborted], HoldPattern[{{y[t] -> 2.0 + Integrate[-0.5 + E^Cos[K_], {K_, 0.0, t}]}}]]");
    check_true("MatchQ[TimeConstrained[DSolve[{y'[x] == y[x] (2 + Cos[x] - y[x]), y[0] == 0.5}, y[x], x], "
               "15, $Aborted], HoldPattern[{{y[x] -> E^(2.0 x + Sin[x])/(2.0 + Integrate[E^(2.0 K_ + Sin[K_]), {K_, 0.0, x}])}}]]");
}

/* Issues #262 / #266: an IVP answered by an implicit relation is given as the
 * explicit LOCAL solution through the initial point when Solve inverts it to a
 * body meeting every condition and solving the ODE on both sides of the point;
 * the general solution keeps its implicit first integral. */
static void t_issue262_explicit_local_ivp(void) {
    check_form("DSolve[{y'[t] == 1/3 Sqrt[1 - y[t]^2], y[0] == 1/5}, y[t], t]",
               "{{y[t] -> Sin[t/3 + ArcSin[1/5]]}}");
    check_form("DSolve[{y'[t] == 1/3 Sqrt[1 - y[t]^2], y[0] == 1/5}, y, t]",
               "{{y -> Function[{t}, Sin[t/3 + ArcSin[1/5]]]}}");
    check_form("DSolve[{y''[t] == -Sin[y[t]], y[0] == 0, y'[0] == 1}, y[t], t]",
               "{{y[t] -> 2 JacobiAmplitude[t/2, 4]}}");
    check_form("DSolve[{y'[x] == Sqrt[1 - y[x]^2], y[0] == 0}, y[x], x]", "{{y[x] -> Sin[x]}}");
    check_form("DSolve[y'[t] == 1/3 Sqrt[1 - y[t]^2], y[t], t]",
               "{{-t/3 + ArcSin[y[t]] == C[1]}}");
}

/* Issue #289: a regular IVP at the branch point of a Bessel basis
 * (Sqrt[x] J/Y_nu[c x^k]).  The one-sided values of the basis at 0 are read
 * (BesselY of non-integer order has a series there; a cancelled leading
 * Laurent coefficient beside the constants C[k] reads as zero), but at an
 * ORDINARY point the fit must also hold from below: a basis that is complex
 * for x < 0 is the solution on x > 0 only, so another method answers with a
 * form valid on both sides, or DSolve stays unevaluated -- never {}. */
static void t_issue289_bessel_basis_ivp(void) {
    const char* solved[][2] = {
        { "y''[x] + x^2 y[x] == 0", "{y[0] == 1, y'[0] == -1}" },
        { "y''[x] + x^2 y[x] == 0", "{y[0] == 0, y'[0] == 1}" },
        { "y''[x] + x^4 y[x] == 0", "{y[0] == 0, y'[0] == 1}" },
    };
    for (size_t i = 0; i < sizeof solved / sizeof solved[0]; i++) {
        char buf[1024];
        snprintf(buf, sizeof buf,
            "Module[{s = DSolve[Join[{%s}, %s], y[x], x], nd, g}, "
            "MatchQ[s, {{y[x] -> _}}] && (g = y[x] /. s[[1]]; "
            "nd = NDSolve[Join[{%s}, %s], y, {x, -2, 2}]; "
            "Max[Table[Abs[N[g /. x -> t] - (y[t] /. nd[[1]])], {t, {-1.5, -0.5, 0.5, 1., 1.7}}]] < 10^-6)]",
            solved[i][0], solved[i][1], solved[i][0], solved[i][1]);
        check_true(buf);
    }
    /* odd powers: the Bessel fit holds on x > 0 only -- unevaluated, not {} */
    const char* declined[][2] = {
        { "y''[x] + x^3 y[x] == 0", "{y[0] == 1, y'[0] == 1}" },
        { "y''[x] - x^3 y[x] == 0", "{y[0] == 2, y'[0] == 1}" },
    };
    for (size_t i = 0; i < sizeof declined / sizeof declined[0]; i++) {
        char buf[512];
        snprintf(buf, sizeof buf, "DSolve[Join[{%s}, %s], y[x], x] =!= {}",
                 declined[i][0], declined[i][1]);
        check_true(buf);
    }
    /* a singular point keeps its one-sided fit */
    check_form("DSolve[{x y''[x] + y'[x] + x y[x] == 0, y[0] == 1}, y[x], x]",
               "{{y[x] -> BesselJ[0, x]}}");
}

int main(void) {
    /* The shared alarm(120) in test_utils.h is too short for this suite:
     * 293 tests, ~175 s measured (2026-10-26); the heavy ones are no-crash and
     * implicit-answer checks that were as slow at v0.350. */
    alarm(400);
    symtab_init();
    core_init();
    test_load_init_m();   /* match production: deriv.m rules + CRC integral tables */

    TEST(t_step_impulse_symbolic_breakpoint);
    TEST(t_step_forcing_collected);
    TEST(t_step_forcing_not_constant);
    TEST(t_clean_answer_forms);

    TEST(t_linear_first_order_general);
    TEST(t_linear_homogeneous_general);
    TEST(t_separable_general);
    TEST(t_quadrature_second_order_general);
    TEST(t_quadrature_first_order_general);
    TEST(t_ivp_linear_homogeneous);
    TEST(t_ivp_separable);
    TEST(t_ivp_linear_sin);
    TEST(t_pure_function_form);
    TEST(t_applied_form);
    TEST(t_method_quadrature);
    TEST(t_method_linear);
    TEST(t_method_separable);
    TEST(t_generated_parameters);
    TEST(t_bernoulli);
    TEST(t_bernoulli_negative_n);
    TEST(t_m64_bernoulli_irrational_exponent);
    TEST(t_homogeneous);
    TEST(t_exact);
    TEST(t_exact_value);
    TEST(t_clairaut_general);
    TEST(t_clairaut_singular);
    TEST(t_method_bernoulli);
    TEST(t_method_exact);
    TEST(t_cc_inhomogeneous);
    TEST(t_cc_real_roots);
    TEST(t_cc_complex_roots);
    TEST(t_cc_third_order);
    TEST(t_cc_repeated_root);
    TEST(t_cc_ivp);
    TEST(t_cc_bvp);
    TEST(t_bvp_overdetermined);
    TEST(t_bvp_underdetermined);
    TEST(t_bvp_system_overdetermined);
    TEST(t_bvp_undecided_keeps_general);
    TEST(t_method_constcoeff);
    TEST(t_euler_complex);
    TEST(t_euler_real);
    TEST(t_euler_repeated);
    TEST(t_euler_inhomogeneous);
    TEST(t_euler_inhomogeneous_complex);
    TEST(t_euler_regression_corpus);
    TEST(t_m34_corpus_cases);
    TEST(t_m35_piecewise_forcing);
    TEST(t_m36_separable_cubic_log);
    TEST(t_m37_fractional_power_branch);
    TEST(t_m37_abel_air);
    TEST(t_m38_forced_decay_wronskian);
    TEST(t_m39_nonhomog_vop);
    TEST(t_rischnorman_enum_cap_no_crash);
    TEST(t_trig_coeff_linear_first_order);
    TEST(t_linearizable_first_order);
    TEST(t_second_order_symmetry);
    TEST(t_change_of_variable);
    TEST(t_linear_coeff_normalization);
    TEST(t_system_varcoeff);
    TEST(t_system_autonomous);
    TEST(t_system_higher_order);
    TEST(t_method_euler);
    TEST(t_method_exactode);
    TEST(t_exactode_more);
    TEST(t_exactode_declines);
    TEST(t_exactode_auto);
    TEST(t_airy);
    TEST(t_bessel);
    TEST(t_bessel_modified);
    TEST(t_method_specialform);
    TEST(t_bessel_reducible);
    TEST(t_kovacic_highdegree_no_hang);
    TEST(t_hypergeometric_kummer);
    TEST(t_hypergeometric_kummer_degenerate);
    TEST(t_hypergeometric_kummer_shifted);
    TEST(t_hypergeometric_gauss);
    TEST(t_method_hypergeometric_kummer);
    TEST(t_hypergeometric_symbolic_a);
    TEST(t_hypergeometric_gauss_symbolic_ab);
    TEST(t_hypergeometric_integer_declines);
    /* M17: affine -> Gauss 2F1 + normal-form pre-pass */
    TEST(t_m17_affine_gauss);
    TEST(t_m17_gegenbauer_symbolic);
    TEST(t_m17_associated_legendre);
    TEST(t_m17_normalform_bessel);
    TEST(t_m17_affine_declines_confluent);
    TEST(t_m19_whittaker_confluent);
    TEST(t_m19_declines_integer_2mu);
    TEST(t_sf_transform);
    TEST(t_riemannp);
    TEST(t_ratsubst);
    TEST(t_m20_polyshift_402);
    TEST(t_m20_polyshift_371);
    TEST(t_m20_declines_nonlinear_base);
    TEST(t_m23_exact_radical);
    TEST(t_m24_trig_power_forcing);
    TEST(t_m24_complex_cuberoot_ivp);
    TEST(t_m52_symbolic_complex_root);
    TEST(t_m25_exact_erf);
    TEST(t_m25_kovacic_fundamental_set);
    TEST(t_m25_transcendental_frobenius);
    TEST(t_m26_distributions);
    TEST(t_m26_impulse_forcing);
    TEST(t_m26_general_forcing);
    TEST(t_m27_system_verify);
    TEST(t_m27_separable_inverse_constant);
    TEST(t_m27_ivp_family_intact);
    TEST(t_m28_bernoulli_hang_trig_substitution);
    TEST(t_m29_sec_floor_verifies);
    TEST(t_m30_linsys_irrational_forcing);
    TEST(t_m30_kovacic_inhomogeneous);
    TEST(t_m31_triangular_exp_forcing);
    TEST(t_m31_linsys_large_eigenvalue);
    /* M32: §2.2.12 IVP-fitter / Separable-implicit / Integrate-Erf-variable */
    TEST(t_m32_ivp_unsatisfiable_branch_dropped);
    TEST(t_m32_bvp_underdetermined_keeps_constant);
    TEST(t_m32_root_form_ivp);
    TEST(t_m32_separable_implicit_and_widened);
    TEST(t_m32_integrate_erf_variable);
    /* M33: §2.2.13 exact-method robustness (transcendental / denominator-clearing /
     * mu(y) trig + implicit-verify Together) and exact-vs-homogeneous IVP fall-through */
    TEST(t_m33_exact_transcendental);
    TEST(t_drift_ivp_singular_basis_and_exponents);
    TEST(t_m33_exact_rational_clear);
    TEST(t_m33_exact_mu_trig);
    TEST(t_m33_exact_homogeneous_ivp_fallthrough);
    /* M5: NormalForm + Kovacic + Frobenius/PowerSeries */
    TEST(t_normalform_bessel);
    TEST(t_normalform_const);
    TEST(t_normalform_declines);
    TEST(t_kovacic_case1_exp);
    TEST(t_kovacic_apparent_singularity);
    TEST(t_kovacic_case1_pole);
    TEST(t_kovacic_case2);
    TEST(t_kovacic_auto_closed_form);
    TEST(t_kovacic_declines);
    TEST(t_kovacic_legendre1);
    TEST(t_kovacic_legendre2);
    TEST(t_kovacic_chebyshev2);
    TEST(t_kovacic_complex_poles);
    TEST(t_kovacic_legendre_auto_closed_form);
    TEST(t_kovacic_case2_complex_pole_no_hang);
    TEST(t_method_operfactor);
    TEST(t_operfactor_more);
    TEST(t_operfactor_ivp);
    TEST(t_operfactor_declines);
    TEST(t_dfactor);
    TEST(t_operfactor_auto);
    TEST(t_powerseries_ordinary);
    TEST(t_powerseries_auto);
    TEST(t_frobenius_regsing_distinct);
    TEST(t_frobenius_regsing_log);
    TEST(t_frobenius_declines_irregular);
    TEST(t_sys_decoupled);
    TEST(t_sys_real_eigenvalues);
    TEST(t_sys_complex_ivp);
    TEST(t_sys_constant_forcing);
    TEST(t_sys_defective_singular);
    TEST(t_sys_defective_nontriangular);
    TEST(t_sys_triangular_varcoeff);
    TEST(t_sys_singular_forcing);
    TEST(t_sys_triangular_ivp);
    TEST(t_sys_varcoeff_coupled);
    TEST(t_sys_varcoeff_complex);
    TEST(t_sys_varcoeff_forced);
    TEST(t_sys_varcoeff_pinned_decline);
    TEST(t_eig_dirichlet);
    TEST(t_eig_neumann);
    TEST(t_eig_mixed);
    TEST(t_eig_no_misfire);
    TEST(t_reduce_order);
    TEST(t_fos_quadratic);
    TEST(t_fos_shifted);
    TEST(t_fos_distinct_coeff);
    TEST(t_fos_method);
    TEST(t_fos_stress);
    TEST(t_method_riccati);
    TEST(t_riccati_more);
    TEST(t_ivp_riccati);
    TEST(t_method_chini);
    TEST(t_chini_more);
    TEST(t_chini_locally_constant_coef);
    TEST(t_chini_linremoval);
    TEST(t_method_abel);
    TEST(t_method_lie);
    TEST(t_lie_declines);
    TEST(t_lie_undefined_function_declines);
    TEST(t_lie_linear_coefficients);
    TEST(t_lie_bivariate);
    TEST(t_lie_abaco1_product);
    TEST(t_lie_abaco2_similar);
    TEST(t_lie_function_sum);
    TEST(t_lie_abaco2_unique_unknown);
    TEST(t_lie_abaco2_order_zero);
    TEST(t_lie_chi);
    TEST(t_exact_xayb);
    TEST(t_auto_exp);
    TEST(t_auto_power);
    TEST(t_auto_reciprocal);
    TEST(t_auto_method);
    TEST(t_auto_elliptic_implicit);
    TEST(t_m58_order3);
    TEST(t_m59_implicit_firstintegral);
    TEST(t_auto_stress);
    TEST(t_not_holdall);
    TEST(t_pde_transport);
    TEST(t_pde_forcing);
    TEST(t_pde_zeroth_order);
    TEST(t_pde2_wave);
    TEST(t_pde2_laplace);
    TEST(t_pde2_mixed);
    TEST(t_pde2_repeated);
    TEST(t_pde2_distinct_asymmetric);
    TEST(t_pde2_pinned_and_declines);
    TEST(t_pdesep);
    TEST(t_pdeclassify);
    TEST(t_wave_dalembert);
    TEST(t_riccati_ivp_both_sides);
    TEST(t_inverse_orientation_ivp);
    TEST(t_heat_kernel);
    TEST(t_sys_pde_pinned_methods);
    TEST(t_pde_quasilinear);
    TEST(t_pde_clairaut);
    TEST(t_pde2_lower_order);
    TEST(t_pde_charpit);
    TEST(t_declines_unsupported);
    /* M9: backfill for thin methods */
    TEST(t_method_homogeneous);
    TEST(t_homogeneous_more);
    TEST(t_ivp_homogeneous);
    TEST(t_method_reduce_order);
    TEST(t_reduce_order_more);
    TEST(t_method_clairaut);
    TEST(t_clairaut_more);
    TEST(t_method_lagrange);
    TEST(t_lagrange_more);
    TEST(t_lagrange_declines);
    TEST(t_lagrange_singular);
    TEST(t_paramquad);
    TEST(t_nth_algebraic_binomial);
    TEST(t_clairaut_shift);
    TEST(t_solvableforx_linear);
    TEST(t_powerseries_more);
    TEST(t_homogeneous_algebraic);
    TEST(t_reduce_order_riccati);
    TEST(t_homogeneous_implicit);
    /* M9: SymPy deterministic parity gaps */
    TEST(t_method_factorable);
    TEST(t_factorable_more);
    TEST(t_factorable_declines);
    TEST(t_method_nth_algebraic);
    TEST(t_nth_algebraic_more);
    TEST(t_nth_algebraic_declines);
    TEST(t_method_lincoeff);
    TEST(t_lincoeff_more);
    TEST(t_lincoeff_declines);
    TEST(t_method_almostlinear);
    TEST(t_almostlinear_declines);
    TEST(t_method_sepreduced);
    TEST(t_sepreduced_declines);
    TEST(t_method_liouville);
    TEST(t_liouville_declines);
    TEST(t_method_undetcoeff);
    TEST(t_undetcoeff_declines);
    TEST(t_method_first_order_series);
    TEST(t_first_order_series_declines);
    TEST(t_series_ic_point);
    /* M18: reducible-mu integrating factor (2nd-order) */
    TEST(t_m18_mu_xy_caseA);
    TEST(t_m18_mu_xy_caseB);
    TEST(t_m18_auto_dispatch);
    TEST(t_m18_declines_linear);
    TEST(t_m18_trigtoexp_coth);
    TEST(t_m54_kovacic_missing_y_no_churn);
    TEST(t_m55_generalized_power_potential);
    /* M56: reducible mu(x,y') integrating factor -> first integral R == C[1] */
    TEST(t_m56_mu_xyp_caseA);
    TEST(t_m56_mu_xyp_caseC);
    TEST(t_m56_mu_xyp_caseD);
    TEST(t_m56_auto_dispatch);
    TEST(t_nasser_no_series);
    TEST(t_nasser_no_nonelem_leak);
    TEST(t_nasser_autonomous_no_yprime);
    TEST(t_nasser_series_sign_display);
    TEST(t_m56_declines_linear_and_ivp);
    TEST(t_m57_solvablefory);
    TEST(t_m57_gates);
    TEST(t_m57_solvableforx);

    /* M60: GeneralizedAiry + OperatorFactor order 2 / adjoint peel */
    TEST(t_m60_generalized_airy);
    TEST(t_m60_genairy_gauge);
    TEST(t_m60_genairy_symbolic);
    TEST(t_m60_genairy_gates);
    TEST(t_m60_operfactor_order2);
    TEST(t_m60_operfactor_order3);
    TEST(t_m60_dfactor_left);
    TEST(t_m60_operfactor_forced);
    TEST(t_m60_bessel_inverse_power);
    TEST(t_m61_inert_vop_bessel);
    TEST(t_m61_inert_vop_family);
    TEST(t_m61_inert_declines_series_basis);
    TEST(t_m61_inert_declines_ivp);
    TEST(t_m61_elementary_particular_unchanged);
    TEST(t_m61_inactive_ftc_contract);
    TEST(t_m61_autonomous_ivp_constant_fit);
    TEST(t_m61_autonomous_implicit_definite_fit);
    TEST(t_m61_separable_singular_ivp);
    TEST(t_tangent_line_ivp);
    TEST(t_implicit_ivp_active_integral);
    TEST(t_m61_clairaut_quadratic_in_y);
    TEST(t_m61_bounded_latency);

    TEST(t_m62_timeconstrained_clamps);
    TEST(t_m62_exactode_constant_count);
    TEST(t_m62_gammapower);
    TEST(t_m62_sequential_constant_fit);
    TEST(t_m62_nonlinear_exact);
    TEST(t_m62_peel_slot_latency);
    TEST(t_known_solution_reduction);
    TEST(t_reduce_order_inert);
    TEST(t_autonomous_branches_elliptic);
    TEST(t_scaling_reduction);
    TEST(t_liouville_implicit);
    TEST(t_nasser_nested_ic_list);
    TEST(t_nasser_symsquare_tidy);
    TEST(t_nasser_lower_reduce);
    TEST(t_nasser_exact_inert_tidy);
    TEST(t_exp_log_answer_algebraic);
    TEST(t_integrating_factor_algebraic);
    TEST(t_undetcoeff_residual_expand);
    TEST(t_list_equations_thread);
    TEST(t_curvature_generic_branch);
    TEST(t_decimal_constcoeff_roots);
    TEST(t_decimal_resonance_and_systems);
    TEST(t_issue189_symbolic_oscillator);
    TEST(t_issue191_decimal_nonelementary_ivp);
    TEST(t_issue262_explicit_local_ivp);
    TEST(t_issue289_bessel_basis_ivp);

    printf("\nAll DSolve tests passed.\n");
    return 0;
}
