/* test_dsolve_pde_cauchy.c — DSolve`PDECauchy (src/calculus/dsolve_pde_cauchy.c):
 * the Cauchy problem for a first-order PDE with data on a curve or hypersurface
 * (wave W3 of DSOLVE_PDE_PLAN.md).  The general solution's arbitrary function is
 * fixed by restricting the invariants to the data surface and inverting them;
 * every inversion branch and every root of an implicit relation is a candidate,
 * kept only when it satisfies the PDE and the condition.
 *
 * Every answer is re-checked here, independently of the method's own
 * verification, by back-substitution into the PDE AND the condition (pdeOK);
 * a Cauchy answer has no arbitrary function left (noC).  The declines cover data
 * on a characteristic, derivative data, two conditions, a second-order PDE, an
 * ill-posed branch, and malformed input.
 */
#include "eval.h"
#include "parse.h"
#include "expr.h"
#include "symtab.h"
#include "core.h"
#include "print.h"
#include "test_utils.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static void assert_true(const char* cond) { assert_eval_eq(cond, "True", 0); }

static void define_helpers(void) {
    const char* defs[] = {
        /* the PDE and the condition hold for the first solution */
        "pdeOK[eqs_, sol_, u_, vars_] := Head[sol] === List && Length[sol] >= 1 && MatchQ[sol[[1, 1]], _Rule] &&"
        " Module[{f = Function @@ {vars, (u @@ vars) /. sol[[1]]}},"
        " And @@ (PossibleZeroQ[(#[[1]] - #[[2]]) /. u -> f] & /@ Flatten[{eqs}])]",
        "sol2[e_] := TimeConstrained[DSolve[e, u[x,y], {x,y}], 30]",
        "ok2[e_] := pdeOK[e, sol2[e], u, {x,y}]",
        "okT[e_] := pdeOK[e, TimeConstrained[DSolve[e, u[x,t], {x,t}], 30], u, {x,t}]",
        "ok3[e_] := pdeOK[e, TimeConstrained[DSolve[e, w[x,y,z], {x,y,z}], 30], w, {x,y,z}]",
        "pin2[e_] := pdeOK[e, DSolve`PDECauchy[e, u[x,y], {x,y}], u, {x,y}]",
        "no2[e_] := Head[DSolve`PDECauchy[e, u[x,y], {x,y}]] === DSolve`PDECauchy",
        "noC[s_] := FreeQ[s, C]",
        NULL };
    for (int i = 0; defs[i]; i++) {
        Expr* e = parse_expression(defs[i]);
        Expr* r = evaluate(e);
        expr_free(e); expr_free(r);
    }
}

/* ---- linear, constant coefficients (Abbasi 2.1) ---------------------------- */
static void test_constant_coefficients(void) {
    /* pde-4: damped transport */
    assert_true("pdeOK[{D[u[t,x],t] + D[u[t,x],x] + u[t,x]/2 == 0, u[0,x] == ArcTan[x]},"
                " DSolve[{D[u[t,x],t] + D[u[t,x],x] + u[t,x]/2 == 0, u[0,x] == ArcTan[x]}, u[t,x], {t,x}], u, {t,x}]");
    /* pde-5 */
    assert_true("pdeOK[{D[u[t,x],t] - 4 D[u[t,x],x] + u[t,x] == 0, u[0,x] == 1/(1+x^2)},"
                " DSolve[{D[u[t,x],t] - 4 D[u[t,x],x] + u[t,x] == 0, u[0,x] == 1/(1+x^2)}, u[t,x], {t,x}], u, {t,x}]");
    /* pde-6: forced */
    assert_true("pdeOK[{D[u[t,x],t] + 2 D[u[t,x],x] == Sin[x], u[0,x] == Sin[x]},"
                " DSolve[{D[u[t,x],t] + 2 D[u[t,x],x] == Sin[x], u[0,x] == Sin[x]}, u[t,x], {t,x}], u, {t,x}]");
    /* pde-31: data on the x-axis, characteristic direction (1, -1) */
    assert_true("ok2[{D[u[x,y],x] - D[u[x,y],y] == 1, u[x,0] == x^2}]");
    assert_true("sol2[{D[u[x,y],x] - D[u[x,y],y] == 1, u[x,0] == x^2}] === {{u[x,y] -> -y + (x + y)^2}}");
    /* pde-17: a symbolic speed and the user's own f */
    assert_true("okT[{D[u[x,t],t] + c D[u[x,t],x] == Exp[2 x], u[x,0] == f[x]}]");
}

/* ---- linear, variable coefficients ----------------------------------------- */
static void test_variable_coefficients(void) {
    /* pde-8: invariant x E^t, inverted through Log */
    assert_true("okT[{D[u[x,t],t] - x D[u[x,t],x] == 0, u[x,0] == 1/(1+x^2)}]");
    /* pde-9 */
    assert_true("okT[{D[u[x,t],t] + (1 - 2 t) D[u[x,t],x] == 0, u[x,0] == 1/(1+x^2)}]");
    /* pde-18: semilinear, integrated along t (no square-root curve) */
    assert_true("okT[{D[u[x,t],t] + 3 t D[u[x,t],x] == u[x,t], u[x,0] == f[x]}]");
    assert_true("TimeConstrained[DSolve[{D[u[x,t],t] + 3 t D[u[x,t],x] == u[x,t], u[x,0] == f[x]}, u[x,t], {x,t}], 30]"
                " === {{u[x,t] -> E^t f[-3 t^2/2 + x]}}");
    /* pde-47: data on the y-axis */
    assert_true("ok2[{D[u[x,y],x] + x D[u[x,y],y] == 0, u[0,y] == Sin[y]}]");
    /* pde-49, pde-58, pde-59: inhomogeneous, data on x == 0 and on x == 1 */
    assert_true("ok2[{D[u[x,y],x] + x D[u[x,y],y] == (y - x^2/2)^2, u[0,y] == Exp[y]}]");
    assert_true("ok2[{D[u[x,y],x] + x D[u[x,y],y] == y, u[0,y] == y^2}]");
    assert_true("ok2[{D[u[x,y],x] + x D[u[x,y],y] == y, u[1,y] == 2 y}]");
    /* pde-52: an integrating factor and a Log invariant */
    assert_true("ok2[{x D[u[x,y],x] + (x + y) D[u[x,y],y] == u[x,y] + 1, u[x,0] == x^2}]");
    /* pde-62, pde-63, pde-64 */
    assert_true("ok2[{2 x D[u[x,y],x] + (x + 1) D[u[x,y],y] == y, u[1,y] == 2 y}]");
    assert_true("ok2[{x D[u[x,y],x] + y D[u[x,y],y] == x^2 + y^2, u[x,1] == x^2}]");
    assert_true("ok2[{y^2 D[u[x,y],x] + x y D[u[x,y],y] == x, u[x,1] == x^2}]");
    /* the answer carries no arbitrary function */
    assert_true("noC[sol2[{y^2 D[u[x,y],x] + x y D[u[x,y],y] == x, u[x,1] == x^2}]]");
}

/* ---- data on a curve, and the branch the data selects -------------------- */
static void test_curves_and_branches(void) {
    /* pde-46: data on the parabola y == x^2 */
    assert_true("sol2[{x D[u[x,y],x] + y D[u[x,y],y] == 0, u[x,x^2] == 2}] === {{u[x,y] -> 2}}");
    /* pde-50 */
    assert_true("ok2[{x D[u[x,y],x] + y D[u[x,y],y] == u[x,y] + 1, u[x,x^2] == x^2}]");
    /* a parabolic invariant y - x^2 met on y == 0: two inversion branches
     * s = +-Sqrt[-z], both giving C[1][z] == -z */
    assert_true("ok2[{D[u[x,y],x] + 2 x D[u[x,y],y] == 0, u[x,0] == x^2}]");
    /* the same data written with u on the right, and as a residual */
    assert_true("ok2[{D[u[x,y],x] + 2 x D[u[x,y],y] == 0, x^2 == u[x,0]}]");
    assert_true("ok2[{D[u[x,y],x] + 2 x D[u[x,y],y] == 0, u[x,0] - x^2 == 0}]");
    /* odd data on that curve has no smooth solution near y == 0 (Sqrt[x^2] is
     * not x): neither branch satisfies the condition, so no answer */
    assert_true("no2[{D[u[x,y],x] + 2 x D[u[x,y],y] == 0, u[x,0] == x}]");
}

/* ---- quasilinear: an implicit general solution solved for u -------------- */
static void test_quasilinear(void) {
    /* pde-66: u_x + u u_y == 1 */
    assert_true("ok2[{D[u[x,y],x] + u[x,y] D[u[x,y],y] == 1, u[0,y] == a y}]");
    /* pde-61 */
    assert_true("ok2[{(y + u[x,y]) D[u[x,y],x] + y D[u[x,y],y] == x - y, u[x,1] == 1 + x}]");
    assert_true("sol2[{(y + u[x,y]) D[u[x,y],x] + y D[u[x,y],y] == x - y, u[x,1] == 1 + x}] === "
                "{{u[x,y] -> x + 2/y - y}}");
    /* pde-33: an exponential nonlinearity; the implicit relation E^u - x ==
     * C[1][y/x] is inverted on its principal branch (the 2 Pi I C[k] of Solve's
     * Log dropped), data on the parabola y == x^2 */
    assert_true("ok2[{x D[u[x,y],x] + y D[u[x,y],y] == x Exp[-u[x,y]], u[x,x^2] == 0}]");
    assert_true("sol2[{x D[u[x,y],x] + y D[u[x,y],y] == x Exp[-u[x,y]], u[x,x^2] == 0}] === "
                "{{u[x,y] -> Log[1 + x - y/x]}}");
    /* pde-30: data on the line y == 2 x, a square root */
    assert_true("ok2[{u[x,y] (x + y) D[u[x,y],x] + u[x,y] (x - y) D[u[x,y],y] == x^2 + y^2, u[x,2 x] == 0}]");
}

/* ---- nonlinear: the envelope of a complete integral ------------------------ */
static void test_envelope(void) {
    /* pde-21, Clairaut: u = a x + b y + (a^2 + b^2)/2; the strip on y == 0 gives
     * a = -s, b = +-1 and the envelope two solutions (1 - x^2)/2 +- y */
    assert_true("With[{s = sol2[{u[x,y] == x D[u[x,y],x] + y D[u[x,y],y] + (D[u[x,y],x]^2 + D[u[x,y],y]^2)/2,"
                " u[x,0] == (1 - x^2)/2}]}, Length[s] == 2 && Sort[Expand[u[x,y] /. s]] === Sort[{1/2 - x^2/2 + y, 1/2 - x^2/2 - y}]]");
    assert_true("ok2[{u[x,y] == x D[u[x,y],x] + y D[u[x,y],y] + (D[u[x,y],x]^2 + D[u[x,y],y]^2)/2, u[x,0] == (1 - x^2)/2}]");
    /* every returned solution satisfies the PDE and the condition */
    assert_true("With[{e = {u[x,y] == x D[u[x,y],x] + y D[u[x,y],y] + (D[u[x,y],x]^2 + D[u[x,y],y]^2)/2,"
                " u[x,0] == (1 - x^2)/2}}, And @@ (pdeOK[e, {#}, u, {x,y}] & /@ sol2[e])]");
    /* a degenerate strip: the data is itself a plane of the family */
    assert_true("ok2[{u[x,y] == x D[u[x,y],x] + y D[u[x,y],y] + D[u[x,y],x] D[u[x,y],y], u[x,0] == x}]");
    /* a linear problem still has one solution */
    assert_true("Length[sol2[{D[u[x,y],x] + 2 x D[u[x,y],y] == 0, u[x,0] == x^2}]] == 1");
}

/* ---- three variables: data on a plane ------------------------------------- */
static void test_three_variables(void) {
    assert_true("ok3[{D[w[x,y,z],x] + D[w[x,y,z],y] + D[w[x,y,z],z] == 0, w[x,y,0] == x y}]");
    assert_true("ok3[{x D[w[x,y,z],x] + y D[w[x,y,z],y] + z D[w[x,y,z],z] == 0, w[x,y,1] == x + y}]");
    assert_true("ok3[{D[w[x,y,z],z] + y D[w[x,y,z],x] == w[x,y,z], w[x,y,0] == Sin[x] y}]");
}

/* ---- the pinned method, Method, and the answer's form ---------------------- */
static void test_pinned(void) {
    assert_true("pin2[{D[u[x,y],x] + x D[u[x,y],y] == 0, u[0,y] == Sin[y]}]");
    assert_true("pin2[{D[u[x,y],x] + u[x,y] D[u[x,y],y] == 1, u[0,y] == a y}]");
    assert_true("pdeOK[{D[u[x,y],x] + x D[u[x,y],y] == 0, u[0,y] == Sin[y]},"
                " DSolve[{D[u[x,y],x] + x D[u[x,y],y] == 0, u[0,y] == Sin[y]}, u[x,y], {x,y}, Method -> \"PDECauchy\"],"
                " u, {x,y}]");
    /* a bare u gives a pure function */
    assert_true("MatchQ[DSolve[{D[u[x,y],x] + x D[u[x,y],y] == 0, u[0,y] == Sin[y]}, u, {x,y}],"
                " {{u -> _Function}}]");
    assert_true("MatchQ[DSolve[{D[u[x,y],x] + x D[u[x,y],y] == 0, u[0,y] == Sin[y]}, u, {x,y}],"
                " {{u -> f_Function}} /; PossibleZeroQ[f[0, y] - Sin[y]]]");
}

/* ---- declines -------------------------------------------------------------- */
static void test_declines(void) {
    /* data on a characteristic (x - y is constant on y == x) */
    assert_true("no2[{D[u[x,y],x] + D[u[x,y],y] == 0, u[x,x] == x^2}]");
    /* derivative data */
    assert_true("no2[{D[u[x,y],x] + D[u[x,y],y] == 0, Derivative[0,1][u][x,0] == x}]");
    /* two conditions */
    assert_true("no2[{D[u[x,y],x] + D[u[x,y],y] == 0, u[x,0] == x, u[0,y] == y}]");
    /* second order */
    assert_true("no2[{D[u[x,y],{x,2}] - D[u[x,y],y] == 0, u[x,0] == Sin[x]}]");
    /* data depending on a variable that is not a parameter of the curve */
    assert_true("no2[{D[u[x,y],x] + D[u[x,y],y] == 0, u[x,0] == x + y}]");
    /* no condition at all, and an ODE */
    assert_true("no2[{D[u[x,y],x] + D[u[x,y],y] == 0}]");
    assert_true("Head[DSolve`PDECauchy[{y'[x] == y[x], y[0] == 1}, y[x], x]] === DSolve`PDECauchy");
    /* the general solution does not invert (the reference's pde-34: u_t + u u_x == x,
     * u(x, 0) == f[x]) */
    assert_true("Head[DSolve`PDECauchy[{D[u[x,t],t] + u[x,t] D[u[x,t],x] == x, u[x,0] == f[x]}, u[x,t], {x,t}]]"
                " === DSolve`PDECauchy");
    /* malformed */
    assert_true("Head[DSolve`PDECauchy[]] === DSolve`PDECauchy");
    assert_true("Head[DSolve`PDECauchy[1, 2, 3]] === DSolve`PDECauchy");
}

int main(void) {
    symtab_init();
    core_init();
    test_load_init_m();
    define_helpers();
    TEST(test_constant_coefficients);
    TEST(test_variable_coefficients);
    TEST(test_curves_and_branches);
    TEST(test_quasilinear);
    TEST(test_envelope);
    TEST(test_three_variables);
    TEST(test_pinned);
    TEST(test_declines);
    printf("All PDE Cauchy tests passed.\n");
    return 0;
}
