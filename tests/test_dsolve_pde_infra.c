/* test_dsolve_pde_infra.c — the shared PDE substrate of DSolve (wave W0 of
 * DSOLVE_PDE_PLAN.md):
 *
 *   W0.1  n independent variables: multi-index enumeration, placeholders, the
 *         n-variable verifier (exercised through DSolve`PDECheck);
 *   W0.2  the shared condition splitter (ds_pde_split_conditions) and the
 *         check of every condition against the user's own data;
 *   W0.3  arbitrary functions C[k][a1, ..., am] of every arity, pinned to
 *         nonlinear, non-separable test functions -- wrong answers refused;
 *   W0.4  definite inert quadratures: D's Leibniz rule over an indexed dummy
 *         K[1], PossibleZeroQ's linearity merge of inert integrals, and the
 *         constant-coefficient first-order method's inert answers;
 *   W0.5  Method -> "<PDE method>" pinning, and declines across the ODE/PDE
 *         divide.
 *
 * Every positive DSolve answer here is re-checked by back-substitution in the
 * test (pdeOK), independently of the method's own verification.
 */
#include "eval.h"
#include "parse.h"
#include "expr.h"
#include "symtab.h"
#include "core.h"
#include "print.h"
#include "sym_intern.h"
#include "test_utils.h"
#include "dsolve_common.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static void assert_true(const char* cond) { assert_eval_eq(cond, "True", 0); }

/* pdeOK[eqs, sol, u, vars]: every equation (PDE and conditions) holds for the
 * first solution, with each arbitrary function C[k] replaced by a nonlinear
 * function of all its arguments (independent of the method's own pinning). */
static void define_helpers(void) {
    Expr* e = parse_expression(
        "pdeOK[eqs_, sol_, u_, vars_] := Module[{f = Function @@ {vars, "
        "((u @@ vars) /. sol[[1]]) /. C[k_][a___] :> Exp[k + Range[Length[{a}]] . {a}/7] + Total[{a}]^3}},"
        " And @@ (PossibleZeroQ[(#[[1]] - #[[2]]) /. u -> f] & /@ Flatten[{eqs}])]");
    Expr* r = evaluate(e);
    expr_free(e); expr_free(r);
}

/* ---------------------------------------------------------------- W0.1 -- */

static void test_multi_indices(void) {
    size_t n = 0;
    int* a = ds_pde_multi_indices(2, 2, &n);
    ASSERT(n == 5);
    /* highest order first; within an order lexicographically descending */
    int want2[] = { 2,0, 1,1, 0,2, 1,0, 0,1 };
    ASSERT(memcmp(a, want2, sizeof want2) == 0);
    free(a);

    a = ds_pde_multi_indices(3, 2, &n);
    ASSERT(n == 9);                       /* 6 of order 2 + 3 of order 1 */
    ASSERT(a[0] == 2 && a[1] == 0 && a[2] == 0);
    ASSERT(a[24] == 0 && a[25] == 0 && a[26] == 1);
    for (size_t k = 0; k < n; k++) {      /* every index has order 1 or 2 */
        int s = a[3 * k] + a[3 * k + 1] + a[3 * k + 2];
        ASSERT(s >= 1 && s <= 2);
    }
    free(a);

    a = ds_pde_multi_indices(4, 1, &n);
    ASSERT(n == 4);
    free(a);
    a = ds_pde_multi_indices(4, 3, &n);
    ASSERT(n == 34);                      /* C(4+3,3) - 1 */
    free(a);

    ASSERT(ds_pde_multi_indices(0, 2, &n) == NULL && n == 0);
    ASSERT(ds_pde_multi_indices(3, 0, &n) == NULL && n == 0);
}

static void test_placeholder_names(void) {
    int a[] = { 1, 0, 2 };
    ASSERT(strcmp(ds_pde_dsym(a, 3), "DSolve`pdeD1_0_2") == 0);
    /* interned: the same multi-index gives the same pointer */
    ASSERT(ds_pde_dsym(a, 3) == ds_pde_dsym(a, 3));
    int b[] = { 0, 1 };
    ASSERT(strcmp(ds_pde_dsym(b, 2), "DSolve`pdeD0_1") == 0);
}

static void test_verify_three_and_four_variables(void) {
    /* a w_x + b w_y + c w_z == 0: an arbitrary function of the two invariants */
    assert_true("DSolve`PDECheck[a D[w[x,y,z],x] + b D[w[x,y,z],y] + c D[w[x,y,z],z] == 0, "
                "w[x,y,z], {x,y,z}, {w[x,y,z] -> C[1][b x - a y, c x - a z]}]");
    /* ...the Function form of the same answer */
    assert_true("DSolve`PDECheck[a D[w[x,y,z],x] + b D[w[x,y,z],y] + c D[w[x,y,z],z] == 0, "
                "w, {x,y,z}, {w -> Function[{x,y,z}, C[1][b x - a y, c x - a z]]}]");
    /* a sum of one-argument arbitrary functions of invariants is a solution too */
    assert_true("DSolve`PDECheck[a D[w[x,y,z],x] + b D[w[x,y,z],y] + c D[w[x,y,z],z] == 0, "
                "w[x,y,z], {x,y,z}, {w[x,y,z] -> C[1][b x - a y] + C[2][c x - a z]}]");
    /* four variables */
    assert_true("DSolve`PDECheck[D[w[x,y,z,t],x] + D[w[x,y,z,t],y] + D[w[x,y,z,t],z] + D[w[x,y,z,t],t] == 0, "
                "w[x,y,z,t], {x,y,z,t}, {w[x,y,z,t] -> C[1][x - y, y - z, z - t]}]");
    /* second order in three variables: the 3-D Laplacian */
    assert_true("DSolve`PDECheck[D[u[x,y,z],{x,2}] + D[u[x,y,z],{y,2}] + D[u[x,y,z],{z,2}] == 0, "
                "u[x,y,z], {x,y,z}, {u[x,y,z] -> 1/Sqrt[x^2 + y^2 + z^2]}]");
    /* a mixed third derivative in three variables */
    assert_true("DSolve`PDECheck[D[u[x,y,z],x,y,z] == 1, u[x,y,z], {x,y,z}, "
                "{u[x,y,z] -> x y z + C[1][x, y] + C[2][y, z]}]");
}

/* ---------------------------------------------------------------- W0.3 -- */

static void test_wrong_answers_refused(void) {
    /* the second invariant has the wrong sign */
    assert_true("!DSolve`PDECheck[a D[w[x,y,z],x] + b D[w[x,y,z],y] + c D[w[x,y,z],z] == 0, "
                "w[x,y,z], {x,y,z}, {w[x,y,z] -> C[1][b x - a y, c x + a z]}]");
    /* x + y is not an invariant of w_x + w_y + w_z == 0 */
    assert_true("!DSolve`PDECheck[D[w[x,y,z],x] + D[w[x,y,z],y] + D[w[x,y,z],z] == 0, "
                "w[x,y,z], {x,y,z}, {w[x,y,z] -> C[1][x - y, x + z]}]");
    /* a wrong 4-variable answer */
    assert_true("!DSolve`PDECheck[D[w[x,y,z,t],x] + D[w[x,y,z,t],y] + D[w[x,y,z,t],z] + D[w[x,y,z,t],t] == 0, "
                "w[x,y,z,t], {x,y,z,t}, {w[x,y,z,t] -> C[1][x - y, y + z, z - t]}]");
    /* a missing integrating factor: w_x + w_y + w_z == w needs E^x */
    assert_true("!DSolve`PDECheck[D[w[x,y,z],x] + D[w[x,y,z],y] + D[w[x,y,z],z] == w[x,y,z], "
                "w[x,y,z], {x,y,z}, {w[x,y,z] -> C[1][x - y, x - z]}]");
    assert_true("DSolve`PDECheck[D[w[x,y,z],x] + D[w[x,y,z],y] + D[w[x,y,z],z] == w[x,y,z], "
                "w[x,y,z], {x,y,z}, {w[x,y,z] -> E^x C[1][x - y, x - z]}]");
    /* a one-argument arbitrary function where two invariants are needed is a
     * PARTICULAR family, still a solution -- the check is "solves", not "general" */
    assert_true("DSolve`PDECheck[D[w[x,y,z],x] + D[w[x,y,z],y] + D[w[x,y,z],z] == 0, "
                "w[x,y,z], {x,y,z}, {w[x,y,z] -> C[1][x - y]}]");
}

/* ---------------------------------------------------------------- W0.2 -- */

static void test_conditions(void) {
    /* transport with initial data: right, reflected, and the wrong data */
    assert_true("DSolve`PDECheck[{D[u[x,t],t] + D[u[x,t],x] == 0, u[x,0] == Sin[x]}, u[x,t], {x,t}, "
                "{u[x,t] -> Sin[x - t]}]");
    assert_true("!DSolve`PDECheck[{D[u[x,t],t] + D[u[x,t],x] == 0, u[x,0] == Sin[x]}, u[x,t], {x,t}, "
                "{u[x,t] -> Sin[x + t]}]");
    assert_true("!DSolve`PDECheck[{D[u[x,t],t] + D[u[x,t],x] == 0, u[x,0] == Sin[x]}, u[x,t], {x,t}, "
                "{u[x,t] -> Cos[x - t]}]");
    /* a Neumann condition (derivative in the fixed slot) and a Dirichlet one */
    assert_true("DSolve`PDECheck[{D[u[x,t],t] == D[u[x,t],{x,2}], Derivative[1,0][u][0,t] == 0, u[x,0] == Cos[x]}, "
                "u[x,t], {x,t}, {u[x,t] -> E^-t Cos[x]}]");
    assert_true("!DSolve`PDECheck[{D[u[x,t],t] == D[u[x,t],{x,2}], u[0,t] == 0, u[x,0] == Cos[x]}, "
                "u[x,t], {x,t}, {u[x,t] -> E^-t Cos[x]}]");
    /* data at a nonzero time, written with u on the right */
    assert_true("DSolve`PDECheck[{D[u[x,t],t] + 2 D[u[x,t],x] == 0, x^2 == u[x,1]}, u[x,t], {x,t}, "
                "{u[x,t] -> (x - 2 (t - 1))^2}]");
    /* a condition in three variables */
    assert_true("DSolve`PDECheck[{D[w[x,y,t],t] + D[w[x,y,t],x] + D[w[x,y,t],y] == 0, w[x,y,0] == x y}, "
                "w[x,y,t], {x,y,t}, {w[x,y,t] -> (x - t) (y - t)}]");
    /* the wave runner now checks the user's own data on the body it built */
    assert_true("With[{e = {D[u[x,t],{t,2}] == 4 D[u[x,t],{x,2}], u[x,0] == Sin[x], Derivative[0,1][u][x,0] == Cos[x]}}, "
                "pdeOK[e, DSolve[e, u[x,t], {x,t}], u, {x,t}]]");
    /* two initial conditions at different times are not a d'Alembert IVP */
    assert_true("Head[DSolve`WaveDAlembert[{D[u[x,t],{t,2}] == D[u[x,t],{x,2}], u[x,0] == Sin[x], "
                "Derivative[0,1][u][x,1] == 0}, u, {x,t}]] === DSolve`WaveDAlembert");
    /* the heat kernel's closed form for Gaussian data is verified, an arbitrary
     * f keeps the convolution */
    assert_true("DSolve[{D[u[x,t],t] == 3 D[u[x,t],{x,2}], u[x,0] == E^(-x^2)}, u[x,t], {x,t}] === "
                "{{u[x,t] -> E^(-x^2/(1 + 12 t))/Sqrt[1 + 12 t]}}");
    assert_true("!FreeQ[DSolve[{D[u[x,t],t] == 3 D[u[x,t],{x,2}], u[x,0] == f[x]}, u[x,t], {x,t}], Integrate]");
}

static void test_check_malformed(void) {
    /* wrong arity, a non-rule candidate, an ODE: unevaluated */
    assert_true("Head[DSolve`PDECheck[D[u[x,y],x] == 0, u[x,y], {x,y}]] === DSolve`PDECheck");
    assert_true("Head[DSolve`PDECheck[D[u[x,y],x] == 0, u[x,y], {x,y}, 5]] === DSolve`PDECheck");
    assert_true("Head[DSolve`PDECheck[y'[x] == y[x], y[x], x, {y[x] -> E^x}]] === DSolve`PDECheck");
    assert_true("Head[DSolve`PDECheck[17, u[x,y], {x,y}, {u[x,y] -> 1}]] === DSolve`PDECheck");
}

/* ---------------------------------------------------------------- W0.4 -- */

static void test_leibniz_indexed_dummy(void) {
    /* the active definite integral over K[1] (was a malformed List) */
    assert_true("D[Integrate[g[K[1]], {K[1], 1, x + y}], x] === g[x + y]");
    /* the inert one (was left as an unevaluated D) */
    assert_true("D[Inactive[Integrate][g[K[1]], {K[1], 1, x + y}], x] === g[x + y]");
    /* a parametric integrand: differentiation under the integral sign */
    assert_true("D[Inactive[Integrate][g[K[1], y], {K[1], 1, x}], y] === "
                "Inactive[Integrate][Derivative[0, 1][g][K[1], y], {K[1], 1, x}]");
    /* both limits variable */
    assert_true("D[Inactive[Integrate][g[K[1]], {K[1], x, x^2}], x] === 2 x g[x^2] - g[x]");
}

static void test_possiblezeroq_inert_linearity(void) {
    /* integrals over the same range combine: zero by linearity */
    assert_true("PossibleZeroQ[Inactive[Integrate][2 K f[K], {K, 1, x}] + Inactive[Integrate][-2 K f[K], {K, 1, x}]]");
    assert_true("PossibleZeroQ[a Inactive[Integrate][f[K[1]], {K[1], 1, x}] + Inactive[Integrate][-a f[K[1]], {K[1], 1, x}]]");
    /* ...inside a product over a sum (a Leibniz derivative's shape) */
    assert_true("PossibleZeroQ[-a Cos[y - a x] + a (Cos[y - a x] + Inactive[Integrate][f[K[1]], {K[1], 1, x}]) "
                "+ Inactive[Integrate][-a f[K[1]], {K[1], 1, x}]]");
    /* a nonzero combination stays nonzero */
    assert_true("!PossibleZeroQ[Inactive[Integrate][f[K], {K, 1, x}] - 2 Inactive[Integrate][f[K], {K, 1, x}]]");
    /* the merge is CANCEL-ONLY: a nonzero sum of two same-range integrals (inside
     * an exponential here) is NOT replaced by one merged integral, which would be
     * a new atom unrelated to the same two integrals elsewhere -- an identically
     * zero residual read as nonzero (pde-1892/1897, v0.6956) */
    assert_true("PossibleZeroQ[E^(-Inactive[Integrate][f[K[1]], {K[1], 1, x}] - Inactive[Integrate][h[K[1]], {K[1], 1, x}])"
                " - E^(-Inactive[Integrate][f[K[1]], {K[1], 1, x}]) E^(-Inactive[Integrate][h[K[1]], {K[1], 1, x}])]");
    assert_true("PossibleZeroQ[P (a + y) f[x] E^(-Inactive[Integrate][f[K[1]], {K[1], 1, x}] - Inactive[Integrate][-h[K[1]], {K[1], 1, x}])"
                " - P (a + y) f[x] E^(-Inactive[Integrate][f[K[1]], {K[1], 1, x}])/E^Inactive[Integrate][-h[K[1]], {K[1], 1, x}]]");
    assert_true("!PossibleZeroQ[Inactive[Integrate][f[K[1]], {K[1], 1, x}] - Inactive[Integrate][h[K[1]], {K[1], 1, x}]]");
    /* different ranges are different quantities */
    assert_true("!PossibleZeroQ[Inactive[Integrate][f[K], {K, 1, x}] - Inactive[Integrate][f[K], {K, 1, y}]]");
    /* the coefficient of one integral may hold ANOTHER integral over the same
     * dummy (an integrating factor E^-Inactive[..K[1]..]): that K[1] is bound
     * there, so the merge still applies (pde-1110 was a corpus FAIL) */
    assert_true("PossibleZeroQ[a Sin[y] E^-Inactive[Integrate][g[K[1]], {K[1], 1, x}] Inactive[Integrate][f[K[1]], {K[1], 1, x}]"
                " + Sin[y] E^-Inactive[Integrate][g[K[1]], {K[1], 1, x}] Inactive[Integrate][-a f[K[1]], {K[1], 1, x}]]");
    assert_true("With[{e = D[w[x,y],x] + a D[w[x,y],y] == b Log[lambda x]^k Log[beta y]^n w[x,y]}, "
                "pdeOK[e, DSolve[e, w[x,y], {x,y}], w, {x,y}]]");
    /* a coefficient that depends on the dummy cannot move inside */
    assert_true("!PossibleZeroQ[Inactive[Integrate][f[K], {K, 1, x}] - Inactive[Integrate][f[K], {K, 1, x}] + K]");
}

static void test_inert_quadrature_answers(void) {
    /* Polyanin 6.3.25.1-4 (pde-982 ... 985): an arbitrary f[x] forcing */
    assert_true("With[{e = a D[w[x,y],x] + b D[w[x,y],y] == f[x]}, pdeOK[e, DSolve[e, w[x,y], {x,y}], w, {x,y}]]");
    assert_true("With[{e = D[w[x,y],x] + a D[w[x,y],y] == y f[x]}, pdeOK[e, DSolve[e, w[x,y], {x,y}], w, {x,y}]]");
    assert_true("With[{e = D[w[x,y],x] + a D[w[x,y],y] == y^2 f[x] + y g[x] + h[x]}, "
                "pdeOK[e, DSolve[e, w[x,y], {x,y}], w, {x,y}]]");
    assert_true("With[{e = D[w[x,y],x] + a D[w[x,y],y] == y^k f[x]}, pdeOK[e, DSolve[e, w[x,y], {x,y}], w, {x,y}]]");
    /* an arbitrary coefficient of w: the integrating factor is inert */
    assert_true("With[{e = D[w[x,y],x] + a D[w[x,y],y] == f[x] w[x,y]}, pdeOK[e, DSolve[e, w[x,y], {x,y}], w, {x,y}]]");
    /* the answer is the definite form over K[1], never an integral with respect to
     * an expression */
    assert_true("!FreeQ[DSolve[a D[w[x,y],x] + b D[w[x,y],y] == f[x], w[x,y], {x,y}], {K[1], 1, x}]");
    /* an elementary quadrature still closes */
    assert_true("FreeQ[DSolve[D[w[x,y],x] + a D[w[x,y],y] == Log[x]^3, w[x,y], {x,y}], Integrate]");
}

/* ---------------------------------------------------------------- W0.5 -- */

static void test_method_option(void) {
    assert_true("DSolve[D[u[x,y],x] + 3 D[u[x,y],y] == 0, u[x,y], {x,y}, Method -> \"PDELinearFirstOrder\"] === "
                "{{u[x,y] -> C[1][-3 x + y]}}");
    assert_true("DSolve[D[u[x,y],x] + 3 D[u[x,y],y] == 0, u[x,y], {x,y}, Method -> \"PDEQuasilinear\"] === "
                "{{u[x,y] -> C[1][-3 x + y]}}");
    /* a method whose class the equation is not in declines */
    assert_true("Head[DSolve[D[u[x,y],x] + 3 D[u[x,y],y] == 0, u[x,y], {x,y}, Method -> \"PDECharpit\"]] === DSolve");
    assert_true("Head[DSolve[D[u[x,y],x] + 3 D[u[x,y],y] == 0, u[x,y], {x,y}, Method -> \"HeatKernel\"]] === DSolve");
    /* ODE method names on a PDE, PDE names on an ODE, unknown names: decline */
    assert_true("Head[DSolve[D[u[x,y],x] + 3 D[u[x,y],y] == 0, u[x,y], {x,y}, Method -> \"Bernoulli\"]] === DSolve");
    assert_true("Head[DSolve[y'[x] == y[x], y[x], x, Method -> \"PDELinearFirstOrder\"]] === DSolve");
    assert_true("Head[DSolve[D[u[x,y],x] == 0, u[x,y], {x,y}, Method -> \"NoSuchMethod\"]] === DSolve");
    /* the pinned-only separation of variables is reachable through Method */
    assert_true("With[{e = D[u[x,y],{x,2}] + D[u[x,y],{y,2}] == 0}, "
                "pdeOK[e, DSolve[e, u[x,y], {x,y}, Method -> \"SeparationOfVariables\"], u, {x,y}]]");
    assert_true("Head[DSolve[D[u[x,y],{x,2}] + D[u[x,y],{y,2}] == 0, u[x,y], {x,y}]] === List");
    /* the second-order factoring and the IVP families by name */
    assert_true("With[{e = D[u[x,y],{x,2}] - 4 D[u[x,y],{y,2}] == 0}, "
                "pdeOK[e, DSolve[e, u[x,y], {x,y}, Method -> \"PDELinearSecondOrder\"], u, {x,y}]]");
    assert_true("DSolve[{D[u[x,t],t] + u[x,t] D[u[x,t],x] == 0, u[x,0] == x}, u[x,t], {x,t}, "
                "Method -> \"PDEInitialValue\"] === {{u[x,t] -> x/(1 + t)}}");
}

int main(void) {
    symtab_init();
    core_init();
    test_load_init_m();
    define_helpers();
    TEST(test_multi_indices);
    TEST(test_placeholder_names);
    TEST(test_verify_three_and_four_variables);
    TEST(test_wrong_answers_refused);
    TEST(test_conditions);
    TEST(test_check_malformed);
    TEST(test_leibniz_indexed_dummy);
    TEST(test_possiblezeroq_inert_linearity);
    TEST(test_inert_quadrature_answers);
    TEST(test_method_option);
    printf("All PDE infrastructure tests passed.\n");
    return 0;
}
