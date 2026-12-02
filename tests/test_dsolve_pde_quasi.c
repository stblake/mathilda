/* test_dsolve_pde_quasi.c — two-variable first-order quasilinear PDEs (wave W2
 * of DSOLVE_PDE_PLAN.md), DSolve`PDEQuasilinear (src/calculus/dsolve_pdequasi.c):
 *
 *   - semilinear P u_x + Q u_y == c u + d: a non-elementary quadrature along the
 *     characteristic is kept as a definite inert integral;
 *   - the characteristic invariant: among several Solve roots, the one that IS
 *     an invariant (principal branch when it needs PowerExpand), and the ODE's
 *     explicit curve followed instead of inverting xi for y;
 *   - Lagrange's method for general quasilinear equations (u in P and Q,
 *     R != 0) and for R nonlinear in u, through the n-variable invariant
 *     machinery on (x, y, u): the implicit relation phi1 == C[1][phi2];
 *   - Solve of a power with a symbolic exponent (g(x)^p == r -> g == r^(1/p)).
 *
 * Every answer is re-checked here: explicit ones by back-substitution (pdeOK),
 * implicit ones by the implicit-function rule (implOK), each with the arbitrary
 * function replaced by a concrete nonlinear function.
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
        "pinC[e_] := e /. C[k_][a___] :> Exp[k + Range[Length[{a}]] . {a}/7] + Total[{a}]^3",
        /* an explicit answer solves the PDE */
        "pdeOK[e_, s_] := Head[s] === List && MatchQ[s[[1, 1]], _Rule] && Module[{f = Function @@ {{x, y}, "
        "pinC[u[x, y] /. s[[1]]]}}, PossibleZeroQ[(e[[1]] - e[[2]]) /. u -> f]]",
        /* an implicit answer Phi(x, y, u) == C[1][Psi(x, y, u)] satisfies the PDE by
         * the implicit-function rule u_x = -F_x/F_u, u_y = -F_y/F_u */
        "implOK[e_, s_] := Head[s] === List && MatchQ[s[[1, 1]], _Equal] && Module[{F, U},"
        " F = pinC[(s[[1, 1, 1]] - s[[1, 1, 2]]) /. u[x, y] -> U];"
        " PossibleZeroQ[Together[(e[[1]] - e[[2]]) /. {Derivative[1, 0][u][x, y] -> -D[F, x]/D[F, U],"
        "   Derivative[0, 1][u][x, y] -> -D[F, y]/D[F, U], u[x, y] -> U}]]]",
        "sol[e_] := TimeConstrained[DSolve[e, u[x, y], {x, y}], 30]",
        "okE[e_] := pdeOK[e, sol[e]]",
        "okI[e_] := implOK[e, sol[e]]",
        "noQ[e_] := Head[DSolve`PDEQuasilinear[e, u[x, y], {x, y}]] === DSolve`PDEQuasilinear",
        NULL };
    for (int i = 0; defs[i]; i++) {
        Expr* e = parse_expression(defs[i]);
        Expr* r = evaluate(e);
        expr_free(e); expr_free(r);
    }
}

/* ---- semilinear: explicit answers ---------------------------------------- */
static void test_semilinear(void) {
    assert_true("okE[x D[u[x,y],x] + y D[u[x,y],y] == u[x,y]]");
    assert_true("okE[x D[u[x,y],x] + y D[u[x,y],y] == x^2 u[x,y]]");
    assert_true("okE[y D[u[x,y],x] - x D[u[x,y],y] == 0]");
    assert_true("okE[D[u[x,y],x] + x D[u[x,y],y] == x y]");
    /* Polyanin 6.5.3.5 (pde-1216): the root of y == (b Sqrt[x]/a + k)^2 that is an
     * invariant, in its principal-branch form */
    assert_true("okE[a Sqrt[x] D[u[x,y],x] + b Sqrt[y] D[u[x,y],y] == alpha u[x,y] + beta x + gamma y + delta]");
    assert_true("!FreeQ[sol[a Sqrt[x] D[u[x,y],x] + b Sqrt[y] D[u[x,y],y] == alpha u[x,y]], Sqrt[y]]");
    /* 6.5.3.6 (pde-1217) */
    assert_true("okE[a Sqrt[x] D[u[x,y],x] + b Sqrt[y] D[u[x,y],y] == alpha u[x,y] + beta Sqrt[x] + gamma Sqrt[y]]");
    /* a non-elementary integrating factor stays a definite inert integral */
    assert_true("okE[x D[u[x,y],x] + y D[u[x,y],y] == f[x] u[x,y]]");
    assert_true("!FreeQ[sol[x D[u[x,y],x] + y D[u[x,y],y] == f[x] u[x,y]], Inactive[Integrate]]");
    /* a non-elementary forcing, likewise */
    assert_true("okE[x D[u[x,y],x] + y D[u[x,y],y] == g[y/x] + E^(x^2)]");
    /* variable coefficients with an explicit curve y(x; k) */
    assert_true("okE[x^2 D[u[x,y],x] + y^2 D[u[x,y],y] == u[x,y]]");
    assert_true("okE[D[u[x,y],x] + y D[u[x,y],y] == x u[x,y]]");
}

/* ---- Lagrange: general quasilinear, implicit answers ----------------------- */
static void test_lagrange(void) {
    /* R nonlinear in u (was declined) */
    assert_true("okI[x D[u[x,y],x] + y D[u[x,y],y] == u[x,y]^2]");
    assert_true("okI[D[u[x,y],x] + D[u[x,y],y] == u[x,y]^2]");
    /* a characteristic that Solve inverts through Log under a branch condition
     * (U == Log[x + k]): the principal branch gives the invariant E^u - x */
    assert_true("okI[x D[u[x,y],x] + y D[u[x,y],y] == x Exp[-u[x,y]]]");
    /* R nonlinear in u with an implicit scalar characteristic: u' = Sin[u] */
    assert_true("okI[D[u[x,y],x] + D[u[x,y],y] == Sin[u[x,y]]]");
    /* u in the coefficients and R != 0 (was declined) */
    assert_true("okI[u[x,y] D[u[x,y],x] + D[u[x,y],y] == 1]");
    assert_true("okI[u[x,y] D[u[x,y],x] + y D[u[x,y],y] == x]");
    assert_true("okI[u[x,y] D[u[x,y],x] + D[u[x,y],y] == -u[x,y]]");
    assert_true("okI[u[x,y] D[u[x,y],x] + D[u[x,y],y] == x]");
    /* the relation involves u on the left, so it determines u */
    assert_true("With[{s = sol[u[x,y] D[u[x,y],x] + D[u[x,y],y] == 1]}, !FreeQ[s[[1, 1, 1]], u[x, y]]]");
    /* pde-51: every coefficient carries u, (u, -u, u^2 + (x+y)^2); the parameter
     * is judged on the cancelled ratios (1, -1, ...), a triangular system, and its
     * inversion needs Solve of Sqrt[E^(2 (k + x)) - k1^2] (transcendental radicand) */
    assert_true("okI[u[x,y] D[u[x,y],x] - u[x,y] D[u[x,y],y] == u[x,y]^2 + (x + y)^2]");
    assert_true("FreeQ[sol[u[x,y] D[u[x,y],x] - u[x,y] D[u[x,y],y] == u[x,y]^2 + (x + y)^2], Pi]");
    /* the Cauchy problem of pde-51 */
    assert_true("With[{s = TimeConstrained[DSolve[{u[x,y] D[u[x,y],x] - u[x,y] D[u[x,y],y] == u[x,y]^2 + (x + y)^2,"
                " u[x,0] == 1}, u[x,y], {x,y}], 30]}, Head[s] === List"
                " && PossibleZeroQ[(Function @@ {{x, y}, u[x,y] /. s[[1]]})[x, 0] - 1]"
                " && pdeOK[u[x,y] D[u[x,y],x] - u[x,y] D[u[x,y],y] == u[x,y]^2 + (x + y)^2, s]]");
    /* the conservation law (R == 0) keeps its form phi == C[1][u] */
    assert_true("okI[u[x,y] D[u[x,y],x] + D[u[x,y],y] == 0]");
    assert_true("With[{s = sol[u[x,y] D[u[x,y],x] + D[u[x,y],y] == 0]}, MatchQ[s, {{_ == C[1][u[x, y]]}}]]");
}

/* ---- Solve: a power with a symbolic exponent ------------------------------- */
static void test_solve_symbolic_power(void) {
    assert_true("Quiet[Solve[x^p == y, x]] === {{x -> y^(1/p)}}");
    assert_true("Quiet[Solve[(x + c)^p == y, x]] === {{x -> -c + y^(1/p)}}");
    assert_true("Quiet[Solve[x^(1/p) == y, x]] === {{x -> y^p}}");
    /* the principal branch is announced with Solve::ifun, as the reference does */
    assert_true("Check[Solve[x^p == y, x]; False, True, Solve::ifun]");
    /* numeric exponents keep their own paths: all roots of an integer power */
    assert_true("Length[Solve[x^3 == 8, x]] == 3");
    assert_true("Solve[x^(1/3) == 2, x] === {{x -> 8}}");
    /* a rational power of a TRANSCENDENTAL base: g == r^(1/p) on the principal
     * branch (the radical solver needs an algebraic radicand) */
    assert_true("(Quiet[Solve[Sqrt[E^(k + x) - c] == w, k]] /. ConditionalExpression[e_, _] :> (e /. C[_] -> 0))"
                " === {{k -> -x + Log[c + w^2]}}");
    assert_true("Quiet[Solve[{y == k1 - x, U == -Sqrt[E^(2 (k2 + x)) - k1^2]}, {k1, k2}]][[1, 1]] === (k1 -> x + y)");
    /* algebraic radicands keep the radical solver */
    assert_true("Solve[Sqrt[x - 1] == 2, x] === {{x -> 5}}");
    assert_true("Solve[Sqrt[x^2 - 1] == x + 2, x] === {{x -> -5/4}}");
    /* the inverse of an explicit characteristic curve with a symbolic power */
    assert_true("Quiet[Solve[y == (c + k)^(1/(1 - m)), k]] === {{k -> (y - c y^m)/y^m}}");
}

/* ---- declines -------------------------------------------------------------- */
static void test_declines(void) {
    /* nonlinear in the derivatives (Charpit's, not this method) */
    assert_true("noQ[D[u[x,y],x]^2 + D[u[x,y],y] == 0]");
    assert_true("noQ[D[u[x,y],x] D[u[x,y],y] == u[x,y]]");
    /* second order */
    assert_true("noQ[D[u[x,y],{x,2}] + D[u[x,y],y] == 0]");
    /* three variables (the n-variable method's) and an ODE */
    assert_true("Head[DSolve`PDEQuasilinear[D[u[x,y,z],x] + D[u[x,y,z],y] + D[u[x,y,z],z] == 0, u[x,y,z], {x,y,z}]]"
                " === DSolve`PDEQuasilinear");
    assert_true("Head[DSolve`PDEQuasilinear[y'[x] == y[x], y[x], x]] === DSolve`PDEQuasilinear");
    /* malformed */
    assert_true("Head[DSolve`PDEQuasilinear[]] === DSolve`PDEQuasilinear");
}

int main(void) {
    symtab_init();
    core_init();
    test_load_init_m();
    define_helpers();
    TEST(test_semilinear);
    TEST(test_lagrange);
    TEST(test_solve_symbolic_power);
    TEST(test_declines);
    printf("All PDE quasilinear tests passed.\n");
    return 0;
}
