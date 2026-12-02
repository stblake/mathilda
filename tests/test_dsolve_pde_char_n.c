/* test_dsolve_pde_char_n.c — DSolve`PDECharacteristics
 * (src/calculus/dsolve_pde_char_n.c): first-order linear PDEs in n variables
 * with variable coefficients by the method of characteristics (wave W1 of
 * DSOLVE_PDE_PLAN.md; Polyanin's handbook chapters 6.6-6.9).
 *
 * Every answer is re-checked here by back-substitution (pdeOK, which pins each
 * arbitrary function to a nonlinear function of all its arguments), independently
 * of the method's own verification.  The declines cover the shapes the method
 * must not claim.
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
        /* the PDE (and any conditions) hold for the first solution */
        "pdeOK[eqs_, sol_, u_, vars_] := Head[sol] === List && Module[{f = Function @@ {vars, "
        "((u @@ vars) /. sol[[1]]) /. C[k_][a___] :> Exp[k + Range[Length[{a}]] . {a}/7] + Total[{a}]^3}},"
        " And @@ (PossibleZeroQ[(#[[1]] - #[[2]]) /. u -> f] & /@ Flatten[{eqs}])]",
        /* solve in three variables and check */
        "ok3[e_] := pdeOK[e, DSolve[e, w[x,y,z], {x,y,z}], w, {x,y,z}]",
        /* the pinned method, three variables */
        "pin3[e_] := pdeOK[e, DSolve`PDECharacteristics[e, w[x,y,z], {x,y,z}], w, {x,y,z}]",
        /* the pinned method declines */
        "no3[e_] := Head[DSolve`PDECharacteristics[e, w[x,y,z], {x,y,z}]] === DSolve`PDECharacteristics",
        /* the general solution carries ONE arbitrary function of n - 1 arguments */
        "arity[s_] := Union[Cases[s, C[1][a___] :> Length[{a}], Infinity]]",
        NULL };
    for (int i = 0; defs[i]; i++) {
        Expr* e = parse_expression(defs[i]);
        Expr* r = evaluate(e);
        expr_free(e); expr_free(r);
    }
}

/* ---- homogeneous equations: the invariants (Polyanin 6.6) ---------------- */
static void test_homogeneous(void) {
    /* constant coefficients (6.6.1.1, pde-1367) */
    assert_true("ok3[a D[w[x,y,z],x] + b D[w[x,y,z],y] + c D[w[x,y,z],z] == 0]");
    assert_true("arity[DSolve[a D[w[x,y,z],x] + b D[w[x,y,z],y] + c D[w[x,y,z],z] == 0, w[x,y,z], {x,y,z}]] === {2}");
    /* a triangular characteristic system (6.6.1.2) */
    assert_true("ok3[D[w[x,y,z],x] + a x D[w[x,y,z],y] + b y D[w[x,y,z],z] == 0]");
    /* exponential invariants (6.6.1.3) */
    assert_true("ok3[a D[w[x,y,z],x] + b y D[w[x,y,z],y] + c z D[w[x,y,z],z] == 0]");
    /* the Euler operator (6.6.1.5): power invariants */
    assert_true("ok3[x D[w[x,y,z],x] + a y D[w[x,y,z],y] + b z D[w[x,y,z],z] == 0]");
    assert_true("DSolve[x D[w[x,y,z],x] + a y D[w[x,y,z],y] + b z D[w[x,y,z],z] == 0, w[x,y,z], {x,y,z}] === "
                "{{w[x,y,z] -> C[1][y/x^a, z/x^b]}}");
    /* a linear-in-x cascade (6.6.1.7) */
    assert_true("ok3[x D[w[x,y,z],x] + (a x + b y) D[w[x,y,z],y] + (alpha x + beta y + gamma z) D[w[x,y,z],z] == 0]");
    /* the parameter is the variable with the constant coefficient, wherever it is */
    assert_true("ok3[x D[w[x,y,z],x] + D[w[x,y,z],y] + z D[w[x,y,z],z] == 0]");
    assert_true("ok3[y D[w[x,y,z],x] + y D[w[x,y,z],y] + D[w[x,y,z],z] == 0]");
    /* a variable missing from the equation is itself an invariant */
    assert_true("ok3[D[w[x,y,z],x] + x D[w[x,y,z],y] == 0]");
    /* quadratic coefficients (6.6 Riccati-free power cases) */
    assert_true("ok3[a x^2 D[w[x,y,z],x] + b y^2 D[w[x,y,z],y] + c z^2 D[w[x,y,z],z] == 0]");
}

/* ---- inhomogeneous: f(x) on the right (Polyanin 6.7) --------------------- */
static void test_forcing(void) {
    assert_true("ok3[a D[w[x,y,z],x] + b y D[w[x,y,z],y] + c z D[w[x,y,z],z] == alpha x + beta y + gamma z + delta]");
    assert_true("ok3[a D[w[x,y,z],x] + b D[w[x,y,z],y] + c D[w[x,y,z],z] == alpha x^2 + beta y^2 + gamma z^2 + delta]");
    assert_true("ok3[a x D[w[x,y,z],x] + b y D[w[x,y,z],y] + c z D[w[x,y,z],z] == x (alpha x + beta y + gamma z)]");
    assert_true("ok3[a x^2 D[w[x,y,z],x] + b y^2 D[w[x,y,z],y] + c z^2 D[w[x,y,z],z] == alpha x^2 + beta y^2 + gamma z^2]");
    /* an arbitrary forcing keeps an inert definite integral; the elementary part closes */
    assert_true("ok3[D[w[x,y,z],x] + D[w[x,y,z],y] + D[w[x,y,z],z] == f[x] + Sin[y]]");
    assert_true("With[{s = DSolve[D[w[x,y,z],x] + D[w[x,y,z],y] + D[w[x,y,z],z] == f[x] + Sin[y], w[x,y,z], {x,y,z}]}, "
                "!FreeQ[s, Inactive[Integrate]] && FreeQ[s, Sin[K[1] - x + y]]]");
    /* the forcing depends on the other variables: it is integrated along the curve */
    assert_true("ok3[D[w[x,y,z],x] + 2 D[w[x,y,z],y] + 3 D[w[x,y,z],z] == g[y - 2 x] z]");
}

/* ---- a term in w: the integrating factor (Polyanin 6.8, 6.9) -------------- */
static void test_reaction(void) {
    assert_true("ok3[a D[w[x,y,z],x] + b D[w[x,y,z],y] + c D[w[x,y,z],z] == (alpha x + beta y + gamma z + delta) w[x,y,z]]");
    assert_true("ok3[D[w[x,y,z],x] + (a1 x + a0) D[w[x,y,z],y] + (b1 x + b0) D[w[x,y,z],z] == (alpha x + beta y + gamma z + delta) w[x,y,z]]");
    assert_true("ok3[a x D[w[x,y,z],x] + b y D[w[x,y,z],y] + c z D[w[x,y,z],z] == (alpha x + beta y + gamma z + beta) w[x,y,z]]");
    assert_true("ok3[a D[w[x,y,z],x] + b D[w[x,y,z],y] + c D[w[x,y,z],z] == (alpha x^2 + beta y^2 + gamma z^2 + delta) w[x,y,z]]");
    /* reaction and forcing together (6.9.2.1, 6.9.4.1) */
    assert_true("ok3[D[w[x,y,z],x] + (a1 x^2 + a0) D[w[x,y,z],y] + (b1 x^2 + b0) D[w[x,y,z],z] == (c1 x + c0) w[x,y,z] + s1 x^2 + s0]");
    assert_true("ok3[a D[w[x,y,z],x] + b D[w[x,y,z],y] + c D[w[x,y,z],z] == k x w[x,y,z] + s x^2]");
    /* an arbitrary reaction coefficient: an inert integral inside the factor */
    assert_true("ok3[D[w[x,y,z],x] + D[w[x,y,z],y] + D[w[x,y,z],z] == h[x] w[x,y,z]]");
    /* written with w on the left and the terms in any order */
    assert_true("ok3[w[x,y,z] + D[w[x,y,z],z] == x - D[w[x,y,z],x] - D[w[x,y,z],y]]");
}

/* ---- four variables ------------------------------------------------------ */
static void test_four_variables(void) {
    assert_true("With[{e = D[w[x,y,z,t],t] + a D[w[x,y,z,t],x] + b D[w[x,y,z,t],y] + c D[w[x,y,z,t],z] == 0}, "
                "pdeOK[e, DSolve[e, w[x,y,z,t], {x,y,z,t}], w, {x,y,z,t}]]");
    assert_true("arity[DSolve[D[w[x,y,z,t],t] + a D[w[x,y,z,t],x] + b D[w[x,y,z,t],y] + c D[w[x,y,z,t],z] == 0, "
                "w[x,y,z,t], {x,y,z,t}]] === {3}");
    assert_true("With[{e = x D[w[x,y,z,t],x] + y D[w[x,y,z,t],y] + z D[w[x,y,z,t],z] + t D[w[x,y,z,t],t] == n w[x,y,z,t]}, "
                "pdeOK[e, DSolve[e, w[x,y,z,t], {x,y,z,t}], w, {x,y,z,t}]]");
}

/* ---- the pinned builtin, two variables, Method ---------------------------- */
static void test_pinned(void) {
    assert_true("pin3[a D[w[x,y,z],x] + b D[w[x,y,z],y] + c D[w[x,y,z],z] == 0]");
    /* two variables with variable coefficients (pinned; the cascade keeps its
     * two-variable methods for these) */
    assert_true("With[{e = x D[u[x,y],x] + y D[u[x,y],y] == 0}, "
                "pdeOK[e, DSolve`PDECharacteristics[e, u[x,y], {x,y}], u, {x,y}]]");
    assert_true("With[{e = D[u[x,y],x] + x D[u[x,y],y] == x u[x,y]}, "
                "pdeOK[e, DSolve`PDECharacteristics[e, u[x,y], {x,y}], u, {x,y}]]");
    assert_true("With[{e = D[w[x,y,z],x] + D[w[x,y,z],y] + D[w[x,y,z],z] == 1}, "
                "pdeOK[e, DSolve[e, w[x,y,z], {x,y,z}, Method -> \"PDECharacteristics\"], w, {x,y,z}]]");
    /* the Function (unapplied) form */
    assert_true("With[{s = DSolve[a D[w[x,y,z],x] + b D[w[x,y,z],y] + c D[w[x,y,z],z] == 0, w, {x,y,z}]}, "
                "MatchQ[s, {{w -> _Function}}]]");
}

/* ---- coupled characteristic systems: polynomial first integrals -------- */
/* an arbitrary function in a coefficient (Polyanin 6.6.25, 6.7.26, 6.8.25): the
 * curve carries an inert quadrature, made definite over K[1] before the curve's
 * constants are replaced by the invariants */
static void test_inert_curves(void) {
    assert_true("ok3[a D[w[x,y,z],x] + b D[w[x,y,z],y] + f[x,y] D[w[x,y,z],z] == 0]");
    assert_true("!FreeQ[DSolve[a D[w[x,y,z],x] + b D[w[x,y,z],y] + f[x,y] D[w[x,y,z],z] == 0, w[x,y,z], {x,y,z}],"
                " Inactive[Integrate][_, {K[1], 1, x}]]");
    assert_true("ok3[a D[w[x,y,z],x] + b D[w[x,y,z],y] + f[x,y] D[w[x,y,z],z] == g[x,y]]");
    assert_true("ok3[a D[w[x,y,z],x] + b D[w[x,y,z],y] + f[x,y] D[w[x,y,z],z] == g[x,y] w[x,y,z]]");
    assert_true("ok3[D[w[x,y,z],x] + D[w[x,y,z],y] + f[x] g[y] D[w[x,y,z],z] == 0]");
}

/* a triangular system the joint DSolve or Solve does not solve, one equation at a
 * time (chn_sequential_curves): an IMPLICIT scalar solution is its own invariant
 * (Polyanin 6.6.14), with a forcing too; and quadratures of symbolic powers of
 * transcendental functions (6.6.18-19), which Integrate now declines in
 * well under the system budget, so they stay inert */
static void test_sequential(void) {
    assert_true("ok3[a D[w[x,y,z],x] + b Sin[beta y] D[w[x,y,z],y] + c Sin[gamma z] D[w[x,y,z],z] == 0]");
    assert_true("ok3[a D[w[x,y,z],x] + b Sin[beta y] D[w[x,y,z],y] + c Sin[gamma z] D[w[x,y,z],z] == x]");
    assert_true("ok3[D[w[x,y,z],x] + f[x] g[y] D[w[x,y,z],y] + D[w[x,y,z],z] == 0]");
    assert_true("ok3[D[w[x,y,z],x] + a Sin[l x]^n D[w[x,y,z],y] + b Cos[beta x]^k D[w[x,y,z],z] == 0]");
    assert_true("TimeConstrained[Head[Quiet[Integrate[Sin[l x]^n, x]]] === Integrate, 3, False]");
    /* separable with an arbitrary f[x, y] (6.6.25.2): the implicit invariant's
     * integral in x carries the earlier constant, so it is made definite over
     * K[1] before the constant becomes y - b x/a (the active indefinite form
     * gave the wrong -Integrate[f[x, y]/a, x]) */
    assert_true("ok3[a D[w[x,y,z],x] + b D[w[x,y,z],y] + f[x,y] g[z] D[w[x,y,z],z] == 0]");
    assert_true("FreeQ[DSolve[a D[w[x,y,z],x] + b D[w[x,y,z],y] + f[x,y] g[z] D[w[x,y,z],z] == 0, w[x,y,z], {x,y,z}],"
                " f[x, y]]");
    /* 6.6.21.1: the x-quadrature of ArcTan[l x]^n stays an integral (not x ArcTan[l x]^n) */
    assert_true("ok3[a D[w[x,y,z],x] + b D[w[x,y,z],y] + c ArcTan[l x]^n ArcTan[m z]^k D[w[x,y,z],z] == 0]");
}

/* coupled systems: polynomial integrals of degree 3 (x y z beside a linear or
 * quadratic one, Polyanin 6.6.2.24, 6.6.3.4), and REDUCTION by a partial
 * integral (W1c): one integral is solved for a variable and the remaining
 * characteristic equation is a scalar ODE (6.6.1.14, 6.6.2.27) */
static void test_degree3_and_reduction(void) {
    assert_true("ok3[x (b y - c z) D[w[x,y,z],x] + y (c z - a x) D[w[x,y,z],y] + z (a x - b y) D[w[x,y,z],z] == 0]");
    assert_true("!FreeQ[DSolve[x (b y - c z) D[w[x,y,z],x] + y (c z - a x) D[w[x,y,z],y] + z (a x - b y) D[w[x,y,z],z] == 0,"
                " w[x,y,z], {x,y,z}], x y z]");
    assert_true("ok3[x (b y^2 - c z^2) D[w[x,y,z],x] + y (c z^2 - a x^2) D[w[x,y,z],y] + z (a x^2 - b y^2) D[w[x,y,z],z] == 0]");
    assert_true("ok3[2 b c (a x - b y) D[w[x,y,z],x] - a c (a x - b y - c z) D[w[x,y,z],y]"
                " - a b (a x - b y - 3 c z) D[w[x,y,z],z] == 0]");
    assert_true("ok3[a (y^2 + z^2) D[w[x,y,z],x] + x (b z - a y) D[w[x,y,z],y] - x (b y + a z) D[w[x,y,z],z] == 0]");
    /* the reduced answer carries TWO independent invariants */
    assert_true("With[{s = DSolve[a (y^2 + z^2) D[w[x,y,z],x] + x (b z - a y) D[w[x,y,z],y]"
                " - x (b y + a z) D[w[x,y,z],z] == 0, w[x,y,z], {x,y,z}]},"
                " MatchQ[s, {{_ -> C[1][_, _]}}]]");
}

static void test_coupled(void) {
    /* the parameter is chosen on the ratio system: a common factor of every
     * coefficient (x here) cancels, leaving a constant-coefficient field */
    assert_true("ok3[x D[w[x,y,z],x] + x y D[w[x,y,z],y] + x z D[w[x,y,z],z] == 0]");
    /* a triangular ratio system whose curves branch (parameter y: z = Sqrt[...])
     * falls back to the constant-coefficient parameter x, a coupled linear system */
    assert_true("ok3[D[w[x,y,z],x] + a z D[w[x,y,z],y] + b y D[w[x,y,z],z] == 0]");
    /* the cascade's invariants are checked to be exact (sum a_j xi_xj == 0)
     * before use: one the zero test cannot decide (opaque constants f[k],
     * 6.6.2.29, pde-1416) is still accepted, and the verifier judges it */
    assert_true("ok3[(f[0] x - f[1]) D[w[x,y,z],x] + (f[0] y - f[2]) D[w[x,y,z],y] + (f[0] z - f[3]) D[w[x,y,z],z] == 0]");
    /* 6.6.1.15 (pde-1381): a linear and a quadratic integral */
    assert_true("ok3[b c (y - z) D[w[x,y,z],x] + a c (z - x) D[w[x,y,z],y] + a b (x - y) D[w[x,y,z],z] == 0]");
    assert_true("DSolve[b c (y - z) D[w[x,y,z],x] + a c (z - x) D[w[x,y,z],y] + a b (x - y) D[w[x,y,z],z] == 0, "
                "w[x,y,z], {x,y,z}] === {{w[x,y,z] -> C[1][x + b y/a + c z/a, x^2 + b y^2/a + c z^2/a]}}");
    /* 6.6.1.10 (pde-1376): triangular to the cascade, which fails; the
     * polynomial integrals are the fallback */
    assert_true("ok3[b^2 c y D[w[x,y,z],x] + a^2 c x D[w[x,y,z],y] - a b (a x + b y) D[w[x,y,z],z] == 0]");
    /* 6.6.1.18 (pde-1384) */
    assert_true("ok3[(a x + y - z) D[w[x,y,z],x] - (x + a y - z) D[w[x,y,z],y] + (a - 1) (y - x) D[w[x,y,z],z] == 0]");
    /* 6.6.1.4 (pde-1370): a coupled LINEAR system y' = a z, z' = b y through the
     * cascade (its symbolic eigenvector matrix made Inverse hang before v0.6950) */
    assert_true("ok3[D[w[x,y,z],x] + a z D[w[x,y,z],y] + b y D[w[x,y,z],z] == 0]");
    /* rotation: x w_y - y w_x (+ the free z) */
    assert_true("ok3[-y D[w[x,y,z],x] + x D[w[x,y,z],y] + D[w[x,y,z],z] == 0]");
    /* a cyclic coupled system: x + y + z and x^2 + y^2 + z^2 */
    assert_true("ok3[(y - z) D[w[x,y,z],x] + (z - x) D[w[x,y,z],y] + (x - y) D[w[x,y,z],z] == 0]");
}

/* ---- declines -------------------------------------------------------------- */
static void test_declines(void) {
    /* nonlinear in w, in a derivative, quasilinear (coefficient depends on w) */
    assert_true("no3[D[w[x,y,z],x] + D[w[x,y,z],y] + D[w[x,y,z],z] == w[x,y,z]^2]");
    assert_true("no3[D[w[x,y,z],x]^2 + D[w[x,y,z],y] + D[w[x,y,z],z] == 0]");
    assert_true("no3[w[x,y,z] D[w[x,y,z],x] + D[w[x,y,z],y] + D[w[x,y,z],z] == 0]");
    assert_true("no3[D[w[x,y,z],x] + D[w[x,y,z],y] Sin[w[x,y,z]] + D[w[x,y,z],z] == 0]");
    /* second order */
    assert_true("no3[D[w[x,y,z],{x,2}] + D[w[x,y,z],y] + D[w[x,y,z],z] == 0]");
    /* a single derivative is an ODE in that variable, not a characteristic problem */
    assert_true("no3[D[w[x,y,z],x] == w[x,y,z]]");
    /* the unknown at a shifted point is not a differential equation */
    assert_true("no3[D[w[x,y,z],x] + D[w[x,y,z],y] + D[w[x,y,z],z] == w[x,0,z]]");
    /* an ODE, and conditions (a Cauchy problem is wave W3) */
    assert_true("Head[DSolve`PDECharacteristics[y'[x] == y[x], y[x], x]] === DSolve`PDECharacteristics");
    assert_true("no3[{D[w[x,y,z],x] + D[w[x,y,z],y] + D[w[x,y,z],z] == 0, w[0,y,z] == y z}]");
    /* malformed calls stay unevaluated */
    assert_true("Head[DSolve`PDECharacteristics[]] === DSolve`PDECharacteristics");
    assert_true("Head[DSolve`PDECharacteristics[x + y, w[x,y,z], {x,y,z}]] === DSolve`PDECharacteristics");
}

int main(void) {
    symtab_init();
    core_init();
    test_load_init_m();
    define_helpers();
    TEST(test_homogeneous);
    TEST(test_forcing);
    TEST(test_reaction);
    TEST(test_four_variables);
    TEST(test_pinned);
    TEST(test_coupled);
    TEST(test_inert_curves);
    TEST(test_sequential);
    TEST(test_degree3_and_reduction);
    TEST(test_declines);
    printf("All PDE characteristics tests passed.\n");
    return 0;
}
