/* NDSolve by finite elements: intervals (fem1d.c, linear and quadratic
 * elements, steady and evolving) and evolution equations on planar regions
 * (fem.c + fem_time.c: heat and wave on a mesh).  References are closed
 * forms.  Soft asserts: prints FAIL and keeps going. Run: ./fem_evolution_tests */
#define _XOPEN_SOURCE 600   /* j0 */
#include "expr.h"
#include "eval.h"
#include "core.h"
#include "symtab.h"
#include "test_utils.h"
#include "parse.h"
#include "print.h"
#include <math.h>
#include <string.h>
#include <stdlib.h>
#include <stdio.h>

static const double PI = 3.14159265358979323846;
static int failures = 0;

static bool eval_double(const char* input, double* out) {
    Expr* e = parse_expression(input);
    Expr* r = evaluate(e);
    bool ok = false;
    if (r) {
        if (r->type == EXPR_REAL)         { *out = r->data.real; ok = true; }
        else if (r->type == EXPR_INTEGER) { *out = (double)r->data.integer; ok = true; }
    }
    expr_free(e); expr_free(r);
    return ok;
}

static void run(const char* input) {
    Expr* e = parse_expression(input);
    Expr* r = evaluate(e);
    expr_free(e); expr_free(r);
}

static void check_close(const char* label, const char* input, double expected, double tol) {
    double v;
    if (!eval_double(input, &v)) { printf("FAIL: %s -> not numeric [%s]\n", label, input); failures++; return; }
    if (!(fabs(v - expected) <= tol)) {
        printf("FAIL: %s -> %.12g (expected %.12g, |err|=%.2e, tol %.1e)\n",
               label, v, expected, fabs(v - expected), tol);
        failures++;
    } else printf("ok:   %-52s = %.10g  (|err|=%.1e)\n", label, v, fabs(v - expected));
}

static void check_range(const char* label, const char* input, double lo, double hi) {
    double v;
    if (!eval_double(input, &v)) { printf("FAIL: %s -> not numeric [%s]\n", label, input); failures++; return; }
    if (!(v >= lo && v <= hi)) { printf("FAIL: %s -> %.6g not in [%.6g, %.6g]\n", label, v, lo, hi); failures++; }
    else printf("ok:   %-52s = %.6g in [%.3g, %.3g]\n", label, v, lo, hi);
}


/* ---- 1-D finite elements: steady problems ---- */
static void test_fem1d_steady(void) {
    run("f1 = NDSolveValue[{-u''[x] == 1, DirichletCondition[u[x] == 0, True]}, u, {x} \\[Element] Line[{{0}, {1}}]];");
    check_close("1-D Poisson -u'' = 1 (Line region), u(1/2)", "f1[0.5]", 0.125, 1e-12);
    run("f2 = NDSolveValue[{-u''[x] == 1, u[0] == 0, u[1] == 0}, u, {x, 0, 1}, Method -> \"FiniteElement\"];");
    check_close("1-D Poisson, Method -> FiniteElement, u(0.3)", "f2[0.3]", 0.105, 1e-12);
    run("f3 = NDSolveValue[{-u''[x] == 1 + NeumannValue[2, x == 1], DirichletCondition[u[x] == 0, x == 0]}, "
        "u, {x, 0, 1}, Method -> \"FiniteElement\"];");
    check_close("NeumannValue flux at x = 1: u(1) = 5/2", "f3[1.]", 2.5, 1e-10);
    /* -u'' + u = 1, u(0) = 0, u'(1) = 0: u = 1 - (e^x + e^(2 - x))/(1 + e^2) */
    double ex = 1 - (exp(0.7) + exp(2 - 0.7)) / (1 + exp(2.0));
    run("f4 = NDSolveValue[{-u''[x] + u[x] == 1, u[0] == 0, u'[1] == 0}, u, {x, 0, 1}, "
        "Method -> {\"FiniteElement\", \"MeshOptions\" -> {\"MeshOrder\" -> 1}}];");
    check_close("reaction-diffusion, linear elements (MeshOrder 1)", "f4[0.7]", ex, 2e-5);
    run("f5 = NDSolveValue[{-u''[x] + u[x] == 1, u[0] == 0, u'[1] == 0}, u, {x, 0, 1}, "
        "Method -> \"FiniteElement\"];");
    check_close("reaction-diffusion, quadratic elements", "f5[0.7]", ex, 1e-9);
    /* Robin: u'(1) + u(1) == 0 with -u'' = 2: u = -x^2 + a x, u'(1) + u(1) = -3 + 2a = 0 */
    run("f6 = NDSolveValue[{-u''[x] == 2, u[0] == 0, u'[1] + u[1] == 0}, u, {x, 0, 1}, Method -> \"FiniteElement\"];");
    check_close("Robin end condition", "f6[0.4]", -0.16 + 1.5 * 0.4, 1e-11);
    /* P1 converges at second order at the nodes' midpoints, P2 faster */
    run("e1[n_] := Module[{s = NDSolveValue[{-u''[x] == Pi^2 Sin[Pi x], u[0] == 0, u[1] == 0}, u, {x, 0, 1}, "
        "Method -> {\"FiniteElement\", \"MeshOptions\" -> {\"MaxCellMeasure\" -> 1/n, \"MeshOrder\" -> 1}}]}, "
        "Max[Table[Abs[s[xx] - Sin[Pi xx]], {xx, 1/(2 n), 1, 1/n}]]];");
    check_range("P1 elements converge (order at the midpoints, nodal superconvergence)", "Log[2, e1[16]/e1[32]]", 1.8, 4.5);
}

/* ---- 1-D finite elements in time ---- */
static void test_fem1d_time(void) {
    run("h1 = NDSolveValue[{D[u[t, x], t] == D[u[t, x], x, x], u[0, x] == Sin[Pi x], "
        "DirichletCondition[u[t, x] == 0, True]}, u, {t, 0, 0.1}, {x} \\[Element] Line[{{0}, {1}}]];");
    check_close("1-D FEM heat (Line region)", "h1[0.1, 0.5]", exp(-PI * PI * 0.1), 3e-8);
    run("h2 = NDSolveValue[{D[u[t, x], t] == D[u[t, x], x, x], u[0, x] == Sin[Pi x], u[t, 0] == 0, u[t, 1] == 0}, "
        "u, {t, 0, 0.1}, {x, 0, 1}, Method -> {\"PDEDiscretization\" -> {\"MethodOfLines\", "
        "\"SpatialDiscretization\" -> {\"FiniteElement\"}}}];");
    check_close("1-D FEM heat via the method of lines", "h2[0.1, 0.3]", exp(-PI * PI * 0.1) * sin(0.3 * PI), 3e-8);
    run("w1 = NDSolveValue[{D[u[t, x], t, t] == D[u[t, x], x, x], u[0, x] == Sin[Pi x], Derivative[1, 0][u][0, x] == 0, "
        "u[t, 0] == 0, u[t, 1] == 0}, u, {t, 0, 2}, {x, 0, 1}, Method -> {\"MethodOfLines\", "
        "\"SpatialDiscretization\" -> {\"FiniteElement\"}}];");
    check_close("1-D FEM wave u(2, 1/2)", "w1[2, 0.5]", 1.0, 1e-7);
    /* a time-dependent Dirichlet end: u = e^{-t} x is exact for u_t = u_xx - x e^{-t} ... use u = t x */
    run("h3 = NDSolveValue[{D[u[t, x], t] == D[u[t, x], x, x] + x, u[0, x] == 0, u[t, 0] == 0, u[t, 1] == t}, "
        "u, {t, 0, 1}, {x, 0, 1}, Method -> \"FiniteElement\"];");
    check_close("time-dependent Dirichlet value and source (u = t x)", "h3[1, 0.6]", 0.6, 1e-8);
}

/* ---- planar regions in time: heat and wave on a mesh ---- */
static void test_fem2d_time(void) {
    run("q1 = NDSolveValue[{D[u[t, x, y], t] == Laplacian[u[t, x, y], {x, y}], u[0, x, y] == Sin[Pi x] Sin[Pi y], "
        "DirichletCondition[u[t, x, y] == 0, True]}, u, {t, 0, 0.1}, {x, y} \\[Element] Rectangle[]];");
    check_close("2-D FEM heat on Rectangle, u(0.1, 1/2, 1/2)", "q1[0.1, 0.5, 0.5]", exp(-2 * PI * PI * 0.1), 1e-6);
    check_close("... at an interior time and point (Hermite in t)", "q1[0.05, 0.3, 0.6]",
                exp(-2 * PI * PI * 0.05) * sin(0.3 * PI) * sin(0.6 * PI), 5e-6);
    check_close("... the time derivative", "Derivative[1, 0, 0][q1][0.1, 0.5, 0.5]", -2 * PI * PI * exp(-2 * PI * PI * 0.1), 5e-5);
    run("q2 = NDSolveValue[{D[u[t, x, y], {t, 2}] == Laplacian[u[t, x, y], {x, y}], u[0, x, y] == Sin[Pi x] Sin[Pi y], "
        "Derivative[1, 0, 0][u][0, x, y] == 0, DirichletCondition[u[t, x, y] == 0, True]}, u, {t, 0, 1}, "
        "{x, y} \\[Element] Rectangle[]];");
    check_close("2-D FEM wave, u(1, 1/2, 1/2) = Cos[Sqrt[2] Pi]", "q2[1, 0.5, 0.5]", cos(sqrt(2.0) * PI), 1e-5);
    run("q3 = NDSolveValue[{D[u[t, x, y], t] == Laplacian[u[t, x, y], {x, y}], u[0, x, y] == Cos[Pi x]}, "
        "u, {t, 0, 0.1}, {x, y} \\[Element] Rectangle[]];");
    check_close("2-D FEM heat, natural (zero-flux) boundary", "q3[0.1, 0.2, 0.7]", exp(-PI * PI * 0.1) * cos(0.2 * PI), 5e-6);
    run("q4 = NDSolveValue[{D[u[t, x, y], t] == Laplacian[u[t, x, y], {x, y}], u[0, x, y] == 0, "
        "DirichletCondition[u[t, x, y] == Sin[t], x == 0]}, u, {t, 0, 1}, {x, y} \\[Element] Rectangle[]];");
    check_close("time-dependent DirichletCondition holds on its edge", "q4[1, 0, 0.5]", sin(1.0), 1e-12);
    /* a disk: the first Dirichlet mode decays as e^{-j01^2 t} */
    run("q5 = NDSolveValue[{D[u[t, x, y], t] == Laplacian[u[t, x, y], {x, y}], u[0, x, y] == BesselJ[0, "
        "2.404825557695773 Sqrt[x^2 + y^2]], DirichletCondition[u[t, x, y] == 0, True]}, u, {t, 0, 0.2}, "
        "{x, y} \\[Element] Disk[]];");
    check_close("2-D FEM heat on a disk (Bessel mode)", "q5[0.2, 0.1, 0.2]",
                exp(-2.404825557695773 * 2.404825557695773 * 0.2) * j0(2.404825557695773 * sqrt(0.05)), 2e-5);
}

/* ---- linear triangles ("MeshOrder" -> 1) ---- */
static void test_fem2d_p1(void) {
    run("p1e[a_, o_] := Module[{s = NDSolveValue[{-Laplacian[u[x, y], {x, y}] == 2 Pi^2 Sin[Pi x] Sin[Pi y], "
        "DirichletCondition[u[x, y] == 0, True]}, u, {x, y} \\[Element] Rectangle[], Method -> {\"FiniteElement\", "
        "\"MeshOptions\" -> {\"MaxCellMeasure\" -> a, \"MeshOrder\" -> o}}]}, "
        "Max[Flatten[Table[Abs[s[xx, yy] - Sin[Pi xx] Sin[Pi yy]], {xx, 0.1, 0.9, 0.1}, {yy, 0.1, 0.9, 0.1}]]]];");
    check_range("P1 triangles, Poisson: error at MaxCellMeasure 1/400", "p1e[1/400, 1]", 1e-4, 1e-2);
    check_range("P1 triangles converge at second order (area / 4 -> error / 4)", "Log[2, p1e[1/400, 1]/p1e[1/1600, 1]]", 1.6, 2.6);
    check_range("P2 beats P1 on the same mesh", "p1e[1/400, 2]/p1e[1/400, 1]", 0.0, 0.05);
    run("p1h = NDSolveValue[{D[u[t, x, y], t] == Laplacian[u[t, x, y], {x, y}], u[0, x, y] == Sin[Pi x] Sin[Pi y], "
        "DirichletCondition[u[t, x, y] == 0, True]}, u, {t, 0, 0.1}, {x, y} \\[Element] Rectangle[], "
        "Method -> {\"FiniteElement\", \"MeshOptions\" -> {\"MaxCellMeasure\" -> 1/1600, \"MeshOrder\" -> 1}}];");
    check_close("P1 triangles, heat on the square", "p1h[0.1, 0.5, 0.5]", exp(-2 * PI * PI * 0.1), 2e-3);
}

/* ---- the stiff family's loop in the mass-matrix form ---- *
 * fem_time.c hands the integrators B y' = g with B = m1 M (first order) or
 * diag(I, m2 M) (second order) and the constant sparse Jacobian of g; they
 * factor a B - G (the Schur complement a^2 m2 M + a m1 M + K on V at second
 * order), by the nested-dissection Cholesky. */
static void test_fem_stiff_loop(void) {
    run("fh = NDSolveValue[{D[u[t, x, y], t] == Laplacian[u[t, x, y], {x, y}], u[0, x, y] == Sin[Pi x] Sin[Pi y], "
        "DirichletCondition[u[t, x, y] == 0, True]}, u, {t, 0, 0.1}, {x, y} \\[Element] Rectangle[]]; "
        "fst = Internal`NDSolveStatistics[];");
    check_close("FEM heat (BDF, mass form): u(0.1, 1/2, 1/2)", "fh[0.1, 0.5, 0.5]", exp(-2 * PI * PI * 0.1), 1e-6);
    check_range("FEM heat: the stiff loop ran BDF", "Boole[fst[\"Method\"] === \"BDF\"]", 1, 1);
    check_range("FEM heat: mass-matrix Jacobian", "Boole[fst[\"Jacobian\"] === \"SparseMass\"]", 1, 1);
    check_range("FEM heat: steps (117 on the classic BDF)", "fst[\"Steps\"]", 40, 120);
    check_range("FEM heat: one Jacobian (constant)", "fst[\"JacobianEvaluations\"]", 1, 2);
    /* the wave equation by BDF: the second-order (Schur) form */
    run("fw = NDSolveValue[{D[u[t, x, y], {t, 2}] == Laplacian[u[t, x, y], {x, y}], "
        "u[0, x, y] == BesselJ[0, 2.404825557695773 Sqrt[x^2 + y^2]], Derivative[1, 0, 0][u][0, x, y] == 0, "
        "DirichletCondition[u[t, x, y] == 0, True]}, u, {t, 0, 0.5}, {x, y} \\[Element] Disk[], Method -> \"BDF\"]; "
        "wst = Internal`NDSolveStatistics[];");
    double j = 2.404825557695773;
    check_close("FEM wave (BDF, second-order form): u(1/2, 0.1, 0.2)", "fw[0.5, 0.1, 0.2]",
                cos(0.5 * j) * j0(j * sqrt(0.05)), 1e-5);
    check_range("FEM wave BDF: mass-matrix Jacobian", "Boole[wst[\"Jacobian\"] === \"SparseMass\"]", 1, 1);
    check_range("FEM wave BDF: steps", "wst[\"Steps\"]", 100, 700);
}

int main(void) {
    test_mute_messages();
    core_init();
    test_fem_stiff_loop();
    test_fem1d_steady();
    test_fem1d_time();
    test_fem2d_time();
    test_fem2d_p1();
    if (failures == 0) printf("\nAll finite element (1-D and evolution) tests passed.\n");
    else printf("\n%d finite element test(s) FAILED.\n", failures);
    return failures ? 1 : 0;
}
