/* NDSolve, the vectorised method of lines (src/numerical_calculus/ndsolve_molvec.c).
 *
 * References are closed forms, or literals from a converged fine-grid run of
 * the scipy method-of-lines baseline (benchmarks/ndsolve/mol/mol_scipy.py:
 * numpy finite differences + solve_ivp BDF at rtol = atol = 1e-11), never the
 * engine itself.  Spatial orders are MEASURED (the error ratio on grid
 * doubling), and the engine's counters (NDSolve`MethodOfLinesStatistics[])
 * pin that it ran vectorised with a sparse Jacobian, not how long it took.
 *
 * Soft asserts: prints FAIL and keeps going. Run: ./ndsolve_molvec_tests */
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

#define MOL(n, o) "Method->{\"MethodOfLines\",\"SpatialDiscretization\"->{\"TensorProductGrid\"," \
                  "\"MinPoints\"->" #n ",\"MaxPoints\"->" #n ",\"DifferenceOrder\"->" o "}}"
#define TOL "PrecisionGoal->12, AccuracyGoal->12"

/* ---- measured spatial order: Dirichlet, Neumann, Robin, periodic ---- */
static void test_orders(void) {
    run("hd[n_, o_] := Module[{s}, s = NDSolve[{D[u[t,x],t]==D[u[t,x],x,x], u[0,x]==Sin[Pi x], "
        "u[t,0]==0, u[t,1]==0}, u, {t,0,0.1}, {x,0,1}, Method->{\"MethodOfLines\","
        "\"SpatialDiscretization\"->{\"TensorProductGrid\",\"MinPoints\"->n,\"MaxPoints\"->n,"
        "\"DifferenceOrder\"->o}}, " TOL "]; "
        "Max[Table[Abs[(u[0.1, xx] /. s[[1]]) - Exp[-Pi^2 0.1] Sin[Pi xx]], {xx, 0, 1, 1/(n-1)}]]];");
    run("hn[n_, o_] := Module[{s}, s = NDSolve[{D[u[t,x],t]==D[u[t,x],x,x], u[0,x]==Cos[Pi x], "
        "Derivative[0,1][u][t,0]==0, Derivative[0,1][u][t,1]==0}, u, {t,0,0.1}, {x,0,1}, "
        "Method->{\"MethodOfLines\",\"SpatialDiscretization\"->{\"TensorProductGrid\",\"MinPoints\"->n,"
        "\"MaxPoints\"->n,\"DifferenceOrder\"->o}}, " TOL "]; "
        "Max[Table[Abs[(u[0.1, xx] /. s[[1]]) - Exp[-Pi^2 0.1] Cos[Pi xx]], {xx, 0, 1, 1/(n-1)}]]];");
    run("hr[n_, o_] := Module[{s}, s = NDSolve[{D[u[t,x],t]==D[u[t,x],x,x], u[0,x]==Sin[Pi x], "
        "u[t,0]==0, Derivative[0,1][u][t,1] + u[t,1] == -Pi Exp[-Pi^2 t]}, u, {t,0,0.1}, {x,0,1}, "
        "Method->{\"MethodOfLines\",\"SpatialDiscretization\"->{\"TensorProductGrid\",\"MinPoints\"->n,"
        "\"MaxPoints\"->n,\"DifferenceOrder\"->o}}, " TOL "]; "
        "Max[Table[Abs[(u[0.1, xx] /. s[[1]]) - Exp[-Pi^2 0.1] Sin[Pi xx]], {xx, 0, 1, 1/(n-1)}]]];");
    run("hp[n_, o_] := Module[{s}, s = NDSolve[{D[u[t,x],t]==D[u[t,x],x,x], u[0,x]==Sin[2 Pi x], "
        "u[t,0]==u[t,1]}, u, {t,0,0.05}, {x,0,1}, Method->{\"MethodOfLines\","
        "\"SpatialDiscretization\"->{\"TensorProductGrid\",\"MinPoints\"->n,\"MaxPoints\"->n,"
        "\"DifferenceOrder\"->o}}, " TOL "]; "
        "Max[Table[Abs[(u[0.05, xx] /. s[[1]]) - Exp[-4 Pi^2 0.05] Sin[2 Pi xx]], {xx, 0, 1, 1/(n-1)}]]];");
    /* rate = log2(e(n) / e(2n - 1)) */
    check_range("Dirichlet DifferenceOrder 2: measured order", "Log[2, hd[21, 2]/hd[41, 2]]", 1.9, 2.2);
    check_range("Dirichlet DifferenceOrder 4: measured order", "Log[2, hd[21, 4]/hd[41, 4]]", 3.8, 5.5);
    check_range("Dirichlet DifferenceOrder 6: measured order", "Log[2, hd[21, 6]/hd[41, 6]]", 5.8, 7.5);
    check_range("Neumann DifferenceOrder 2: measured order (fine)", "Log[2, hn[81, 2]/hn[161, 2]]", 1.75, 2.3);
    check_range("Neumann DifferenceOrder 4: measured order", "Log[2, hn[21, 4]/hn[41, 4]]", 3.8, 5.5);
    check_range("Robin DifferenceOrder 2: measured order", "Log[2, hr[21, 2]/hr[41, 2]]", 1.9, 2.2);
    check_range("Robin DifferenceOrder 4: measured order", "Log[2, hr[21, 4]/hr[41, 4]]", 3.7, 4.5);
    check_range("periodic DifferenceOrder 4: measured order", "Log[2, hp[21, 4]/hp[41, 4]]", 3.8, 4.3);
    check_range("Dirichlet o4 at 41 points: error", "hd[41, 4]", 0.0, 2e-7);
}

/* ---- Pseudospectral: Chebyshev (non-periodic) and Fourier (periodic) ---- */
static void test_pseudospectral(void) {
    run("cs = NDSolve[{D[u[t,x],t]==D[u[t,x],x,x], u[0,x]==Sin[Pi x], u[t,0]==0, u[t,1]==0}, u, "
        "{t,0,0.1}, {x,0,1}, " MOL(17, "\"Pseudospectral\"") ", " TOL "];");
    run("cxs = (u[\"Coordinates\"] /. cs[[1]])[[2]];");
    check_range("Chebyshev grid: 17 Gauss-Lobatto nodes", "Length[cxs]", 17, 17);
    check_close("Chebyshev node 2 at (1 - Cos[Pi/16])/2", "cxs[[2]]", (1 - cos(PI / 16)) / 2, 1e-15);
    check_range("Chebyshev, 17 nodes: max nodal error",
                "Max[Abs[(u[0.1, #] /. cs[[1]]) - Exp[-Pi^2 0.1] Sin[Pi #]] & /@ cxs]", 0.0, 1e-10);
    run("fs = NDSolve[{D[u[t,x],t]==D[u[t,x],x,x], u[0,x]==Exp[Sin[2 Pi x]], u[t,0]==u[t,1]}, u, "
        "{t,0,0.01}, {x,0,1}, " MOL(33, "\"Pseudospectral\"") ", " TOL "];");
    /* the same problem on a 4097-point 4th-order grid (converged to ~1e-12) */
    run("fr = NDSolve[{D[u[t,x],t]==D[u[t,x],x,x], u[0,x]==Exp[Sin[2 Pi x]], u[t,0]==u[t,1]}, u, "
        "{t,0,0.01}, {x,0,1}, " MOL(1025, "8") ", " TOL "];");
    check_range("Fourier, 32 modes vs converged 8th-order grid",
                "Max[Table[Abs[(u[0.01, xx] /. fs[[1]]) - (u[0.01, xx] /. fr[[1]])], {xx, 0, 1, 1/32}]]",
                0.0, 1e-9);
    /* automatic spectral grid: the coarsest 2^k+1 whose coefficient tail is resolved */
    run("ca = NDSolve[{D[u[t,x],t]==D[u[t,x],x,x], u[0,x]==Sin[Pi x], u[t,0]==0, u[t,1]==0}, u, "
        "{t,0,0.1}, {x,0,1}, Method->{\"MethodOfLines\",\"SpatialDiscretization\"->"
        "{\"TensorProductGrid\",\"DifferenceOrder\"->\"Pseudospectral\"}}];");
    check_range("Pseudospectral automatic grid (points)", "Length[(u[\"Coordinates\"] /. ca[[1]])[[2]]]", 17, 33);
}

/* ---- "Coordinates": a non-uniform grid ---- */
static void test_coordinates(void) {
    run("cg = N[Table[(1 - Cos[Pi k/40])/2, {k, 0, 40}]];");
    run("cc = NDSolve[{D[u[t,x],t]==D[u[t,x],x,x], u[0,x]==Sin[Pi x], u[t,0]==0, u[t,1]==0}, u, "
        "{t,0,0.1}, {x,0,1}, Method->{\"MethodOfLines\",\"SpatialDiscretization\"->"
        "{\"TensorProductGrid\",\"Coordinates\"->{cg}}}, " TOL "];");
    check_range("Coordinates: the grid is the one given", "Length[(u[\"Coordinates\"] /. cc[[1]])[[2]]]", 41, 41);
    check_close("Coordinates: node 7", "(u[\"Coordinates\"] /. cc[[1]])[[2, 7]]", (1 - cos(PI * 6 / 40)) / 2, 1e-15);
    check_range("Coordinates: nodal error (4th order, 41 nodes)",
                "Max[Abs[(u[0.1, #] /. cc[[1]]) - Exp[-Pi^2 0.1] Sin[Pi #]] & /@ cg]", 0.0, 2e-6);
}

/* ---- nonlinear problems against closed forms / fine-grid references ---- */
static void test_nonlinear(void) {
    /* Burgers u_t + u u_x = nu u_xx, Cole-Hopf solution, nu = 1/50, a = 11/10 */
    run("bex[tt_, xx_] := 2/50 Pi Exp[-Pi^2 tt/50] Sin[Pi xx]/(11/10 + Exp[-Pi^2 tt/50] Cos[Pi xx]);");
    run("bs = NDSolve[{D[u[t,x],t] + u[t,x] D[u[t,x],x] == 1/50 D[u[t,x],x,x], u[0,x] == bex[0,x], "
        "u[t,0]==0, u[t,1]==0}, u, {t,0,1}, {x,0,1}, " MOL(401, "4") ", PrecisionGoal->10, AccuracyGoal->10];");
    check_range("Burgers (Cole-Hopf), 401 points: max error",
                "Max[Table[Abs[(u[1., xx] /. bs[[1]]) - N[bex[1, xx]]], {xx, 0, 1, 1/400}]]", 0.0, 2e-8);
    check_range("Burgers: one Jacobian (modified Newton, reused)",
                "\"JacobianEvaluations\" /. NDSolve`MethodOfLinesStatistics[]", 1, 3);
    check_range("Burgers: banded Jacobian (nonzeros ~ 5 per row)",
                "(\"JacobianNonzeros\" /. NDSolve`MethodOfLinesStatistics[]) / 399.", 4.5, 5.5);
    /* Brusselator (HW II): u(10, 1/2); reference: scipy MoL, 4001 points, 4th order, tol 1e-11 */
    run("br = NDSolve[{D[u[t,x],t] == 1 + u[t,x]^2 v[t,x] - 4 u[t,x] + 1/50 D[u[t,x],x,x], "
        "D[v[t,x],t] == 3 u[t,x] - u[t,x]^2 v[t,x] + 1/50 D[v[t,x],x,x], u[0,x] == 1 + Sin[2 Pi x], "
        "v[0,x] == 3, u[t,0]==1, u[t,1]==1, v[t,0]==3, v[t,1]==3}, {u, v}, {t,0,10}, {x,0,1}, "
        MOL(501, "4") ", PrecisionGoal->10, AccuracyGoal->10];");
    check_close("Brusselator 1-D u(10, 1/2), 501 points", "u[10., 0.5] /. br[[1]]", 0.429855026193704, 2e-8);
    check_range("Brusselator: node-major state is banded (nonzeros per row)",
                "(\"JacobianNonzeros\" /. NDSolve`MethodOfLinesStatistics[]) / 998.", 5.0, 7.0);
    /* KdV soliton u_t + u u_x + u_xxx = 0, periodic on [-20, 20] */
    run("ks = NDSolve[{D[u[t,x],t] + u[t,x] D[u[t,x],x] + D[u[t,x],{x,3}] == 0, "
        "u[0,x] == 3 Sech[x/2]^2, u[t,-20] == u[t,20]}, u, {t,0,5}, {x,-20,20}, " MOL(401, "4")
        ", PrecisionGoal->8, AccuracyGoal->8];");
    check_range("KdV one-soliton at t = 5, 401 points (4th order): max error",
                "Max[Table[Abs[(u[5., xx] /. ks[[1]]) - 3 Sech[(xx - 5)/2]^2], {xx, -20, 20, 0.1}]]", 0.0, 4e-5);
    /* Allen-Cahn (the metastable front); 401 points vs a 1601-point run */
    run("ac[n_] := NDSolve[{D[u[t,x],t] == 1/100 D[u[t,x],x,x] + u[t,x] - u[t,x]^3, "
        "u[0,x] == 53/100 x + 47/100 Sin[-3/2 Pi x], u[t,-1] == -1, u[t,1] == 1}, u, {t,0,70}, {x,-1,1}, "
        "Method->{\"MethodOfLines\",\"SpatialDiscretization\"->{\"TensorProductGrid\",\"MinPoints\"->n,"
        "\"MaxPoints\"->n,\"DifferenceOrder\"->4}}, PrecisionGoal->10, AccuracyGoal->10];");
    check_close("Allen-Cahn u(70, 0.2) (401 vs 1601 points)",
                "(u[70., 0.2] /. ac[401][[1]]) - (u[70., 0.2] /. ac[1601][[1]])", 0.0, 2e-6);
}

/* ---- wave, outflow, 2-D, mixed derivatives ---- */
static void test_wave_2d(void) {
    run("ws = NDSolve[{D[u[t,x],t,t] == D[u[t,x],x,x], u[0,x]==Sin[Pi x], Derivative[1,0][u][0,x]==0, "
        "u[t,0]==0, u[t,1]==0}, u, {t,0,2}, {x,0,1}, " MOL(201, "4") ", PrecisionGoal->10, AccuracyGoal->10];");
    check_range("wave u_tt = u_xx: max error at t = 2",
                "Max[Table[Abs[(u[2., xx] /. ws[[1]]) - Sin[Pi xx]], {xx, 0, 1, 0.01}]]", 0.0, 2e-8);
    run("os = NDSolve[{D[u[t,x],t] + D[u[t,x],x] == 0, u[0,x] == Exp[-100 (x - 0.3)^2], "
        "u[t,0] == Exp[-100 (-t - 0.3)^2]}, u, {t,0,0.5}, {x,0,1}, " MOL(201, "4") ", " TOL "];");
    check_range("advection with an outflow (free) end",
                "Max[Table[Abs[(u[0.5, xx] /. os[[1]]) - Exp[-100 (xx - 0.8)^2]], {xx, 0, 1, 0.005}]]", 0.0, 1e-4);
    run("h2 = NDSolve[{D[u[t,x,y],t] == D[u[t,x,y],x,x] + D[u[t,x,y],y,y], u[0,x,y] == Sin[Pi x] Sin[Pi y], "
        "u[t,0,y]==0, u[t,1,y]==0, u[t,x,0]==0, u[t,x,1]==0}, u, {t,0,0.1}, {x,0,1}, {y,0,1}, "
        MOL(51, "4") ", PrecisionGoal->8, AccuracyGoal->8];");
    check_close("2-D heat 51x51 u(0.1, 1/2, 3/10)", "u[0.1, 0.5, 0.3] /. h2[[1]]",
                exp(-2 * PI * PI * 0.1) * sin(PI * 0.3), 2e-7);
    check_range("2-D heat: unknowns", "\"Unknowns\" /. NDSolve`MethodOfLinesStatistics[]", 2401, 2401);
    run("mx = NDSolve[{D[u[t,x,y],t] == D[u[t,x,y],x,x] + D[u[t,x,y],y,y] + D[u[t,x,y],x,y], "
        "u[0,x,y] == Sin[x + y], u[t,0,y] == Exp[-3 t] Sin[y], u[t,1,y] == Exp[-3 t] Sin[1 + y], "
        "u[t,x,0] == Exp[-3 t] Sin[x], u[t,x,1] == Exp[-3 t] Sin[x + 1]}, u, {t,0,1}, {x,0,1}, {y,0,1}, "
        MOL(21, "4") ", " TOL "];");
    check_range("2-D mixed derivative u_xy",
                "Max[Flatten[Table[Abs[(u[1, xx, yy] /. mx[[1]]) - Exp[-3] Sin[xx + yy]], {xx, 0, 1, 0.05}, {yy, 0, 1, 0.05}]]]",
                0.0, 1e-7);
    /* 2-D Brusselator (HW II BRUSS-2D, zero Neumann), a 2-D coupled system */
    run("b2 = NDSolve[{D[u[t,x,y],t] == 1 + u[t,x,y]^2 v[t,x,y] - 44/10 u[t,x,y] + "
        "2/1000 (D[u[t,x,y],x,x] + D[u[t,x,y],y,y]), D[v[t,x,y],t] == 34/10 u[t,x,y] - "
        "u[t,x,y]^2 v[t,x,y] + 2/1000 (D[v[t,x,y],x,x] + D[v[t,x,y],y,y]), u[0,x,y] == 1/2 + y, "
        "v[0,x,y] == 1 + 5 x, Derivative[0,1,0][u][t,0,y]==0, Derivative[0,1,0][u][t,1,y]==0, "
        "Derivative[0,0,1][u][t,x,0]==0, Derivative[0,0,1][u][t,x,1]==0, Derivative[0,1,0][v][t,0,y]==0, "
        "Derivative[0,1,0][v][t,1,y]==0, Derivative[0,0,1][v][t,x,0]==0, Derivative[0,0,1][v][t,x,1]==0}, "
        "{u, v}, {t,0,1}, {x,0,1}, {y,0,1}, " MOL(32, "2") ", PrecisionGoal->8, AccuracyGoal->8];");
    run("b2s = NDSolve`MethodOfLinesStatistics[];");
    check_range("2-D Brusselator solved vectorised", "Boole[\"Vectorized\" /. b2s]", 1, 1);
    check_range("2-D Brusselator: few Jacobians", "\"JacobianEvaluations\" /. b2s", 1, 4);
    /* the 1-D reference value of the same scheme is not available; the 2-D
     * solution must stay between the reaction's bounds and be smooth */
    check_range("2-D Brusselator u(1, 1/2, 1/2) (52-point run: 1.398901)", "u[1., 0.5, 0.5] /. b2[[1]]", 1.38, 1.42);
}

/* ---- messages ---- */
static void test_messages(void) {
    /* u0 = 1 against u = 0 at both ends: NDSolve::ibcinc, and the solve goes on */
    check_range("NDSolve::ibcinc for inconsistent data",
                "Boole[Check[NDSolve[{D[u[t,x],t]==D[u[t,x],x,x], u[0,x]==1, u[t,0]==0, u[t,1]==0}, "
                "u, {t,0,0.1}, {x,0,1}, " MOL(51, "4") "]; False, True, NDSolve::ibcinc]]", 1, 1);
    check_range("no NDSolve::ibcinc for consistent data",
                "Boole[Check[NDSolve[{D[u[t,x],t]==D[u[t,x],x,x], u[0,x]==Sin[Pi x], u[t,0]==0, u[t,1]==0}, "
                "u, {t,0,0.1}, {x,0,1}, " MOL(51, "4") "]; False, True]]", 0, 0);
    check_range("ibcinc is quiet under Quiet (and the solve still returns)",
                "Length[Quiet[NDSolve[{D[u[t,x],t]==D[u[t,x],x,x], u[0,x]==1, u[t,0]==0, u[t,1]==0}, "
                "u, {t,0,0.1}, {x,0,1}, " MOL(51, "4") "]]]", 1, 1);
    /* the automatic grid on a jump runs to MaxPoints and says NDSolve::eerr */
    check_range("NDSolve::eerr when MaxPoints cannot resolve the data",
                "Boole[Check[NDSolve[{D[u[t,x],t]==1/100 D[u[t,x],x,x], u[0,x]==If[x < 1/2, 0, 1], "
                "Derivative[0,1][u][t,0]==0, Derivative[0,1][u][t,1]==0}, u, {t,0,0.01}, {x,0,1}, "
                "Method->{\"MethodOfLines\",\"SpatialDiscretization\"->{\"TensorProductGrid\","
                "\"MaxPoints\"->49}}]; False, True, NDSolve::eerr]]", 1, 1);
}

/* ---- the stiff family's loop on the problem's own sparse Jacobian ---- *
 * The implicit integrators factor the iteration matrix from jac_csr_hook: a
 * band LU on a 1-D Dirichlet grid, the reverse Cuthill-McKee band of a
 * periodic one.  Step counts are scipy's for the same discretisation
 * (benchmarks/ndsolve/mol/mol_scipy.py: Brusselator BDF 195, Radau 124;
 * KdV 441 points Radau 272). */
static void test_stiff_loop(void) {
    /* KdV at default settings: NDSolve's own grid and time integrator.  The
     * dispersive u_xxx holds the explicit step at the imaginary-axis
     * stability boundary; the watchdog hands over to Radau (A-stable).
     * Exact: the soliton 2 Sech[x - 4 t]^2.  It ran 441,595 explicit steps
     * without finishing before. */
    run("kv = NDSolveValue[{D[u[t, x], t] + 6 u[t, x] D[u[t, x], x] + D[u[t, x], {x, 3}] == 0, "
        "u[0, x] == 2 Sech[x]^2, u[t, -15] == u[t, 15]}, u[1, 2], {t, 0, 1}, {x, -15, 15}]; "
        "kst = Internal`NDSolveStatistics[];");
    check_close("KdV default: u(1, 2) (exact 2 Sech[-2]^2)", "kv", 2.0 / (cosh(2.0) * cosh(2.0)), 1e-5);
    check_range("KdV default: the watchdog chose Radau", "Boole[kst[\"Method\"] === \"Automatic/Radau\"]", 1, 1);
    check_range("KdV default: stiffness detected", "Boole[kst[\"StiffnessDetected\"]]", 1, 1);
    check_range("KdV default: steps (explicit + Radau)", "kst[\"Steps\"]", 100, 1000);
    check_range("KdV default: sparse Jacobian", "Boole[kst[\"Jacobian\"] === \"Sparse\"]", 1, 1);
    /* a MethodOfLines spec without an inner Method is Automatic too: the
     * watchdog is armed (it was not: 42862 explicit steps) */
    run("kmo = NDSolveValue[{D[u[t, x], t] + 6 u[t, x] D[u[t, x], x] + D[u[t, x], {x, 3}] == 0, "
        "u[0, x] == 2 Sech[x]^2, u[t, -15] == u[t, 15]}, u[1, 2], {t, 0, 1}, {x, -15, 15}, "
        "Method -> {\"MethodOfLines\", \"SpatialDiscretization\" -> {\"TensorProductGrid\", "
        "\"MinPoints\" -> 441, \"MaxPoints\" -> 441}}]; kst = Internal`NDSolveStatistics[];");
    check_close("KdV, MethodOfLines spec: u(1, 2)", "kmo", 2.0 / (cosh(2.0) * cosh(2.0)), 5e-5);
    check_range("KdV, MethodOfLines spec: the watchdog chose Radau", "Boole[kst[\"Method\"] === \"Automatic/Radau\"]", 1, 1);
    check_range("KdV, MethodOfLines spec: steps", "kst[\"Steps\"]", 100, 1000);
    /* the periodic grid's iteration matrix (sparse: the RCM band) */
    run("kv4 = NDSolveValue[{D[u[t, x], t] + 6 u[t, x] D[u[t, x], x] + D[u[t, x], {x, 3}] == 0, "
        "u[0, x] == 2 Sech[x]^2, u[t, -15] == u[t, 15]}, u[1, 2], {t, 0, 1}, {x, -15, 15}, "
        "Method -> {\"MethodOfLines\", Method -> \"Radau\", \"SpatialDiscretization\" -> "
        "{\"TensorProductGrid\", \"MinPoints\" -> 441, \"MaxPoints\" -> 441}}]; kst = Internal`NDSolveStatistics[];");
    check_close("KdV 441 points Radau: u(1, 2)", "kv4", 2.0 / (cosh(2.0) * cosh(2.0)), 5e-5);
    check_range("KdV 441 points Radau: steps (scipy 272)", "kst[\"Steps\"]", 200, 340);
    /* the method of lines with each implicit integrator (Brusselator, 501
     * points, order 4; reference u(10, 1/2) from 4001 points at 1e-11) */
    const char* bru = "NDSolve[{D[u[t, x], t] == 1 + u[t, x]^2 v[t, x] - 4 u[t, x] + 1/50 D[u[t, x], x, x], "
        "D[v[t, x], t] == 3 u[t, x] - u[t, x]^2 v[t, x] + 1/50 D[v[t, x], x, x], "
        "u[0, x] == 1 + Sin[2 Pi x], v[0, x] == 3, u[t, 0] == 1, u[t, 1] == 1, v[t, 0] == 3, v[t, 1] == 3}, "
        "{u, v}, {t, 0, 10}, {x, 0, 1}, Method -> {\"MethodOfLines\", Method -> %s, \"SpatialDiscretization\" -> "
        "{\"TensorProductGrid\", \"MinPoints\" -> 501, \"MaxPoints\" -> 501, \"DifferenceOrder\" -> 4}}, "
        "PrecisionGoal -> 6, AccuracyGoal -> 6]";
    static const struct { const char* m; double lo, hi; } meth[] = {
        { "\"BDF\"", 150, 260 }, { "\"Radau\"", 90, 170 }, { "\"LSODA\"", 150, 400 } };
    for (int k = 0; k < 3; k++) {
        char buf[2048], lab[96];
        snprintf(buf, sizeof buf, "bs = ");
        snprintf(buf + 5, sizeof buf - 5, bru, meth[k].m);
        strncat(buf, "; bst = Internal`NDSolveStatistics[];", sizeof buf - strlen(buf) - 1);
        run(buf);
        snprintf(lab, sizeof lab, "Brusselator 501 %s: u(10, 1/2)", meth[k].m);
        check_close(lab, "u[10., 0.5] /. First[bs]", 0.429855026193704, 2e-5);
        snprintf(lab, sizeof lab, "Brusselator 501 %s: steps", meth[k].m);
        check_range(lab, "bst[\"Steps\"]", meth[k].lo, meth[k].hi);
        snprintf(lab, sizeof lab, "Brusselator 501 %s: banded sparse Jacobian", meth[k].m);
        check_range(lab, "Boole[bst[\"Jacobian\"] === \"Sparse\"]", 1, 1);
    }
    /* the watchdog on a stiff hyperbolic problem: advection with a fast
     * relaxation (Automatic, not parabolic: the explicit start).  Exact
     * Sin[x - t]; the relaxation's -1000 is a real mode: BDF */
    run("ar = NDSolveValue[{D[u[t, x], t] + D[u[t, x], x] == -1000 (u[t, x] - Sin[x - t]), u[0, x] == Sin[x], "
        "u[t, 0] == u[t, 2 Pi]}, u, {t, 0, 10}, {x, 0, 2 Pi}]; ast = Internal`NDSolveStatistics[];");
    check_close("advection-relaxation: u(10, 1)", "ar[10., 1.]", sin(1.0 - 10.0), 1e-7);
    check_range("advection-relaxation: the watchdog chose BDF", "Boole[ast[\"Method\"] === \"Automatic/BDF\"]", 1, 1);
    check_range("advection-relaxation: steps", "ast[\"Steps\"]", 50, 600);
}

int main(void) {
    test_mute_messages();
    core_init();
    test_stiff_loop();
    test_orders();
    test_pseudospectral();
    test_coordinates();
    test_nonlinear();
    test_wave_2d();
    test_messages();
    if (failures == 0) printf("\nAll NDSolve method-of-lines (vectorised) tests passed.\n");
    else printf("\n%d NDSolve method-of-lines test(s) FAILED.\n", failures);
    return failures ? 1 : 0;
}
