/* Unit tests for the SLSQP method of FindMinimum / FindMaximum
 * (Method -> "SLSQP", alias "SequentialQuadraticProgramming";
 * src/numerical_calculus/findmin.c).
 *
 * SLSQP is a Han-Powell sequential quadratic programming method for smooth
 * CONSTRAINED optimization (equality + inequality + bounds). Each outer step
 * solves a QP built from the objective's quadratic model (a BFGS approximation
 * to the Hessian of the Lagrangian, kept SPD by Powell damping) and the
 * linearized constraints, via a Goldfarb-Idnani dual active-set QP; the step
 * is accepted by an L1 exact-penalty merit line search. Unlike the other
 * gradient methods, SLSQP consumes general (non-box) constraints DIRECTLY
 * through the QP rather than the augmented-Lagrangian penalty wrapper, so it
 * reaches the true constrained optimum (accurate constraint satisfaction) with
 * super-linear local convergence. With no constraints it degrades to a
 * damped-BFGS line-search solve.
 *
 * SLSQP is deterministic given a start point, so every case fixes its start
 * explicitly and pins an ANALYTIC optimum (KKT solution or an exact objective
 * value). The discriminating constrained cases -- the corner minimum at 7/3
 * (which the penalty method converges to only approximately), HS71 = 17.014,
 * the box-constrained Rosenbrock at (0.5, 0.25) -- exercise the parts that
 * distinguish SLSQP from the penalty-based path.
 *
 * Run binary directly: ./slsqp_tests */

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

static void check_true(const char* input) {
    Expr* e = parse_expression(input);
    Expr* res = evaluate(e);
    char* got = expr_to_string_fullform(res);
    if (strcmp(got, "True") != 0) {
        fprintf(stdout, "FAIL: %s\n  expected: True\n  got:      %s\n",
                input, got);
        ASSERT_STR_EQ(got, "True");
    }
    free(got);
    expr_free(e);
    expr_free(res);
}

static void check_eq(const char* input, const char* expected) {
    Expr* e = parse_expression(input);
    Expr* res = evaluate(e);
    char* got = expr_to_string_fullform(res);
    if (strcmp(got, expected) != 0) {
        fprintf(stdout, "FAIL: %s\n  expected: %s\n  got:      %s\n",
                input, expected, got);
        ASSERT_STR_EQ(got, expected);
    }
    free(got);
    expr_free(e);
    expr_free(res);
}

/* ------------------------------------------------------------------ */
/* S1. Unconstrained reduction (SLSQP with no constraints == BFGS)     */
/* ------------------------------------------------------------------ */

static void test_rosenbrock_2d(void) {
    /* min 0 at (1,1); with no constraints the QP is d = -B^-1 g and the merit
     * is f, so this is a damped-BFGS line-search solve. */
    check_true("Abs[First[FindMinimum[100 (y-x^2)^2+(1-x)^2, {{x,-1.2},{y,1}}, "
               "Method->\"SLSQP\", MaxIterations->2000]]] < 1.*^-8");
    check_true("With[{r=Last[FindMinimum[100 (y-x^2)^2+(1-x)^2, {{x,-1.2},{y,1}}, "
               "Method->\"SLSQP\", MaxIterations->2000]]}, "
               "Abs[(x/.r)-1]+Abs[(y/.r)-1] < 1.*^-4]");
}

static void test_illcond_quadratic(void) {
    /* condition 1e4 diagonal quadratic, min 0 at the origin. */
    check_true("Module[{v=Table[Symbol[\"z\"<>ToString[i]],{i,1,8}]}, "
               "Abs[First[FindMinimum[Evaluate[Sum[10^(4 (i-1)/7) v[[i]]^2,{i,1,8}]], "
               "Evaluate[Table[{v[[k]],1.0},{k,1,8}]], Method->\"SLSQP\", "
               "MaxIterations->2000]]] < 1.*^-6]");
}

static void test_sphere(void) {
    check_true("Abs[First[FindMinimum[x^2+y^2+z^2, {{x,3},{y,-2},{z,1}}, "
               "Method->\"SLSQP\"]]] < 1.*^-10");
}

/* ------------------------------------------------------------------ */
/* S2. Equality-constrained (analytic KKT)                             */
/* ------------------------------------------------------------------ */

static void test_eq_linear_line(void) {
    /* min x^2+y^2 s.t. x+y==1 -> 1/2 at (1/2,1/2). */
    check_true("Abs[First[FindMinimum[{x^2+y^2, x+y==1}, {{x,0},{y,0}}, "
               "Method->\"SLSQP\"]] - 0.5] < 1.*^-8");
    check_true("With[{r=Last[FindMinimum[{x^2+y^2, x+y==1}, {{x,0},{y,0}}, "
               "Method->\"SLSQP\"]]}, Abs[(x/.r)-0.5]+Abs[(y/.r)-0.5] < 1.*^-6]");
}

static void test_eq_circle(void) {
    /* min x+y s.t. x^2+y^2==1 -> -Sqrt[2] at (-1/Sqrt2,-1/Sqrt2). */
    check_true("Abs[First[FindMinimum[{x+y, x^2+y^2==1}, {{x,-1},{y,-1}}, "
               "Method->\"SLSQP\"]] + Sqrt[2.]] < 1.*^-7");
}

static void test_eq_offset_line(void) {
    /* min (x-2)^2+(y-1)^2 s.t. x+y==1 -> 2 at (1,0). */
    check_true("Abs[First[FindMinimum[{(x-2)^2+(y-1)^2, x+y==1}, {{x,0},{y,0}}, "
               "Method->\"SLSQP\"]] - 2.] < 1.*^-8");
}

/* ------------------------------------------------------------------ */
/* S3. Inequality-constrained (analytic active set)                    */
/* ------------------------------------------------------------------ */

static void test_ineq_corner(void) {
    /* min x+y s.t. 3x+2y>=7, x>=0, y>=0 -> 7/3 at (7/3,0). This is the exact
     * case the penalty method reaches only approximately (it lands near
     * x~2.45 once feasible); SLSQP drives to the corner via the active set. */
    check_true("Abs[First[FindMinimum[{x+y, 3 x+2 y>=7 && x>=0 && y>=0}, "
               "{{x,1},{y,1}}, Method->\"SLSQP\"]] - 7/3] < 1.*^-6");
    check_true("With[{r=Last[FindMinimum[{x+y, 3 x+2 y>=7 && x>=0 && y>=0}, "
               "{{x,1},{y,1}}, Method->\"SLSQP\"]]}, "
               "Abs[(x/.r)-7/3] + Abs[(y/.r)] < 1.*^-5]");
}

static void test_ineq_halfplane(void) {
    /* min x^2+y^2 s.t. x>=1 -> 1 at (1,0). */
    check_true("Abs[First[FindMinimum[{x^2+y^2, x>=1}, {{x,2},{y,1}}, "
               "Method->\"SLSQP\"]] - 1.] < 1.*^-8");
}

static void test_ineq_offset(void) {
    /* min (x-2)^2+(y-1)^2 s.t. x+y<=1 -> 2 at (1,0) (unconstrained min (2,1)
     * is infeasible, so the constraint is active on the line x+y==1). */
    check_true("Abs[First[FindMinimum[{(x-2)^2+(y-1)^2, x+y<=1}, {{x,0},{y,0}}, "
               "Method->\"SLSQP\"]] - 2.] < 1.*^-8");
}

/* ------------------------------------------------------------------ */
/* S4. Mixed equality + inequality + bounds (Hock-Schittkowski)        */
/* ------------------------------------------------------------------ */

static void test_hs71(void) {
    /* HS71 -- the canonical SLSQP test problem:
     *   min x1 x4 (x1+x2+x3) + x3
     *   s.t. x1 x2 x3 x4 >= 25, x1^2+x2^2+x3^2+x4^2 == 40, 1 <= xi <= 5.
     * Optimum f = 17.0140 at (1, 4.743, 3.821, 1.379). */
    check_true("Abs[First[FindMinimum[{x1 x4 (x1+x2+x3)+x3, "
               "x1 x2 x3 x4>=25 && x1^2+x2^2+x3^2+x4^2==40 && "
               "1<=x1<=5 && 1<=x2<=5 && 1<=x3<=5 && 1<=x4<=5}, "
               "{{x1,1},{x2,5},{x3,5},{x4,1}}, Method->\"SLSQP\", "
               "MaxIterations->500]] - 17.0140173] < 1.*^-3");
    /* First coordinate pins to the lower bound x1==1. */
    check_true("With[{r=Last[FindMinimum[{x1 x4 (x1+x2+x3)+x3, "
               "x1 x2 x3 x4>=25 && x1^2+x2^2+x3^2+x4^2==40 && "
               "1<=x1<=5 && 1<=x2<=5 && 1<=x3<=5 && 1<=x4<=5}, "
               "{{x1,1},{x2,5},{x3,5},{x4,1}}, Method->\"SLSQP\"]]}, "
               "Abs[(x1/.r)-1] < 1.*^-4]");
}

static void test_mixed_eq_ineq(void) {
    /* min (x-1)^2+(y-2)^2 s.t. y-x==1 && x+y<=2 -> 0.5 at (0.5,1.5)
     * (equality active always, inequality active at the optimum). */
    check_true("Abs[First[FindMinimum[{(x-1)^2+(y-2)^2, y-x==1 && x+y<=2}, "
               "{{x,0},{y,1}}, Method->\"SLSQP\"]] - 0.5] < 1.*^-7");
}

static void test_portfolio_simplex(void) {
    /* min w1^2+w2^2+w3^2 s.t. w1+w2+w3==1, wi>=0 -> 1/3 at (1/3,1/3,1/3). */
    check_true("Abs[First[FindMinimum[{w1^2+w2^2+w3^2, "
               "w1+w2+w3==1 && w1>=0 && w2>=0 && w3>=0}, "
               "{{w1,0.5},{w2,0.3},{w3,0.2}}, Method->\"SLSQP\"]] - 1/3] < 1.*^-7");
}

/* ------------------------------------------------------------------ */
/* S5. Box-only bounds                                                 */
/* ------------------------------------------------------------------ */

static void test_box_rosenbrock(void) {
    /* Rosenbrock s.t. x<=0.5 -> 0.25 at (0.5,0.25); the LBFGSB discriminating
     * case, cross-checking that SLSQP's bound rows reach the same optimum. */
    check_true("Abs[First[FindMinimum[{100 (y-x^2)^2+(1-x)^2, x<=0.5}, "
               "{{x,0},{y,0}}, Method->\"SLSQP\", MaxIterations->2000]] - 0.25] < 1.*^-6");
    check_true("With[{r=Last[FindMinimum[{100 (y-x^2)^2+(1-x)^2, x<=0.5}, "
               "{{x,0},{y,0}}, Method->\"SLSQP\", MaxIterations->2000]]}, "
               "Abs[(x/.r)-0.5]+Abs[(y/.r)-0.25] < 1.*^-4]");
}

static void test_box_bracket_spec(void) {
    /* {x, x0, xmin, xmax} bracket spec: min x^2 on [1,3] -> 1 at x==1. */
    check_true("Abs[First[FindMinimum[x^2, {x, 2, 1, 3}, Method->\"SLSQP\"]] - 1.] "
               "< 1.*^-8");
}

/* ------------------------------------------------------------------ */
/* S6. FindMaximum (objective negation)                                */
/* ------------------------------------------------------------------ */

static void test_findmaximum_eq(void) {
    /* max x y s.t. x+y==10 -> 25 at (5,5). */
    check_true("Abs[First[FindMaximum[{x y, x+y==10}, {{x,1},{y,1}}, "
               "Method->\"SLSQP\"]] - 25.] < 1.*^-6");
}

static void test_findmaximum_ineq(void) {
    /* max -(x-3)^2-(y+1)^2 s.t. x+y<=0 -> constrained max. Unconstrained max at
     * (3,-1) has x+y=2>0 infeasible; active on x+y==0. Maximize
     * -(x-3)^2-(y+1)^2 s.t. x+y=0 -> x-3=-(y+1)=-(-x+1)=x-1?? solve:
     * grad(-(x-3)^2-(y+1)^2)=(-2(x-3),-2(y+1))=mu(1,1) with y=-x
     * -> -(x-3) = -(y+1) -> x-3 = y+1 = -x+1 -> 2x=4 -> x=2, y=-2, f=-(−1)^2-(−1)^2=-2. */
    check_true("Abs[First[FindMaximum[{-(x-3)^2-(y+1)^2, x+y<=0}, {{x,0},{y,0}}, "
               "Method->\"SLSQP\"]] + 2.] < 1.*^-7");
}

/* ------------------------------------------------------------------ */
/* S7. Edge cases / options                                            */
/* ------------------------------------------------------------------ */

static void test_n1(void) {
    /* n==1 explicit SLSQP: min (x-3)^2 -> 0 at 3. */
    check_true("Abs[First[FindMinimum[(x-3)^2, {x,0}, Method->\"SLSQP\"]]] < 1.*^-10");
    check_true("With[{r=Last[FindMinimum[(x-3)^2, {x,0}, Method->\"SLSQP\"]]}, "
               "Abs[(x/.r)-3] < 1.*^-5]");
}

static void test_gradient_override(void) {
    /* User-supplied gradient reaches the same optimum. */
    check_true("Abs[First[FindMinimum[x^2+y^2, {{x,1},{y,1}}, Method->\"SLSQP\", "
               "Gradient->{2 x, 2 y}]]] < 1.*^-12");
}

static void test_alias(void) {
    /* "SequentialQuadraticProgramming" is the same method as "SLSQP". */
    check_true("Abs[First[FindMinimum[{x^2+y^2, x+y==1}, {{x,0},{y,0}}, "
               "Method->\"SequentialQuadraticProgramming\"]] - 0.5] < 1.*^-8");
}

static void test_parity_quasinewton(void) {
    /* Unconstrained: SLSQP and QuasiNewton agree to rounding at the optimum. */
    check_true("With[{a=First[FindMinimum[100 (y-x^2)^2+(1-x)^2, {{x,-1.2},{y,1}}, "
               "Method->\"SLSQP\", MaxIterations->2000]], "
               "b=First[FindMinimum[100 (y-x^2)^2+(1-x)^2, {{x,-1.2},{y,1}}, "
               "Method->\"QuasiNewton\", MaxIterations->2000]]}, Abs[a-b] < 1.*^-8]");
}

static void test_inconsistent_no_crash(void) {
    /* Contradictory equalities: SLSQP must return a well-formed List result
     * (best-effort / infeasible sentinel), not crash or hang. */
    check_eq("Head[FindMinimum[{x, x==0 && x==1}, {{x,0.5}}, Method->\"SLSQP\"]]",
             "List");
}

static void test_shape(void) {
    /* Result shape: {fmin, {rules...}} with a numeric first element. */
    check_true("MatchQ[FindMinimum[{x^2+y^2, x+y==1}, {{x,0},{y,0}}, "
               "Method->\"SLSQP\"], {_?NumberQ, {(_->_)..}}]");
}

static void test_no_leak_many_calls(void) {
    /* Exercise many solves (valgrind checks leaks separately); asserts the
     * repeated constrained solves stay correct. */
    check_true("Module[{s=0.}, Do[s += First[FindMinimum[{x^2+y^2, x+y==1}, "
               "{{x,0},{y,0}}, Method->\"SLSQP\"]], {50}]; Abs[s - 25.] < 1.*^-4]");
}

/* S8 many coupled equalities from an infeasible start (2026-09-28). A
 * 10-link hanging chain between (0,0) and (1,0), links of length 0.15, 18
 * free coordinates, 10 equalities. SLSQP quit after 8 consecutive infeasible
 * iterations (violation still falling) with an `infeas` warning at a point
 * violating the links by 2e-2; it now converges to the feasible optimum the
 * penalty path also reaches (potential -3.015326). */
static void test_hanging_chain(void) {
    check_true(
        "Module[{nL = 10, len = 0.15, xv, yv, xs, ys, cons, obj, vars, r},"
        " xv = Table[Symbol[\"chx\" <> ToString[i]], {i, nL - 1}];"
        " yv = Table[Symbol[\"chy\" <> ToString[i]], {i, nL - 1}];"
        " xs = Join[{0}, xv, {1}]; ys = Join[{0}, yv, {0}];"
        " cons = Table[(xs[[i+1]] - xs[[i]])^2 + (ys[[i+1]] - ys[[i]])^2 == len^2, {i, nL}];"
        " obj = Total[ys];"
        " vars = Join[Table[{xv[[i]], i/nL}, {i, nL - 1}],"
        "             Table[{yv[[i]], -0.3 Sin[Pi i/nL]}, {i, nL - 1}]];"
        " r = Check[FindMinimum[Evaluate[{obj, And @@ cons}], Evaluate[vars], Method -> \"SLSQP\"], $Failed];"
        " r =!= $Failed && Abs[First[r] + 3.015326] < 1.*^-4 &&"
        " Max[Abs[(cons /. Equal -> Subtract) /. Last[r]]] < 1.*^-8]");
}

/* S9 a small-scale black-box objective (|grad f| ~ 1e-5) under box bounds and
 * a linear sum constraint -- the shape of an optimal-design compliance.
 * SLSQP made no progress on it (500 iterations, unscaled B = I); it now
 * scales the objective by 1/|grad f(x0)|.  Automatic takes SQP for linear
 * constraints, and at WorkingPrecision refines the active set in MPFR
 * (d pinned at its bound 1, one pivot eliminated).  Exact minimum:
 * v ~ sqrt(w) on the free cells, a = 11/6, b = 11/3, c = 11/2, d = 1,
 * f = 10^-4 (36/11 + 1/100) = 3611/11000000. */
#define DESIGN_OBJ "obj[v_ /; VectorQ[v, NumericQ]] := " \
    "10^-4 (1/v[[1]] + 4/v[[2]] + 9/v[[3]] + 1/100/v[[4]]); "
#define DESIGN_CALL(opts) "FindMinimum[{obj[{a, b, c, d}], 1 <= a <= 100 && 1 <= b <= 100 && " \
    "1 <= c <= 100 && 1 <= d <= 100 && a + b + c + d == 12}, " \
    "{{a, 3}, {b, 3}, {c, 3}, {d, 3}}" opts "]"
static void test_small_scale_blackbox_design(void) {
    check_true("Module[{obj, a, b, c, d, r}, " DESIGN_OBJ
               "r = " DESIGN_CALL(", Method -> \"SLSQP\"") "; "
               "Abs[First[r]/(3611/11000000) - 1] < 10^-12 && "
               "Abs[(a /. Last[r]) - 11/6] < 10^-6 && Abs[(d /. Last[r]) - 1] < 10^-9]");
    check_true("Module[{obj, a, b, c, d, r}, " DESIGN_OBJ
               "r = " DESIGN_CALL("") "; "
               "Abs[First[r]/(3611/11000000) - 1] < 10^-12]");
    /* WorkingPrecision with linear constraints: no machine fallback */
    check_true("Module[{obj, a, b, c, d, r}, " DESIGN_OBJ
               "r = Check[" DESIGN_CALL(", WorkingPrecision -> 40") ", $Failed]; "
               "r =!= $Failed && Precision[First[r]] >= 30 && "
               "Abs[First[r]/(3611/11000000) - 1] < 10^-30 && "
               "Abs[(c /. Last[r]) - 11/2] < 10^-15]");
    check_true("Module[{x, y, r}, r = Check[FindMinimum[{x^2 + y^2, x + y >= 1 && x - y == 0}, "
               "{x, y}, WorkingPrecision -> 30], $Failed]; "
               "r =!= $Failed && Precision[First[r]] >= 25 && Abs[First[r] - 1/2] < 10^-25]");
}

/* S10 NONLINEAR constraints at WorkingPrecision: the machine solve finds the
 * active set, Newton on its KKT system (fm_kkt_refine_mpfr) refines it to the
 * working precision -- no FindMinimum::nimpl machine fallback.  Exact
 * answers: an active disc (-Sqrt[2] at x = y = -1/Sqrt[2]); a disc and a
 * pinned bound (x = 1, y = Sqrt[3]); an equality circle (x y = -1 at
 * (1, -1)); a black-box objective projected onto the unit disc
 * ((Sqrt[5] - 1)^2 at (1, 2)/Sqrt[5]); an inactive nonlinear inequality. */
static void test_nonlinear_constraints_wp(void) {
    check_true("Module[{x, y, r}, r = Check[FindMinimum[{x + y, x^2 + y^2 <= 1}, "
               "{{x, 0}, {y, 0}}, WorkingPrecision -> 40], $Failed]; "
               "r =!= $Failed && Precision[First[r]] >= 35 && "
               "Abs[First[r] + Sqrt[2]] < 10^-35 && Abs[(x /. Last[r]) + 1/Sqrt[2]] < 10^-30]");
    check_true("Module[{x, y, r}, r = Check[FindMinimum[{(x - 3)^2 + (y - 3)^2, "
               "x^2 + y^2 <= 4 && 0 <= x <= 1}, {{x, 0.5}, {y, 0.5}}, "
               "WorkingPrecision -> 40], $Failed]; "
               "r =!= $Failed && Abs[First[r] - (4 + (3 - Sqrt[3])^2)] < 10^-35 && "
               "Abs[(y /. Last[r]) - Sqrt[3]] < 10^-30 && (x /. Last[r]) == 1]");
    check_true("Module[{x, y, r}, r = Check[FindMinimum[{x y, x^2 + y^2 == 2}, "
               "{{x, 1.2}, {y, -0.8}}, WorkingPrecision -> 50], $Failed]; "
               "r =!= $Failed && Precision[First[r]] >= 45 && Abs[First[r] + 1] < 10^-45 && "
               "Abs[(x /. Last[r]) - 1] < 10^-40]");
    check_true("Module[{bb, a, b, r}, bb[p_?NumericQ, q_?NumericQ] := (p - 1)^2 + (q - 2)^2; "
               "r = Check[FindMinimum[{bb[a, b], a^2 + b^2 <= 1}, {{a, 0}, {b, 0}}, "
               "WorkingPrecision -> 40], $Failed]; "
               "r =!= $Failed && Abs[First[r] - (Sqrt[5] - 1)^2] < 10^-30 && "
               "Abs[(b /. Last[r]) - 2/Sqrt[5]] < 10^-25]");
    check_true("Module[{x, y, r}, r = Check[FindMinimum[{(x - 1/3)^2 + (y - 1/4)^2, "
               "x^2 + y^2 <= 4}, {{x, 1}, {y, 1}}, WorkingPrecision -> 40], $Failed]; "
               "r =!= $Failed && Abs[(x /. Last[r]) - 1/3] < 10^-30 && "
               "Abs[(y /. Last[r]) - 1/4] < 10^-30]");
}

/* B2 (campaign 2026-12-23): the first SQP step, taken with B = I, is the
 * raw gradient step; on a fit objective it moved the exponent from b = 0.5 to
 * b = -423, a plateau where Exp[b x] underflows and the merit (1069) is below
 * the start's, and the run stopped there silently.  Oracles (scipy SLSQP from
 * (0, 0); the 1-D minimisation over b with a = 2.1 by scipy BFGS):
 * a == 2.1 -> b = 0.29327838, SS = 0.15266164; the two linear inequalities ->
 * a = 1.46790537, b = 0.30320946, SS = 67.2799067. */
static void test_fit_plateau_first_step(void) {
    const char* setup = "d = Table[{x, 2. Exp[0.3 x] + 0.05 (-1)^x}, {x, 0, 8}]; "
                        "obj = Total[(a Exp[b d[[All,1]]] - d[[All,2]])^2]; ";
    char buf[1024];
    const char* cases[] = {
        "With[{r = FindMinimum[{obj, a == 2.1}, {{a, 2}, {b, 0.5}}]}, "
        "Abs[(b /. Last[r]) - 0.29327838] < 1.*^-6 && Abs[First[r] - 0.15266164] < 1.*^-7]",
        "With[{r = FindMinimum[{obj, a == 2.1}, {a, b}]}, Abs[(b /. Last[r]) - 0.29327838] < 1.*^-6]",
        "With[{r = FindMinimum[{obj, a == 2.1}, {{a, 2}, {b, 0.5}}, Method -> \"SLSQP\"]}, "
        "Abs[(b /. Last[r]) - 0.29327838] < 1.*^-6]",
        "With[{r = FindMinimum[{obj, a + 10 b <= 4.5, a + b <= 2}, {{a, 2}, {b, 0.5}}]}, "
        "Abs[(a /. Last[r]) - 1.46790537] < 1.*^-5 && Abs[(b /. Last[r]) - 0.30320946] < 1.*^-6 && "
        "Abs[First[r] - 67.2799067] < 1.*^-5]",
        /* no General::unfl from the internal probes */
        "Check[FindMinimum[{obj, a == 2.1}, {{a, 2}, {b, -600}}]; True, False]",
    };
    for (size_t i = 0; i < sizeof cases / sizeof cases[0]; i++) {
        snprintf(buf, sizeof buf, "%s%s", setup, cases[i]);
        check_true(buf);
    }
    check_true("Clear[d, obj]; True");
}

int main(void) {
    symtab_init();
    core_init();
    /* Numeric routines emit expected diagnostics (infeas, lstol, ...); keep
     * them off stdout so only FAIL lines show. */
    test_mute_messages();

    /* S1 unconstrained reduction */
    TEST(test_rosenbrock_2d);
    TEST(test_illcond_quadratic);
    TEST(test_sphere);

    /* S2 equality-constrained */
    TEST(test_eq_linear_line);
    TEST(test_eq_circle);
    TEST(test_eq_offset_line);

    /* S3 inequality-constrained */
    TEST(test_ineq_corner);
    TEST(test_ineq_halfplane);
    TEST(test_ineq_offset);

    /* S4 mixed eq + ineq + bounds */
    TEST(test_hs71);
    TEST(test_mixed_eq_ineq);
    TEST(test_portfolio_simplex);

    /* S5 box-only */
    TEST(test_box_rosenbrock);
    TEST(test_box_bracket_spec);

    /* S6 FindMaximum */
    TEST(test_findmaximum_eq);
    TEST(test_findmaximum_ineq);

    /* S7 edge cases / options */
    TEST(test_n1);
    TEST(test_gradient_override);
    TEST(test_alias);
    TEST(test_parity_quasinewton);
    TEST(test_inconsistent_no_crash);
    TEST(test_shape);
    TEST(test_no_leak_many_calls);

    /* S8 coupled equalities, infeasible start */
    TEST(test_hanging_chain);

    /* S9 small-scale black box, linear constraints, WorkingPrecision */
    TEST(test_small_scale_blackbox_design);

    /* S10 nonlinear constraints at WorkingPrecision */
    TEST(test_nonlinear_constraints_wp);

    /* B2: first step on a plateau */
    TEST(test_fit_plateau_first_step);

    printf("All SLSQP tests passed!\n");
    return 0;
}
