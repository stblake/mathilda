/*
 * test_series_dispatch.c -- the per-head dispatch of Series (series_expand)
 * and the expression-level splitting in front of it.
 *
 * Covers: nowhere-holomorphic heads (Abs, Sign, Re, Im, Conjugate, Arg) kept
 * as opaque factors unless the assumptions make their argument real with a
 * known sign; piecewise-real heads (Max, Min, Clip, Boole, the step
 * functions) expanded on their branch or declined at a branch point;
 * Taylor-via-D declining on a non-analytic Derivative or an unevaluated
 * Bessel function at 0; the term counts of the truncated-sum rewrites under a
 * Puiseux inner argument; the Zeta expansion at 0; a step-function jump inside
 * an If condition; and the expansions added for LogGamma at 0, symbolic powers
 * of a vanishing base, Bessel functions of symbolic order, PolyLog[2, u] at
 * u = 1, LogIntegral at 1, 0F1, and the derivative rules of Gudermannian,
 * Haversine, DawsonF and BarnesG; and an undefined function of a Puiseux
 * argument (issue #285).
 *
 * Exact forms are compared through InputForm where the form is canonical;
 * elsewhere the residual N[(f - Normal[s]) /. x -> x0 + h] is checked to
 * shrink like h^(n+1).
 */

#include "eval.h"
#include "parse.h"
#include "expr.h"
#include "symtab.h"
#include "message.h"
#include "core.h"
#include "test_utils.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>

static void define_residual_check(void);

static bool g_setup_done = false;
static void setup_full(void) {
    symtab_init();
    core_init();
    if (!g_setup_done) {
        const char* ups[] = { ".", "..", "../..", "../../..", "../../../..", NULL };
        for (int i = 0; ups[i]; i++) {
            char path[256];
            snprintf(path, sizeof(path), "%s/src/internal/init.m", ups[i]);
            if (access(path, F_OK) == 0) {
                (void)!chdir(ups[i]);
                break;
            }
        }
        g_setup_done = true;
    }
    Expr* c = parse_expression("Get[\"src/internal/init.m\"]");
    if (c) {
        Expr* r = evaluate(c);
        expr_free(c);
        if (r) expr_free(r);
    }
    define_residual_check();
}

static void assert_input(const char* input, const char* expected) {
    char buf[4096];
    snprintf(buf, sizeof(buf), "InputForm[%s]", input);
    assert_eval_eq(buf, expected, 0);
}

/* The residual of s = Series[f, {x, x0, n}] at x = x0 + h dir, divided by
 * h^e (e the O-term exponent of the series, n + 1 for a whole-number grid),
 * stays bounded between h = 10^-4 and 10^-6: their ratio is below 10 (a
 * missing or wrong term of order k < e makes it 100^(e - k), which is >= 100
 * on a whole-number grid and >= 100^(1/den) > 10 for den <= 2 -- the checks
 * below use den <= 2 or exact forms).  Defined after every reset as a Mathilda
 * function, residualOK[f, x0, n, dir]. */
static void define_residual_check(void) {
    Expr* c = parse_expression(
        "residualOK[f_, x0_, n_, dir_] := Module[{s = Series[f, {x, x0, n}], g, q, sds, e},"
        "  sds = Cases[{s}, HoldPattern[SeriesData[__]], Infinity];"
        "  e = If[sds === {}, n + 1, Min[Map[#[[5]]/#[[6]] &, sds]]];"
        "  g = f - Normal[s];"
        "  q = Block[{$MaxExtraPrecision = 4000},"
        "        Table[Abs[N[(g /. x -> x0 + h dir), 30]]/h^e, {h, {10^-4, 10^-6}}]];"
        "  Head[s] =!= Series && VectorQ[q, NumericQ] && q[[2]] < 10 (q[[1]] + 10^-40)]");
    if (c) {
        Expr* r = evaluate(c);
        expr_free(c);
        if (r) expr_free(r);
    }
}

static void assert_residual(const char* f, const char* x0, int n) {
    char buf[1024];
    /* the real direction and a complex one */
    snprintf(buf, sizeof(buf), "residualOK[%s, %s, %d, 1] && residualOK[%s, %s, %d, Exp[2/5 I]]",
             f, x0, n, f, x0, n);
    assert_eval_eq(buf, "True", 1);
}

/* ---- C1: nowhere-holomorphic heads ---- */
static void test_nonholomorphic_opaque(void) {
    setup_full();
    /* No Derivative[k][Abs] coefficients: the expression is kept as it is. */
    assert_input("Series[Abs[x], {x, 0, 3}]", "Abs[x]");
    assert_input("Series[Abs[x], {x, 1, 3}]", "Abs[x]");
    assert_input("Series[Sign[x], {x, 2, 3}]", "Sign[x]");
    assert_input("Series[Re[x], {x, 1, 2}]", "Re[x]");
    assert_input("Series[Conjugate[x], {x, 1, 2}]", "Conjugate[x]");
    assert_input("Series[Abs[Sin[x]], {x, 1, 3}]", "Abs[Sin[x]]");
    assert_input("Series[Exp[Abs[x - 1]], {x, 0, 2}]", "E^Abs[-1 + x]");
    assert_input("Series[f[Abs[x]], {x, 0, 2}]", "f[Abs[x]]");
    /* an opaque factor multiplies the expanded rest, an opaque summand adds */
    assert_input("Series[Abs[x - 1] Exp[x], {x, 0, 3}]",
                 "Abs[-1 + x]*SeriesData[x, 0, {1, 1, 1/2, 1/6}, 0, 4, 1]");
    assert_residual("Abs[x - 1] Exp[x]", "0", 3);
    assert_residual("Abs[x - 1] + Sin[x]", "0", 3);
    /* An assumption that does not make the argument real resolves nothing:
     * Abs[1 + I x] is 1 + x^2/2 + ..., not 1 + I x. */
    assert_input("Series[Abs[1 + I x], {x, 0, 2}, Assumptions -> a > 0]", "Abs[1 + I*x]");
    assert_input("Series[Arg[1 + I x], {x, 0, 2}]", "Arg[1 + I*x]");
    assert_input("Series[Sign[1 + I x], {x, 0, 2}, Assumptions -> a > 0]", "Sign[1 + I*x]");
    assert_input("Assuming[x < 0, Series[Abs[1 + Sqrt[x]], {x, 0, 2}]]", "Abs[1 + Sqrt[x]]");
    /* a real argument with a known sign resolves */
    assert_input("Series[Abs[x], {x, 0, 3}, Assumptions -> x > 0]", "SeriesData[x, 0, {1}, 1, 4, 1]");
    assert_input("Series[Abs[x - 1], {x, 0, 2}, Assumptions -> Element[x, Reals]]",
                 "SeriesData[x, 0, {1, -1}, 0, 3, 1]");
    assert_input("Series[Sign[x], {x, 1, 2}, Assumptions -> Element[x, Reals]]",
                 "SeriesData[x, 1, {1}, 0, 3, 1]");
    assert_input("Series[Arg[x], {x, -1, 2}, Assumptions -> Element[x, Reals]]",
                 "SeriesData[x, -1, {Pi}, 0, 3, 1]");
    assert_input("Series[Abs[x - a], {x, 0, 2}, Assumptions -> a > 0 && x > 0]",
                 "SeriesData[x, 0, {a, -1}, 0, 3, 1]");
}

/* ---- C1: piecewise-real heads on their branch ---- */
static void test_piecewise_branches(void) {
    setup_full();
    assert_input("Series[Max[x, 0], {x, 1, 3}]", "SeriesData[x, 1, {1, 1}, 0, 4, 1]");
    assert_input("Series[Min[x, 0, Sin[x]], {x, -1, 2}]", "SeriesData[x, -1, {-1, 1}, 0, 3, 1]");
    assert_input("Series[Clip[x], {x, 1/2, 3}]", "SeriesData[x, 1/2, {1/2, 1}, 0, 4, 1]");
    assert_input("Series[Clip[x], {x, 2, 2}]", "SeriesData[x, 2, {1}, 0, 3, 1]");
    assert_input("Series[Boole[x > 0], {x, 1, 2}]", "SeriesData[x, 1, {1}, 0, 3, 1]");
    assert_input("Series[Mod[x, 2], {x, 1, 2}]", "SeriesData[x, 1, {1, 1}, 0, 3, 1]");
    assert_input("Series[FractionalPart[x], {x, -5/2, 2}]", "SeriesData[x, -5/2, {-1/2, 1}, 0, 3, 1]");
    assert_input("Series[Floor[x] Exp[x], {x, 3/2, 1}]", "SeriesData[x, 3/2, {E^(3/2), E^(3/2)}, 0, 2, 1]");
    /* branch points, undecidable comparisons, non-relational conditions */
    assert_input("Series[Max[x, 0], {x, 0, 2}]", "Series[Max[0, x], {x, 0, 2}]");
    assert_input("Series[Max[x, y], {x, 1, 2}]", "Series[Max[x, y], {x, 1, 2}]");
    assert_input("Series[Mod[x, 2], {x, 2, 2}]", "Series[Mod[x, 2], {x, 2, 2}]");
    assert_input("Series[Round[x], {x, 1/2, 2}]", "Series[Round[x], {x, 1/2, 2}]");
    assert_input("Series[Boole[Element[x, Integers]], {x, 1, 2}]",
                 "Series[Boole[Element[x, Integers]], {x, 1, 2}]");
}

/* ---- C5: a jump of a step function inside a condition ---- */
static void test_condition_jump(void) {
    setup_full();
    /* 1 just left of x = 1, 2 from 1 on: no series */
    assert_input("Series[If[Floor[x] < 1/2, 1, 2], {x, 1, 2}]",
                 "Series[If[Floor[x] < 1/2, 1, 2], {x, 1, 2}]");
    assert_input("Series[If[Floor[x] < 1/2, 1, 2], {x, 3/2, 2}]", "SeriesData[x, 3/2, {2}, 0, 3, 1]");
}

/* ---- C2: Bessel functions of symbolic order at 0 ---- */
static void test_bessel_symbolic_order(void) {
    setup_full();
    assert_input("Series[BesselJ[n, x], {x, 0, 4}]",
                 "x^n*SeriesData[x, 0, {1/(2^n*Gamma[1 + n]), 0, -(2^(-2 - n)/((1 + n)*Gamma[1 + n])), "
                 "0, 2^(-5 - n)/((1 + n)*(2 + n)*Gamma[1 + n])}, 0, 5, 1]");
    assert_input("Series[BesselI[n, x], {x, 0, 2}]",
                 "x^n*SeriesData[x, 0, {1/(2^n*Gamma[1 + n]), 0, 2^(-2 - n)/((1 + n)*Gamma[1 + n])}, 0, 3, 1]");
    assert_input("Series[x^n BesselJ[n, x], {x, 0, 2}]",
                 "x^(2*n)*SeriesData[x, 0, {1/(2^n*Gamma[1 + n]), 0, -(2^(-2 - n)/((1 + n)*Gamma[1 + n]))}, 0, 3, 1]");
    assert_input("Series[BesselJ[1/3, x], {x, 0, 2}]",
                 "SeriesData[x, 0, {1/(2^(1/3)*Gamma[4/3])}, 1, 7, 3]");
    assert_residual("BesselJ[3/7, x]", "0", 4);
    assert_residual("BesselJ[2/5, I x]", "0", 4);
    assert_residual("BesselI[1/3, Sin[x]]", "0", 4);
    /* away from 0 the order may stay symbolic: plain Taylor coefficients */
    assert_input("Series[BesselJ[n, x], {x, 1, 1}]",
                 "SeriesData[x, 1, {BesselJ[n, 1], (BesselJ[-1 + n, 1] - BesselJ[1 + n, 1])/2}, 0, 2, 1]");
    assert_input("Series[Hypergeometric0F1Regularized[b, x], {x, 0, 2}]",
                 "SeriesData[x, 0, {Gamma[b]^(-1), 1/(b*Gamma[b]), 1/(2*b*(1 + b)*Gamma[b])}, 0, 3, 1]");
    assert_input("Series[Hypergeometric0F1[b, x^2], {x, 0, 4}]",
                 "SeriesData[x, 0, {1, 0, b^(-1), 0, 1/(2*b*(1 + b))}, 0, 5, 1]");
}

/* ---- C3: truncated sums under a Puiseux inner argument ---- */
static void test_truncated_sum_valuation(void) {
    setup_full();
    assert_residual("ExpIntegralE[1, x^(1/4)]", "0", 10);
    assert_residual("Zeta[1 + x^(1/4)]", "0", 12);
    assert_residual("WeierstrassP[Sqrt[x], {4, 4}]", "0", 30);
    assert_residual("BesselY[0, x^(1/4)]", "0", 20);
    assert_residual("KelvinKer[0, x^(1/4)]", "0", 20);
    /* the x^(14/4) coefficient of E_1(x^(1/4)) is -1/(14 14!) */
    assert_input("SeriesCoefficient[Series[ExpIntegralE[1, x^(1/4)], {x, 0, 10}], 7/2]", "-1/1220496076800");
    assert_eval_eq("SeriesCoefficient[ExpIntegralE[1, x^(1/4)], {x, 0, 10}] == -1/(40 40!)",
                   "True", 1);
}

/* ---- C4: Zeta at 0, every padded slot honest ---- */
static void test_zeta_at_zero(void) {
    setup_full();
    assert_input("SeriesCoefficient[Zeta[x]/x^5, {x, 0, -1}]", "Derivative[4][Zeta][0]/24");
    assert_input("SeriesCoefficient[Zeta[x]/x^5, {x, 0, 0}]", "Derivative[5][Zeta][0]/120");
    assert_eval_eq("Abs[N[SeriesCoefficient[Zeta[x]/x^5, {x, 0, -1}]] + 0.999879] < 10^-5", "True", 1);
    assert_input("SeriesCoefficient[Zeta[x], {x, 0, 1}]", "-1/2*Log[2*Pi]");
    assert_input("SeriesCoefficient[Zeta[x], {x, 0, 4}]", "Derivative[4][Zeta][0]/24");
}

/* ---- C6: new expansions ---- */
static void test_new_expansions(void) {
    setup_full();
    assert_input("Series[LogGamma[x], {x, 0, 3}]",
                 "SeriesData[x, 0, {-Log[x], -EulerGamma, Pi^2/12, PolyGamma[2, 1]/6}, 0, 4, 1]");
    assert_residual("LogGamma[x]", "0", 3);
    assert_input("Series[Sin[x]^a, {x, 0, 4}]",
                 "x^a*SeriesData[x, 0, {1, 0, -1/6*a, 0, a/120 + ((-1 + a)*a)/72}, 0, 5, 1]");
    assert_input("Series[(x + a x^2)^b, {x, 0, 2}]",
                 "x^b*SeriesData[x, 0, {1, a*b, (a^2*(-1 + b)*b)/2}, 0, 3, 1]");
    assert_input("Series[(-x + x^2)^b, {x, 0, 1}]", "(-x)^b*SeriesData[x, 0, {1, -b}, 0, 2, 1]");
    assert_residual("Sin[x]^(3/7)", "0", 4);
    assert_input("Series[PolyLog[2, x], {x, 1, 2}]",
                 "SeriesData[x, 1, {Pi^2/6, 1 - Log[1 - x], -1/4 + Log[1 - x]/2}, 0, 3, 1]");
    assert_input("Series[PolyLog[2, 1 - x], {x, 0, 3}]",
                 "SeriesData[x, 0, {Pi^2/6, -1 + Log[x], -1/4 + Log[x]/2, -1/9 + Log[x]/3}, 0, 4, 1]");
    assert_input("Series[LogIntegral[x], {x, 1, 3}]",
                 "SeriesData[x, 1, {EulerGamma + (-Log[(-1 + x)^(-1)] + Log[-1 + x])/2, 1/2, -1/24, 1/72}, 0, 4, 1]");
    /* both sides of the cuts */
    assert_eval_eq("residualOK[PolyLog[2, x], 1, 2, Exp[3 I]] && residualOK[PolyLog[2, x], 1, 2, Exp[-3 I]]",
                   "True", 1);
    assert_eval_eq("residualOK[LogIntegral[x], 1, 3, Exp[3 I]] && residualOK[LogIntegral[x], 1, 3, Exp[-3 I]]",
                   "True", 1);
    assert_eval_eq("residualOK[LogGamma[x], 0, 3, Exp[3 I]] && residualOK[LogGamma[x], 0, 3, Exp[-3 I]]",
                   "True", 1);
}

/* ---- C6: derivative rules ---- */
static void test_derivative_rules(void) {
    setup_full();
    assert_input("D[{Gudermannian[x], InverseGudermannian[x], Haversine[x], DawsonF[x]}, x]",
                 "{Sech[x], Sec[x], Sin[x]/2, 1 - 2*x*DawsonF[x]}");
    /* each against a central difference */
    assert_eval_eq("With[{h = 10^-20}, Max[Abs[N[{"
                   "(BarnesG[3/2 + h] - BarnesG[3/2 - h])/(2 h) - (D[BarnesG[x], x] /. x -> 3/2),"
                   "(InverseHaversine[1/3 + h] - InverseHaversine[1/3 - h])/(2 h) - (D[InverseHaversine[x], x] /. x -> 1/3),"
                   "(DawsonF[1 + h] - DawsonF[1 - h])/(2 h) - (D[DawsonF[x], x] /. x -> 1),"
                   "(Gudermannian[1 + h] - Gudermannian[1 - h])/(2 h) - Sech[1]}, 50]]] < 10^-30]",
                   "True", 1);
    assert_input("Series[Gudermannian[x], {x, 0, 4}]", "SeriesData[x, 0, {1, 0, -1/6}, 1, 5, 1]");
    assert_residual("BarnesG[x]", "2", 3);
    assert_residual("DawsonF[x]", "1", 4);
}

/* ---- C9: an undefined function of a Puiseux argument (issue #285).  The
 * composite's first y-derivative is infinite at 0, so Taylor-via-D cannot
 * expand it; the outer-Taylor composition does, with the formal coefficients
 * Derivative[k][g][g0]/k! that Taylor-via-D leaves for g[y]. ---- */
static void test_undefined_of_puiseux(void) {
    setup_full();
    /* the issue's case: orders 0, 1/2, 1 */
    assert_input("Series[g[Sqrt[y]], {y, 0, 1}]",
                 "SeriesData[y, 0, {g[0], Derivative[1][g][0], Derivative[2][g][0]/2}, 0, 3, 2]");
    /* a cube root: denominator 3 */
    assert_input("Series[g[y^(1/3)], {y, 0, 1}]",
                 "SeriesData[y, 0, {g[0], Derivative[1][g][0], Derivative[2][g][0]/2, Derivative[3][g][0]/6}, 0, 4, 3]");
    /* a scaled inner argument */
    assert_input("Series[g[2 Sqrt[y]], {y, 0, 1}]",
                 "SeriesData[y, 0, {g[0], 2*Derivative[1][g][0], 2*Derivative[2][g][0]}, 0, 3, 2]");
    /* a symbolic expansion point of the outer function */
    assert_input("Series[g[a + Sqrt[y]], {y, 0, 1}]",
                 "SeriesData[y, 0, {g[a], Derivative[1][g][a], Derivative[2][g][a]/2}, 0, 3, 2]");
    /* a Puiseux inner series with two terms */
    assert_input("Series[g[Sqrt[y] + y], {y, 0, 1}]",
                 "SeriesData[y, 0, {g[0], Derivative[1][g][0], Derivative[1][g][0] + Derivative[2][g][0]/2}, 0, 3, 2]");
    /* a power of the composite */
    assert_input("Series[g[Sqrt[y]]^2, {y, 0, 1}]",
                 "SeriesData[y, 0, {g[0]^2, 2*g[0]*Derivative[1][g][0], Derivative[1][g][0]^2 + g[0]*Derivative[2][g][0]}, 0, 3, 2]");
    /* a product of two composites */
    assert_input("Series[g[Sqrt[y]] h[Sqrt[y]], {y, 0, 1}]",
                 "SeriesData[y, 0, {g[0]*h[0], h[0]*Derivative[1][g][0] + g[0]*Derivative[1][h][0], Derivative[1][g][0]*Derivative[1][h][0] + (h[0]*Derivative[2][g][0])/2 + (g[0]*Derivative[2][h][0])/2}, 0, 3, 2]");
    /* a sum with a head that has its own kernel */
    assert_input("Series[g[Sqrt[y]] + Sin[Sqrt[y]], {y, 0, 1}]",
                 "SeriesData[y, 0, {g[0], 1 + Derivative[1][g][0], Derivative[2][g][0]/2}, 0, 3, 2]");
    /* a finite expansion point other than 0 */
    assert_input("Series[g[Sqrt[x - 1]], {x, 1, 1}]",
                 "SeriesData[x, 1, {g[0], Derivative[1][g][0], Derivative[2][g][0]/2}, 0, 3, 2]");
    /* the x-dependent slot first ... */
    assert_input("Series[g[Sqrt[y], b], {y, 0, 1}]",
                 "SeriesData[y, 0, {g[0, b], Derivative[1, 0][g][0, b], Derivative[2, 0][g][0, b]/2}, 0, 3, 2]");
    /* ... or second */
    assert_input("Series[g[b, Sqrt[y]], {y, 0, 1}]",
                 "SeriesData[y, 0, {g[b, 0], Derivative[0, 1][g][b, 0], Derivative[0, 2][g][b, 0]/2}, 0, 3, 2]");
    /* a quotient by an analytic factor */
    assert_input("Series[g[Sqrt[y]]/(1 + y), {y, 0, 1}]",
                 "SeriesData[y, 0, {g[0], Derivative[1][g][0], -g[0] + Derivative[2][g][0]/2}, 0, 3, 2]");
    /* a Puiseux inner argument with a gap: exponents 3/2 and 3 */
    assert_input("Series[g[y^(3/2)], {y, 0, 3}]",
                 "SeriesData[y, 0, {g[0], 0, 0, Derivative[1][g][0], 0, 0, Derivative[2][g][0]/2}, 0, 7, 2]");
    /* at Infinity */
    assert_input("Series[g[1/Sqrt[y]], {y, Infinity, 1}]",
                 "SeriesData[y^(-1), 0, {g[0], Derivative[1][g][0], Derivative[2][g][0]/2}, 0, 3, 2]");
    /* a known head of the composite */
    assert_input("Series[Exp[g[Sqrt[y]]], {y, 0, 1}]",
                 "SeriesData[y, 0, {E^g[0], E^g[0]*Derivative[1][g][0], E^g[0]*(Derivative[1][g][0]^2/2 + Derivative[2][g][0]/2)}, 0, 3, 2]");
    /* nested undefined heads */
    assert_input("Series[g[h[Sqrt[y]]], {y, 0, 1}]",
                 "SeriesData[y, 0, {g[h[0]], Derivative[1][g][h[0]]*Derivative[1][h][0], (Derivative[1][h][0]^2*Derivative[2][g][h[0]])/2 + (Derivative[1][g][h[0]]*Derivative[2][h][0])/2}, 0, 3, 2]");
    /* a formal derivative as the head */
    assert_input("Series[g'[Sqrt[y]], {y, 0, 1}]",
                 "SeriesData[y, 0, {Derivative[1][g][0], Derivative[2][g][0], Derivative[3][g][0]/2}, 0, 3, 2]");
    /* an analytic inner function of a Puiseux argument */
    assert_input("Series[g[Sin[Sqrt[y]]], {y, 0, 2}]",
                 "SeriesData[y, 0, {g[0], Derivative[1][g][0], Derivative[2][g][0]/2, -1/6*Derivative[1][g][0] + Derivative[3][g][0]/6, -1/6*Derivative[2][g][0] + Derivative[4][g][0]/24}, 0, 5, 2]");
    /* under an assumption */
    assert_input("Series[g[Sqrt[y]], {y, 0, 1}, Assumptions -> y > 0]",
                 "SeriesData[y, 0, {g[0], Derivative[1][g][0], Derivative[2][g][0]/2}, 0, 3, 2]");
    /* a cancelling difference: only g'[0] y^2 is left */
    assert_input("Series[g[Sqrt[y] + y^2] - g[Sqrt[y]], {y, 0, 2}]",
                 "SeriesData[y, 0, {Derivative[1][g][0]}, 4, 5, 2]");
    /* the expansion is the z-series of g[z] at twice the order, with z = Sqrt[y] */
    assert_eval_eq("Simplify[Normal[Series[g[Sqrt[y]], {y, 0, 2}]] - "
                   "(Normal[Series[g[z], {z, 0, 4}]] /. z -> Sqrt[y])]", "0", 1);
    /* a concrete g reproduces the expansion of the concrete composite */
    assert_eval_eq("Simplify[(Normal[Series[g[Sqrt[y]], {y, 0, 3}]] /. g -> Cos) - "
                   "Normal[Series[Cos[Sqrt[y]], {y, 0, 3}]]]", "0", 1);
    assert_eval_eq("Simplify[(Normal[Series[g[a + y^(1/3)], {y, 0, 1}]] /. g -> Exp) - "
                   "Normal[Series[Exp[a + y^(1/3)], {y, 0, 1}]]]", "0", 1);
    assert_eval_eq("Simplify[(Normal[Series[g[Sqrt[y]], {y, 0, 2}]] /. g -> (1/(1 - #) &)) - "
                   "Normal[Series[1/(1 - Sqrt[y]), {y, 0, 2}]]]", "0", 1);
    /* still declined: a Derivative of a non-analytic head is no coefficient,
     * a step function and a nowhere-holomorphic head are not expanded */
    assert_input("Series[Abs'[Sqrt[y]], {y, 0, 1}]", "Series[Derivative[1][Abs][Sqrt[y]], {y, 0, 1}]");
    assert_input("Series[Floor[1 + Sqrt[y]], {y, 0, 1}]", "Series[Floor[1 + Sqrt[y]], {y, 0, 1}]");
    assert_input("Series[Re[g[Sqrt[y]]], {y, 0, 1}]", "Re[g[Sqrt[y]]]");
}

int main(void) {
    TEST(test_nonholomorphic_opaque);
    TEST(test_piecewise_branches);
    TEST(test_condition_jump);
    TEST(test_bessel_symbolic_order);
    TEST(test_truncated_sum_valuation);
    TEST(test_zeta_at_zero);
    TEST(test_new_expansions);
    TEST(test_derivative_rules);
    TEST(test_undefined_of_puiseux);
    printf("All series dispatch tests passed.\n");
    return 0;
}
