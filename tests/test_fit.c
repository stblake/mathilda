/* test_fit.c — unit tests for Fit and DesignMatrix.
 *
 * Expected output strings track the printer's canonical form; values match
 * the Wolfram Language reference results from the Fit documentation.
 */
#include "expr.h"
#include "eval.h"
#include "core.h"
#include "symtab.h"
#include "test_utils.h"
#include "parse.h"
#include "print.h"
#include <string.h>
#include <stdlib.h>

/* ---- Fit[data, funs, vars]: the L2 core ---- */

void test_fit_linear(void) {
    /* Line of best fit. */
    assert_eval_eq("Fit[{{0,1},{1,0},{3,2},{5,4}}, {1, x}, x]",
                   "0.186441 + 0.694915 x", 0);
}

void test_fit_quadratic(void) {
    assert_eval_eq("Fit[{{0,1},{1,0},{3,2},{5,4}}, {1, x, x^2}, x]",
                   "0.678392 - 0.266332 x + 0.190955 x^2", 0);
}

void test_fit_vars_as_list(void) {
    /* A bare symbol and a one-element list are equivalent. */
    assert_eval_eq("Fit[{{0,1},{1,0},{3,2},{5,4}}, {1, x}, {x}]",
                   "0.186441 + 0.694915 x", 0);
}

void test_fit_list_of_values(void) {
    /* {v1,...,vn} is paired with coordinates 1..n. */
    assert_eval_eq("Fit[{5,4,3,2,1,0,1,2,3,4,5}, {1, x, x^2}, x]",
                   "7.27273 - 2.0979 x + 0.174825 x^2", 0);
}

void test_fit_quartic_list(void) {
    assert_eval_eq("Fit[{5,4,3,2,1,0,1,2,3,4,5}, {1, x, x^2, x^3, x^4}, x]",
                   "4.54545 + 1.18881 x - 0.938228 x^2 + 0.13986 x^3 "
                   "- 0.00582751 x^4", 0);
}

void test_fit_plane(void) {
    /* Bivariate (plane) fit. */
    assert_eval_eq("Fit[{{0,0,0},{1,0,1},{0,1,2},{1,1,0},{1/2,1/2,1}}, "
                   "{1, x, y}, {x, y}]",
                   "0.8 - 0.5 x + 0.5 y", 0);
}

void test_fit_multivariate_quadratic(void) {
    assert_eval_eq("Fit[{{0,0,0},{1,0,1},{0,1,2},{1,1,0},{1/2,1/2,1}}, "
                   "{1, x, y, x^2, x y, y^2}, {x, y}]",
                   "0.0 + 1.75 x - 0.75 x^2 + 2.25 y - 3.0 x y - 0.25 y^2", 0);
}

void test_fit_transcendental_basis(void) {
    /* Sine basis (machine precision).  Sin[2 x] at these points is rounding
     * noise (~1e-16, not 0 in doubles), and the least-squares fit of the data
     * as given keeps it, as the reference does (-1.90577 Sin[x/2] - 0.199535
     * Sin[x] + 8.55035*10^15 Sin[2 x] there; the exact digits follow the libm's
     * sin at multiples of Pi).  Checked as least squares: the residual is no
     * worse than that of the fit without the noise column. */
    assert_eval_eq("Module[{d = N[{{-Pi,4},{-Pi/2,0},{0,1},{Pi/2,-1},{Pi,-4}}], f, r},"
                   " f = Fit[d, {Sin[x/2], Sin[x], Sin[2 x]}, x];"
                   " r[g_] := Norm[(g /. x -> #[[1]]) - #[[2]] & /@ d];"
                   " r[f] <= r[-4. Sin[x/2] + 2.32842712474619 Sin[x]] + 10^-12 && "
                   " Abs[Coefficient[f, Sin[2 x]]] > 10^10]", "True", 0);
}

/* ---- WorkingPrecision ---- */

void test_fit_exact_infinity(void) {
    /* Exact rational arithmetic. */
    assert_eval_eq("Fit[{{0,1},{1,0},{3,2},{5,4}}, {1, x, x^2}, x, "
                   "WorkingPrecision -> Infinity]",
                   "135/199 - 53/199 x + 38/199 x^2", 0);
}

void test_fit_24_digits(void) {
    /* 24-digit MPFR: the leading digits are stable. */
    assert_eval_startswith(
        "Fit[N[{{-Pi,4},{-Pi/2,0},{0,1},{Pi/2,-1},{Pi,-4}},24], "
        "{Sin[x/2], Sin[x], Sin[2 x]}, x]",
        "-4.00000000000000000000000 Sin[1/2 x] + 2.3284271247461");
}

void test_fit_auto_keeps_input_precision(void) {
    /* WorkingPrecision -> Automatic preserves high-precision input. */
    assert_eval_startswith(
        "Fit[{{0,1},{1,0},{3,2},{5,4}}, {1, x, x^2}, x, "
        "WorkingPrecision -> 24]",
        "0.678391959798994974874");
}

/* ---- Fit[{m, v}] design-matrix form ---- */

void test_fit_design_form_exact(void) {
    assert_eval_eq("Fit[{{{1,1},{1,2},{1,3}}, {1,2,3}}, "
                   "WorkingPrecision -> Infinity]",
                   "{0, 1}", 0);
}

void test_fit_design_form_hilbert(void) {
    assert_eval_eq("Fit[{N[HilbertMatrix[4]], Range[4]}]",
                   "{-64.0, 900.0, -2520.0, 1820.0}", 0);
}

/* ---- Regularization ---- */

void test_fit_tikhonov(void) {
    assert_eval_eq("Fit[{{0.,0.},{0.001,1},{0.01,1}}, {1, x, x^2}, x, "
                   "FitRegularization -> {\"Tikhonov\", 1}]",
                   "0.499985 + 0.00549961 x + 0.000050496 x^2", 0);
}

void test_fit_ridge_aliases(void) {
    /* "L2" and "RidgeRegression" are aliases of "Tikhonov". */
    assert_eval_eq("Fit[{{0.,0.},{0.001,1},{0.01,1}}, {1, x, x^2}, x, "
                   "FitRegularization -> {\"L2\", 1}]",
                   "0.499985 + 0.00549961 x + 0.000050496 x^2", 0);
    assert_eval_eq("Fit[{{0.,0.},{0.001,1},{0.01,1}}, {1, x, x^2}, x, "
                   "FitRegularization -> {\"RidgeRegression\", 1}]",
                   "0.499985 + 0.00549961 x + 0.000050496 x^2", 0);
}

void test_fit_lasso_sparsity(void) {
    /* Large penalty drives all non-constant coefficients to exactly zero;
     * 0.0 x^k then absorbs (an inexact zero absorbs its product), leaving 0.5. */
    assert_eval_eq("Fit[{{0.,0.},{0.001,1},{0.01,1},{.1,0},{1,1}}, "
                   "{1, x, x^2, x^3, x^4}, x, FitRegularization -> {\"LASSO\", 1}]",
                   "0.5", 0);
    /* "L1" is an alias of "LASSO". */
    assert_eval_eq("Fit[{{0.,0.},{0.001,1},{0.01,1},{.1,0},{1,1}}, "
                   "{1, x, x^2, x^3, x^4}, x, FitRegularization -> {\"L1\", 1}]",
                   "0.5", 0);
}

void test_fit_lasso_monotone(void) {
    /* A smaller penalty restores the most significant basis function. */
    assert_eval_startswith(
        "Fit[{{0.,0.},{0.001,1},{0.01,1},{.1,0},{1,1}}, "
        "{1, x, x^2, x^3, x^4}, x, FitRegularization -> {\"LASSO\", 0.5}]",
        "0.500006");
}

/* ---- NormFunction ---- */

void test_fit_l1_norm(void) {
    /* Least absolute deviations (IRLS) reproduces the exact LAD line. */
    assert_eval_eq("Fit[{{0,1},{1,0},{3,2},{5,4}}, {1, x}, x, "
                   "NormFunction -> Function[Norm[#, 1]]]",
                   "-1.0 + 1.0 x", 0);
}

/* Deadzone + a regularizer: the exact active-set finish (IRLS's vertex
 * heuristics stopped 2.5x above the LP optimum here; adversarial round 2 #3).
 * Oracle values: scipy linprog (LASSO) and SLSQP (Tikhonov), recorded. */
void test_fit_deadzone_regularized(void) {
    assert_eval_eq("Module[{d1, M1, y1, ob1, c3}, d1 = Table[{x, Sin[x] + 0.1 Cos[7 x]}, {x, 0., 3., 0.2}]; "
                   "M1 = Outer[#2 /. x -> #1 &, d1[[All, 1]], {1, x, x^2, x^3}]; y1 = d1[[All, 2]]; "
                   "ob1[c_] := Total[Max[0, Abs[#] - 0.5] & /@ (M1 . c - y1)] + 0.0001 Norm[c, 1]; "
                   "c3 = Fit[d1, {1, x, x^2, x^3}, x, \"BestFitParameters\", "
                   "NormFunction -> {\"DeadzoneLinearPenalty\", 0.5}, FitRegularization -> {\"LASSO\", 0.0001}]; "
                   "Abs[ob1[c3] - 4.488782829677958*^-5] < 10^-15]", "True", 0);
    assert_eval_eq("Module[{dh, bas, M, y, dz, c1, c2}, dh = Table[{x, Sin[x/10.] + 0.01 Cos[3 x]}, {x, 0., 30., 0.5}]; "
                   "bas = {1, x, x^2, x^3, x^4}; M = Outer[#2 /. x -> #1 &, dh[[All, 1]], bas]; y = dh[[All, 2]]; "
                   "dz[r_] := Total[Max[0, Abs[#] - 0.02] & /@ r]; "
                   "c2 = Fit[dh, bas, x, \"BestFitParameters\", NormFunction -> {\"DeadzoneLinearPenalty\", 0.02}, "
                   "FitRegularization -> {\"Tikhonov\", 0.1}]; "
                   "c1 = Fit[dh, bas, x, \"BestFitParameters\", NormFunction -> {\"DeadzoneLinearPenalty\", 0.02}, "
                   "FitRegularization -> {\"LASSO\", 0.1}]; "
                   "{dz[M . c2 - y] + 0.1 c2 . c2 < 0.000720015476548835 + 10^-15, "
                   "dz[M . c1 - y] + 0.1 Norm[c1, 1] < 0.009368696297647035 + 10^-15}]", "{True, True}", 0);
}

/* adversarial round 2: a monomial basis at a large offset keeps every column
 * (the coefficient snap compared raw sizes: 2 x^2 beside 2e12 was dropped);
 * non-finite data is Fit::fitm; a symbol in the basis is fitm without
 * NDArray::sym; complex data; Fit[{SparseArray, v}]; mixed precisions */
void test_fit_adv2(void) {
    assert_eval_eq("Module[{dat = Table[{x, 3. + 2 (x - 1.*^7)^2}, {x, 1.*^7, 1.*^7 + 10}], r}, "
                   "r = Quiet[Fit[dat, {1, x, x^2}, x, \"FitResiduals\"]]; Max[Abs[r]] < 1]", "True", 0);
    assert_eval_eq("Module[{dat = Table[{x, 3. + 2 (x - 1.*^6)^2}, {x, 1.*^6, 1.*^6 + 10}]}, "
                   "Abs[Coefficient[Quiet[Fit[dat, {1, x, x^2}, x]], x^2] - 2] < 10^-3]", "True", 0);
    assert_eval_eq("Check[Fit[{{1., 2.}, {2., Indeterminate}, {3., 4.}}, {1, x}, x], \"fitm\", Fit::fitm]", "\"fitm\"", 0);
    assert_eval_eq("Check[Fit[{{1., 2.}, {2., Infinity}, {3., 4.}}, {1, x}, x], \"fitm\", Fit::fitm]", "\"fitm\"", 0);
    assert_eval_eq("Check[Fit[{{1., 2.}, {2., ComplexInfinity}, {3., 4.}}, {1, x}, x], \"fitm\", Fit::fitm]", "\"fitm\"", 0);
    assert_eval_eq("Check[Fit[{{0, 1}, {1, 0}, {3, 2}, {5, 4}}, {1, x, a x}, x], \"m\", NDArray::sym]", "Fit[{{0, 1}, {1, 0}, {3, 2}, {5, 4}}, {1, x, a x}, x]", 0);
    /* symbolic data is still a symbolic fit (reference) */
    assert_eval_eq("FreeQ[Fit[{{0, a}, {1, b}, {2, c}}, {1, x}, x], Fit]", "True", 0);
    /* complex data (reference: (0.333 + 1.5 I) + (1. - 0.5 I) x) */
    assert_eval_eq("Max[Abs[CoefficientList[Fit[{{0, 1. + I}, {1, 2. I}, {2, 3.}}, {1, x}, x], x] - {1/3 + 3/2 I, 1 - I/2}]] < 10^-12",
                   "True", 0);
    assert_eval_eq("Max[Abs[Fit[{SparseArray[N[{{1, 0}, {1, 1}, {1, 3}, {1, 5}}]], N[{1, 0, 2, 4}]}] - "
                   "{0.1864406779661022, 0.6949152542372881}]] < 10^-12", "True", 0);
    /* adversarial round 3 #2: small basis columns are kept (the reference at
     * every scale); x ~ 1e-14: 0.93333 + 2.05*^14 x (was the constant 5.0333) */
    assert_eval_eq("Module[{f = Fit[{{1.*^-14, 3.}, {2.*^-14, 5.}, {3.*^-14, 7.1}}, {1, x}, x]}, "
                   "Abs[Coefficient[f, x] - 2.05*^14] < 10^2 && Abs[(f /. x -> 0) - 0.933333333333333] < 10^-9]", "True", 0);
    assert_eval_eq("Abs[Coefficient[Fit[{{1, 3.}, {2, 5.}, {3, 7.1}}, {1, 1.*^-14 x}, x], x] - 2.05] < 10^-9", "True", 0);
    assert_eval_eq("Module[{c = Fit[Table[{t 1.*^-8, 1 + 2 t + 3 t^2 + 0.01 (-1)^t}, {t, 0., 5.}], {1, x, x^2}, x, "
                   "\"BestFitParameters\"]}, Max[Abs[c/{1.00428571428571, 1.99828571428571*^8, 3.0*^16} - 1]] < 10^-8]", "True", 0);
    assert_eval_eq("Precision[Coefficient[Fit[{{0, N[1, 20]}, {1, N[1/3, 30]}, {3, N[2, 30]}, {5, N[4, 30]}}, {1, x}, x], x]] == 20",
                   "True", 0);
    assert_eval_eq("Precision[Coefficient[Fit[{{0, N[1, 30]}, {1, N[1/3, 30]}, {3, N[2, 30]}, {5, N[4, 30]}}, {1, x}, x], x]] == 30",
                   "True", 0);
}

/* ---- DesignMatrix ---- */

void test_designmatrix_univariate(void) {
    assert_eval_eq("DesignMatrix[{{0,1},{1,0},{3,2},{5,4}}, {1, x}, x]",
                   "{{1, 0}, {1, 1}, {1, 3}, {1, 5}}", 0);
}

void test_designmatrix_bivariate(void) {
    assert_eval_eq("DesignMatrix[{{0,0,0},{1,0,1},{0,1,2}}, {1, x, y}, {x, y}]",
                   "{{1, 0, 0}, {1, 1, 0}, {1, 0, 1}}", 0);
}

/* ---- NDArray / packed-array input (machine fast path) ---- */

void test_fit_ndarray_input(void) {
    /* A visible NDArray[...] as data used to error with Fit::notdata; it now
     * fits exactly like the equivalent nested List. */
    assert_eval_eq("Fit[NDArray[{{0.,1.},{1.,0.},{3.,2.},{5.,4.}}], {1, x}, x]",
                   "0.186441 + 0.694915 x", 0);
}

void test_fit_surfaces_agree(void) {
    /* Plain List, packed List (Transpose of packed columns) and a visible
     * NDArray must all give the same coefficients. */
    const char* expect = "2.0 + 3.0 x + 0.5 x^2";
    assert_eval_eq("Fit[Table[{i*1.0, 2.0+3.0*i+0.5*i^2}, {i,1,40}], {1,x,x^2}, x]",
                   expect, 0);
    assert_eval_eq("Fit[Transpose[{Range[40]*1.0, 2.0+3.0*Range[40]*1.0+0.5*(Range[40]*1.0)^2}], "
                   "{1,x,x^2}, x]", expect, 0);
    assert_eval_eq("Fit[NDArray[Transpose[{Range[40]*1.0, "
                   "2.0+3.0*Range[40]*1.0+0.5*(Range[40]*1.0)^2}]], {1,x,x^2}, x]", expect, 0);
}

void test_fit_design_form_ndarray(void) {
    /* Fit[{m, v}] with an NDArray design matrix and response. */
    assert_eval_eq("Fit[{NDArray[{{1.,1.},{1.,2.},{1.,3.}}], NDArray[{1.,2.,3.}]}]",
                   "{0.0, 1.0}", 0);
}

/* ---- High-degree conditioning (column scaling keeps the fit accurate) ---- */

void test_fit_high_degree_accuracy(void) {
    /* Degree-20 monomial fit to a quadratic over x in (0, 10): column scaling
     * keeps the fitted value at x=5 equal to the true 1 - 5 + 25 = 21. */
    assert_eval_startswith(
        "Round[Fit[Table[{i/500., 1.0 - (i/500.) + (i/500.)^2}, {i,1,4000}], "
        "Table[x^k, {k,0,20}], x] /. x -> 5.0, 0.0001]",
        "21.");
}

/* ---- Buffer-fed L1 / LASSO agree with the boxed path ---- */

void test_fit_l1_packed(void) {
    /* Same LAD fit as test_fit_l1_norm but over packed real data. */
    assert_eval_eq("Fit[N[{{0,1},{1,0},{3,2},{5,4}}], {1, x}, x, "
                   "NormFunction -> Function[Norm[#, 1]]]",
                   "-1.0 + 1.0 x", 0);
}

/* ---- Attributes ---- */

void test_fit_protected(void) {
    assert_eval_eq("MemberQ[Attributes[Fit], Protected]", "True", 0);
    assert_eval_eq("MemberQ[Attributes[DesignMatrix], Protected]", "True", 0);
}

/* ---- Error handling: malformed input stays unevaluated ---- */

void test_fit_errors(void) {
    /* Ragged data rows. */
    assert_eval_eq("Fit[{{1,2},{3}}, {1, x}, x]",
                   "Fit[{{1, 2}, {3}}, {1, x}, x]", 0);
    /* Variable count does not match the data coordinates. */
    assert_eval_eq("Fit[{{1,2,3}}, {1, x}, x]",
                   "Fit[{{1, 2, 3}}, {1, x}, x]", 0);
    /* Empty data. */
    assert_eval_eq("Fit[{}, {1, x}, x]", "Fit[{}, {1, x}, x]", 0);
}

void test_fit_exact_irrational_data(void) {
    /* #180: exact non-rational data reduce through N before fitting. */
    assert_eval_eq("N[Fit[{{1, Log[2]}, {2, Log[3]}, {3, Log[7]}}, {1, x}, x]]",
                   "-0.0068731 + 0.626381 x", 0);
    assert_eval_eq("Fit[{{1, Sqrt[2]}, {2, 3}, {3, 4}}, {1, x}, x]",
                   "0.218951 + 1.29289 x", 0);
    assert_eval_eq("Fit[{{Pi, 2}, {2 Pi, 5}, {3 Pi, 6}}, {1, x}, x]",
                   "0.333333 + 0.63662 x", 0);
}

void test_fit_symbolic_data_not_numericized(void) {
    assert_eval_eq("Head[Fit[{{1, 2}, {2, 3}, {3, 5}}, {1, a x}, x]]", "Fit", 0);
}

int main(void) {
    symtab_init();
    core_init();

    TEST(test_fit_exact_irrational_data);
    TEST(test_fit_symbolic_data_not_numericized);
    TEST(test_fit_linear);
    TEST(test_fit_quadratic);
    TEST(test_fit_vars_as_list);
    TEST(test_fit_list_of_values);
    TEST(test_fit_quartic_list);
    TEST(test_fit_plane);
    TEST(test_fit_multivariate_quadratic);
    TEST(test_fit_transcendental_basis);
    TEST(test_fit_exact_infinity);
    TEST(test_fit_24_digits);
    TEST(test_fit_auto_keeps_input_precision);
    TEST(test_fit_design_form_exact);
    TEST(test_fit_design_form_hilbert);
    TEST(test_fit_tikhonov);
    TEST(test_fit_ridge_aliases);
    TEST(test_fit_lasso_sparsity);
    TEST(test_fit_lasso_monotone);
    TEST(test_fit_l1_norm);
    TEST(test_fit_deadzone_regularized);
    TEST(test_fit_adv2);
    TEST(test_fit_ndarray_input);
    TEST(test_fit_surfaces_agree);
    TEST(test_fit_design_form_ndarray);
    TEST(test_fit_high_degree_accuracy);
    TEST(test_fit_l1_packed);
    TEST(test_designmatrix_univariate);
    TEST(test_designmatrix_bivariate);
    TEST(test_fit_protected);
    TEST(test_fit_errors);

    printf("All fit tests passed!\n");
    return 0;
}
