/* test_ml_dist_extra.c -- PDF / CDF / Quantile / InverseCDF of BinomialDistribution,
 * PoissonDistribution and ChiSquareDistribution (src/ml/dist_extra.c). Issue #185.
 *
 * Numeric expectations are reference values; the exact ones are cross-checked
 * against independent exact-rational arithmetic written out longhand. */
#include <stdio.h>
#include "test_utils.h"

extern void symtab_init(void);
extern void core_init(void);

static void test_binomial_pdf_cdf(void) {
    assert_eval_eq("Abs[PDF[BinomialDistribution[12, 0.4], 5] - 0.22703033548799947] < 10^-15", "True", 0);
    assert_eval_eq("Abs[CDF[BinomialDistribution[12, 0.4], 5] - 0.6652085575680002] < 10^-14", "True", 0);
    assert_eval_eq("CDF[BinomialDistribution[12, 2/5], 5]", "162404433/244140625", 0);
    assert_eval_eq("PDF[BinomialDistribution[12, 2/5], 5]", "55427328/244140625", 0);
    /* step function and support */
    assert_eval_eq("CDF[BinomialDistribution[12, 2/5], 5.7] == CDF[BinomialDistribution[12, 2/5], 5]", "True", 0);
    assert_eval_eq("{CDF[BinomialDistribution[5, 1/2], -1], CDF[BinomialDistribution[5, 1/2], 5], "
                   "CDF[BinomialDistribution[5, 1/2], 100]}", "{0, 1, 1}", 0);
    assert_eval_eq("{PDF[BinomialDistribution[5, 1/2], 2.5], PDF[BinomialDistribution[5, 1/2], -1], "
                   "PDF[BinomialDistribution[5, 1/2], 6]}", "{0, 0, 0}", 0);
    /* exact PDF sums to one; CDF is the cumulative PDF */
    assert_eval_eq("Total[Table[PDF[BinomialDistribution[9, 1/3], k], {k, 0, 9}]]", "1", 0);
    assert_eval_eq("Table[CDF[BinomialDistribution[9, 1/3], k], {k, 0, 9}] === "
                   "Accumulate[Table[PDF[BinomialDistribution[9, 1/3], k], {k, 0, 9}]]", "True", 0);
    assert_eval_eq("{PDF[BinomialDistribution[4, 0], 0], PDF[BinomialDistribution[4, 1], 4], "
                   "PDF[BinomialDistribution[4, 1], 3]}", "{1, 1, 0}", 0);
    /* large k uses BetaRegularized; agree with the direct sum */
    assert_eval_eq("CDF[BinomialDistribution[600, 1/3], 250] == "
                   "Sum[Binomial[600, j] (1/3)^j (2/3)^(600 - j), {j, 0, 250}]", "True", 0);
    assert_eval_eq("Length[PDF[BinomialDistribution[5, 1/2], {0, 1, 2}]]", "3", 0);
}

static void test_binomial_quantile(void) {
    assert_eval_eq("Quantile[BinomialDistribution[12, 0.4], 0.3]", "4", 0);
    assert_eval_eq("Quantile[BinomialDistribution[12, 2/5], 3/10]", "4", 0);
    assert_eval_eq("InverseCDF[BinomialDistribution[12, 2/5], {0, 1}]", "{0, 12}", 0);
    /* smallest k with CDF >= q, round trip */
    assert_eval_eq("Module[{d = BinomialDistribution[20, 3/7], ok = True, k}, "
                   "Do[k = Quantile[d, q]; ok = ok && CDF[d, k] >= q && (k == 0 || CDF[d, k - 1] < q), "
                   "{q, 1/50, 49/50, 1/50}]; ok]", "True", 0);
    assert_eval_eq("Module[{d = BinomialDistribution[20, 0.43], ok = True, k}, "
                   "Do[k = Quantile[d, q]; ok = ok && CDF[d, k] >= q - 10^-12 && (k == 0 || CDF[d, k - 1] < q), "
                   "{q, 0.02, 0.98, 0.02}]; ok]", "True", 0);
}

static void test_poisson(void) {
    assert_eval_eq("Abs[CDF[PoissonDistribution[1.5], 2] - 0.8088468305380582] < 10^-14", "True", 0);
    assert_eval_eq("CDF[PoissonDistribution[3/2], 2]", "29/(8 E^(3/2))", 0);
    assert_eval_eq("PDF[PoissonDistribution[3], 2]", "9/(2 E^3)", 0);
    assert_eval_eq("{PDF[PoissonDistribution[3], -1], PDF[PoissonDistribution[3], 1.5]}", "{0, 0}", 0);
    assert_eval_eq("CDF[PoissonDistribution[3], -0.5]", "0", 0);
    assert_eval_eq("Abs[CDF[PoissonDistribution[2.5], 400] - 1.] < 10^-15", "True", 0);
    assert_eval_eq("CDF[PoissonDistribution[30], 250] == GammaRegularized[251, 30]", "True", 0);
    assert_eval_eq("{Quantile[PoissonDistribution[2.5], 0.5], Quantile[PoissonDistribution[5/2], 1/2], "
                   "Quantile[PoissonDistribution[5/2], 0], Quantile[PoissonDistribution[5/2], 1]}",
                   "{2, 2, 0, Infinity}", 0);
    assert_eval_eq("Module[{d = PoissonDistribution[7.3], ok = True, k}, "
                   "Do[k = Quantile[d, q]; ok = ok && CDF[d, k] >= q - 10^-12 && (k == 0 || CDF[d, k - 1] < q), "
                   "{q, 0.03, 0.97, 0.03}]; ok]", "True", 0);
}

static void test_chisquare(void) {
    assert_eval_eq("Abs[CDF[ChiSquareDistribution[9], 6.39] - 0.2996605816789819] < 10^-13", "True", 0);
    assert_eval_eq("Abs[Quantile[ChiSquareDistribution[9], 0.3] - 6.393305964475314] < 10^-11", "True", 0);
    assert_eval_eq("Abs[InverseCDF[ChiSquareDistribution[9], 0.3] - 6.393305964475314] < 10^-11", "True", 0);
    assert_eval_eq("{PDF[ChiSquareDistribution[3], -1], CDF[ChiSquareDistribution[3], 0], "
                   "CDF[ChiSquareDistribution[3], -2.]}", "{0, 0, 0}", 0);
    assert_eval_eq("PDF[ChiSquareDistribution[2], 4]", "1/(2 E^2)", 0);
    assert_eval_eq("CDF[ChiSquareDistribution[2], 4]", "1 - 1/E^2", 0);
    /* the reference's form, 2 InverseGammaRegularized[nu/2, 0, q], kept for exact q
     * (issue #222); its value is 2 Log[2] */
    assert_eval_eq("Quantile[ChiSquareDistribution[2], 1/2]", "2 InverseGammaRegularized[1, 0, 1/2]", 0);
    assert_eval_eq("Abs[N[Quantile[ChiSquareDistribution[2], 1/2], 30] - 2 Log[2]] < 10^-28", "True", 0);
    /* PDF is the derivative of CDF; CDF(Quantile(q)) = q */
    assert_eval_eq("Abs[PDF[ChiSquareDistribution[5], 3.3] - (CDF[ChiSquareDistribution[5], 3.3 + 10^-5] - "
                   "CDF[ChiSquareDistribution[5], 3.3 - 10^-5])/(2 10^-5)] < 10^-8", "True", 0);
    assert_eval_eq("And @@ Flatten[Table[Abs[CDF[ChiSquareDistribution[v], Quantile[ChiSquareDistribution[v], q]] - q] < 10^-12, "
                   "{v, {1, 2.5, 7, 30, 120}}, {q, {0.001, 0.2, 0.5, 0.9, 0.999}}]]", "True", 0);
    assert_eval_eq("{Quantile[ChiSquareDistribution[4], 0], Quantile[ChiSquareDistribution[4], 1]}",
                   "{0, Infinity}", 0);
    assert_eval_eq("Quantile[ChiSquareDistribution[9], 3/10]", "2 InverseGammaRegularized[9/2, 0, 3/10]", 0);
}

static void test_symbolic_and_invalid(void) {
    assert_eval_eq("Head[CDF[PoissonDistribution[2], x]]", "Piecewise", 0);
    assert_eval_eq("Head[PDF[BinomialDistribution[3, p], x]]", "Piecewise", 0);
    assert_eval_eq("PDF[ChiSquareDistribution[4], x]", "Piecewise[{{x/(4 E^(1/2 x)), x > 0}}, 0]", 0);
    assert_eval_eq("{Mean[BinomialDistribution[10, 1/4]], Variance[BinomialDistribution[10, 1/4]], "
                   "Mean[PoissonDistribution[3]], Variance[PoissonDistribution[3]], "
                   "Mean[ChiSquareDistribution[5]], Variance[ChiSquareDistribution[5]]}",
                   "{5/2, 15/8, 3, 3, 5, 10}", 0);
    assert_eval_eq("Head /@ Quiet[{CDF[BinomialDistribution[2.5, 0.4], 1], CDF[BinomialDistribution[-3, 0.4], 1], "
                   "CDF[BinomialDistribution[5, 1.4], 1], CDF[PoissonDistribution[-1], 1], "
                   "CDF[ChiSquareDistribution[0], 1]}]", "{CDF, CDF, CDF, CDF, CDF}", 0);
}


/* Tails, ties, huge parameters, approximate-input contagion (oracles: scipy.stats / mpmath). */
static void test_tails_and_ties(void) {
    /* upper-tail quantiles use the survival function */
    assert_eval_eq("Quantile[BinomialDistribution[100, 0.01], 0.99999999999999]", "15", 0);
    assert_eval_eq("Quantile[PoissonDistribution[3.5], 0.99999999999999]", "26", 0);
    assert_eval_eq("Abs[Quantile[ChiSquareDistribution[3], 0.999999999999]/58.9198006659047 - 1] < 10^-12", "True", 0);
    /* lower tail down to 1e-300; the root is not floored */
    assert_eval_eq("Abs[Quantile[ChiSquareDistribution[3], 1.*^-300]/2.4179879310247908*^-200 - 1] < 10^-11", "True", 0);
    assert_eval_eq("Abs[Quantile[ExponentialDistribution[0.7], 1.*^-20]/1.4285714285714285*^-20 - 1] < 10^-14", "True", 0);
    /* arbitrary precision is kept (mpmath: 1.423652243035279582675045889298137) */
    assert_eval_eq("Abs[Quantile[ChiSquareDistribution[3`30], 3/10`30] - 1.423652243035279582675045889298137`30] < 10^-28", "True", 0);
    assert_eval_eq("Precision[Quantile[ChiSquareDistribution[3`30], 3/10`30]] > 28", "True", 0);
    assert_eval_eq("Abs[Quantile[ExponentialDistribution[7`30/10], 1/10^20`30]/1.428571428571428571435714285714286`30*10^20 - 1] < 10^-27", "True", 0);
    /* exact CDF ties: smallest x with CDF >= p */
    assert_eval_eq("{Quantile[BinomialDistribution[5, 0.5], 0.5], Quantile[BinomialDistribution[4, 0.5], 0.6875], "
                   "Quantile[BinomialDistribution[5, 1/2], 1/2]}", "{2, 2, 2}", 0);
}

static void test_dist_moments_approximate_params(void) {
    assert_eval_eq("StandardDeviation[NormalDistribution[1, 2.]]", "2.0", 0);
    assert_eval_eq("Abs[StandardDeviation[BinomialDistribution[10, 0.3]] - 1.449137674618944] < 10^-14", "True", 0);
    assert_eval_eq("{Mean[BinomialDistribution[10, 0.3]], Variance[NormalDistribution[1, 2.]]}", "{3.0, 4.0}", 0);
    assert_eval_eq("StandardDeviation[NormalDistribution[1, 2]]", "2", 0);
}

static void test_incomplete_gamma_difference(void) {
    assert_eval_eq("Abs[GammaRegularized[50, 0, 5.]/2.18106*^-32 - 1] < 10^-5", "True", 0);
    assert_eval_eq("Abs[Gamma[50, 0, 5.]/1.3267*^31 - 1] < 10^-4", "True", 0);
    assert_eval_eq("CDF[ChiSquareDistribution[100], 10.] > 0", "True", 0);
    assert_eval_eq("Abs[GammaRegularized[200., 150., 250.]/(1 - 0.) - 1] < 1", "True", 0);
    assert_eval_eq("Abs[Gamma[10.5, 1, 2]/(Gamma[10.5, 1.] - Gamma[10.5, 2.]) - 1] < 10^-10", "True", 0);
}

static void test_pdf_huge_and_edges(void) {
    assert_eval_eq("Abs[PDF[PoissonDistribution[10^8.], 10^8]/3.989422800689808*^-5 - 1] < 10^-12", "True", 0);
    assert_eval_eq("Abs[PDF[BinomialDistribution[10^9, 0.5], 5*10^8]/2.523132521389378*^-5 - 1] < 10^-9", "True", 0);
    assert_eval_eq("PDF[PoissonDistribution[0.], 0]", "1", 0);
    assert_eval_eq("{CDF[PoissonDistribution[3], Infinity], CDF[PoissonDistribution[3], -Infinity], "
                   "PDF[BinomialDistribution[5, 0.3], Infinity], CDF[ChiSquareDistribution[3], Infinity], "
                   "CDF[NormalDistribution[0, 1], -Infinity], CDF[ExponentialDistribution[2], Infinity]}",
                   "{1, 0, 0, 1, 0, 1}", 0);
    /* exact parameters, approximate point: a machine real */
    assert_eval_eq("Head[PDF[BinomialDistribution[10, 1/3], 2.]]", "Real", 0);
    assert_eval_eq("Head[CDF[PoissonDistribution[3], 2.]]", "Real", 0);
}

int main(void) {
    symtab_init();
    core_init();
    TEST(test_binomial_pdf_cdf);
    TEST(test_binomial_quantile);
    TEST(test_poisson);
    TEST(test_chisquare);
    TEST(test_symbolic_and_invalid);
    TEST(test_tails_and_ties);
    TEST(test_dist_moments_approximate_params);
    TEST(test_incomplete_gamma_difference);
    TEST(test_pdf_huge_and_edges);
    printf("All ml_dist_extra tests passed!\n");
    return 0;
}
