/* Signal processing Phase 9: B-spline filters -- SplineFilterCoefficients
 * (cspline1d, qspline1d, cspline2d, qspline2d), SplineFilterEvaluate
 * (cspline1d_eval, qspline1d_eval), SplineSmoothingFilter (spline_filter),
 * SymmetricRecurrenceFilter (symiirorder1/2) and GaussianSpline
 * (gauss_spline), against scipy. */
#include "test_signal_util.h"
#include "signal_oracle_phase9.h"
#include <stdarg.h>

static char g_buf[262144];
static const char* fmt(const char* f, ...) {
    va_list ap;
    va_start(ap, f);
    vsnprintf(g_buf, sizeof g_buf, f, ap);
    va_end(ap);
    return g_buf;
}

static void test_1d(void) {
    sig_chk_vec(fmt("SplineFilterCoefficients[%s, \"Cubic\"]", X60_SRC), CS1, CS1_N, 1e-13);
    sig_chk_vec(fmt("SplineFilterCoefficients[%s, {\"Cubic\", 0.5}]", X60_SRC), CS1S, CS1S_N, 1e-12);
    sig_chk_vec(fmt("SplineFilterCoefficients[%s, \"Quadratic\"]", X60_SRC), QS1, QS1_N, 1e-13);
    sig_chk_vec(fmt("SplineFilterEvaluate[SplineFilterCoefficients[%s, \"Cubic\"], %s, \"Cubic\"]", X60_SRC, XN_SRC),
                CS1E, CS1E_N, 1e-13);
    sig_chk_vec(fmt("SplineFilterEvaluate[SplineFilterCoefficients[%s, \"Quadratic\"], %s, \"Quadratic\"]", X60_SRC, XN_SRC),
                QS1E, QS1E_N, 1e-13);
    sig_chk_vec(fmt("SplineFilterEvaluate[SplineFilterCoefficients[%s, \"Cubic\"], %s, {\"Cubic\", 0.5, 1.}]",
                    X60_SRC, XN_SRC), CS1ED, CS1ED_N, 1e-13);
    /* the cubic spline interpolates its data */
    sig_assert_true(fmt("Max[Abs[SplineFilterEvaluate[SplineFilterCoefficients[%s, \"Cubic\"], N[Range[0, 59]], "
                        "\"Cubic\"] - %s]] < 1*^-12", X60_SRC, X60_SRC));
}

/* a smoothing lambda at or below 1/144 gives the interpolating coefficients
 * on a vector, as on a matrix (it produced NaNs) */
static void test_small_lambda(void) {
    sig_assert_true("SplineFilterCoefficients[{0., 1., 4., 9., 16., 25., 36., 49.}, {\"Cubic\", 0.005}] === "
                    "SplineFilterCoefficients[{0., 1., 4., 9., 16., 25., 36., 49.}, \"Cubic\"]");
}

static void test_2d(void) {
    sig_chk_vec(fmt("Flatten[SplineFilterCoefficients[Partition[%s, 24], \"Cubic\"]]", IMG_SRC), CS2, CS2_N, 1e-12);
    sig_chk_vec(fmt("Flatten[SplineFilterCoefficients[Partition[%s, 24], {\"Cubic\", 2.}]]", IMG_SRC), CS2L, CS2L_N, 1e-11);
    sig_chk_vec(fmt("Flatten[SplineFilterCoefficients[Partition[%s, 24], \"Quadratic\"]]", IMG_SRC), QS2, QS2_N, 1e-12);
    /* scipy's spline_filter rounds its [1, 4, 1]/6 to single precision
     * (1.4e-7 here); Mathilda's are exact */
    sig_chk_vec(fmt("Flatten[SplineSmoothingFilter[Partition[%s, 24], 3.]]", IMG_SRC), SPF, SPF_N, 5e-7);
}

static void test_symiir(void) {
    sig_chk_vec(fmt("SymmetricRecurrenceFilter[%s, {\"FirstOrder\", 0.6, 0.4}]", X200_SRC), SYM1, SYM1_N, 1e-12);
    sig_chk_vec(fmt("SymmetricRecurrenceFilter[%s, {\"SecondOrder\", 0.7, 0.9}]", X200_SRC), SYM2, SYM2_N, 1e-11);
    sig_assert_true("Quiet[Head[SymmetricRecurrenceFilter[N[Range[10]], {\"SecondOrder\", 0.9, 0.5}]]] === "
                    "SymmetricRecurrenceFilter");
}

static void test_gauss(void) {
    sig_chk_vec("GaussianSpline[N[Range[-3, 3, 1/2]], 3]", GS, GS_N, 1e-15);
    sig_assert_true("GaussianSpline[0, 3] === Sqrt[3/(2 Pi)]");
    sig_assert_true("GaussianSpline[1., 3] === GaussianSpline[1, 3.]");
    const char* xs[] = { "{-2., -1.5, -0.25, 0., 0.5, 1., 2.5}" };
    sig_chk_surfaces("GaussianSpline[#, 3.] &", xs, 1, "{v, _Real, 1}", "GaussianSpline[v, 3.]");
    sig_assert_true("Lookup[CompileDiagnostics[{{x, _Real}}, GaussianSpline[x, 3.]], \"Compiled\"] === True");
}

static void test_surfaces(void) {
    const char* x[] = { "{1., 2., 0., -1., 3., 0.5, 4., -2., 1., 1., 0., 2., -3., 0.5, 2., 1., 0., 1., 2., 0.}" };
    sig_chk_surfaces("SplineFilterCoefficients[#, \"Cubic\"] &", x, 1, "{v, _Real, 1}",
                     "SplineFilterCoefficients[v, \"Cubic\"]");
    sig_chk_surfaces("SymmetricRecurrenceFilter[#, {\"FirstOrder\", 0.6, 0.2}] &", x, 1, "{v, _Real, 1}",
                     "SymmetricRecurrenceFilter[v, {\"FirstOrder\", 0.6, 0.2}]");
}

static void test_leaks(void) {
    const char* cases[] = {
        "SplineFilterCoefficients[N[Range[30]]^2, {\"Cubic\", 1.}]",
        "SplineFilterEvaluate[N[Range[10]], {-1., 3.3, 12.}, \"Quadratic\"]",
        "SplineSmoothingFilter[N[Partition[Range[1600], 40]]]",
        "SymmetricRecurrenceFilter[N[Range[100]], {\"SecondOrder\", 0.5, 1.}]",
        "GaussianSpline[{1, 2.5}, 2]", "Quiet[SplineFilterCoefficients[{1., 2.}, \"Septic\"]]",
    };
    for (size_t i = 0; i < sizeof cases / sizeof cases[0]; i++) {
        int64_t d = test_eval_live_delta(cases[i], 10);
        ASSERT_MSG(d == 0, "%s leaked %lld bytes", cases[i], (long long)d);
    }
}

int main(void) {
    symtab_init();
    core_init();
    TEST(test_1d);
    TEST(test_small_lambda);
    TEST(test_2d);
    TEST(test_symiir);
    TEST(test_gauss);
    TEST(test_surfaces);
    TEST(test_leaks);
    printf("All signal spline tests passed.\n");
    return 0;
}
