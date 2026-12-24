/* Signal processing Phase 1: spectral utilities and trends -- AnalyticSignal
 * (scipy hilbert), PhaseUnwrap (numpy unwrap), ChirpZTransform (scipy czt),
 * Detrend (scipy detrend / polyfit residual), PolynomialDeconvolve (scipy
 * deconvolve), and the WL CovarianceFunction / CorrelationFunction /
 * AbsoluteCorrelationFunction data forms. Values from tools/signal_oracle.py
 * (signal_oracle_phase1.h) and, for the WL semantics, from the Wolfram
 * Language. */
#include "test_signal_util.h"
#include "signal_oracle_phase1.h"
#include <stdarg.h>

static char g_buf[65536];
static const char* fmt(const char* f, ...) {
    va_list ap;
    va_start(ap, f);
    vsnprintf(g_buf, sizeof g_buf, f, ap);
    va_end(ap);
    return g_buf;
}

static void test_analytic(void) {
    sig_chk_cvec(fmt("AnalyticSignal[%s]", X64_SRC), HIL_64, HIL_64_N, 1e-14);
    sig_chk_cvec(fmt("AnalyticSignal[%s]", X37_SRC), HIL_37, HIL_37_N, 1e-14);
    sig_chk_cvec(fmt("AnalyticSignal[%s, 50]", X37_SRC), HIL_37_50, HIL_37_50_N, 1e-14);
    /* the real part is the signal; the result is complex even when not needed */
    sig_assert_true(fmt("Max[Abs[Re[AnalyticSignal[%s]] - %s]] < 1*^-14", X37_SRC, X37_SRC));
    test_mute_messages();
    sig_assert_true("Check[AnalyticSignal[{1. + I, 2.}]; False, True]");
    const char* a1[] = { X37_SRC };
    sig_chk_surfaces("AnalyticSignal[#1] &", a1, 1, "{x, _Real, 1}", "AnalyticSignal[x]");
}

static void test_unwrap(void) {
    sig_chk_vec(fmt("PhaseUnwrap[%s]", PH40_SRC), UNW, UNW_N, 1e-14);
    sig_chk_vec(fmt("PhaseUnwrap[%s, 4.]", PH40_SRC), UNW_TOL, UNW_TOL_N, 1e-14);
    sig_chk_vec(fmt("PhaseUnwrap[%s, Period -> 5.]", PH40_SRC), UNW_P, UNW_P_N, 1e-14);
    const char* a1[] = { PH40_SRC };
    sig_chk_surfaces("PhaseUnwrap[#1] &", a1, 1, "{x, _Real, 1}", "PhaseUnwrap[x]");
}

static void test_czt(void) {
    sig_chk_cvec(fmt("ChirpZTransform[%s]", X37_SRC), CZT_DFT, CZT_DFT_N, 1e-13);
    sig_chk_cvec(fmt("ChirpZTransform[%s, 20]", X37_SRC), CZT_M, CZT_M_N, 1e-13);
    sig_chk_cvec(fmt("ChirpZTransform[%s, 25, Exp[-0.05 I - 0.002], 0.9 Exp[0.3 I]]", X37_SRC),
                 CZT_WA, CZT_WA_N, 1e-12);
    /* the default is the DFT with the -2 Pi I sign: Fourier with FourierParameters {1, -1} */
    sig_assert_true(fmt("Max[Abs[ChirpZTransform[%s] - Fourier[%s, FourierParameters -> {1, -1}]]] < 1*^-13",
                        X37_SRC, X37_SRC));
    const char* a1[] = { X37_SRC };
    sig_chk_surfaces("ChirpZTransform[#1, 20] &", a1, 1, "{x, _Real, 1}", "ChirpZTransform[x, 20]");
}

static void test_detrend(void) {
    sig_chk_vec(fmt("Detrend[%s]", X37_SRC), DT_LIN, DT_LIN_N, 1e-13);
    sig_chk_vec(fmt("Detrend[%s, 0]", X37_SRC), DT_CON, DT_CON_N, 1e-13);
    sig_chk_vec(fmt("Detrend[%s, 1, {11, 26}]", X37_SRC), DT_BP, DT_BP_N, 1e-13);
    sig_chk_vec(fmt("Detrend[%s, 2]", X37_SRC), DT_Q, DT_Q_N, 1e-12);
    /* a straight line is removed exactly */
    sig_assert_true("Max[Abs[Detrend[N[3 Range[10] + 2]]]] < 1*^-13");
    const char* a1[] = { X37_SRC };
    sig_chk_surfaces("Detrend[#1] &", a1, 1, "{x, _Real, 1}", "Detrend[x]");
}

static void test_deconvolve(void) {
    Expr* r = sig_test_eval("PolynomialDeconvolve[{1., 5., 10., 9., 3., -1.}, {1., 2., 1.5}]");
    ASSERT(r->type == EXPR_FUNCTION && r->data.function.arg_count == 2);
    expr_free(r);
    sig_chk_vec("First[PolynomialDeconvolve[{1., 5., 10., 9., 3., -1.}, {1., 2., 1.5}]]", DC_Q, DC_Q_N, 1e-14);
    sig_chk_vec("Last[PolynomialDeconvolve[{1., 5., 10., 9., 3., -1.}, {1., 2., 1.5}]]", DC_R, DC_R_N, 1e-14);
    /* b == ListConvolve-style product a q + r */
    sig_assert_true("With[{qr = PolynomialDeconvolve[{1., 5., 10., 9., 3., -1.}, {1., 2., 1.5}]}, "
                    "Max[Abs[ListConvolve[{1., 2., 1.5}, First[qr], {1, -1}, 0] + Last[qr] - "
                    "{1., 5., 10., 9., 3., -1.}]] < 1*^-14]");
    sig_assert_true("PolynomialDeconvolve[{1., 2.}, {1., 1., 1.}] === {{}, {1., 2.}}");
}

static void test_corrfn(void) {
    /* the Wolfram Language's own values */
    sig_assert_true("Abs[CorrelationFunction[{1., 3., 2., 5., 4.}, 2] - 0.1] < 1*^-15");
    sig_assert_true("Max[Abs[CorrelationFunction[{1., 3., 2., 5., 4.}, {0, 3}] - {1., 0., 0.1, -0.4}]] < 1*^-15");
    sig_assert_true("Max[Abs[CovarianceFunction[{1., 3., 2., 5., 4.}, {3}] - {2., 0., 0.2, -0.8}]] < 1*^-15");
    sig_assert_true("Max[Abs[AbsoluteCorrelationFunction[{1., 3., 2., 5., 4.}, {3}] - {11., 7.8, 5., 3.4}]] < 1*^-14");
    sig_chk_vec(fmt("CovarianceFunction[%s, {9}]", X37_SRC), ACOV10, ACOV10_N, 1e-14);
    sig_chk_vec(fmt("AbsoluteCorrelationFunction[%s, {9}]", X37_SRC), AABS10, AABS10_N, 1e-14);
    /* many lags: the FFT route */
    sig_chk_vec("CorrelationFunction[Table[Sin[0.37 k] + 0.5 Cos[0.0123 k^2], {k, 0, 2999}], "
                "{0, 199}][[{1, 2, 51, 200}]]", ACOV_LONG, ACOV_LONG_N, 1e-12);
    test_mute_messages();
    sig_assert_true("Check[CorrelationFunction[{2., 2., 2.}, {1}]; False, True]");
    const char* a1[] = { X37_SRC };
    sig_chk_surfaces("CovarianceFunction[#1, {9}] &", a1, 1, "{x, _Real, 1}", "CovarianceFunction[x, {9}]");
}

static void test_savgol(void) {
    /* kernels: scipy savgol_coeffs(..., use='dot'), WL's correlation order */
    sig_chk_vec("SavitzkyGolayMatrix[{2}, 2]", SG_C52, SG_C52_N, 1e-14);
    sig_chk_vec("SavitzkyGolayMatrix[{3}, 3, 1]", SG_C731, SG_C731_N, 1e-13);
    sig_chk_vec("SavitzkyGolayMatrix[{4}, 4, 2]", SG_C942, SG_C942_N, 1e-12);
    /* WL: a single radius is a matrix, the outer product of the 1-D kernels */
    sig_assert_true("Abs[SavitzkyGolayMatrix[2, 2][[3, 3]] - (17/35)^2] < 1*^-15");
    sig_assert_true("Max[Abs[SavitzkyGolayMatrix[2, 2] - Outer[Times, #, #] &[SavitzkyGolayMatrix[{2}, 2]]]] < 1*^-15");
    sig_assert_true("Max[Abs[SavitzkyGolayMatrix[{2, 1}, 1] - 1/15]] < 1*^-15");
    sig_assert_true("SavitzkyGolayMatrix[{2}, 3, 1][[3]] === 0.");
    /* filter: scipy savgol_filter in every mode */
    sig_chk_vec(fmt("SavitzkyGolayFilter[%s, 3, 2]", X37_SRC), SG_F, SG_F_N, 1e-13);
    sig_chk_vec(fmt("SavitzkyGolayFilter[%s, 4, 3, 1, SamplingPeriod -> 0.5]", X37_SRC), SG_FD, SG_FD_N, 1e-12);
    sig_chk_vec(fmt("SavitzkyGolayFilter[%s, 3, 2, Padding -> \"Reflected\"]", X37_SRC), SG_MIR, SG_MIR_N, 1e-13);
    sig_chk_vec(fmt("SavitzkyGolayFilter[%s, 3, 2, Padding -> \"Fixed\"]", X37_SRC), SG_NEA, SG_NEA_N, 1e-13);
    sig_chk_vec(fmt("SavitzkyGolayFilter[%s, 3, 2, Padding -> \"Periodic\"]", X37_SRC), SG_WRP, SG_WRP_N, 1e-13);
    sig_chk_vec(fmt("SavitzkyGolayFilter[%s, 3, 2, Padding -> 0.5]", X37_SRC), SG_CON, SG_CON_N, 1e-13);
    /* a polynomial of the filter's degree passes through unchanged */
    sig_assert_true("Max[Abs[SavitzkyGolayFilter[N[Range[20]^2], 3, 2] - N[Range[20]^2]]] < 1*^-11");
    test_mute_messages();
    sig_assert_true("Check[SavitzkyGolayFilter[{1., 2., 3.}, 1, 3]; False, True]");
    const char* a1[] = { X37_SRC };
    sig_chk_surfaces("SavitzkyGolayFilter[#1, 3, 2] &", a1, 1, "{x, _Real, 1}", "SavitzkyGolayFilter[x, 3, 2]");
}

static void test_leaks(void) {
    const char* cases[] = {
        "AnalyticSignal[N[Range[20]], 25]",
        "PhaseUnwrap[{0., 3., 6., 9.}, Period -> 5.]",
        "ChirpZTransform[N[Range[10]], 7, 0.9 Exp[0.1 I], 1.1]",
        "Detrend[N[Range[30]]^2, 1, {11, 21}]",
        "PolynomialDeconvolve[{1., 5., 10., 9., 3., -1.}, {1., 2., 1.5}]",
        "CorrelationFunction[N[Range[100]]^2, {0, 80}]",
        "SavitzkyGolayMatrix[{2, 3}, 2, {0, 1}]",
        "SavitzkyGolayFilter[N[Range[30]]^2, 3, 2, 1, Padding -> \"Reflected\"]",
    };
    for (size_t i = 0; i < sizeof cases / sizeof cases[0]; i++) {
        int64_t d = test_eval_live_delta(cases[i], 10);
        ASSERT_MSG(d == 0, "%s leaked %lld bytes", cases[i], (long long)d);
    }
}

int main(void) {
    symtab_init();
    core_init();
    TEST(test_analytic);
    TEST(test_unwrap);
    TEST(test_czt);
    TEST(test_detrend);
    TEST(test_deconvolve);
    TEST(test_corrfn);
    TEST(test_savgol);
    TEST(test_leaks);
    printf("All signal spectral tests passed.\n");
    return 0;
}
