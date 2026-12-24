/* Signal processing Phase 3b: peak finding. FindPeaks / PeakDetect against
 * the Wolfram Language's own answers (the scale-space semantics: survival
 * thresholds, the default scale, sharpness and value thresholds, plateaus,
 * reflected ends); SignalPeaks / PeakProminences / PeakWidths against
 * scipy.signal.find_peaks / peak_prominences / peak_widths. */
#include "test_signal_util.h"
#include "signal_oracle_phase3.h"
#include <stdarg.h>

static char g_buf[65536];
static const char* fmt(const char* f, ...) {
    va_list ap;
    va_start(ap, f);
    vsnprintf(g_buf, sizeof g_buf, f, ap);
    va_end(ap);
    return g_buf;
}

#define X8 "{1., 3., 2., 5., 4., 0., -1., 2.}"
#define Y8 "{1., 3., 3., 2., 4., 0., -1., 2.}"
#define D14 "{0., 1., 2., 3., 10., 0., 0., 0., 2.5, 0., 0., 4., 4.1, 0.}"
#define E14 "{0., 0., 5., 0., 0., 0., 1., 1.2, 1., 0., 0., 0., 3., 0.}"

static void test_findpeaks_wl(void) {
    sig_assert_true("FindPeaks[" X8 "] === {{4, 5.}, {8, 2.}}");
    sig_assert_true("FindPeaks[{1, 3, 2, 5, 4, 0, -1, 2}] === {{4, 5}, {8, 2}}");
    sig_assert_true("FindPeaks[" X8 ", 0, 1.5] === {{2, 3.}, {4, 5.}, {8, 2.}}");
    sig_assert_true("FindPeaks[" X8 ", 0, 0, 2.5] === {{2, 3.}, {4, 5.}}");
    sig_assert_true("FindPeaks[{1., 3., 3., 5., 4., 0., -1., 2.}] === {{4, 5.}, {8, 2.}}");
    sig_assert_true("FindPeaks[" Y8 "] === {{5/2, 3.}, {5, 4.}, {8, 2.}}");
    sig_assert_true("FindPeaks[" Y8 ", 1] === {{5/2, 3.}, {8, 2.}}");
    /* survival thresholds (WL: x drops its peak at 2 between 0.65 and 0.7; y
     * keeps 3 peaks through 0.9, 2 through 1.3, then 1) */
    sig_assert_true("Table[Length[FindPeaks[" X8 ", s]], {s, {0.5, 0.65, 0.7, 1.2}}] === {3, 3, 2, 2}");
    sig_assert_true("Table[Length[FindPeaks[" Y8 ", s]], {s, {0.9, 1., 1.3, 1.4, 2.5}}] === {3, 2, 2, 1, 1}");
    sig_assert_true("Table[FindPeaks[" D14 ", s], {s, {0, 1, 1.5, 3}}] === "
                    "{{{5, 10.}, {9, 2.5}, {13, 4.1}}, {{5, 10.}, {9, 2.5}, {13, 4.1}}, "
                    "{{5, 10.}, {13, 4.1}}, {{5, 10.}, {13, 4.1}}}");
    sig_assert_true("FindPeaks[" D14 "] === {{5, 10.}, {9, 2.5}, {13, 4.1}}");
    /* the default scale lies in (0.6622, 0.6691] (WL) */
    sig_assert_true("Table[MemberQ[FindPeaks[{0., 0., 2., a, 1., 0., 0.}][[All, 1]], 5], "
                    "{a, {0.1, 0.3, 0.5, 0.7, 0.8}}] === {True, True, True, False, False}");
    /* sharpness: minus the second difference (inclusive), exact at sigma = 0 */
    sig_assert_true("Table[FindPeaks[" E14 ", 0, s], {s, {0.39, 0.41, 6., 6.01}}] === "
                    "{{{3, 5.}, {8, 1.2}, {13, 3.}}, {{3, 5.}, {13, 3.}}, {{3, 5.}, {13, 3.}}, {{3, 5.}}}");
    sig_assert_true("Table[FindPeaks[" E14 ", 1, s], {s, {0.3, 0.5, 1., 2.}}] === "
                    "{{{3, 5.}, {8, 1.2}, {13, 3.}}, {{3, 5.}, {13, 3.}}, {{3, 5.}, {13, 3.}}, {{3, 5.}}}");
    /* value threshold: inclusive, on the data's own value */
    sig_assert_true("Table[FindPeaks[" E14 ", 0, 0, t], {t, {1.2, 1.3, 3., 3.1}}] === "
                    "{{{3, 5.}, {8, 1.2}, {13, 3.}}, {{3, 5.}, {13, 3.}}, {{3, 5.}, {13, 3.}}, {{3, 5.}}}");
    sig_assert_true("FindPeaks[" E14 ", 1, 0, 1.2] === {{3, 5.}, {8, 1.2}, {13, 3.}}");
    /* plateaus, ends, constant data */
    sig_assert_true("FindPeaks[N[Range[20]]] === {{20, 20.}}");
    sig_assert_true("FindPeaks[{5., 5., 5.}] === {}");
    sig_assert_true("FindPeaks[{1., 5., 5., 5., 2.}] === {{3, 5.}}");
    sig_assert_true("FindPeaks[{1., 5., 5., 5., 5., 2.}] === {{7/2, 5.}}");
    sig_assert_true("FindPeaks[{1., 5., 5., 1., 5., 5., 2.}, 0] === {{5/2, 5.}, {11/2, 5.}}");
    sig_assert_true("FindPeaks[{1, 3, 2, 3, 1}, 0] === {{2, 3}, {4, 3}}");
    sig_assert_true("FindPeaks[{2., 1., 3.}, 0] === {{1, 2.}, {3, 3.}}");
    sig_assert_true("FindPeaks[{0., 1., 0., 0., 0., 2., 0.}] === {{2, 1.}, {6, 2.}}");
    /* PeakDetect: the indicator of the same peaks */
    sig_assert_true("PeakDetect[" X8 "] === {0, 0, 0, 1, 0, 0, 0, 1}");
    sig_assert_true("PeakDetect[" X8 ", 0, 1.5] === {0, 1, 0, 1, 0, 0, 0, 1}");
    sig_assert_true("Head[FindPeaks[{1., x, 2.}]] === FindPeaks");
}

/* SignalPeaks[px, opts] positions == scipy's (1-based). */
static void sp_check(const char* opts, const double* want, size_t n) {
    size_t need = strlen(PX300_SRC) + strlen(opts) + 128;
    char* q = malloc(need);
    snprintf(q, need, "N[First /@ SignalPeaks[%s%s]]", PX300_SRC, opts);
    sig_chk_vec(q, want, n, 0);
    free(q);
}

static void test_scipy_peaks(void) {
    sp_check("", FP_PLAIN, FP_PLAIN_N);
    sp_check(", Height -> 0.5", FP_H, FP_H_N);
    sp_check(", Height -> {0.2, 1.2}", FP_HR, FP_HR_N);
    sp_check(", Threshold -> 0.05", FP_T, FP_T_N);
    sp_check(", Distance -> 12", FP_D, FP_D_N);
    sp_check(", Prominence -> 0.8", FP_P, FP_P_N);
    sp_check(", Prominence -> {0.3, 1.5}", FP_PR, FP_PR_N);
    sp_check(", Width -> 4", FP_W, FP_W_N);
    sp_check(", Width -> {3, 10}, RelativeHeight -> 0.75", FP_WR, FP_WR_N);
    sp_check(", PlateauSize -> 2", FP_PS, FP_PS_N);
    sp_check(", Prominence -> 0.3, WindowLength -> 21", FP_PW, FP_PW_N);
    /* prominences and widths of every interior peak */
    const char* base = "With[{px = %s, pk = First /@ SignalPeaks[%s]}, %s]";
    sig_chk_vec(fmt(base, PX300_SRC, PX300_SRC, "PeakProminences[px, pk][[1]]"), PP_P, PP_P_N, 1e-15);
    sig_chk_vec(fmt(base, PX300_SRC, PX300_SRC, "N[PeakProminences[px, pk][[2]]]"), PP_L, PP_L_N, 0);
    sig_chk_vec(fmt(base, PX300_SRC, PX300_SRC, "N[PeakProminences[px, pk][[3]]]"), PP_R, PP_R_N, 0);
    sig_chk_vec(fmt(base, PX300_SRC, PX300_SRC, "PeakProminences[px, pk, 15][[1]]"), PP_W, PP_W_N, 1e-15);
    sig_chk_vec(fmt(base, PX300_SRC, PX300_SRC, "PeakWidths[px, pk][[1]]"), PW_W, PW_W_N, 1e-13);
    sig_chk_vec(fmt(base, PX300_SRC, PX300_SRC, "PeakWidths[px, pk][[2]]"), PW_H, PW_H_N, 1e-14);
    sig_chk_vec(fmt(base, PX300_SRC, PX300_SRC, "PeakWidths[px, pk][[3]]"), PW_L, PW_L_N, 1e-13);
    sig_chk_vec(fmt(base, PX300_SRC, PX300_SRC, "PeakWidths[px, pk][[4]]"), PW_R, PW_R_N, 1e-13);
    sig_chk_vec(fmt(base, PX300_SRC, PX300_SRC, "PeakWidths[px, pk, 1][[1]]"), PW_W1, PW_W1_N, 1e-13);
    test_mute_messages();
    sig_assert_true("Check[PeakProminences[{1., 2., 1.}, {7}]; False, True]");
    sig_assert_true("Check[SignalPeaks[{1., 2., 1.}, Height -> \"tall\"]; False, True]");
}

static void test_leaks(void) {
    const char* cases[] = {
        "FindPeaks[N[Sin[Range[200]/3.]], 1.5, 0.01, 0.1]", "PeakDetect[N[Sin[Range[100]/3.]]]",
        "SignalPeaks[N[Sin[Range[200]/3.]], Prominence -> 0.1, Width -> 2, Distance -> 5]",
        "PeakWidths[N[Sin[Range[50]/3.]], {6, 25}]", "PeakProminences[N[Sin[Range[50]/3.]], {6, 25}, 9]",
    };
    for (size_t i = 0; i < sizeof cases / sizeof cases[0]; i++) {
        int64_t d = test_eval_live_delta(cases[i], 10);
        ASSERT_MSG(d == 0, "%s leaked %lld bytes", cases[i], (long long)d);
    }
}

int main(void) {
    symtab_init();
    core_init();
    TEST(test_findpeaks_wl);
    TEST(test_scipy_peaks);
    TEST(test_leaks);
    printf("All signal peak tests passed.\n");
    return 0;
}
