/* Signal processing Phase 3: spectral estimation -- PeriodogramArray,
 * SpectrogramArray, CepstrumArray (the Wolfram Language's own values) and
 * WelchSpectrum (scipy.signal.welch / periodogram, every option). */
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

static void test_wl_spectra(void) {
    double p1[] = { 31.999999999999993, 7.681980515339465, 3.999999999999999, 1.318019484660536,
                    1.9999999999999996, 1.318019484660536, 3.999999999999999, 7.681980515339465 };
    sig_chk_vec("PeriodogramArray[" X8 "]", p1, 8, 1e-15);
    double p2[] = { 18.25, 4.25, 3.25, 4.25 };
    sig_chk_vec("PeriodogramArray[" X8 ", 4]", p2, 4, 1e-15);
    double p3[] = { 22.25, 5.25, 2.25, 5.25 };
    sig_chk_vec("PeriodogramArray[" X8 ", 4, 2]", p3, 4, 1e-15);
    double p4[] = { 17.83333333333333, 9.166666666666664, 0.49999999999999917, 9.166666666666664 };
    sig_chk_vec("PeriodogramArray[" X8 ", 4, 2, HannWindow]", p4, 4, 1e-14);
    double p5[] = { 18.44444444444445, 3.4444444444444455, 3.4444444444444455 };
    sig_chk_vec("PeriodogramArray[" X8 ", 3, 2]", p5, 3, 1e-14);
    double p6[] = { 30.25, 1.25, 6.25, 1.25 };
    sig_chk_vec("PeriodogramArray[{1, 3, 2, 5}]", p6, 4, 1e-15);
    double p7[] = { 256., 61.45584412271572, 32., 10.54415587728429, 16., 10.54415587728429, 32.,
                    61.45584412271572 };
    sig_chk_vec("PeriodogramArray[" X8 ", FourierParameters -> {1, -1}]", p7, 8, 1e-15);
    double p8[] = { 19.3, 5.7, 3.3000000000000003, 5.7 };
    sig_chk_vec("PeriodogramArray[" X8 ", 4, 2, {1., 0.5, 0.5, 1.}]", p8, 4, 1e-15);
    double p9[] = { 25., 2., 1., 2. };
    sig_chk_vec("PeriodogramArray[N[Range[6]], 4, 3]", p9, 4, 1e-15);
    /* SpectrogramArray: WL's rows; the defaults n = 2^Round[Log2[L]/2 + 1], d = Round[n/3] */
    sig_assert_true("SpectrogramArray[" X8 ", 4] == {{11, -1 + 2 I, -5, -1 - 2 I}, {14, -2 + 2 I, 2, -2 - 2 I}, "
                    "{11, -2 - 5 I, 1, -2 + 5 I}, {8, 5 - 5 I, 2, 5 + 5 I}, {5, 5 + 2 I, 1, 5 - 2 I}, "
                    "{3, -2 + 3 I, 1, -2 - 3 I}, {5, -3, -3, -3}, {8, 0, 0, 0}}");
    sig_assert_true("SpectrogramArray[" X8 ", 4, 2] == {{11, -1 + 2 I, -5, -1 - 2 I}, "
                    "{11, -2 - 5 I, 1, -2 + 5 I}, {5, 5 + 2 I, 1, 5 - 2 I}, {5, -3, -3, -3}}");
    sig_assert_true("Max[Abs[SpectrogramArray[" X8 ", 4, 2, HannWindow] - {{3.75, -1.5 - 2.25 I, -0.75, -1.5 + 2.25 I}, "
                    "{6.75, -3. - 3.75 I, -0.75, -3. + 3.75 I}, {-0.75, 0.75, -0.75, 0.75}, "
                    "{3., -1.5 - 1.5 I, 0., -1.5 + 1.5 I}}]] < 1*^-14");
    sig_assert_true("Dimensions /@ {SpectrogramArray[N[Range[5]]], SpectrogramArray[N[Range[16]]], "
                    "SpectrogramArray[N[Range[31]]], SpectrogramArray[N[Range[64]]], SpectrogramArray[N[Range[100]]], "
                    "SpectrogramArray[N[Range[1000]]], SpectrogramArray[N[Range[4096]]], SpectrogramArray[N[Range[20]], 8, 3]} === "
                    "{{5, 4}, {6, 8}, {11, 8}, {13, 16}, {20, 16}, {48, 64}, {96, 128}, {7, 8}}");
    /* CepstrumArray: the power cepstrum (WL's values) */
    double c1[] = { 12.42299845424221, 0.43320908749501025, 0.03002831336988756, 0.0012222694380145359,
                    0.08276097481015166, 0.0012222694380145359, 0.03002831336988756, 0.43320908749501025 };
    sig_chk_vec("CepstrumArray[" X8 "]", c1, 8, 1e-13);
    test_mute_messages();
    sig_assert_true("Check[PeriodogramArray[" X8 ", 9]; False, True]");
    sig_assert_true("Check[PeriodogramArray[" X8 ", 4, 2, {1., 2.}]; False, True]");
    sig_assert_true("Check[CepstrumArray[{1., -1.}]; False, True]");
    const char* a1[] = { X8 };
    sig_chk_surfaces("PeriodogramArray[#1, 4, 2] &", a1, 1, "{x, _Real, 1}", "PeriodogramArray[x, 4, 2]");
    sig_chk_surfaces("SpectrogramArray[#1, 4, 2] &", a1, 1, "{x, _Real, 1}", "SpectrogramArray[x, 4, 2]");
    sig_chk_surfaces("CepstrumArray", a1, 1, "{x, _Real, 1}", "CepstrumArray[x]");
}

static void test_welch(void) {
    sig_chk_vec(fmt("Flatten[WelchSpectrum[%s]]", X600_SRC), WE_DEF, WE_DEF_N, 1e-12);
    sig_chk_vec(fmt("Flatten[WelchSpectrum[%s, SamplingFrequency -> 100., SegmentLength -> 128]]", X600_SRC),
                WE_FS, WE_FS_N, 1e-12);
    sig_chk_vec(fmt("Flatten[WelchSpectrum[%s, Window -> \"Hamming\", SegmentLength -> 100, Overlap -> 25]]",
                    X600_SRC), WE_HAM, WE_HAM_N, 1e-12);
    sig_chk_vec(fmt("Flatten[WelchSpectrum[%s, SegmentLength -> 64, FFTLength -> 100]]", X600_SRC),
                WE_NFFT, WE_NFFT_N, 1e-12);
    sig_chk_vec(fmt("Flatten[WelchSpectrum[%s, SegmentLength -> 128, Detrend -> \"Linear\"]]", X600_SRC),
                WE_LIN, WE_LIN_N, 1e-11);
    sig_chk_vec(fmt("Flatten[WelchSpectrum[%s, SegmentLength -> 128, Detrend -> None]]", X600_SRC),
                WE_NODT, WE_NODT_N, 1e-12);
    sig_chk_vec(fmt("Flatten[WelchSpectrum[%s, SegmentLength -> 128, Scaling -> \"Spectrum\"]]", X600_SRC),
                WE_SPEC, WE_SPEC_N, 1e-12);
    sig_chk_vec(fmt("Flatten[WelchSpectrum[%s, SegmentLength -> 64, Average -> \"Median\"]]", X600_SRC),
                WE_MED, WE_MED_N, 1e-12);
    sig_chk_vec(fmt("Flatten[WelchSpectrum[%s, SegmentLength -> 64, OneSided -> False]]", X600_SRC),
                WE_TWO, WE_TWO_N, 1e-12);
    sig_chk_vec(fmt("Flatten[WelchSpectrum[%s + I %s, SegmentLength -> 64]]", X600_SRC, XI600_SRC),
                WE_CPLX, WE_CPLX_N, 1e-12);
    sig_chk_vec(fmt("Flatten[WelchSpectrum[Take[%s, 101], SegmentLength -> All, Window -> \"Boxcar\", "
                    "SamplingFrequency -> 2.]]", X600_SRC), PG_DEF, PG_DEF_N, 1e-12);
    sig_chk_vec(fmt("Flatten[WelchSpectrum[Take[%s, 100], SegmentLength -> All, Window -> \"Hann\"]]", X600_SRC),
                PG_HANN, PG_HANN_N, 1e-12);
    test_mute_messages();
    sig_assert_true(fmt("Check[WelchSpectrum[%s, Scaling -> \"Loud\"]; False, True]", X600_SRC));
    const char* a1[] = { X600_SRC };
    sig_chk_surfaces("WelchSpectrum", a1, 1, "{x, _Real, 1}", "WelchSpectrum[x]");
}

/* ShortTimeFourier / InverseShortTimeFourier against WL's own answers. */
static void test_stft(void) {
    const char* x10 = "N[{1, 3, 2, 5, 4, 0, -1, 2, 3, 1}]";
    sig_assert_true(fmt("Head[ShortTimeFourier[%s, 4, 2]] === ShortTimeFourierData", x10));
    sig_assert_true(fmt("ShortTimeFourier[%s, 4, 2][\"Data\"] == {{11, -1 + 2 I, -5, -1 - 2 I}, "
                        "{11, -2 - 5 I, 1, -2 + 5 I}, {5, 5 + 2 I, 1, 5 - 2 I}, {5, -4 - I, -1, -4 + I}, {6, 2, 2, 2}}", x10));
    sig_assert_true(fmt("ShortTimeFourier[%s, 4, 2][\"Data\"] === SpectrogramArray[%s, 4, 2]", x10, x10));
    sig_assert_true(fmt("ShortTimeFourier[%s, 4, 2][\"PartitionOffset\"] === 2", x10));
    sig_assert_true(fmt("ShortTimeFourier[%s, 4, 2][\"Properties\"] === {\"Data\", \"PartitionSize\", "
                        "\"PartitionOffset\", \"SmoothingWindow\", \"PartitionPadding\", \"FourierParameters\", "
                        "\"SampleRate\", \"DataType\"}", x10));
    sig_assert_true(fmt("Max[Abs[InverseShortTimeFourier[ShortTimeFourier[%s, 4, 2]] - "
                        "{1., 3., 4., 10., 8., 0., -2., 4., 6., 2., 1., 1.}]] < 1*^-14", x10));
    sig_assert_true(fmt("Max[Abs[InverseShortTimeFourier[ShortTimeFourier[%s, 4, 2, HannWindow]] - "
                        "{0., 2.25, 1.5, 3.75, 3., 0., -0.75, 1.5, 2.25, 0.75, 0.75, 0.}]] < 1*^-14", x10));
}

static void test_leaks(void) {
    const char* cases[] = {
        "PeriodogramArray[N[Range[40]], 8, 3, HannWindow]", "SpectrogramArray[N[Range[40]] + I, 8, 3, HannWindow]",
        "CepstrumArray[N[Range[16]]^2]", "WelchSpectrum[N[Range[300]]^2, Average -> \"Median\"]",
        "InverseShortTimeFourier[ShortTimeFourier[N[Range[30]], 8, 3, HannWindow]]",
    };
    for (size_t i = 0; i < sizeof cases / sizeof cases[0]; i++) {
        int64_t d = test_eval_live_delta(cases[i], 10);
        ASSERT_MSG(d == 0, "%s leaked %lld bytes", cases[i], (long long)d);
    }
}

int main(void) {
    symtab_init();
    core_init();
    TEST(test_wl_spectra);
    TEST(test_welch);
    TEST(test_stft);
    TEST(test_leaks);
    printf("All signal psd tests passed.\n");
    return 0;
}
