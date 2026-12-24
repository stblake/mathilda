/* Signal processing Phase 7: advanced spectral estimation --
 * CrossSpectralDensity / SpectralCoherence (scipy csd, coherence),
 * LombScarglePeriodogram (lombscargle), SlepianSequences and the DPSS window
 * (windows.dpss), MultitaperSpectrum (MATLAB pmtm, transcribed in the oracle)
 * and ComplexCepstrum / InverseComplexCepstrum (MATLAB cceps / icceps). */
#include "test_signal_util.h"
#include "signal_oracle_phase7.h"
#include <stdarg.h>

static char g_buf[262144];
static const char* fmt(const char* f, ...) {
    va_list ap;
    va_start(ap, f);
    vsnprintf(g_buf, sizeof g_buf, f, ap);
    va_end(ap);
    return g_buf;
}

static void test_cross(void) {
    sig_chk_cvec(fmt("Last[CrossSpectralDensity[%s, %s, SegmentLength -> 128]]", X600_SRC, Y600_SRC),
                 CSD, CSD_N, 1e-12);
    sig_chk_cvec(fmt("Last[CrossSpectralDensity[%s, Take[%s, 500], SegmentLength -> 100, Window -> \"Hamming\", "
                     "Scaling -> \"Spectrum\", Average -> \"Median\"]]", X600_SRC, Y600_SRC), CSD_MED, CSD_MED_N, 1e-12);
    sig_chk_vec(fmt("Last[SpectralCoherence[%s, %s, SegmentLength -> 64]]", X600_SRC, Y600_SRC), COH, COH_N, 1e-12);
    /* WelchSpectrum is still the auto-spectrum of the same engine */
    sig_assert_true(fmt("Max[Abs[Last[WelchSpectrum[%s, SegmentLength -> 128]] - "
                        "Re[Last[CrossSpectralDensity[%s, %s, SegmentLength -> 128]]]]] < 1*^-14",
                        X600_SRC, X600_SRC, X600_SRC));
}

static void test_lomb(void) {
    char call[16384];
    snprintf(call, sizeof call, "LombScarglePeriodogram[%s, %s, %s", LS_T_SRC, LS_Y_SRC, LS_W_SRC);
    sig_chk_vec(fmt("%s]", call), LS_P, LS_P_N, 1e-12);
    sig_chk_vec(fmt("%s, Normalization -> \"Normalize\"]", call), LS_N, LS_N_N, 1e-12);
    sig_chk_vec(fmt("%s, Normalization -> \"Normalize\", FloatingMean -> True]", call), LS_FM, LS_FM_N, 1e-12);
    sig_chk_vec(fmt("%s, Weights -> %s]", call, LS_WT_SRC), LS_WT, LS_WT_N, 1e-12);
    sig_chk_cvec(fmt("%s, Normalization -> \"Amplitude\"]", call), LS_A, LS_A_N, 1e-12);
}

static void test_dpss(void) {
    sig_chk_vec("Flatten[SlepianSequences[64, 3.5, 4]]", DPSS4, DPSS4_N, 1e-10);
    sig_chk_vec("Last[SlepianSequences[64, 3.5, 4, \"Ratios\"]]", DPSS_R, DPSS_R_N, 1e-12);
    sig_chk_vec("WindowSequence[{\"DPSS\", 2.5}, 50, \"Symmetric\"]", DPSS_W, DPSS_W_N, 1e-10);
    sig_chk_vec("WindowSequence[{\"DPSS\", 2.5}, 50, \"Periodic\"]", DPSS_WP, DPSS_WP_N, 1e-10);
    /* orthonormal */
    sig_assert_true("With[{s = SlepianSequences[200, 4, 7]}, Max[Abs[s . Transpose[s] - IdentityMatrix[7]]] < 1*^-12]");
}

static void test_multitaper(void) {
    sig_chk_vec(fmt("Last[MultitaperSpectrum[Take[%s, 256], 4]]", X600_SRC), MT_ADAPT, MT_ADAPT_N, 1e-9);
    sig_chk_vec(fmt("Last[MultitaperSpectrum[Take[%s, 256], 3, Method -> \"Eigenvalue\"]]", X600_SRC),
                MT_EIGEN, MT_EIGEN_N, 1e-10);
    sig_chk_vec(fmt("Last[MultitaperSpectrum[Take[%s, 256], 3, Method -> \"Unity\"]]", X600_SRC),
                MT_UNITY, MT_UNITY_N, 1e-10);
}

static void test_cepstrum(void) {
    sig_chk_vec(fmt("First[ComplexCepstrum[%s]]", CC_SRC), CCEPS, CCEPS_N, 1e-13);
    sig_assert_true(fmt("Last[ComplexCepstrum[%s]] === %d", CC_SRC, CCEPS_ND));
    sig_chk_vec(fmt("First[ComplexCepstrum[Join[{0., 0., 0.}, %s]]]", CC_SRC), CCEPS_D, CCEPS_D_N, 1e-13);
    sig_assert_true(fmt("Last[ComplexCepstrum[Join[{0., 0., 0.}, %s]]] === %d", CC_SRC, CCEPS_D_ND));
    sig_assert_true(fmt("Max[Abs[InverseComplexCepstrum @@ ComplexCepstrum[%s] - %s]] < 1*^-13", CC_SRC, CC_SRC));
}

static void test_surfaces(void) {
    const char* xy[] = { "{1., 2., 0., -1., 3., 0.5, 4., -2., 1., 1., 0., 2., -3., 0.5, 2., 1., 0., 1., 2., 0.}",
                         "{0., 1., 2., 0., -1., 3., 0.5, 4., -2., 1., 1., 0., 2., -3., 0.5, 2., 1., 0., 1., 2.}" };
    sig_chk_surfaces("SpectralCoherence[#1, #2, SegmentLength -> 8] &", xy, 2, "{v, _Real, 1}, {u, _Real, 1}",
                     "SpectralCoherence[v, u, SegmentLength -> 8]");
    sig_chk_surfaces("MultitaperSpectrum[#, 2] &", xy, 1, "{v, _Real, 1}", "MultitaperSpectrum[v, 2]");
    const char* tyw[] = { "{0., 0.7, 1.1, 2.3, 2.9, 4.2, 5., 6.1}", "{1., 0.2, -0.5, 0.3, 0.9, -0.2, 0.1, 0.4}",
                          "{0.5, 1., 1.5, 2.}" };
    sig_chk_surfaces("LombScarglePeriodogram[#1, #2, #3] &", tyw, 3,
                     "{t, _Real, 1}, {y, _Real, 1}, {w, _Real, 1}", "LombScarglePeriodogram[t, y, w]");
}

static void test_leaks(void) {
    const char* cases[] = {
        "CrossSpectralDensity[N[Range[300]], Sin[N[Range[300]]], SegmentLength -> 64]",
        "SpectralCoherence[N[Range[300]], Sin[N[Range[300]]]]",
        "LombScarglePeriodogram[N[Range[20]]^1.1, Sin[N[Range[20]]], {0.5, 1.}, Normalization -> \"Amplitude\"]",
        "SlepianSequences[100, 3, 5, \"Ratios\"]", "WindowSequence[{\"DPSS\", 3}, 40]",
        "MultitaperSpectrum[Sin[N[Range[128]]], 3]", "InverseComplexCepstrum @@ ComplexCepstrum[{1., 0.5, 0.2}]",
        "Quiet[SlepianSequences[10, 6, 2]]",
    };
    for (size_t i = 0; i < sizeof cases / sizeof cases[0]; i++) {
        int64_t d = test_eval_live_delta(cases[i], 10);
        ASSERT_MSG(d == 0, "%s leaked %lld bytes", cases[i], (long long)d);
    }
}

int main(void) {
    symtab_init();
    core_init();
    TEST(test_cross);
    TEST(test_lomb);
    TEST(test_dpss);
    TEST(test_multitaper);
    TEST(test_cepstrum);
    TEST(test_surfaces);
    TEST(test_leaks);
    printf("All signal advanced spectral tests passed.\n");
    return 0;
}
