/* Signal processing Phase 5: IIR design -- the WL filter-model heads against
 * scipy's designs (with WL's default ripple, stopband and cutoff conventions,
 * read off WL's own answers), the notch/peak/comb designs, second-order
 * sections (zpk2sos, sosfilt, sosfiltfilt, sosfreqz) and Decimate. */
#include "test_signal_util.h"
#include "signal_oracle_phase5.h"
#include <stdarg.h>

static char g_buf[65536];
static const char* fmt(const char* f, ...) {
    va_list ap;
    va_start(ap, f);
    vsnprintf(g_buf, sizeof g_buf, f, ap);
    va_end(ap);
    return g_buf;
}

static void fr(const char* model, const double* want, size_t n, double tol) {
    sig_chk_cvec(fmt("FrequencyResponse[%s, %s]", model, W9_SRC), want, n, tol);
}

static void test_designs(void) {
    fr("ButterworthFilterModel[{4, 2.}]", D_BUTTER, D_BUTTER_N, 1e-14);
    fr("Chebyshev1FilterModel[{4, 2.}]", D_CHEB1, D_CHEB1_N, 1e-13);
    fr("Chebyshev2FilterModel[{4, 2.}]", D_CHEB2, D_CHEB2_N, 1e-13);
    /* Elliptic poles agree with scipy's to ~3e-14 and with an mpmath reference
     * to the same (neither is closer); the pole -0.0007 +- 0.9998 I amplifies
     * that by ~1/0.0007 in the response near the cutoff. */
    fr("EllipticFilterModel[{5, 2.}]", D_ELLIP, D_ELLIP_N, 1e-10);
    fr("BesselFilterModel[{4, 2.}]", D_BESSEL, D_BESSEL_N, 1e-12);
    fr("ButterworthFilterModel[{\"Highpass\", 3, 2.}]", D_BUTTER_HP, D_BUTTER_HP_N, 1e-14);
    fr("Chebyshev1FilterModel[{\"Bandpass\", 3, {1., 3.}}]", D_CHEB1_BP, D_CHEB1_BP_N, 1e-12);
    fr("EllipticFilterModel[{\"Bandstop\", 2, {1., 3.}}]", D_ELLIP_BS, D_ELLIP_BS_N, 1e-10);
    /* specification forms: scipy's *ord then the design */
    fr("EllipticFilterModel[{\"Lowpass\", {1, 2}, {1, 30}}]", S_ELLIP_LP, S_ELLIP_LP_N, 1e-10);
    fr("Chebyshev1FilterModel[{\"Highpass\", {1, 2}, {30, 1}}]", S_CHEB1_HP, S_CHEB1_HP_N, 1e-12);
    fr("Chebyshev2FilterModel[{\"Bandpass\", {1, 2, 3, 4}, {30, 1}}]", S_CHEB2_BP, S_CHEB2_BP_N, 1e-11);
    fr("EllipticFilterModel[{\"Bandpass\", {1, 2, 3, 4}, {30, 1}}]", S_ELLIP_BP, S_ELLIP_BP_N, 1e-10);
    fr("ButterworthFilterModel[{\"Lowpass\", {1, 2}, {0.5, 40}}]", S_BUTTER_LP, S_BUTTER_LP_N, 1e-13);
}

/* The Wolfram Language's own answers. */
static void test_wl(void) {
    sig_assert_true("Abs[Abs[First[First[ButterworthFilterModel[{3, 2.}][2. I]]]] - 0.7071067811865477] < 1*^-15");
    /* WL: 15. / (15. + 13.16754276510908 s + 4.6235781992260385 s^2 + 0.6764573740681655 s^3) */
    sig_assert_true("With[{m = BesselFilterModel[{3, 2.}, s]}, Max[Abs[CoefficientList[m[[1, 2, 1, 1]], s] - "
                    "{15., 13.16754276510908, 4.6235781992260385, 0.6764573740681655}]] < 1*^-13 && "
                    "m[[1, 1, 1, 1]] === 15.]");
    /* WL's default Chebyshev II and elliptic designs (poles read off WL) */
    sig_assert_true("Max[Abs[Sort[s /. NSolve[Chebyshev2FilterModel[3, s][[1, 2, 1, 1]] == 0, s]] - "
                    "Sort[{-1.7699557749986414, -0.33512312239555586 - 1.0363390875939373 I, "
                    "-0.33512312239555586 + 1.0363390875939373 I}]]] < 1*^-12");
    sig_assert_true("Max[Abs[Sort[s /. NSolve[EllipticFilterModel[3, s][[1, 2, 1, 1]] == 0, s]] - "
                    "Sort[{-0.5842545150783826, -0.03476794465847645 - 0.9902238859328364 I, "
                    "-0.03476794465847645 + 0.9902238859328364 I}]]] < 1*^-12");
    /* WL's bandstop specification meets the stopband edges exactly */
    double bs[] = { 1.0, 0.0, 0.9999488551239646, 0.0, 0.0316227766016838, 0.0, 0.0316227766016838, 0.0 };
    sig_chk_cvec("Abs[FrequencyResponse[ButterworthFilterModel[{\"Bandstop\", {1, 2, 3, 4}, {1, 30}}], {0., 1., 2., 3.}]]",
                 bs, 4, 1e-13);
    /* an invalid specification: WL's message, unevaluated */
    sig_assert_true("Quiet[Head[ButterworthFilterModel[{\"Lowpass\", 3}]]] === ButterworthFilterModel");
    sig_assert_true("Head[ButterworthFilterModel[n]] === ButterworthFilterModel");
}

static void coef(const char* model, const double* b, size_t nb, const double* a, size_t na) {
    sig_chk_vec(fmt("First[SignalLTI`Coefficients[%s]]", model), b, nb, 1e-14);
    sig_chk_vec(fmt("Last[SignalLTI`Coefficients[%s]]", model), a, na, 1e-14);
}

static void test_notch(void) {
    coef("NotchFilterModel[{Pi/4, 10}]", NOTCH_B, NOTCH_B_N, NOTCH_A, NOTCH_A_N);
    coef("PeakFilterModel[{0.3 Pi, 5}]", PEAK_B, PEAK_B_N, PEAK_A, PEAK_A_N);
    coef("CombFilterModel[{2 Pi/5, 3}]", COMB_B, COMB_B_N, COMB_A, COMB_A_N);
    coef("CombFilterModel[{\"Peak\", 2 Pi/5, 3}]", COMBP_B, COMBP_B_N, COMBP_A, COMBP_A_N);
    sig_assert_true("Quiet[Head[CombFilterModel[{1., 3}]]] === CombFilterModel");
}

#define SOS6 "SecondOrderSections[Partition[%s, 6], SamplingPeriod -> 1]"

static void test_sos(void) {
    char sos[8192];
    snprintf(sos, sizeof sos, SOS6, SOS6_SRC);
    const char* x = X200_SRC;
    sig_chk_vec(fmt("RecurrenceFilter[%s, %s]", sos, x), SOSFILT, SOSFILT_N, 1e-13);
    sig_chk_vec(fmt("ZeroPhaseFilter[%s, %s]", sos, x), SOSFF, SOSFF_N, 1e-13);
    sig_chk_vec(fmt("ZeroPhaseFilter[%s, %s, Padding -> \"Reflected\", PaddingSize -> 11]", sos, x),
                SOSFF_EVEN, SOSFF_EVEN_N, 1e-13);
    sig_chk_cvec(fmt("FrequencyResponse[%s, 8]", sos), SOSFREQZ, SOSFREQZ_N, 1e-14);
    /* TransferFunctionModel[sos] is the same system */
    sig_assert_true(fmt("Max[Abs[FrequencyResponse[TransferFunctionModel[%s], {0.1, 0.7, 2.}] - "
                        "FrequencyResponse[%s, {0.1, 0.7, 2.}]]] < 1*^-13", sos, sos));
    /* tf2sos: scipy's pairing (roots found independently: 1e-10) */
    sig_chk_vec(fmt("Flatten[First[ToSecondOrderSections[TransferFunctionModel[(%s . z^Range[5, 0, -1])/"
                    "(%s . z^Range[5, 0, -1]), z, SamplingPeriod -> 1]]]]", E5B_SRC, E5A_SRC),
                TF2SOS, TF2SOS_N, 1e-9);
}

#define X300 "Table[Sin[0.37 k] + 0.5 Cos[0.0123 k^2], {k, 0, 299}]"

static void test_decimate(void) {
    sig_chk_vec("Decimate[" X300 ", 4]", DEC_IIR, DEC_IIR_N, 1e-12);
    sig_chk_vec("Decimate[" X300 ", 3, 6]", DEC_IIR6, DEC_IIR6_N, 1e-12);
    sig_chk_vec("Decimate[" X300 ", 4, Method -> \"FIR\"]", DEC_FIR, DEC_FIR_N, 1e-12);
}

static void test_surfaces(void) {
    char sos[8192];
    snprintf(sos, sizeof sos, SOS6, SOS6_SRC);
    const char* x[] = { "{1., 2., 0., -1., 3., 0.5, 4., -2., 1., 1., 0., 2., -3., 0.5, 2., 1., 0., 1., 2., 0., "
                        "-1., 3., 0.5, 4., -2., 1., 1., 0., 2., -3., 0.5, 2.}" };
    char fn[9000], body[9000];
    snprintf(fn, sizeof fn, "RecurrenceFilter[%s, #] &", sos);
    snprintf(body, sizeof body, "RecurrenceFilter[%s, v]", sos);
    sig_chk_surfaces(fn, x, 1, "{v, _Real, 1}", body);
    snprintf(fn, sizeof fn, "ZeroPhaseFilter[%s, #] &", sos);
    snprintf(body, sizeof body, "ZeroPhaseFilter[%s, v]", sos);
    sig_chk_surfaces(fn, x, 1, "{v, _Real, 1}", body);
    sig_chk_surfaces("Decimate[#, 2] &", x, 1, "{v, _Real, 1}", "Decimate[v, 2]");
    sig_chk_surfaces("Decimate[#, 2, Method -> \"FIR\"] &", x, 1, "{v, _Real, 1}",
                     "Decimate[v, 2, Method -> \"FIR\"]");
    snprintf(fn, sizeof fn, "FrequencyResponse[%s, #] &", sos);
    snprintf(body, sizeof body, "FrequencyResponse[%s, v]", sos);
    const char* w[] = { "{0., 0.5, 1., 2., 3.}" };
    sig_chk_surfaces(fn, w, 1, "{v, _Real, 1}", body);
}

static void test_leaks(void) {
    const char* cases[] = {
        "EllipticFilterModel[{\"Bandpass\", {1, 2, 3, 4}, {30, 1}}]", "BesselFilterModel[{5, 2.}]",
        "Chebyshev2FilterModel[{\"Highpass\", 4, 2.}]", "CombFilterModel[{2 Pi/5, 3}]",
        "ToSecondOrderSections[ToDiscreteTimeModel[ButterworthFilterModel[{4, 0.5}], 1, z]]",
        "Decimate[N[Range[100]], 3]", "Decimate[N[Range[100]], 3, Method -> \"FIR\"]",
        "ZeroPhaseFilter[SecondOrderSections[{{1., 2., 1., 1., -0.5, 0.25}}], N[Range[40]]]",
        "Quiet[ButterworthFilterModel[{\"Lowpass\", 3}]]",
    };
    for (size_t i = 0; i < sizeof cases / sizeof cases[0]; i++) {
        int64_t d = test_eval_live_delta(cases[i], 10);
        ASSERT_MSG(d == 0, "%s leaked %lld bytes", cases[i], (long long)d);
    }
}

/* NotchFilterModel & co build their polynomials in canonical form without
 * evaluating them (v0.7421): they must equal the evaluated form exactly, and
 * the prewarped bilinear design keeps (1, 2, 1) sections. */
static void test_canonical_builders(void) {
    const char* ms[] = { "NotchFilterModel[{0.3, 30}]", "PeakFilterModel[{0.7, 3}]",
                         "CombFilterModel[{2 Pi/8, 30}]", "CombFilterModel[{\"Peak\", 2 Pi/10, 5.}]",
                         "NotchFilterModel[{0.3, 30}, w]" };
    for (size_t i = 0; i < sizeof ms / sizeof ms[0]; i++) {
        char buf[512];
        snprintf(buf, sizeof buf, "With[{f = %s[[1]]}, f === ToExpression[ToString[FullForm[f]]]]", ms[i]);
        sig_assert_true(buf);
    }
    sig_assert_true("First[ToSecondOrderSections[ToDiscreteTimeModel[ButterworthFilterModel[{8, 0.3}], 1,"
                    " Method -> {\"BilinearTransform\", \"CriticalFrequency\" -> 0.3}]]][[2 ;; 4, 1 ;; 3]]"
                    " === ConstantArray[{1., 2., 1.}, 3]");
}

int main(void) {
    symtab_init();
    core_init();
    TEST(test_canonical_builders);
    TEST(test_designs);
    TEST(test_wl);
    TEST(test_notch);
    TEST(test_sos);
    TEST(test_decimate);
    TEST(test_surfaces);
    TEST(test_leaks);
    printf("All signal IIR design tests passed.\n");
    return 0;
}
