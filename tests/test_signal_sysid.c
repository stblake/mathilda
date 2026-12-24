/* Signal processing Phase 8: partial fractions and system identification --
 * TransferFunctionResidues (scipy residue / residuez) and its inverse form,
 * LevinsonDurbin, LinearPredictionCoefficients (lpc, arburg, arcov),
 * PronyFit (prony, stmcb), FrequencyResponseFit (invfreqz, invfreqs); the
 * MATLAB algorithms transcribed into numpy in tools/signal_oracle.py. */
#include "test_signal_util.h"
#include "signal_oracle_phase8.h"
#include <stdarg.h>

static char g_buf[262144];
static const char* fmt(const char* f, ...) {
    va_list ap;
    va_start(ap, f);
    vsnprintf(g_buf, sizeof g_buf, f, ap);
    va_end(ap);
    return g_buf;
}

#define C3 "TransferFunctionModel[(s^3 + 3 s^2 + 2 s + 5)/(s^3 + 6 s^2 + 11 s + 6), s]"
#define CR "TransferFunctionModel[(2 s + 1)/(s^3 + 4 s^2 + 5 s + 2), s]"
#define CC "TransferFunctionModel[(s^2 + 2)/(s^2 + 0.5 s + 1), s]"
#define DZ "TransferFunctionModel[(z^2 + 0.5 z + 0.25)/(z^2 - 0.9 z + 0.2), z, SamplingPeriod -> 1]"

static void test_residues(void) {
    sig_chk_vec("TransferFunctionResidues[" C3 "][[1]]", RES_R, RES_R_N, 1e-12);
    sig_chk_vec("TransferFunctionResidues[" C3 "][[2]]", RES_P, RES_P_N, 1e-12);
    sig_chk_vec("TransferFunctionResidues[" C3 "][[3]]", RES_K, RES_K_N, 1e-12);
    sig_chk_vec("TransferFunctionResidues[" CR "][[1]]", RESR_R, RESR_R_N, 1e-7);
    sig_chk_vec("TransferFunctionResidues[" CR "][[2]]", RESR_P, RESR_P_N, 1e-7);
    sig_chk_cvec("TransferFunctionResidues[" CC "][[1]]", RESC_R, RESC_R_N, 1e-12);
    sig_chk_cvec("TransferFunctionResidues[" CC "][[2]]", RESC_P, RESC_P_N, 1e-12);
    sig_chk_vec("TransferFunctionResidues[" CC "][[3]]", RESC_K, RESC_K_N, 1e-12);
    sig_chk_vec("TransferFunctionResidues[" DZ "][[1]]", RESZ_R, RESZ_R_N, 1e-12);
    sig_chk_vec("TransferFunctionResidues[" DZ "][[2]]", RESZ_P, RESZ_P_N, 1e-12);
    sig_chk_vec("TransferFunctionResidues[" DZ "][[3]]", RESZ_K, RESZ_K_N, 1e-12);
    /* the inverse form reproduces the model */
    sig_assert_true("With[{rpk = TransferFunctionResidues[" C3 "]}, Max[Abs[TransferFunctionModel[Prepend[rpk, "
                    "\"Residues\"], s][{0.3, 1.7 I}] - " C3 "[{0.3, 1.7 I}]]] < 1*^-12]");
    sig_assert_true("With[{rpk = TransferFunctionResidues[" DZ "]}, Max[Abs[TransferFunctionModel[Prepend[rpk, "
                    "\"Residues\"], z, SamplingPeriod -> 1][{0.3, 1.7 I}] - " DZ "[{0.3, 1.7 I}]]] < 1*^-12]");
}

static void test_prediction(void) {
    sig_chk_vec(fmt("First[LevinsonDurbin[%s, 8]]", RR_SRC), LEV_A, LEV_A_N, 1e-12);
    sig_chk_vec(fmt("{LevinsonDurbin[%s, 8][[2]]}", RR_SRC), LEV_E, LEV_E_N, 1e-12);
    sig_chk_vec(fmt("Last[LevinsonDurbin[%s, 8]]", RR_SRC), LEV_K, LEV_K_N, 1e-12);
    sig_chk_vec(fmt("First[LinearPredictionCoefficients[%s, 6]]", X400_SRC), LPC_A, LPC_A_N, 1e-11);
    sig_chk_vec(fmt("{Last[LinearPredictionCoefficients[%s, 6]]}", X400_SRC), LPC_E, LPC_E_N, 1e-11);
    sig_chk_vec(fmt("First[LinearPredictionCoefficients[%s, 6, Method -> \"Burg\"]]", X400_SRC), BURG_A, BURG_A_N, 1e-11);
    sig_chk_vec(fmt("{Last[LinearPredictionCoefficients[%s, 6, Method -> \"Burg\"]]}", X400_SRC), BURG_E, BURG_E_N, 1e-11);
    sig_chk_vec(fmt("First[LinearPredictionCoefficients[%s, 6, Method -> \"Covariance\"]]", X400_SRC), COV_A, COV_A_N, 1e-10);
    sig_chk_vec(fmt("{Last[LinearPredictionCoefficients[%s, 6, Method -> \"Covariance\"]]}", X400_SRC), COV_E, COV_E_N, 1e-10);
}

static void test_fits(void) {
    sig_chk_vec(fmt("Take[First[SignalLTI`Coefficients[PronyFit[%s, {2, 3}]]], 3]", HH_SRC), PR_B, PR_B_N, 1e-10);
    sig_chk_vec(fmt("Last[SignalLTI`Coefficients[PronyFit[%s, {2, 3}]]]", HH_SRC), PR_A, PR_A_N, 1e-10);
    sig_chk_vec(fmt("Take[First[SignalLTI`Coefficients[PronyFit[%s, {2, 3}, Method -> \"SteiglitzMcBride\"]]], 3]",
                    HH_SRC), ST_B, ST_B_N, 1e-9);
    sig_chk_vec(fmt("Last[SignalLTI`Coefficients[PronyFit[%s, {2, 3}, Method -> \"SteiglitzMcBride\"]]]", HH_SRC),
                ST_A, ST_A_N, 1e-9);
    sig_chk_vec(fmt("Take[First[SignalLTI`Coefficients[FrequencyResponseFit[{%s, %s + I %s}, {2, 3}]]], 3]",
                    FW_SRC, FHR_SRC, FHI_SRC), IFZ_B, IFZ_B_N, 1e-10);
    sig_chk_vec(fmt("Last[SignalLTI`Coefficients[FrequencyResponseFit[{%s, %s + I %s}, {2, 3}]]]",
                    FW_SRC, FHR_SRC, FHI_SRC), IFZ_A, IFZ_A_N, 1e-10);
    sig_chk_vec(fmt("First[SignalLTI`Coefficients[FrequencyResponseFit[{%s, %s + I %s}, {1, 3}, SamplingPeriod -> None]]]",
                    SW_SRC, SHR_SRC, SHI_SRC), IFS_B, IFS_B_N, 1e-9);
    sig_chk_vec(fmt("Last[SignalLTI`Coefficients[FrequencyResponseFit[{%s, %s + I %s}, {1, 3}, SamplingPeriod -> None]]]",
                    SW_SRC, SHR_SRC, SHI_SRC), IFS_A, IFS_A_N, 1e-9);
}

static void test_leaks(void) {
    const char* cases[] = {
        "TransferFunctionResidues[" CR "]", "TransferFunctionResidues[" DZ "]",
        "TransferFunctionModel[{\"Residues\", {1., 2.}, {-1., -2.}, {}}, s]",
        "LevinsonDurbin[{1., 0.5, 0.2, 0.1}, 3]", "LinearPredictionCoefficients[Sin[N[Range[50]]], 4, Method -> \"Burg\"]",
        "LinearPredictionCoefficients[Sin[N[Range[50]]], 4, Method -> \"Covariance\"]",
        "PronyFit[0.5^N[Range[0, 20]], {1, 1}, Method -> \"SteiglitzMcBride\"]",
        "FrequencyResponseFit[{N[Range[10]]/4, 1./(1. + I N[Range[10]]/4)}, {0, 1}, SamplingPeriod -> None]",
    };
    for (size_t i = 0; i < sizeof cases / sizeof cases[0]; i++) {
        int64_t d = test_eval_live_delta(cases[i], 10);
        ASSERT_MSG(d == 0, "%s leaked %lld bytes", cases[i], (long long)d);
    }
}

int main(void) {
    symtab_init();
    core_init();
    TEST(test_residues);
    TEST(test_prediction);
    TEST(test_fits);
    TEST(test_leaks);
    printf("All signal system identification tests passed.\n");
    return 0;
}
