/* Signal processing Phase 2: windows. The window heads
 * (exact values at x = 1/8, 1/2, machine values at 0.3), and
 * WindowSequence against scipy.signal.get_window / windows.* (symmetric and
 * periodic), KaiserWindowParameters against scipy kaiserord. */
#include "test_signal_util.h"
#include "signal_oracle_phase2.h"
#include <stdarg.h>

static char g_buf[16384];
static const char* fmt(const char* f, ...) {
    va_list ap;
    va_start(ap, f);
    vsnprintf(g_buf, sizeof g_buf, f, ap);
    va_end(ap);
    return g_buf;
}

typedef struct { const char* head; const char* at18; const char* at12; double at03; } WCase;

/* Exact values at 1/8 and 1/2 (compared with ==, exactly) and machine
 * value at 0.3. */
static const WCase CASES[] = {
    { "HammingWindow", "25/46 + 21/(46*Sqrt[2])", "2/23", 0.4024052851766544 },
    { "HannWindow", "1/2 + 1/(2*Sqrt[2])", "0", 0.34549150281252633 },
    { "BlackmanWindow", "(21 + 25/Sqrt[2])/50", "0", 0.20077014326253054 },
    { "ExactBlackmanWindow", "(3969 + 2310*Sqrt[2])/9304", "8/1163", 0.2109731658436861 },
    { "BlackmanHarrisWindow", "(35875 + 48829/Sqrt[2] - 584*Sqrt[2])/100000", "3/50000", 0.10301148934566377 },
    { "BlackmanNuttallWindow", "(3635819 + 2392682*Sqrt[2])/10000000", "907/2500000", 0.1105152530498718 },
    { "NuttallWindow", "(88942 + 59349*Sqrt[2])/250000", "0", 0.09866506407404259 },
    { "FlatTopWindow", "(208631579 - 83578947/Sqrt[2] + 208315790*Sqrt[2])/1000000000", "-210527/500000000",
      -0.06771425507621187 },
    { "BartlettWindow", "3/4", "0", 0.4 },
    { "BartlettHannWindow", "14/25 + 19/(50*Sqrt[2])", "0", 0.35857354213752 },
    { "BohmanWindow", "(1/Sqrt[2] + (3*Pi)/(4*Sqrt[2]))/Pi", "0", 0.1791238937062839 },
    { "ParzenWindow", "23/32", "0", 0.12800000000000003 },
    { "CosineWindow", "Cos[Pi/8]", "0", 0.5877852522924732 },
    { "DirichletWindow", "1", "1", 1.0 },
    { "ConnesWindow", "225/256", "0", 0.4096 },
    { "WelchWindow", "15/16", "0", 0.64 },
    { "LanczosWindow", "(2*Sqrt[2])/Pi", "0", 0.5045511524271047 },
    { "PoissonWindow", "E^(-3/4)", "E^(-3)", 0.16529888822158656 },
    { "HannPoissonWindow", "(1 + 1/Sqrt[2])/(2*E^(1/4))", "0", 0.18960975691512652 },
    { "TukeyWindow", "1", "0", 0.6545084971874738 },
    { "KaiserWindow", "BesselI[0, (3*Sqrt[15])/4]/BesselI[0, 3]", "BesselI[0, 3]^(-1)", 0.6247462075770618 },
    { "KaiserBesselWindow", "(402 - 1/Sqrt[2] + 249*Sqrt[2])/1000", "1/500", 0.16882587135253138 },
    { "GaussianWindow", "E^(-25/288)", "E^(-25/18)", 0.6065306597126334 },
};

static void test_wl_windows(void) {
    for (size_t i = 0; i < sizeof CASES / sizeof CASES[0]; i++) {
        const WCase* c = &CASES[i];
        sig_assert_true(fmt("Simplify[%s[1/8] - (%s)] === 0", c->head, c->at18));
        sig_assert_true(fmt("Simplify[%s[1/2] - (%s)] === 0", c->head, c->at12));
        sig_assert_true(fmt("%s[0] === 1", c->head));
        sig_assert_true(fmt("%s[0.6] === 0. && %s[-3/5] === 0", c->head, c->head));
        sig_assert_true(fmt("Abs[%s[0.3] - %.17g] < 4*^-16", c->head, c->at03));
        sig_assert_true(fmt("Attributes[%s] === {Listable, NumericFunction, Protected}", c->head));
        /* symbolic and complex arguments stay unevaluated */
        sig_assert_true(fmt("Head[%s[x]] === %s && Head[%s[0.25 + 0.1 I]] === %s",
                            c->head, c->head, c->head, c->head));
        /* surfaces: scalar == List == packed == NDArray == Compile, bit for bit */
        const char* a1[] = { "{-0.7, -0.5, -0.3, -0.1, 0., 0.125, 0.25, 0.4, 0.5, 0.55}" };
        char body[64];
        snprintf(body, sizeof body, "%s[x]", c->head);
        sig_chk_surfaces(c->head, a1, 1, "{x, _Real, 1}", body);
        sig_assert_true(fmt("%s[0.4] === First[%s[{0.4}]] === Compile[{{x, _Real}}, %s[x]][0.4]",
                            c->head, c->head, c->head));
    }
    /* parameterised forms */
    sig_assert_true("Simplify[HannWindow[1/8, 1/3] - (1/3 + Sqrt[2]/3)] === 0");
    sig_assert_true("Abs[HannWindow[0.3, 0.6] - 0.476393202250021] < 1*^-15");
    sig_assert_true("Abs[CosineWindow[0.3, 2.5] - 0.2648785029793099] < 1*^-15");
    sig_assert_true("Abs[TukeyWindow[0.3, 0.5] - 0.9045084971874737] < 1*^-15");
    sig_assert_true("TukeyWindow[0.1, 0.5] == 1. && TukeyWindow[0.3, 0] == 1.");
    sig_assert_true("Abs[TukeyWindow[0.3, 1] - 0.34549150281252633] < 1*^-15");
    sig_assert_true("Abs[KaiserWindow[0.3, 2.] - 0.7676749968275237] < 1*^-15");
    sig_assert_true("Abs[GaussianWindow[0.3, 0.2] - 0.3246524673583498] < 1*^-15");
    sig_assert_true("Abs[PoissonWindow[0.3, 2.] - 0.30119421191220214] < 1*^-15");
    sig_assert_true("Abs[HannPoissonWindow[0.3, 2.] - 0.10406004091198123] < 1*^-15");
    sig_assert_true("Simplify[GaussianWindow[1/8, 1/5] - E^(-25/128)] === 0");
    sig_assert_true("Array[HammingWindow, 5, {-1/2, 1/2}] === {2/23, 25/46, 1, 25/46, 2/23}");
    sig_assert_true("Precision[HammingWindow[N[1/8, 30]]] >= 29");
    const char* a2[] = { "{-0.7, -0.3, 0., 0.2, 0.45}", "{0.5, 0.25, 0.75, 1., 0.}" };
    sig_chk_surfaces("TukeyWindow", a2, 2, "{x, _Real, 1}, {a, _Real, 1}", "TukeyWindow[x, a]");
}

static void test_window_sequence(void) {
#define WS(SPEC, M, ARR, TOL) sig_chk_vec(fmt("WindowSequence[%s, %d]", SPEC, M), ARR, ARR##_N, TOL)
#define WSP(SPEC, ARR, TOL) sig_chk_vec(fmt("WindowSequence[%s, 16, \"Periodic\"]", SPEC), ARR, ARR##_N, TOL)
    WS("\"Hann\"", 16, W_HANN_16, 1e-15);           WS("\"Hann\"", 17, W_HANN_17, 1e-15);
    WSP("\"Hann\"", W_HANN_P16, 1e-15);
    WS("\"Hamming\"", 16, W_HAMMING_16, 1e-15);     WS("\"Hamming\"", 17, W_HAMMING_17, 1e-15);
    WSP("\"Hamming\"", W_HAMMING_P16, 1e-15);
    WS("\"Blackman\"", 16, W_BLACKMAN_16, 1e-15);   WS("\"Blackman\"", 17, W_BLACKMAN_17, 1e-15);
    WSP("\"Blackman\"", W_BLACKMAN_P16, 1e-15);
    WS("\"BlackmanHarris\"", 16, W_BHARRIS_16, 1e-15); WS("\"BlackmanHarris\"", 17, W_BHARRIS_17, 1e-15);
    WSP("\"BlackmanHarris\"", W_BHARRIS_P16, 1e-15);
    WS("\"Nuttall\"", 16, W_NUTTALL_16, 1e-15);     WS("\"Nuttall\"", 17, W_NUTTALL_17, 1e-15);
    WSP("\"Nuttall\"", W_NUTTALL_P16, 1e-15);
    WS("\"FlatTop\"", 16, W_FLATTOP_16, 1e-14);     WS("\"FlatTop\"", 17, W_FLATTOP_17, 1e-14);
    WSP("\"FlatTop\"", W_FLATTOP_P16, 1e-14);
    WS("\"Bartlett\"", 16, W_BARTLETT_16, 1e-15);   WS("\"Bartlett\"", 17, W_BARTLETT_17, 1e-15);
    WSP("\"Bartlett\"", W_BARTLETT_P16, 1e-15);
    WS("\"Triangular\"", 16, W_TRIANG_16, 1e-15);   WS("\"Triangular\"", 17, W_TRIANG_17, 1e-15);
    WSP("\"Triangular\"", W_TRIANG_P16, 1e-15);
    WS("\"BartlettHann\"", 16, W_BARTHANN_16, 1e-15); WS("\"BartlettHann\"", 17, W_BARTHANN_17, 1e-15);
    WSP("\"BartlettHann\"", W_BARTHANN_P16, 1e-15);
    WS("\"Bohman\"", 16, W_BOHMAN_16, 1e-15);       WS("\"Bohman\"", 17, W_BOHMAN_17, 1e-15);
    WSP("\"Bohman\"", W_BOHMAN_P16, 1e-15);
    WS("\"Parzen\"", 16, W_PARZEN_16, 1e-15);       WS("\"Parzen\"", 17, W_PARZEN_17, 1e-15);
    WSP("\"Parzen\"", W_PARZEN_P16, 1e-15);
    WS("\"Cosine\"", 16, W_COSINE_16, 1e-15);       WS("\"Cosine\"", 17, W_COSINE_17, 1e-15);
    WSP("\"Cosine\"", W_COSINE_P16, 1e-15);
    WS("\"Lanczos\"", 16, W_LANCZOS_16, 1e-15);     WS("\"Lanczos\"", 17, W_LANCZOS_17, 1e-15);
    WSP("\"Lanczos\"", W_LANCZOS_P16, 1e-15);
    WS("\"Boxcar\"", 16, W_BOXCAR_16, 0);           WS("\"Boxcar\"", 17, W_BOXCAR_17, 0);
    WS("{\"Kaiser\", 8.6}", 15, W_KAISER, 1e-14);
    WS("{\"Gaussian\", 3.5}", 20, W_GAUSS, 1e-15);
    WS("{\"Tukey\", 0.3}", 25, W_TUKEY, 1e-15);
    sig_chk_vec("WindowSequence[{\"Tukey\", 0.3}, 25, \"Periodic\"]", W_TUKEY_P, W_TUKEY_P_N, 1e-15);
    WS("{\"Exponential\", 3}", 15, W_EXP, 1e-15);
    WS("{\"GeneralHamming\", 0.6}", 12, W_GHAM, 1e-15);
    WS("{\"GeneralCosine\", {0.5, 0.3, 0.2}}", 12, W_GCOS, 1e-15);
    WS("{\"DolphChebyshev\", 60}", 31, W_CHEB_O, 1e-12);
    WS("{\"DolphChebyshev\", 50}", 30, W_CHEB_E, 1e-12);
    WS("\"Taylor\"", 32, W_TAYLOR, 1e-14);
    WS("{\"Taylor\", 5, 40}", 33, W_TAYLOR2, 1e-14);
#undef WS
#undef WSP
    /* a window head: sampled at x = -1/2 + k/(n-1) (the heads' definitions) */
    sig_assert_true("WindowSequence[HammingWindow, 5] == N[{2/23, 25/46, 1, 25/46, 2/23}]");
    sig_assert_true("WindowSequence[{TukeyWindow, 0.5}, 9] == TukeyWindow[Range[-1/2, 1/2, 1/8] // N, 0.5]");
    sig_assert_true("WindowSequence[HannWindow, 4, \"Periodic\"] == HannWindow[N[{-1/2, -1/4, 0, 1/4}]]");
    sig_assert_true("WindowSequence[\"Hann\", 1] === {1.}");
    sig_assert_true("Lookup[CompileDiagnostics[{{n, _Integer}}, WindowSequence[\"Hann\", n]], \"Compiled\"] === True");
    test_mute_messages();
    sig_assert_true("Check[WindowSequence[\"Bogus\", 8]; False, True]");
    sig_assert_true("Check[WindowSequence[\"Hann\", 8, \"Sideways\"]; False, True]");
    /* KaiserWindowParameters == scipy kaiserord */
    sig_chk_vec("KaiserWindowParameters[60, 0.05]", KORD, KORD_N, 1e-15);
}

/* Waveforms: the waves (exact values) and scipy chirp / gausspulse. */
static void test_waveforms(void) {
    sig_assert_true("SquareWave[{0, 1/4, 1/2, 3/4, 1, -1/4, 0.3, 0.5, 0.7}] === {1, 1, -1, -1, 1, -1, 1, -1, -1}");
    sig_assert_true("SawtoothWave[{0, 1/4, 1/2, 3/4, 1, -1/4, 0.3, 0.5, 0.7}] == {0, 1/4, 1/2, 3/4, 0, 3/4, 0.3, 0.5, 0.7}");
    sig_assert_true("TriangleWave[{0, 1/4, 1/2, 3/4, 1, -1/4, 0.3, 0.5, 0.7}] == {0, 1, 0, -1, 0, -1, 0.8, 0., -0.8}");
    sig_assert_true("SquareWave[{2, 5}, {0.1, 0.6}] === {5, 2}");
    sig_assert_true("SawtoothWave[{2, 5}, {0.1, 0.6}] == {2.3, 3.8}");
    sig_assert_true("TriangleWave[{2, 5}, {0.1, 0.6, 0.3}] == {4.1, 2.9, 4.7}");
    sig_assert_true("{SquareWave[1/3], SawtoothWave[1/3], TriangleWave[1/3]} === {1, 1/3, 2/3}");
    sig_assert_true("{SquareWave[1.], SquareWave[0.], SquareWave[-0.5]} === {1, 1, -1}");
    sig_assert_true("Head[SquareWave[x]] === SquareWave && Head[SquareWave[0.5 + 0.1 I]] === SquareWave");
    sig_assert_true("Normal[SquareWave[NDArray[{0.1, 0.6}]]] === {1, -1}");
    const char* a1[] = { "{-0.6, -0.25, 0., 0.1, 0.3, 0.5, 0.75, 1.2}" };
    sig_chk_surfaces("TriangleWave", a1, 1, "{x, _Real, 1}", "TriangleWave[x]");
    sig_chk_surfaces("SawtoothWave", a1, 1, "{x, _Real, 1}", "SawtoothWave[x]");
    sig_chk_surfaces("SquareWave", a1, 1, "{x, _Real, 1}", "SquareWave[x]");
    /* scipy chirp (phase in radians here: scipy's phi = 30 degrees is Pi/6) */
    sig_chk_vec(fmt("ChirpSignal[%s, {1, 2, 6}]", T41_SRC), CH_LIN, CH_LIN_N, 1e-12);
    sig_chk_vec(fmt("ChirpSignal[%s, {1, 2, 6}, \"Quadratic\"]", T41_SRC), CH_QUA, CH_QUA_N, 1e-12);
    sig_chk_vec(fmt("ChirpSignal[%s, {1, 2, 6}, \"Logarithmic\"]", T41_SRC), CH_LOG, CH_LOG_N, 1e-12);
    sig_chk_vec(fmt("ChirpSignal[%s, {1, 2, 6}, \"Hyperbolic\"]", T41_SRC), CH_HYP, CH_HYP_N, 1e-12);
    sig_chk_vec(fmt("ChirpSignal[%s, {1, 2, 6}, \"Quadratic\", VertexZero -> False]", T41_SRC), CH_QNV, CH_QNV_N, 1e-12);
    sig_chk_vec(fmt("ChirpSignal[%s, {1, 2, 6}, Phase -> Pi/6]", T41_SRC), CH_PHI, CH_PHI_N, 1e-12);
    sig_chk_vec(fmt("GaussianPulse[%s, 1000, 0.5]", TG21_SRC), GP_I, GP_I_N, 1e-13);
    sig_chk_vec(fmt("GaussianPulse[%s, 1000, 0.5, \"Quadrature\"]", TG21_SRC), GP_Q, GP_Q_N, 1e-13);
    sig_chk_vec(fmt("GaussianPulse[%s, 1000, 0.5, \"Envelope\"]", TG21_SRC), GP_E, GP_E_N, 1e-13);
    sig_chk_vec(fmt("GaussianPulse[%s, 1000, 0.4, ReferenceLevel -> -3]", TG21_SRC), GP_BWR, GP_BWR_N, 1e-13);
    const char* a2[] = { T41_SRC };
    sig_chk_surfaces("ChirpSignal[#1, {1, 2, 6}] &", a2, 1, "{t, _Real, 1}", "ChirpSignal[t, {1, 2, 6}]");
}

/* The scalar shape compiles (OP_KERNN over the planned run) and agrees with
 * the interpreter's scalar and vector answers bit for bit; an invalid literal
 * stays with the interpreter, and a run-time fc out of range falls back to it. */
static void test_chirp_pulse_scalar_compile(void) {
    sig_assert_true("Lookup[CompileDiagnostics[{{x, _Real}}, ChirpSignal[x, {1, 2, 6}, \"Hyperbolic\", Phase -> 0.2]], "
                    "\"Compiled\"] === True");
    sig_assert_true("Lookup[CompileDiagnostics[{{x, _Real}, {fc, _Real}}, GaussianPulse[x, fc, 0.5, \"Quadrature\"]], "
                    "\"Compiled\"] === True");
    sig_assert_true("Lookup[CompileDiagnostics[{{x, _Real}}, ChirpSignal[x, {1, -2, 6}]], \"Compiled\"] === False");
    sig_assert_true("Lookup[CompileDiagnostics[{{x, _Real}, {s, _Real}}, ChirpSignal[x, {1, s, 6}]], \"Compiled\"] === False");
    const char* chirps[] = { "{1, 2, 6}", "{1, 2, 6}, \"Quadratic\", VertexZero -> False",
                             "{1, 2, 6}, \"Logarithmic\"", "{1, 2, 6}, \"Hyperbolic\"", "{1, 2, 6}, Phase -> Pi/6" };
    for (size_t i = 0; i < sizeof chirps / sizeof chirps[0]; i++) {
        char q[512];
        snprintf(q, sizeof q, "With[{t = N[Range[-40, 40]/17], f = Compile[{{x, _Real}}, ChirpSignal[x, %s]]}, "
                 "f /@ t === (ChirpSignal[#, %s] & /@ t) === ChirpSignal[t, %s]]", chirps[i], chirps[i], chirps[i]);
        sig_assert_true(q);
    }
    sig_assert_true("With[{t = N[Range[-40, 40]/17000], f = Compile[{{x, _Real}, {fc, _Real}, {bw, _Real}}, "
                    "GaussianPulse[x, fc, bw, \"Envelope\", ReferenceLevel -> -3]]}, "
                    "(f[#, 1000., 0.4] & /@ t) === GaussianPulse[t, 1000, 0.4, \"Envelope\", ReferenceLevel -> -3]]");
    sig_assert_true("Quiet[Compile[{{x, _Real}, {fc, _Real}}, GaussianPulse[x, fc, 0.5]][0.1, -1.]] === "
                    "GaussianPulse[0.1, -1., 0.5]");
    sig_assert_true("Abs[Sum[ChirpSignal[k 0.001, {1, 1, 3}], {k, 1, 10000}] - "
                    "Total[ChirpSignal[N[Range[10000]] 0.001, {1, 1, 3}]]] < 10^-9");
}

/* arbitrary precision: exact then N (SquareWave exact), and lowered in
 * Compile at WorkingPrecision -> 30 */
static void test_waves_mpfr(void) {
    sig_assert_true("SquareWave[0.7`30] === -1");
    sig_assert_true("Abs[SawtoothWave[0.7`30] - 7/10] < 10^-29 && Precision[SawtoothWave[0.7`30]] >= 29");
    sig_assert_true("Abs[TriangleWave[0.7`30] + 4/5] < 10^-28");
    sig_assert_true("Lookup[CompileDiagnostics[{{x, _Real}}, TriangleWave[x] + HannWindow[x], WorkingPrecision -> 30], "
                    "\"Compiled\"] === True");
}

static void test_leaks(void) {
    const char* cases[] = {
        "HammingWindow[{0.1, 1/8, 0.7}]", "TukeyWindow[1/8, 1/2]", "KaiserWindow[N[Range[-5, 5]/10], 4.]",
        "WindowSequence[{\"DolphChebyshev\", 60}, 31]", "WindowSequence[{\"Taylor\", 5, 40}, 33, \"Periodic\"]",
        "WindowSequence[{KaiserWindow, 2.}, 9]", "KaiserWindowParameters[60, 0.05]",
        "SquareWave[{2, 5}, {0.1, 0.6}]", "TriangleWave[{2., 5.}, N[Range[10]/7]]",
        "ChirpSignal[N[Range[10]/7], {1, 2, 6}, \"Hyperbolic\"]", "GaussianPulse[N[Range[10]/7000], 1000, 0.5]",
        "Compile[{{x, _Real}}, ChirpSignal[x, {1, 2, 6}, Phase -> 0.2]][0.3]",
        "Compile[{{x, _Real}, {fc, _Real}}, GaussianPulse[x, fc, 0.5]][0.001, 1000.]",
    };
    for (size_t i = 0; i < sizeof cases / sizeof cases[0]; i++) {
        int64_t d = test_eval_live_delta(cases[i], 10);
        ASSERT_MSG(d == 0, "%s leaked %lld bytes", cases[i], (long long)d);
    }
}

int main(void) {
    symtab_init();
    core_init();
    TEST(test_wl_windows);
    TEST(test_window_sequence);
    TEST(test_waveforms);
    TEST(test_chirp_pulse_scalar_compile);
    TEST(test_waves_mpfr);
    TEST(test_leaks);
    printf("All signal window tests passed.\n");
    return 0;
}
