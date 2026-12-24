/* Signal processing Phase 6: FIR design -- the WL band filters and kernels
 * (LowpassFilter ... BandstopFilter, LeastSquaresFilterKernel,
 * EquirippleFilterKernel: the Wolfram Language's own values, including the
 * recovered default length and kernel alignment) and the scipy designs
 * (firwin, firwin2, firls, remez, minimum_phase). */
#include "test_signal_util.h"
#include "signal_oracle_phase6.h"
#include <stdarg.h>

static char g_buf[65536];
static const char* fmt(const char* f, ...) {
    va_list ap;
    va_start(ap, f);
    vsnprintf(g_buf, sizeof g_buf, f, ap);
    va_end(ap);
    return g_buf;
}

#define X8 "{1., 2., 3., 4., 5., 6., 7., 8.}"
#define X6 "{1., 2., 3., 5., 4., 6.}"

static void test_wl_kernels(void) {
    double lp7[] = { 0.014973297901263985, 0.14471918022004823, 0.2678485334011638, 0.3183098861837907,
                     0.2678485334011638, 0.14471918022004823, 0.014973297901263985 };
    sig_chk_vec("LeastSquaresFilterKernel[{\"Lowpass\", 1.}, 7]", lp7, 7, 1e-15);
    double hp6[] = { 0.05112411444395646, -0.42388160122575275, 0.3314079951141686, 0.3314079951141686,
                     -0.42388160122575275, 0.05112411444395646 };
    sig_chk_vec("LeastSquaresFilterKernel[{\"Highpass\", 1.}, 6]", hp6, 6, 1e-15);
    double bp7[] = { -0.04462020304449308, -0.26516803829258595, 0.021589827038932686, 0.3183098861837907,
                     0.021589827038932686, -0.26516803829258595, -0.04462020304449308 };
    sig_chk_vec("LeastSquaresFilterKernel[{\"Bandpass\", {1., 2.}}, 7]", bp7, 7, 1e-15);
    double bs5[] = { 0.26516803829258595, -0.021589827038932686, 0.6816901138162093, -0.021589827038932686,
                     0.26516803829258595 };
    sig_chk_vec("LeastSquaresFilterKernel[{\"Bandstop\", {1., 2.}}, 5]", bs5, 5, 1e-15);
    double eq[] = { -0.08673209840735185, 0.05459087156556393, 0.1686362043653336, 0.2863830815369,
                    0.3361917880840401, 0.2863830815369, 0.1686362043653336, 0.05459087156556393, -0.08673209840735185 };
    sig_chk_vec("EquirippleFilterKernel[{{{0., 0.8}, {1.2, Pi}}, {1, 0}}, 9]", eq, 9, 1e-13);
    double eqw[] = { 0.011110436027331805, 0.10436750641315151, 0.19122461723263934, 0.2789951210828933,
                     0.31355964756450283, 0.2789951210828933, 0.19122461723263934, 0.10436750641315151,
                     0.011110436027331805 };
    sig_chk_vec("EquirippleFilterKernel[{{{0., 0.8}, {1.2, Pi}}, {1, 0}, {1, 10}}, 9]", eqw, 9, 1e-13);
}

static void test_wl_filters(void) {
    /* the default length: 9 taps for wc = 1, capped at the data length (8: even) */
    double d8[] = { 1.1884316134273472, 1.6884316134273472, 2.515930843188853, 3.4968823731414425, 4.5,
                    5.503117626858557, 6.484069156811146, 7.311568386572652 };
    sig_chk_vec("LowpassFilter[" X8 ", 1.]", d8, 8, 1e-14);
    double d9[] = { 1.404248600829503, 2.0743194241866365, 2.9923385805888545, 3.994403912021924, 5.,
                    6.005596087978076, 7.007661419411145, 7.925680575813363, 8.595751399170496 };
    sig_chk_vec("LowpassFilter[{1., 2., 3., 4., 5., 6., 7., 8., 9.}, 1.]", d9, 9, 1e-14);
    double d5[] = { 1.2690411680312776, 2.0198296827014826, 2.9999999999999996, 3.980170317298517, 4.730958831968722 };
    sig_chk_vec("LowpassFilter[{1., 2., 3., 4., 5.}, 1.]", d5, 5, 1e-14);
    double e4[] = { 1.0362403899844286, 1.5362403899844286, 2.5, 3.5, 4.463759610015571 };
    sig_chk_vec("LowpassFilter[{1., 2., 3., 4., 5.}, 1., 4]", e4, 5, 1e-14);
    /* the default kernel for wc = 0.5 (13 taps), seen through a unit impulse */
    double k13[] = { 0.0007884797605114139, 0.006834949014081524, 0.027625311855969774, 0.06966629138577246,
                     0.12517878133136187, 0.1735252690502303, 0.19276183520414542, 0.17352526905023033,
                     0.12517878133136187, 0.06966629138577246, 0.027625311855969805, 0.006834949014081529,
                     0.0007884797605114139 };
    sig_chk_vec("Take[LowpassFilter[UnitVector[101, 51] 1., 0.5], {45, 57}]", k13, 13, 1e-14);
    double dir[] = { 1.4873752048284743, 2.1265641465497045, 3., 4., 5., 6., 6.873435853450295, 7.512624795171526 };
    sig_chk_vec("LowpassFilter[" X8 ", 1., 5, DirichletWindow]", dir, 8, 1e-14);
    double hp[] = { -0.7007322072674752, -0.431609807072478, -0.43033594027864497, -0.5737812537048594,
                    -0.7172265671310738, -0.8606718805572899, -0.859398013763456, -0.5902756135684581 };
    sig_chk_vec("HighpassFilter[" X8 ", 1., 5, DirichletWindow]", hp, 8, 1e-14);
    double bp[] = { -0.677592785869755, -0.6028611109396176, -0.5065396089705476, -0.6753861452940634,
                    -0.8442326816175791, -1.0130792179410952, -0.9167577159720248, -0.8420260410418874 };
    sig_chk_vec("BandpassFilter[" X8 ", {1., 2.}, 5, DirichletWindow]", bp, 8, 1e-14);
    double bs[] = { 1.677592785869755, 2.6028611109396174, 3.5065396089705474, 4.6753861452940635,
                    5.844232681617579, 7.013079217941095, 7.916757715972024, 8.842026041041887 };
    sig_chk_vec("BandstopFilter[" X8 ", {1., 2.}, 5, DirichletWindow]", bs, 8, 1e-14);
    double hp4[] = { 0.4009432269216726, 0.6198444752184111, 1.0576469718118884, 1.8249285257175178,
                     1.9701112346706473, 2.1521532132955814 };
    sig_chk_vec("HighpassFilter[" X6 ", 1., 4]", hp4, 6, 1e-14);
    double bs4[] = { 0.6189089166578995, 0.929688513080552, 1.551247705925857, 2.491537323756031,
                     2.7970163678038724, 3.1051456880391193 };
    sig_chk_vec("BandstopFilter[" X6 ", {1., 2.}, 4]", bs4, 6, 1e-14);
    /* padding */
    double pr[] = { 1.12766057633377, 2.0000000000000004, 3.0638302881668853, 4.808509135499346, 4.191490864500655, 5.744678847332462 };
    sig_chk_vec("LowpassFilter[" X6 ", 1., 3, Padding -> \"Reflected\"]", pr, 6, 1e-14);
    double pp[] = { 1.3829817290013091, 2.0000000000000004, 3.0638302881668853, 4.808509135499346, 4.191490864500655, 5.553187982831807 };
    sig_chk_vec("LowpassFilter[" X6 ", 1., 3, Padding -> \"Periodic\"]", pp, 6, 1e-14);
    double pc[] = { 1.6383028816688483, 2.0000000000000004, 3.0638302881668853, 4.808509135499346, 4.191490864500655, 6.127660576333771 };
    sig_chk_vec("LowpassFilter[" X6 ", 1., 3, Padding -> 10]", pc, 6, 1e-14);
    double pn[] = { 2.0000000000000004, 3.0638302881668853, 4.808509135499346, 4.191490864500655 };
    sig_chk_vec("LowpassFilter[" X6 ", 1., 3, Padding -> None]", pn, 4, 1e-14);
    double wl[] = { 1.2284779374071104, 2., 3.22847793740711, 4.314566187778669, 4.685433812221331, 5.543044125185779 };
    sig_chk_vec("LowpassFilter[" X6 ", 1., 3, {1, 2, 1}]", wl, 6, 1e-14);
    double sr[] = { 1.0714616456807227, 2., 3., 4., 5., 5.928538354319278 };
    sig_chk_vec("LowpassFilter[{1., 2., 3., 4., 5., 6.}, 1., 3, SampleRate -> 2]", sr, 6, 1e-14);
    sig_assert_true("LowpassFilter[" X6 ", 4.] == " X6);
    /* time x channels */
    double mc[] = { 1.1914908645006548, 2.0638302881668853, 3.063830288166886, 3.9361697118331165,
                    4.9361697118331165, 5.808509135499348 };
    sig_chk_vec("Flatten[LowpassFilter[{{1., 2.}, {3., 4.}, {5., 6.}}, 1., 3]]", mc, 6, 1e-14);
}

static void test_scipy(void) {
    sig_chk_vec("WindowedFilterKernel[{\"Lowpass\", 1.}, 31]", FW_LP, FW_LP_N, 1e-14);
    sig_chk_vec("WindowedFilterKernel[{\"Highpass\", 1.}, 31]", FW_HP, FW_HP_N, 1e-14);
    sig_chk_vec("WindowedFilterKernel[{\"Bandpass\", {1., 2.}}, 31]", FW_BP, FW_BP_N, 1e-14);
    sig_chk_vec("WindowedFilterKernel[{\"Bandstop\", {1., 2.}}, 31]", FW_BS, FW_BS_N, 1e-14);
    sig_chk_vec("WindowedFilterKernel[{\"Lowpass\", 0.7}, 30, {\"Kaiser\", 6.}]", FW_KAI, FW_KAI_N, 1e-14);
    sig_chk_vec("FrequencySamplingFilterKernel[{{0, 0.5 Pi, 0.8 Pi, Pi}, {1, 1, 0.3, 0}}, 33]", FW2, FW2_N, 1e-14);
    sig_chk_vec("FrequencySamplingFilterKernel[{{0, 0.4 Pi, 0.4 Pi, Pi}, {1, 1, 0, 0}}, 21, None]",
                FW2_STEP, FW2_STEP_N, 1e-13);
    sig_chk_vec("LeastSquaresFilterKernel[{{{0, 1.}, {1.4, 2.2}, {2.6, Pi}}, {1, 0, 0.5}, {1, 5, 2}}, 31]",
                FLS, FLS_N, 1e-12);
    sig_chk_vec("LeastSquaresFilterKernel[{{{0, 1.5}, {2., Pi}}, {{0, 1}, 0}}, 21]", FLS_SLOPE, FLS_SLOPE_N, 1e-12);
    sig_chk_vec("EquirippleFilterKernel[{{{0, 0.6}, {1., 1.8}, {2.2, Pi}}, {0, 1, 0}}, 41]", RZ_BP, RZ_BP_N, 1e-11);
    sig_chk_vec("EquirippleFilterKernel[{{{0, 1.}, {1.3, Pi}}, {1, 0}, {1, 20}}, 32]", RZ_W, RZ_W_N, 1e-11);
    sig_chk_vec(fmt("MinimumPhaseKernel[%s]", RZ41_SRC), MP_HOM, MP_HOM_N, 1e-10);
    /* the Hilbert method agrees with scipy only to ~1e-4: see firdesign.c */
    sig_chk_vec(fmt("MinimumPhaseKernel[%s, Method -> \"Hilbert\"]", FW41_SRC), MP_HIL, MP_HIL_N, 2e-3);
    sig_assert_true("Quiet[Head[FrequencySamplingFilterKernel[{{0, 1., Pi, Pi}, {1, 1, 0, 0}}, 9]]] === "
                    "FrequencySamplingFilterKernel");
}

static void test_surfaces(void) {
    const char* x[] = { "{1., 2., 0., -1., 3., 0.5, 4., -2., 1., 1., 0., 2., -3., 0.5, 2., 1., 0., 1., 2., 0.}" };
    sig_chk_surfaces("LowpassFilter[#, 1.] &", x, 1, "{v, _Real, 1}", "LowpassFilter[v, 1.]");
    sig_chk_surfaces("HighpassFilter[#, 1., 7] &", x, 1, "{v, _Real, 1}", "HighpassFilter[v, 1., 7]");
    sig_chk_surfaces("BandpassFilter[#, {1., 2.}] &", x, 1, "{v, _Real, 1}", "BandpassFilter[v, {1., 2.}]");
    sig_chk_surfaces("BandstopFilter[#, {1., 2.}, 9, HannWindow] &", x, 1, "{v, _Real, 1}",
                     "BandstopFilter[v, {1., 2.}, 9, HannWindow]");
    sig_chk_surfaces("MinimumPhaseKernel[#] &", x, 1, "{v, _Real, 1}", "MinimumPhaseKernel[v]");
}

static void test_leaks(void) {
    const char* cases[] = {
        "LowpassFilter[N[Range[50]], 0.3]", "BandstopFilter[N[Range[50]], {0.5, 1.}, 11, # &]",
        "EquirippleFilterKernel[{{{0, 0.6}, {1., 1.8}, {2.2, Pi}}, {0, 1, 0}}, 41]",
        "LeastSquaresFilterKernel[{{{0, 1.}, {1.4, Pi}}, {1, 0}}, 21]",
        "WindowedFilterKernel[{\"Bandpass\", {1., 2.}}, 31, {\"Kaiser\", 5.}]",
        "FrequencySamplingFilterKernel[{{0, 1., Pi}, {1, 0.5, 0}}, 9]",
        "MinimumPhaseKernel[EquirippleFilterKernel[{{{0., 0.8}, {1.2, Pi}}, {1, 0}}, 9]]",
        "Quiet[LowpassFilter[{1., 2.}, -1.]]",
    };
    for (size_t i = 0; i < sizeof cases / sizeof cases[0]; i++) {
        int64_t d = test_eval_live_delta(cases[i], 10);
        ASSERT_MSG(d == 0, "%s leaked %lld bytes", cases[i], (long long)d);
    }
}

int main(void) {
    symtab_init();
    core_init();
    TEST(test_wl_kernels);
    TEST(test_wl_filters);
    TEST(test_scipy);
    TEST(test_surfaces);
    TEST(test_leaks);
    printf("All signal FIR design tests passed.\n");
    return 0;
}
