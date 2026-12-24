/* Signal processing Phase 4: LTI models -- TransferFunctionModel,
 * StateSpaceModel and their algebra (forms and exact values), and the numerical heads FrequencyResponse, GroupDelay,
 * OutputResponse and ToDiscreteTimeModel's hold methods (scipy freqs, freqz,
 * group_delay, dlsim, cont2discrete). */
#include "test_signal_util.h"
#include <stdarg.h>

static char g_buf[65536];
static const char* fmt(const char* f, ...) {
    va_list ap;
    va_start(ap, f);
    vsnprintf(g_buf, sizeof g_buf, f, ap);
    va_end(ap);
    return g_buf;
}

#define TFC "TransferFunctionModel[(s + 2)/(s^2 + 3 s + 1), s]"
#define TFD "TransferFunctionModel[(0.2 z + 0.1)/(z^2 - 1.2 z + 0.5), z, SamplingPeriod -> 1]"
/* scipy's freqz / group_delay read b and a in powers of z^-1: this is their
 * (b, a) = ({0.2, 0.1}, {1, -1.2, 0.5}) */
#define TFD2 "TransferFunctionModel[(0.2 z^2 + 0.1 z)/(z^2 - 1.2 z + 0.5), z, SamplingPeriod -> 1]"

/* Forms and exact values. */
static void test_models(void) {
    sig_assert_true("TransferFunctionModel[1/(s + 1), s] === TransferFunctionModel[{{{1}}, 1 + s}, s]");
    sig_assert_true(TFC "[2] === {{4/11}}");
    sig_assert_true(TFC "[2.] === {{0.36363636363636365}}");
    sig_assert_true("TransferFunctionPoles[" TFC "] === {{{(-3 - Sqrt[5])/2, (-3 + Sqrt[5])/2}}}");
    sig_assert_true("TransferFunctionZeros[" TFC "] === {{{-2}}}");
    sig_assert_true("TransferFunctionModel[1/(z - 0.5), z, SamplingPeriod -> 1] === "
                    "TransferFunctionModel[{{{1}}, -0.5 + z}, z, SamplingPeriod -> 1]");
    sig_assert_true("StateSpaceModel[" TFC "] === "
                    "StateSpaceModel[{{{0, 1}, {-1, -3}}, {{0}, {1}}, {{2, 1}}, {{0}}}]");
    sig_assert_true("Together[TransferFunctionModel[StateSpaceModel[{{{0, 1}, {-2, -3}}, {{0}, {1}}, {{1, 0}}, {{0}}}]][s0]"
                    " - {{1/(2 + 3 s0 + s0^2)}}] === {{0}}");
    sig_assert_true("StateSpaceModel[{{{0, 1}, {-2, -3}}, {{0}, {1}}, {{1, 0}}}] === "
                    "StateSpaceModel[{{{0, 1}, {-2, -3}}, {{0}, {1}}, {{1, 0}}, {{0}}}]");
    sig_assert_true("StateSpaceModel[{{{0, 1}, {-2, -3}}, {{0}, {1}}, {{1, 0}}, {{0}}}][1] === {{1/6}}");
    sig_assert_true("ZeroPoleGain[" TFC "] === {{-2}, {(-3 - Sqrt[5])/2, (-3 + Sqrt[5])/2}, 1}");
    /* the exact bilinear transform: (10 (1 + z))/(10 (-19 + 21 z)) */
    sig_assert_true("Together[ToDiscreteTimeModel[TransferFunctionModel[1/(s + 1), s], 1/10, z][w] - "
                    "{{(1 + w)/(-19 + 21 w)}}] === {{0}}");
    sig_assert_true("ToContinuousTimeModel[ToDiscreteTimeModel[TransferFunctionModel[1/(s + 1), s], 1/10, z], s]"
                    " === TransferFunctionModel[{{{1}}, 1 + s}, s]");
    /* a MIMO matrix takes a common denominator */
    sig_assert_true("TransferFunctionModel[{{1/(s + 1), 1/s}}, s][2] === {{1/3, 1/2}}");
    /* OutputResponse of a discrete model */
    sig_assert_true("OutputResponse[TransferFunctionModel[1/(z - 0.5), z, SamplingPeriod -> 1], {1, 0, 0, 0}]"
                    " === {{0., 1., 0.5, 0.25}}");
    sig_assert_true("OutputResponse[TransferFunctionModel[z/(z - 0.5), z, SamplingPeriod -> 1], {1., 1., 1.}]"
                    " === {{1., 1.5, 1.75}}");
    sig_assert_true("RecurrenceFilter[TransferFunctionModel[1/(z - 0.5), z, SamplingPeriod -> 1], {1, 0, 0, 0}]"
                    " === {0., 1., 0.5, 0.25}");
    /* equal-length numerator and denominator: the coefficient pair packs into
     * one 2 x n array (declined before v0.7411) */
    sig_assert_true("FrequencyResponse[TransferFunctionModel[(z + 0.5)/(z - 0.25), z, SamplingPeriod -> 1], {0.}]"
                    " === {2. + 0. I}");
    /* symbolic arguments stay unevaluated */
    sig_assert_true("Head[FrequencyResponse[TransferFunctionModel[1/(s + a), s], {1.}]] === FrequencyResponse");
    sig_assert_true("Head[OutputResponse[" TFC ", {1., 2.}]] === OutputResponse");
}

/* scipy cont2discrete on (s + 2)/(s^2 + 3 s + 1), dt = 0.1. */
static void chk_c2d(const char* method, const double* num, const double* den) {
    /* compare H at two points of the unit circle: the forms differ by scaling */
    double re1, im1;
    double z1r = cos(0.7), z1i = sin(0.7);
    double nr = 0, ni = 0, dr = 0, di = 0, pr = 1, pi_ = 0;
    for (int k = 2; k >= 0; k--) {                  /* z^0 .. z^2 coefficients, descending lists */
        nr += num[k] * pr; ni += num[k] * pi_;
        dr += den[k] * pr; di += den[k] * pi_;
        double t = pr * z1r - pi_ * z1i; pi_ = pr * z1i + pi_ * z1r; pr = t;
    }
    double d2 = dr * dr + di * di;
    re1 = (nr * dr + ni * di) / d2; im1 = (ni * dr - nr * di) / d2;
    const char* e = fmt("Abs[First[First[ToDiscreteTimeModel[" TFC ", 0.1, z, Method -> \"%s\"]"
                        "[Exp[0.7 I]]]] - (%.17g + %.17g I)] < 1*^-13", method, re1, im1);
    sig_assert_true(e);
}

static void test_discretise(void) {
    double den[] = { 1., -1.7321860143612207, 0.7408182206817179 };
    double zoh[] = { 0., 0.09531353782083452, -0.0780491251798402 };
    double foh[] = { 0.04841267402400129, 0.0071923072046951, -0.03834056858770185 };
    double imp[] = { 0.09999999999999998, -0.08229678952261255, 0. };
    double bden[] = { 1., -1.7310195227765726, 0.7396963123644252 };
    double bil[] = { 0.04772234273318876, 0.00867678958785234, -0.03904555314533631 };
    chk_c2d("ZeroOrderHold", zoh, den);
    chk_c2d("FirstOrderHold", foh, den);
    chk_c2d("ImpulseInvariant", imp, den);
    chk_c2d("BilinearTransform", bil, bden);
    /* the state-space form keeps the hold exact */
    sig_assert_true("MatchQ[ToDiscreteTimeModel[StateSpaceModel[" TFC "], 0.1, Method -> \"ZeroOrderHold\"],"
                    " StateSpaceModel[_, SamplingPeriod -> 0.1]]");
}

static void test_numerics(void) {
    double fs[] = { 2., 0., 0.8, -0.9333333333333333, 0.3333333333333333, -0.6666666666666666,
                    0.07586206896551724, -0.28965517241379307 };
    sig_chk_cvec("FrequencyResponse[" TFC ", {0., 0.5, 1., 3.}]", fs, 4, 1e-15);
    double fz[] = { 1., 0., 0.44006483110018263, -0.8705604800976458, -0.03736163107474473, -0.28239648789308236,
                    0.0089895880430056, -0.11177255837591055, 0.03107737583052824, -0.04492334522298248 };
    sig_chk_cvec("FrequencyResponse[" TFD2 ", 5]", fz, 5, 1e-14);
    double gd[] = { 1.0000000000000004, 2.374743451967949, -0.00589237339536441, -0.5860331520463833,
                    -1.141387917795472 };
    sig_chk_vec("GroupDelay[" TFD2 ", 5]", gd, 5, 1e-13);
    double y[] = { 0., 0.2, 0.7400000000000001, 0.9880000000000001, 0.6156, 0.74472 };
    sig_chk_vec("First[OutputResponse[" TFD ", {1., 2., 0., -1., 3., 0.5}]]", y, 6, 1e-15);
    /* GroupDelay of the continuous 1/(s + 1) is 1/(1 + w^2) */
    double gc[] = { 1., 0.5, 0.2 };
    sig_chk_vec("GroupDelay[TransferFunctionModel[1/(s + 1), s], {0, 1, 2}]", gc, 3, 1e-15);
}

static void test_surfaces(void) {
    const char* w[] = { "{0., 0.25, 0.5, 1., 2., 3.}" };
    sig_chk_surfaces("FrequencyResponse[" TFD ", #] &", w, 1, "{v, _Real, 1}", "FrequencyResponse[" TFD ", v]");
    sig_chk_surfaces("GroupDelay[" TFD ", #] &", w, 1, "{v, _Real, 1}", "GroupDelay[" TFD ", v]");
    const char* u[] = { "{1., 2., 0., -1., 3., 0.5, 4., -2.}" };
    sig_chk_surfaces("OutputResponse[" TFD ", #] &", u, 1, "{v, _Real, 1}", "OutputResponse[" TFD ", v]");
    sig_chk_surfaces("RecurrenceFilter[" TFD ", #] &", u, 1, "{v, _Real, 1}", "RecurrenceFilter[" TFD ", v]");
    /* long enough for the default odd padding of 3 (order + 1) samples */
    const char* u16[] = { "{1., 2., 0., -1., 3., 0.5, 4., -2., 1., 1., 0., 2., -3., 0.5, 2., 1.}" };
    sig_chk_surfaces("ZeroPhaseFilter[" TFD ", #] &", u16, 1, "{v, _Real, 1}", "ZeroPhaseFilter[" TFD ", v]");
}

static void test_leaks(void) {
    const char* cases[] = {
        "TransferFunctionPoles[" TFC "]", "StateSpaceModel[" TFC "]",
        "ToDiscreteTimeModel[" TFC ", 0.1, z, Method -> \"FirstOrderHold\"]",
        "FrequencyResponse[" TFD ", 64]", "GroupDelay[" TFD ", 64]",
        "OutputResponse[" TFD ", N[Range[50]]]", TFC "[2.]",
    };
    for (size_t i = 0; i < sizeof cases / sizeof cases[0]; i++) {
        int64_t d = test_eval_live_delta(cases[i], 10);
        ASSERT_MSG(d == 0, "%s leaked %lld bytes", cases[i], (long long)d);
    }
}

/* Machine models in C, factor by factor (v0.7420): a repeated root stays
 * exact, and the answers agree with the package's on the expanded model. */
static void test_machine_factors(void) {
    /* the 8-fold zero at -1 of a discretised Butterworth design: sections
     * (1, 2, 1) exactly, as scipy's butter(..., output='sos') */
    sig_assert_true("Module[{s = First[ToSecondOrderSections[ToDiscreteTimeModel["
                    "ButterworthFilterModel[{8, 0.3}], 1]]]},"
                    " Length[s] == 4 && s[[2 ;; 4, 1 ;; 3]] === {{1., 2., 1.}, {1., 2., 1.}, {1., 2., 1.}}]");
    sig_assert_true("Union[First[ZeroPoleGain[ToDiscreteTimeModel[ButterworthFilterModel[{8, 0.3}], 1]]]] === {-1.}");
    /* the factored discrete model is the expanded one */
    sig_assert_true("Module[{d = ToDiscreteTimeModel[ButterworthFilterModel[{4, 0.5}], 1, z], e, w = N[Range[0, 9]] 0.3},"
                    " e = TransferFunctionModel[Expand[Numerator[d[z][[1, 1]]]]/Expand[Denominator[d[z][[1, 1]]]], z,"
                    " SamplingPeriod -> 1];"
                    " Max[Abs[FrequencyResponse[d, w] - FrequencyResponse[e, w]]] < 1*^-12]");
    /* the zero-pole-gain form discretised by the bilinear rule */
    sig_assert_true("Module[{m = TransferFunctionModel[{{{{-1.}}}, {{{-2., -3.}}}, {{2.}}}, s, \"ZeroPoleGain\"],"
                    " d, w = {0.1, 0.7, 2.}},"
                    " d = ToDiscreteTimeModel[m, 0.5, z];"
                    " Max[Abs[FrequencyResponse[d, w] - (2 ((4 (Exp[I w 0.5] - 1)/(Exp[I w 0.5] + 1)) + 1)/"
                    "(((4 (Exp[I w 0.5] - 1)/(Exp[I w 0.5] + 1)) + 2) ((4 (Exp[I w 0.5] - 1)/(Exp[I w 0.5] + 1)) + 3)))]] < 1*^-12]");
    /* a malformed zero-pole-gain model (lists not wrapped as matrices) stays
     * unevaluated rather than answering {} */
    sig_assert_true("Head[TransferFunctionPoles[TransferFunctionModel[{{{-1}}, {{-2, -3}}, {{4}}}, s, \"ZeroPoleGain\"]]]"
                    " === TransferFunctionPoles");
    /* poles of a machine model, by factor; an exact model keeps exact roots */
    sig_assert_true("Sort[First[First[TransferFunctionPoles[TransferFunctionModel[1/((s + 2.) (s^2 + 2. s + 5.)), s]]]]] == "
                    "Sort[{-2., -1. - 2. I, -1. + 2. I}]");
}

int main(void) {
    symtab_init();
    core_init();
    TEST(test_machine_factors);
    TEST(test_models);
    TEST(test_discretise);
    TEST(test_numerics);
    TEST(test_surfaces);
    TEST(test_leaks);
    printf("All signal LTI tests passed.\n");
    return 0;
}
