/* Signal processing Phase 1: rate changes -- Downsample, Upsample,
 * PolyphaseFilter (scipy upfirdn), RationalResample (scipy
 * resample_poly) and FourierResample (scipy resample). Numeric expectations
 * from tools/signal_oracle.py (signal_oracle_phase1.h). */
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

static void chk_str(const char* input, const char* want) {
    Expr* r = test_delist(sig_test_eval(input));
    char* s = expr_to_string(r);
    ASSERT_MSG(strcmp(s, want) == 0, "%s\n  expected: %s\n  actual:   %s", input, want, s);
    free(s);
    expr_free(r);
}

static void test_updown_semantics(void) {
    chk_str("Downsample[{1,2,3,4,5,6,7}, 3]", "{1, 4, 7}");
    chk_str("Downsample[{1,2,3,4,5,6,7}, 3, 2]", "{2, 5}");
    chk_str("Downsample[{{1,2,3},{4,5,6},{7,8,9}}, 2]", "{{1, 3}, {7, 9}}");
    chk_str("Downsample[{{1,2,3},{4,5,6},{7,8,9}}, {2, 1}]", "{{1, 2, 3}, {7, 8, 9}}");
    chk_str("Downsample[{{1,2,3},{4,5,6},{7,8,9}}, 2, 2]", "{{5}}");
    chk_str("Downsample[{{1,2,3},{4,5,6},{7,8,9}}, {2,2}, {2,1}]", "{{4, 6}}");
    chk_str("Downsample[{a, b, c, d}, 2]", "{a, c}");
    chk_str("Downsample[{1, 2, 3}, 5]", "{1}");
    chk_str("Upsample[{1,2,3}, 3]", "{1, 0, 0, 2, 0, 0, 3, 0, 0}");
    chk_str("Upsample[{1,2,3}, 3, 2]", "{0, 1, 0, 0, 2, 0, 0, 3, 0}");
    chk_str("Upsample[{{1,2},{3,4}}, 2]", "{{1, 0, 2, 0}, {0, 0, 0, 0}, {3, 0, 4, 0}, {0, 0, 0, 0}}");
    chk_str("Upsample[{{1,2},{3,4}}, {2,1}]", "{{1, 2}, {0, 0}, {3, 4}, {0, 0}}");
    chk_str("Upsample[{1., 2.}, 2]", "{1.0, 0.0, 2.0, 0.0}");
    chk_str("Upsample[{a, b}, 2]", "{a, 0, b, 0}");
    /* buffers of any dtype keep it: an int64 array stays exact */
    sig_assert_true("Downsample[NDArray[{1,2,3,4,5}, DataType -> \"int64\"], 2] === "
                    "NDArray[{1, 3, 5}, DataType -> \"int64\"]");
    sig_assert_true("Normal[Upsample[NDArray[{1,2}, DataType -> \"int64\"], 2]] === {1, 0, 2, 0}");
    sig_assert_true("PackedArrayQ[Upsample[ToPackedArray[{1., 2., 3.}], 2]]");
    test_mute_messages();
    chk_str("Downsample[{1, 2, 3}, 2, 4]", "Downsample[{1, 2, 3}, 2, 4]");
    chk_str("Downsample[{1, 2, 3}, 2, 0]", "Downsample[{1, 2, 3}, 2, 0]");
    chk_str("Upsample[{1, 2, 3}, 2, 3]", "Upsample[{1, 2, 3}, 2, 3]");
    chk_str("Downsample[{1, 2, 3}, -1]", "Downsample[{1, 2, 3}, -1]");
    const char* a1[] = { "{1., 2., 3., 4., 5., 6., 7.}" };
    sig_chk_surfaces("Downsample[#1, 3, 2] &", a1, 1, "{x, _Real, 1}", "Downsample[x, 3, 2]");
    sig_chk_surfaces("Upsample[#1, 2] &", a1, 1, "{x, _Real, 1}", "Upsample[x, 2]");
    const char* a1i[] = { "{1, 2, 3, 4, 5, 6, 7}" };
    sig_chk_surfaces("Downsample[#1, 2] &", a1i, 1, "{x, _Integer, 1}", "Downsample[x, 2]");
}

static void test_upfirdn(void) {
    sig_chk_vec(fmt("PolyphaseFilter[%s, %s, {2, 1}]", H6_SRC, X37_SRC), UFD_21, UFD_21_N, 1e-15);
    sig_chk_vec(fmt("PolyphaseFilter[%s, %s, {2, 3}]", H6_SRC, X37_SRC), UFD_23, UFD_23_N, 1e-15);
    sig_chk_vec(fmt("PolyphaseFilter[%s, %s, {1, 4}]", H6_SRC, X37_SRC), UFD_14, UFD_14_N, 1e-15);
    sig_chk_vec(fmt("PolyphaseFilter[%s, %s, {5, 3}]", H6_SRC, X37_SRC), UFD_53, UFD_53_N, 1e-15);
    test_mute_messages();
    chk_str("PolyphaseFilter[{1.}, {1., 2.}, {0, 1}]", "PolyphaseFilter[{1.0}, {1.0, 2.0}, {0, 1}]");
    const char* a2[] = { H6_SRC, X37_SRC };
    sig_chk_surfaces("PolyphaseFilter[#1, #2, {5, 3}] &", a2, 2,
                     "{h, _Real, 1}, {x, _Real, 1}", "PolyphaseFilter[h, x, {5, 3}]");
    /* a literal kernel mixing integers and reals compiles (a Real vector) */
    const char* a1[] = { X37_SRC };
    sig_chk_surfaces("PolyphaseFilter[{0.5, 1, 0.5}, #1, {2, 1}] &", a1, 1,
                     "{x, _Real, 1}", "PolyphaseFilter[{0.5, 1, 0.5}, x, {2, 1}]");
}

static void test_resample_poly(void) {
    sig_chk_vec(fmt("RationalResample[%s, {3, 2}]", X37_SRC), RP_32, RP_32_N, 1e-13);
    sig_chk_vec(fmt("RationalResample[%s, {1, 4}]", X64_SRC), RP_14, RP_14_N, 1e-13);
    sig_chk_vec(fmt("RationalResample[%s, {5, 1}]", X37_SRC), RP_51, RP_51_N, 1e-13);
    sig_chk_vec(fmt("RationalResample[%s, {6, 4}]", X37_SRC), RP_64, RP_64_N, 1e-13);
    const char* a1[] = { X37_SRC };
    sig_chk_surfaces("RationalResample[#1, {3, 2}] &", a1, 1, "{x, _Real, 1}", "RationalResample[x, {3, 2}]");
}

static void test_fourier_resample(void) {
    sig_chk_vec(fmt("FourierResample[%s, 50]", X37_SRC), RS_UP_E, RS_UP_E_N, 1e-13);
    sig_chk_vec(fmt("FourierResample[%s, 40]", X64_SRC), RS_DN_E, RS_DN_E_N, 1e-13);
    sig_chk_vec(fmt("FourierResample[%s, 33]", X64_SRC), RS_DN_O, RS_DN_O_N, 1e-13);
    sig_chk_vec(fmt("FourierResample[%s, 81]", X37_SRC), RS_UP_O, RS_UP_O_N, 1e-13);
    sig_chk_cvec(fmt("FourierResample[%s + I %s, 40]", X64_SRC, X64I_SRC), RS_C_DN, RS_C_DN_N, 1e-13);
    sig_chk_cvec(fmt("FourierResample[%s + I %s, 90]", X64_SRC, X64I_SRC), RS_C_UP, RS_C_UP_N, 1e-13);
    sig_chk_cvec(fmt("FourierResample[%s + I %s, 33]", X64_SRC, X64I_SRC), RS_C_DNO, RS_C_DNO_N, 1e-13);
    const char* a1[] = { X37_SRC };
    sig_chk_surfaces("FourierResample[#1, 50] &", a1, 1, "{x, _Real, 1}", "FourierResample[x, 50]");
    /* time x channels */
    sig_assert_true(fmt("With[{x = %s}, Transpose[FourierResample[Transpose[{x, -x}], 50]] == "
                        "{FourierResample[x, 50], -FourierResample[x, 50]}]", X37_SRC));
}

/* ArrayResample. */
static void test_array_resample(void) {
    sig_assert_true("ArrayResample[{1., 2., 3., 4.}, 7] == {1., 1.5, 2., 2.5, 3., 3.5, 4.}");
    sig_assert_true("ArrayResample[{1., 2., 3., 4.}, 3] == {1., 2.5, 4.}");
    sig_assert_true("ArrayResample[{1., 2., 3., 4.}, Scaled[2]] == {1., 1.5, 2., 2.5, 3., 3.5, 4.}");
    double c1[] = { 0.9999999999999999, 1.426442841485013, 1.9999999999999998, 2.4999999999999996,
                    2.9999999999999987, 3.5735571585149857, 3.9999999999999987 };
    sig_chk_vec("ArrayResample[{1., 2., 3., 4.}, 7, Resampling -> \"Cubic\"]", c1, 7, 1e-14);
    double c2[] = { 0.9999999999999997, 1.5557806183469447, 1.9999999999999996, 2.365381056766579,
                    2.9999999999999996, 3.982695154586735, 4. };
    sig_chk_vec("ArrayResample[{1., 2., 3., 4.}, 7, Resampling -> \"Cubic\", Padding -> 0]", c2, 7, 1e-14);
    double c3[] = { 1., 1.35, 2., 2.5, 3., 3.65, 4. };
    sig_chk_vec("ArrayResample[{1., 2., 3., 4.}, 7, Resampling -> \"Cubic\", Padding -> \"Reflected\"]", c3, 7, 1e-14);
    double c4[] = { 1., 1.125, 2., 2.5, 3., 3.875, 4. };
    sig_chk_vec("ArrayResample[{1., 2., 3., 4.}, 7, Resampling -> \"Cubic\", Padding -> \"Periodic\"]", c4, 7, 1e-14);
    double q1[] = { 1.0000000000000004, 1.4289321881345256, 2.000000000000001, 2.500000000000001,
                    3.000000000000001, 3.5710678118654764, 4.000000000000002 };
    sig_chk_vec("ArrayResample[{1., 2., 3., 4.}, {7}, Resampling -> \"Quadratic\"]", q1, 7, 1e-14);
    double e1[] = { 1., 0.5, -8.326672684688675e-17, -0.10048094716167104, 2.602085213965211e-17,
                    0.02692378864668408, -4.77048955893622e-18, -0.0072142074250652315,
                    1.3010426069826055e-18, 0.001933041053576839, -6.234162491791651e-19,
                    -0.000517956789242121, 8.131516293641284e-20 };
    sig_chk_vec("ArrayResample[{1., 0., 0., 0., 0., 0., 0.}, 13, Resampling -> \"Cubic\"]", e1, 13, 1e-14);
    sig_assert_true("ArrayResample[{0., 0., 0., 1., 0., 0., 0.}, 13, Resampling -> \"Nearest\"] == "
                    "{0., 0., 0., 0., 0., 0.5, 1., 0.5, 0., 0., 0., 0., 0.}");
    sig_assert_true("ArrayResample[{1., 4., 2.}, 4, Resampling -> \"Nearest\"] == {1., 4., 4., 2.}");
    sig_assert_true("ArrayResample[{1., 4., 2., 8.}, 3, Resampling -> \"Nearest\"] == {1., 3., 8.}");
    sig_assert_true("Max[Abs[ArrayResample[{{1., 2.}, {3., 5.}}, {3, 4}, Resampling -> \"Cubic\"] - "
                    "{{1., 1.3062203404604114, 1.6937796595395864, 2.}, "
                    "{2., 2.459330510690617, 3.0406694893093795, 3.5}, "
                    "{3., 3.6124406809208227, 4.387559319079173, 5.}}]] < 1*^-14");
    test_mute_messages();
    sig_assert_true("Check[ArrayResample[{1., 2., 3., 4.}, 1]; False, True]");
    sig_assert_true("Check[ArrayResample[{5.}, 3]; False, True]");
    const char* a1[] = { X37_SRC };
    sig_chk_surfaces("ArrayResample[#1, 50, Resampling -> \"Cubic\"] &", a1, 1, "{x, _Real, 1}",
                     "ArrayResample[x, 50, Resampling -> \"Cubic\"]");
}

static void test_leaks(void) {
    const char* cases[] = {
        "Downsample[{{1,2,3},{4,5,6},{7,8,9}}, {2,2}, {2,1}]",
        "Upsample[{{1.,2.},{3.,4.}}, 2]",
        "PolyphaseFilter[{1., 2., 1.}, {1., 0., 0., 2.}, {2, 3}]",
        "RationalResample[N[Range[30]], {3, 2}]",
        "FourierResample[N[Range[30]] + I, 47]",
        "ArrayResample[{{1., 2.}, {3., 5.}}, {3, 4}, Resampling -> \"Cubic\"]",
    };
    for (size_t i = 0; i < sizeof cases / sizeof cases[0]; i++) {
        int64_t d = test_eval_live_delta(cases[i], 10);
        ASSERT_MSG(d == 0, "%s leaked %lld bytes", cases[i], (long long)d);
    }
}

int main(void) {
    symtab_init();
    core_init();
    TEST(test_updown_semantics);
    TEST(test_upfirdn);
    TEST(test_resample_poly);
    TEST(test_fourier_resample);
    TEST(test_array_resample);
    TEST(test_leaks);
    printf("All signal resample tests passed.\n");
    return 0;
}
