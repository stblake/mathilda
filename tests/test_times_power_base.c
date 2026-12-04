/* test_times_power_base.c
 *
 * Times merges a factor with a power of that same factor when the factor is
 * itself a power, as the reference does: m^2 (m^2)^(-1 + D/2) is
 * (m^2)^(D/2) (FeynCalc's FCFeynmanParametrize-ID13).  The base grouping
 * keyed m^2 as (m, 2) and (m^2)^a as (m^2, a), so the two never met.  Only
 * exact equality merges.  An inexact zero absorbs symbolic factors
 * (0. d is 0.).  Expected values computed by the reference kernel.
 */

#include "test_utils.h"
#include "core.h"
#include "expr.h"
#include "eval.h"
#include "parse.h"
#include "symtab.h"

#include <stdio.h>

static void test_power_base_merge(void) {
    assert_eval_eq("m^2 (m^2)^(-1 + D/2)", "(m^2)^(1/2 D)", 0);
    assert_eval_eq("(m^2)^a m^2", "(m^2)^(1 + a)", 0);
    assert_eval_eq("Sqrt[m^2] m^2", "(m^2)^(3/2)", 0);
    assert_eval_eq("x^2 (x^2)^a (x^2)^b", "(x^2)^(1 + a + b)", 0);
    /* not the same base: no merge */
    assert_eval_eq("m^4 Sqrt[m^2]", "m^4 Sqrt[m^2]", 0);
    assert_eval_eq("x^2 (x^2)^a x", "x^3 (x^2)^a", 0);
    assert_eval_eq("m^2 m^3", "m^5", 0);
}

static void test_inexact_zero_absorbs(void) {
    assert_eval_eq("0. d", "0.0", 0);
    assert_eval_eq("0. (d y)", "0.0", 0);
    assert_eval_eq("0. Sin[x]", "0.0", 0);
    assert_eval_eq("Quiet[0. Infinity]", "Indeterminate", 0);
}

/* A product whose collected form exposes a new merge is not final: the
 * collector's own output (a^-1 a, from (a^-1)^(1/3) (a^-1)^(2/3) a) is
 * re-collected.  Exponents of one base add: (1/a)^(1/3) (1/a)^(2/3) = 1/a. */
static void test_collected_product_is_recollected(void) {
    assert_eval_eq("Times[-1, Power[Power[ca, -1], 1/3], Power[Power[ca, -1], 2/3], ca]", "-1", 0);
    assert_eval_eq("Power[Power[cb, -1], 1/2] Power[Power[cb, -1], 1/2] cb^2", "cb", 0);
    /* the folded coefficient and untouched factors: already final */
    assert_eval_eq("-1/(3 Pi)", "-1/(3 Pi)", 0);
    assert_eval_eq("FullForm[-1/(3 Pi)]", "Times[Rational[-1, 3], Power[Pi, -1]]", 0);
    assert_eval_eq("-Cos[6/5] Sin[6/5]^4", "-Cos[6/5] Sin[6/5]^4", 0);
    /* Sin[k Pi/2]/(k Pi): Sin = 1, 0, -1, 0 at k = 1..4 */
    assert_eval_eq("Table[Sin[Pi k/2]/(Pi k), {k, 4}]", "{1/Pi, 0, -1/(3 Pi), 0}", 0);
    assert_eval_eq("Table[1/(i + j - 1), {i, 3}, {j, 3}]",
                   "{{1, 1/2, 1/3}, {1/2, 1/3, 1/4}, {1/3, 1/4, 1/5}}", 0);
}

/* Exact powers with a machine-integer exponent (the fast path ahead of the
 * shape tests).  Values by hand: 3^40 = 12157665459056928801,
 * 5^40 = 9094947017729282379150390625, 2^70 = 1180591620717411303424. */
static void test_exact_integer_powers(void) {
    assert_eval_eq("(-3)^-3", "-1/27", 0);
    assert_eval_eq("(2/3)^-2", "9/4", 0);
    assert_eval_eq("(-2/3)^3", "-8/27", 0);
    assert_eval_eq("(-1)^-3", "-1", 0);
    assert_eval_eq("1^-5", "1", 0);
    assert_eval_eq("2^-70", "1/1180591620717411303424", 0);
    assert_eval_eq("(3/5)^40", "12157665459056928801/9094947017729282379150390625", 0);
    assert_eval_eq("(5/3)^-40", "12157665459056928801/9094947017729282379150390625", 0);
    /* a bignum Rational base: the reduction is skipped only for a coprime base */
    assert_eval_eq("(2^70/3)^2", "1393796574908163946345982392040522594123776/9", 0);
    assert_eval_eq("Quiet[0^-1]", "ComplexInfinity", 0);
    assert_eval_eq("Rational[6, 4]", "3/2", 0);
    assert_eval_eq("Rational[2^40 3, 2^35 9]", "32/3", 0);
}

/* Machine-integer comparisons, canonical order of calls with different heads
 * (alphabetical by head, case-blind), and trig ratio canonicalisation. */
static void test_compare_order_trig(void) {
    assert_eval_eq("{3 < 5, 5 == 5, 7 > 9, -4 <= -4, 2^62 > -2^62, 4 != 4}",
                   "{True, True, False, True, True, False}", 0);
    assert_eval_eq("Sort[{Sin[x], f[x], Cos[x], h[x, y], g[x], h[x]}]",
                   "{Cos[x], f[x], g[x], h[x], h[x, y], Sin[x]}", 0);
    assert_eval_eq("Tan[x] Cos[x]", "Sin[x]", 0);
    assert_eval_eq("Sin[x]^2 Csc[x]", "Sin[x]", 0);
    assert_eval_eq("Sec[x] Sin[x]", "Tan[x]", 0);
    assert_eval_eq("Cos[x] Sin[x]^3", "Cos[x] Sin[x]^3", 0);
    assert_eval_eq("Cosh[y]^2 Sinh[y]", "Cosh[y]^2 Sinh[y]", 0);
    assert_eval_eq("Sin[ArcSin[z]] + Cos[ArcCos[z]] + Sinh[ArcSinh[z]]", "3 z", 0);
}

/* A factor of a Times base comes out of a rational power only when it is
 * positive.  E^a with a symbolic exponent is positive only for real a: at
 * a = 3 I, I E^a is in the third quadrant, Sqrt[I E^a] = 1.31 - 1.51 I and
 * (-1)^(1/4) Sqrt[E^a] = -1.31 + 1.51 I.  Real-exponent powers of positive
 * constants still split. */
static void test_symbolic_exponent_power_is_not_positive(void) {
    assert_eval_eq("Sqrt[I E^a]", "Sqrt[I E^a]", 0);
    assert_eval_eq("Sqrt[-E^a]", "Sqrt[-E^a]", 0);
    assert_eval_eq("(I E^a)^(1/3)", "(I E^a)^(1/3)", 0);
    assert_eval_eq("Sqrt[(I/2) E^(-I x)]", "Sqrt[(1/2*I) E^(-I x)]", 0);
    /* a real exponent keeps the split */
    assert_eval_eq("Sqrt[-E^2]", "I E", 0);
    assert_eval_eq("Sqrt[I Pi]", "(-1)^(1/4) Sqrt[Pi]", 0);
}

/* An exact 0 is the power 0^1: it joins a power of 0 before it absorbs any
 * factor (0 0^(1 - a) was 0, wrong whenever Re[a] > 1, where 0^(1 - a) is
 * ComplexInfinity).  It then absorbs a factor finite wherever it is defined,
 * but not one that may be infinite: a numeric function of a power of 0 with
 * an undecided exponent, or of an infinity.  A non-numeric head is opaque. */
static void test_exact_zero_merges_zero_powers(void) {
    assert_eval_eq("0 0^(1 - a)", "0^(2 - a)", 0);
    assert_eval_eq("0 0^p", "0^(1 + p)", 0);
    assert_eval_eq("0^p 0^q", "0^(p + q)", 0);
    assert_eval_eq("0 0^p 0^q", "0^(1 + p + q)", 0);
    assert_eval_eq("0 0^(-1 + a)", "0^a", 0);
    assert_eval_eq("0 0^p f[x]", "0^(1 + p) f[x]", 0);
    assert_eval_eq("0/0^p", "0^(1 - p)", 0);
    assert_eval_eq("0 0^p Sin[0^q]", "0^(1 + p) Sin[0^q]", 0);
    /* absorbed: finite wherever defined, or opaque */
    assert_eval_eq("0 x", "0", 0);
    assert_eval_eq("0 x^p", "0", 0);
    assert_eval_eq("0 f[x]", "0", 0);
    assert_eval_eq("0 f[0^p]", "0", 0);
    assert_eval_eq("0 Sin[x] Log[y]", "0", 0);
    assert_eval_eq("0/x", "0", 0);
    /* kept: may be infinite */
    assert_eval_eq("0 Sin[0^p]", "0 Sin[0^p]", 0);
    assert_eval_eq("0 (x + 0^p)", "0 (0^p + x)", 0);
    assert_eval_eq("0 x^(0^p)", "0 x^0^p", 0);
    assert_eval_eq("0 Gamma[0^p]", "0 Gamma[0^p]", 0);
    assert_eval_eq("0 Exp[x Infinity]", "0 E^(x Infinity)", 0);
    /* an explicit infinity */
    assert_eval_eq("Quiet[0 Infinity]", "Indeterminate", 0);
    assert_eval_eq("Quiet[0 ComplexInfinity]", "Indeterminate", 0);
    assert_eval_eq("Quiet[0 DirectedInfinity[x]]", "Indeterminate", 0);
    /* an inexact zero absorbs every finite factor, as before */
    assert_eval_eq("0. 0^p", "0.0", 0);
    assert_eval_eq("0. (1 + 0^p)", "0.0", 0);
}

/* A power of an exact 0 with a numeric exponent is decided by the certified
 * sign of the exponent's real part. */
static void test_zero_power_numeric_exponent(void) {
    assert_eval_eq("0^(2 + I)", "0", 0);
    assert_eval_eq("0^(Pi - 3)", "0", 0);
    assert_eval_eq("0^(Sqrt[2] - 1)", "0", 0);
    assert_eval_eq("Quiet[0^(-2 + I)]", "ComplexInfinity", 0);
    assert_eval_eq("Quiet[0^(3 - Pi)]", "ComplexInfinity", 0);
    assert_eval_eq("Quiet[0^I]", "Indeterminate", 0);
    assert_eval_eq("Quiet[0 0^(-2 + I)]", "Indeterminate", 0);
    assert_eval_eq("0 0^(2 + I)", "0", 0);
}

/* Many integer factors go through a balanced product tree (v0.6993): same
 * value as the left fold, other factors untouched, 0 / 0. / Infinity /
 * Interval / complex factors keep their meaning. */
static void test_integer_product_tree(void) {
    assert_eval_eq("Times @@ Range[100] === 100!", "True", 0);
    assert_eval_eq("Times @@ Join[Range[70], {x, y}] === 70! x y", "True", 0);
    assert_eval_eq("Times @@ Join[Range[80], {0}]", "0", 0);
    assert_eval_eq("Times @@ Join[Range[100], {0.}] === 0.", "True", 0);
    assert_eval_eq("Times @@ Join[ConstantArray[2^70, 20], {I}] === 2^1400 I", "True", 0);
    assert_eval_eq("Times @@ Join[Range[-40, -1], Range[40], {x}] === (40!)^2 x", "True", 0);
    assert_eval_eq("Times @@ Join[Range[64], {Interval[{1, 2}]}] === Interval[{64!, 2 64!}]", "True", 0);
    assert_eval_eq("Times @@ Join[Range[64], {1/3}] === 64!/3", "True", 0);
    assert_eval_eq("SeedRandom[7]; With[{l = RandomInteger[{-2^200, 2^200}, 300]}, "
                   "Times @@ l === Fold[Times, 1, l]]", "True", 0);
}

int main(void) {
    symtab_init();
    core_init();
    TEST(test_exact_zero_merges_zero_powers);
    TEST(test_zero_power_numeric_exponent);
    TEST(test_power_base_merge);
    TEST(test_inexact_zero_absorbs);
    TEST(test_collected_product_is_recollected);
    TEST(test_exact_integer_powers);
    TEST(test_compare_order_trig);
    TEST(test_symbolic_exponent_power_is_not_positive);
    TEST(test_integer_product_tree);
    printf("All Times power-base tests passed.\n");
    return 0;
}
