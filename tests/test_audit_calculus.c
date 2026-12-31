/* Builtin-audit regressions: calculus (review/issues/; tests/test_audit.h). */
#include "test_audit.h"

/* D#1: a number or numeric constant is not a differentiation variable. */
static void test_d_numeric_variable(void) {
    audit_chk("D#1", "Check[D[x^2, 2], fired, D::ivar]", "fired");
    audit_chk("D#1", "Quiet[D[x^2, 2]]", "D[x^2, 2]");
    audit_chk("D#1", "Quiet[D[Pi^x, Pi]]", "D[Pi^x, Pi]");
    audit_chk("D#1", "Quiet[D[x^2, I]]", "D[x^2, I]");
    audit_chk("D#1", "Quiet[D[x^2, x, 0]]", "D[x^2, x, 0]");
    audit_chk("D#1", "Quiet[D[x, 1.5]]", "D[x, 1.5]");
    audit_chk("D#1", "Quiet[D[x^2, {2, 1}]]", "D[x^2, {2, 1}]");
    /* ordinary specs unchanged */
    audit_chk("D#1", "D[x^2, {x, 0}]", "x^2");
    audit_chk("D#1", "D[x^2 y, x, y]", "2 x");
    audit_chk("D#1", "D[x^3, {x, 2}]", "6 x");
}

/* Dt#1: Constants -> {a} was read as a differentiation variable. */
static void test_dt_constants_option(void) {
    audit_chk("Dt#1", "Dt[x^2, x, Constants -> {a}]", "2 x");
    audit_chk("Dt#1", "Dt[a x^2, x, Constants -> {a}]", "2 a x");
    audit_chk("Dt#1", "Dt[a x, Constants -> a]", "a Dt[x]");
    audit_chk("Dt#1", "Dt[a x^2 + y, x, Constants -> {a}]", "2 a x + Dt[y, x]");
    audit_chk("Dt#1", "Dt[x^2 y, x]", "2 x y + x^2 Dt[y, x]");
}

/* Integrate#2: an indefinite variable among several specs. */
static void test_integrate_mixed_specs(void) {
    audit_true("Integrate#2", "PossibleZeroQ[Integrate[x, x, y] - x^2 y/2]");
    audit_true("Integrate#2", "PossibleZeroQ[D[Integrate[x, x, y], x, y] - x]");
    audit_true("Integrate#2", "PossibleZeroQ[Integrate[x y, {x, 0, 1}, y] - y^2/4]");
    audit_true("Integrate#2", "PossibleZeroQ[Integrate[x y, x, {y, 0, 2}] - x^2]");
    audit_true("Integrate#2", "PossibleZeroQ[D[Integrate[Sin[x] Cos[y], x, y], x, y] - Sin[x] Cos[y]]");
    audit_chk("Integrate#2", "Integrate[x y, {x, 0, 1}, {y, 0, 2}]", "1");
}

/* Residue#1: a logarithmic branch point has no residue. */
static void test_residue_branch_point(void) {
    audit_chk("Residue#1", "Residue[Log[z]/z, {z, 0}]", "Residue[Log[z]/z, {z, 0}]");
    audit_chk("Residue#1", "Residue[Log[z], {z, 0}]", "Residue[Log[z], {z, 0}]");
    audit_chk("Residue#1", "Residue[Log[z]/z^2, {z, 0}]", "Residue[Log[z]/z^2, {z, 0}]");
    audit_chk("Residue#1", "Residue[Log[1 + z]/z^2, {z, 0}]", "1");
    audit_chk("Residue#1", "Residue[Exp[z]/z^2, {z, 0}]", "1");
    audit_chk("Residue#1", "Residue[1/(z^2 + 1), {z, I}]", "-1/2*I");
}

/* LaplaceTransform#1: the transform integrates from 0-, so DiracDelta[t] counts in full. */
static void test_laplace_delta_origin(void) {
    audit_chk("LaplaceTransform#1", "LaplaceTransform[DiracDelta[t], t, s]", "1");
    audit_chk("LaplaceTransform#1", "LaplaceTransform[DiracDelta[2 t], t, s]", "1/2");
    audit_chk("LaplaceTransform#1", "LaplaceTransform[Cos[t] DiracDelta[t], t, s]", "1");
    audit_chk("LaplaceTransform#1", "LaplaceTransform[E^(3 t) DiracDelta[t], t, s]", "1");
    audit_true("LaplaceTransform#1",
               "PossibleZeroQ[LaplaceTransform[3 DiracDelta[t] + t, t, s] - (3 + 1/s^2)]");
    audit_chk("LaplaceTransform#1", "LaplaceTransform[DiracDelta[t - 2], t, s]", "E^(-2 s)");
}

/* Maximize#1: x == I has no real solution. */
static void test_maximize_complex_equality(void) {
    audit_chk("Maximize#1", "Check[Maximize[{-x^2, x == I}, x], fired, Maximize::infeas]", "fired");
    audit_chk("Maximize#1", "Quiet[Maximize[{-x^2, x == I}, x]]", "{-Infinity, {x -> Indeterminate}}");
    audit_chk("Maximize#1", "Quiet[Minimize[{x^2, x == I}, x]]", "{Infinity, {x -> Indeterminate}}");
    audit_chk("Maximize#1", "Maximize[{-x^2, x == 1}, x]", "{-1, {x -> 1}}");
    audit_chk("Maximize#1", "Minimize[{x^2 + y^2, x == 1}, {x, y}]", "{1, {x -> 1, y -> 0}}");
}

/* PolynomialQuotientRemainder#1: p == Q q + R must hold. */
static void test_pqr_nonpolynomial_terms(void) {
    audit_chk("PolynomialQuotientRemainder#1",
              "PolynomialQuotientRemainder[1/x + x^2, x + 1, x]", "{(1 - x + x^2)/x, 0}");  /* reference; issue #154 */
    audit_chk("PolynomialQuotientRemainder#1",
              "PolynomialQuotientRemainder[Sqrt[x] + x^2, x + 1, x]", "{-1 + x, 1 + Sqrt[x]}");
    audit_true("PolynomialQuotientRemainder#1",
               "Module[{qr = PolynomialQuotientRemainder[1/x + x^2, x + 1, x]}, "
               "PossibleZeroQ[qr[[1]] (x + 1) + qr[[2]] - (1/x + x^2)]]");
    audit_chk("PolynomialQuotientRemainder#1",
              "PolynomialQuotientRemainder[x^2 + 1, x + 1, x]", "{-1 + x, 2}");
    audit_chk("PolynomialQuotientRemainder#1",
              "PolynomialQuotientRemainder[a x^2 + 1, x + 1, x]", "{-a + a x, 1 + a}");
}

/* Wave 3 S12/S13: declared argument counts and option checks
 * (src/arity.h, src/arity_table.c).  The evaluator checks a call
 * against its head's declared arity before the C code runs and
 * prints argx/argr/argrx/argt(u)/argb(u)/argm(u), nonopt or optx;
 * the call stays unevaluated. */
static void test_wave3_arity_options(void) {
    audit_chk("SubresultantPolynomialRemainders#3", "Quiet[Check[SubresultantPolynomialRemainders[x^2 - 1, x + 1], fired, SubresultantPolynomialRemainders::argrx]]", "fired");
    audit_chk("SubresultantPolynomialRemainders#3", "Quiet[SubresultantPolynomialRemainders[x^2 - 1, x + 1]]", "SubresultantPolynomialRemainders[-1 + x^2, 1 + x]");
    audit_chk("Limit#3", "Quiet[Check[Limit[x^2, x -> 1, Foo -> 1], fired, Limit::optx]]", "fired");
    audit_chk("Limit#3", "Quiet[Limit[x^2, x -> 1, Foo -> 1]]", "Limit[x^2, x -> 1, Foo -> 1]");
    audit_chk("DSolve#2", "Quiet[Check[DSolve[y'[x] == y[x], y[x], x, Foo -> 1], fired, DSolve::optx]]", "fired");
    audit_chk("Maximize#4", "Quiet[Check[Maximize[-x^2 + 1, x, Foo -> 1], fired, Maximize::optx]]", "fired");
    audit_chk("Maximize#4", "Quiet[Maximize[-x^2 + 1, x, Foo -> 1]]", "Maximize[1 - x^2, x, Foo -> 1]");
    audit_chk("Limit#3", "Limit[x^2, x -> 1, Direction -> \"FromAbove\"]", "1");
}

/* ================================================================== */
/* Wave 3, shared fix S11: Indeterminate / infinity / pole values     */
/* (src/infinity_rules.c and the per-head rules it does not cover).   */
/* ================================================================== */

static void test_s11_special_values(void) {
    /* Cot#1: Cot at an inexact pole */
    audit_true("Cot#1", "Check[Cot[0.], \"m\"] === ComplexInfinity");
    audit_true("Cot#1", "Check[Cot[-0.], \"m\"] === ComplexInfinity");
    audit_true("Cot#1", "Check[Cot[Complex[0., 0.]], \"m\"] === ComplexInfinity");
    audit_true("Cot#1", "Abs[Cot[1.] - 0.6420926159343306] < 10.^-15");
    /* Exp#1: Exp along the imaginary axis / at ComplexInfinity has no limit */
    audit_true("Exp#1", "Exp[ComplexInfinity] === Indeterminate");
    audit_true("Exp#1", "Exp[I Infinity] === Indeterminate");
    audit_true("Exp#1", "N[Exp[Infinity I]] === Indeterminate");
    audit_true("Exp#1", "2^ComplexInfinity === Indeterminate");
    audit_true("Exp#1", "Exp[-Infinity] === 0");
    /* Log#1: Log of every infinity is Infinity */
    audit_true("Log#1", "Log[-Infinity] === Infinity");
    audit_true("Log#1", "Log[I Infinity] === Infinity");
    audit_true("Log#1", "Log[DirectedInfinity[1 + I]] === Infinity");
    /* Log#2: Log[0, 0] and Log[1, 1] are 0/0 forms */
    audit_true("Log#2", "Quiet[Log[0, 0]] === Indeterminate");
    audit_true("Log#2", "Quiet[Log[1, 1]] === Indeterminate");
    audit_true("Log#2", "Check[Log[1, 1], \"fired\"] === \"fired\"");
    audit_true("Log#2", "Log[2, 2] === 1");
    /* Csc#1: Csc at an inexact pole */
    audit_true("Csc#1", "Check[Csc[0.], \"m\"] === ComplexInfinity");
    audit_true("Csc#1", "Check[Csc[0. + 0. I], \"m\"] === ComplexInfinity");
    audit_true("Csc#1", "Check[Csc[0.`20], \"m\"] === ComplexInfinity");
    /* Csch#1: Csch at an inexact pole */
    audit_true("Csch#1", "Check[Csch[0.], \"m\"] === ComplexInfinity");
    audit_true("Csch#1", "Check[Csch[-0.], \"m\"] === ComplexInfinity");
    audit_true("Csch#1", "Check[Csch[0. + 0. I], \"m\"] === ComplexInfinity");
    /* Csch#2: Csch at an imaginary-axis pole */
    audit_true("Csch#2", "Csch[I Pi] === ComplexInfinity");
    audit_true("Csch#2", "Csch[2 I Pi] === ComplexInfinity");
    /* Csch#3: Csch[ComplexInfinity], Csch[Indeterminate] */
    audit_true("Csch#3", "Csch[ComplexInfinity] === Indeterminate");
    audit_true("Csch#3", "Csch[Indeterminate] === Indeterminate");
    /* FractionalPart#1: FractionalPart at the infinities ranges over the unit interval */
    audit_true("FractionalPart#1", "FractionalPart[Infinity] === Interval[{0, 1}]");
    audit_true("FractionalPart#1", "FractionalPart[-Infinity] === Interval[{-1, 0}]");
    audit_true("FractionalPart#1", "FractionalPart[ComplexInfinity] === Indeterminate");
    /* Sech#1: Sech[ComplexInfinity], Sech[Indeterminate] */
    audit_true("Sech#1", "Sech[ComplexInfinity] === Indeterminate");
    audit_true("Sech#1", "Sech[Indeterminate] === Indeterminate");
    audit_true("Sech#1", "Sech[Infinity] === 0");
    /* Cos#4: Cos at the infinities */
    audit_true("Cos#4", "Cos[Infinity] === Interval[{-1, 1}]");
    audit_true("Cos#4", "Cos[ComplexInfinity] === Indeterminate");
    audit_true("Cos#4", "Cos[Indeterminate] === Indeterminate");
    audit_true("Cos#4", "Cos[-Infinity] === Interval[{-1, 1}]");
    /* Cot#4: Cot[Indeterminate] */
    audit_true("Cot#4", "Cot[Indeterminate] === Indeterminate");
    /* Exp#2: Exp of DirectedInfinity[+-1] */
    audit_true("Exp#2", "Exp[DirectedInfinity[1]] === Infinity");
    audit_true("Exp#2", "Exp[DirectedInfinity[-1]] === 0");
    /* Log#5: Log[1, z] is ComplexInfinity */
    audit_true("Log#5", "Quiet[Log[1, 5]] === ComplexInfinity");
    audit_true("Log#5", "Check[Log[1, 5], \"fired\", Power::infy] === \"fired\"");
    /* Log#6: Log of an arbitrary-precision zero */
    audit_true("Log#6", "Check[Log[0``10], \"m\"] === Indeterminate");
    audit_true("Log#6", "Log[0.] === Indeterminate");
    audit_true("Log#6", "Log[0] === -Infinity");
    /* Sin#4: Sin at the infinities */
    audit_true("Sin#4", "Sin[Indeterminate] === Indeterminate");
    audit_true("Sin#4", "Sin[ComplexInfinity] === Indeterminate");
    audit_true("Sin#4", "Sin[Infinity] === Interval[{-1, 1}]");
    audit_true("Sin#4", "Sin[I Infinity] === DirectedInfinity[I]");
    /* Tan#4: Tan[Indeterminate] */
    audit_true("Tan#4", "Tan[Indeterminate] === Indeterminate");
    audit_true("Tan#4", "Tan[Infinity] === Indeterminate");
    /* ArcTan#3: ArcTan[0, 0] */
    audit_true("ArcTan#3", "Check[ArcTan[0, 0], \"fired\", ArcTan::indet] === \"fired\"");
    audit_true("ArcTan#3", "Quiet[ArcTan[0, 0]] === Indeterminate");
    audit_true("ArcTan#3", "ArcTan[0, 1] === Pi/2");
    /* ArcTan#4: two-argument ArcTan with an infinite coordinate */
    audit_true("ArcTan#4", "ArcTan[1, Infinity] === Pi/2");
    audit_true("ArcTan#4", "ArcTan[Infinity, 1] === 0");
    audit_true("ArcTan#4", "ArcTan[-3, -Infinity] === -Pi/2");
    /* Csc#3: Csc[Indeterminate], Csc[ComplexInfinity] */
    audit_true("Csc#3", "Csc[Indeterminate] === Indeterminate");
    audit_true("Csc#3", "Csc[ComplexInfinity] === Indeterminate");
    /* Sec#2: Sec[Indeterminate], Sec[ComplexInfinity] */
    audit_true("Sec#2", "Sec[Indeterminate] === Indeterminate");
    audit_true("Sec#2", "Sec[ComplexInfinity] === Indeterminate");
}

/* Wave 4 (G5): trig shifts and bigint multiples, Complex parts, Log of
 * exponentials, Derivative operators, Residue of constants, Limit of step
 * functions, Sum reflection / shadowing, GenerateConditions, two-argument
 * ArcTan, scalar Curl, DifferenceDelta orders, PDEClassify, Dt, Minimize. */
static void test_wave4_calculus(void) {
    /* Sin#2 / Cos#1 / Tan#2: shifts by multiples of Pi/2 */
    audit_chk("Sin#2", "Sin[Pi + x]", "-Sin[x]");
    audit_chk("Sin#2", "Sin[x + 2 Pi]", "Sin[x]");
    audit_chk("Sin#2", "Sin[x + Pi/2]", "Cos[x]");
    audit_chk("Sin#2", "Sin[x + Pi/3]", "Sin[1/3 Pi + x]");
    audit_chk("Cos#1", "Cos[x + Pi]", "-Cos[x]");
    audit_chk("Cos#1", "Cos[Pi/2 - x]", "Sin[x]");
    audit_chk("Tan#2", "Tan[x + Pi]", "Tan[x]");
    audit_chk("Tan#2", "Tan[x + Pi/2]", "-Cot[x]");
    audit_chk("Tan#2", "Tan[Pi - x]", "-Tan[x]");
    /* Sin#1 / Sec#1: bigint multiples of Pi */
    audit_chk("Sin#1", "Sin[10^30 Pi]", "0");
    audit_chk("Sin#1", "Sin[(10^30 + 1/2) Pi]", "1");
    audit_chk("Sec#1", "Sec[10^30 Pi]", "1");
    audit_chk("Sec#1", "Sec[(10^30 + 1) Pi]", "-1");
    /* Tan#1 reverted (2026-12 review, agent R): the reference kernel leaves
     * Tan at odd multiples of Pi/8 unevaluated, in canonical form, and so
     * ArcTan[-1 + Sqrt[2]] */
    audit_chk("Tan#1", "Tan[Pi/8]", "Tan[1/8 Pi]");
    audit_chk("Tan#1", "Tan[3 Pi/8]", "Cot[1/8 Pi]");
    audit_chk("Tan#1", "Cot[3 Pi/8]", "Tan[1/8 Pi]");
    audit_chk("Tan#1", "ArcTan[Cot[Pi/8]]", "3/8 Pi");
    /* Complex#2: symbolic parts are not a number */
    audit_chk("Complex#2", "NumberQ[Complex[a, b]]", "False");
    audit_chk("Complex#2", "Complex[a, b] - a", "-a + Complex[a, b]");
    audit_chk("Complex#2", "NumberQ[1 + I]", "True");
    /* Complex#3: complex parts */
    audit_chk("Complex#3", "Complex[1, Complex[0, 1]] == 0", "True");
    audit_chk("Complex#3", "Complex[Complex[1, 2], 3] - (1 + 5 I)", "0");
    /* Log#3: Log of an exponential on the principal strip */
    audit_chk("Log#3", "Log[Exp[I Pi/3]]", "(1/3*I) Pi");
    audit_chk("Log#3", "Log[E^(1 + I)]", "1 + I");
    audit_chk("Log#3", "Log[E^(-3 I)]", "-3*I");
    audit_chk("Log#3", "Log[E^(4 I)]", "Log[E^(4*I)]");
    /* Derivative#2 / #3 */
    audit_chk("Derivative#2", "Derivative[0][f]", "f");
    audit_chk("Derivative#2", "Derivative[0][Sin][x]", "Sin[x]");
    audit_chk("Derivative#2", "Derivative[0, 0][f]", "f");
    audit_chk("Derivative#3", "Derivative[1][Derivative[1][f]]", "Derivative[2][f]");
    audit_chk("Derivative#3", "Derivative[1, 0][Derivative[0, 1][g]]", "Derivative[1, 1][g]");
    /* Residue#2: a constant has residue 0 */
    audit_chk("Residue#2", "Residue[0, {z, 0}]", "0");
    audit_chk("Residue#2", "Residue[5, {z, 0}]", "0");
    audit_chk("Residue#2", "Residue[x, {z, 0}]", "0");
    /* Limit#1: one-sided limits of step functions at the jump */
    audit_chk("Limit#1", "Limit[UnitStep[x], x -> 0, Direction -> \"FromAbove\"]", "1");
    audit_chk("Limit#1", "Limit[UnitStep[x], x -> 0, Direction -> \"FromBelow\"]", "0");
    audit_chk("Limit#1", "Limit[Sign[x], x -> 0, Direction -> \"FromAbove\"]", "1");
    audit_chk("Limit#1", "Limit[HeavisideTheta[x], x -> 0, Direction -> \"FromBelow\"]", "0");
    /* Sum#3: lower bound -Infinity */
    audit_chk("Sum#3", "Sum[1/i^2, {i, -Infinity, -1}]", "1/6 Pi^2");
    /* Sum#2: the iterator's global value does not leak into a symbolic sum */
    audit_chk("Sum#2", "Block[{i = 5}, Sum[i, {i, n}]]", "1/2 n (1 + n)");
    audit_chk("Sum#2", "Block[{i = 5}, Sum[1/i^2, {i, 1, Infinity}]]", "1/6 Pi^2");
    /* Integrate#3: GenerateConditions */
    audit_chk("Integrate#3", "Integrate[E^(-a x), {x, 0, Infinity}, GenerateConditions -> False]", "1/a");
    audit_chk("Integrate#3", "Integrate[1/x, x, GenerateConditions -> False]", "Log[x]");
    /* ArcTan#1: two-argument ArcTan beyond machine integers */
    audit_chk("ArcTan#1", "ArcTan[1/2, 1/2]", "1/4 Pi");
    audit_chk("ArcTan#1", "ArcTan[-1/2, 0]", "Pi");
    audit_chk("ArcTan#1", "ArcTan[2^70, 2^70]", "1/4 Pi");
    audit_chk("ArcTan#1", "ArcTan[Pi, 0]", "0");
    audit_chk("ArcTan#1", "ArcTan[1, -Sqrt[3]]", "-1/3 Pi");
    audit_chk("ArcTan#1", "ArcTan[Sqrt[3], 1]", "1/6 Pi");
    /* Curl#1: curl of a scalar field */
    audit_chk("Curl#1", "Curl[x^2 y, {x, y}]", "{x^2, -2 x y}");
    audit_chk("Curl#1", "Curl[x y z, {x, y, z}]", "{{0, x y, -x z}, {-x y, 0, y z}, {x z, -y z, 0}}");
    /* DifferenceDelta#1: n-th difference */
    audit_chk("DifferenceDelta#1", "DifferenceDelta[i^3, {i, 2}]", "6 + 6 i");
    /* PDEClassify#1 / #2 */
    audit_chk("PDEClassify#1", "Head[PDEClassify[D[u[x, y], {x, 4}] + D[u[x, y], {y, 2}] == 0, u, {x, y}]]", "PDEClassify");
    audit_chk("PDEClassify#1", "Head[PDEClassify[D[u[x, y], {x, 2}] == D[u[x, y], {y, 2}] + D[u[x, y], {x, 3}], u, {x, y}]]", "PDEClassify");
    audit_chk("PDEClassify#2", "PDEClassify[D[u[x, y], {x, 2}] + D[u[x, y], {y, 2}] == 0, u, {y, x}]", "\"Elliptic\"");
    audit_chk("PDEClassify#2", "PDEClassify[D[u[x, t], t] == D[u[x, t], {x, 2}], u, {t, x}]", "\"Parabolic\"");
    /* Dt#2 / #3 / #4 */
    audit_chk("Dt#2", "Check[Dt[x, 1], fired, Dt::ivar]", "fired");
    audit_chk("Dt#2", "Quiet[Dt[x, 1]]", "Dt[x, 1]");
    audit_chk("Dt#3", "Dt[x^2, f[x]]", "2 x Dt[x, f[x]]");
    audit_chk("Dt#4", "Dt[y, {x, 2}]", "Dt[y, {x, 2}]");
    audit_chk("Dt#4", "Dt[x y, {x, 2}]", "2 Dt[y, x] + x Dt[y, {x, 2}]");
    /* Minimize#1-3 */
    audit_chk("Minimize#1", "Minimize[{x^2}, x]", "{0, {x -> 0}}");
    audit_chk("Minimize#2", "Minimize[{x^2, True}, x]", "{0, {x -> 0}}");
    audit_chk("Minimize#3", "Check[Minimize[{x^2, False}, x], fired, Minimize::infeas]", "fired");
    audit_chk("Minimize#3", "Quiet[Minimize[{x^2, False}, x]]", "{Infinity, {x -> Indeterminate}}");
    /* SubresultantPolynomialRemainders#1: non-polynomial arguments */
    audit_chk("SubresultantPolynomialRemainders#1", "Check[SubresultantPolynomialRemainders[x^2 + 1/x, x + 1, x], fired, SubresultantPolynomialRemainders::npoly]", "fired");
    audit_chk("SubresultantPolynomialRemainders#1", "Quiet[SubresultantPolynomialRemainders[{x^2 - 1}, x + 1, x]]", "SubresultantPolynomialRemainders[{-1 + x^2}, 1 + x, x]");
    /* FindRoot#1: variable specs as separate arguments */
    audit_chk("FindRoot#1", "FindRoot[{x + y == 3, x - y == 1}, {x, 0}, {y, 0}]", "{x -> 2.0, y -> 1.0}");
}







/* ---- Wave 5 G5 BEGIN (calculus-solve audit fixes) ---- */
static void test_wave5_g5(void) {
    audit_chk("Csch#4", "StringContainsQ[ToString[Information[Csch]], \"hyperbolic cosecant\"]", "True");
    audit_chk("Sech#2", "StringContainsQ[ToString[Information[Sech]], \"hyperbolic secant\"]", "True");
    audit_chk("Log#7", "StringContainsQ[ToString[Information[Log]], \"Log[E^x] stays\"]", "True");
    audit_chk("Log#7", "Log[E^x]", "Log[E^x]");
    audit_chk("D#2", "D[x^2, {x, 10^30}]", "0");
    audit_chk("D#2", "Quiet[Check[D[x^2, {x, 10^30}], fired, D::dvar]]", "0");
    audit_chk("D#4", "D[x^2]", "x^2");
    audit_chk("Exp#3", "Exp[Log[2] + Log[3]]", "6");
    audit_chk("Exp#3", "Exp[2 + Log[3]]", "3 E^2");
    audit_chk("Log#4", "{Log[1/2], Log[1/8], Log[2/3]}", "{-Log[2], -Log[8], Log[2/3]}");
    audit_chk("Integrate#6", "Integrate[Floor[x], {x, 0, 3}]", "3");
    audit_chk("Integrate#6", "Integrate[x Floor[x], {x, 0, 3}]", "13/2");
    audit_chk("Integrate#7", "Block[{$MessageList = {}}, Integrate[x^2, {x, -Infinity, Infinity}]; Length[$MessageList]]", "1");
    audit_chk("Limit#2", "Limit[Fibonacci[n+1]/Fibonacci[n], n -> Infinity]", "GoldenRatio");
    audit_chk("Product#2", "Check[Product[x], fired, Product::argmu]", "fired");
    audit_chk("Product#2", "Check[Product[i, 3], fired, Product::itform]", "fired");
    audit_chk("Product#2", "Check[Product[i, {}], fired, Product::itform]", "fired");
    audit_chk("Product#2", "Quiet[Product[i, {}]]", "Product[i, {}]");
    audit_chk("Sum#4", "{Sum[1/i, {i, 1, n}], Sum[1/i^2, {i, 1, n}], Sum[1/(i + 1), {i, 0, n}]}", "{HarmonicNumber[n], HarmonicNumber[n, 2], HarmonicNumber[1 + n]}");
    audit_chk("Derivative#4", "Derivative[17][Sin][x]", "Cos[x]");
    audit_chk("Derivative#5", "Attributes[Derivative]", "{NHoldAll}");
    audit_chk("Residue#3", "Check[Residue[z^2/(z - 1), {z, Infinity}], fired]", "-1");
    audit_chk("Residue#3", "Residue[1/z, {z, Infinity}]", "-1");
    audit_chk("Residue#4", "{Residue[1.0/z, {z, 0}], Residue[2.5/z, {z, 0}]}", "{1.0, 2.5}");
    audit_chk("ArcTan#2", "{ArcTan[1, 2], ArcTan[-1, 2]}", "{ArcTan[2], Pi - ArcTan[2]}");
    /* ArcTan#5 reverted with Tan#1: the reference leaves these unevaluated */
    audit_true("ArcTan#5", "FreeQ[{ArcTan[Sqrt[2] - 1], ArcTan[1 - Sqrt[2]], ArcTan[1 + Sqrt[2]]}, Pi]");
    audit_chk("Csch#5", "{Csch[ArcSinh[x]], Csch[ArcCosh[x]], Csch[ArcTanh[x]]}", "{1/x, 1/(Sqrt[-1 + x] Sqrt[1 + x]), Sqrt[1 - x^2]/x}");
    audit_chk("DifferenceDelta#3", "DifferenceDelta[i^2 j^2, i, j]", "1 + 2 i + 2 j + 4 i j");
    audit_chk("Grad#2", "Grad[{x^2, y}, {x, y}, \"Cartesian\"]", "{{2 x, 0}, {0, 1}}");
    audit_chk("Grad#3", "{Grad[x y, {x, y}, {\"Polar\", \"Euclidean\"}], Grad[x y, {x, y}, {\"Cartesian\", \"Euclidean\"}]}", "{{y, 1}, {y, x}}");
    audit_chk("InterpolatingFunction#2", "Attributes[InterpolatingFunction]", "{HoldAll, NHoldAll, Protected}");
    audit_chk("LaplaceTransform#5", "{LaplaceTransform[2 f[t], t, s], LaplaceTransform[a f[t] + b, t, s]}", "{2 LaplaceTransform[f[t], t, s], b/s + a LaplaceTransform[f[t], t, s]}");
    audit_chk("LaplaceTransform#6", "{LaplaceTransform[t^2, t, 3], LaplaceTransform[E^(-t), t, 0]}", "{2/27, 1}");
    audit_chk("LaplaceTransform#7", "Check[LaplaceTransform[Integrate[f[u], {u, 0, t}], t, s], fired]", "LaplaceTransform[f[t], t, s]/s");
    audit_chk("Laplacian#1", "Check[Laplacian[x y z, {{x, y, z}}], fired, Laplacian::ivar]", "fired");
    audit_chk("Laplacian#1", "Quiet[Laplacian[x y z, {{x, y, z}}]]", "Laplacian[x y z, {{x, y, z}}]");
    audit_chk("Maximize#5", "Check[Maximize[-x^2, 3], fired, Maximize::ivar]", "fired");
    audit_chk("Minimize#5", "Check[Minimize[x^2, 3], fired, Minimize::ivar]", "fired");
    audit_chk("PolynomialQuotientRemainder#3", "PolynomialQuotientRemainder[x^2 + 1, x + 1, x, Modulus -> 1000000000000000000000007]", "{1000000000000000000000006 + x, 2}");
    audit_chk("RootSum#3", "RootSum[Function[{t}, t^2 - 2], Function[{t}, 1/(x - t)]]", "(2 x)/(-2 + x^2)");
    audit_chk("Sech#3", "{Sech[ArcCosh[x]], Sech[ArcSinh[x]], Sech[ArcTanh[x]]}", "{1/x, 1/Sqrt[1 + x^2], Sqrt[1 - x^2]}");
    audit_chk("Sech#4", "Sech[Log[2]]", "4/5");
    audit_chk("Sech#5", "Sech[2 + I Pi]", "-Sech[2]");
    audit_chk("SubresultantPolynomialRemainders#2", "SubresultantPolynomialRemainders[x^3 + x + 1, 3 x^2 + 1, x, Modulus -> 5]", "{1 + x + x^3, 1 + 3 x^2, 3 + 2 x, 1}");
    audit_chk("FindRoot#2", "Check[FindRoot[x^2 - 2, {x, 0}], fired, FindRoot::jsing]", "fired");
    audit_chk("FindRoot#2", "Quiet[FindRoot[x^2 - 2, {x, 0}]]", "{x -> 0.0}");
    audit_chk("FindRoot#3", "Check[FindRoot[{x^2 - 2, x^2 - 3}, {x, 1}], fired, FindRoot::systno]", "fired");
    audit_chk("FindRoot#3", "Quiet[FindRoot[{x^2 - 2, x^2 - 3}, {x, 1}]]", "FindRoot[{x^2 - 2, x^2 - 3}, {x, 1}]");
}
/* ---- Wave 5 G5 END ---- */

/* ---- Wave 6 G3 BEGIN ---- */
static void test_wave6_g3(void) {
    audit_chk("D#3", "D[x^2 + c, {x, n}]", "x^(2 - n) FactorialPower[2, n] + c KroneckerDelta[n]");
    audit_chk("D#3", "D[x^2 + c, {x, n}] /. n -> 0", "c + x^2");
    audit_chk("D#3", "D[c, {x, n}] /. n -> 3", "0");
    audit_chk("InterpolatingFunction#1", "Module[{q = Interpolation[{{0,1},{1,2},{2,5}}]}, ToExpression[ToString[InputForm[q]]][0.5]]", "1.25");
    audit_chk("InterpolatingFunction#1", "Module[{q = Interpolation[{{0.,1.},{1.,2.},{2.,5.},{3.,1.}}]}, ToExpression[ToString[InputForm[q]]][0.5] == q[0.5]]", "True");
    audit_chk("InterpolatingFunction#1", "ToString[Interpolation[{{0,1},{1,2},{2,5}}]] == \"InterpolatingFunction[{{0, 2}}, <>]\"", "True");
    audit_chk("Integrate#5", "Integrate[1/x, {x, a, b}]", "ConditionalExpression[-Log[a] + Log[b], a < 0 && b < 0 || a > 0 && b > 0]");
    audit_chk("Integrate#5", "Integrate[1/x, {x, 1, b}]", "ConditionalExpression[Log[b], b > 0]");
    audit_chk("Integrate#5", "Integrate[1/x^2, {x, a, b}]", "ConditionalExpression[1/a - 1/b, a < 0 && b < 0 || a > 0 && b > 0]");
    audit_chk("DSolve#1", "DSolve[y'[x] == 0.5 y[x], y[x], x]", "{{y[x] -> E^(0.5 x) C[1]}}");
    audit_chk("DSolve#1", "Block[{c}, Simplify[E^(0.5 x) c]]", "c E^(0.5 x)");
    audit_chk("DSolve#3", "DSolve[y'[x] == y[x], y[x], x, GeneratedParameters -> (K[#+1]&)]", "{{y[x] -> E^x K[2]}}");
    audit_chk("DSolve#4", "Module[{s = y[x] /. First[DSolve[y'[x] + y[x] == Sin[x], y[x], x]]}, {FreeQ[s, Complex], Simplify[s - (E^-x C[1] + 1/2 (-Cos[x] + Sin[x]))]}]", "{True, 0}");
    audit_chk("DSolve#4", "Integrate[E^x Sin[x], x]", "1/2 E^x (-Cos[x] + Sin[x])");
    audit_chk("Minimize#4", "Minimize[(x^2 + 3)/Sqrt[x^2 + 2], x]", "{3/Sqrt[2], {x -> 0}}");
    audit_chk("Maximize#2", "Maximize[Piecewise[{{x, x < 1}}, 2 - x], x]", "{1, {x -> 1}}");
    audit_chk("Maximize#2", "Maximize[Max[-x^2, -1], x]", "{0, {x -> 0}}");
}
/* ---- Wave 6 G3 END ---- */

/* Issue #181: a definite Integrate with a symbolic bound and no assumptions.
 * An elementary integrand splits at its real poles AND branch points (Log at
 * 0, a radicand's zeros), each gap integrated under an assumption placing the
 * bound there; a bound symbol that occurs in the integrand is rescaled to
 * [0, 1] and separated out of the radicals, an answer valid for every s. */
static void test_issue181_symbolic_bounds(void) {
    audit_chk("#181", "Integrate[Log[x], {x, 2, t}]", "ConditionalExpression[2 - t - 2 Log[2] + t Log[t], t > 0]");
    audit_chk("#181", "Integrate[Sqrt[s^2 - x^2], {x, 0, s}]", "1/4 Pi s Sqrt[s^2]");
    audit_chk("#181", "Integrate[Log[x], {x, 0, t}]", "ConditionalExpression[-t + t Log[t], t > 0]");
    audit_chk("#181", "Integrate[Log[x], {x, a, b}]", "ConditionalExpression[a - b - a Log[a] + b Log[b], a > 0 && b > 0]");
    audit_chk("#181", "Integrate[Sqrt[s^2 - x^2], {x, -s, s}]", "1/2 Pi s Sqrt[s^2]");
    audit_chk("#181", "Integrate[1/Sqrt[s^2 - x^2], {x, 0, s}]", "(Pi s)/(2 Sqrt[s^2])");
    audit_chk("#181", "Integrate[x Sqrt[s^2 - x^2], {x, 0, s}]", "1/3 (s^2)^(3/2)");
    /* the sample s = 2 past the branch point was reported as a divergence */
    audit_chk("#181", "Check[Integrate[Sqrt[1 - x^2], {x, 0, s}], fired, Integrate::idiv]", "ConditionalExpression[1/2 s Sqrt[1 - s^2] + 1/2 ArcSin[s], s > -1 && s < 1]");
    audit_chk("#181", "Integrate[Sqrt[1 - x^2], {x, 0, s}, Assumptions -> -1 < s < 1]", "1/2 s Sqrt[1 - s^2] + 1/2 ArcSin[s]");
    /* still unevaluated: a parameter outside the bounds, a head with poles */
    audit_chk("#181", "Integrate[Sqrt[a^2 - x^2], {x, 0, s}]", "Integrate[Sqrt[a^2 - x^2], {x, 0, s}]");
    audit_chk("#181", "Integrate[Tan[x], {x, 0, t}]", "Integrate[Tan[x], {x, 0, t}]");
}

/* Review 2 (H4): D[f, {x, n}] for a user order n stopped stepping n times:
 * an x-free iterate ends it (0), a repeating one ends it by its period, an
 * undefined function's Derivative takes the remaining orders at once, and a
 * sum distributes first. */
static void test_review2_high_order_d(void) {
    audit_chk("R2-H4", "D[x, {x, 10^10}]", "0");
    audit_chk("R2-H4", "D[x^3 + Sin[x], {x, 10^10}]", "Sin[x]");
    audit_chk("R2-H4", "D[Cos[x], {x, 10^10 + 3}]", "Sin[x]");
    audit_chk("R2-H4", "D[Exp[x], {x, 10^12}]", "E^x");
    audit_chk("R2-H4", "D[f[x], {x, 10^10}]", "Derivative[10000000000][f][x]");
    audit_chk("R2-H4", "D[3 f[x, y], {x, 10^10}]", "3 Derivative[10000000000, 0][f][x, y]");
    audit_chk("R2-H4", "D[f[x] + Sin[x], {x, 10^9 + 1}]", "Cos[x] + Derivative[1000000001][f][x]");
    audit_chk("R2-H4", "D[Derivative[9223372036854775807][f][x], {x, 2}]",
              "Derivative[9223372036854775809][f][x]");
    audit_chk("R2-H4", "D[x^5 + y, {x, 3}]", "60 x^2");
    audit_true("R2-H4", "D[Exp[2 x] Sin[x], {x, 30}] === Nest[D[#, x] &, Exp[2 x] Sin[x], 30]");
    audit_true("R2-H4", "D[f[x, x], {x, 4}] === Nest[D[#, x] &, f[x, x], 4]");
    audit_chk("R2-H4", "D[f[2 x], {x, 3}]", "8 Derivative[3][f][2 x]");
    /* a growing derivative still steps, interruptibly */
    audit_chk("R2-H4", "TimeConstrained[D[x f[x], {x, 10^7}], 1]", "$Aborted");
    /* the x-free shortcut is the plain partial D only */
    audit_chk("R2-H4", "Dt[x^2, {f[x], 1}]", "2 x Dt[x, f[x]]");
    audit_chk("R2-H4", "D[y, {x, 1}, NonConstants -> {y}]", "D[y, x, NonConstants -> {y}]");
}

/* review_2 (bug report of 2026-12-11), calculus. */
static void test_review2_calculus(void) {
    /* W1/W1b: a transcendental breakpoint (Log[3], Log[2]) is found, not
     * dropped because Solve spells the root family with 2 I Pi C[1]. */
    audit_true("W1", "Abs[N[Integrate[Abs[Exp[x] - 3], {x, 0, 2}]] - 2.98073] < 10^-4");
    audit_chk("W1", "Integrate[Abs[Exp[x] - 3], {x, 0, 2}]", "-11 + E^2 + 6 Log[3]");
    audit_chk("W1b", "Integrate[Sign[Exp[x] - 2], {x, 0, 2}]", "2 - 2 Log[2]");
    audit_chk("W1b", "Integrate[Boole[Exp[x] > 2], {x, 0, 2}]", "2 - Log[2]");
    audit_chk("W1b", "Integrate[HeavisideTheta[Exp[x] - 2], {x, 0, 2}]", "2 - Log[2]");
    audit_true("W1b", "Abs[N[Integrate[Max[Exp[x], 2], {x, 0, 2}]] - NIntegrate[Max[Exp[x], 2], {x, 0, 2}]] < 10^-6");
    audit_true("W1b", "Abs[N[Integrate[Min[Exp[x], 2], {x, 0, 2}]] - NIntegrate[Min[Exp[x], 2], {x, 0, 2}]] < 10^-6");
    audit_true("W1b", "Abs[N[Integrate[Sqrt[(Exp[x] - 2)^2], {x, 0, 2}]] - 3.16164] < 10^-4");
    /* W4: one-sided limits at a real jump of the head */
    audit_chk("W4", "Limit[ArcCot[x], x -> 0, Direction -> 1]", "-1/2 Pi");
    audit_chk("W4", "Limit[ArcCot[x], x -> 0, Direction -> -1]", "1/2 Pi");
    audit_chk("W4", "Limit[ArcCot[x], x -> 0]", "Indeterminate");
    audit_chk("W4", "Limit[ArcCoth[x], x -> 0, Direction -> \"FromBelow\"]", "(1/2*I) Pi");
    audit_chk("W4", "Limit[ArcTan[x - 1, x^2 - 1], x -> -1, Direction -> \"FromAbove\"]", "-Pi");
    audit_chk("W4", "Limit[Arg[x], x -> 0, Direction -> \"FromBelow\"]", "Pi");
    audit_chk("W4", "Limit[Arg[x], x -> 0, Direction -> \"FromAbove\"]", "0");
    audit_chk("W4", "Limit[ArcCsch[x], x -> 0, Direction -> \"FromBelow\"]", "-Infinity");
    audit_chk("W4", "Limit[ArcCsch[x], x -> 0]", "Indeterminate");
    audit_chk("W4", "Series[ArcCsch[x], {x, 0, 1}, Assumptions -> x < 0]", "(-Log[2] + Log[-x]) + O[x]^2");
    /* section 7: Direction -> Automatic is the default */
    audit_chk("Limit-Automatic", "Limit[1/x, x -> 0, Direction -> Automatic] === Limit[1/x, x -> 0]", "True");
    /* H7: no 2^depth rewrite of a nested unary head */
    audit_chk("H7", "Limit[Nest[Sin, x, 50], x -> 0]", "0");
    /* W5: never an unsatisfiable condition */
    audit_chk("W5", "Integrate[Cos[a x]/(1 + x^2), {x, -Infinity, Infinity}][[2]]", "Im[a] == 0");
    audit_true("W5", "FreeQ[Integrate[Cos[a x]/(1 + x^2), {x, 0, Infinity}], Im[a] < 0 && Im[a] > 0]");
    /* W6: the continuous real antiderivative of the triangle / sawtooth waves */
    audit_true("W6", "Module[{r = Integrate[ArcSin[Sin[x]], x]}, Max[Table[Abs[(r /. x -> p) - (r /. x -> 0.) - "
                     "NIntegrate[ArcSin[Sin[x]], {x, 0, p}]], {p, {-4.3, 1.2, 3.1, 4.6, 7.7}}]] < 10^-6]");
    audit_true("W6", "Module[{r = Integrate[ArcCos[Cos[2 x]], x]}, Max[Table[Abs[(r /. x -> p) - (r /. x -> 0.) - "
                     "NIntegrate[ArcCos[Cos[2 x]], {x, 0, p}]], {p, {-4.3, 1.2, 3.1, 4.6, 7.7}}]] < 10^-6]");
    audit_chk("W6", "Check[Integrate[ArcSin[Sin[x]], x]; ok, msg]", "ok");
    /* W7: no Taylor series at a branch switch */
    audit_chk("W7", "Quiet[Series[Piecewise[{{x, x > 0}}, 0], {x, 0, 3}]]",
              "Series[Piecewise[{{x, x > 0}}, 0], {x, 0, 3}]");
    audit_chk("W7", "Check[Series[Piecewise[{{x, x > 0}}, 0], {x, 0, 3}]; ok, msg]", "ok");
    audit_chk("W7", "Normal[Series[Piecewise[{{x^2, x > 1}}, x], {x, 0, 2}]]", "x");
    /* section 8: no stray DeleteDuplicates::normal */
    audit_chk("S8", "Check[Integrate[x/(1 + x^2), {x, 0, Infinity}], msg, DeleteDuplicates::normal]",
              "Integrate[x/(1 + x^2), {x, 0, Infinity}]");
    /* S1: King's averaging probe does not grind ahead of Newton-Leibniz */
    audit_true("S1", "Abs[N[Integrate[Cos[x]/(1 + Sin[x]^2), {x, 0, 1}]] - ArcTan[Sin[1.]]] < 10^-10");
    /* section 5 item 17: a numeric s outside the region of convergence */
    audit_chk("LaplaceTransform-ROC", "LaplaceTransform[1, t, -1]", "LaplaceTransform[1, t, -1]");
    audit_chk("LaplaceTransform-ROC", "LaplaceTransform[E^(3 t), t, 2]", "LaplaceTransform[E^(3 t), t, 2]");
    audit_chk("LaplaceTransform-ROC", "LaplaceTransform[E^(3 t), t, 4]", "1");
    audit_chk("LaplaceTransform-ROC", "LaplaceTransform[E^(-2 t), t, -1]", "1");
    audit_chk("LaplaceTransform-ROC", "LaplaceTransform[1/(1 + t^2), t, 0]", "1/2 Pi");
    audit_chk("LaplaceTransform-ROC", "LaplaceTransform[1, t, 2 a]", "1/(2 a)");
    /* log reduction keeps the sign of an eventually negative factor */
    audit_chk("Limit-logsign", "Limit[x Exp[-x], x -> -Infinity]", "-Infinity");
    audit_chk("Limit-logsign", "Limit[x^3 Exp[-x], x -> -Infinity]", "-Infinity");
    audit_chk("Limit-logsign", "Limit[x^2 Exp[-x], x -> -Infinity]", "Infinity");
    /* section 7: Abs/Sign/Max/Min indefinitely over a real variable only */
    audit_chk("Integrate-real-step", "Integrate[Abs[x], x, Assumptions -> Element[x, Reals]]",
              "-1/2 x^2 + x^2 UnitStep[x]");
    audit_chk("Integrate-real-step", "Integrate[Abs[x], x]", "Integrate[Abs[x], x]");
    audit_true("Integrate-real-step", "Module[{f = Max[x, 0] + 3 Min[2 x, 1 - x] + Sign[x - 1], r}, "
               "r = Integrate[f, x, Assumptions -> Element[x, Reals]]; Max[Table[Abs[(r /. x -> p) - "
               "(r /. x -> -3.) - NIntegrate[f, {x, -3, p}]], {p, {-2.5, -0.7, 0.3, 1.5, 4.}}]] < 10^-6]");
}


/* issue #167: operational rules for an unspecified function, around the held
 * LaplaceTransform[f[t], t, s].  Expected values are the reference's. */
static void lt_same(const char* id, const char* in, const char* out) {
    char buf[768];
    snprintf(buf, sizeof buf, "LaplaceTransform[%s, t, s] === (%s)", in, out);
    audit_true(id, buf);
}
static void lt_equal(const char* id, const char* in, const char* out) {
    char buf[768];
    snprintf(buf, sizeof buf, "PossibleZeroQ[LaplaceTransform[%s, t, s] - (%s)]", in, out);
    audit_true(id, buf);
}

static void test_laplace_operational(void) {
    const char* id = "LaplaceTransform-167";
    const char* FG = "LaplaceTransform[f[t], t, s] LaplaceTransform[g[t], t, s]";
    lt_same(id, "Integrate[f[u] g[t - u], {u, 0, t}]", FG);
    lt_same(id, "Integrate[f[t - u] g[u], {u, 0, t}]", FG);
    lt_same(id, "3 Integrate[f[u] g[t - u], {u, 0, t}]",
            "3 LaplaceTransform[f[t], t, s] LaplaceTransform[g[t], t, s]");
    lt_same(id, "Integrate[a f[x] g[t - x], {x, 0, t}]",
            "a LaplaceTransform[f[t], t, s] LaplaceTransform[g[t], t, s]");
    lt_same(id, "Integrate[Sin[u] f[t - u], {u, 0, t}]", "LaplaceTransform[f[t], t, s]/(1 + s^2)");
    lt_same(id, "Integrate[Exp[-(t - u)] f[u], {u, 0, t}]", "LaplaceTransform[f[t], t, s]/(1 + s)");
    lt_same(id, "Integrate[f[u] f[t - u], {u, 0, t}]", "LaplaceTransform[f[t], t, s]^2");
    lt_same(id, "Integrate[(t - u) f[u], {u, 0, t}]", "LaplaceTransform[f[t], t, s]/s^2");
    lt_same(id, "Integrate[f'[u] g[t - u], {u, 0, t}]",
            "(-f[0] + s LaplaceTransform[f[t], t, s]) LaplaceTransform[g[t], t, s]");
    lt_same(id, "t f[t]", "-D[LaplaceTransform[f[t], t, s], s]");
    lt_same(id, "t^2 f[t]", "D[LaplaceTransform[f[t], t, s], {s, 2}]");
    lt_same(id, "t f'[t]", "-(s D[LaplaceTransform[f[t], t, s], s]) - LaplaceTransform[f[t], t, s]");
    lt_same(id, "t^2 f'[t]",
            "2 D[LaplaceTransform[f[t], t, s], s] + s D[LaplaceTransform[f[t], t, s], {s, 2}]");
    lt_same(id, "E^(a t) f[t]", "LaplaceTransform[f[t], t, -a + s]");
    lt_same(id, "E^(a t) f'[t]", "-f[0] + (-a + s) LaplaceTransform[f[t], t, -a + s]");
    lt_same(id, "t E^(a t) f[t]", "-D[LaplaceTransform[f[t], t, -a + s], s]");
    lt_same(id, "f[t - 2] UnitStep[t - 2]", "LaplaceTransform[f[t], t, s]/E^(2 s)");
    lt_same(id, "E^(-t) f[t - 1] UnitStep[t - 1]", "E^(-1 - s) LaplaceTransform[f[t], t, 1 + s]");
    lt_same(id, "f[t - a] UnitStep[t - a]", "LaplaceTransform[f[t - a] UnitStep[t - a], t, s]");
    lt_same(id, "f[a t]", "LaplaceTransform[f[t], t, s/a]/a");
    lt_same(id, "f[t/3]", "3 LaplaceTransform[f[t], t, 3 s]");
    lt_same(id, "E^(-t) f[2 t]", "LaplaceTransform[f[t], t, (1 + s)/2]/2");
    lt_same(id, "f[t]/t", "Integrate[LaplaceTransform[f[t], t, K[1]], {K[1], s, Infinity}]");
    lt_same(id, "f''[t] + 3 f'[t] + 2 f[t]",
            "-(s f[0]) + 2 LaplaceTransform[f[t], t, s] + s^2 LaplaceTransform[f[t], t, s] + "
            "3 (-f[0] + s LaplaceTransform[f[t], t, s]) - f'[0]");
    lt_same(id, "Sin[t] f[t]", "LaplaceTransform[Sin[t] f[t], t, s]");
    /* a delayed step and a shifted angle, for known functions too */
    lt_same(id, "t UnitStep[t - 1]", "(s^-2 + s^-1)/E^s");
    lt_same(id, "t^2 UnitStep[t - 3]", "(2/s^3 + 6/s^2 + 9/s)/E^(3 s)");
    lt_same(id, "Sin[t] UnitStep[t - 1]", "(Cos[1] + s Sin[1])/(E^s (1 + s^2))");
    lt_same(id, "Sin[t] Sin[t + 1]", "(2 Cos[1] + s Sin[1])/(4 s + s^3)");
    lt_equal(id, "Cos[2 t - Pi/3]", "(2 Sqrt[3] + s)/(8 + 2 s^2)");
    audit_chk(id, "LaplaceTransform[f[t], t, s]", "LaplaceTransform[f[t], t, s]");
    /* f'(2 t): L = (s F(s/2)/2 - f(0))/2 -- with f = Sin, L[Cos[2 t]] */
    audit_true(id, "PossibleZeroQ[(LaplaceTransform[f'[2 t], t, s] /. f -> Sin) - s/(4 + s^2)]");
    /* the rules agree with the closed forms once f is known */
    audit_true(id, "PossibleZeroQ[(LaplaceTransform[Integrate[f[u] g[t - u], {u, 0, t}], t, s] /. "
                   "{f -> Cos, g -> Exp}) - s/((1 + s^2) (-1 + s))]");
    audit_true(id, "PossibleZeroQ[(LaplaceTransform[t E^(-2 t) f[t], t, s] /. f -> Sin) - "
                   "LaplaceTransform[t E^(-2 t) Sin[t], t, s]]");
}

/* issue #168: periodic and step functions through the periodic-function
 * formula and step sums.  lt_same: the reference's form; lt_equal: equal to
 * the reference's (or, where it stays unevaluated, the derived) value. */
static void test_laplace_periodic(void) {
    const char* id = "LaplaceTransform-168";
    lt_same(id, "t - Floor[t]", "(2 + s - s Coth[s/2])/(2 s^2)");
    lt_same(id, "Floor[t]", "1/((-1 + E^s) s)");
    lt_same(id, "Ceiling[t]", "E^s/((-1 + E^s) s)");
    lt_same(id, "Round[t]", "Csch[s/2]/(2 s)");
    lt_same(id, "Mod[t, 2]", "(1 + s - s Coth[s])/s^2");
    lt_same(id, "Floor[2 t]", "1/((-1 + E^(s/2)) s)");
    lt_same(id, "Floor[t/3]", "1/((-1 + E^(3 s)) s)");
    lt_same(id, "Floor[t]^2", "(1 + E^s)/((-1 + E^s)^2 s)");
    lt_same(id, "E^(-t) Floor[t]", "1/((-1 + E^(1 + s)) (1 + s))");
    lt_same(id, "t Floor[t]", "(-1 + E^s + E^s s)/((-1 + E^s)^2 s^2)");
    lt_same(id, "t^2 Floor[t]", "(2 - 4 E^s + 2 E^(2 s) - 2 E^s s + 2 E^(2 s) s + E^s s^2 + "
                                "E^(2 s) s^2)/((-1 + E^s)^3 s^3)");
    lt_same(id, "SawtoothWave[t]", "(2 + s - s Coth[s/2])/(2 s^2)");
    lt_same(id, "SawtoothWave[2 t]", "(4 + s - s Coth[s/4])/(2 s^2)");
    lt_same(id, "SquareWave[t]", "Tanh[s/4]/s");
    lt_same(id, "SquareWave[t/2]", "Tanh[s/2]/s");
    lt_same(id, "Abs[Sin[t]]", "Coth[Pi s/2]/(1 + s^2)");
    lt_same(id, "Abs[Sin[2 t]]", "2 Coth[Pi s/4]/(4 + s^2)");
    lt_same(id, "Abs[Sin[Pi t]]", "Pi Coth[s/2]/(Pi^2 + s^2)");
    lt_same(id, "E^(-t) Abs[Sin[t]]", "Coth[Pi (1 + s)/2]/(1 + (1 + s)^2)");
    lt_same(id, "Sign[Sin[t]]", "Tanh[Pi s/2]/s");
    lt_same(id, "Floor[t + 1/2]", "Csch[s/2]/(2 s)");
    lt_same(id, "Floor[Pi t]", "1/((-1 + E^(s/Pi)) s)");
    lt_same(id, "Ceiling[t] - Floor[t]", "1/s");
    lt_same(id, "Sin[Mod[t, 2 Pi]]", "1/(1 + s^2)");
    lt_same(id, "SquareWave[t] E^(-t)", "Tanh[(1 + s)/4]/(1 + s)");
    lt_same(id, "UnitStep[t - 1] Floor[t]", "1/((-1 + E^s) s)");
    lt_equal(id, "Mod[t, 1]", "(1 - s/(-1 + E^s))/s^2");
    lt_equal(id, "Mod[t, 1]^2", "(2 - (s (2 + s))/(-1 + E^s))/s^3");
    lt_equal(id, "TriangleWave[t]", "(4 - 4 Sech[s/4])/s^2");
    lt_equal(id, "TriangleWave[3 t]", "-12 (-1 + Sech[s/12])/s^2");
    lt_equal(id, "Abs[Cos[t]]", "(s + Csch[Pi s/2])/(1 + s^2)");
    lt_equal(id, "(-1)^Floor[t]", "(-1 + E^s)/((1 + E^s) s)");
    lt_equal(id, "Max[Sin[t], 0]", "1/(1 + s^2 - (1 + s^2)/E^(Pi s))");
    lt_equal(id, "UnitStep[Sin[t]]", "1/(s + s/E^(Pi s))");
    lt_equal(id, "Mod[t, 1] - 1/2", "-1/2 (2 + E^s (-2 + s) + s)/((-1 + E^s) s^2)");
    lt_equal(id, "Ceiling[2 t] - 2 Floor[t]", "(1 + 1/(1 + E^(s/2)))/s");
    lt_equal(id, "Mod[t, 1] E^(-2 t)", "(1 + (2 + s)/(1 - E^(2 + s)))/(2 + s)^2");
    /* beyond the reference, which leaves these unevaluated */
    lt_equal(id, "FractionalPart[t]", "(1 - s/(-1 + E^s))/s^2");
    lt_equal(id, "IntegerPart[t]", "1/((-1 + E^s) s)");
    lt_equal(id, "Floor[t] Sin[2 Pi t]", "2 Pi/((-1 + E^s) (4 Pi^2 + s^2))");
    lt_equal(id, "Sum[(-1)^k UnitStep[t - k], {k, 0, Infinity}]", "1/(s (1 + E^-s))");
    lt_equal(id, "Sum[UnitStep[t - 2 k] - UnitStep[t - 2 k - 1], {k, 0, Infinity}]",
             "1/(s (1 + E^-s))");
    audit_true(id, "PossibleZeroQ[LaplaceTransform[Mod[t, a], t, s, Assumptions -> a > 0] - "
                   "(1 - a s/(-1 + E^(a s)))/s^2]");
    /* left alone: no sign for a, incommensurable periods */
    audit_chk(id, "LaplaceTransform[Mod[t, a], t, s]", "LaplaceTransform[Mod[t, a], t, s]");
    audit_chk(id, "LaplaceTransform[Sin[t] Floor[t], t, s]", "LaplaceTransform[Floor[t] Sin[t], t, s]");
    /* a point inside the region, and the defining integral against it */
    audit_chk(id, "LaplaceTransform[Floor[t], t, 2]", "1/(2 (-1 + E^2))");
    audit_true(id, "Abs[N[LaplaceTransform[t - Floor[t], t, 3/2]] - "
                   "Sum[NIntegrate[(t - k) E^(-3/2 t), {t, k, k + 1}], {k, 0, 40}]] < 10^-8");
}

/* the defining integral, summed cell by cell over [j/2, (j + 1)/2] (every
 * breakpoint of the inputs below is a multiple of 1/2) up to t = 60 */
static void lt_num(const char* id, const char* f, const char* s0) {
    char buf[1024];
    snprintf(buf, sizeof buf, "Abs[N[LaplaceTransform[%s, t, s] /. s -> %s] - "
             "Quiet[Sum[NIntegrate[E^(-%s t) (%s), {t, j/2, (j + 1)/2}], {j, 0, 119}]]] < 10^-8",
             f, s0, s0, f);
    audit_true(id, buf);
}

/* issue #281: a periodic function of an affine Floor argument with a period
 * other than one -- t = k T + tau left the period index uncancelled inside
 * Sin[(2 k + tau)/2 - k], and the piece integrals came back in complex
 * exponentials */
static void test_laplace_periodic_affine(void) {
    const char* id = "LaplaceTransform-281";
    lt_equal(id, "Sin[t/2 - Floor[t/2]]",
             "2 (E^(2 s) - Cos[1] - 2 s Sin[1])/((-1 + E^(2 s)) (1 + 4 s^2))");
    lt_same(id, "Sin[t - Floor[t]]", "(E^s - Cos[1] - s Sin[1])/((-1 + E^s) (1 + s^2))");
    lt_same(id, "FractionalPart[2 t]", "(4 + s - s Coth[s/4])/(2 s^2)");
    lt_equal(id, "Mod[t, 3]", "(2 + 3 s - 3 s Coth[3 s/2])/(2 s^2)");
    lt_same(id, "Floor[(t + 1)/2]", "Csch[s]/(2 s)");
    audit_true(id, "PossibleZeroQ[LaplaceTransform[Sin[a (t - Floor[t])], t, s, Assumptions -> a > 0] - "
                   "(a E^s - a Cos[a] - s Sin[a])/((-1 + E^s) (a^2 + s^2))]");
    audit_true(id, "FreeQ[LaplaceTransform[Sin[t/2 - Floor[t/2]] Floor[t/2], t, s], Complex | LaplaceTransform]");
    const char* fs[] = {
        "Sin[t/2 - Floor[t/2]]", "(t/3 - Floor[t/3])^2", "Floor[t/2] Sin[Pi t]",
        "Sin[Pi t] (t - Floor[t])", "Cos[3 t/2 - 3 Floor[t/2]]",
        "Sin[t/2 - Floor[t/2]] Floor[t/2]", "Sin[t/2 - Floor[t/2]] + Cos[Pi t]",
        "E^(t/3 - Floor[t/3])", "Sin[(t + 1)/2 - Floor[(t + 1)/2]]",
        "Cos[2 t/3 - 2 Floor[t/3]] SquareWave[t/2]", "Sin[Mod[t, 3]]"};
    for (size_t i = 0; i < sizeof fs / sizeof fs[0]; i++) {
        lt_num(id, fs[i], "3/2");
        lt_num(id, fs[i], "5/2");
    }
}

int main(void) {
    audit_init();
    TEST(test_issue181_symbolic_bounds);
    TEST(test_d_numeric_variable);
    TEST(test_dt_constants_option);
    TEST(test_integrate_mixed_specs);
    TEST(test_residue_branch_point);
    TEST(test_laplace_delta_origin);
    TEST(test_maximize_complex_equality);
    TEST(test_pqr_nonpolynomial_terms);
    TEST(test_wave3_arity_options);
    TEST(test_s11_special_values);
    TEST(test_wave4_calculus);
    TEST(test_wave5_g5);
    TEST(test_wave6_g3);
    TEST(test_review2_high_order_d);
    TEST(test_review2_calculus);
    TEST(test_laplace_operational);
    TEST(test_laplace_periodic);
    TEST(test_laplace_periodic_affine);
    return audit_finish("audit_calculus");
}
