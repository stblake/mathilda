/* test_trager_constants_form.c
 *
 * Trager's answer form over constant fields and composita, and the slow cases
 * of the completeness round (unreleased: Trager slow cases, Trager constants
 * form):
 *   - a memo keyed by a Root object hits (the canonicaliser leaves held
 *     arguments alone), which made the Trager reductions mod p over Root
 *     constants fast;
 *   - the minimal-field log part over I and radical constants
 *     (tragerOption["MinimalFieldConstants"]): one orbit of residues over K0,
 *     absolute fields, only its verified answer taken;
 *   - one linear radicand under several radicals: the rational curve
 *     t^N = a x + b (tragerOption["LinearRadicandRational"]);
 *   - TragerIntegrateCurve answers through the presentation pass;
 *   - radicals written over the integrand's radicand before the pass.
 */
#include "trager_test_utils.h"

static void test_root_memo(void) {
    TR_TRUE("Module[{cnt = 0, h}, h[r_] := h[r] = (cnt++; 1); h[Root[#^3 - # - 1 &, 1]]; h[Root[#^3 - # - 1 &, 1]]; cnt === 1]");
    TR_TRUE("Module[{h}, h[Root[#^3 - # - 1 &, 1]] = 5; h[Root[#^3 - # - 1 &, 1]] === 5]");
    /* Plus/Times outside a held argument are still canonicalised */
    TR_TRUE("Module[{h}, h[b + a] = 3; h[a + b] === 3]");
    /* formerly past 400 s: gfConstField rebuilt at every reduction mod p */
    TR_TRUE("With[{f = D[Log[Sqrt[x^4 + 1] + Root[#^3 - # - 1 &, 1] x^2], x]},"
            " With[{r = Trager`TragerIntegrate[f, x]}, !ListQ[r] && PossibleZeroQ[D[r, x] - f]]]");
}

static void test_minimal_field_constants(void) {
    /* leaf 16713 over a degree-12 field before; GeneralisedGoursat 198.
     * A RootSum of leaf < 60 through v0.7067; a real form (one ArcTan, one
     * Log, leaf ~140) since RootSumPresent.m prefers a verified real form
     * whatever its size */
    TR_TRUE("With[{f = 1/((3 Sqrt[3] + x) (x^2 - 3)^(1/3))},"
            " Block[{}, tragerLogRoutes = {}; With[{r = Integrate[f, x, Method -> \"Trager\"]},"
            "  LeafCount[r] < 160 && FreeQ[r, RootSum | Complex] && PossibleZeroQ[D[r, x] - f] && MemberQ[tragerLogRoutes, \"Orbit\"]]]]");
    TR_TRUE("tragerOption[\"MinimalFieldConstants\"] === True && NumericQ[tragerOption[\"MinimalFieldConstantsBudget\"]]");
}

static void test_linear_radicand(void) {
    /* compositum-log-07: leaf 3693 and 15 s before; FriCAS 20 */
    /* the route itself, with the logarithmic-derivative screen (which answers
     * this logarithmic derivative first, LogDerivative.m) switched off */
    TR_TRUE("With[{f = (3 + (1/(2 Sqrt[x - 2]) + 1/(3 (x - 2)^(2/3))))/(3 x + 1 + Sqrt[x - 2] + (x - 2)^(1/3))},"
            " Block[{}, tragerLogRoutes = {}; tragerOption[\"LogDerivativeScreen\"] = False;"
            "  With[{r = Trager`TragerIntegrate[f, x]}, tragerOption[\"LogDerivativeScreen\"] = True;"
            "  LeafCount[r] <= 25 && PossibleZeroQ[D[r, x] - f] && tragerLogRoutes === {\"LinearRadicandRational\"}]]]");
    TR_TRUE("With[{f = (3 + (1/(2 Sqrt[x - 2]) + 1/(3 (x - 2)^(2/3))))/(3 x + 1 + Sqrt[x - 2] + (x - 2)^(1/3))},"
            " With[{r = Trager`TragerIntegrate[f, x]}, LeafCount[r] <= 25 && PossibleZeroQ[D[r, x] - f]]]");
    TR_TRUE("With[{f = D[Log[(x^2 + 1)^(1/3) + Root[#^5 - # - 1 &, 2]], x]},"
            " With[{r = Trager`TragerIntegrate[f, x]}, !ListQ[r] && LeafCount[r] < 40 && PossibleZeroQ[D[r, x] - f]]]");
    /* one radical alone keeps the usual route */
    TR_TRUE("linearRadicandRational[1/Sqrt[x + 1], x] === None");
    TR_TRUE("linearRadicandRational[Sqrt[x + 1] + Sqrt[x + 2], x] === None");
}

static void test_curve_presentation(void) {
    /* curve03-log: Log[(3 + 3 x + 2 y + 2 x y)^2/9]/2 before */
    TR_TRUE("With[{r = Trager`TragerIntegrateCurve[(6 y^3 + 9 y^2 + 2 y - 3 x)/((3 y^2 - x) (2 x y + 2 y + 3 x + 3)), {y^3 - x y - 1, y}, x]},"
            " LeafCount[r] <= 12 && curveAntiderivativeQ[(6 y^3 + 9 y^2 + 2 y - 3 x)/((3 y^2 - x) (2 x y + 2 y + 3 x + 3)), r, y^3 - x y - 1, y, x]]");
}

static void test_radicand_normal(void) {
    TR_TRUE("With[{f = 1/((-2 - 3 x - x^2)^(1/3) (3 + 3 x + x^2))}, With[{r = Integrate[f, x, Method -> \"Trager\"]},"
            " FreeQ[r, Power[b_, _Rational] /; !FreeQ[b, x] && Expand[b] =!= b] && PossibleZeroQ[D[r, x] - f]]]");
}

/* A user fixture: residues +-1/(2 Sqrt[2]) and +-I/(2 Sqrt[2]), splitting field
 * Q(zeta_8).  The former route (MinimalFieldLogPart -> False) wrote the answer
 * over Q(zeta_8) with Root[1 + #^4 &, 4]; the orbit route takes each factor
 * over its own quadratic field: one ArcTan, one ArcTanh, leaf 49 against
 * GeneralisedGoursat's 52 (whose ArcTanh argument exceeds 1 for x > 0). */
static void test_zeta8_fixture(void) {
    TR_TRUE("With[{f = (x^2 + 1)/((x^2 - 1) Sqrt[x^3 + x])}, With[{r = Integrate[f, x, Method -> \"Trager\"]},"
            " FreeQ[r, Root] && LeafCount[r] <= 60 && Count[r, _ArcTan, {0, Infinity}] === 1 &&"
            " Count[r, _ArcTanh, {0, Infinity}] === 1 && antiderivativeQ[f, r, x] &&"
            " Element[N[r /. x -> 3/2], Reals]]]");
}

/* Two user fixtures: the general surface engine's answer on a nested radical
 * was one quotient over 12798 x^4 - 27018 x^7 + 10112 x^10 (leaf 479) with
 * (x^3 - Sqrt[1 - x^3])^(4/3) and ^(5/3) terms and an additive constant 343/158:
 * the radicals were substituted back for the primitive element and never
 * reduced in the tower.  towerNormalAlgebraic reduces by the triangular
 * relations, gives each basis monomial its own denominator and drops the
 * constant. */
static void test_tower_normal_fixtures(void) {
    TR_TRUE("With[{f = (-2 + x^3)/(x^2 Sqrt[1 - x^3] (x^3 - Sqrt[1 - x^3])^(2/3))},"
            " With[{r = Integrate[f, x, Method -> \"Trager\"]}, LeafCount[r] <= 30 && antiderivativeQ[f, r, x] &&"
            " FreeQ[r, Power[_, 4/3 | 5/3]] && PossibleZeroQ[r + 2 (x^3 - Sqrt[1 - x^3])^(1/3)/x]]]");
    TR_TRUE("With[{f = (1 + x^3 Sqrt[1 - x^3])/(x^2 Sqrt[1 - x^3] (x^3 - Sqrt[1 - x^3])^(1/3))},"
            " With[{r = Integrate[f, x, Method -> \"Trager\"]}, LeafCount[r] <= 30 && antiderivativeQ[f, r, x] &&"
            " PossibleZeroQ[r - (x^3 - Sqrt[1 - x^3])^(2/3)/x]]]");
}

/* User fixtures: a nested radical integrated on the Euler parameter
 * t = x + Sqrt[1 + x^2].  Its image radical Sqrt[q(t)/t^2] is exactly
 * 2 Sqrt[1 - x^2 - Sqrt[1 + x^2]] (t + 1/t = 2 Sqrt[1 + x^2]): written so by
 * towerRadicands, the answer goes from leaf 1419 to 760 and is checked once
 * (presented) instead of twice.  Euler's integral is the non-regression
 * contrast (ArcTan + Log, leaf 137; 164 since the continuity repair: the former ArcTan jumped by Pi/2 at x = 0;
 * 217, two ArcTans, since the exact jump detector (adversarial fixes B): the 164-leaf form still jumped
 * by Pi at x = -0.8645, between two grid samples).  Since the canonical logands (R4-E08) the
 * logand's rational denominator 1 + x^2 is its own logarithm: two Logs, 245 leaves.
 * The tower answer's two degree-12 RootSum families (one with 30-digit logand
 * coefficients) are merged over one polynomial since rootSumMerge (R4 workstream
 * 7): integers of at most 4 digits, 760 -> 871 leaves (each power of the root in
 * the merged logand carries two terms), 17.7 -> 2.3 s (it verifies in 0.5 s). */
static void test_euler_fixtures(void) {
    TR_TRUE("With[{f = x^4/(1 - x Sqrt[x^2 + 1] Sqrt[1 - x^2 - Sqrt[x^2 + 1]])},"
            " With[{t = AbsoluteTiming[Integrate[f, x, Method -> \"Trager\"]]}, t[[1]] < 90 && LeafCount[t[[2]]] <= 900 &&"
            " Count[t[[2]], _RootSum, {0, Infinity}] === 1 && Max[Abs[Cases[t[[2]], _Integer, Infinity]]] < 10^6 &&"
            " FreeQ[t[[2]], Power[b_, 1/2] /; !FreeQ[b, Power[x + Sqrt[1 + x^2], _]]] && antiderivativeQ[f, t[[2]], x]]]");
    TR_TRUE("With[{f = (-1 + x^2)^2/((1 + x^2) (1 + 6 x^2 + x^4)^(3/4))},"
            " With[{t = AbsoluteTiming[Integrate[f, x, Method -> \"Trager\"]]}, t[[1]] < 30 && LeafCount[t[[2]]] <= 250 &&"
            " Count[t[[2]], _ArcTan, {0, Infinity}] <= 2 && Count[t[[2]], _Log, {0, Infinity}] <= 2 && antiderivativeQ[f, t[[2]], x] &&"
            " Abs[N[(t[[2]] /. x -> 0) - (t[[2]] /. x -> -2), 20] - NIntegrate[f, {x, -2, 0}, WorkingPrecision -> 30]] < 10^-12]]");
}

int main(void) {
    tr_init();
    test_root_memo();
    test_minimal_field_constants();
    test_linear_radicand();
    test_curve_presentation();
    test_radicand_normal();
    test_zeta8_fixture();
    test_tower_normal_fixtures();
    test_euler_fixtures();
    printf("trager_constants_form: %d assertions passed\n", tr_assertions);
    return 0;
}
