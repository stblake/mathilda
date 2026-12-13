/* test_trager_constants_fix.c
 *
 * Trager's algorithm with algebraic constants: the adversarial-review group
 * C01 / C02 / C11 / C16 (unreleased).  Every call pins the method, so no
 * answer depends on machine load.
 *   - C01: constants the evaluator writes with a negative exponent
 *     (2^(2/3)/2 = 2^(-1/3)): canonical generators, b^(p/q) -> b^(1/q)
 *     (canonicalRadicalGenerators), a constant field whose primitive element is
 *     a Root object read back in the generators (no false certificate), gfMod
 *     reducing every element of the field, and a bounded good-prime search;
 *   - C02: constants in a curve equation, or a Root object in a radicand:
 *     polynomial division, gcds and lcms over Q(constants) in the number field;
 *   - C11: a pinned Trager failure issues Integrate::tragerfail (Check fires);
 *   - C16: TragerIntegrateCurve on a curve linear in y or reducible.
 */
#include "trager_test_utils.h"
#include <time.h>

/* an antiderivative of f by the pinned method, checked by PossibleZeroQ and at
 * three complex points */
#define TRAGER_OK(f)                                                               \
    TR_TRUE("With[{f = " f "}, With[{r = Integrate[f, x, Method -> \"Trager\"]},"  \
            " FreeQ[r, Integrate] && !ListQ[r] && PossibleZeroQ[D[r, x] - f] &&"   \
            " AllTrue[{1/3 + 2 I/7, -2 + I, 5/7 - 3 I/2},"                         \
            "  Abs[N[(D[r, x] - f) /. x -> #, 30]] < 10^-20 &]]]")

static void test_c01_canonical_generators(void) {
    /* b^(p/q) -> b^(1/q), redundant ones dropped: 2^(1/3), 2^(-1/3), 2^(-2/3) generate Q(2^(1/3)) */
    TR_TRUE("canonicalRadicalGenerators[{2^(1/3), 2^(-1/3), 2^(-2/3)}] === {2^(1/3)}");
    TR_TRUE("Sort[canonicalRadicalGenerators[{Sqrt[2], 2^(1/3)}]] === Sort[{Sqrt[2], 2^(1/3)}]");
    TR_TRUE("canonicalRadicalGenerators[{2^(1/6), Sqrt[2], 2^(2/3)}] === {2^(1/6)}");
    TR_TRUE("canonicalRadicalGenerators[{2^(-1/4)}] === {2^(1/4)}");
    /* a generator the others give is dropped */
    TR_TRUE("Sort[canonicalRadicalGenerators[{Sqrt[2], Sqrt[3], Sqrt[6]}]] === Sort[{Sqrt[2], Sqrt[3]}]");
    TR_TRUE("tragerConstantsOf[x/2^(1/3) + 2^(2/3) x^2 + Sqrt[x]/2^(2/3)] === {2^(1/3)}");
    /* negative bases on the principal branch */
    TR_TRUE("canonicalRadicalGenerators[{(-3)^(1/4), (-3)^(3/4)}] === {(-3)^(1/4)}");
}

static void test_c01_reproducers(void) {
    /* formerly internal kExactQuoRemainder after 1.7 s, no message */
    TRAGER_OK("Together[D[Log[x + Sqrt[x^3 + x/2^(1/3) + 1]], x]]");
    TRAGER_OK("Together[D[Log[x + Sqrt[x^3 + x/3^(1/3) + 1]], x]]");
    /* the controls */
    TRAGER_OK("Together[D[Log[x + Sqrt[x^3 + 2^(2/3) x + 1]], x]]");
    /* torsion 4; formerly an endless good-prime search (every prime to past
     * 98 000 rejected) */
    TRAGER_OK("1/(2x) + (-6 + 2^(1/3) x)/(8x Sqrt[9/4 - 3 2^(1/3) x/2 - 11 2^(2/3) x^2/4 + 2x^3])");
    /* formerly timed out */
    TRAGER_OK("Together[D[Log[x + Sqrt[x^3 + x/2^(1/4) + 1]], x]]");
    TRAGER_OK("Together[D[Log[x + Sqrt[x^3 + x/2^(1/5) + 1]], x]]");
}

static void test_c01_noncanonical_field(void) {
    /* A caller that declares the three atoms itself (the canonicalisation
     * bypassed): the field's primitive element is Root[-16 + #^3 &, 1], and its
     * elements are read back in the generators ("render").  Before, they came
     * back as polynomials in that Root object, the principality of N delta was
     * missed, and the answer was a FALSE non-elementarity certificate. */
    TR_TRUE("KeyExistsQ[gfConstField[{2^(1/3), 2^(-2/3), 2^(-1/3)}], \"render\"]");
    TR_TRUE("With[{f = 1/(2x) + (-6 + 2^(1/3) x)/(8x Sqrt[9/4 - 3 2^(1/3) x/2 - 11 2^(2/3) x^2/4 + 2x^3])},"
            " With[{r = Block[{tragerAlgConstants = {2^(1/3), 2^(-2/3), 2^(-1/3)}}, TragerIntegrate[f, x]]},"
            "  !ListQ[r] && PossibleZeroQ[D[r, x] - f]]]");
    /* gfMod reduces an element written in that Root object, by the same
     * homomorphism as the radicals (the frame root that was never a root mod p) */
    TR_TRUE("Block[{tragerAlgConstants = {2^(1/3), 2^(-2/3), 2^(-1/3)}},"
            " AllTrue[{5, 11, 17, 23, 29}, gfMod[3 Root[-16 + #^3 &, 1]^2/32, #] === gfMod[3 2^(2/3)/8, #] &]]");
    /* the good-prime search is bounded (an internal failure past the bound) */
    TR_TRUE("IntegerQ[tragerOption[\"GoodPrimeSearchMax\"]] && tragerOption[\"GoodPrimeSearchMax\"] > 1000");
}

static void test_c02_curve_constants(void) {
    /* formerly internal kExactQuoRemainder: a remainder zero over Q(Sqrt[2])
     * left unreduced by PolynomialRemainder over Q */
    TR_TRUE("Block[{tragerAlgConstants = {Sqrt[2]}}, kDivRem[fieldQ[],"
            " -594 - 420 Sqrt[2] - 3462/(-3 - 2 Sqrt[2]) - 2448 Sqrt[2]/(-3 - 2 Sqrt[2]), 1 + Sqrt[2] + z^3, z] === {0, 0}]");
    TR_TRUE("Block[{tragerAlgConstants = {Sqrt[2]}}, kDivRem[fieldQ[], z^2 - 2, z - Sqrt[2], z] === {z + Sqrt[2], 0}]");
    TR_TRUE("Module[{F = y^3 - Sqrt[2] x^3 - 1, f}, f = Together[D[Log[y + x], x] - D[Log[y + x], y] D[F, x]/D[F, y]];"
            " With[{r = TragerIntegrateCurve[f, {F, y}, x]}, !ListQ[r] && curveAntiderivativeQ[f, r, F, y, x]]]");
    TR_TRUE("Module[{F = y^3 - 2^(1/3) x^3 - 1, f}, f = Together[D[Log[y + x], x] - D[Log[y + x], y] D[F, x]/D[F, y]];"
            " With[{r = TragerIntegrateCurve[f, {F, y}, x]}, !ListQ[r] && curveAntiderivativeQ[f, r, F, y, x]]]");
    /* formerly internal generalResidueResultantZero: the lcm of two
     * denominators equal over Q(r) but written differently was their product */
    TR_TRUE("Module[{F = y^3 - Root[#^3 - # - 1 &, 1] x^3 - 1, f}, f = Together[D[Log[y + x], x] - D[Log[y + x], y] D[F, x]/D[F, y]];"
            " With[{r = TragerIntegrateCurve[f, {F, y}, x]}, !ListQ[r] && curveAntiderivativeQ[f, r, F, y, x]]]");
    TR_TRUE("Module[{F = y^3 - Root[#^3 - # - 1 &, 1] x^3 - 1, f}, f = Together[D[Log[y - 1], x] - D[Log[y - 1], y] D[F, x]/D[F, y]];"
            " With[{r = TragerIntegrateCurve[f, {F, y}, x]}, !ListQ[r] && curveAntiderivativeQ[f, r, F, y, x]]]");
    /* a Root object in a radicand: formerly internal specFrameClassDegree
     * (0.46 s), then past 400 s in the orbit trace over Q[Z]/(q) with r literal
     * (q rational, r in the log argument only), then a zero orbit residual read
     * as nonzero (rc does not reduce Root powers) and a malformed
     * Root[-1 - s + s^3 &, 1] from a RootSum summand taken apart */
    TR_TRUE("With[{f = Together[D[Log[x + (Root[#^3 - # - 1 &, 1] x^3 + 1)^(1/3)], x]]},"
            " With[{r = Integrate[f, x, Method -> \"Trager\"]}, FreeQ[r, Integrate] && !ListQ[r] &&"
            "  Cases[r, rt_Root /; !FreeQ[rt, s_Symbol /; Context[s] =!= \"System`\"], {0, Infinity}] === {} &&"
            "  PossibleZeroQ[D[r, x] - f] &&"
            "  AllTrue[{1/3 + 2 I/7, -2 + I}, Abs[N[(D[r, x] - f) /. x -> #, 30]] < 10^-20 &]]]");
    TR_TRUE("slotSubstitute[Log[x + Root[#^3 - # - 1 &, 1] #], s] === Log[x + Root[#^3 - # - 1 &, 1] s]");
    /* the control */
    TR_TRUE("Module[{F = y^2 - Root[#^3 - # - 1 &, 1] x^3 - 1, f}, f = Together[D[Log[y + x], x] - D[Log[y + x], y] D[F, x]/D[F, y]];"
            " With[{r = TragerIntegrateCurve[f, {F, y}, x]}, !ListQ[r] && curveAntiderivativeQ[f, r, F, y, x]]]");
}

static void test_c11_message(void) {
    /* a pinned failure (here the good-prime bound forced to 1 prime) leaves the
     * integral unevaluated WITH Integrate::tragerfail, so Check fires */
    TR_TRUE("Module[{f = 1/(2x) + (-6 + 2^(1/3) x)/(8x Sqrt[9/4 - 3 2^(1/3) x/2 - 11 2^(2/3) x^2/4 + 2x^3]), old = tragerOption[\"GoodPrimeSearchMax\"], r},"
            " tragerOption[\"GoodPrimeSearchMax\"] = 1;"
            " r = Check[Integrate[f, x, Method -> \"Trager\"], \"fired\"];"
            " tragerOption[\"GoodPrimeSearchMax\"] = old; r === \"fired\"]");
    TR_TRUE("Module[{f = 1/(2x) + (-6 + 2^(1/3) x)/(8x Sqrt[9/4 - 3 2^(1/3) x/2 - 11 2^(2/3) x^2/4 + 2x^3]), old = tragerOption[\"GoodPrimeSearchMax\"], r},"
            " tragerOption[\"GoodPrimeSearchMax\"] = 1;"
            " r = Check[Quiet[Integrate[f, x, Method -> \"Trager\"]], \"fired\"];"
            " tragerOption[\"GoodPrimeSearchMax\"] = old; Head[r] === Integrate]");
    /* the method symbol unpinned inside an Automatic frame stays quiet: the
     * failure list comes back, no message */
    TR_TRUE("Module[{f = 1/(2x) + (-6 + 2^(1/3) x)/(8x Sqrt[9/4 - 3 2^(1/3) x/2 - 11 2^(2/3) x^2/4 + 2x^3]), old = tragerOption[\"GoodPrimeSearchMax\"], r},"
            " tragerOption[\"GoodPrimeSearchMax\"] = 1;"
            " r = Check[TragerIntegrate[f, x], \"fired\"];"
            " tragerOption[\"GoodPrimeSearchMax\"] = old; MatchQ[r, {\"failed\", _String}]]");
}

static void test_c16_degenerate_curves(void) {
    /* linear in y: a rational integrand */
    TR_TRUE("With[{r = TragerIntegrateCurve[1/(x + y), {y - x^2 - 1, y}, x]},"
            " !ListQ[r] && curveAntiderivativeQ[1/(x + y), r, y - x^2 - 1, y, x]]");
    TR_TRUE("With[{r = TragerIntegrateCurve[y/(x^2 + 1), {2 y - x^3, y}, x]},"
            " !ListQ[r] && PossibleZeroQ[D[r, x] - x^3/(2 (x^2 + 1))]]");
    /* reducible: said so */
    TR_TRUE("MatchQ[TragerIntegrateCurve[1/y, {y^2 - x^2, y}, x], {\"failed\", s_String /; StringContainsQ[s, \"reducible\"]}]");
    TR_TRUE("MatchQ[TragerIntegrateCurve[1/y, {(y^2 - x) (y^2 - x - 1), y}, x], {\"failed\", s_String /; StringContainsQ[s, \"reducible\"]}]");
    /* irreducible over Q, split over Q(Sqrt[2]): the constant-field route, not
     * the reducibility report */
    TR_TRUE("!MatchQ[TragerIntegrateCurve[1/y, {y^4 - 2 (x^3 + 1)^2, y}, x], {_, s_String /; StringContainsQ[s, \"reducible\"]}]");
}

#define TF_TIMED(fn) do { clock_t c0 = clock(); fn(); \
    fprintf(stderr, "  %-34s %6.2f s\n", #fn, (double)(clock() - c0) / CLOCKS_PER_SEC); } while (0)

/* two groups, one ctest each (the 120 s alarm of test_utils.h is per process):
 * "fields" (C01, C11, C16) and "curves" (C02) */
int main(int argc, char** argv) {
    const char* g = argc > 1 ? argv[1] : "all";
    int all = strcmp(g, "all") == 0;
    tr_init();
    if (all || strcmp(g, "fields") == 0) {
        TF_TIMED(test_c01_canonical_generators);
        TF_TIMED(test_c01_reproducers);
        TF_TIMED(test_c01_noncanonical_field);
        TF_TIMED(test_c11_message);
        TF_TIMED(test_c16_degenerate_curves);
    }
    if (all || strcmp(g, "curves") == 0) {
        TF_TIMED(test_c02_curve_constants);
    }
    printf("trager_constants_fix (%s): %d assertions passed\n", g, tr_assertions);
    return 0;
}
