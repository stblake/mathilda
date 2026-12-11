/* test_goursat_presentation.c
 *
 * The presentation pass of Integrate's Method -> "GeneralisedGoursat"
 * (src/internal/goursat/Present.m): RootSums over polynomials of degree <= 2
 * in #^k -- quadratics, binomials a #^n + b, biquadratics -- written as the
 * explicit sum over their roots, put in real form, and combined by the radical
 * engine's presentation pass (trager/LogToArcTan.m: conjugate pairs as
 * ArcTanh, logarithms combined), each candidate kept only when the package's
 * own verifier (formal derivative on y^n = R, PossibleZeroQ) accepts it.
 *
 * Every answer is checked independently by PossibleZeroQ[D[F, x] - f].
 * The explicit roots and the ranking live in src/internal/algebraic/
 * RootSumPresent.m, shared with the radical engine's presentation pass:
 * binomials and quadratics over Q(params) with one formal radical, and the
 * Trager answers over binomials (test_trager_binomials).
 */
#include "trager_test_utils.h"

static void define_helpers(void) {
    char* r = tr_eval(
        "ggRun[f_] := Integrate`GeneralisedGoursat[f, x]; "
        "ggOK[f_, r_] := FreeQ[r, Integrate | $Failed] && TrueQ[PossibleZeroQ[D[r, x] - f]]; "
        "ggReal[r_] := FreeQ[r, RootSum | Complex]; ggRun[x/Sqrt[x^3 + 1]]; "
        "LoadModule[\"trager/Trager.m\"]; LoadModule[\"algebraic/RootSumPresent.m\"]; True");
    free(r);
}

/* the explicit roots of the families the pass expands */
static void test_explicit_roots(void) {
    TR_TRUE("Sort[RootSumPresent`ExplicitRoots[z^4 - 12, z]] ==="
            " Sort[{12^(1/4), -12^(1/4), I 12^(1/4), -I 12^(1/4)}]");
    TR_TRUE("Sort[RootSumPresent`ExplicitRoots[z^2 + 3, z]] === Sort[{I Sqrt[3], -I Sqrt[3]}]");
    TR_TRUE("With[{rs = RootSumPresent`ExplicitRoots[z^3 - 2, z]},"
            " Length[rs] === 3 && AllTrue[rs, PossibleZeroQ[#^3 - 2] &] && FreeQ[rs, Cos | Sin]]");
    TR_TRUE("With[{rs = RootSumPresent`ExplicitRoots[z^4 - 6 z^2 + 7, z]},"
            " Length[rs] === 4 && AllTrue[rs, PossibleZeroQ[#^4 - 6 #^2 + 7] &]]");
    TR_TRUE("With[{rs = RootSumPresent`ExplicitRoots[z^6 + 1/12, z]},"
            " Length[rs] === 6 && AllTrue[rs, PossibleZeroQ[#^6 + 1/12] &]]");
    /* a cubic that is not a binomial has no root in this shape */
    TR_TRUE("RootSumPresent`ExplicitRoots[z^3 - z - 1, z] === None");
    /* a symbolic parameter: a binomial gets one formal radical, a
     * biquadratic (whose discriminant's sign is unknown) is left alone */
    TR_TRUE("Sort[RootSumPresent`ExplicitRoots[z^4 - a, z]] === Sort[{a^(1/4), -a^(1/4), I a^(1/4), -I a^(1/4)}]");
    TR_TRUE("With[{r = RootSum[#^4 - 2 a #^2 + b &, # Log[u - #] &]},"
            " RootSumPresent`ExplicitRootSum[r] === r]");
    /* the half-angle unit roots: z^8 = -1/16 has eight roots in radicals,
     * written with one formal radical s, s^2 = 1/2, inside the pass */
    TR_TRUE("With[{rs = Block[{RootSumPresent`Private`$radicals = {}, RootSumPresent`Private`$formal = True},"
            " {RootSumPresent`ExplicitRoots[z^8 + 1/16, z], RootSumPresent`Private`$radicals}]},"
            " Length[rs[[1]]] === 8 && FreeQ[rs[[1]], Cos | Sin] && rs[[2, 1, 2 ;; 3]] === {1/2, 2} &&"
            " AllTrue[rs[[1]] /. (#[[1]] -> #[[2]]^(1/#[[3]]) & /@ rs[[2]]), PossibleZeroQ[#^8 + 1/16] &]]");
}

/* the motivating example: RootSum[-12 + #^4, #/24 Log[Sqrt[3 x + x^3]/x - #]]
 * is 12^(1/4)/12 (ArcTan[12^(1/4) x/y] - ArcTanh[12^(1/4) x/y]) */
static void test_quartic_binomial(void) {
    TR_TRUE("With[{f = (x/(x^2 - 3))/Sqrt[x^3 + 3 x]}, With[{r = ggRun[f]},"
            " ggOK[f, r] && ggReal[r] && Count[r, ArcTan[_], {0, Infinity}] === 1 &&"
            " Count[r, ArcTanh[_], {0, Infinity}] === 1 && FreeQ[r, Log]]]");
    TR_TRUE("Integrate`GeneralisedGoursat[(x/(x^2 - 3))/Sqrt[x^3 + 3 x], x] ==="
            " (ArcTan[Sqrt[2] 3^(1/4) x/Sqrt[3 x + x^3]] - ArcTanh[Sqrt[2] 3^(1/4) x/Sqrt[3 x + x^3]])/(2 Sqrt[2] 3^(3/4))");
    /* the former form, with the pass off */
    TR_TRUE("Block[{}, GeneralisedGoursat`Private`presentQ[] := False;"
            " With[{r = Integrate`GeneralisedGoursat[(x/(x^2 - 3))/Sqrt[x^3 + 3 x], x]},"
            " GeneralisedGoursat`Private`presentQ[] := True; Head[r] === RootSum]]");
}

/* a biquadratic with nested-radical roots, denested: one ArcTan */
static void test_biquadratic(void) {
    TR_TRUE("Integrate`GeneralisedGoursat[(2 + x^2)/((-2 + x^2) Sqrt[4 - 5 x^2 + x^4]), x] ==="
            " ArcTan[Sqrt[4 - 5 x^2 + x^4]/x]");
}

/* a cube-root family: the real root gives a logarithm, the complex pair an
 * ArcTan with Sqrt[3] */
static void test_cubic_binomial(void) {
    TR_TRUE("With[{f = 1/(x (x^3 - 1)^(1/3))}, With[{r = ggRun[f]},"
            " ggOK[f, r] && ggReal[r] && !FreeQ[r, ArcTan] && !FreeQ[r, Log]]]");
}

/* a square-root pair +-Sqrt[d]: ArcTanh, no logarithms */
static void test_quadratic(void) {
    TR_TRUE("With[{f = (1 + 3 x^3)/(Sqrt[3 + x^3] (x + 2 x^4))}, With[{r = ggRun[f]},"
            " ggOK[f, r] && ggReal[r] && FreeQ[r, Log]]]");
}

/* every presented answer verifies; one that cannot be improved is unchanged */
static void test_verified_or_kept(void) {
    TR_TRUE("AllTrue[{1/(x Sqrt[x^4 - 1]), (x^2 - 1)/((x^2 + 1) Sqrt[x^4 + 1]),"
            " x/((x^2 - 3) Sqrt[x^3 + 3 x]), 1/(x (x^4 + 1)^(1/4)), 1/(x (x^3 - 1)^(1/3))},"
            " ggOK[#, ggRun[#]] &]");
    /* a certificate's partial answer is presented too, and f = D[partial] + residual */
    TR_TRUE("With[{f = 1/(x^2 (x^3 - 1)^(1/3)) + 1/(x (x^3 - 1)^(1/3))}, With[{r = ggRun[f]},"
            " MatchQ[r, {\"not elementary\", _, _}] && FreeQ[r[[2]], RootSum | Complex] &&"
            " TrueQ[PossibleZeroQ[D[r[[2]], x] + r[[3]] - f]]]]");
}


/* RootSums over binomials #^k - C(params) with symbolic parameters: one
 * formal radical c = C^(1/k), no sign assumed.  The user's example: an
 * algebraic part plus one ArcTan and one ArcTanh in c ((b - a)/b)^(1/4)
 * (spelled (b - a)^(1/4)/b^(1/4), the smaller verified form). */
static void test_parametric_binomial(void) {
    TR_TRUE("With[{f = 1/((x^4 + b)^2 (x^4 + a)^(1/4))}, With[{r = ggRun[f]},"
            " ggOK[f, r] && ggReal[r] && Count[r, ArcTan[_], {0, Infinity}] === 1 &&"
            " Count[r, ArcTanh[_], {0, Infinity}] === 1 && FreeQ[r, Log] && LeafCount[r] <= 120]]");
    /* through the Automatic cascade too */
    TR_TRUE("With[{f = 1/((x^4 + b)^2 (x^4 + a)^(1/4))}, With[{r = Integrate[f, x]},"
            " ggOK[f, r] && ggReal[r] && LeafCount[r] <= 120]]");
    /* the (x^4 + b)^1 denominator: no algebraic part, one ArcTan + one ArcTanh */
    TR_TRUE("With[{f = 1/((x^4 + b) (x^4 + a)^(1/4))}, With[{r = ggRun[f]},"
            " ggOK[f, r] && ggReal[r] && Count[r, ArcTan[_], {0, Infinity}] === 1 &&"
            " Count[r, ArcTanh[_], {0, Infinity}] === 1 && LeafCount[r] <= 80]]");
    /* a square-root radicand with parameters: real and verified */
    TR_TRUE("With[{f = (x^3 + 2 b)/(x (x^3 - b) Sqrt[x^3 + a])}, With[{r = ggRun[f]},"
            " ggOK[f, r] && ggReal[r] && LeafCount[r] <= 71]]");
    /* the numeric specialisation a = 1, b = 2 is real and agrees with the
     * parametric answer up to a constant */
    TR_TRUE("With[{f = 1/((x^4 + b)^2 (x^4 + a)^(1/4))}, With[{rp = ggRun[f], rn = ggRun[f /. {a -> 1, b -> 2}]},"
            " ggReal[rn] && ggOK[f /. {a -> 1, b -> 2}, rn] &&"
            " TrueQ[PossibleZeroQ[D[(rp /. {a -> 1, b -> 2}) - rn, x]]]]]");
    /* a parametric biquadratic is not expanded (it would need the sign of its
     * discriminant): the answer keeps its RootSum and still verifies */
    TR_TRUE("With[{f = x/((x^4 + b) Sqrt[x^4 + a])}, With[{r = ggRun[f]},"
            " r === $Failed || ggOK[f, r]]]");
}

/* the same pass on the radical engine's answers (trager/LogToArcTan.m,
 * presentLogs): binomials #^4 + 1 and #^8 + 1/16, the roots over one formal
 * radical (s^2 = 1/2 for the 16th roots of unity scaled by 2^(-1/2)) */
static void test_trager_binomials(void) {
    TR_TRUE("With[{f = (x^2 - x + 2)/(x^2 (x^2 - 1)^(1/4))}, With[{r = Integrate[f, x, Method -> \"Trager\"]},"
            " ggOK[f, r] && ggReal[r] && LeafCount[r] <= 90]]");
    TR_TRUE("With[{f = ((x^3 + 4) (x^4 + x^3 + 1))/((x^8 + x^6 + 2 x^3 + 1) (x^3 + 1)^(1/4))},"
            " With[{r = Integrate[f, x, Method -> \"Trager\"]},"
            " ggOK[f, r] && ggReal[r] && Count[r, ArcTan[_], {0, Infinity}] === 2 &&"
            " Count[r, ArcTanh[_], {0, Infinity}] === 2 && LeafCount[r] <= 220]]");
    /* a trinomial in #^4 with a large logand: its real form (leaf ~1500) is
     * far larger than the RootSum and is not taken; the answer verifies */
    TR_TRUE("With[{f = (x^4 (x^2 - 1)^(1/4))/(3 x^4 - 4)}, With[{r = Integrate[f, x, Method -> \"Trager\"]},"
            " ggOK[f, r]]]");
}

#include <time.h>
#define TC_TIMED(fn) do { clock_t c0 = clock(); fn(); \
    fprintf(stderr, "  %-24s %6.2f s\n", #fn, (double)(clock() - c0) / CLOCKS_PER_SEC); } while (0)

int main(void) {
    tr_init();
    define_helpers();
    TC_TIMED(test_explicit_roots);
    TC_TIMED(test_quartic_binomial);
    TC_TIMED(test_biquadratic);
    TC_TIMED(test_cubic_binomial);
    TC_TIMED(test_quadratic);
    TC_TIMED(test_verified_or_kept);
    TC_TIMED(test_parametric_binomial);
    TC_TIMED(test_trager_binomials);
    printf("goursat_presentation: %d assertions passed\n", tr_assertions);
    return 0;
}
