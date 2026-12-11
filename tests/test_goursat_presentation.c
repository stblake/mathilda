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
 */
#include "trager_test_utils.h"

static void define_helpers(void) {
    char* r = tr_eval(
        "ggRun[f_] := Integrate`GeneralisedGoursat[f, x]; "
        "ggOK[f_, r_] := FreeQ[r, Integrate | $Failed] && TrueQ[PossibleZeroQ[D[r, x] - f]]; "
        "ggReal[r_] := FreeQ[r, RootSum | Complex]; ggRun[x/Sqrt[x^3 + 1]]; True");
    free(r);
}

/* the explicit roots of the families the pass expands */
static void test_explicit_roots(void) {
    TR_TRUE("Sort[GeneralisedGoursat`Private`explicitRoots[z^4 - 12, z]] ==="
            " Sort[{12^(1/4), -12^(1/4), I 12^(1/4), -I 12^(1/4)}]");
    TR_TRUE("Sort[GeneralisedGoursat`Private`explicitRoots[z^2 + 3, z]] === Sort[{I Sqrt[3], -I Sqrt[3]}]");
    TR_TRUE("With[{rs = GeneralisedGoursat`Private`explicitRoots[z^3 - 2, z]},"
            " Length[rs] === 3 && AllTrue[rs, PossibleZeroQ[#^3 - 2] &] && FreeQ[rs, Cos | Sin]]");
    TR_TRUE("With[{rs = GeneralisedGoursat`Private`explicitRoots[z^4 - 6 z^2 + 7, z]},"
            " Length[rs] === 4 && AllTrue[rs, PossibleZeroQ[#^4 - 6 #^2 + 7] &]]");
    TR_TRUE("With[{rs = GeneralisedGoursat`Private`explicitRoots[z^6 + 1/12, z]},"
            " Length[rs] === 6 && AllTrue[rs, PossibleZeroQ[#^6 + 1/12] &]]");
    /* a cubic that is not a binomial has no root in this shape */
    TR_TRUE("GeneralisedGoursat`Private`explicitRoots[z^3 - z - 1, z] === None");
    /* a symbolic parameter: the RootSum is left alone */
    TR_TRUE("With[{r = RootSum[#^4 - a &, # Log[u - #] &]},"
            " GeneralisedGoursat`Private`explicitRootSum[r] === r]");
}

/* the motivating example: RootSum[-12 + #^4, #/24 Log[Sqrt[3 x + x^3]/x - #]]
 * is 12^(1/4)/12 (ArcTan[12^(1/4) x/y] - ArcTanh[12^(1/4) x/y]) */
static void test_quartic_binomial(void) {
    TR_TRUE("With[{f = (x/(x^2 - 3))/Sqrt[x^3 + 3 x]}, With[{r = ggRun[f]},"
            " ggOK[f, r] && ggReal[r] && Count[r, ArcTan[_], {0, Infinity}] === 1 &&"
            " Count[r, ArcTanh[_], {0, Infinity}] === 1 && FreeQ[r, Log]]]");
    TR_TRUE("Integrate`GeneralisedGoursat[(x/(x^2 - 3))/Sqrt[x^3 + 3 x], x] ==="
            " (ArcTan[12^(1/4) x/Sqrt[3 x + x^3]] - ArcTanh[12^(1/4) x/Sqrt[3 x + x^3]])/(2 Sqrt[2] 3^(3/4))");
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
    printf("goursat_presentation: %d assertions passed\n", tr_assertions);
    return 0;
}
