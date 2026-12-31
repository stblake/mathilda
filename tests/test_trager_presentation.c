/* test_trager_presentation.c
 *
 * The presentation pass of the radical engine (presentLogs, LogToArcTan.m;
 * docs/notes/TRAGER_PLAN.md, "Answer form: Trager vs FriCAS vs Goursat").
 * Identities in the answer, each kept only when no larger and verified again:
 * the algebraic part collected in the powers of the radical, RootSum content
 * (the construction's reference poles), logarithms with coefficients equal up
 * to sign combined, logarithms of perfect powers, conjugate pairs as ArcTanh,
 * half angles, logands in the radical alone, ArcTanh oriented to be real.
 */
#include "trager_test_utils.h"

static void define_helpers(void) {
    char* r = tr_eval(
        "prRun[f_] := Integrate[f, x, Method -> \"Trager\"]; "
        "prOld[f_] := Block[{}, tragerOption[\"LogPresentation\"] = False;"
        "  With[{r = Integrate[f, x, Method -> \"Trager\"]}, tragerOption[\"LogPresentation\"] = True; r]]; "
        "prOK[f_, r_] := PossibleZeroQ[D[r, x] - f]; True");
    free(r);
}

static void test_helpers(void) {
    TR_TRUE("squareRootPoly[x^8] === x^4");
    TR_TRUE("squareRootPoly[(4 x^6 + 4 x^3 + 1)/9] === (1 + 2 x^3)/3");
    TR_TRUE("squareRootPoly[x^2 + 1] === None");
    TR_TRUE("squareRootPoly[2 x^2] === None");
    /* the logand of 1/(x (x^4 + 1)^(1/4)) in the radical alone */
    TR_TRUE("radicalOnlyArg[(2 + x^4 - 2 (1 + x^4)^(1/4) + 2 Sqrt[1 + x^4] - 2 (1 + x^4)^(3/4))/x^4, {{1 + x^4, 4}}, x] ==="
            " (-1 + (1 + x^4)^(1/4))/(1 + (1 + x^4)^(1/4))");
    TR_TRUE("residueSymmetry[Z^4 - 2, Z] === 4");
}

static void test_algebraic_part(void) {
    /* the radical factored out, as FriCAS writes it */
    TR_TRUE("prRun[x^5 (3 x^2 + 2)^(3/2)] === ((2 + 3 x^2)^(5/2) (32 - 120 x^2 + 315 x^4))/8505");
    TR_TRUE("With[{f = (102 x^6 - 31 x^5 + 10 x^4 + 12 x^3 - 70 x^2 - 65 x - 18)/(6 (3 x^5 - 2 x^4 + x^2 - 3 x - 2)) *"
            " (3 x^5 - 2 x^4 + x^2 - 3 x - 2)^(1/6)}, prRun[f] === (2 + x + 2 x^2) (-2 - 3 x + x^2 - 2 x^4 + 3 x^5)^(1/6)]");
}

static void test_half_angle(void) {
    /* -ArcTan[(2 - x^4)/(2 y)]/4 = ArcTan[y]/2 + const (FriCAS's form) */
    TR_TRUE("prRun[1/(x Sqrt[x^4 - 1])] === ArcTan[Sqrt[-1 + x^4]]/2");
    TR_TRUE("prOld[1/(x Sqrt[x^4 - 1])] === -1/4 ArcTan[(2 - x^4)/(2 Sqrt[-1 + x^4])]");
    /* the conjugate pairs +-Sqrt[d] as ArcTanh, halved (GeneralisedGoursat's
     * answer), then, since the real form of SI II ch15, each with the doubled
     * argument ArcTanh[2 t/(1 + t^2)]/2: |Sqrt[d]/y| > 1 on x < 0 and < 1 on
     * x > 0, and the integrand is real on both, so neither ArcTanh[t] nor
     * ArcTanh[1/t] is real on the whole domain */
    TR_TRUE("prRun[(1 + 3 x^3)/(Sqrt[3 + x^3] (x + 2 x^4))] ==="
            " -1/3 ArcTanh[(2 Sqrt[3] Sqrt[3 + x^3])/(6 + x^3)]/Sqrt[3] - ArcTanh[(2 Sqrt[10] Sqrt[3 + x^3])/(11 + 2 x^3)]/(3 Sqrt[10])");
}

static void test_radical_alone(void) {
    /* 1/(x (x^4 + 1)^(1/4)): logands in y alone, a pair ArcTan, ArcTanh of a
     * real argument (|1/y| < 1) */
    TR_TRUE("With[{r = prRun[1/(x (x^4 + 1)^(1/4))]}, prOK[1/(x (x^4 + 1)^(1/4)), r] && FreeQ[r, Log] &&"
            " !FreeQ[r, ArcTan[(1 + x^4)^(1/4)]] && !FreeQ[r, ArcTanh[(1 + x^4)^(-1/4)]] && LeafCount[r] < 35]");
}

static void test_real_quadratic_families(void) {
    /* a quadratic family with complex roots (cube roots of unity on a sextic
     * radical) is expanded by the quadratic formula, so the real form applies:
     * no (-1)^(1/3) left in the answer */
    /* (canonical logands, R4-E08: the ArcTanh argument over a denominator
     * free of the radical, 108 leaves; it was (-3 y - 3 y^3)/(1 + 4 y^2 + y^4),
     * 90) */
    TR_TRUE("With[{r = prRun[1/(x (x^2 + 1)^(1/6))]}, prOK[1/(x (x^2 + 1)^(1/6)), r] &&"
            " FreeQ[r, Complex | Power[-1, _]] && FreeQ[r, RootSum] && LeafCount[r] < 120]");
    /* conjugate ArcTan terms of the orbit construction merged again */
    TR_TRUE("With[{f = (12 + 48 x - 60 x^2 + 32 x^3 + 7 x^4)/(Sqrt[-4 - 10 x - 2 x^2 + 5 x^3 - x^4] (32 - 240 x + 80 x^2 + 120 x^3 + 8 x^4))},"
            " With[{r = prRun[f]}, prOK[f, r] && Count[r, ArcTan[_], {0, Infinity}] === 1 && LeafCount[r] < 100]]");
}

static void test_rootsum_content(void) {
    /* the reference poles (-1 + x)^k and (-2 + 2 x) leave the RootSum families */
    /* (since the real presentation of RootSumPresent.m the cubic family is
     * written out as one ArcTan and one Log: no RootSum is left at all) */
    TR_TRUE("With[{r = prRun[x/((x^3 - 1)^(1/3) (1 + x^3))]}, prOK[x/((x^3 - 1)^(1/3) (1 + x^3)), r] &&"
            " FreeQ[Cases[r, _RootSum, {0, Infinity}], -1 + x] && FreeQ[r, RootSum | Complex]]");
    TR_TRUE("With[{f = 1/(x^2 ((x + 1)/(x - 1))^(1/5))}, With[{r = prRun[f]}, prOK[f, r] &&"
            " FreeQ[Cases[r, _RootSum, {0, Infinity}], -2 + 2 x]]]");
}

static void test_verified_or_kept(void) {
    /* every presented answer verifies; a curve with nothing to present is unchanged */
    TR_TRUE("AllTrue[{1/Sqrt[1 + x^2], 1/((1 + x^2) Sqrt[1 - x^2]), x^3 (2 x^3 - 1)^(2/3),"
            " (2 x^2)/(-2 x^2 + 3 x - 1)/Sqrt[x + 2], Sqrt[(2 x - 1)/(3 x + 5)]/(x + 1)},"
            " prOK[#, prRun[#]] &]");
    TR_TRUE("prRun[1/Sqrt[1 + x^2]] === Log[x + Sqrt[1 + x^2]]");
}

#include <time.h>
#define TC_TIMED(fn) do { clock_t c0 = clock(); fn(); \
    fprintf(stderr, "  %-24s %6.2f s\n", #fn, (double)(clock() - c0) / CLOCKS_PER_SEC); } while (0)

/* Overnight 7 (adversarial S4): a logand negative on the whole real domain of
 * f is negated (Log[-g] has the derivative of Log[g]), so the answer is real
 * there; one of changing sign is left (Log, not Log[Abs]).  The review's D114
 * was Log[-((-1 - 3 x - 5 x^2 + 4 x (1 + x) S)/(x + x^2))]... written over its
 * negative logand, complex (Im = Pi/2) at every real point of its domain
 * x < -1, x > 0. */
static void test_real_logands(void) {
    TR_TRUE("With[{f = (-1 - 2 x + 2 x^2)/(-4 x^2 Sqrt[(-1 - x - 3 x^2)/(-2 x - 2 x^2)] - 8 x^3 Sqrt[(-1 - x - 3 x^2)/(-2 x - 2 x^2)]"
            " - 4 x^4 Sqrt[(-1 - x - 3 x^2)/(-2 x - 2 x^2)] + (4 x^2 (-1 - x - 3 x^2))/(-2 x - 2 x^2)"
            " + (8 x^3 (-1 - x - 3 x^2))/(-2 x - 2 x^2) + (4 x^4 (-1 - x - 3 x^2))/(-2 x - 2 x^2))},"
            " With[{r = prRun[f]}, prOK[f, r] && AllTrue[{-3, -2, -11/10, 1/10, 1/2, 3}, Im[N[r /. x -> #]] == 0 &]]]");
    /* the pass itself: negative on the whole domain -> negated; changing sign -> kept */
    TR_TRUE("realLogands[1/x, Log[-1 - x^2], x] === Log[1 + x^2]");
    TR_TRUE("realLogands[1/x, Log[x - 2], x] === Log[x - 2]");
}

/* Adversarial C06: residue polynomials whose roots in #^2 are complex
 * (1 + 16 #^2 + 80 #^4: w = -1/10 +- I/20) were left as RootSums; their
 * square roots are radicals by the half-angle formula (complexKthRoots,
 * RootSumPresent.m), so the answer is real ArcTan/ArcTanh, continuous on the
 * real domain (RealJumps) and agreeing with NIntegrate between sample points. */
static void test_complex_biquadratic_residues(void) {
    TR_TRUE("LoadModule[\"algebraic/RootSumPresent.m\"]");
    /* the square roots of w = -1/10 + I/20 (|w| = 1/Sqrt[80]) by the half angle */
    TR_TRUE("With[{rs = RootSumPresent`Private`complexKthRoots[-1/10, 1/20, 1/Sqrt[80], 2]}, ListQ[rs] && Length[rs] === 2 &&"
            " FreeQ[rs, Root] && AllTrue[rs, Abs[N[#^2 - (-1/10 + I/20)]] < 10^-12 &] && Abs[N[rs[[1]] + rs[[2]]]] < 10^-12]");
    /* (the bound was 160; since the real form of SI II ch15, 1/(x Sqrt[1 + (x^3 + 1)^(1/3)])
     * has 166 leaves: its 152-leaf answer was complex on (-1, 0), +0.74 I, and two
     * ArcTanh now carry the doubled argument) */
    TR_TRUE("AllTrue[{1/((1 + x^2) Sqrt[x + 2]), 1/((1 + x^2) Sqrt[x/(4 + x)]), 1/((x^2 + 2) Sqrt[x^2 - 2 x + 3]),"
            " 1/(x Sqrt[1 + (x^3 + 1)^(1/3)]), 1/(Sqrt[4 + 3 x] (2 + 2 x + x^2))},"
            " Function[f, With[{r = prRun[f]}, prOK[f, r] && FreeQ[r, RootSum | Complex] && LeafCount[r] < 175 &&"
            "   RootSumPresent`RealJumps[f, r, x] === {}]]]");
    /* F(b) - F(a) against NIntegrate on the real domain x > -2 */
    TR_TRUE("With[{f = 1/((1 + x^2) Sqrt[x + 2])}, With[{r = prRun[f]},"
            " AllTrue[{{-1.9, -1.}, {-1., 0.3}, {0.3, 2.}, {2., 9.}},"
            "   Abs[N[(r /. x -> #[[2]]) - (r /. x -> #[[1]])] - NIntegrate[f, {x, #[[1]], #[[2]]}]] < 10^-8 &]]]");
}

/* C06 follow-up: the RootSums the C06 sweep left.  (a) Cube roots of a complex
 * w = A + I B (the casus irreducibilis: no real radical form) by the angle,
 * rho (Cos[t] + I Sin[t]), t = (Arg[w] + 2 Pi j)/3, with the body reduced by
 * de Moivre (trigKthRoots, RootSumPresent.m).  (b) Quartics in #^2 split over
 * Q(Sqrt[2]): the body reduced modulo the factor before the nested radicals
 * are substituted (algRoot); the explicit sum ran past buildTime[] before.
 * Real, verified, continuous on the real domain.  Leaf bounds well above the
 * measured sizes (293-1110 for (a), 807-1122 for (b)). */
static void test_casus_irreducibilis_and_quartics(void) {
    TR_TRUE("LoadModule[\"algebraic/RootSumPresent.m\"]");
    TR_TRUE("AllTrue[{1/((1 + x^2) (x + 2)^(1/3)), 1/((x^2 + x + 1) (2 x - 1)^(1/3)), 1/((1 + x^2) (1 - x)^(1/3)),"
            " 1/((x^4 + 1) Sqrt[x + 3])},"
            " Function[f, With[{r = prRun[f]}, prOK[f, r] && FreeQ[r, RootSum | Complex] && LeafCount[r] < 2500 &&"
            "   RootSumPresent`RealJumps[f, r, x] === {}]]]");
    /* the angle form: the constants are Cos and Sin of (ArcTan[2] + 2 Pi j)/3 */
    TR_TRUE("With[{r = prRun[1/((1 + x^2) (x + 2)^(1/3))]}, !FreeQ[r, Cos[ArcTan[2]/3]] && !FreeQ[r, Sin[ArcTan[2]/3]]]");
    /* F(b) - F(a) against NIntegrate on the real domain x > -2 */
    TR_TRUE("With[{f = 1/((1 + x^2) (x + 2)^(1/3))}, With[{r = prRun[f]},"
            " AllTrue[{{-1.9, -1.}, {-1., 0.3}, {0.3, 2.}, {2., 9.}},"
            "   Abs[N[(r /. x -> #[[2]]) - (r /. x -> #[[1]])] - NIntegrate[f, {x, #[[1]], #[[2]]}]] < 10^-8 &]]]");
    /* ExplicitRoots outside the pass still returns the roots written out */
    TR_TRUE("With[{rs = RootSumPresent`ExplicitRoots[1 + 4608 z^4 + 49152 z^6 + 5373952 z^8, z]}, Length[rs] === 8 &&"
            " FreeQ[rs, RootSumPresent`Private`algRoot] && AllTrue[rs, Abs[N[1 + 4608 #^4 + 49152 #^6 + 5373952 #^8, 30]] < 10^-20 &]]");
}

/* Adversarial C14: a coefficient that is a polynomial in the primitive element
 * of the residue field (-5/3 + r + r^2/3 + 2 r^3/3, r a root of
 * 2 - 4 z + 2 z^2 + z^4) written in its simplest radical form, (-1)^(3/4)
 * (rootConstantsRadical, Pipeline.m). */
static void test_root_constants_radical(void) {
    TR_TRUE("With[{c = rootConstantRadical[-5/3 + Root[2 - 4 #1 + 2 #1^2 + #1^4 &, 4] + Root[2 - 4 #1 + 2 #1^2 + #1^4 &, 4]^2/3 +"
            " 2 Root[2 - 4 #1 + 2 #1^2 + #1^4 &, 4]^3/3]}, FreeQ[c, Root] && LeafCount[c] < 10 && Abs[N[c - (-1)^(3/4)]] < 10^-12]");
    TR_TRUE("rootConstantRadical[Root[-2 + #1^2 &, 2] + 1] === 1 + Sqrt[2]");
    TR_TRUE("With[{f = 1/Sqrt[I x^2 + 1]}, With[{r = prRun[f]}, prOK[f, r] && FreeQ[r, Root] && LeafCount[r] < 50]]");
}

/* Adversarial C15: a radicand with a perfect-power factor, b = H^q R: the
 * generator s = b^(1/q)/H (s^q = R; a parameter when R is constant), so the
 * principal branch is kept ((x + 1)^3)^(1/3) is not x + 1 for x < -1) and the
 * answer is compact (perfectPowerRadicals, Pipeline.m). */
static void test_perfect_power_radicals(void) {
    TR_TRUE("With[{f = 1/(x ((x + 1)^3)^(1/3) + 1)}, With[{r = prRun[f]}, prOK[f, r] && LeafCount[r] < 200 &&"
            " FreeQ[r, Sqrt[21]] &&"
            /* x < -1, where the integrand is complex: F(b) - F(a) against NIntegrate */
            " Abs[N[(r /. x -> -3/2) - (r /. x -> -4)] - NIntegrate[f, {x, -4, -3/2}]] < 10^-8 &&"
            " Abs[N[(r /. x -> 3) - (r /. x -> 0)] - NIntegrate[f, {x, 0, 3}]] < 10^-8]]");
    TR_TRUE("With[{f = Sqrt[x] Sqrt[4 x]/(Sqrt[x^3] + 1)}, With[{r = prRun[f]}, prOK[f, r] && LeafCount[r] < 160 &&"
            " Abs[N[(r /. x -> 5) - (r /. x -> 1/2)] - NIntegrate[f, {x, 1/2, 5}]] < 10^-8]]");
    /* the route declines where no radicand has a perfect power */
    TR_TRUE("perfectPowerRadicals[1/Sqrt[x^2 + 1], x, \"Trager\"] === None");
}

/* SI II, Chapter 15: a common rational factor of coefficients in a rational
 * ratio is taken out (tidyCommonFactor, Pipeline.m), and a coefficient that
 * cancels over radicals of a parameter is cancelled (togetherAtoms). */
static void test_tidy_common_factor(void) {
    TR_TRUE("tidyCommonFactor[{{1/2, h1}, {-1/2, h2}}, Identity] === (h1 - h2)/2");
    TR_TRUE("tidyCommonFactor[{{2/3, h1}, {-2/3, h2}, {1/3, h3}}, Identity] === 2 (h1 - h2)/3 + h3/3");
    /* coefficients of different size stay apart */
    TR_TRUE("tidyCommonFactor[{{1/4, h1}, {1/2, h2}}, Identity] === h1/4 + h2/2");
    /* coefficients not in a rational ratio, or one term: as they are */
    TR_TRUE("tidyCommonFactor[{{1/2, h1}}, Identity] === h1/2");
    TR_TRUE("tidyCommonFactor[{{Sqrt[2], h1}, {1, h2}}, Identity] === Sqrt[2] h1 + h2");
    /* (2 ArcTan[y] - 2 ArcTanh[1/y])/4 was never reduced, not even by TidyCoefficients (29 leaves) */
    TR_TRUE("prRun[1/(x (x^4 + 1)^(1/4))] === (ArcTan[(1 + x^4)^(1/4)] - ArcTanh[1/(1 + x^4)^(1/4)])/2");
    TR_TRUE("Trager`TidyCoefficients[1/(x (x^4 + 1)^(1/4)), (2 ArcTan[(1 + x^4)^(1/4)] - 2 ArcTanh[(1 + x^4)^(-1/4)])/4, x] ==="
            " (ArcTan[(1 + x^4)^(1/4)] - ArcTanh[1/(1 + x^4)^(1/4)])/2");
    /* the even quartic over Q(a): the factor A + B of (-A - B) ((A - B) T1/(A + B) - T2) cancelled (313 leaves before) */
    TR_TRUE("With[{f = 1/((x^2 + x + a) Sqrt[x])}, With[{r = prRun[f]}, prOK[f, r] && FreeQ[r, RootSum | Complex] &&"
            " LeafCount[r] <= 270 && Count[r, _ArcTanh, {0, Infinity}] === 2 && FreeQ[r, Power[_Plus, -1] ArcTanh[_]]]]");
    TR_TRUE("togetherAtoms[(-Sqrt[u] - Sqrt[v]) (Sqrt[u] - Sqrt[v])/(Sqrt[u] + Sqrt[v])] === -Sqrt[u] + Sqrt[v]");
}

/* Explicit roots of a rational binomial whose roots of +-1 need half angles
 * (they were refused as too large), and the half angle over a constant radical:
 * the real form of x/((x^3 - 4) Sqrt[x^3 - 1]) was five ArcTans, 16 s. */
static void test_binomial_roots_and_const_radical(void) {
    TR_TRUE("With[{rs = RootSumPresent`ExplicitRoots[z^8 + 3, z]}, Length[rs] == 8 && AllTrue[rs, PossibleZeroQ[#^8 + 3] &]]");
    TR_TRUE("With[{rs = RootSumPresent`ExplicitRoots[z^12 + 1, z]}, Length[rs] == 12 && AllTrue[rs, PossibleZeroQ[#^12 + 1] &]]");
    TR_TRUE("Module[{f = x/((x^3 - 4) Sqrt[x^3 - 1]), F}, F = Integrate[f, x, Method -> \"Trager\"];"
            " LeafCount[F] < 400 && FreeQ[F, RootSum | Complex] && Trager`RealJumps[f, F, x] === {} && PossibleZeroQ[D[F, x] - f]]");
}

/* A logand that is a power modulo the curve and the residue polynomial
 * (Appendix A.5): L(gamma) = -(y + x/(2 gamma))^4/x at 768 gamma^8 + 1 = 0,
 * so Log[L] is 4 Log[y + x/(2 gamma)] and the content's trace is 0.  Written
 * out as the power, the real form had 3976 leaves (a 13701-leaf one with ten
 * jumps before), 90 s. */
static void test_logand_power(void) {
    TR_TRUE("LoadModule[\"trager/Trager.m\"]");
    TR_TRUE("Module[{R = 1/4 RootSum[1/768 + #1^8 &, Log[x^2 - x^4 + 48 x^3 #1^4 + 384 x^2 (-x^3 + x^5)^(1/4) #1^5"
            " + 1152 x Sqrt[-x^3 + x^5] #1^6 + 1536 (-x^3 + x^5)^(3/4) #1^7] #1 &], R2},"
            " R2 = R /. RootSum[q_, Function[b_]] :> Trager`Private`rootSumLogandPower[q, b, {{-x^3 + x^5, 4}}, x];"
            " !FreeQ[R2, Log[(-x^3 + x^5)^(1/4) + x/(2 #1)]] && LeafCount[R2] < 60]");
    /* not a power: unchanged */
    TR_TRUE("Module[{R = RootSum[#1^3 - 2 &, Log[x + #1 (x^3 + 1)^(1/3) + #1^2] #1 &]},"
            " (R /. RootSum[q_, Function[b_]] :> Trager`Private`rootSumLogandPower[q, b, {{x^3 + 1, 3}}, x]) === (R /. RootSum[q_, Function[b_]] :> RootSum[q, Function[Evaluate[b]]])]");
    TR_TRUE("Module[{f = (1 - x^4)/((x^4 + x^2 + 1) (x^5 - x^3)^(1/4)), F, t0 = TimeUsed[]},"
            " F = Integrate[f, x, Method -> \"Trager\"];"
            " TimeUsed[] - t0 < 30 && LeafCount[F] <= 600 && FreeQ[F, RootSum | Complex | UnitStep] &&"
            " PossibleZeroQ[D[F, x] - f] && Trager`RealJumps[f, F, x] === {} &&"
            " Abs[N[(F /. x -> 135/100) - (F /. x -> 133/100), 20] - NIntegrate[f, {x, 133/100, 135/100}, WorkingPrecision -> 20]] < 10^-10]");
    TR_TRUE("Trager`WithTragerOptions[{\"RealForm\" -> False}, Integrate[(1 - x^4)/((x^4 + x^2 + 1) (x^5 - x^3)^(1/4)), x, Method -> \"Trager\"]]"
            " // Function[R, !FreeQ[R, Log[(-x^3 + x^5)^(1/4) + x/(2 #1)]] && LeafCount[R] < 60]");
}

static void test_line_logands(void) {
    /* lineLogands (LogToArcTan.m): on y^n = alpha x^k + beta the arguments in
     * Q(x^k, y) = Q(y), or (n | k) in Q(y/x^(k/n)), are rational functions of
     * one uniformiser: logarithms of their factors, ArcTans of linear factors,
     * the form rational integration (and GeneralisedGoursat) gives */
    TR_TRUE("LoadModule[\"trager/Trager.m\"]");
    /* t^-4 (t^3 - 1)^(-1/3): the logand (1 + y)^3 and the ArcTan of a square
     * (177 leaves before, GeneralisedGoursat 71; 141 without the pass since the
     * canonical logands of v0.7537) */
    TR_TRUE("Module[{f = x^(-4)/(x^3 - 1)^(1/3), F}, F = prRun[f]; prOK[f, F] && LeafCount[F] <= 75 &&"
            " !FreeQ[F, Log[1 + (-1 + x^3)^(1/3)]] && !FreeQ[F, Log[x]] &&"
            " Cases[F, ArcTan[a_] :> Exponent[a /. (-1 + x^3)^(1/3) -> yy, yy], {0, Infinity}] === {1} &&"
            " Trager`RealJumps[f, F, x] === {}]");
    TR_TRUE("Trager`WithTragerOptions[{\"LineLogands\" -> False}, LeafCount[prRun[x^(-4)/(x^3 - 1)^(1/3)]] > 100]");
    /* the classic 1/(x^3 - 1)^(1/3) on the uniformiser y/x: Log[x - y]/2 and
     * the ArcTan of (x + 2 y)/(Sqrt[3] x) (111 leaves before) */
    TR_TRUE("Module[{f = 1/(x^3 - 1)^(1/3), F}, F = prRun[f]; prOK[f, F] && LeafCount[F] <= 55 &&"
            " MatchQ[Cases[F, Log[a_] :> a, {0, Infinity}], {x - (-1 + x^3)^(1/3)} | {-x + (-1 + x^3)^(1/3)}]]");
    /* a square root: the same uniformiser, a fourth root, a parameter-free
     * curve linear in x (y the whole field) */
    TR_TRUE("Module[{f = 1/(x (2 x + 3)^(1/3)), F}, F = prRun[f]; prOK[f, F] && FreeQ[F, RootSum | Complex] &&"
            " Cases[F, ArcTan[a_] :> Exponent[a /. (3 + 2 x)^(1/3) -> yy, yy], {0, Infinity}] === {1}]");
    /* the helpers: the y-line argument and its factors */
    TR_TRUE("Module[{U}, lineArg[(x^3 + 3 (x^3 - 1)^(1/3) + 3 (x^3 - 1)^(2/3))/x^3, {\"y\", -1 + x^3, 3, 3, 0, 1, -1}, x, U] ==="
            " {-3, Expand[(1 + U)^3]}]");
    TR_TRUE("Module[{U}, lineArgOf[U - (1 + I Sqrt[3])/2, U] === {{Expand[(U - 1/2) 2/Sqrt[3]], 1}}]");
    /* a quadratic factor: Rioboo's ArcTans of polynomials; a real factor: none */
    TR_TRUE("Module[{U}, MatchQ[lineArgOf[U^2 - 1 + I U, U], {{_?(PolynomialQ[#, U] &), _} ..}]]");
    TR_TRUE("Module[{U}, lineArgOf[(1 + I) (U - 2), U] === {}]");
    /* over Q(params) the pass leaves the answer as it is */
    TR_TRUE("Module[{f = 1/(x (x^3 + a)^(1/3))}, Trager`Private`lineLogands[f, Log[x + (x^3 + a)^(1/3)], x] === Log[x + (x^3 + a)^(1/3)]]");
}

int main(void) {
    tr_init();
    define_helpers();
    TC_TIMED(test_helpers);
    TC_TIMED(test_algebraic_part);
    TC_TIMED(test_half_angle);
    TC_TIMED(test_radical_alone);
    TC_TIMED(test_real_quadratic_families);
    TC_TIMED(test_rootsum_content);
    TC_TIMED(test_verified_or_kept);
    TC_TIMED(test_real_logands);
    TC_TIMED(test_complex_biquadratic_residues);
    TC_TIMED(test_casus_irreducibilis_and_quartics);
    TC_TIMED(test_root_constants_radical);
    TC_TIMED(test_perfect_power_radicals);
    TC_TIMED(test_binomial_roots_and_const_radical);
    TC_TIMED(test_logand_power);
    TC_TIMED(test_tidy_common_factor);
    TC_TIMED(test_line_logands);
    printf("trager_presentation: %d assertions passed\n", tr_assertions);
    return 0;
}
