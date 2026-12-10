/* test_trager_completeness.c
 *
 * The completeness audit of Trager's algorithm (docs/notes/TRAGER_PLAN.md,
 * "Completeness audit (v0.7045)").  Two parts:
 *
 *   1. Witnesses of the remaining "implementation incomplete" sites and
 *      declines: each integrand asserts the CURRENT verdict, so that a fix
 *      flips it visibly (the assertion then fails and is updated with the
 *      new verdict, and the site leaves BASELINE_M in
 *      tools/check_bronstein_completeness.py).
 *
 *   2. The general torsion without an inert fibre (follow-up (d)):
 *      - the class group order over GF(p^f) from the L-polynomial over GF(p)
 *        (generalClassNumber with f) against direct counts on small curves
 *        (genus 1: #J = N_f; genus 2: #J = (N_f^2 + N_2f)/2 - p^f);
 *      - GF(p^f) arithmetic (fieldGFq);
 *      - the order of one class mod p computed in an inert frame, a split
 *        frame (generalSplitFrameForce) and over GF(p^2), GF(p^3)
 *        (generalResidueDegreeForce): equal, since the order is a class
 *        invariant and J(GF(p)) -> J(GF(p^f)) is injective (Lagrange is
 *        asserted at every prime with the eager class number);
 *      - verdicts with the new routes on and off agree.
 */
#include "trager_test_utils.h"

static void setup(void) {
    char* s = tr_eval(
        "tcCls[r_] := Which[r === $Aborted, \"TIMEOUT\","
        "  ListQ[r] && MatchQ[r, {\"not elementary\", ___}], \"NONELEM\", ListQ[r], r, True, \"ELEM\"];"
        /* both settings of the new routes */
        "tcBoth[e_] := {Block[{}, tragerOption[\"SplitFrame\"] = False; tragerOption[\"ResidueExtension\"] = False;"
        "    tcCls[TimeConstrained[ReleaseHold[e], 120, $Aborted]]],"
        "  Block[{}, tragerOption[\"SplitFrame\"] = True; tragerOption[\"ResidueExtension\"] = True;"
        "    tcCls[TimeConstrained[ReleaseHold[e], 120, $Aborted]]]};"
        "True");
    free(s);
}

/* ---- part 1: the audit's witnesses ------------------------------------ */

static void test_witnesses(void) {
    /* Validate.m: an inexact complex is an approximate number (it was
     * misreported as the Q(i) constant field) */
    TR_TRUE("Trager`TragerIntegrate[(1.5 + 2. I) Sqrt[x], x] === {\"failed\", \"approximate number in the integrand\"}");
    /* formerly Trager:algebraic-constant (Validate.m): an x-free factor comes
     * out (tragerConstantFactor) */
    TR_TRUE("Trager`TragerIntegrate[Sqrt[Pi]/Sqrt[x^3 + 1], x][[1]] === \"not elementary\"");
    /* Trager:algebraic-constant (Constants.m): no primitive element */
    TR_TRUE("Trager`TragerIntegrate[1/((x - Root[#^5 - # - 1 &, 1] Root[#^7 - # - 3 &, 1] Root[#^5 - 2 # - 1 &, 1]) Sqrt[x^3 + 1]), x][[1]]"
            " === \"implementation incomplete\"");
    /* the same constants as a factor come out (tragerConstantFactor) */
    TR_TRUE("Trager`TragerIntegrate[Root[#^5 - # - 1 &, 1] Root[#^7 - # - 3 &, 1] Root[#^5 - 2 # - 1 &, 1]/Sqrt[x^3 + 1], x][[1]]"
            " === \"not elementary\"");
    /* formerly Trager:residue-field-QI / -NF (Residues.m): constants that only
     * multiply split by linearity over Q(constants) (constantLinearSplit) */
    TR_TRUE("Trager`TragerIntegrate[I/((x^9 + x + 1) Sqrt[x^3 + 1]), x][[1]] === \"not elementary\"");
    TR_TRUE("Trager`TragerIntegrate[Sqrt[2]/((x^9 + x + 1) Sqrt[x^3 + 1]), x][[1]] === \"not elementary\"");
    TR_TRUE("Trager`TragerIntegrate[1/((x^9 + x + 1) Sqrt[x^3 + 1]), x][[1]] === \"not elementary\"");
    TR_TRUE("tcCls[Trager`TragerIntegrate[(3 + Sqrt[2] + I) x/Sqrt[x^4 + 1], x]] === \"ELEM\"");
    /* formerly Trager:logpart behind those sites: constants in a denominator,
     * residue fields over Q(constants) by the tower over K0 */
    TR_TRUE("Trager`TragerIntegrate[1/((x - I) (x - Sqrt[2]) Sqrt[x^3 + 1]), x][[1]] === \"not elementary\"");
    TR_TRUE("Trager`TragerIntegrate[1/((x - Sqrt[2]) (x - 3^(1/3)) Sqrt[x^3 + 1]), x][[1]] === \"not elementary\"");
    /* Trager:logpart (Pipeline.m:109, over Q(parameters)) */
    TR_TRUE("Trager`TragerIntegrate[1/((1 + tcA + x^2) (1 + x^3)^(1/4)), x][[1]] === \"implementation incomplete\"");
    /* formerly Trager:reducible-radical: a zero divisor, outside the class */
    TR_TRUE("Trager`TragerIntegrate[1/(Sqrt[x^2] - x), x][[2]] === "
            "\"outside Trager's class: the denominator vanishes identically on a component of the reducible radical (the integrand is not a function on the curve)\"");
    /* formerly Trager:not-algebraic: not an algebraic function of x, outside
     * the class -- a decline (nonAlgebraicDecline); the sites remain for what
     * is neither */
    TR_TRUE("Trager`TragerIntegrate[x^Sqrt[2], x] === {\"failed\", \"outside Trager's class: the integrand is not an "
            "algebraic function of x (a power of x with an exponent that is not a rational number)\"}");
    TR_TRUE("Trager`TragerIntegrate[Sqrt[x] tcFun[x], x][[1]] === \"failed\"");
    /* a transcendental factor comes out */
    TR_TRUE("tcCls[Trager`TragerIntegrate[Pi Sqrt[x]/(x + 1), x]] === \"ELEM\"");
    /* formerly Trager:radicand-not-rational: one transcendental constant in
     * the radicand is a parameter (Q(Pi) = Q(a), tragerTranscendentalParameter) */
    TR_TRUE("Trager`TragerIntegrate[1/Sqrt[x^3 + E], x][[1]] === \"not elementary\"");
    TR_TRUE("tcCls[Trager`TragerIntegrate[x/Sqrt[x^4 + Pi], x]] === \"ELEM\"");
    TR_TRUE("Trager`TragerIntegrate[1/((x - Pi) Sqrt[x^3 + Pi]), x][[1]] === \"not elementary\"");
    /* Pi and E together stay out of reach: their algebraic independence is open */
    TR_TRUE("Trager`TragerIntegrate[1/Sqrt[x^3 + Pi + E], x][[2]] === "
            "\"radicand is not a rational function over Q (symbolic parameter)\"");
    /* formerly Trager:parameters-with-constants: the constant factor comes out */
    TR_TRUE("Trager`TragerIntegrate[Sqrt[2]/Sqrt[x^3 + tcA], x][[1]] === \"not elementary\"");
    /* a constant beside a parameter, not a factor (formerly
     * Trager:parameters-with-constants): the denominator made free of the
     * constants by the cofactor of its norm, then split over Q(tcA)
     * (constantLinearSplit; verified answers) */
    TR_TRUE("tcCls[Trager`TragerIntegrate[x/((x^2 - Sqrt[3]) Sqrt[x^2 + tcA]), x]] === \"ELEM\"");
    TR_TRUE("tcCls[Trager`TragerIntegrate[1/((x - I) Sqrt[x + tcA]), x]] === \"ELEM\"");
    TR_TRUE("tcCls[Trager`TragerIntegrate[(x + Sqrt[2])/Sqrt[x^2 + tcA], x]] === \"ELEM\"");
    /* Trager:parameters-with-constants, still: a constant inside the radicand
     * beside a parameter (the curve itself over Q(tcA)(Sqrt[5])) */
    TR_TRUE("Trager`TragerIntegrate[(2 x + Sqrt[5])/((x^2 + Sqrt[5] x + tcA) Sqrt[x^2 + Sqrt[5] x + tcA]), x][[2]] === "
            "\"symbolic parameters together with Q(i) or radical constants\"");
    /* formerly TragerGeneral:constantFieldAnswer: K0 = Q(Sqrt[2]) with log
     * constants beyond it -- every conjugate component integrated, joined by
     * the interpolation in gamma(x, y) (integrateGeneralCurveConjugates),
     * checked exactly on the curve (curveZeroQ) */
    TR_TRUE("tcCls[Trager`TragerIntegrateCurve[1/(x y), {y^4 - 2 (x^3 + 1)^2, y}, x]] === \"ELEM\"");
    /* components of degree 1 in y (formerly internal generalCurveDegree) */
    TR_TRUE("tcCls[Trager`TragerIntegrateCurve[1/(x y), {y^2 - 2 (x^3 + 1)^2, y}, x]] === \"ELEM\"");
    TR_TRUE("tcCls[Trager`TragerIntegrateCurve[1/y, {y^3 - 2 (x^2 + 1)^3, y}, x]] === \"ELEM\"");
    TR_TRUE("Simplify[Trager`TragerIntegrateCurve[x/y, {y^2 - 2 x^2, y}, x]] === y/2");
    /* the exact zero test with Root and radical constants on a curve */
    TR_TRUE("curveZeroQ[(y - Sqrt[2] x) (y + Sqrt[2] x)/(x + 1), y^2 - 2 x^2, y]");
    TR_FALSE("curveZeroQ[y - Sqrt[2] x - 1, y^2 - 2 x^2, y]");
    /* the K0 route over Q(Sqrt[2]) (formerly TorsionModP:algebraic-constant,
     * then no good primes): the degree-12 residue field has no degree-1 prime
     * at small p; reduced at primes of degree 2 above the constant field's
     * degree-1 prime, into GF(17^2), GF(23^2): ~2 s with the native GF(p^f)
     * kernels (93 s on the package routines).  The radical engine
     * agrees on the component y^3 = c (x^3 + 1) */
    TR_TRUE("Trager`TragerIntegrateCurve[1/((x - 2) y), {y^6 - 2 (x^3 + 1)^2, y}, x][[1]] === \"not elementary\"");
    TR_TRUE("Trager`TragerIntegrate[1/((x - 2) (x^3 + 1)^(1/3)), x][[1]] === \"not elementary\"");
    /* TorsionGeneral:no-good-primes: genus 13, p^g > 4*10^7 from p = 5 */
    TR_TRUE("Trager`TragerIntegrateCurve[1/((x - 2) y), {y^2 - (x^27 + x + 1), y}, x] === "
            "{\"implementation incomplete\", \"general torsion: no good primes in range "
            "(the class group mod p is computed only for p^genus <= 4*10^7)\"}");
    /* Q(i) constants on a curve over Q (formerly internal kInvNotUnit): split
     * into real and imaginary parts over Q, conjugation being an automorphism */
    TR_TRUE("Trager`TragerIntegrateCurve[I/((x - 2) y), {y^3 - x^3 - 2, y}, x][[1]] === \"not elementary\"");
    TR_TRUE("tcCls[Trager`TragerIntegrateCurve[(1 + 2 I) (x^2 - 1)/((x^2 + 1) y), {y^2 - x^4 - 1, y}, x]] === \"ELEM\"");
    TR_TRUE("gaussianParts[(x + I)/(x - 2 I)] === {(x^2 - 2)/(x^2 + 4), 3 x/(x^2 + 4)}");
    /* a reducible curve: the van Hoeij basis declines */
    TR_TRUE("Trager`TragerIntegrateCurve[1/y, {y^2 - x^2, y}, x] === {\"failed\", \"integralBasis\"}");
    /* internal only: the radical torsion's search bound grows (Jacobian.m) */
    TR_TRUE("Trager`TragerIntegrate[1/((x - 2) Sqrt[x^9 + 5 x + 3]), x][[1]] === \"not elementary\"");
}

/* ---- part 2: torsion without an inert fibre ---------------------------- */

static void test_class_numbers(void) {
    /* genus 1: #J(GF(p^f)) = N_f */
    TR_TRUE("Module[{g = y^2 - z^3 - z - 1, Nk}, Nk = AlgebraicCurve[g, {z, y}][\"PlaceCounts\", 4, Modulus -> 7];"
            " Table[generalClassNumber[g, y, z, 7, 1, f], {f, 4}] === Nk]");
    TR_TRUE("Module[{g = y^3 + y - z^3 - 2, Nk}, Nk = AlgebraicCurve[g, {z, y}][\"PlaceCounts\", 3, Modulus -> 11];"
            " Table[generalClassNumber[g, y, z, 11, 1, f], {f, 3}] === Nk]");
    /* genus 2: #J(GF(q)) = (N_1(q)^2 + N_2(q))/2 - q */
    TR_TRUE("Module[{g = y^2 - z^5 - 3 z - 1, Nk}, Nk = AlgebraicCurve[g, {z, y}][\"PlaceCounts\", 6, Modulus -> 7];"
            " Table[generalClassNumber[g, y, z, 7, 2, f], {f, 3}] === Table[(Nk[[f]]^2 + Nk[[2 f]])/2 - 7^f, {f, 3}]]");
    /* f = 1 is the class number as before */
    TR_TRUE("generalClassNumber[y^2 - z^5 - 3 z - 1, y, z, 11, 2] === 88");
}

static void test_gfq(void) {
    TR_TRUE("Module[{F = fieldGFq[7, s, s^2 + 1], a}, a = kc[F, 3 s + 2];"
            " {kc[F, a kInv[F, a]], kc[F, s^2], rc[F, rc[F, 1/(x + s)] (x + s)], kGCD[F, x^2 + 1, x - s, x]}"
            " === {1, 6, 1, 6 s + x}]");
    TR_TRUE("Module[{F = fieldGFq[7, s, s^2 + 1], qr}, qr = kDivRem[F, x^3 + s x + 1, x + s, x];"
            " kc[F, qr[[1]] (x + s) + qr[[2]]] === kc[F, x^3 + s x + 1] && kDeg[F, qr[[2]], x] < 1]");
    /* the norm to GF(p)[x] and the class number of a field extension */
    TR_TRUE("Module[{F = fieldGFq[5, s, s^2 + 2]}, kNorm[F, x + s] === gfModQ[x^2 + 2, 5] && fieldBase[F] === fieldGF[5]]");
}

static void test_frames(void) {
    /* capture the residue data of a run, then reduce the same divisor in
     * every frame at one prime: the orders agree */
    char* s = tr_eval(
        "tcCapture[ctx_, p_] := (tcCtx = ctx; Block[{tcIn = True}, generalModPData[ctx, p]]);"
        "generalModPData[ctx_Association, p_Integer] /; !TrueQ[tcIn] := tcCapture[ctx, p];"
        "tcOrders[ctx_, p_, c_] := Block[{tcIn = True}, Module[{md1, md2, mdq, mdq3},"
        "  md1 = generalModPData[ctx, p];"
        "  md2 = Block[{generalSplitFrameForce = True}, generalModPData[ctx, p]];"
        "  mdq = Block[{generalResidueDegreeForce = 2}, generalModPData[ctx, p]];"
        "  mdq3 = Block[{generalResidueDegreeForce = 3}, generalModPData[ctx, p]];"
        "  {KeyExistsQ[md1[\"Bp\"], \"infUnit\"], KeyExistsQ[md2[\"Bp\"], \"infUnit\"], mdq[\"F\"][\"Type\"], mdq[\"f\"],"
        "   Mod[mdq[\"h\"], md1[\"h\"]] === 0 && Mod[mdq3[\"h\"], md1[\"h\"]] === 0,"
        "   DeleteDuplicates[{generalOrderModP[md1, c], generalOrderModP[md2, c], generalOrderModP[mdq, c], generalOrderModP[mdq3, c]}]}]];"
        "True");
    free(s);
    TR_TRUE("(tragerOption[\"LazyClassNumber\"] = False; True)");
    TR_TRUE("MatchQ[Trager`TragerIntegrateCurve[x/((x^2 - 2) y), {y^2 - x^3 - 1, y}, x], {\"not elementary\", _}]");
    TR_TRUE("(tcC = degreeZeroBasis[tcCtx[\"degs\"]][[1, 2]]; tcOrders[tcCtx, 17, tcC] === {False, True, \"GFq\", 2, True, {9}})");
    TR_TRUE("tcOrders[tcCtx, 31, tcC] === {False, True, \"GFq\", 2, True, {3}}");
    /* the wrapper off for the rest of the suite */
    TR_TRUE("(tragerOption[\"LazyClassNumber\"] = True; tcIn = True; True)");
}

static void test_verdicts(void) {
    /* y^4 = x^4 + 4: no inert fibre at p = 3 mod 4; the split frames take
     * p = 7, 11 (the former TR_GENERAL_SLOW fixture) */
    TR_TRUE("tcBoth[Hold[Trager`TragerIntegrateCurve[(x^2 - 2)/((x^2 + 2) y), {y^4 - x^4 - 4, y}, x]]] === {\"NONELEM\", \"NONELEM\"}");
    /* Kummer y^3 = x^4 + 1: no inert fibre at p = 2 mod 3 */
    TR_TRUE("tcBoth[Hold[Trager`TragerIntegrateCurve[1/((x - 2) y), {y^3 - x^4 - 1, y}, x]]] === {\"NONELEM\", \"NONELEM\"}");
    TR_TRUE("tcBoth[Hold[Trager`TragerIntegrateCurve[1/((x^2 + 2) y^2), {y^3 - x^4 - 1, y}, x]]] === {\"NONELEM\", \"NONELEM\"}");
    TR_TRUE("tcBoth[Hold[Trager`TragerIntegrateCurve[(x - 3)/((-x^2 + 2 x + 2) y), {y^3 - x^4 - x, y}, x]]] === {\"NONELEM\", \"NONELEM\"}");
    /* biquadratic covers y = Sqrt[a] + Sqrt[b] (monodromy V4: no inert fibre
     * at any prime): the declines and timeouts of v0.7045 that are now
     * certificates, each confirmed by the radical engine on the Kummer split
     * (y^4 - 2 (a + b) y^2 + (a - b)^2) */
    TR_TRUE("(tcV2 = y^4 - 2 (x^3 + x + 2) y^2 + (x^3 - x)^2; tcBoth[Hold[Trager`TragerIntegrateCurve[1/((x - 2) y), {tcV2, y}, x]]])"
            " === {{\"implementation incomplete\", \"general torsion: no good primes in range "
            "(the class group mod p is computed only for p^genus <= 4*10^7)\"}, \"NONELEM\"}");
    TR_TRUE("tcCls[Trager`TragerIntegrate[(Sqrt[x^3 + 1] - Sqrt[x + 1])/((x - 2) (x^3 - x)), x]] === \"NONELEM\"");
    /* formerly over 120 s (no frame, no small multiple), now ~1-5 s */
    TR_TRUE("tcCls[Trager`TragerIntegrateCurve[x/((x^2 + 3) y), {tcV2, y}, x]] === \"NONELEM\"");
    TR_TRUE("tcCls[Trager`TragerIntegrate[x (Sqrt[x^3 + 1] - Sqrt[x + 1])/((x^2 + 3) (x^3 - x)), x]] === \"NONELEM\"");
    TR_TRUE("(tcV1 = y^4 - 2 (2 x^3 + x^2 + 3) y^2 + (x^3 - x^2 - 1)^2; tcCls[Trager`TragerIntegrateCurve[1/((x^2 + 2) y), {tcV1, y}, x]])"
            " === \"NONELEM\"");
    TR_TRUE("tcCls[Trager`TragerIntegrate[(Sqrt[(3 x^3 + 2)/2] - Sqrt[(x^3 + 2 x^2 + 4)/2])/((x^2 + 2) (x^3 - x^2 - 1)), x]] === \"NONELEM\"");
    TR_TRUE("tcCls[Trager`TragerIntegrateCurve[1/((x - 2) y), {tcV1, y}, x]] === \"NONELEM\"");
    /* an elementary case keeps its answer */
    TR_TRUE("tcBoth[Hold[Trager`TragerIntegrateCurve[(x^2 - 1)/((x^2 + 1) y), {y^2 - x^4 - 1, y}, x]]] === {\"ELEM\", \"ELEM\"}");
}

/* ---- native GF(p^f) kernels against the package routines ---------------- */

static void test_native_gfq(void) {
    char* s = tr_eval(
        "tcF = fieldGFq[7, s, s^2 + 1];"
        "tcRows = {{x + s, 1, 0}, {x^2, s x, 3}, {s, x^3 + 2 s, x + 1}, {1, 2, s}};"
        /* the same call with the native kernels and with the package routines */
        "tcAB[e_] := Module[{a, b}, tragerOption[\"NativeGFq\"] = True; a = ReleaseHold[e];"
        "  tragerOption[\"NativeGFq\"] = False; b = ReleaseHold[e]; tragerOption[\"NativeGFq\"] = True; a === b];"
        "True");
    free(s);
    TR_TRUE("nativeQ[tcF] && !Block[{}, tragerOption[\"NativeGFq\"] = False; With[{q = nativeQ[tcF]}, tragerOption[\"NativeGFq\"] = True; q]]");
    TR_TRUE("tcAB[Hold[hnf[tcF, tcRows, x]]]");
    TR_TRUE("tcAB[Hold[hnfModDet[tcF, tcRows[[;; 3]], x, kc[tcF, Det[tcRows[[;; 3]]]]]]]");
    TR_TRUE("tcAB[Hold[kExtGCD[tcF, x^3 + s x + 1, x^2 + s, x]]]");
    TR_TRUE("tcAB[Hold[kGCD[tcF, Expand[(x + s) (x^2 + 3)], Expand[(x + s) (x + 2 s)], x]]]");
    TR_TRUE("tcAB[Hold[kDivRem[tcF, x^5 + s x + 1, x^2 + s x + 3, x]]]");
    TR_TRUE("tcAB[Hold[polyDetAdjugate[tcF, tcRows[[;; 3]], x]]]");
    /* the kernel itself: Hermite form, a reducible modulus stays unevaluated */
    TR_TRUE("FLINT`PolynomialHermiteForm[{{x + s, 1}, {x^2, s x}}, x, Modulus -> 7, Extension -> {s, s^2 + 1}] === "
            "{{1, 6 s + x + 6 s x}, {0, 4 x + 4 s x + x^2}}");
    TR_TRUE("Head[FLINT`PolynomialHermiteForm[{{x + s, 1}, {x^2, s x}}, x, Modulus -> 5, Extension -> {s, s^2 + 1}]] === "
            "FLINT`PolynomialHermiteForm");
    /* a reduced class over GF(p^2): the same order natively and by the package
     * (the frames test above forces GF(p^2) through generalResidueDegreeForce) */
}

/* ---- the library in the public context --------------------------------- */

static void test_public_library(void) {
    /* every function of the package (DownValues and a usage) has a public
     * alias Trager`Name (first letter capitalised), as Risch`'s steps do */
    TR_TRUE("Length[Names[\"Trager`*\"]] > 400");
    TR_TRUE("Module[{priv = Select[Names[\"Trager`Private`*\"], Length[ToExpression[\"DownValues[\" <> "
            "If[StringStartsQ[#, \"Trager`\"], #, \"Trager`Private`\" <> #] <> \"]\"]] > 0 &], pub},"
            " pub = Names[\"Trager`*\"];"
            " Complement[ToUpperCase[StringTake[#, 1]] <> StringDrop[#, 1] & /@ (Last[StringSplit[#, \"`\"]] & /@ priv),"
            "   Last[StringSplit[#, \"`\"]] & /@ pub] === {}]");
    TR_TRUE("Trager`Hnf[Trager`FieldQ[], {{x, 1}, {0, x^2}}, x] === {{x, 1}, {0, x^2}}");
    TR_TRUE("Trager`GeneralClassNumber[y^2 - z^3 - z - 1, y, z, 7, 1, 2] === 55");
    /* the attributes follow (a held function stays held), Protected, usage */
    TR_TRUE("Attributes[Trager`CatchTrager] === {HoldFirst, Protected}");
    TR_TRUE("MatchQ[Trager`CatchTrager[throwDecline[\"z\"]], tragerFail[\"Decline\", \"z\", _]]");
    TR_TRUE("StringQ[MessageName[Trager`JacReduce, \"usage\"]]");
    /* the Bronstein package the same way */
    TR_TRUE("(LoadModule[\"bronstein/Bronstein.m\"]; Length[Names[\"Bronstein`*\"]] > 300)");
    TR_TRUE("StringQ[MessageName[Bronstein`BrIntegrateBody, \"usage\"]]");
}

#include <time.h>
#define TC_TIMED(fn) do { clock_t c0 = clock(); fn(); \
    fprintf(stderr, "  %-22s %6.2f s\n", #fn, (double)(clock() - c0) / CLOCKS_PER_SEC); } while (0)

int main(void) {
    tr_init();
    setup();
    TC_TIMED(test_witnesses);
    TC_TIMED(test_class_numbers);
    TC_TIMED(test_gfq);
    TC_TIMED(test_frames);
    TC_TIMED(test_verdicts);
    TC_TIMED(test_native_gfq);
    TC_TIMED(test_public_library);
    printf("trager_completeness: %d assertions passed\n", tr_assertions);
    return 0;
}
