/* test_trager_completeness_torsion.c
 *
 * The second half of the Trager completeness suite (test_trager_completeness.c
 * holds the audit's witnesses and the public library): the general torsion
 * without an inert fibre and at high genus.
 *   - class numbers over GF(p^f) from the L-polynomial against direct counts;
 *   - GF(p^f) arithmetic (fieldGFq) and the native fq_nmod kernels against the
 *     package routines;
 *   - the order of one class mod p in an inert frame, a split frame, the
 *     record's own infinity and over GF(p^2), GF(p^3): equal (a class
 *     invariant; J(GF(p)) -> J(GF(p^f)) is injective);
 *   - verdicts with the new routes on and off, and the decline -> verdict
 *     witnesses (biquadratic covers), each checked against the radical engine.
 * Split from the first half to stay well inside the 120 s unit watchdog.
 */
#include "trager_test_utils.h"

static void setup(void) {
    char* s = tr_eval(
        "tcCls[r_] := Which[r === $Aborted, \"TIMEOUT\","
        "  ListQ[r] && MatchQ[r, {\"not elementary\", ___}], \"NONELEM\", ListQ[r], r, True, \"ELEM\"];"
        /* both settings of the new routes */
        "tcBoth[e_] := {Block[{}, tragerOption[\"SplitFrame\"] = False; tragerOption[\"ResidueExtension\"] = False;"
        "    tragerOption[\"InfinityFrame\"] = False; tragerOption[\"SecondPrimeUnbounded\"] = False; tragerOption[\"KedlayaLPolynomial\"] = False;"
        "    tcCls[TimeConstrained[ReleaseHold[e], 120, $Aborted]]],"
        "  Block[{}, tragerOption[\"SplitFrame\"] = True; tragerOption[\"ResidueExtension\"] = True;"
        "    tragerOption[\"InfinityFrame\"] = True; tragerOption[\"SecondPrimeUnbounded\"] = True; tragerOption[\"KedlayaLPolynomial\"] = True;"
        "    tcCls[TimeConstrained[ReleaseHold[e], 120, $Aborted]]]};"
        "True");
    free(s);
}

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
        "tcOrders[ctx_, p_, c_] := Block[{tcIn = True}, Module[{md1, md2, mdq, mdq3, mdi},"
        "  md1 = generalModPData[ctx, p];"
        "  md2 = Block[{generalSplitFrameForce = True}, generalModPData[ctx, p]];"
        "  mdi = Block[{generalInfinityFrameForce = True}, generalModPData[ctx, p]];"
        "  mdq = Block[{generalResidueDegreeForce = 2}, generalModPData[ctx, p]];"
        "  mdq3 = Block[{generalResidueDegreeForce = 3}, generalModPData[ctx, p]];"
        "  {KeyExistsQ[md1[\"Bp\"], \"infUnit\"], KeyExistsQ[md2[\"Bp\"], \"infUnit\"], mdq[\"F\"][\"Type\"], mdq[\"f\"],"
        "   Mod[mdq[\"h\"], md1[\"h\"]] === 0 && Mod[mdq3[\"h\"], md1[\"h\"]] === 0,"
        "   DeleteDuplicates[{generalOrderModP[md1, c], generalOrderModP[md2, c], generalOrderModP[mdq, c], generalOrderModP[mdq3, c],"
        "     If[mdi === None, generalOrderModP[md1, c], generalOrderModP[mdi, c]]}], mdi =!= None}]];"
        "True");
    free(s);
    TR_TRUE("(tragerOption[\"LazyClassNumber\"] = False; True)");
    TR_TRUE("MatchQ[Trager`TragerIntegrateCurve[x/((x^2 - 2) y), {y^2 - x^3 - 1, y}, x], {\"not elementary\", _}]");
    TR_TRUE("(tcC = degreeZeroBasis[tcCtx[\"degs\"]][[1, 2]]; tcOrders[tcCtx, 17, tcC] === {False, True, \"GFq\", 2, True, {9}, True})");
    TR_TRUE("tcOrders[tcCtx, 31, tcC] === {False, True, \"GFq\", 2, True, {3}, True}");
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
            " === {{\"implementation incomplete\", \"general torsion: no good primes in the bounded search of a restricted mode "
            "(the inert-frame preference or the former-scope options; the default scan is complete)\"}, \"NONELEM\"}");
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

#include <time.h>
#define TC_TIMED(fn) do { clock_t c0 = clock(); fn(); \
    fprintf(stderr, "  %-22s %6.2f s\n", #fn, (double)(clock() - c0) / CLOCKS_PER_SEC); } while (0)

/* ---- the current audit: the in-scope witnesses it found, now decided --- */

static void test_audit_current(void) {
    /* complex radical constants as Root objects (complexRadicalRoots): the
     * evaluator split ((-3)^(1/4))^2 into I Sqrt[3], Sqrt[3] outside
     * Q((-3)^(1/4)) (formerly Trager:constant-outside-field) */
    TR_TRUE("Trager`TragerIntegrate[1/((x - (-3)^(1/4)) Sqrt[x^3 + 1]), x][[1]] === \"not elementary\"");
    TR_TRUE("Trager`TragerIntegrate[1/((x - (-2)^(1/6)) Sqrt[x^3 + 1]), x][[1]] === \"not elementary\"");
    TR_TRUE("Trager`TragerIntegrate[1/((x - 1) Sqrt[x^3 + (-3)^(1/4)]), x][[1]] === \"not elementary\"");
    TR_TRUE("Trager`TragerIntegrate[1/((x - (1 + I)^(1/3)) Sqrt[x^3 + 1]), x][[1]] === \"not elementary\"");
    /* formerly internal gaussianRootObjectsCount */
    TR_TRUE("Trager`TragerIntegrate[Sqrt[1 + I]/((x - 2) Sqrt[x^3 + Sqrt[1 + I]]), x][[1]] === \"not elementary\"");
    /* answers mapped back to the radicals, verified */
    TR_TRUE("Module[{f = x (-3)^(1/4)/((x^2 - (-3)^(1/4)) Sqrt[x^4 + 1]), r}, r = Trager`TragerIntegrate[f, x];"
            " !ListQ[r] && FreeQ[r, Root] && PossibleZeroQ[D[r, x] - f]]");
    TR_TRUE("complexRadicalRoots[1/((x - (-3)^(1/4)) Sqrt[x^3 + 1]), x][[2]] === {Root[3 + #1^4 &, 4] -> (-3)^(1/4)}");
    TR_TRUE("complexRadicalRoots[1/((x - (-1)^(1/4)) Sqrt[x^3 + 1]), x][[2]] === {}");
    TR_TRUE("Block[{}, tragerOption[\"ComplexRadicalRoots\"] = False;"
            "  With[{r = Trager`TragerIntegrate[1/((x - (-3)^(1/4)) Sqrt[x^3 + 1]), x]},"
            "  tragerOption[\"ComplexRadicalRoots\"] = True; r[[1]] =!= \"not elementary\"]]");
    /* a complex Root constant with rational-radical residues: the relative
     * field Q[t]/(3 t^2 - 1) beside a literal Root (never reduced by the
     * evaluator) gave internal jacReduceNegativeDegree */
    TR_TRUE("Trager`TragerIntegrate[1/((x - Root[#^3 - 2 &, 2]) Sqrt[x^3 + 1]), x] === "
            "{\"not elementary\", \"residue divisor of infinite order: its orders modulo 11 and 23 disagree\"}");
    /* a FALSE certificate: rational residues +-1/2 gave the residue field Q
     * beside a literal Root, the principal generator came out as 1; the field
     * is K0 now (residueField, tragerOption["GeneralConstantsAbsoluteRoot"]) */
    TR_TRUE("Module[{f = D[Log[Sqrt[x^4 + 1] + Root[3 + #^4 &, 4] x^2], x], r}, r = Trager`TragerIntegrate[f, x];"
            " !ListQ[r] && PossibleZeroQ[D[r, x] - f]]");
    TR_TRUE("Module[{f = D[Log[Sqrt[x^4 + 1] + (-3)^(1/4) x^2], x], r}, r = Trager`TragerIntegrate[f, x];"
            " !ListQ[r] && PossibleZeroQ[D[r, x] - f]]");
    /* the K0 residue tower's embedding: N[Root] of a squarefree degree-16
     * polynomial with clustered roots did not converge (Root::conv; the Newton
     * tolerance moved with the working precision), internal
     * ResidueFieldK0Embedding */
    TR_TRUE("Trager`TragerIntegrate[(x - Sqrt[2])/((x^2 - 2 Sqrt[2] x + 3) Sqrt[x^4 + 1]), x][[1]] === \"not elementary\"");
    TR_TRUE("NumericQ[N[Root[2189366885353659740702689/117033789351264256 - 1932537603167504489273/107567821094912 #^2 + "
            "12030344985284183663/1581879721984 #^4 - 10780011519052935/5815734272 #^6 + 2862944140163/10061824 #^8 - "
            "8857995039/314432 #^10 + 8124383/4624 #^12 - 1073/17 #^14 + #^16 &, 1], 80]]");
    /* rational residues, genus 14: the radical torsion past its budget inside
     * the Q-basis construction went to the general engine instead of
     * Trager:logpart (tragerOption["LogPartPassFallback"]) */
    TR_TRUE("Trager`TragerIntegrate[1/(x Sqrt[x^29 + 2 x + 1]), x][[1]] === \"not elementary\"");
    /* the K0 route over Q(i) and Q(Sqrt[-3]): the constant field by I and its
     * radical atoms (tragerOption["GaussianConstantField"]); formerly
     * integralBasis and Trager:constant-outside-field */
    TR_TRUE("Trager`TragerIntegrateCurve[1/y, {y^4 + (x^3 + 1)^2, y}, x][[1]] === \"not elementary\"");
    TR_TRUE("Trager`TragerIntegrateCurve[1/((x - 2) y), {y^4 + (x^3 + 1)^2, y}, x][[1]] === \"not elementary\"");
    TR_TRUE("tcCls[Trager`TragerIntegrateCurve[1/(x y), {y^4 + (x^2 + 1)^2, y}, x]] === \"ELEM\"");
    TR_TRUE("tcCls[Trager`TragerIntegrateCurve[x/y, {y^2 + x^2, y}, x]] === \"ELEM\"");
    TR_TRUE("Trager`TragerIntegrateCurve[1/((x - 2) y), {y^6 + 3 (x^3 + 1)^2, y}, x][[1]] === \"not elementary\"");
    TR_TRUE("Trager`TragerIntegrateCurve[1/(x y), {(y^2 - x)^2 + (x^3 + 1)^2, y}, x][[1]] === \"not elementary\"");
    /* constants in the curve itself, declared by TragerIntegrateCurve
     * (tragerOption["CurveConstants"]); formerly integralBasis or past 90 s */
    TR_TRUE("Trager`TragerIntegrateCurve[1/((x - 2) y), {y^2 - x^3 + Sqrt[2], y}, x][[1]] === \"not elementary\"");
    TR_TRUE("Trager`TragerIntegrateCurve[1/((x - 2) y), {y^3 - I x^3 - 1, y}, x][[1]] === \"not elementary\"");
    TR_TRUE("tcCls[Trager`TragerIntegrateCurve[x/y, {y^2 - x^4 - Sqrt[3], y}, x]] === \"ELEM\"");
    TR_TRUE("tcCls[Trager`TragerIntegrateCurve[x/y, {y^2 - x^4 - Root[#^3 - # - 1 &, 1], y}, x]] === \"ELEM\"");
    TR_TRUE("Trager`TragerIntegrateCurve[Sqrt[2]/((x - 2) y), {y^3 - x^3 - 2, y}, x][[1]] === \"not elementary\"");
    TR_TRUE("Trager`TragerIntegrateCurve[1/((x - Root[#^3 - # - 1 &, 1]) y), {y^2 - x^3 - 1, y}, x][[1]] === \"not elementary\"");
    TR_TRUE("Block[{}, tragerOption[\"CurveConstants\"] = False;"
            "  With[{r = Trager`TragerIntegrateCurve[1/((x - 2) y), {y^2 - x^3 + Sqrt[2], y}, x]},"
            "  tragerOption[\"CurveConstants\"] = True; r === {\"failed\", \"integralBasis\"}]]");
    /* the real/imaginary split needs a curve over Q (conjugation must fix it) */
    TR_TRUE("curveOverQQ[y^2 - x^3 - 1, x, y] && !curveOverQQ[y^3 - x^3 - (-2)^(1/3), x, y]");
    /* the converted sites: the ids are gone from the package */
    TR_TRUE("Module[{src = StringJoin[ReadList[FileNameJoin[{Directory[], \"src\", \"internal\", \"trager\", #}], String] & /@"
            "  {\"Field.m\", \"Constants.m\", \"GeneralPipeline.m\"}]},"
            " !StringContainsQ[src, \"throwUnimplemented[\\\"Trager:constant-outside-field\\\"\"] &&"
            " !StringContainsQ[src, \"throwUnimplemented[\\\"TorsionModP:\"] &&"
            " !StringContainsQ[src, \"throwUnimplemented[\\\"TragerGeneral:constantField\\\"\"]]");
    /* a radical of a parameter is a new parameter now (tragerParamRadicals,
       docs/notes/TRAGER_PARAMETERS.md): decided; a radical of a multiple of a
       parameter keeps its site */
    TR_TRUE("Trager`TragerIntegrate[1/Sqrt[x^3 + Sqrt[tcA]], x][[1]] === \"not elementary\"");
    TR_TRUE("Trager`TragerIntegrate[1/Sqrt[x^3 + Sqrt[2 tcA]], x][[2]] === \"algebraic constant in the integrand (a number-field constant field)\"");
    /* still outside the claim (transcendental constants): their sites */
    TR_TRUE("Trager`TragerIntegrate[Sqrt[x]/(x + Pi + E), x][[2]] === \"integrand is not a rational function of x and the radical over Q\"");
}

int main(void) {
    tr_init();
    setup();
    TC_TIMED(test_class_numbers);
    TC_TIMED(test_gfq);
    TC_TIMED(test_frames);
    TC_TIMED(test_verdicts);
    TC_TIMED(test_native_gfq);
    TC_TIMED(test_audit_current);
    printf("trager_completeness_torsion: %d assertions passed\n", tr_assertions);
    return 0;
}
