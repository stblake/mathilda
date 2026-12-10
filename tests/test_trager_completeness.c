/* test_trager_completeness.c
 *
 * The completeness audit of Trager's algorithm (docs/notes/TRAGER_PLAN.md,
 * "Completeness audit (current)":
 * test_audit_current asserts the verdict of every in-scope witness the
 * current audit found).  Two parts:
 *
 *   1. Witnesses of the remaining "implementation incomplete" sites and
 *      declines: each integrand asserts the CURRENT verdict, so that a fix
 *      flips it visibly (the assertion then fails and is updated with the
 *      new verdict, and the site leaves BASELINE_M in
 *      tools/check_bronstein_completeness.py).
 *
 *   2. (in test_trager_completeness_torsion.c) The general torsion without an
 *      inert fibre (follow-up (d)):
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
        "    tragerOption[\"InfinityFrame\"] = False; tragerOption[\"SecondPrimeUnbounded\"] = False;"
        "    tcCls[TimeConstrained[ReleaseHold[e], 120, $Aborted]]],"
        "  Block[{}, tragerOption[\"SplitFrame\"] = True; tragerOption[\"ResidueExtension\"] = True;"
        "    tragerOption[\"InfinityFrame\"] = True; tragerOption[\"SecondPrimeUnbounded\"] = True;"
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
    /* formerly Trager:logpart (Pipeline.m, over Q(parameters)): the
     * non-elementary half by a trace certificate at a good specialisation
     * (paramTraceCertificate); "ParamTraceCertificate" -> False restores it */
    TR_TRUE("Trager`TragerIntegrate[1/((1 + tcA + x^2) (1 + x^3)^(1/4)), x][[1]] === \"not elementary\"");
    TR_TRUE("StringContainsQ[Trager`TragerIntegrate[1/((1 + tcA + x^2) (1 + x^3)^(1/4)), x][[2]], \"good specialisation\"]");
    TR_TRUE("Block[{}, tragerOption[\"ParamTraceCertificate\"] = False;"
            "  With[{r = Trager`TragerIntegrate[1/((1 + tcA + x^2) (1 + x^3)^(1/4)), x]},"
            "  tragerOption[\"ParamTraceCertificate\"] = True; r[[1]] === \"implementation incomplete\"]]");
    /* the same shape with a second parameter, and over a genus-1 curve */
    TR_TRUE("Trager`TragerIntegrate[1/((tcA + tcB x + x^2) (1 + x^3)^(1/4)), x][[1]] === \"not elementary\"");
    /* soundness: elementary integrals over Q(a) whose residues span a field
     * larger than one residue's (degrees {2, 2}) are still answered, and the
     * answers differentiate back */
    TR_TRUE("Module[{mk, f, r}, mk[y_, ss_] := Together[Sum[With[{s = Sqrt[c]},"
            "  D[s Log[y + s x] - s Log[y - s x], x]], {c, ss}]];"
            "  AllTrue[{mk[Sqrt[x^3 + 1], {tcA + 1, tcA + 2}], mk[Sqrt[x^3 + tcA], {2, 3}],"
            "    mk[Sqrt[x^4 + 1], {tcA, tcA + 3}]},"
            "   (r = Trager`TragerIntegrate[#, x]; !ListQ[r] && PossibleZeroQ[D[r, x] - #]) &]]");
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
    /* formerly TorsionGeneral:no-good-primes at genus 13 (p^g > 4*10^7 from
     * p = 5): only the first prime of a pair needs its class number (p = 3,
     * 3^13 ~ 1.6*10^6, over GF(9) on the record's own infinity), the second
     * reads none (the Weil bound) */
    TR_TRUE("Trager`TragerIntegrateCurve[1/((x - 2) y), {y^2 - (x^27 + x + 1), y}, x] === "
            "{\"not elementary\", \"residue divisor of infinite order: its orders modulo 3 and 5 disagree\"}");
    /* still no first prime: genus 20, 3^20 > 4*10^7 */
    TR_TRUE("Trager`TragerIntegrateCurve[1/((x - 2) y), {y^2 - (x^41 + x + 1), y}, x][[1]] === \"implementation incomplete\"");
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
    /* still outside the claim (parameters, transcendental constants): their sites */
    TR_TRUE("Trager`TragerIntegrate[1/Sqrt[x^3 + Sqrt[tcA]], x][[2]] === \"algebraic constant in the integrand (a number-field constant field)\"");
    TR_TRUE("Trager`TragerIntegrate[Sqrt[x]/(x + Pi + E), x][[2]] === \"integrand is not a rational function of x and the radical over Q\"");
}

/* ---- part 2: torsion without an inert fibre ---------------------------- */





/* ---- native GF(p^f) kernels against the package routines ---------------- */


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
    TC_TIMED(test_audit_current);
    TC_TIMED(test_public_library);
    printf("trager_completeness: %d assertions passed\n", tr_assertions);
    return 0;
}
