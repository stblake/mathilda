/* test_trager_completeness.c
 *
 * The completeness audit of Trager's algorithm (docs/notes/TRAGER_PLAN.md,
 * "Completeness audit (current)"; the verdict of every in-scope witness the
 * current audit found is asserted by test_audit_current in
 * test_trager_completeness_torsion.c, for the 120 s unit watchdog).  Two parts:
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
        "    tragerOption[\"InfinityFrame\"] = False; tragerOption[\"SecondPrimeUnbounded\"] = False; tragerOption[\"KedlayaLPolynomial\"] = False;"
        "    tcCls[TimeConstrained[ReleaseHold[e], 120, $Aborted]]],"
        "  Block[{}, tragerOption[\"SplitFrame\"] = True; tragerOption[\"ResidueExtension\"] = True;"
        "    tragerOption[\"InfinityFrame\"] = True; tragerOption[\"SecondPrimeUnbounded\"] = True; tragerOption[\"KedlayaLPolynomial\"] = True;"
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
    /* formerly Trager:algebraic-constant (Constants.m), no primitive element
     * from ToNumberField: now "not elementary" (test_trager_primitive_element) */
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
    /* a constant inside the radicand beside a parameter (the curve itself
     * over Q(tcA)(Sqrt[5])): formerly Trager:parameters-with-constants; the
     * constant taken as a further parameter, the answer specialised and
     * verified (tragerConstantsAsParameters, round 4) */
    TR_TRUE("tcCls[Trager`TragerIntegrate[(2 x + Sqrt[5])/((x^2 + Sqrt[5] x + tcA) Sqrt[x^2 + Sqrt[5] x + tcA]), x]] === \"ELEM\"");
    /* a generic certificate proves nothing at the constant; the certificate
     * at a good point (tcA0, Sqrt[2]) over Q(Sqrt[2]) does (Theorem GC,
     * round 5, src/internal/trager/ConstPoint.m) */
    TR_TRUE("MatchQ[Trager`TragerIntegrate[1/((x - tcA) Sqrt[x^3 + Sqrt[2]]), x], {\"not elementary\", _String?(StringContainsQ[#, \"Theorem GC\"] &)}]");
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
            "{\"not elementary\", \"residue divisor of infinite order: its orders modulo 5 and 7 disagree\"}");
    /* (with the p-adic L-polynomial the first prime is 5, a degree-1 prime;
     * without it, 3 over GF(9) on the record's own infinity) */
    TR_TRUE("Block[{}, tragerOption[\"KedlayaLPolynomial\"] = False;"
            " With[{r = Trager`TragerIntegrateCurve[1/((x - 2) y), {y^2 - (x^27 + x + 1), y}, x]},"
            "  tragerOption[\"KedlayaLPolynomial\"] = True;"
            "  r === {\"not elementary\", \"residue divisor of infinite order: its orders modulo 3 and 5 disagree\"}]]");
    /* genus 20, 3^20 > 4*10^7: the class number at the first prime by
     * Kedlaya's algorithm (formerly no first prime) */
    TR_TRUE("Module[{a = AlgebraicCurve[y^2 - (x^41 + x + 1), {x, y}][\"LPolynomial\", Modulus -> 11]},"
            " Length[a] === 41 && a[[41]] === 11^20]");
    /* (the verdict, 47 s: test_trager_torsion_stress, nightly) */
    /* Q(i) constants on a curve over Q (formerly internal kInvNotUnit): split
     * into real and imaginary parts over Q, conjugation being an automorphism */
    TR_TRUE("Trager`TragerIntegrateCurve[I/((x - 2) y), {y^3 - x^3 - 2, y}, x][[1]] === \"not elementary\"");
    TR_TRUE("tcCls[Trager`TragerIntegrateCurve[(1 + 2 I) (x^2 - 1)/((x^2 + 1) y), {y^2 - x^4 - 1, y}, x]] === \"ELEM\"");
    TR_TRUE("gaussianParts[(x + I)/(x - 2 I)] === {(x^2 - 2)/(x^2 + 4), 3 x/(x^2 + 4)}");
    /* a reducible curve: said so (formerly the van Hoeij basis declined with
     * the opaque "integralBasis"; C16) */
    TR_TRUE("MatchQ[Trager`TragerIntegrateCurve[1/y, {y^2 - x^2, y}, x], {\"failed\", s_String /; StringContainsQ[s, \"reducible\"]}]");
    /* internal only: the radical torsion's search bound grows (Jacobian.m) */
    TR_TRUE("Trager`TragerIntegrate[1/((x - 2) Sqrt[x^9 + 5 x + 3]), x][[1]] === \"not elementary\"");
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
    TR_TRUE("MatchQ[Trager`CatchTrager[throwDecline[\"z\"]], Trager`TragerFailure[\"Decline\", \"z\", _]]");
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
    TC_TIMED(test_public_library);
    printf("trager_completeness: %d assertions passed\n", tr_assertions);
    return 0;
}
