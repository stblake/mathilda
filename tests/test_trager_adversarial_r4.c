/* test_trager_adversarial_r4.c
 *
 * Regression tests for the fourth adversarial review of Integrate's
 * Method -> "Trager" (docs/notes/TRAGER_ADVERSARIAL_R4.md, findings
 * R4-A01..R4-E07 and the soundness-hardening items).  One group per finding,
 * each its own ctest (argv[1] = the group name), so a slow group does not hide
 * a fast one.
 *
 * Values are compared exactly or to many digits at exact points (never
 * against a timing), so the suite is load-independent.  Antiderivatives are
 * checked by PossibleZeroQ (r4Anti) and, independently, by |D[F, x] - f| at
 * complex points to 40 digits (r4Num).
 */
#include "trager_test_utils.h"

static void define_helpers(void) {
    char* r = tr_eval(
        "Integrate[1/Sqrt[x^3 + 1], x, Method -> \"Trager\"]; "
        /* |D[F, x] - f| at five complex points, 40 digits */
        "r4Num[F_, f_] := With[{d = D[F, x] - f}, AllTrue[{37/17 + I/3, -5/7 + 2 I, -3 - I/5, 1/9 - 7 I/4, 11/3},"
        "  Function[p, With[{v = Quiet[N[d /. x -> p, 40]]}, NumberQ[v] && Abs[v] < 10^-25]]]]; "
        "r4Anti[f_, m_ : \"Trager\"] := Module[{F = Integrate[f, x, Method -> m]},"
        "  FreeQ[F, Integrate] && TrueQ[PossibleZeroQ[D[F, x] - f]] && r4Num[F, f]]; "
        "r4NonElem[f_, m_ : \"Trager\"] := Module[{F = Integrate[f, x, Method -> m]}, !FreeQ[F, Integrate]]; "
        /* an answer on a curve checked at points of every component (A01, D02) */
        "r4Curve[f_, F_] := Module[{G = Trager`TragerIntegrateCurve[f, {F, y}, x], d, n = Exponent[F, y]},"
        "  If[ListQ[G], G, d = D[G, x] - D[G, y] D[F, x]/D[F, y] - f;"
        "   Max[Flatten[Table[Abs[Quiet[N[d /. {x -> x0, y -> Root[Function[Evaluate[F /. {x -> x0, y -> #}]], k]}, 40]]],"
        "     {x0, {2/7, -5/3, 11/4 + I/3}}, {k, n}]]] < 10^-20]]; "
        "True");
    free(r);
}

/* R4-D01: the class-number memo was keyed by the unreduced curve, so a curve
 * over Q(Sqrt[2]) and the same spelling over Q(2^(1/4)) shared one entry
 * (different twists, different class numbers): the second integral depended
 * on the first.  Keyed on the reduced curve, both orders agree. */
static void test_d01(void) {
    char* r = tr_eval(
        "r4F1 = y^2 - x^5 - Sqrt[2] x - 1; "
        "r4D01a := Trager`TragerIntegrateCurve[1/((x - 2) y), {r4F1, y}, x]; "
        /* 2^(1/4) kept in the constant field: since R6-B01 a numeric
         * constant factor is pulled out of the integrand, which would leave
         * the curve over Q(Sqrt[2]) alone */
        "r4D01b := (Trager`Private`tragerOption[\"CurveConstantFactor\"] = False;"
        " With[{r = Trager`TragerIntegrateCurve[2^(1/4) x/((x - 3) y), {r4F1, y}, x]},"
        " Trager`Private`tragerOption[\"CurveConstantFactor\"] = True; r]); True");
    free(r);
    /* first order */
    TR_TRUE("MatchQ[r4D01a, {\"not elementary\", _}]");
    TR_TRUE("MatchQ[r4D01b, {\"not elementary\", _}]");
    /* the other order, from an empty memo */
    TR_TRUE("Trager`Private`generalClassNumberTable = <||>; MatchQ[r4D01b, {\"not elementary\", _}]");
    TR_TRUE("MatchQ[r4D01a, {\"not elementary\", _}]");
    /* the key carries the reduced curve: one curve, two constant fields, two keys */
    TR_TRUE("Length[Select[Keys[Trager`Private`generalClassNumberTable], #[[4]] === 7 &]] >= 2");
    TR_TRUE("MatchQ[Trager`TragerIntegrateCurve[1/((x - 3) y), {r4F1, y}, x], {\"not elementary\", _}] &&"
            " MatchQ[Trager`TragerIntegrateCurve[1/((x^2 - 2^(1/4)) y), {r4F1, y}, x], {\"not elementary\", _}]");
}

/* Hardening items 1-3: the holomorphic-residual certificate is checked
 * (holomorphicDifferentialQ, exact), the RootSum verifier of the curve entry is
 * an exact trace, and an integrand that is not a function on the curve is
 * declined (it gave a FALSE "not elementary": the assertion found it). */
static void test_hardening(void) {
    char* r = tr_eval(
        "r4B2 = Trager`Private`curveBasis[2, x^3 + 1, x]; r4B3 = Trager`Private`curveBasis[3, x^4 + 1, x];"
        " r4Q = Trager`Private`baseField[]; True");
    free(r);
    /* dx/y is holomorphic on y^2 = x^3 + 1; dx/((x - 2) y), x dx/y, dx/x, dx/y^3 are not */
    TR_EQ("Trager`Private`holomorphicDifferentialQ[r4Q, r4B2, #] & /@ {{0, 1/(x^3 + 1)}, {0, 1/((x - 2) (x^3 + 1))},"
          " {0, x/(x^3 + 1)}, {1/x, 0}, {0, 1/(x^3 + 1)^2}}", "{True, False, False, False, False}");
    /* genus 3: dx/y^2, x dx/y^2, dx/y holomorphic (ramified at infinity); x dx/y, dx/(x y^2) not */
    TR_EQ("Trager`Private`holomorphicDifferentialQ[r4Q, r4B3, #] & /@ {{0, 1/(x^4 + 1), 0}, {0, x/(x^4 + 1), 0},"
          " {0, 0, 1/(x^4 + 1)}, {0, 0, x/(x^4 + 1)}, {0, 1/(x (x^4 + 1)), 0}}", "{True, True, True, False, False}");
    /* the exact trace of a RootSum with a rational summand */
    TR_EQ("Trager`Private`rootSumTrace[#^3 - # - 1 &, Function[z, z^2/(z + 2)]]", "2/7");
    TR_TRUE("Together[Trager`Private`rootSumTrace[#^2 - 2 &, Function[z, (z u + 1)/(z + v)]] -"
            " Sum[(z u + 1)/(z + v), {z, {Sqrt[2], -Sqrt[2]}}]] === 0");
    TR_EQ("Trager`Private`rootSumTrace[#^2 - 2 &, Function[z, 1/(z^2 - 2)]]", "$Failed");
    /* a RootSum answer on a genus-1 curve, verified by the exact trace */
    TR_TRUE("Module[{g = Together[D[RootSum[#^3 - # - 1 &, # Log[yy[x] + # x] &], x] /. yy'[x] -> 3 x^2/(2 yy[x]) /. yy[x] -> y], G},"
            " G = Trager`TragerIntegrateCurve[g, {y^2 - x^3 - 1, y}, x]; !ListQ[G] && !FreeQ[G, RootSum] &&"
            " Trager`Private`curveAntiderivativeQ[g, G, y^2 - x^3 - 1, y, x]]");
    /* a radical of x beside y is not a function on the curve: declined, no verdict */
    TR_TRUE("MatchQ[Trager`TragerIntegrateCurve[(-9 x^4 + 6 x (1 + x^3) - 4 (1 + x^3)^(3/2) + 6 x^3 y)/"
            "(2 x^2 (1 + x^3) - 2 (1 + x^3)^2 - 2 x^3 y), {y^2 - x^3 - 1, y}, x], {_, s_String /; StringContainsQ[s, \"not a rational function\"]}]");
    /* certificates still come out */
    TR_TRUE("r4NonElem[1/((x^2 - 3) Sqrt[x^3 + 1])]");
    TR_TRUE("MatchQ[Trager`TragerIntegrateCurve[1/((x - 1) y), {y^3 + x y + x^4 + 1, y}, x], {\"not elementary\", _}]");
}

/* R4-C01: the radical trace certificate is off over algebraic constants and
 * the Q-basis construction over the splitting field did not finish; the
 * component's remainder goes to the general engine (constant-aware). */
static void test_c01(void) {
    TR_TRUE("r4NonElem[1/((x^3 - x - Sqrt[2]) Sqrt[x^3 + 1])]");
    TR_TRUE("r4NonElem[1/((x^3 - x - I) Sqrt[x^3 + 1])]");
    TR_TRUE("r4NonElem[1/((x^2 - x - Sqrt[2]) (x^3 + 1)^(1/3))]");
    /* elementary with irrational residues over Q(Sqrt[2], Sqrt[3], Sqrt[5]) */
    TR_TRUE("r4Anti[D[Sqrt[3] Log[(Sqrt[x^3 + 1] + Sqrt[3] x + Sqrt[2])/(Sqrt[x^3 + 1] - Sqrt[3] x - Sqrt[2])]"
            " + Log[Sqrt[x^3 + 1] + Sqrt[5] x + 1] - Log[Sqrt[x^3 + 1] - Sqrt[5] x + 1], x]]");
}

/* R4-C02: the general fallback past the radical torsion's budget was off
 * with constants (and read the radical before declaring them). */
static void test_c02(void) {
    TR_TRUE("MatchQ[Trager`Private`generalTorsionFallback[1/((x^2 - x - Sqrt[2]) Sqrt[x^9 + 1]), x, \"Trager\"], {\"not elementary\", _}]");
    TR_TRUE("r4NonElem[1/((x^2 - x - Sqrt[2]) Sqrt[x^9 + 1])]");
}

/* R4-C07 (Combot 2021 review): the trace certificate factors the residue
 * polynomial over Q(gamma) by its predicted pattern (the gcds with the
 * cyclotomic pieces of Z^e - gamma^e, then a cofactor certified irreducible by
 * degrees modulo primes of degree 1), not by Trager's norm factorisation.  The
 * factors must be exactly those of factorOverField; the verdicts unchanged. */
static void test_c07(void) {
    char* r = tr_eval(
        "Module[{Rz = Trager`Private`residuePolynomial[1, x^10 - x - 1, 2, x^3 + 1, x, Z], q},"
        "  q = Trager`Private`tragerMonic[Rz, Z];"
        "  r4K = Trager`Private`fieldNF[r4t, q /. Z -> r4t, None]; r4q = q; r4e = Trager`Private`residueSymmetry[Rz, Z]]; True");
    free(r);
    /* the predicted pattern Z - gamma, Z + gamma, degree-18 cofactor; the
     * same monic factors as factorOverField */
    TR_TRUE("Module[{a = Trager`Private`traceFactorsOverField[r4K, r4t, {r4q}, Z, r4e], b},"
            " b = Trager`Private`factorOverField[r4K, r4q, Z];"
            " Sort[Exponent[#, Z] & /@ a] === {1, 1, 18} &&"
            " Sort[Trager`Private`kc[r4K, #] & /@ a] === Sort[Trager`Private`kc[r4K, #] & /@ b]]");
    /* the degree certificate proves irreducibility, and never "proves" a
     * reducible polynomial irreducible */
    TR_TRUE("Trager`Private`certifiedIrreducibleQ[r4K, Trager`Private`kExactQuo[r4K, r4q, Z^2 - r4t^2, Z], Z]");
    TR_FALSE("Trager`Private`certifiedIrreducibleQ[r4K, r4q, Z]");
    TR_FALSE("Trager`Private`certifiedIrreducibleQ[r4K, Expand[(Z^2 - r4t) (Z^3 + r4t Z + 1)], Z]");
    TR_TRUE("Trager`Private`cyclotomicCoefficients[12] === {1, 0, -1, 0, 1}");
    /* the witness and Combot's family stay non-elementary */
    TR_TRUE("r4NonElem[1/((x^10 - x - 1) Sqrt[x^3 + 1])]");
    TR_TRUE("r4NonElem[1/((x^6 + x - 3) (x^2 + 118)^(1/3))]");
    TR_TRUE("r4NonElem[1/((x^7 + x - 3) (x^2 + 118)^(1/3))]");
    /* an elementary integrand with a reducible trace pattern still answers */
    TR_TRUE("r4Anti[D[Log[x + Sqrt[x^3 + 1]], x]]");
}

/* R4-C04: the cascade's algebraic-constant stage resumes after its budget. */
static void test_c04(void) {
    /* the certificate is announced (Integrate::nonelem) even when the
     * budgeted run expires at once: the stage is resumed */
    TR_TRUE("MatchQ[Check[Block[{$TragerCascadeBudget = 1/1000}, Integrate[1/((x^2 - x - Sqrt[3]) Sqrt[x^7 + 2]), x]], $Failed,"
            " Integrate::nonelem], $Failed]");
    TR_TRUE("MatchQ[Check[Block[{$TragerCascadeBudget = 1/1000}, Integrate[1/((x^2 - x - Sqrt[2]) Sqrt[x^3 + 1]), x]], $Failed,"
            " Integrate::nonelem], $Failed]");
}

/* R4-D03: fieldOfRoot over constants of several bases (Sqrt[2] in the curve,
 * 3^(1/3) in the integrand): the primitive element by the norm over K0. */
static void test_d03(void) {
    TR_TRUE("MatchQ[Trager`TragerIntegrateCurve[1/((x - 3^(1/3)) y), {y^2 - x^5 - Sqrt[2] x - 1, y}, x], {\"not elementary\", _}]");
}

/* R4-A01 / D02: curves over Q (or over their own constants) that split over a
 * larger constant field.  Lines y = r(x, c): one integration over Q(s)(x), s
 * -> gamma(x, y); checked here independently at points of every component. */
static void test_a01(void) {
    TR_TRUE("r4Curve[1/(x (y + 1)), Expand[(y + x^2 - 1)^3 - 2 x^3]]");
    TR_TRUE("r4Curve[1/(x y), -1 - x - x^2 + 2 x^3 + x^5 - x^6 + y + 4 x y - x^4 y - 2 y^2 - 3 x y^2 + y^3]");
    TR_TRUE("r4Curve[1/(x (y + 1)), y^3 - 2 x^3]");
    TR_TRUE("r4Curve[1/(x y), Expand[(y - 1)^3 - 2 x^3]]");
    /* the curve's own constants (D02): K0 over Q(Sqrt[2]) */
    /* y^7/(x + 1)^3 modulo the curve; since v0.7296 (the Q(s) route) the
     * reduced spelling Sqrt[2] y^3/(x + 1) */
    TR_TRUE("With[{G = Trager`TragerIntegrateCurve[1/y, {y^4 - Sqrt[2] (x + 1)^2, y}, x]},"
            " PolynomialRemainder[Numerator[Together[G - y^7/(x + 1)^3]], y^4 - Sqrt[2] (x + 1)^2, y] === 0 && LeafCount[G] <= 20]");
    TR_TRUE("MatchQ[Trager`TragerIntegrateCurve[y/(x^3 + 1), {y^4 - Sqrt[2] (x^3 + 1)^2, y}, x], {\"not elementary\", _}]");
}

/* R4-E01/E02 (W4): several components with irrational residues -- the log
 * part on the whole curve (one residue polynomial, one log part). */
static void test_e01(void) {
    char* r = tr_eval(
        "r4E01[m_] := With[{y = (x^2 + 3)^(1/m)}, Together[D[Sqrt[2] Log[(y + Sqrt[2] x)/(y - Sqrt[2] x)], x]]]; True");
    free(r);
    TR_TRUE("Module[{f = r4E01[5], F}, F = Integrate[f, x, Method -> \"Trager\"];"
            " TrueQ[PossibleZeroQ[D[F, x] - f]] && r4Num[F, f] && LeafCount[F] < 300]");
    TR_TRUE("Module[{f = r4E01[3], F}, F = Integrate[f, x, Method -> \"Trager\"];"
            " TrueQ[PossibleZeroQ[D[F, x] - f]] && r4Num[F, f] && LeafCount[F] < 200 && MemberQ[tragerLogRoutes, \"WholeCurve\"]]");
    TR_TRUE("Module[{f = Together[D[Log[x + Sqrt[2] + (x^3 + 1)^(1/3)] + x (x^3 + 1)^(1/3), x]], F},"
            " F = Integrate[f, x, Method -> \"Trager\"]; TrueQ[PossibleZeroQ[D[F, x] - f]] && LeafCount[F] <= 30]");
}

/* R4-C03 (W5): x^(k-1) g(x^k) with k from the gcd of the exponents of x. */
static void test_c03(void) {
    TR_EQ("Trager`Private`xPowerCandidates[1/(x (x^7 + 1)^(1/11)), x]", "{7}");
    TR_EQ("Trager`Private`xPowerCandidates[x^5/(x^12 + 1)^(1/3), x]", "{6, 3, 2}");
    TR_EQ("Trager`Private`xPowerCandidates[1/(x (x^7 + x + 1)^(1/11)), x]", "{}");
    TR_TRUE("r4Anti[1/(x (x^7 + 1)^(1/11))]");
    TR_TRUE("r4Anti[1/(x (x^7 + 1)^(1/13))]");
}

/* R4-B01/B02 (W5): radicands sharing irreducible factors, a locally
 * constant unit per radicand. */
static void test_b01(void) {
    TR_TRUE("r4Anti[1/(Sqrt[1/x] + Sqrt[x])]");
    TR_TRUE("r4Anti[1/(1 + Sqrt[1/x] + Sqrt[x])]");
    TR_TRUE("r4Anti[1/(1 + Sqrt[-x] + Sqrt[x])]");
    TR_TRUE("r4Anti[(-x)^(1/3)/(x (x^(1/3) + 1))]");
    TR_TRUE("r4Anti[1/(1 + Sqrt[-2 x] + Sqrt[x])]");
}

/* R4-C06 (W5): a Root object of x is a function on the curve of its
 * polynomial; the answer is checked there (D of a Root of x is not formed). */
static void test_c06(void) {
    TR_TRUE("Module[{rt = Root[#^5 + x # + 1 &, 1], F}, F = Integrate[rt, x, Method -> \"Trager\"];"
            " FreeQ[F, Integrate] && Trager`Private`curveAntiderivativeQ[yr, F /. rt -> yr, yr^5 + x yr + 1, yr, x]]");
    TR_TRUE("Module[{rt = Root[#^3 - x # - 1 &, 1], F}, F = Integrate[x rt^2, x, Method -> \"Trager\"];"
            " FreeQ[F, Integrate] && Trager`Private`curveAntiderivativeQ[x yr^2, F /. rt -> yr, yr^3 - x yr - 1, yr, x]]");
    TR_TRUE("r4NonElem[1/Root[#^3 + x # + x^4 + 1 &, 1]]");
}

/* R4-E04 (W7): no ArcTanh[ComplexInfinity] when N + D = 0 modulo the curve. */
static void test_e04(void) {
    TR_TRUE("Module[{f = (3 x - 3 (1 + x^3)^(1/3))/(2 (1 + x^3)^(2/3)), F}, F = Integrate[f, x, Method -> \"TragerKauers\"];"
            " FreeQ[F, ComplexInfinity | Indeterminate] && TrueQ[PossibleZeroQ[D[F, x] - f]] && NumberQ[N[F /. x -> 2]]]");
    TR_TRUE("Module[{f = (3 x - 3 (2 + x^3)^(1/3))/(2 (2 + x^3)^(2/3)), F}, F = Integrate[f, x, Method -> \"TragerKauers\"];"
            " FreeQ[F, ComplexInfinity | Indeterminate] && TrueQ[PossibleZeroQ[D[F, x] - f]]]");
}

/* R4-B04 (W8): King's rule's midpoint probe leaked Power::infy and
 * Infinity::indet past Check. */
static void test_b04(void) {
    TR_TRUE("Check[Integrate[Sqrt[1 + 1/x]/(x + 2), {x, -1, 1}]; True, False]");
}

/* R4-D02: curves split over Qbar with constants in the equation, components
 * of degree 2 in y.  Each was an internal failure or a decline; now one
 * integration over Q(s), s a primitive element of K0, then s -> thetaFn(x, y)
 * (genericComponentAnswer).  Checked independently at points of EVERY
 * component (r4Curve, from a01): the substitution is what could go wrong on a
 * conjugate component.  Also the prerequisite (the general engine over Q(s)
 * leaked its residue generator) and the complex conjugate components of the
 * sextic (ConstantOutsideResidueField: F1's coefficients now in K0's Root). */
static void test_d02(void) {
    TR_TRUE("r4Curve[1/(x y), y^4 - 3 Sqrt[2] (x^3 + 1)^2]");
    TR_TRUE("r4Curve[1/(x y), y^6 - Sqrt[2] (x^3 + 1)^3]");
    TR_TRUE("r4Curve[1/(x y), y^4 - I (x^3 + 1)^2]");
    TR_TRUE("r4Curve[1/(x y), y^4 - 2 (x^3 + 1)^2]");
    /* compact: radicands in K(c), not cubics in Sqrt[2] + gamma */
    TR_TRUE("LeafCount[Trager`TragerIntegrateCurve[1/(x y), {y^4 - 3 Sqrt[2] (x^3 + 1)^2, y}, x]] < 200");
    /* over Q(s): no residue generator escapes (generalCurveVerification) */
    TR_TRUE("r4Curve[1/(x y), y^2 - s (x^3 + 1) /. s -> 3]");
    TR_TRUE("With[{G = Trager`TragerIntegrateCurve[1/(x y), {y^2 - s (x^3 + 1), y}, x]}, !ListQ[G] && !FreeQ[G, RootSum]]");
    TR_TRUE("!ListQ[Trager`TragerIntegrateCurve[1/(x y), {y^3 - s (x^2 + 1), y}, x]]");
    /* the complex components of the sextic integrate over their own K0 */
    TR_TRUE("Block[{Trager`Private`tragerAlgConstants = {Sqrt[2]}}, Module[{cfs = Trager`Private`generalConstantField["
            "y^6 - Sqrt[2] (x^3 + 1)^3, y, x, True]}, Length[cfs] === 3 && AllTrue[cfs, FreeQ[#[\"F1\"], Power[-1, _]] &]]]");
    /* the certificate on the same curve is unchanged */
    TR_TRUE("MatchQ[Trager`TragerIntegrateCurve[y/(x^3 + 1), {y^4 - Sqrt[2] (x^3 + 1)^2, y}, x], {\"not elementary\", _}]");
}

/* kLCM over a number field (found after R4, v0.7297): the lcm of the
 * derivation's denominators over Q[t]/(mu) was PolynomialLCM over Q[z, t],
 * which ignores mu, so every curve over a number field with a singular point
 * at an irrational point was an internal failure
 * (generalCurveDerivationDenominatorNotSquarefree); the Q analogues were
 * decided. */
static void test_nflcm(void) {
    TR_TRUE("Trager`Private`kLCM[Trager`Private`fieldNF[t, t^2 - 2, Sqrt[2]], {z - t, z^2 - 2}, z] === -2 + z^2");
    char* r = tr_eval(
        "r4N1 = y^3 + y^2 + Expand[(x^2 - 2) (x - Sqrt[2])]; "
        "r4N2 = y^3 + y^2 + Expand[(x^2 - 2) (x - Sqrt[2]) (x^3 + 1)]; True");
    free(r);
    TR_TRUE("r4Curve[1/((x - 2) y), r4N1]");
    TR_TRUE("MatchQ[Trager`TragerIntegrateCurve[1/((x - 2) y), {r4N2, y}, x], {\"not elementary\", _}]");
    /* an answer forced by construction: D[Log[x + y]] on the curve */
    TR_TRUE("r4Curve[Together[D[Log[x + y], x] - D[Log[x + y], y] D[r4N1, x]/D[r4N1, y]], r4N1]");
}

#define R4_GROUP(name, fn) \
    if (all || strcmp(g, name) == 0) { fn(); printf("  %s ok\n", name); fflush(stdout); }

int main(int argc, char** argv) {
    const char* g = argc > 1 ? argv[1] : "all";
    int all = strcmp(g, "all") == 0;
    tr_init();
    define_helpers();
    R4_GROUP("d01", test_d01);
    R4_GROUP("hardening", test_hardening);
    R4_GROUP("c01", test_c01);
    R4_GROUP("c02", test_c02);
    R4_GROUP("c04", test_c04);
    R4_GROUP("d03", test_d03);
    R4_GROUP("a01", test_a01);
    R4_GROUP("d02", test_d02);
    R4_GROUP("nflcm", test_nflcm);
    R4_GROUP("e01", test_e01);
    R4_GROUP("c03", test_c03);
    R4_GROUP("b01", test_b01);
    R4_GROUP("c06", test_c06);
    R4_GROUP("e04", test_e04);
    R4_GROUP("b04", test_b04);
    R4_GROUP("c07", test_c07);
    printf("trager_adversarial_r4 (%s): %d assertions passed\n", g, tr_assertions);
    return 0;
}
