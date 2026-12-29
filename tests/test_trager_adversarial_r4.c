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

/* R4-D04 (cost tag of D03): K0 = Q(Sqrt[2], Sqrt[3], I) of degree 8, the residues
 * +-1/Sqrt[G(Sqrt[3] + I)] of degree 16.  The norm of the residue factor was
 * taken one radical atom at a time, Sqrt[6] counted as a fourth atom: a norm of
 * degree 256 whose factors of degree 128 were isolated numerically (over 600 s).
 * Over constNF[] it has degree 16.  Verdicts in both spellings, and the
 * per-atom norm (the option) giving the same roots on a small case. */
static void test_d04(void) {
    TR_TRUE("MatchQ[Trager`TragerIntegrateCurve[1/((x - Sqrt[3] - I) y), {y^2 - x^5 - Sqrt[2] x - 1, y}, x], {\"not elementary\", _}]");
    TR_TRUE("MatchQ[Trager`TragerIntegrate[1/((x - Sqrt[3] - I) Sqrt[x^5 + Sqrt[2] x + 1]), x], {\"not elementary\", _}]");
    TR_TRUE("MatchQ[Trager`TragerIntegrate[1/((x - Sqrt[3] - I) Sqrt[x^3 + 1]), x], {\"not elementary\", _}]");
    /* the one-step norm and the per-atom norm give the same Root objects */
    TR_TRUE("Module[{q = Z^2 - (1 + Sqrt[2] + Sqrt[6] I)}, Block[{Trager`Private`tragerAlgConstants = {Sqrt[2], Sqrt[3]},"
            " Trager`Private`tragerConstantI = True}, Sort[Trager`Private`gaussianRootObjects[q, Z]] === "
            " Sort[Trager`WithTragerOptions[{\"ConstantFieldNorm\" -> False}, Trager`Private`gaussianRootObjects[q, Z]]]]]");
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
    /* the answers in the small form: one RootSum over the poles in
     * t = (a u + b)^(1/N), logands t - gamma (linearRadicandRootSum), where
     * the radical engine's answer has a RootSum or more than 256 leaves.
     * At v0.7320 1/(x (x^24 + 1)^(1/24)) had 1503 leaves, (x^2 + 1)^(1/50)/x
     * 1562, 1/(x (x^7 + 1)^(1/11)) 252, (x + 1)^(1/12)/x 296. */
    char* r = tr_eval(
        "c03f = {1/(x (x^24 + 1)^(1/24)), (x^2 + 1)^(1/50)/x, 1/(x (x^7 + 1)^(1/11)), (x + 1)^(1/12)/x, 1/(x (x^4 + 1)^(1/4))};"
        " c03F = Integrate[#, x, Method -> \"Trager\"] & /@ c03f; True");
    free(r);
    TR_TRUE("AllTrue[Range[5], TrueQ[PossibleZeroQ[D[c03F[[#]], x] - c03f[[#]]]] && r4Num[c03F[[#]], c03f[[#]]] &]");
    /* 1/(x (x^4 + 1)^(1/4)): 29 -> 27 since the common factor of (2 ArcTan - 2 ArcTanh)/4 is taken out */
    TR_EQ("LeafCount /@ c03F[[{1, 2, 3, 5}]]", "{33, 43, 33, 27}");
    TR_TRUE("Cases[c03F[[1]], Log[a_] :> a, Infinity] === {(x^24 + 1)^(1/24) - #1} &&"
            " Cases[c03F[[2]], Log[a_] :> a, Infinity] === {(x^2 + 1)^(1/50) - #1} &&"
            " Cases[c03F[[3]], Log[a_] :> a, Infinity] === {(x^7 + 1)^(1/11) - #1}");
    /* (x + 1)^(1/12)/x: the radical engine's real answer is under 256 leaves
     * since its ArcTan arguments are cancelled over the constant field (206;
     * 296 at v0.7320), so it is kept, without a RootSum */
    TR_TRUE("FreeQ[c03F[[4]], RootSum] && LeafCount[c03F[[4]]] <= 256");
    /* factors of degree <= 2 keep the real form */
    TR_TRUE("FreeQ[c03F[[5]], RootSum]");
    /* the same value on the real line: F(b) - F(a) against NIntegrate on both
     * sides of the pole at 0, at exact end points */
    TR_TRUE("AllTrue[{{1, {{-3, -1/10}, {-9/10, -1/20}, {1/10, 9/10}, {1/2, 4}}}, {4, {{-9/10, -1/10}, {1/10, 9/10}, {1/2, 4}}}},"
            " Function[c, AllTrue[c[[2]], Function[iv, Abs[N[(c03F[[c[[1]]]] /. x -> iv[[2]]) - (c03F[[c[[1]]]] /. x -> iv[[1]]), 30] -"
            "   NIntegrate[c03f[[c[[1]]]], {x, iv[[1]], iv[[2]]}, WorkingPrecision -> 30]] < 10^-15]]]]");
    /* a moderate real form on binomial poles is kept: x^(1/3)/(1 + x^2) */
    TR_TRUE("FreeQ[Integrate[x^(1/3)/(1 + x^2), x, Method -> \"Trager\"], RootSum]");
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

/* R4-E08 (M1): no canonical logand in K[x,y]/(F).  Every Log/ArcTan/ArcTanh
 * argument is one element Sum q_i(x) y^i of the function field over at most a
 * polynomial denominator (canonicalLogands, LogToArcTan.m): Schultz's order-29
 * example was -Log of a quotient of seven factors (radical factors to the
 * powers 8, 8, 4, 2), the compact generator multiplied as a product; it is
 * now Log[p + q y] with Schultz's p (degree 29; his printed x^21 coefficient
 * 4500490 is a typo for 45004902) and q (degree 26), p^2 - q^2 F = 2^54. */
static void test_e08(void) {
    char* r = tr_eval(
        "r4SF = x^6 + 4 x^5 + 6 x^4 - 12 x^3 + 33 x^2 - 16 x; r4Sy = Sqrt[r4SF];"
        " r4Sf = (29 x^2 + 18 x - 3)/r4Sy;"
        " r4Sp = x^29 + 40x^28 + 776x^27 + 9648x^26 + 85820x^25 + 578480x^24 + 3058536x^23 + 12979632x^22 + 45004902x^21"
        "  + 129708992x^20 + 317208072x^19 + 675607056x^18 + 1288213884x^17 + 2238714832x^16 + 3548250712x^15"
        "  + 5097069328x^14 + 6677210721x^13 + 8106250392x^12 + 9056612528x^11 + 8991685504x^10 + 7944578304x^9"
        "  + 6614046720x^8 + 4834279424x^7 + 2374631424x^6 + 916848640x^5 + 638582784x^4 - 279969792x^3"
        "  - 528482304x^2 + 150994944x - 134217728;"
        " r4Sq = x^26 + 38x^25 + 699x^24 + 8220x^23 + 68953x^22 + 436794x^21 + 2161755x^20 + 8550024x^19"
        "  + 27506475x^18 + 73265978x^17 + 165196041x^16 + 324386076x^15 + 570906027x^14 + 914354726x^13"
        "  + 1326830817x^12 + 1731692416x^11 + 2055647184x^10 + 2257532160x^9 + 2246693120x^8 + 1939619840x^7"
        "  + 1494073344x^6 + 1097859072x^5 + 640024576x^4 + 207618048x^3 + 95420416x^2 + 50331648x - 50331648;"
        /* the radical occurrences of each Log/ArcTan/ArcTanh argument */
        " r4Rads[F_] := Count[#, Power[b_, _Rational] /; !FreeQ[b, x], {0, Infinity}] & /@"
        "  Cases[F, (Log | ArcTan | ArcTanh)[u_] /; !FreeQ[u, x] :> u, {0, Infinity}]; True");
    free(r);
    TR_EQ("Expand[r4Sp^2 - r4Sq^2 r4SF]", "18014398509481984");
    /* Trager and TragerKauers: one logarithm of p + q y, one radical.  (p + q y
     * is also h^2/(2 x), h = g15 + h12 y, the form Bertrand finds, and N(h) =
     * c x, so 2 ArcTanh[h12 y/(x g14)] (166 leaves) is an antiderivative too;
     * its imaginary part jumps where x g14 changes sign on the real line,
     * which Log[p + q y] -- p + q y has a constant norm, so no zero -- does
     * not, and the canonical pass keeps the form without the jumps) */
    TR_TRUE("Module[{F = Integrate[r4Sf, x, Method -> \"Trager\"], lg},"
            " lg = Cases[F, c_. Log[u_] :> {c, u}, {0, 1}];"
            " TrueQ[PossibleZeroQ[D[F, x] - r4Sf]] && r4Num[F, r4Sf] && r4Rads[F] === {1} &&"
            " Length[lg] === 1 && FreeQ[Together[lg[[1, 2]]/(r4Sp + r4Sq r4Sy)], x]]");
    /* the square decomposition itself: p + q y = h^2/(2 x) */
    TR_TRUE("MemberQ[Trager`Private`clSquareCandidates[Expand[r4Sp + r4Sq s], s, r4SF, x, {}], {1/(2 x), _}]");
    TR_TRUE("Module[{F = Integrate[r4Sf, x, Method -> \"TragerKauers\"]},"
            " TrueQ[PossibleZeroQ[D[F, x] - r4Sf]] && r4Rads[F] === {1}]");
    /* Chebyshev's example keeps its form Log[p8 + q6 y]/8 */
    TR_TRUE("Module[{f = x/Sqrt[x^4 + 10 x^2 - 96 x - 71], F}, F = Integrate[f, x, Method -> \"Trager\"];"
            " TrueQ[PossibleZeroQ[D[F, x] - f]] && r4Rads[F] === {1} && LeafCount[F] <= 76]");
    /* Schultz (3.5) on y^2 = x^3 + 1 keeps one term: 2 ArcTanh[t], or, since
     * the real form of SI II ch15, -ArcTanh[2 t/(1 + t^2)]: |t| > 1 on part
     * of the real domain and < 1 on the rest, and -2 ArcTanh[t] was complex
     * there (-0.41 + Pi I at x = -0.99) */
    TR_TRUE("Module[{f = Sqrt[2] (3 x^3 - 10 x^2 + 4 x + 2)/((2 x - 1) (x^3 - 2 x^2 + 1) Sqrt[x^3 + 1]), F},"
            " F = Integrate[f, x, Method -> \"Trager\"];"
            " TrueQ[PossibleZeroQ[D[F, x] - f]] && MatchQ[F, (2 | -2 | -1) ArcTanh[_]] && LeafCount[F] <= 60 &&"
            " AllTrue[{-99/100, -1/2, 0, 1/4, 7/10, 9/10, 3, 10}, With[{v = N[F /. x -> #]}, NumberQ[v] && Im[v] == 0] &]]");
    /* the pass itself: a product logand becomes one element plus rational logs */
    TR_TRUE("Module[{f = 1/Sqrt[x^2 + 1], F, G},"
            " F = Log[x^2 (x + Sqrt[x^2 + 1])^3/((x - 1) (x + Sqrt[x^2 + 1])^2 x^2)] + Log[x - 1];"
            " G = Trager`Private`canonicalLogands[F, f, x];"
            " G === Log[x + Sqrt[1 + x^2]]]");
    /* the canonical-argument predicate */
    TR_EQ("Trager`Private`canonicalArgQ[#, x] & /@ {1 + x Sqrt[x^2 + 1], (x + Sqrt[x^2 + 1])^2,"
          " (x + Sqrt[x^2 + 1]) (x - Sqrt[x^2 + 1] + 1), Sqrt[2] x/Sqrt[x^3 + 1], (x + Sqrt[x^3 + 1])/(x - Sqrt[x^3 + 1])}",
          "{True, False, False, True, False}");
    /* the compact generator multiplied out (combineGenerator), content stripped */
    TR_TRUE("Module[{u = {1 + x, 1}, v = {x, 0}, c},"
            " c = Trager`Private`combineGenerator[Trager`Private`fieldQ[], Trager`Private`curveBasis[2, x^3 + 1, x], {{5, 2 u}, {-4, v}}];"
            " Length[c] === 1 && c[[1, 1]] === 1]");
}

/* R4-E05: a logand that is r(x) h^2 modulo the curve is written 2 Log[h] +
 * Log[r] (clSquareCandidates, from its norm), the pair c Log[h] - (c/2)
 * Log[Norm h] as c ArcTanh[b y/a] (canonicalLogands, phase 3).  Schultz p.7
 * (corrected): Log[x (1 + 2 x + 2 y)] = 2 Log[x + y] on y^2 = x^2 + x. */
static void test_e05(void) {
    TR_TRUE("(Integrate[(x + 1 + Sqrt[x^2 + x])/(x^2 + x), x, Method -> #] & /@ {\"Trager\", \"TragerKauers\", \"GeneralisedGunther\"})"
            " === ConstantArray[2 Log[x + Sqrt[x + x^2]], 3]");
    /* (since the real form of SI II ch15 -1/5 ArcTanh[2 y/(2 + x^5)]: the
     * ArcTanh of 1/y was complex on (-1, 0), where the integrand is real) */
    TR_TRUE("Module[{f = 1/(x Sqrt[x^5 + 1]), F}, F = Integrate[f, x, Method -> \"Trager\"];"
            " TrueQ[PossibleZeroQ[D[F, x] - f]] && LeafCount[F] <= 30 &&"
            " AllTrue[{-9/10, -1/2, 1/2, 3}, With[{v = N[F /. x -> #]}, NumberQ[v] && Im[v] == 0] &]]");
    TR_TRUE("Module[{f = Together[D[-Sqrt[2] Log[(1 + 2 x^2 + x^3 - 2 Sqrt[2] x Sqrt[x^3 + 1])/(1 - 2 x^2 + x^3)], x]], F},"
            " F = Integrate[f, x, Method -> \"Trager\"];"
            " TrueQ[PossibleZeroQ[D[F, x] - f]] && r4Num[F, f] && MatchQ[F, _. ArcTanh[_]] && LeafCount[F] <= 40 &&"
            " AllTrue[{-99/100, -1/2, 1/4, 2, 5}, With[{v = N[F /. x -> #]}, NumberQ[v] && Im[v] == 0] &]]");
    /* (the bound was 26 for 2 Sqrt[2] ArcTanh[Sqrt[2] x/y], complex on (-1, -0.618):
     * |t| crosses 1 at the roots of x^3 - 2 x^2 + 1, and since the real form of
     * SI II ch15 the argument is doubled, Sqrt[2] ArcTanh[2 Sqrt[2] x y/(1 + 2 x^2 + x^3)]) */
    /* over K = Q(2^(1/3)): (y^2 + b y + b^2)^2 reduced is recognised (clPolySqrt) */
    TR_TRUE("Module[{s = Trager`Private`clSquareCandidatesK[Expand[(x^3 + x + 1 + a^2)^2 + a^2 (x^3 + x + 1)],"
            " 2 a (x^3 + x + 1 + a^2), y, x^3 + x + 1, x, {{a, a^3 - 2}}]},"
            " MemberQ[s, {1, h_} /; Expand[h - (x^3 + x + 1 + a^2 + a y)] === 0]]");
}

/* R4-E02: a square root whose a_0 and a_1 y residue families recombine goes to
 * the whole-curve engine (wholeCurveGate2Q): f = 6 y'/(2 - y^3) on y^2 = x^3 +
 * x + 1 gave 6,832 leaves by the components (a_0 apart, two RootSum families
 * over one polynomial); over the whole curve the residue polynomial is
 * Z^3 + 2. */
static void test_e02(void) {
    TR_TRUE("Module[{f = (3 + 9 x^2)/(2 Sqrt[x^3 + x + 1] - Sqrt[x^3 + x + 1]^4), F},"
            " tragerLogRoutes = {}; F = Integrate[f, x, Method -> \"Trager\"];"
            " TrueQ[PossibleZeroQ[D[F, x] - f]] && r4Num[F, f] && LeafCount[F] < 200 && MemberQ[tragerLogRoutes, \"WholeCurve\"]]");
    TR_TRUE("Trager`Private`wholeCurveGate2Q[{(3 + 9 x^2) (x^3 + x + 1)/(4 - (x^3 + x + 1)^3),"
            " 2 (3 + 9 x^2)/((x^3 + x + 1) (4 - (x^3 + x + 1)^3))}, x^3 + x + 1, x]");
    /* one family only: the component route */
    TR_EQ("Trager`Private`wholeCurveGate2Q[{1/x, 1/(x (x^2 + 1))}, x^2 + 1, x]", "False");
}

/* R4-B05 (and ch13 D1/D3): constants of the answer were read back through a
 * primitive element of K0(gamma) -- a quartic or octic Root object -- and its
 * nested-radical ToRadicals.  constFieldPresent (Constants.m) writes them over
 * the integrand's own generators first (the kernel's constant-field tower,
 * Internal`ConstantFieldReduce, with the integrand's atoms listed first). */
static void test_b05(void) {
    /* the unit steps: a Root object as a radical over Q(Sqrt[2], Sqrt[3]); a
     * radicand's positive content taken out */
    TR_TRUE("With[{c = Trager`Private`constRootRadical[Root[18225 - 378 #^2 + #^4 &, 4], {Sqrt[2], Sqrt[3]}]},"
            " FreeQ[c, Root] && RootReduce[c - 9 Sqrt[2] - 3 Sqrt[3]] === 0]");
    TR_TRUE("With[{c = Trager`Private`constRootRadical[Root[1 - 6 #^2 + 7 #^4 &, 2], {Sqrt[2]}]},"
            " FreeQ[c, Root] && RootReduce[c + 1/Sqrt[3 + Sqrt[2]]] === 0]");
    TR_TRUE("Trager`Private`constRadicandContent[Sqrt[14406 + 4802 Sqrt[2]], x] === 49 Sqrt[2] Sqrt[3 + Sqrt[2]]");
    /* D1: Log[2 + Sqrt[(360 + 144 Sqrt[6])/2] + ... - 3 r^2 - r^3], r a quartic Root (191 leaves) */
    TR_TRUE("Module[{y = (x^3 + 1)^(1/3), f, F}, f = D[Log[x - Sqrt[2] + y] + Sqrt[3] Log[x - Sqrt[3] + y], x];"
            " F = Integrate[f, x, Method -> \"Trager\"];"
            " FreeQ[F, Root | Integrate] && LeafCount[F] <= 60 &&"
            " SubsetQ[{Sqrt[2], Sqrt[3]}, Cases[F, Power[c_?NumericQ, _Rational], Infinity]] &&"
            " TrueQ[PossibleZeroQ[D[F, x] - f]] && r4Num[F, f]]");
    /* D3: 64 leaves (Sqrt[(33343002 + 13463172 Sqrt[6])/2], a quartic Root
     * equal to 3 Sqrt[3] + 9 Sqrt[2]) */
    TR_TRUE("Module[{f = 1/((x - Sqrt[2]) Sqrt[x^2 + 1]), F}, F = Integrate[f, x, Method -> \"Trager\"];"
            " FreeQ[F, Root | Integrate] && LeafCount[F] <= 40 && TrueQ[PossibleZeroQ[D[F, x] - f]] && r4Num[F, f]]");
    /* D3 with the constant in the curve: a degree-8 Root and 40-digit
     * rationals (393 leaves) */
    TR_TRUE("Module[{f = 1/((x - Sqrt[3]) Sqrt[x^2 + Sqrt[2]]), F}, F = Integrate[f, x, Method -> \"Trager\"];"
            " FreeQ[F, Root | Integrate] && LeafCount[F] <= 100 && Max[Abs[Cases[F, _Integer, Infinity]]] < 10^4 &&"
            " TrueQ[PossibleZeroQ[D[F, x] - f]] && r4Num[F, f]]");
    /* R4-B05's first reproducer: quartic Root constants inside the ArcTanh (140 leaves) */
    TR_TRUE("Module[{f = Sqrt[2 - Sqrt[3] x]/(x + 1), F}, F = Integrate[f, x, Method -> \"Trager\"];"
            " FreeQ[F, Root | Integrate] && LeafCount[F] <= 90 && TrueQ[PossibleZeroQ[D[F, x] - f]] && r4Num[F, f]]");
    /* the pass is presentation only: switched off, the answer keeps its Root */
    TR_TRUE("Module[{f = 1/((x - Sqrt[2]) Sqrt[x^2 + 1]), F},"
            " F = Trager`WithTragerOptions[{\"ConstantFieldPresent\" -> False}, Integrate[f, x, Method -> \"Trager\"]];"
            " !FreeQ[F, Root] && TrueQ[PossibleZeroQ[D[F, x] - f]]]");
}

/* R4-E03: the real form of a cubic residue family repeated the Cardano
 * constant ((3 + Sqrt[23/3])/6)^(1/3) about a hundred times (3357 leaves).
 * The real root of the RootSum polynomial is offered to constFieldPresent as
 * a generator, so it is named once, as a Root object. */
static void test_e03(void) {
    TR_EQ("Trager`Private`constFieldRealRoots[RootSum[#^3 - # - 1 &, # Log[x - #] &] + RootSum[#^2 - 2 &, # Log[x - #] &], x]",
          "{Root[-1 - #1 + #1^3 &, 1]}");
    TR_TRUE("Module[{y = Sqrt[x^3 + 1], f, F},"
            " f = Together[RootSum[#^3 - # - 1 &, Function[z, z (D[y, x] - z)/(y - 5 - z (x - 3))]]];"
            " F = Integrate[f, x, Method -> \"Trager\"];"
            " FreeQ[F, RootSum | Integrate] && LeafCount[F] < 2000 && !FreeQ[F, Root[-1 - #1 + #1^3 &, 1]] &&"
            " FreeQ[F, Power[c_ /; NumericQ[c] && !Trager`Private`rationalNumberQ[c], 1/3 | 2/3]] &&"
            " TrueQ[PossibleZeroQ[D[F, x] - f]] && r4Num[F, f]]");
}

/* R4 workstream 7, "merge RootSum families over the same polynomial": the
 * unnested tower example had two degree-12 families, one with 30-digit
 * logand coefficients, whose residues are the same (Z = 2 c(alpha)).
 * rootSumMerge writes the second over the first's polynomial. */
static void test_merge(void) {
    /* RootSum[P2, Z/2 Log[x - Z/2]] with P2(Z) = 16 P1(Z/2), over P1 */
    TR_TRUE("Module[{F = RootSum[#^4 + # + 1 &, # Log[x - #] &] + RootSum[#^4 + 8 # + 16 &, # Log[x - #/2] &]/2, G},"
            " G = Trager`Private`rootSumMerge[F, x];"
            " Count[G, _RootSum, {0, Infinity}] === 1 && Abs[N[(G - F) /. x -> 3, 30] - N[(G - F) /. x -> 7/2, 30]] < 10^-20]");
    /* no map between unrelated families: unchanged */
    TR_TRUE("Module[{F = RootSum[#^4 + # + 1 &, # Log[x - #] &] + RootSum[#^4 - 2 &, # Log[x - #] &]},"
            " Trager`Private`rootSumMerge[F, x] === F]");
    /* cubic families are left to the explicit real forms, family by family */
    TR_TRUE("Module[{F = RootSum[#^3 - # - 1 &, # Log[x - #] &] + RootSum[#^3 - 4 # - 8 &, # Log[x - #/2] &]/2},"
            " Trager`Private`rootSumMerge[F, x] === F]");
    TR_TRUE("Module[{f = x^4/(1 - x Sqrt[x^2 + 1] Sqrt[1 - x^2 - Sqrt[x^2 + 1]]), F},"
            " F = Integrate[f, x, Method -> \"Trager\"];"
            " Count[F, _RootSum, {0, Infinity}] === 1 && Max[Abs[Cases[F, _Integer, Infinity]]] < 10^6 &&"
            " TrueQ[PossibleZeroQ[D[F, x] - f]]]");
}

/* R4-B03: a locally constant unit in the answer (Sqrt[(u - 1)^2] = eps (u - 1),
 * a Kummer piece's M = kappa P, a perfect-power radicand's ((x + 1)^3)^(1/3) =
 * u (x + 1)) is integrated as a constant, so the answer's constant of
 * integration was the same on every interval where the unit keeps its value,
 * and the answer jumped where the unit changes value although the integrand is
 * real and integrable there.  The constants are now chosen to match the
 * principal branch on each real interval (unitConstants / unitContinuity).
 * r4Jump measures the jump at a point at 30 digits. */
static void test_b03(void) {
    char* r = tr_eval(
        "r4Jump[F_, x0_] := Abs[N[(F /. x -> x0 + 10^-24) - (F /. x -> x0 - 10^-24), 30]]; "
        "r4RealAt[F_, x0_] := With[{v = N[F /. x -> x0, 30]}, NumberQ[v] && Abs[Im[v]] < 10^-20]; True");
    free(r);
    /* the nested radical: Sqrt[x - 2 s] = |s - 1| with s = Sqrt[x - 1]; the
     * algebraic part vanishes where the unit changes sign (x = 2) */
    TR_TRUE("Module[{f = Sqrt[x - 2 Sqrt[x - 1]], F}, F = Integrate[f, x, Method -> \"Trager\"];"
            " r4Anti[f] && r4Jump[F, 2] < 10^-10 && LeafCount[F] <= 40 && (F /. x -> 2) === 0 &&"
            " PossibleZeroQ[F - (Sqrt[x - 1] - 1) (2 Sqrt[x - 1] + 1) Sqrt[x - 2 Sqrt[x - 1]]/3]]");
    TR_TRUE("Module[{f = Sqrt[x - 2 Sqrt[x - 1]], F}, F = Integrate[f, x];"
            " r4Jump[F, 2] < 10^-10 && TrueQ[PossibleZeroQ[D[F, x] - f]]]");
    /* a Kummer compositum: the integrand is 2 Sqrt[(1 - x)/(1 + x)] on (-1, 1)
     * and 0 outside; the answer jumped by 2 Pi at x = 1 (and at x = -1, an
     * integrable singularity) */
    TR_TRUE("Module[{f = Sqrt[(1 - x)/(1 + x)] + 1/Sqrt[(1 + x)/(1 - x)], F}, F = Integrate[f, x, Method -> \"Trager\"];"
            " r4Anti[f] && r4Jump[F, 1] < 10^-10 && r4Jump[F, -1] < 10^-10 && r4RealAt[F, 3] && r4RealAt[F, -3] &&"
            " Abs[N[(F /. x -> 3) - (F /. x -> 0) - (Pi - 2), 30]] < 10^-20]");
    /* exact components whose generator has a perfect-square factor */
    TR_TRUE("Module[{f = Sqrt[x^2 (x + 2)], F}, F = Integrate[f, x, Method -> \"Trager\"];"
            " r4Anti[f] && r4Jump[F, 0] < 10^-10 && r4RealAt[F, -1] && r4RealAt[F, 1]]");
    TR_TRUE("Module[{f = Sqrt[(x - 1)^2 (x^2 + 1)], F}, F = Integrate[f, x, Method -> \"Trager\"];"
            " r4Anti[f] && r4Jump[F, 1] < 10^-10 && r4RealAt[F, 1/2] && r4RealAt[F, 3/2]]");
    TR_TRUE("Module[{f = Sqrt[x - 2 Sqrt[x - 1]]/x, F}, F = Integrate[f, x, Method -> \"Trager\"];"
            " r4Anti[f] && r4Jump[F, 2] < 10^-10 && r4RealAt[F, 3/2] && r4RealAt[F, 3]]");
    /* the perfect-power route: the unit ((x + 1)^3)^(1/3)/(x + 1) is 1 on the
     * real domain x > -1 but not on x < -1, where the integrand is complex, so
     * it stays; the form in u is tidied (129 -> 97 leaves) and the answer
     * still holds on x < -1 (the definite integral there is complex) */
    TR_TRUE("Module[{f = 1/(x ((x + 1)^3)^(1/3) + 1), F}, F = Integrate[f, x, Method -> \"Trager\"];"
            " r4Anti[f] && LeafCount[F] < 110 &&"
            " Abs[N[(F /. x -> -2) - (F /. x -> -3), 20] - N[NIntegrate[f, {x, -3, -2}], 20]] < 10^-6]");
    /* a unit that changes value only where the integrand is not real gives
     * no equation: Sqrt[x (x + 1)^2]/(x + 3) is real on x > 0 only */
    TR_TRUE("Trager`Private`unitConstants[Sqrt[x (x + 1)^2], 2 x Sqrt[x (x + 1)^2]/(3 (x + 1)) ,"
            " {Sqrt[x (x + 1)^2]/((x + 1) Sqrt[x])}, x] === None");
}

/* Shootout corpus (SI II): a flat radical inside a nested one whose radicand
 * is a constant times a perfect power, Sqrt[2 (x - 1)^2] = (x - 1) u with
 * u^2 = 2 locally constant.  The curve y^2 = 2 (x - 1)^2 is reducible over
 * Q(Sqrt[2]): Unnest took it for a conic, its Euler parameter y/(x - 1) is a
 * constant, the image was 0 and the answer was declined (all four are
 * elementary).  Unnest now refuses a degenerate conic and the perfect-power
 * route takes the inner radical, u reduced modulo u^2 - 2. */
static void test_cfield(void) {
    TR_TRUE("r4Anti[1/(-1 - Sqrt[2*x^2])^(1/3)]");
    TR_TRUE("LeafCount[Integrate[1/(-1 - Sqrt[2*x^2])^(1/3), x, Method -> \"Trager\"]] < 40");
    TR_TRUE("r4Anti[(-2 - 4*x + x^2)/(2 + 3*Sqrt[2 - 4*x + 2*x^2])^(1/3)]");
    TR_TRUE("r4Anti[((-1 + 3*x^2)*Sqrt[3 + Sqrt[2 - 4*x + 2*x^2]])/x]");
    TR_TRUE("r4Anti[((1 + 2*x)*(-4 + 4*x))/(4*(-1 + x)*Sqrt[2 - 4*x + 2*x^2]*Sqrt[-1 + Sqrt[2 - 4*x + 2*x^2]])"
            " + (2*Sqrt[-1 + Sqrt[2 - 4*x + 2*x^2]])/(-1 + x) - ((1 + 2*x)*Sqrt[-1 + Sqrt[2 - 4*x + 2*x^2]])/(-1 + x)^2"
            " + (2*(1 + (-4 + 4*x)/(4*Sqrt[2 - 4*x + 2*x^2]*Sqrt[-1 + Sqrt[2 - 4*x + 2*x^2]])))/(-1 + x + Sqrt[-1 + Sqrt[2 - 4*x + 2*x^2]])]");
    /* a degenerate conic is no change of variable */
    TR_TRUE("Unnest`UnnestRadicals[1/(-1 - Sqrt[2*x^2])^(1/3), x] === $Failed");
    /* the default cascade too */
    TR_TRUE("Module[{f = (-2 - 4*x + x^2)/(2 + 3*Sqrt[2 - 4*x + 2*x^2])^(1/3), F}, F = Integrate[f, x];"
            " FreeQ[F, Integrate] && TrueQ[PossibleZeroQ[D[F, x] - f]]]");
}

#define R4_GROUP(name, fn) \
    if (all || strcmp(g, name) == 0) { fn(); printf("  %s ok\n", name); fflush(stdout); }

int main(int argc, char** argv) {
    const char* g = argc > 1 ? argv[1] : "all";
    int all = strcmp(g, "all") == 0;
    tr_init();
    define_helpers();
    R4_GROUP("d01", test_d01);
    R4_GROUP("cfield", test_cfield);
    R4_GROUP("hardening", test_hardening);
    R4_GROUP("c01", test_c01);
    R4_GROUP("c02", test_c02);
    R4_GROUP("c04", test_c04);
    R4_GROUP("d03", test_d03);
    R4_GROUP("d04", test_d04);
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
    R4_GROUP("e08", test_e08);
    R4_GROUP("e05", test_e05);
    R4_GROUP("e02", test_e02);
    R4_GROUP("b05", test_b05);
    R4_GROUP("e03", test_e03);
    R4_GROUP("merge", test_merge);
    R4_GROUP("b03", test_b03);
    printf("trager_adversarial_r4 (%s): %d assertions passed\n", g, tr_assertions);
    return 0;
}
