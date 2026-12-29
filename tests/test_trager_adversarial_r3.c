/* test_trager_adversarial_r3.c
 *
 * Regression tests for the third adversarial review of Integrate's
 * Method -> "Trager" (docs/notes/TRAGER_ADVERSARIAL_R3.md, findings D01-D12).
 * One group per finding, each its own ctest (argv[1] = the group name), so a
 * slow group does not hide a fast one.
 *
 * Values are compared exactly or to many digits at exact points (never
 * against a timing), so the suite is load-independent.
 */
#include "trager_test_utils.h"

/* E1 of SI2_EXAMPLES: the pinned-cut answer, integrated once per process */
static void define_helpers(void) {
    char* r = tr_eval(
        "r3f1 = x^4 (x^2 - 1)^(1/4)/(3 x^4 - 4); "
        "r3F1 := r3F1 = Integrate[r3f1, x, Method -> \"Trager\"]; "
        /* |a - b| < 10^-15 at 30 digits */
        "r3Close[a_, b_] := With[{d = N[a - b, 30]}, NumberQ[d] && Abs[d] < 10^-15]; "
        "True");
    free(r);
}

/* D01: the value of a pinned-cut antiderivative at its own pin point.  The
 * second argument of the pinned ArcTan is zero there only as an unsimplified
 * radical expression, and the two-argument ArcTan took the quadrant from the
 * sign of its machine value (rounding noise): -Pi where it is Pi, so F(2) was
 * off by 2 Pi c.  The quadrant of exact arguments is now proved
 * (flint_cert_real_sign). */
static void test_d01(void) {
    /* the evaluator: an unsimplified zero whose machine value is noise */
    TR_EQ("ArcTan[-1, 5 + 2 Sqrt[6] - (Sqrt[2] + Sqrt[3])^2]", "Pi");
    TR_EQ("ArcTan[-1, (Sqrt[2] + Sqrt[3])^2 - 5 - 2 Sqrt[6]]", "Pi");
    TR_EQ("ArcTan[1, (Sqrt[2] + Sqrt[3])^2 - 5 - 2 Sqrt[6]]", "0");
    TR_EQ("ArcTan[-Sqrt[2], -Sqrt[2]]", "-3/4 Pi");
    /* E1: the answer is continuous at its pin points 2 and -7, at the point too
     * (and, since the end steps of SI II ch15, the value at the branch points
     * -1 and 1 is the one-sided limit: steps there too) */
    TR_TRUE("Sort[Cases[r3F1, UnitStep[a_] :> (x /. Solve[a == 0, x][[1]]), Infinity]] === {-7, -1, 1, 2}");
    TR_TRUE("r3Close[r3F1 /. x -> -1, r3F1 /. x -> -1 - 10^-20] && r3Close[r3F1 /. x -> 1, r3F1 /. x -> 1 + 10^-20]");
    TR_TRUE("r3Close[r3F1 /. x -> 2, r3F1 /. x -> 2 - 10^-20] && r3Close[r3F1 /. x -> 2, r3F1 /. x -> 2 + 10^-20]");
    TR_TRUE("r3Close[r3F1 /. x -> -7, r3F1 /. x -> -7 - 10^-20] && r3Close[r3F1 /. x -> -7, r3F1 /. x -> -7 + 10^-20]");
    /* F(3) - F(2) is the integral over [2, 3] */
    TR_TRUE("Abs[N[(r3F1 /. x -> 3) - (r3F1 /. x -> 2), 20] - NIntegrate[r3f1, {x, 2, 3}, WorkingPrecision -> 25]] < 10^-15");
}

/* D02: the one-sided limits at a pin point.  Limit's branch-cut layer read
 * the side of the cut off the machine value of v(q), an unsimplified zero, so
 * it did not see that the ArcTan sits on its cut, substituted, and took the
 * principal value from the wrong side. */
static void test_d02(void) {
    TR_EQ("Limit[ArcTan[-1 - x, (x - 2) Sqrt[x] + (Sqrt[2] + Sqrt[3])^2 - 5 - 2 Sqrt[6]], x -> 2, Direction -> -1]", "Pi");
    TR_EQ("Limit[ArcTan[-1 - x, (x - 2) Sqrt[x] + (Sqrt[2] + Sqrt[3])^2 - 5 - 2 Sqrt[6]], x -> 2, Direction -> 1]", "-Pi");
    TR_TRUE("r3Close[Limit[r3F1, x -> 2, Direction -> -1], r3F1 /. x -> 2 + 10^-20]");
    TR_TRUE("r3Close[Limit[r3F1, x -> 2, Direction -> 1], r3F1 /. x -> 2 - 10^-20]");
    TR_TRUE("r3Close[Limit[r3F1, x -> -7, Direction -> -1], r3F1 /. x -> -7 + 10^-20]");
    TR_TRUE("r3Close[Limit[r3F1, x -> -7, Direction -> 1], r3F1 /. x -> -7 - 10^-20]");
}

/* D03: PossibleZeroQ cannot see a step (D[UnitStep] is 0 off its point), so
 * a wrong coefficient or the wrong side passed Trager's verifier.  Every step
 * now carries an exact certificate (RootSumPresent`StepCertificate), which
 * antiderivativeQ requires. */
static void test_d03(void) {
    TR_EQ("{Internal`CertifiedSign[5 + 2 Sqrt[6] - (Sqrt[2] + Sqrt[3])^2], Internal`CertifiedSign[Sqrt[2] - 1],"
          " Internal`CertifiedSign[1 - Pi/3], Internal`CertifiedSign[x], Internal`CertifiedSign[-3/7]}",
          "{0, 1, -1, Indeterminate, -1}");
    TR_TRUE("RootSumPresent`StepCertificate[r3F1, x]");
    TR_TRUE("Trager`Private`antiderivativeQ[r3f1, r3F1, x]");
    /* a wrong coefficient and the wrong side: PossibleZeroQ passes both */
    TR_TRUE("TrueQ[PossibleZeroQ[D[r3F1 /. UnitStep[a_] :> 3 UnitStep[a], x] - r3f1]]");
    TR_FALSE("RootSumPresent`StepCertificate[r3F1 /. UnitStep[a_] :> 3 UnitStep[a], x]");
    TR_FALSE("RootSumPresent`StepCertificate[r3F1 /. UnitStep[a_] :> UnitStep[-a], x]");
    TR_FALSE("Trager`Private`antiderivativeQ[r3f1, r3F1 /. UnitStep[a_] :> 3 UnitStep[a], x]");
    /* a step with nothing to cancel it, and one at an irrational point */
    TR_FALSE("RootSumPresent`StepCertificate[ArcTan[x] + UnitStep[x - 1], x]");
    TR_FALSE("RootSumPresent`StepCertificate[ArcTan[-1, x - Sqrt[2]] - 2 Pi UnitStep[Sqrt[2] - x], x]");
    /* the textbook one: Arg of -1 + I (1 - x) crosses the cut at x = 1, upward */
    TR_TRUE("RootSumPresent`StepCertificate[ArcTan[-1, 1 - x] - 2 Pi UnitStep[1 - x], x]");
    TR_FALSE("RootSumPresent`StepCertificate[ArcTan[-1, 1 - x] + 2 Pi UnitStep[1 - x], x]");
    TR_TRUE("RootSumPresent`StepCertificate[x + Sqrt[x^2 + 1] + ArcTan[-1, x - 1] + 2 Pi UnitStep[1 - x], x]");
}

/* D04: Integrate[x/Sqrt[x^4 + 10x^2 - 96x - 71], {x, 4, 10}] said
 * Integrate::idiv.  The integrand is imaginary on [4, 4.152) alone, which the
 * seven samples of nl_complex_valued_inside missed, so the complex value was
 * taken for a divergence; and on [0, 4] the ArcTanh argument passes through
 * infinity (at the real roots of its denominator, where Limit did not see the
 * hidden zero D(Root[D, k])), so the value declined.  Each is compared with
 * NIntegrate, with no message. */
static void test_d04(void) {
    char* r = tr_eval(
        "r3f4 = x/Sqrt[x^4 + 10 x^2 - 96 x - 71]; "
        "r3D4[a_, b_] := Module[{v = Check[Integrate[r3f4, {x, a, b}], $Failed]},"
        "  FreeQ[v, Integrate | $Failed] && Abs[N[v, 20] - NIntegrate[r3f4, {x, a, b}, WorkingPrecision -> 20]] < 10^-10]; True");
    free(r);
    TR_TRUE("r3D4[4, 10]");
    TR_TRUE("r3D4[0, 4]");
    TR_TRUE("r3D4[-1/2, 4]");
    TR_TRUE("r3D4[4, 5] && r3D4[5, 10]");
    /* the one-sided limits of the ArcTanh form at a pole of its argument */
    TR_TRUE("With[{F = Integrate[r3f4, x], r = Root[10001 + 3124 #^2 - 1408 #^3 + 54 #^4 - 128 #^5 + 20 #^6 + #^8 &, 1]},"
            " Abs[N[Limit[F, x -> r, Direction -> \"FromBelow\"] - Limit[F, x -> r, Direction -> \"FromAbove\"]] + I Pi/8] < 10^-10]");
}

/* D05: the order-5 Kubert function on a plane cubic over Q(Sqrt[2])
 * (X = x - Sqrt[2] y).  The remainder had a coefficient whose denominator
 * vanishes at Sqrt[2] = 3 mod 7, so p = 7 was a bad prime that was reduced
 * anyway: PowerMod::ninv leaked and the run failed with
 * generalModPRemainderNotPolynomial.  Such a prime is now skipped. */
static void test_d05(void) {
    char* r = tr_eval(
        "r3F8 = -4 - 4*x + 7*x^2 - 4*x^3 + 4*Sqrt[2]*y - 14*Sqrt[2]*x*y + 12*Sqrt[2]*x^2*y + 18*y^2 - 24*x*y^2 + 8*Sqrt[2]*y^3; "
        "r3f8 = ((376/10235 - (72*Sqrt[2])/10235)*(31136 + 38540*Sqrt[2] + 6656*x - 25380*Sqrt[2]*x - 24824*x^2 + 10011*Sqrt[2]*x^2"
        " + 16376*x^3 + 60552*y + 18912*Sqrt[2]*y - 55596*x*y + 9040*Sqrt[2]*x*y + 8208*x^2*y - 27696*Sqrt[2]*x^2*y + 7344*y^2"
        " + 15082*Sqrt[2]*y^2 + 15120*x*y^2 - 9648*Sqrt[2]*x*y^2))/((2 - Sqrt[2])*(6216 + 3884*Sqrt[2] + 680*x + 860*Sqrt[2]*x"
        " - 1438*x^2 - 2333*Sqrt[2]*x^2 - 352*x^3 + 1048*Sqrt[2]*x^3 + 512*x^4 + 7496*y + 5528*Sqrt[2]*y + 3188*x*y"
        " + 124*Sqrt[2]*x*y - 5008*x^2*y - 336*Sqrt[2]*x^2*y + 1280*x^3*y - 128*Sqrt[2]*x^3*y + 2044*y^2 + 1434*Sqrt[2]*y^2"
        " - 1760*x*y^2 + 352*Sqrt[2]*x*y^2 - 1536*x^2*y^2 - 1664*Sqrt[2]*x^2*y^2)); "
        "Integrate`Trager[x, x]; True");
    free(r);
    /* an answer, no message, verified on the curve */
    TR_TRUE("Module[{G = Check[Trager`TragerIntegrateCurve[r3f8, {r3F8, y}, x], $Failed]},"
            " !ListQ[G] && G =!= $Failed && !FreeQ[G, Log] && Trager`Private`curveAntiderivativeQ[r3f8, G, r3F8, y, x]]");
}

/* The generators of the review (its "Generators" section): Miller functions
 * on the Kubert curves, their plane-cubic models X = x - s y. */
static void define_generators(void) {
    char* r = tr_eval(
        "r3ecAdd[{A2_, A4_, A6_}, P_, Q_] := Module[{x1, y1, x2, y2, lam, x3},"
        "  If[P === None, Return[Q]]; If[Q === None, Return[P]]; {x1, y1} = P; {x2, y2} = Q;"
        "  If[Together[x1 - x2] === 0 && Together[y1 + y2] === 0, Return[None]];"
        "  lam = Together[If[Together[x1 - x2] === 0, (3 x1^2 + 2 A2 x1 + A4)/(2 y1), (y2 - y1)/(x2 - x1)]];"
        "  x3 = Together[lam^2 - A2 - x1 - x2]; {x3, Together[-(y1 + lam (x3 - x1))]}]; "
        "r3ecLine[{A2_, A4_, A6_}, P_, Q_, xx_, YY_] := Module[{x1, y1, x2, y2, lam}, {x1, y1} = P; {x2, y2} = Q;"
        "  If[Together[x1 - x2] === 0 && Together[y1 + y2] === 0, Return[xx - x1]];"
        "  lam = Together[If[Together[x1 - x2] === 0, (3 x1^2 + 2 A2 x1 + A4)/(2 y1), (y2 - y1)/(x2 - x1)]];"
        "  YY - y1 - lam (xx - x1)]; "
        "r3miller[cs_, P_, N_, xx_, YY_] := Module[{g = 1, T = P, T2},"
        "  Do[T2 = r3ecAdd[cs, T, P]; g = g r3ecLine[cs, T, P, xx, YY]/If[T2 === None, 1, xx - T2[[1]]]; T = T2, {N - 1}]; g]; "
        "r3kub[N_, t_] := Module[{b, c, a1, C},"
        "  {b, c} = Switch[N, 4, {t, 0}, 5, {t, t}, 6, {t + t^2, t}, 7, {t^3 - t^2, t^2 - t}];"
        "  a1 = 1 - c; C = Expand[Together[x^3 - b x^2 + (a1 x - b)^2/4]];"
        "  {Together[{Coefficient[C, x, 2], Coefficient[C, x, 1], Coefficient[C, x, 0]}], C, {0, Together[-b/2]}}]; "
        "r3plane[N_, t_, s_] := Module[{cs, C, P, g, Fc, yp},"
        "  {cs, C, P} = r3kub[N, t];"
        "  Fc = Numerator[Together[y^2 - (C /. x -> x - s y)]];"
        "  g = r3miller[cs, P, N, x, Yv] /. {x -> x - s y, Yv -> y};"
        "  yp = -D[Fc, x]/D[Fc, y];"
        "  {Expand[Fc], Together[(D[g, x] + D[g, y] yp)/(N g)]}]; "
        "r3hidden[N_, t_] := Module[{cs, C, P, g, e, num, den},"
        "  {cs, C, P} = r3kub[N, t];"
        "  g = r3miller[cs, P, N, x, Yv];"
        "  e = Together[(D[g, x] + D[g, Yv] D[C, x]/(2 Yv))/(N g)];"
        "  num = Numerator[e]; den = Denominator[e];"
        "  num = Expand[num (den /. Yv -> -Yv)]; den = Expand[den (den /. Yv -> -Yv)];"
        "  num = PolynomialRemainder[num, Yv^2 - C, Yv]; den = PolynomialRemainder[den, Yv^2 - C, Yv];"
        "  Together[Coefficient[num, Yv, 0]/den] + Together[Coefficient[num, Yv, 1] C/den]/Sqrt[C]]; "
        "True");
    free(r);
}

/* D06: the order-5 Kubert integrand on a plane cubic over Q(a) timed out.
 * Two causes: the Hermite forms over Q(a)[z] ran the Euclidean remainder
 * sequence over the rational function field (ff_hnf_param now specialises
 * the parameter and certifies the reconstruction), and the ideal power I^N0
 * grows in degree in a with N0 although its generator is small (the generator
 * is now lifted from specialisations, verified by the residual).  Case 7, the
 * same differential times b: the factor b is taken out (linearity). */
static void test_d06(void) {
    /* the kernel: the same certified form as the direct elimination */
    TR_TRUE("With[{rows = {{(z + 2/a)^2, 0, 0}, {a z/(a - 3), z + 2/a, 0}, {1/(a + 1), z, (z + 2/a)^3}}, DD = Expand[(z + 2/a)^6]},"
            " FLINT`PolynomialHermiteForm[rows, z, \"DeterminantMultiple\" -> DD, \"Parameters\" -> {a}] ==="
            " FLINT`PolynomialHermiteForm[rows, z, \"DeterminantMultiple\" -> DD, \"Parameters\" -> {a}, \"Modular\" -> False]]");
    TR_TRUE("Module[{F4, f4, G}, {F4, f4} = r3plane[5, a, 1]; Integrate`Trager[x, x];"
            " G = Trager`TragerIntegrateCurve[f4, {F4, y}, x];"
            " !ListQ[G] && !FreeQ[G, Log] && Trager`Private`curveAntiderivativeQ[f4, G, F4, y, x]]");
    TR_TRUE("Module[{F4, f4, G}, {F4, f4} = r3plane[5, a, 1];"
            " G = Trager`TragerIntegrateCurve[b f4, {F4, y}, x];"
            " !ListQ[G] && !FreeQ[G, b] && Trager`Private`curveAntiderivativeQ[b f4, G, F4, y, x]]");
}

/* D07: elementary integrands over Q(Sqrt[2])(a) and Q(i)(a) whose constants
 * are expanded (the hidden form A + B/Y of the Kubert integrands at
 * t = a + Sqrt[2], a + I) declined or timed out: with the constants taken as
 * parameters they lie on the special locus of that family.  The answer is now
 * lifted from the points a = v, where the number-field engine decides them,
 * and proved by antiderivativeQ. */
static void test_d07(void) {
    char* r = tr_eval(
        "r3D7[N_, t_] := Module[{f = r3hidden[N, t], F}, F = Integrate[f, x, Method -> \"Trager\"];"
        "  FreeQ[F, Integrate] && !FreeQ[F, Log] && TrueQ[PossibleZeroQ[D[F, x] - f]]]; True");
    free(r);
    TR_TRUE("r3D7[4, a + Sqrt[2]]");
    TR_TRUE("r3D7[5, a + Sqrt[2]]");
    TR_TRUE("r3D7[4, a + I]");
    TR_TRUE("r3D7[5, a + I]");
    /* the special locus of TRAGER_PARAMETERS 33.4 (the residue divisor is
     * torsion at Sqrt[2] only): its elementary member, and the integrand that
     * note named, which leaves a holomorphic part and stays not elementary */
    TR_TRUE("Module[{f = (3 b + Sqrt[2] x)/(3 x Sqrt[x^3 + 2 x^2 + 2 Sqrt[2] b x + b^2]), F},"
            " F = Integrate[f, x, Method -> \"Trager\"]; FreeQ[F, Integrate] && TrueQ[PossibleZeroQ[D[F, x] - f]]]");
    TR_TRUE("MatchQ[Integrate`Trager[3/(x Sqrt[x^3 + 2 x^2 + 6 Sqrt[2] x + 9]), x], {\"not elementary\", _}]");
}

/* D12: coefficients that cancel, and NIntegrate (N[Integrate[..]]) of a
 * proved-divergent integral returning a number.  (Since the canonical logands,
 * R4-E05, the logand over x^3 is the ArcTanh of the conjugate pair; since the
 * rational lines its sign may be either.) */
static void test_d12(void) {
    TR_TRUE("Module[{F = Integrate[(1 + Sqrt[2])/(x Sqrt[x^3 + 3 + 2 Sqrt[2]]), x, Method -> \"Trager\"]},"
            " FreeQ[F, (-1 + Sqrt[2]) (1 + Sqrt[2])] && MatchQ[F, (Log | ArcTanh)[_]/3 | -(Log | ArcTanh)[_]/3]]");
    TR_TRUE("Module[{f = (a + Sqrt[2])/(x Sqrt[x^3 + (a + Sqrt[2])^2]), F}, F = Integrate[f, x, Method -> \"Trager\"];"
            " TrueQ[PossibleZeroQ[D[F, x] - f]] && LeafCount[F] < 60]");
    /* a simple pole at (4/3)^(1/4) inside [1, 2]: N[Integrate[..]] gives no
     * number; NIntegrate gives its estimate with NIntegrate::idiv (it was
     * silent) */
    TR_TRUE("Module[{f = x^4 (x^2 - 1)^(1/4)/(3 x^4 - 4)}, !NumberQ[Quiet[N[Integrate[f, {x, 1, 2}]]]] &&"
            " Check[NIntegrate[f, {x, 1, 2}]; False, True, NIntegrate::idiv]]");
    TR_TRUE("!NumberQ[Quiet[N[Integrate[1/(x - 3/2), {x, 1, 2}]]]] && Check[NIntegrate[1/(x - 3/2), {x, 1, 2}]; False, True, NIntegrate::idiv]");
    /* convergent integrals keep their values: an integrable endpoint, no pole */
    TR_TRUE("Abs[NIntegrate[1/Sqrt[x - 1], {x, 1, 2}] - 2] < 10^-8");
    TR_TRUE("Abs[NIntegrate[x^4 (x^2 - 1)^(1/4)/(3 x^4 - 4), {x, 2, 3}] - 0.5229221456665423] < 10^-8");
}

/* D09: cubic residue fields stayed RootSums.  The log-derivative screen
 * left a RootSum over a cubic unpresented, and ExplicitRoots had no roots for
 * a general cubic; now Cardano (one real root) and Viete's angle (three real
 * roots) write it out, and a RootSum-free real form is kept whatever its size. */
static void test_d09(void) {
    char* r = tr_eval(
        "r3D9[F_, f_] := FreeQ[F, RootSum | Integrate | Complex] && TrueQ[PossibleZeroQ[D[F, x] - f]]; True");
    free(r);
    TR_TRUE("Module[{f = (2 + 6 x^2 + 12 x (x + x^3)^(2/3))/(2 (x + x^3)^(2/3) + x^6 (x + x^3)^(2/3) + 3 x^4 (x + x^3)"
            " + 3 x^2 (x + x^3)^(4/3) + (x + x^3)^(5/3))}, r3D9[Integrate[f, x, Method -> \"Trager\"], f]]");
    TR_TRUE("Module[{f = D[RootSum[#^3 - # - 1 &, # Log[Sqrt[x^3 + 1] + #] &], x]}, r3D9[Integrate[f, x, Method -> \"Trager\"], f]]");
    TR_TRUE("Module[{f = D[RootSum[#^3 - 3 # - 1 &, # Log[Sqrt[x^3 + 1] + #] &], x]}, r3D9[Integrate[f, x, Method -> \"Trager\"], f]]");
    /* the roots themselves: Cardano's real root, and the angles */
    TR_TRUE("With[{r = RootSumPresent`ExplicitRoots[z^3 - z - 1, z]}, Length[r] === 3 && Max[Abs[N[r^3 - r - 1, 30]]] < 10^-25 &&"
            " Min[Abs[N[{r[[1]] - r[[2]], r[[2]] - r[[3]], r[[1]] - r[[3]]}, 20]]] > 1/10 && Count[N[r], _Real] === 1]");
    TR_TRUE("With[{r = RootSumPresent`ExplicitRoots[z^3 - 3 z - 1, z]}, FreeQ[r, Complex] && Max[Abs[N[r^3 - 3 r - 1, 30]]] < 10^-25]");
}

/* D08: on x < -1 the principal cube root of 1 + x^3 is complex but
 * continuous; the Trager answer jumped there by Pi/(2 Sqrt[3]) - I Pi/3
 * (its logand was ((y - 1)/x)^3 written out, its ArcTan argument crossed the
 * cut).  Written in the radical alone, logands split into factors, the ArcTan
 * argument halved and rotated to a linear one. */
static void test_d08(void) {
    TR_TRUE("Module[{f = 1/(x (1 + x^3)^(1/3)), F}, F = Integrate[f, x, Method -> \"Trager\"];"
            " TrueQ[PossibleZeroQ[D[F, x] - f]] &&"
            " Abs[N[(F /. x -> -12/10) - (F /. x -> -13/10), 20] - NIntegrate[f, {x, -13/10, -12/10}, WorkingPrecision -> 20]] < 10^-10 &&"
            " Abs[N[(F /. x -> -11/10) - (F /. x -> -3), 20] - NIntegrate[f, {x, -3, -11/10}, WorkingPrecision -> 20]] < 10^-10]");
}

#define R3_GROUP(name, fn) \
    if (all || strcmp(g, name) == 0) { fn(); printf("  %s ok\n", name); fflush(stdout); }

int main(int argc, char** argv) {
    const char* g = argc > 1 ? argv[1] : "all";
    int all = strcmp(g, "all") == 0;
    tr_init();
    define_helpers();
    define_generators();
    R3_GROUP("d01", test_d01);
    R3_GROUP("d02", test_d02);
    R3_GROUP("d03", test_d03);
    R3_GROUP("d04", test_d04);
    R3_GROUP("d05", test_d05);
    R3_GROUP("d06", test_d06);
    R3_GROUP("d07", test_d07);
    R3_GROUP("d08", test_d08);
    R3_GROUP("d09", test_d09);
    R3_GROUP("d12", test_d12);
    printf("trager_adversarial_r3 (%s): %d assertions passed\n", g, tr_assertions);
    return 0;
}
