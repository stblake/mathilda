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
    /* E1: the answer is continuous at its pin points 2 and -7, at the point too */
    TR_TRUE("Sort[Cases[r3F1, UnitStep[a_] :> (x /. Solve[a == 0, x][[1]]), Infinity]] === {-7, 2}");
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

#define R3_GROUP(name, fn) \
    if (all || strcmp(g, name) == 0) { fn(); printf("  %s ok\n", name); fflush(stdout); }

int main(int argc, char** argv) {
    const char* g = argc > 1 ? argv[1] : "all";
    int all = strcmp(g, "all") == 0;
    tr_init();
    define_helpers();
    R3_GROUP("d01", test_d01);
    R3_GROUP("d02", test_d02);
    R3_GROUP("d03", test_d03);
    R3_GROUP("d04", test_d04);
    R3_GROUP("d05", test_d05);
    printf("trager_adversarial_r3 (%s): %d assertions passed\n", g, tr_assertions);
    return 0;
}
