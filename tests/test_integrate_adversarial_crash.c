/* test_integrate_adversarial_crash.c -- regressions for the process-killing
 * bugs of the 2026-12 adversarial test of the integrators.  Each one took the
 * whole process down (SIGFPE from GMP, SIGSEGV from C stack overflow) through
 * TimeConstrained, so they live in a suite of their own: a regression fails
 * this suite alone instead of aborting a larger one half way.
 *
 *  B09  Method -> "Bertrand" (and the Automatic cascade's Bertrand stage) on
 *       Gunther corpus ids 267, 282, 294: the trace certificate built
 *       Sum lam_k Delta(f_k) in characteristic 0 with |lam_k| ~ 7 10^13, and
 *       the power H^|lam_k| reached fmpq_mpoly_pow_ui, where GMP aborted.
 *       Now the order is computed from the reductions (btCombinationOrder)
 *       and the FLINT bridge declines a power whose projected size would
 *       abort GMP (bridge_qpow / bridge_zpow / bridge_grpow_ok).
 *  B07  Integrate[(x^2 + 1)^(100001/2), x]: QuadraticRadicals folded 50001
 *       terms into a Plus nested 50001 deep, and the C stack overflowed in the
 *       Together after it.  Now its sums are flat, and rat_canon_build
 *       declines an expression deeper than RC_MAX_DEPTH.
 */
#include "bertrand_test_utils.h"

static const char* gunther_negative[] = {
    /* tests/data/gunther_stress.jsonl ids 267, 282, 294 (class "negative") */
    "(-16 + 31*x + 12*x^2 - x^3 - 9*x^4)/(Sqrt[-2 - 2*x - 3*x^2 + x^3]*(-80 - 144*x - 182*x^2 - 44*x^3 + 12*x^4 + 4*x^5))",
    "((10*x^6 + 27*x^5 + 3*x^4 - 22*x^3 + 14*x^2 + 5*x - 8)/(8*x^7 + 16*x^6 - 8*x^5 - 8*x^4 + 16*x^3 - 8*x^2 - 8*x + 10))"
    "*((x^5 - 2*x^3 + 3*x^2 - 2*x - 1)^(-1/2))",
    "((-10*x^6 - 3*x^5 - 2*x^3 + 8*x^2 + 22*x + 27)/(x^7 - 3*x^6 + 2*x^5 - 2*x^4 - 2*x^3 + 5*x^2 - 4*x - 14))"
    "*((x^5 + x^4 + 2*x^3 + 2*x^2 - 2*x - 3)^(-1/2))",
    NULL };

int main(void) {
    bt_init();

    /* B09: a certificate, as Trager gives, instead of SIGFPE */
    for (int i = 0; gunther_negative[i]; i++) BT_NONELEM(gunther_negative[i]);
    /* ... and the Automatic cascade survives its Bertrand stage */
    {
        char buf[4096];
        snprintf(buf, sizeof buf,
                 "MatchQ[Quiet[TimeConstrained[Integrate[%s, x], 120, $Aborted]], HoldPattern[Integrate[_, x]]]",
                 gunther_negative[0]);
        TR_TRUE(buf);
    }
    /* btCombinationOrder agrees with btTorsionOrders on the divisor it
       combines: 5 times the order-5 torsion point (0, u(0)) of
       y^2 = (x^2 - x + 3)^2 - x^5, plus 3 times its negative, is 2 D, of
       order 5 again */
    TR_TRUE("Module[{f = Expand[(x^2 - x + 3)^2 - x^5], F = fieldQ[], H},"
            " H = {x, 3};"
            " btCombinationOrder[F, f, {H, H}, {5, -3}, x] === btTorsionOrders[F, f, {H}, x] === {5}]");
    /* a huge multiple: computed by double-and-add at the primes, never built */
    TR_TRUE("Module[{f = Expand[(x^2 - x + 3)^2 - x^5], F = fieldQ[], H},"
            " H = {x, 3};"
            " btCombinationOrder[F, f, {H}, {66998598342629}, x] === {5}]");

    /* the FLINT bridge's size guard: powers whose expansion would abort GMP */
    TR_TRUE("Module[{r = TimeConstrained[PolynomialRemainder[(x + 3/7)^66998598342628 + x^40, x^10 + 3 x + 1, x], 30, $Aborted]},"
            " r =!= $Aborted && !FreeQ[r, 66998598342628]]");
    TR_TRUE("Module[{r = TimeConstrained[Together[(x + 3/7)^66998598342628/(x + 1) + 1/x], 30, $Aborted]},"
            " r =!= $Aborted]");

    /* B07: an answer or the time limit, never a stack overflow */
    TR_TRUE("Module[{r = TimeConstrained[Integrate[(x^2 + 1)^(100001/2), x, Method -> \"QuadraticRadicals\"], 3, \"TO\"]},"
            " r === \"TO\" || FreeQ[r, Integrate]]");
    TR_TRUE("Module[{r = TimeConstrained[Integrate[(x^2 + 1)^(100001/2)/x^2, x], 3, \"TO\"]},"
            " r === \"TO\" || FreeQ[r, Integrate]]");
    /* a high power answers promptly (the Euler substitution past degree 12), verified */
    TR_TRUE("Module[{F = TimeConstrained[Integrate[(x^2 + 1)^(201/2), x], 60, $Failed]},"
            " FreeQ[F, Integrate | $Failed] &&"
            " Chop[N[(D[F, x] - (x^2 + 1)^(201/2)) /. x -> 1/3, 60]/(10/9)^(201/2), 10^-30] === 0]");
    /* rat_canon declines an expression deeper than its walkers may recurse
       (RatCanonNormalize stays unevaluated), a shallow one is normalised */
    TR_TRUE("MatchQ[RatCanonNormalize[Nest[1/(1 + #) &, x, 1200]], _RatCanonNormalize]");   /* depth 2401 */
    TR_TRUE("RatCanonNormalize[Nest[1/(1 + #) &, x, 3]] === (2 + x)/(3 + 2 x)");
    /* Together still answers it, by its other path */
    TR_TRUE("LeafCount[Together[Nest[1/(1 + #) &, x, 1200]]] === 13");

    /* Issue #172: a Gaussian over a difference of Erf terms, times a constant
       multiple of that difference.  Rationalised, 0.7071067811865476^2 is not
       1/2, and the Risch tower wrote the two Erf-derivative exponentials as
       t^2982076586042449 and t^2982076586042450 of one generator; CoefficientList
       of that degree overflowed (malloc abort).  Now the cancelling kernels are
       removed first (integrate_cancel_kernels): the integrand is 45/188 E^(-y^2/2). */
    TR_TRUE("Abs[Integrate[(1.5/(E^(0.5 y^2) (1.88 Erf[0.7071067811865476 y] - 1.88 Erf[0.7071067811865476 (y - 1.5)])))"
            " (0.3 Erf[0.7071067811865476 y] - 0.3 Erf[0.7071067811865476 (y - 1.5)]), {y, 0, 2}]"
            " - 0.2863455351038158] < 10^-12");
    TR_TRUE("Abs[Integrate[(1/(E^(0.5 y^2) (Erf[0.7071067811865476 y] - Erf[0.7071067811865476 (y - 1.5)]))"
            " - 1/(E^(0.5 (y - 1.5)^2) (Erf[0.7071067811865476 y] - Erf[0.7071067811865476 (y - 1.5)])))"
            " (Erf[0.7071067811865476 y] - Erf[0.7071067811865476 (y - 1.5)]), {y, 0, 2}]"
            " + 0.36949052330329235] < 10^-12");
    /* the indefinite form, exact: the reduced integrand, no Erf of the input left */
    TR_TRUE("Module[{r = 38613965/54608393, F},"
            " F = Integrate[(3/2/(E^(y^2/2) (47/25 Erf[r y] - 47/25 Erf[r (y - 3/2)]))) (3/10 Erf[r y] - 3/10 Erf[r (y - 3/2)]), y];"
            " FreeQ[F, Integrate] && FreeQ[F, r] && Simplify[D[F, y] - 45/(188 E^(y^2/2))] === 0]");
    /* CoefficientList of a degree past a C int is left unevaluated, not overflowed */
    TR_TRUE("MatchQ[CoefficientList[x^(10^16) + 1, x], _CoefficientList]");

    printf("integrate adversarial crash tests: %d assertions passed\n", tr_assertions);
    return 0;
}
