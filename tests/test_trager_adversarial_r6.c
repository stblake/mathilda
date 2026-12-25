/* test_trager_adversarial_r6.c
 *
 * Regression tests for the sixth adversarial review of the Trager integrator
 * (docs/notes/TRAGER_ADVERSARIAL_R6.md), the last before the book: lazy
 * Hermite reduction (v0.7309), the round-5 routes, the Integrate surface, and
 * the open items of rounds 3-5.  Each group is one finding.
 */
#include "trager_test_utils.h"

/* R6-D01: a RootSum whose body holds an operator call (RootSum and Function
 * both hold) -- D threaded through the call as Derivative[0, 1][D][...] and
 * PossibleZeroQ's sampler built D[Log[3 - #], 3], called the sum zero, and
 * Integrate returned 0 for the integrand 4/(x^2 - 2).  The body is evaluated
 * once, in slot form. */
static void test_d01(void) {
    TR_TRUE("RootSum[#^2 - 2 &, (# D[Log[x - #], x]) &] === 4/(x^2 - 2)");
    TR_TRUE("!PossibleZeroQ[RootSum[#^2 - 2 &, (# D[Log[x - #], x]) &]]");
    TR_TRUE("With[{g = Integrate[RootSum[#^2 - 2 &, (# D[Log[x - #], x]) &] + 1/x, x]},"
            " PossibleZeroQ[D[g, x] - 4/(x^2 - 2) - 1/x]]");
    /* the bound variable is not captured by a global value */
    TR_TRUE("Block[{t = 5}, RootSum[Function[t, t^2 - 2], Function[t, t D[Log[x - t], x]]] === 4/(x^2 - 2)]");
    TR_TRUE("RootSum[#^2 - 2 &, (# D[Log[x - #], x] /. x -> 2 x) &] === 2/(2 x^2 - 1)");
    /* a call that evaluation leaves in place stays as given, no loop */
    TR_TRUE("Head[RootSum[#^3 - # - 1 &, (D[f[x, #], x]) &]] === RootSum");
}

/* R6-D02: curveFromRadicals rejected every exact complex as an approximate
 * number, so a nested radical over Q(i) was "incomplete (nested radicals)" in
 * 0.01 s while the curve entry decided it.  Only inexact numbers decline. */
static void test_d02(void) {
    TR_TRUE("MatchQ[Quiet[Integrate[1/((x - 2) Sqrt[I + Sqrt[x^3 + 1]]), x, Method -> \"Trager\"]], _Integrate] &&"
            " Trager`$LastOutcome[\"Class\"] === \"NonElementary\"");
    TR_TRUE("Integrate[D[Log[x + Sqrt[I + Sqrt[x^3 + 1]]], x], x, Method -> \"Trager\"] === Log[x + Sqrt[I + Sqrt[1 + x^3]]]");
    TR_TRUE("Integrate[D[Log[x + Sqrt[(1 + 2 I)/3 + Sqrt[x^3 + 1]]], x], x, Method -> \"Trager\"] ==="
            " Log[x + Sqrt[(1 + 2 I)/3 + Sqrt[1 + x^3]]]");
    /* an approximate constant still declines cleanly */
    TR_TRUE("MatchQ[Quiet[Integrate[1/((x - 2) Sqrt[1.5 + Sqrt[x^3 + 1]]), x, Method -> \"Trager\"]], _Integrate]");
}

/* R6-A (outside the lazy route): Root objects of x.  D[Root[p(#, x) &, k], x]
 * was Derivative[1][Function][p] Derivative[1, 0][Root][...] (now -p_x/p_t at
 * the root; Dt holds the root variable constant, or Dt[Root] re-entered the
 * rule without end), DerivativeDivides took the Root's bound polynomial as a
 * kernel (Root[u &, 1], a division by zero leaking Power::infy), and the
 * cascade's Trager gate declined every Root integrand that Method -> "Trager"
 * answers. */
static void test_root(void) {
    TR_TRUE("With[{r = Root[#^3 - # - x &, 1]}, D[r, x] === 1/(3 r^2 - 1)]");
    TR_TRUE("With[{r = Root[#^3 - # - x &, 1]}, Dt[r] === Dt[x]/(3 r^2 - 1)]");
    TR_TRUE("With[{r = Root[#^3 - # - x &, 1]}, Abs[N[(D[r, x] /. x -> 3) - (Root[#^3 - # - (3 + 10^-30) &, 1] - Root[#^3 - # - 3 &, 1]) 10^30, 20]] < 10^-25]");
    TR_TRUE("With[{r = Root[Function[t, t^3 - t - x], 1]}, D[r, x] === 1/(3 r^2 - 1)]");
    TR_TRUE("D[Root[#^3 - 2 &, 1], x] === 0");
    TR_TRUE("Integrate`CascadeGateQ[\"Trager\", Root[#^3 - # - x &, 1]/(x - 2), x] &&"
            " !Integrate`CascadeGateQ[\"Bertrand\", Root[#^3 - # - x &, 1] + Sqrt[x^3 + 1], x]");
    /* Automatic integrates them (Trager on the curve), verified by D */
    TR_TRUE("With[{r = Root[#^3 - # - x &, 1]}, Integrate[D[r/(x - 2), x], x] === r/(x - 2)]");
    TR_TRUE("With[{r = Root[#^3 - # - x &, 1]}, AllTrue[{r, 1/r, r/(x - 2)^2, 1/((x - 2) (3 r^2 - 1))},"
            " With[{g = Integrate[#, x]}, FreeQ[g, Integrate] &&"
            "  Max[Table[Abs[N[(D[g, x] - #) /. x -> p, 30]], {p, {2/7, 5/3, 11/4}}]] < 10^-20] &]]");
    /* no leaked message from the DerivativeDivides stage */
    TR_TRUE("Check[Integrate[Root[#^3 - # - x &, 1], x, Method -> \"DerivativeDivides\"]; True, False]");
}

/* R6-A01: an approximate number at TragerIntegrateCurve was an internal
 * failure (generalResidueResultantZero) or a hang -- under "BronsteinLazy" a
 * double pole with an inexact coefficient never cancels; declined at once. */
static void test_a01(void) {
    TR_TRUE("MatchQ[Trager`TragerIntegrateCurve[0.5 x, {y^3 - x^2 (x + 1), y}, x], {\"failed\", \"approximate number in the integrand or the curve\"}]");
    TR_TRUE("MatchQ[TimeConstrained[Trager`TragerIntegrateCurve[0.25 y/(x - 2)^2, {y^3 - x^2 (x + 1), y}, x], 20], {\"failed\", _String}]");
    TR_TRUE("MatchQ[TimeConstrained[Trager`TragerIntegrateCurve[0.5 x + y, {y^3 - x^2 (x + 1), y}, x, \"Trager\","
            " \"AlgebraicPart\" -> \"BronsteinLazy\"], 20], {\"failed\", _String}]");
    TR_TRUE("MatchQ[TimeConstrained[Trager`TragerIntegrate[0.5 x + Root[#^3 - # - x &, 1], x], 20], {\"failed\", _String}]");
}

/* Shared checks of the answer-form groups below: r6rchk is |D[g, x] - f| at
 * four complex points (principal branches, 50 digits, x inexact so that an
 * exact cancellation does not exhaust the extra precision); r6cchk is
 * |dG/dx - f| on the curve F = 0 at every root y0 over the same points --
 * independent of PossibleZeroQ. */
static void r6_form_helpers(void) {
    /* the package is loaded by its first use (the Trager`Private` calls below) */
    TR_TRUE("(Quiet[Integrate[1/Sqrt[x^3 + 1], x, Method -> \"Trager\"]]; r6pts = {13/10 + 7/10 I, -17/10 + 3/10 I, 4/7 - 11/9 I, 23/7 + 2/3 I};"
            " r6rchk[f_, g_] := Max[Table[Abs[(D[g, x] - f) /. x -> N[p, 50]], {p, r6pts}]];"
            " r6dl[u_, F_] := Together[(D[u, x] - D[u, y] D[F, x]/D[F, y])/u];"
            " r6cchk[f_, G_, F_] := Max[Flatten[Table[Function[y0, Abs[N[((D[G, x] - D[G, y] D[F, x]/D[F, y]) - f) /."
            "   {x -> p, y -> y0}, 40]]] /@ (y /. NSolve[(F /. x -> p) == 0, y, WorkingPrecision -> 60]), {p, r6pts}]]];"
            " True)");
}

/* R6-D03 (regression, 743 -> 6482 leaves, 11.7 s): the logand of the
 * quartic family over r^4 = (3 + Sqrt[3])/32 is -2 (x - 2 r y)^4 reduced
 * modulo y^4 = x^4 + 1, a fourth power no literal factorisation sees; the
 * real presentation of the unreduced family needed pinned cuts (2341 leaves),
 * which evaluation expanded to 6482.  logandWeightedRoot (LogToArcTan.m)
 * writes it in t = y/x: ArcTan/ArcTanh of x/(k y), 111 leaves. */
static void test_d03(void) {
    r6_form_helpers();
    TR_TRUE("With[{f = (x^4 - Sqrt[3])/((x^4 + Sqrt[3]) (x^4 + 1)^(1/4))},"
            " With[{g = Integrate[f, x, Method -> \"Trager\"]}, FreeQ[g, RootSum | Integrate] && LeafCount[g] <= 130 &&"
            "  r6rchk[f, g] < 10^-30]]");
    /* the pass itself: the logand's fourth root, and the Euler-type logand as (y + x)/(y - x) */
    TR_TRUE("Trager`Private`lwrLog[r, -3 - Sqrt[3] - 5 x^4 - Sqrt[3] x^4 + 16 r x^3 (1 + x^4)^(1/4) -"
            " 48 r^2 x^2 Sqrt[1 + x^4] + 64 r^3 x (1 + x^4)^(3/4), r^4 - 3/32 - Sqrt[3]/32, r, {1 + x^4, 4, 4, 1, 1, 1}, x] ==="
            " 4 r Log[x - 2 r (1 + x^4)^(1/4)]");
    TR_TRUE("Trager`Private`lwrLog[1/4, 1 + 2 x^4 + 2 x^3 (1 + x^4)^(1/4) + 2 x^2 Sqrt[1 + x^4] + 2 x (1 + x^4)^(3/4),"
            " None, None, {1 + x^4, 4, 4, 1, 1, 1}, x] === (Log[x + (1 + x^4)^(1/4)] - Log[-x + (1 + x^4)^(1/4)])/4");
}

/* R6-D05: a cubic residue field (c^3 - c - 1) on Sqrt[x^3 + 1].  The Automatic
 * cascade took Bertrand's answer (it runs before Trager): three RootSums (129
 * leaves) whose real form ran to 12250 leaves in 16 s.  The rational part is
 * the norms' logarithms of the log part, so Bertrand now also offers
 * Sum 2 c Log[u + v w] alone (btAssemble "Absorb"), one cubic family. */
static void test_d05(void) {
    r6_form_helpers();
    TR_TRUE("(r6d05 = With[{A = x^2 + Sqrt[x^3 + 1], p = z^3 - z - 1},"
            " Together[D[A, x] (A (D[p, z] /. z -> A)/(p /. z -> A) - Exponent[p, z])]]; True)");
    TR_TRUE("With[{g = Integrate[r6d05, x]}, FreeQ[g, RootSum | Integrate] && LeafCount[g] <= 1100 && r6rchk[r6d05, g] < 10^-30]");
    TR_TRUE("With[{g = Integrate[r6d05, x, Method -> \"Bertrand\"]}, FreeQ[g, Integrate] && LeafCount[g] <= 1100 && r6rchk[r6d05, g] < 10^-30]");
    /* (Trager: 1163 leaves since the canonical logands, R4-E08 -- three
     * arguments with one radical each, where one argument carried ten) */
    TR_TRUE("With[{g = Integrate[r6d05, x, Method -> \"Trager\"]}, FreeQ[g, Integrate] && LeafCount[g] <= 1250 && r6rchk[r6d05, g] < 10^-30]");
}

/* R6-B06: logarithmic integrands on plane curves came back far larger than
 * their answers -- dlog(y) as 283 leaves, a Root generator of Q(i, Sqrt[2])
 * in the answer, radical content in a logand, (e_1 + e_2) Log[L].
 * curveOwnLogand (Pipeline.m) solves f = Sum c_i dlog(g_i) over the
 * integrand's own factors first; logContentFree drops constant radicals;
 * curveSplitIntegrate collapses a summand common to every component. */
static void test_b06(void) {
    r6_form_helpers();
    TR_TRUE("With[{F = y^4 + y^3 + Expand[(x - 2)^2 (x^3 + 1)]}, With[{f = r6dl[y, F]},"
            " With[{G = Trager`TragerIntegrateCurve[f, {F, y}, x]}, G === Log[y] && r6cchk[f, G, F] < 10^-30]]]");
    TR_TRUE("With[{F = y^4 + y^3 + Expand[(x - 2)^2 (x^3 + 1)]}, With[{f = 3/4 r6dl[x + y, F] - r6dl[y, F]/2},"
            " With[{G = Trager`TragerIntegrateCurve[f, {F, y}, x]}, LeafCount[G] <= 20 && r6cchk[f, G, F] < 10^-30]]]");
    TR_TRUE("With[{F = y^3 + y^2 + Expand[(x - 2^(1/3))^2 (x^3 + 1)]}, With[{f = r6dl[x + y, F] + (1 + Sqrt[2]) r6dl[y - x, F]},"
            " With[{G = TimeConstrained[Trager`TragerIntegrateCurve[f, {F, y}, x], 30]}, LeafCount[G] <= 25 && r6cchk[f, G, F] < 10^-30]]]");
    TR_TRUE("With[{F = y^2 - Expand[(x - I)^2 (x^3 + 1)]}, With[{f = Sqrt[2] r6dl[y/(x - I) - 1, F]},"
            " With[{G = Trager`TragerIntegrateCurve[f, {F, y}, x]}, FreeQ[G, Root] && LeafCount[G] <= 30 && r6cchk[f, G, F] < 10^-30]]]");
    TR_TRUE("With[{F = y^4 + y^3 + Expand[(x - Sqrt[2])^2 (x^3 + 1)]}, With[{f = 3/2 r6dl[y + x - Sqrt[2], F]},"
            " With[{G = Trager`TragerIntegrateCurve[f, {F, y}, x]}, LeafCount[G] <= 17 && r6cchk[f, G, F] < 10^-30]]]");
    /* logContentFree: a constant radical is content */
    TR_TRUE("MatchQ[Trager`Private`logPower[1, -((-Sqrt[2] + x + y)/Sqrt[2]), {}, x],"
            " Log[a_] /; LeafCount[a] <= 12 && FreeQ[Together[-((-Sqrt[2] + x + y)/Sqrt[2])/a], x | y]]");
    /* the idempotents' sum, on the split route (the own logarithms off) */
    TR_TRUE("With[{F = y^4 - 3 Sqrt[2] Expand[(x^3 + 1)^2]}, With[{f = r6dl[y - 18^(1/4) x, F]},"
            " With[{G = (Trager`Private`tragerOption[\"CurveOwnLogand\"] = False;"
            "   With[{g0 = Trager`TragerIntegrateCurve[f, {F, y}, x]}, Trager`Private`tragerOption[\"CurveOwnLogand\"] = True; g0])},"
            "  LeafCount[G] <= 20 && r6cchk[f, G, F] < 10^-30]]]");
    TR_TRUE("With[{F = y^4 - 3 Sqrt[2] Expand[(x^3 + 1)^2]}, With[{f = r6dl[y - 18^(1/4) x, F]},"
            " With[{G = Trager`TragerIntegrateCurve[f, {F, y}, x]}, LeafCount[G] <= 20 && r6cchk[f, G, F] < 10^-30]]]");
}

/* R6-B05: 5/4 dlog(x + y) - dlog(y) on y^4 + y^3 + (x - Sqrt[2])^2 (x^3 + 1):
 * 150 s and 5038 leaves through a generator of 15 div(x + y) - 12 div(y);
 * the integrand's own logarithms give (5/4) Log[x + y] - Log[y] at once. */
static void test_b05(void) {
    r6_form_helpers();
    TR_TRUE("With[{F = y^4 + y^3 + Expand[(x - Sqrt[2])^2 (x^3 + 1)]}, With[{f = 5/4 r6dl[x + y, F] - r6dl[y, F]},"
            " With[{G = TimeConstrained[Trager`TragerIntegrateCurve[f, {F, y}, x], 20]},"
            "  G === 5/4 Log[x + y] - Log[y] && r6cchk[f, G, F] < 10^-30]]]");
    TR_TRUE("With[{F = y^4 + y^3 + Expand[(x - 2)^2 (x^3 + 1)]}, With[{f = 5/4 r6dl[x + y, F] - r6dl[y, F]},"
            " Trager`TragerIntegrateCurve[f, {F, y}, x] === 5/4 Log[x + y] - Log[y]]]");
}

/* The independent check of the B groups: G is an answer (no failure list, no
 * Integrate) and |dG/dx - f| < 10^-25 with dy/dx = -F_x/F_y at three complex
 * x0 and EVERY root y0 of F(x0, y), 40 digits -- not PossibleZeroQ. */
static void r6_define_branch_check(void) {
    free(tr_eval("r6BranchOK[G_, f_, F_] := !ListQ[G] && FreeQ[G, Integrate] && "
                 "Max[Flatten[Table[Abs[Quiet[N[(D[G, x] - D[G, y] D[F, x]/D[F, y] - f) /. {x -> x0, y -> y0}, 40]]],"
                 " {x0, {2/7 + I/5, -5/3 + 3 I/11, 11/4 - I/3}},"
                 " {y0, y /. NSolve[(F /. x -> x0) == 0, y, WorkingPrecision -> 60]}]]] < 10^-25"));
    free(tr_eval("r6Dlog[u_, F_] := Together[(D[u, x] - D[u, y] D[F, x]/D[F, y])/u]"));
    free(tr_eval("r6Dv[u_, F_] := Together[D[u, x] - D[u, y] D[F, x]/D[F, y]]"));
}

/* R6-B01: a constant of the integrand that does not split the curve, on a
 * curve that is not absolutely irreducible.  The ConstantField signal came
 * from the record over Q(f's constants), but generalConstantField built K0
 * from the curve alone, so the residue fields met Sqrt[2] outside them
 * (internal ConstantOutsideResidueField).  K0 is now built over K = Q(the
 * declared constants of f and the curve). */
static void test_b01(void) {
    r6_define_branch_check();
    TR_TRUE("With[{F = y^4 + Expand[(x^3 + 1)^2], f = Sqrt[2] x^2/y}, r6BranchOK[Trager`TragerIntegrateCurve[f, {F, y}, x], f, F]]");
    TR_TRUE("With[{F = y^4 + Expand[(x^3 + 1)^2], f = 2^(1/3) x^2/y}, r6BranchOK[Trager`TragerIntegrateCurve[f, {F, y}, x], f, F]]");
    TR_TRUE("With[{F = y^4 + Expand[(x^3 + 1)^2]}, With[{f = r6Dlog[y^2 + Sqrt[2] x, F]},"
            " r6BranchOK[Trager`TragerIntegrateCurve[f, {F, y}, x], f, F]]]");
    TR_TRUE("With[{F = y^4 - 3 Expand[(x^3 + 1)^2], f = Sqrt[2] x^2/y}, r6BranchOK[Trager`TragerIntegrateCurve[f, {F, y}, x], f, F]]");
    TR_TRUE("With[{F = y^6 - 2 Expand[(x^2 + 1)^3], f = Sqrt[5] x/y}, r6BranchOK[Trager`TragerIntegrateCurve[f, {F, y}, x], f, F]]");
    TR_TRUE("With[{F = y^6 - 2 Expand[(x^2 + 1)^3]}, With[{f = r6Dlog[y^2 + x, F] + Sqrt[-3] r6Dv[y x, F]},"
            " r6BranchOK[Trager`TragerIntegrateCurve[f, {F, y}, x], f, F]]]");
    /* a certificate over the compositum Q(Sqrt[2], i): on a component
     * y^2 = s (x^3 + 1), s = +-i, x^3/y = (2/(5 s)) d(x y)/dx - (2/5)/y and dx/y is
     * a nonzero holomorphic differential (genus 1), so x^3/y is not elementary
     * while x^2/y is */
    TR_TRUE("MatchQ[Trager`TragerIntegrateCurve[(Sqrt[2] + x) x^2/y, {y^4 + Expand[(x^3 + 1)^2], y}, x], {\"not elementary\", _}]");
    /* a constant factor is pulled out: a cubic Root constant field, Sqrt[2] beside it */
    TR_TRUE("With[{F = Expand[y^3 - y (x^2 + 1)^2 - (x^2 + 1)^3], f = Sqrt[2] x/y},"
            " r6BranchOK[Trager`TragerIntegrateCurve[f, {F, y}, x], f, F]]");
}

/* R6-B02: constants of the integrand that split the curve into components of
 * degree 1 in y.  curveSplitIntegrate recursed into each component below the
 * outermost entry's shape check, where a line y = r(x) reached the general
 * engine (internal generalCurveDegree); a line now takes the rational
 * integral, as at the outermost entry. */
static void test_b02(void) {
    r6_define_branch_check();
    TR_TRUE("With[{F = y^2 - 2 Expand[(x^2 + 1)^2], f = 1/y + Sqrt[2] x}, r6BranchOK[Trager`TragerIntegrateCurve[f, {F, y}, x], f, F]]");
    TR_TRUE("With[{F = y^3 - 2 Expand[(x^2 + 1)^3], f = 1/y + 2^(1/3) x}, r6BranchOK[Trager`TragerIntegrateCurve[f, {F, y}, x], f, F]]");
}

/* R6-B03: the Gaussian split of an integrand with I on a curve over Q
 * re-checked re + I im with curveAntiderivativeQ, which cannot read a part
 * answer proved by its own route (Sqrt[y^2/(1 + x^2)], a square root of a
 * function constant on the curve): internal gaussianSplitVerification.  Each
 * part is verified by the call that returns it; the split f = re + I im is
 * checked exactly instead. */
static void test_b03(void) {
    r6_define_branch_check();
    TR_TRUE("With[{F = y^4 + Expand[(x^2 + 1)^2], f = I/y}, r6BranchOK[Trager`TragerIntegrateCurve[f, {F, y}, x], f, F]]");
    TR_TRUE("With[{F = y^4 + Expand[(x^2 + 1)^2], f = (1 + I x)/y}, r6BranchOK[Trager`TragerIntegrateCurve[f, {F, y}, x], f, F]]");
    TR_TRUE("With[{F = y^4 + Expand[(x^2 + 1)^2], f = I x + 1/y}, r6BranchOK[Trager`TragerIntegrateCurve[f, {F, y}, x], f, F]]");
}

/* R6-C02 (book E17): curveFromAtoms identified the eliminant factor and the
 * shape values at x0 = 37/17 by an absolute 10^-20 at 40 digits, so a curve
 * whose eliminant has terms past 10^20 there -- the tacnode of radicand
 * x^k - 2 from k = 12 on -- declined "nested radicals" in 0.03 s.  Both tests
 * are now relative to the size of the terms (surfaceSmallAt, Surface.m). */
static void test_c02(void) {
    TR_TRUE("With[{g = Sqrt[(x^12 - 2) + Sqrt[x (x^12 - 2)^3]]/(x - 7)},"
            " With[{A = Integrate[D[g, x], x, Method -> \"Trager\"]}, FreeQ[A, Integrate] &&"
            "  Max[Table[Abs[N[(D[A, x] - D[g, x]) /. x -> p, 40]], {p, {11/10 + I/3, 3/2 - 2 I/7, 5/4 + I}}]] < 10^-30]]");
}

/* R6-C04 (book E1, definite): E1 on {2, 10}, {1, 21/20} and {-21/20, -1}
 * came back unevaluated with no message.  Two causes in the definite
 * machinery: every zero of v in ArcTan[u, v] was a breakpoint, also where
 * u > 0 and the ArcTan is analytic, and the one-sided Limit there did not
 * close (integrate_newton_leibniz.c, nl_collect_cuts); and at a branch point
 * the side sign of v, whose leading term is c (x - 1)^(1/4), was looked for
 * among integer orders only (limit.c, cut_side_sign). */
/* one interval per ctest group: each definite integral costs ~30 s on its own
 * (nothing is shared between them), and the three together sat at 92-98 s
 * against the 120 s alarm of tests/test_utils.h */
static void c04_interval(const char* a, const char* b) {
    char src[512];
    snprintf(src, sizeof src,
             "With[{f = (x^4 (x^2 - 1)^(1/4))/(3 x^4 - 4)},"
             " With[{v = Integrate[f, {x, %s, %s}]}, FreeQ[v, Integrate] &&"
             "  Abs[N[v, 40] - NIntegrate[f, {x, %s, %s}, WorkingPrecision -> 40]] < 10^-30]]", a, b, a, b);
    TR_TRUE(src);
}
static void test_c04a(void) { c04_interval("2", "10"); }
static void test_c04b(void) { c04_interval("1", "21/20"); }
static void test_c04c(void) { c04_interval("-21/20", "-1"); }

/* R6-C03 (book E2): under Method -> "TragerKauers" a general curve over Q took
 * Kauers' heuristic alone -- on the genus-3 curve of E2 it found no principal
 * power after 73 s and the method declined, where Trager answers in 1 s.
 * Over Q too the heuristic now runs within tragerOption["KauersBudget"] and
 * Trager's construction takes the component when it declines. */
static void test_c03(void) {
    TR_TRUE("TimeConstrained[Integrate[D[Log[x + Sqrt[x + 2 Sqrt[x^3 + 1]]], x], x, Method -> \"TragerKauers\"], 30] ==="
            " Log[x + Sqrt[x + 2 Sqrt[1 + x^3]]]");
}

/* R6-C05: the cascade's Trager gate did not admit Surd, so Automatic left
 * D[x CubeRoot[x^2 - 1], x] unevaluated with no message, indefinite and on
 * {2, 3}, while Method -> "Trager" answered it in 0.3 s. */
static void test_c05(void) {
    TR_TRUE("Integrate[D[CubeRoot[x^2 - 1] x, x], x] === x Surd[-1 + x^2, 3]");
    TR_TRUE("Integrate[D[CubeRoot[x^2 - 1] x, x], {x, 2, 3}] === 6 - 2 3^(1/3)");
    TR_TRUE("Integrate`CascadeGateQ[\"Trager\", Surd[x^2 - 1, 3]/(x + 1), x] &&"
            " !Integrate`CascadeGateQ[\"Trager\", Surd[Sqrt[x] + 1, 3], x] && !Integrate`CascadeGateQ[\"Trager\", Surd[x, a], x]");
    /* a non-elementary Surd integrand is certified, with its message */
    TR_TRUE("!Check[Integrate[1/Surd[x^4 + 1, 3], x]; True, False]");
}

/* R6-C01: 1/(x - Sqrt[x^2 + 1]^(1/3))^(2/7) ran past 100 s at 1.84 GB.  The
 * memory was the lex Groebner basis of y - t1 - t2 with the degree-42 tower
 * (curveFromAtoms); the inner atom is read back from the outer one,
 * t1 = x - t2^7, and the curve (x - y^7)^6 = x^2 + 1 is built at once
 * (curveFromOuterAtom, Surface.m).  The integral basis of that degree-42
 * curve is what remains of the run time. */
static void test_c01(void) {
    TR_TRUE("Integrate[Sqrt[x], x, Method -> \"Trager\"];"
            " With[{cv = TimeConstrained[Trager`Private`curveFromRadicals[1/(x - Sqrt[x^2 + 1]^(1/3))^(2/7), x, y], 10]},"
            "  AssociationQ[cv] && Exponent[cv[\"F\"], y] === 42 && Exponent[cv[\"F\"], x] === 6 && cv[\"f\"] === y^-2]");
    TR_TRUE("Integrate[D[Sqrt[(x^20 - 2) + Sqrt[x (x^20 - 2)^3]]/(x - 7), x], x, Method -> \"Trager\"] ==="
            " Sqrt[-2 + x^20 + Sqrt[x (-2 + x^20)^3]]/(-7 + x)");
}

/* R6-D04a: 1/(x (x^3 + a)^(1/3) Sqrt[x + 1]).  The Kummer piece is
 * Y^6 = (1 + x)^3 (a + x^3)^4, where no factor of G has a multiplicity prime
 * to 6: no prime of good reduction has a frame centre, and goodPrimes searched
 * 20000 primes before an internal goodPrimeSearchBound.  It now declines at
 * once.  The general engine then built its record over Q(a) by two quotients
 * on the integral basis (y' and the integrand: 230 s of determinant and
 * adjugate); they are taken in the power basis (powerQuotient), and the
 * integral is certified non-elementary at a good specialisation. */
static void test_d04a(void) {
    TR_TRUE("Trager`Private`catchTrager[Trager`Private`goodPrimes[<|\"B\" -> <|\"m\" -> 6,"
            " \"G\" -> Expand[(1 + x)^3 (2 + x^3)^4], \"x\" -> x|>|>, 2]][[1]] === \"Decline\"");
    /* the power-basis quotient is the basis quotient, over Q and over Q(a) */
    TR_TRUE("Block[{rF = Trager`Private`fieldQ[], rB, rN = Yq^2 + zq Yq + 1, rD = 3 Yq^2 - zq, rP, rA},"
            " rB = Trager`Private`generalCurve[Yq^3 - zq^3 - zq - 1, Yq, zq, 1];"
            " rP = Trager`Private`powerQuotient[rF, rB, CoefficientList[rN, Yq], CoefficientList[rD, Yq]];"
            " rA = Trager`Private`afDivide[rF, rB, Trager`Private`afFromY[rF, rB, rN, Yq], Trager`Private`afFromY[rF, rB, rD, Yq]];"
            " ListQ[rP] && Together[rP - rA] === {0, 0, 0}]");
    TR_TRUE("Block[{rF = Trager`Private`fieldFn[{pa}], rB, rN = Yq^2 + pa zq Yq + 1, rD = 3 Yq^2 - pa zq, rP, rA,"
            " Trager`Private`tragerParams = {pa}},"
            " rB = Trager`Private`generalCurve[Yq^3 - zq^3 - pa zq - 1, Yq, zq, 1, rF];"
            " rP = Trager`Private`powerQuotient[rF, rB, CoefficientList[rN, Yq], CoefficientList[rD, Yq]];"
            " rA = Trager`Private`afDivide[rF, rB, Trager`Private`afFromY[rF, rB, rN, Yq], Trager`Private`afFromY[rF, rB, rD, Yq]];"
            " ListQ[rP] && Together[rP - rA] === {0, 0, 0}]");
    TR_TRUE("MatchQ[TimeConstrained[Block[{Trager`$GeneralCurves = True},"
            " Trager`TragerIntegrate[1/(x (x^3 + pa)^(1/3) Sqrt[x + 1]), x]], 120], {\"not elementary\", _String}]");
}

/* R6-D04b: Sqrt[x - Sqrt[x^2 - 1]]/x on {-3, -1/2}.  Newton-Leibniz takes the
 * one-sided limits of the Trager antiderivative at the branch point x = -1;
 * the series of its ArcTanh term spent its time in so_leaf_count, a walk
 * exponential in the DAG size of coefficients with shared subtrees.  The walk
 * is capped (every caller compares it with a threshold), and the limit is
 * right. */
static void test_d04b(void) {
    TR_TRUE("With[{u = (Sqrt[2] Sqrt[1/(x + Sqrt[x^2 - 1])] (x + Sqrt[x^2 - 1]))/(1 + x + Sqrt[x^2 - 1])},"
            " TimeConstrained[Limit[ArcTanh[u], x -> -1, Direction -> \"FromBelow\"], 110] === -I Pi/2]");
}

/* R6-B04: dlog(y + 2^(1/6) x) on y^6 - 2 (x^2 + 1)^3.  The integrand's
 * constant splits the curve; on the quartic component, irreducible over
 * Q(2^(1/3)) but split by Sqrt[-3], generalConstantField factored the curve
 * over the declared constants with I and Sqrt[3] apart (degree 24 with
 * 2^(1/6)): 35 s for x/y, past 60 s with 2^(1/6).  The component through the
 * point is found over Q(the curve's constants, c) first. */
static void test_b04(void) {
    TR_TRUE("With[{F2 = 2 + 4 x^2 + 2 x^4 + 2^(2/3) y^2 + 2^(2/3) x^2 y^2 + 2^(1/3) y^4},"
            " With[{A = TimeConstrained[Trager`TragerIntegrateCurve[x/y, {F2, y}, x], 40]},"
            " !ListQ[A] && A =!= $Aborted && Max[Table[Max[Table[Abs[N[(D[A, x] - D[A, y] D[F2, x]/D[F2, y] - x/y) /."
            " {x -> x0, y -> y0}, 40]], {y0, y /. NSolve[(F2 /. x -> x0) == 0, y, WorkingPrecision -> 50]}]],"
            " {x0, {2/7, -5/3 + I/5, 3/2 - 2 I}}]] < 10^-30]]");
}

#define R6_GROUP(name, fn) \
    if (all || strcmp(g, name) == 0) { fn(); printf("  %s ok\n", name); fflush(stdout); }

int main(int argc, char** argv) {
    const char* g = argc > 1 ? argv[1] : "all";
    int all = strcmp(g, "all") == 0;
    tr_init();
    R6_GROUP("d01", test_d01);
    R6_GROUP("d02", test_d02);
    R6_GROUP("root", test_root);
    R6_GROUP("a01", test_a01);
    R6_GROUP("d03", test_d03);
    R6_GROUP("d05", test_d05);
    R6_GROUP("b06", test_b06);
    R6_GROUP("b05", test_b05);
    R6_GROUP("b01", test_b01);
    R6_GROUP("b02", test_b02);
    R6_GROUP("b03", test_b03);
    R6_GROUP("c02", test_c02);
    R6_GROUP("c04a", test_c04a);
    R6_GROUP("c04b", test_c04b);
    R6_GROUP("c04c", test_c04c);
    R6_GROUP("c03", test_c03);
    R6_GROUP("c05", test_c05);
    R6_GROUP("c01", test_c01);
    R6_GROUP("d04a", test_d04a);
    R6_GROUP("d04b", test_d04b);
    R6_GROUP("b04", test_b04);
    printf("trager_adversarial_r6 (%s): %d assertions passed\n", g, tr_assertions);
    return 0;
}
