/* test_trager_high_index.c
 *
 * A single radical of large index (adversarial finding C03).  Every case below
 * timed out with Method -> "Trager" at v0.7090, although each is genus 0 (or
 * reduces to it) and the Automatic cascade answers it at once:
 *
 *   (x + 1)^(1/n)/x for n = 10, 12, 14, 16 .. 30     (n = 11, 13 were fast)
 *   (x^2 + 1)^(1/50)/x, 1/(x (x^24 + 1)^(1/24))       (u = x^k first)
 *   ((x + 1)^2 + 1)^(1/k)/(x + 1), k = 10, 13, 20     (genus about k/2 as given)
 *
 * The causes, each fixed where it lives:
 *  - the residue factors of Z^n - 1 pair up as q(Z), q(-Z) whenever n is even,
 *    and the scaled orbit grouping gave them one divisor Delta(gamma) -
 *    Delta(-gamma) whose generator (Y - gamma)/(Y + gamma) is DENSE in the
 *    integral basis; in genus 0 every orbit divisor is principal on its own,
 *    and the grouping is skipped (tragerOrbitLogTerms);
 *  - the exact residual inverted that dense element by a symbolic Det of its
 *    m x m multiplication matrix and m minors (afInverse, logDerivativeNF):
 *    now rationalElementInverse, with a closed form for a + b Y^j on a radical
 *    record (radicalBinomialInverse) and FLINT's fraction-free adjugate
 *    over K[x] (FLINT`PolynomialDetAdjugate, pm_adjugate_fflu) otherwise;
 *  - the orbit's reference P^(-kappa) was an ideal inverse, m^2 columns: now
 *    the closed form (x - a)^q <x - a, pi^e> (placeIdealTimes);
 *  - a radicand that is a polynomial in (x + c)^k is reduced by u = (x + c)^k
 *    (shiftedPowerReduce), not only for c = 0.
 *
 * Every answer must arrive within 30 s of CPU time (Internal`CPUTimeConstrained,
 * so machine load does not matter), have no Integrate left, and verify by
 * PossibleZeroQ[D[F, x] - f] AND numerically to 25 digits at three complex
 * points.  This push-tier suite keeps a few cases of each family (about 25 s of
 * CPU, inside the harness's 120 s watchdog under load); the full sweep, n =
 * 2 .. 30, k = 2 .. 20, (x^2 + 1)^(1/50)/x and the index-24 case, is
 * test_trager_high_index_stress (nightly).
 */
#include "trager_test_utils.h"

/* c03Check[f]: answered within 30 CPU seconds, and verified exactly and
 * numerically. */
static void define_check(void) {
    char* r = tr_eval(
        "c03Check[f_] := Module[{F = Internal`CPUTimeConstrained[Integrate[f, x, Method -> \"Trager\"], 30, $Failed], d},"
        "  If[F === $Failed || !FreeQ[F, Integrate], Return[False, Module]];"
        "  d = D[F, x] - f;"
        "  TrueQ[PossibleZeroQ[d]] &&"
        "  AllTrue[{37/100 + 71/100 I, -13/10 + 4/10 I, 21/10 - 9/10 I},"
        "    TrueQ[Quiet[Abs[N[d /. x -> #, 40]]] < 10^-25] &]]; True");
    free(r);
}

/* (x + 1)^(1/n)/x: every n whose cyclotomic factors pair up (n even) and the
 * largest n of the review. */
static void test_linear_radicand(void) {
    TR_TRUE("c03Check[(x + 1)^(1/10)/x]");
    TR_TRUE("c03Check[(x + 1)^(1/12)/x]");
    TR_TRUE("c03Check[(x + 1)^(1/20)/x]");
    /* the orbit route itself (with the RootSum route over the poles in t
     * off): no Q-basis construction over the splitting field */
    TR_TRUE("Block[{}, tragerLogRoutes = {}; Trager`WithTragerOptions[{\"LinearRadicandRootSum\" -> False},"
            " Trager`TragerIntegrate[(x + 1)^(1/12)/x, x]]; MemberQ[tragerLogRoutes, \"Orbit\"] && !MemberQ[tragerLogRoutes, \"QBasis\"]]");
    /* by default the RootSum of logands t - gamma (linearRadicandRootSum)
     * only where the radical engine's real answer is larger than 256 leaves:
     * (x + 1)^(1/12)/x is answered in real form (206 leaves), (x + 1)^(1/20)/x
     * by the RootSum */
    TR_TRUE("Block[{}, tragerLogRoutes = {}; Trager`TragerIntegrate[(x + 1)^(1/20)/x, x]; MemberQ[tragerLogRoutes, \"LinearRadicandRootSum\"]]");
}

/* The radicand reduced to a linear one first. */
static void test_reduced(void) {
    TR_TRUE("c03Check[1/(x (x^12 + 1)^(1/12))]");
    TR_TRUE("c03Check[((x + 1)^2 + 1)^(1/13)/(x + 1)]");
    /* no second integration for digits the radical itself has lost: at x =
     * 1/100 beside the pole, 1 + x^12 is 1. (24 s of the 30 s budget) */
    TR_TRUE("radicandSaturatedQ[1/(x (x^12 + 1)^(1/12)), x, 1/100]");
    TR_TRUE("!radicandSaturatedQ[1/(x (x^12 + 1)^(1/12)), x, 1/3]");
    TR_TRUE("!radicandSaturatedQ[1/(x (x + 1)^(1/12)), x, 1/100]");
    TR_TRUE("answerDigitsLost[1/(x (x^12 + 1)^(1/12)), Integrate[1/(x (x^12 + 1)^(1/12)), x, Method -> \"Trager\"], x] <= tragerOption[\"FactoredLogandsDigits\"]");
    /* the shift: c read from the radicand, which must then be a polynomial in
     * (x + c)^k; the answer in the integrand's own radicand */
    TR_TRUE("shiftedPowerReduce[((x + 1)^2 + 1)^(1/13)/(x + 1), x][[{1, 4}]] === {2, 1}");
    TR_TRUE("shiftedPowerReduce[(x^2 + 2 x + 3)^(1/5)/(x + 1), x][[{1, 4}]] === {2, 1}");
    TR_TRUE("shiftedPowerReduce[1/(x (x^2 + 2 x + 3)^(1/5)), x] === None");     /* x, not x + 1 */
    TR_TRUE("shiftedPowerReduce[(x^3 + x + 1)^(1/5)/(x + 1), x] === None");
    TR_TRUE("Integrate[(x + 1)/Sqrt[x^2 + 2 x + 2], x, Method -> \"Trager\"] === Sqrt[2 + 2 x + x^2]");
}

/* The kernels the fix rests on, against their references. */
static void test_kernels(void) {
    /* the fraction-free adjugate over Q(i)[x] and Q(a)[x]: adj . M = det Id and
     * det = Det[M]; a singular matrix still gets its adjugate */
    TR_TRUE("Module[{ok = True, n, M, r, d, A},"
            " SeedRandom[7];"
            " Do[n = RandomInteger[{2, 7}];"
            "   M = Table[Sum[RandomInteger[{-3, 3}] x^k t^j, {k, 0, 2}, {j, 0, 1}], {n}, {n}];"
            "   r = FLINT`PolynomialDetAdjugate[M, x, Extension -> {t, t^2 + 1}];"
            "   If[!ListQ[r], ok = False; Break[]]; {d, A} = r;"
            "   ok = ok && AllTrue[Flatten[Expand[A . M - d IdentityMatrix[n]]], PolynomialRemainder[#, t^2 + 1, t] === 0 &] &&"
            "     Expand[d - PolynomialRemainder[Expand[Det[M]], t^2 + 1, t]] === 0,"
            "  {30}]; ok]");
    TR_TRUE("FLINT`PolynomialDetAdjugate[{{x, t x}, {t, -1}}, x, Extension -> {t, t^2 + 1}] === {0, {{-1, -t x}, {-t, x}}}");
    TR_TRUE("Module[{M = {{x + a, 1, x}, {2, x a, 1}, {x, 0, a + 1}}, r},"
            " r = FLINT`PolynomialDetAdjugate[M, x, \"Parameters\" -> {a}];"
            " ListQ[r] && Together[Expand[r[[2]] . M - r[[1]] IdentityMatrix[3]]] === ConstantArray[0, {3, 3}]]");
    /* the closed forms on radical records, over Q and over the field of a
     * root of unity: P^k (k = -7 .. 7, m = 6) and I P^k against
     * idealPower/idealTimes (their reference cost grows fast in m and k), and
     * 1/(a + b Y^j) against the adjugate (m = 8, every j) */
    TR_TRUE("Module[{B = curveBasis[6, x + 1, x], ok = True, J, same},"
            " same[F_, I1_, I2_] := rcZeroQ[F, I1[\"den\"] - I2[\"den\"]] && AllTrue[Flatten[I1[\"M\"] - I2[\"M\"]], rcZeroQ[F, #] &];"
            " Do[J = idealFromGenerators[F, B, {PadRight[{kc[F, (x - 3)^2]}, 6],"
            "      Table[kc[F, (x - 3)^Mod[i, 2] (i + x + If[F[\"Type\"] === \"NF\", t, 0])], {i, 6}]}];"
            "   Do[ok = ok && same[F, idealPower[F, B, placeIdealAt[F, B, -1], k], placeIdealPower[F, B, -1, k]] &&"
            "       same[F, idealTimes[F, B, J, idealPower[F, B, placeIdealAt[F, B, -1], k]], placeIdealTimes[F, B, J, -1, k]],"
            "     {k, -7, 7}],"
            "  {F, {fieldQ[], extField[t, t^2 - t + 1]}}]; ok]");
    TR_TRUE("Module[{B = curveBasis[8, x + 1, x], F = extField[t, t^4 + 1], ok = True, u, r1, r2},"
            " Do[u = PadRight[{kc[F, x + 2 t]}, 8]; u[[j + 1]] = rc[F, (3 - t)/(x + 2)];"
            "   r1 = radicalBinomialInverse[F, B, u];"
            "   r2 = Block[{radicalBinomialInverse = (None &)}, rationalElementInverse[F, B, u]];"
            "   ok = ok && r1 =!= None && afZeroQ[F, afMinus[F, r1, r2]] && afZeroQ[F, afMinus[F, afTimes[F, B, u, r1], afOne[B]]],"
            "  {j, 1, 7}]; ok]");
}

int main(void) {
    tr_init();
    define_check();
    test_linear_radicand();
    test_reduced();
    test_kernels();
    printf("trager_high_index: %d assertions passed\n", tr_assertions);
    return 0;
}
