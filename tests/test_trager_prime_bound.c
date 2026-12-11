/* test_trager_prime_bound.c
 *
 * The good-prime bound of the general torsion (docs/notes/TRAGER_PLAN.md,
 * "The good-prime bound"): generalGoodPrimesScan has no search cap under the
 * default options, because every condition it tests is a density condition
 * (Chebotarev), a finite condition, or a derived one implied outside an
 * explicit bad set (Theorem G: generalCurveBound; Theorem T:
 * c["TuitmanBadPrimes"]).  A derived failure outside the bad set is an
 * internal error, never a silent decline.
 *   - a curve whose branch points collide modulo the first 60 odd primes: the
 *     former 60-prime scan reported TorsionGeneral:no-good-primes, the scan now
 *     skips past them (every rejected prime lies in the bad set) and decides;
 *   - Theorem T checked against the kernel: at every p > n outside the bad
 *     set of c["TuitmanBadPrimes"], Tuitman's algorithm answers, on curves
 *     whose removed points collide mod small primes among them;
 *   - the invariants: a derived failure outside the bad set, and a kernel
 *     failure outside Tuitman's bad set, are internal errors; a restricted
 *     scan (the inert-frame preference) stays bounded and retryable;
 *   - the genus-13 and genus-15 witnesses of Tuitman's algorithm keep their
 *     verdicts (and stay well inside their former times).
 */
#include "trager_test_utils.h"

static void setup(void) {
    char* s = tr_eval(
        /* a wrapper on generalModPData logging {p, reason, outside the bad set} */
        "pbLog = {}; pbCtx = None;"
        "generalModPData[ctx_Association, p_Integer] /; !TrueQ[pbIn] := Block[{pbIn = True},"
        "  With[{r = generalModPData[ctx, p]}, pbCtx = ctx;"
        "    AppendTo[pbLog, {p, If[r === None, generalModPWhy, \"ok\"], generalCurveGoodQ[ctx, p]}]; r]];"
        "pbM = Times @@ Prime[Range[2, 61]];"
        "True");
    free(s);
}

static void test_collisions(void) {
    /* y^2 = x (x - M)(x - 2M)(x + M)(x - 3M), M the product of the odd primes
     * up to 283: the branch points collide modulo each of them, and the
     * reduction has genus 0 there.  The former scan (60 primes) ended at
     * TorsionGeneral:no-good-primes; the first good primes are 293 and 307 */
    TR_TRUE("Trager`TragerIntegrateCurve[1/((x - 1) y), {y^2 - x (x - pbM) (x - 2 pbM) (x + pbM) (x - 3 pbM), y}, x] === "
            "{\"not elementary\", \"residue divisor of infinite order: its orders modulo 293 and 307 disagree\"}");
    /* (the Q-basis construction's inert-frame preference keeps the former
     * 60-prime search and gives up; the complete search then skips the 60
     * bad primes and takes 293 and 307) */
    TR_TRUE("Select[pbLog, #[[2]] === \"ok\" &][[All, 1]] === {293, 307} && Max[pbLog[[All, 1]]] === 307");
    /* every rejected prime is in the bad set (a rejection outside it would
     * have been an internal error), each for the genus */
    TR_TRUE("Select[pbLog, #[[2]] =!= \"ok\" && #[[3]] &] === {} && "
            " Union[Select[pbLog, #[[2]] =!= \"ok\" &][[All, 1]]] === Prime[Range[2, 61]] && "
            " Union[Select[pbLog, #[[2]] =!= \"ok\" &][[All, 2]]] === {\"genus\"}");
    /* the bad set of Theorem G: P0 = max(n, deg h), and the odd primes up to
     * 283 divide disc h */
    TR_TRUE("Module[{cb = generalCurveBound[pbCtx]}, IntegerQ[cb[\"P0\"]] && "
            " AllTrue[Prime[Range[2, 61]], !generalCurveGoodQ[pbCtx, #] &] && generalCurveGoodQ[pbCtx, 293]]");
    TR_TRUE("generalScanModeQ[] && generalKernelModeQ[]");
}

static void test_tuitman_bound(void) {
    /* Theorem T against the kernel: outside the bad set, at p > n, Tuitman's
     * algorithm answers.  The last two curves have removed points that
     * collide mod 3, 5, 7, 11 (x(x - N)(x - 2N)(x + N), N = 1155) and mod the
     * primes of 30030 (the y-coefficient) */
    TR_TRUE("Module[{curves = {y^3 + x y + x^4 + 1, y^3 + x^3 + x y + 1, y^4 + x y + x^5 + 1, y^3 + x^2 y + x^5 + 2 x + 3,"
            "   y^3 + 5 x y^2 + x^4 - 7, y^3 + 30030 x y + x^4 + 1, y^3 - x (x - 1155) (x - 2310) (x + 1155)}, ok = True},"
            " Do[Module[{c = AlgebraicCurve[f, {x, y}], bp, n = Exponent[f, y]},"
            "    bp = c[\"TuitmanBadPrimes\"];"
            "    If[!MatchQ[bp, {_Integer, {___Integer}}], ok = False];"
            "    Do[If[AllTrue[bp[[2]], Mod[#, p] =!= 0 &] && !ListQ[Quiet[c[\"LPolynomial\", Modulus -> p, \"Tuitman\"]]],"
            "       ok = False; Print[\"FAIL Theorem T: \", f, \" mod \", p]],"
            "      {p, Select[Prime[Range[2, 6]], # > n &]}]],"
            "   {f, curves}]; ok]");
    /* the collisions are in the bad set, and the kernel declines at one of them */
    TR_TRUE("With[{bp = AlgebraicCurve[y^3 - x (x - 1155) (x - 2310) (x + 1155), {x, y}][\"TuitmanBadPrimes\"]},"
            " AllTrue[{5, 7, 11}, Function[p, AnyTrue[bp[[2]], Mod[#, p] === 0 &]]]]");
    TR_TRUE("!ListQ[Quiet[AlgebraicCurve[y^3 + x^3 + x y + 1, {x, y}][\"LPolynomial\", Modulus -> 7, \"Tuitman\"]]] && "
            " AnyTrue[AlgebraicCurve[y^3 + x^3 + x y + 1, {x, y}][\"TuitmanBadPrimes\"][[2]], Mod[#, 7] === 0 &]");
    /* the genus-13 record: a usable shift, the bad set small */
    TR_TRUE("With[{bp = AlgebraicCurve[y^3 + z + y z^9 + z^14 + z^15, {z, y}][\"TuitmanBadPrimes\"]},"
            " IntegerQ[bp[[1]]] && Select[Prime[Range[2, 40]], Function[p, AnyTrue[bp[[2]], Mod[#, p] === 0 &]]] === {3, 5, 23, 97}]");
}

static void test_invariants(void) {
    /* a derived condition failing outside the bad set is a bug of the
     * derivation: an internal error, not a decline */
    TR_TRUE("Block[{generalModPData}, generalModPData[_, _] := gmNone[\"genus\"];"
            " MatchQ[catchTrager[generalGoodPrimesScan[pbCtx, 2, 290]], tragerFail[\"Internal\", \"generalGoodPrimeBound\", _]]]");
    /* inside the bad set the same failure is skipped */
    TR_TRUE("Block[{generalModPData, pbN = 0}, generalModPData[ctx_, p_] := If[p < 293, gmNone[\"genus\"], pbN++; <|\"p\" -> p, \"h\" -> 1|>];"
            " (#[\"p\"] & /@ catchTrager[generalGoodPrimes[pbCtx, 2]]) === {293, 307}]");
    /* a density failure is always skipped, however far the scan goes */
    TR_TRUE("Block[{generalModPData}, generalModPData[ctx_, p_] := If[p < 1000, gmNone[\"residue\"], <|\"p\" -> p, \"h\" -> 1|>];"
            " (#[\"p\"] & /@ catchTrager[generalGoodPrimes[pbCtx, 2]]) === {1009, 1013}]");
    /* the inert-frame preference stays bounded: 60 primes without an inert
     * fibre, then a retryable Incomplete (the split frames are its fallback) */
    TR_TRUE("Block[{generalModPData, generalSplitFrameAllowed = False}, generalModPData[_, _] := gmNone[\"frame\"];"
            " With[{r = catchTrager[generalGoodPrimes[pbCtx, 2]]}, tragerRetryableQ[r] && r[[1]] === \"Incomplete\"]]");
    /* the frame under split frames is a derived condition */
    TR_TRUE("Block[{generalModPData}, generalModPData[_, _] := gmNone[\"frame\"];"
            " MatchQ[catchTrager[generalGoodPrimesScan[pbCtx, 2, 290]], tragerFail[\"Internal\", \"generalGoodPrimeBound\", _]]]");
}

static void test_witnesses(void) {
    /* Tuitman's witnesses (v0.7066: 19.4 s and 41.6 s): verdicts unchanged */
    TR_TRUE("(pbLog = {}; With[{t = AbsoluteTiming[Trager`TragerIntegrateCurve[1/((x - 2) y), {y^3 + x y + x^14 + x + 1, y}, x]]},"
            " t[[1]] < 120 && t[[2]] === {\"not elementary\", \"a trace functional of the residues gives a divisor of infinite order over Q(gamma), "
            "deg 2 (residue divisor of infinite order: its orders modulo 13 and 19 disagree)\"}])");
    TR_TRUE("Select[pbLog, #[[2]] =!= \"ok\" && #[[3]] &] === {}");
    TR_TRUE("(pbLog = {}; With[{t = AbsoluteTiming[Trager`TragerIntegrateCurve[1/((x - 2) y), {y^4 + x y + x^11 + 1, y}, x]]},"
            " t[[1]] < 120 && t[[2]] === {\"not elementary\", \"a trace functional of the residues gives a divisor of infinite order over Q(gamma), "
            "deg 1 (residue divisor of infinite order: its orders modulo 5 and 7 disagree)\"}])");
    TR_TRUE("Select[pbLog, #[[2]] =!= \"ok\" && #[[3]] &] === {}");
}

int main(void) {
    /* the two witnesses take about 40 s together */
    alarm(400);
    tr_init();
    setup();
    test_collisions();
    test_tuitman_bound();
    test_invariants();
    test_witnesses();
    printf("trager_prime_bound: %d assertions passed\n", tr_assertions);
    return 0;
}
