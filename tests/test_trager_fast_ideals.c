/* test_trager_fast_ideals.c
 *
 * Fast ideal and divisor arithmetic in Trager's algorithm (docs/notes/
 * TRAGER_PLAN.md, "Fast ideal and divisor arithmetic: literature and design").
 *
 *   - FLINT`FiniteFieldReduce reduces every leaf into GF(p) and every product
 *     and power modulo p (and mu) as it is formed; "Direct" -> False is the
 *     former route (expand over Q, reduce once) and must agree exactly.
 *   - specFrameClass assembles the reduced class mod p of a divisor with large
 *     coefficients from the classes of its single residue divisors by
 *     doubling and adding; the reduced representative is unique, so the class
 *     must equal the class of the whole ideal (tragerOption["ReducedSpecClass"]
 *     -> False) exactly.
 *   - paramLinearSplit integrates an integrand linear (polynomial) in its
 *     parameters one coordinate at a time; only verified answers are taken.
 *   - fixtures with time and LeafCount bounds: the 3-torsion integrand
 *     (4 x^2 - 5)/((3 x^4 - 4) (x^2 + 1)^(1/4)), which took > 300 s, and its
 *     family (alpha x^2 + beta)/((3 x^4 - 4) (x^2 + 1)^(1/4)).
 */
#include "trager_test_utils.h"

#include <time.h>

static void define_helpers(void) {
    char* r = tr_eval(
        "fiF[al_, be_] := (al x^2 + be)/((3 x^4 - 4) (x^2 + 1)^(1/4)); fiMaxLeaf = 5000; "
        "fiUnDirect[e_] := e /. HoldPattern[FLINT`FiniteFieldReduce[z__, \"Direct\" -> False]] :> FLINT`FiniteFieldReduce[z]; "
        "fiSame[e_, p_] := FLINT`FiniteFieldReduce[e, Modulus -> p] === fiUnDirect[FLINT`FiniteFieldReduce[e, Modulus -> p, \"Direct\" -> False]]; "
        "fiSameQ[e_, p_, mu_] := FLINT`FiniteFieldReduce[e, Modulus -> p, Extension -> {t, mu}] === "
        "  fiUnDirect[FLINT`FiniteFieldReduce[e, Modulus -> p, Extension -> {t, mu}, \"Direct\" -> False]]; "
        /* run f, time it, verify it: {seconds, LeafCount, verified} */
        "fiRun[f_] := Module[{t, r}, {t, r} = AbsoluteTiming[Integrate[f, x, Method -> \"Trager\"]];"
        "  {t, LeafCount[r], FreeQ[r, Integrate] && TrueQ[PossibleZeroQ[D[r, x] - f]], r}]; "
        /* continuous on the real line: RealJumps, and independently on either
         * side of the former jump points (v0.7116: +-0.21086, +-1.31763,
         * +-1.75345, +-2.02992, +-7.12738, +-27.3018) and of the steps */
        "fiJump[r_, x0_, d_] := With[{c = Rationalize[x0, 0]}, Abs[N[(r /. x -> c + d) - (r /. x -> c - d), 30]]]; "
        "fiCont[f_, r_] := RootSumPresent`RealJumps[f, r, x] === {} &&"
        /* the former points to 5 digits: a window of +-10^-4, where a jump
         * (>= 0.011 in this family) would show over the integrand's own change */
        "  AllTrue[Join[#, -#] &[{0.21086, 1.31763, 1.75345, 2.02992, 7.12738, 27.3018}], fiJump[r, #, 10^-4] < 5 10^-3 &] &&"
        "  AllTrue[Cases[r, UnitStep[a_] :> (x /. First[Solve[a == 0, x]]), {0, Infinity}], fiJump[r, #, 10^-7] < 10^-4 &]; "
        "True");
    free(r);
}

static void test_ffreduce_direct(void) {
    /* the unexpanded products and powers the package passes, against the
     * former route, over GF(p) and GF(p^3) */
    TR_TRUE("SeedRandom[11]; AllTrue[Range[60], Function[k, Module[{e, g, p},"
            "  e = Sum[RandomInteger[{-50, 50}]/RandomInteger[{1, 12}] x^RandomInteger[5] t^RandomInteger[4] y^RandomInteger[2], {6}];"
            "  g = (e + 3/7 t^2 - 2)^RandomInteger[{0, 9}] (x - 1/3)^2 (t^3 + e) + Expand[e^2] - 5;"
            "  p = {5, 7, 11, 13, 101, 65537}[[Mod[k, 6] + 1]];"
            "  fiSame[g, p] && fiSameQ[g, p, t^3 + 2 t + 1]]]]");
    /* a denominator divisible by p in a leaf: the former route decides (here
     * the denominators cancel over Q, so it still reduces) */
    TR_TRUE("FLINT`FiniteFieldReduce[x/7 + 7 (x/7) - x/7, Modulus -> 7] === x");
    TR_TRUE("Head[FLINT`FiniteFieldReduce[x/7 + 1, Modulus -> 7]] === FLINT`FiniteFieldReduce");
    /* a power far above the degree of mu is reduced on the way */
    TR_TRUE("FLINT`FiniteFieldReduce[(t + 1)^1000 x, Modulus -> 13, Extension -> {t, t^2 + 1}] ==="
            " FLINT`FiniteFieldReduce[PolynomialRemainder[(t + 1)^1000, t^2 + 1, t, Modulus -> 13] x, Modulus -> 13]");
    TR_TRUE("FLINT`FiniteFieldReduce[(3 x^4 - 4 + 5/3 x y)^40 (x^2 + 1)^30, Modulus -> 10007] ==="
            " fiUnDirect[FLINT`FiniteFieldReduce[(3 x^4 - 4 + 5/3 x y)^40 (x^2 + 1)^30, Modulus -> 10007, \"Direct\" -> False]]");
    /* the package's scalar reduction under both settings */
    TR_TRUE("Module[{a, b}, a = gfKc[(2 x^2 + 1/3)^7 (x - 5)^3, 101];"
            " tragerOption[\"DirectScalars\"] = False; b = gfKc[(2 x^2 + 1/3)^7 (x - 5)^3, 101];"
            " tragerOption[\"DirectScalars\"] = True; a === b]");
}

static void test_spec_class_differential(void) {
    /* the trace-functional divisors of the 3-torsion integrand, captured on
     * the way */
    char* r = tr_eval(
        "fiCaptured = {}; "
        "PrependTo[DownValues[traceDivisorTest], HoldPattern[traceDivisorTest[o_, s_, n_]] /; !TrueQ[fiInside] :>"
        "  (AppendTo[fiCaptured, {o, s}]; Block[{fiInside = True}, traceDivisorTest[o, s, n]])]; "
        "Integrate[fiF[4, -5], x, Method -> \"Trager\"]; "
        "DownValues[traceDivisorTest] = Rest[DownValues[traceDivisorTest]]; Length[fiCaptured]");
    int ncap = atoi(r);
    free(r);
    if (ncap < 1) {
        fprintf(stderr, "FAIL %s:%d: no trace divisor captured\n", __FILE__, __LINE__);
        exit(1);
    }
    TR_TRUE("Max[Abs[fiCaptured[[1, 2]][\"b\"]]] > 2");
    /* Their own coefficients (758 and 8 10^10) are out of the whole-ideal
     * route's reach: small combinations of the same factor divisors, made of
     * degree 0 by the frame's place P (3 Delta_k - Delta_l - (3 d_k - d_l) P
     * and 5 (Delta_k - d_k P), d_k the degrees in the frame; nonzero classes),
     * are compared at the first good primes, by the reduced doubling and
     * adding and by the whole ideal -- the same class (jacKey: the unique
     * reduced representative) */
    r = tr_eval(
        "fiDegs[s_, fr_, red_, Fp_] := Table[-idealNormDegree[Fp, fr[\"B\"],"
        "  specFrameIdeal[Fp, fr, Join[s, <|\"b\" -> UnitVector[Length[s[\"b\"]], k], \"ref\" -> None|>], red][[1]]],"
        "  {k, Length[s[\"b\"]]}]; "
        "fiCombos[s_, d_] := With[{nb = Length[s[\"b\"]]}, Join["
        "  Flatten[Table[Join[s, <|\"b\" -> 3 UnitVector[nb, k] - UnitVector[nb, l],"
        "    \"ref\" -> {\"Pinf\", -(3 d[[k]] - d[[l]])}|>], {k, 1, nb}, {l, Complement[Range[nb], {k}]}], 1],"
        "  Table[Join[s, <|\"b\" -> 5 UnitVector[nb, k], \"ref\" -> {\"Pinf\", -5 d[[k]]}|>], {k, nb}]]]; True");
    free(r);
    TR_TRUE("AllTrue[fiCaptured, Function[cs, Module[{o = cs[[1]], s = cs[[2]], gps, ok = True, nz = 0},"
            "  gps = goodPrimes[o, 2];"
            "  Do[Module[{fr, red, Fp = fieldGF[g[\"p\"]], c1, c2},"
            "      {fr, red} = modPFrame[o, g];"
            "      Do[c1 = specFrameClass[Fp, fr, sp, red];"
            "        tragerOption[\"ReducedSpecClass\"] = False;"
            "        c2 = specFrameClass[Fp, fr, sp, red];"
            "        tragerOption[\"ReducedSpecClass\"] = True;"
            "        nz += Boole[c1[\"d\"] > 0];"
            "        ok = ok && Max[Abs[sp[\"b\"]]] > 2 && jacKey[c1] === jacKey[c2],"
            "        {sp, fiCombos[s, fiDegs[s, fr, red, Fp]]}]], {g, gps}];"
            "  ok && nz > 0]]]");
    /* the orders the two routes give agree as well */
    TR_TRUE("Module[{o = fiCaptured[[1, 1]], s, gp, fr, red, d, sp, a, b},"
            "  s = fiCaptured[[1, 2]]; gp = First[goodPrimes[o, 1]]; {fr, red} = modPFrame[o, gp];"
            "  d = fiDegs[s, fr, red, fieldGF[gp[\"p\"]]]; sp = First[fiCombos[s, d]];"
            "  a = catchTrager[torsionOrderSpec[o, sp]];"
            "  tragerOption[\"ReducedSpecClass\"] = False; b = catchTrager[torsionOrderSpec[o, sp]];"
            "  tragerOption[\"ReducedSpecClass\"] = True; a === b]");
}

static void test_param_split(void) {
    /* polynomial in the parameters, numerator only: split */
    TR_TRUE("Module[{f = (a x^2 + b)/((3 x^4 - 4) (x^2 + 1)^(1/4)), r},"
            " r = paramLinearSplit[f, f, x, \"Trager\"]; r =!= None && PossibleZeroQ[D[r, x] - f]]");
    /* a parameter inside the radical is no multiplier */
    TR_TRUE("paramLinearSplit[1/Sqrt[x^3 + a], 1/Sqrt[x^3 + a], x, \"Trager\"] === None");
    /* a parameter in the denominator: not split */
    TR_TRUE("paramLinearSplit[1/((x - a) Sqrt[x^3 + 1]), 1/((x - a) Sqrt[x^3 + 1]), x, \"Trager\"] === None");
    /* a coordinate without an antiderivative: no answer from the split (the
     * usual route decides) */
    TR_TRUE("paramLinearSplit[(a + b x)/((x - 3) Sqrt[x^3 - 2]), (a + b x)/((x - 3) Sqrt[x^3 - 2]), x, \"Trager\"] === None");
}

static void test_fixtures(void) {
    /* the 3-torsion integrand: > 300 s before (v0.7062), seconds now; the
     * residues give one orbit of degree 8 */
    /* (a RootSum of degree 8, leaf <= 400, through v0.7067; the presentation
     * now writes it as a real form over (+-249003 + 143762 Sqrt[3])^(1/4),
     * leaf ~1700: RootSumPresent.m prefers a verified real form whatever its
     * size) */
    TR_TRUE("Module[{r = fiRun[fiF[4, -5]]}, r[[3]] && r[[1]] < 60 && r[[2]] <= fiMaxLeaf && fiCont[fiF[4, -5], r[[4]]] &&"
            " FreeQ[r[[4]], RootSum | Complex]]");
    /* the family (alpha x^2 + beta)/((3 x^4 - 4) (x^2 + 1)^(1/4)): every
     * member is elementary.  The size of the real form is not deterministic:
     * the presentation ranks its candidates under CPU budgets (RealJumps
     * within 1 s each, the repair within repairTime[]), and a warm memo
     * changes the ranking.  Measured on one build (v0.7107 + C06/C14/C15),
     * one session: x^2/(...) 1708, 1881, 1912 and 2324 leaves, 1/(...) 1912,
     * 2297 and 2741.  So the bound (fiMaxLeaf) is 3500, above the measured
     * spread; verification, no RootSum and no complex constant are exact.
     * Each member jumped 10-12 times on the real line through v0.7116 (one
     * ArcTan winding round 0); since the pinned cuts (RootSumPresent.m) none:
     * fiCont.  3291-3307 leaves measured with the steps (UnitStep at 0 and
     * +-3/4), so fiMaxLeaf is 5000 */
    TR_TRUE("Module[{r = fiRun[fiF[1, 0]]}, r[[3]] && r[[1]] < 60 && r[[2]] <= fiMaxLeaf && fiCont[fiF[1, 0], r[[4]]] && FreeQ[r[[4]], RootSum | Complex]]");  /* real, leaf ~1700 (a RootSum, <= 400, through v0.7067) */
    TR_TRUE("Module[{r = fiRun[fiF[0, 1]]}, r[[3]] && r[[1]] < 60 && r[[2]] <= fiMaxLeaf && fiCont[fiF[0, 1], r[[4]]] && FreeQ[r[[4]], RootSum | Complex]]");  /* real (a RootSum, <= 400, through v0.7067) */
    TR_TRUE("Module[{r = fiRun[fiF[2, 3]]}, r[[3]] && r[[1]] < 60 && r[[2]] <= fiMaxLeaf && fiCont[fiF[2, 3], r[[4]]] && FreeQ[r[[4]], RootSum | Complex]]");  /* real (a RootSum, <= 400, through v0.7067) */
    /* with symbolic alpha, beta: > 120 s over Q(alpha, beta) before, by the
     * parameter split now */
    /* The leaf count is not deterministic: the answer is al F1 + be F2 over
     * the parameter split, and each piece's real presentation runs under CPU
     * budgets (the same piece measured 1726 and 1930 leaves on two runs).
     * Measured on one build (v0.7107 + C06/C14/C15): 3598, 4241, 4653, 5428,
     * 5487 leaves on five runs (the first call of a session and repeats
     * differ).  So the assertion is verification, no RootSum and no complex
     * constant, and a bound of two pieces at the former fixture bound (2 x 2500)
     * plus 1000 for the combination: 6000 (with the pieces at fiMaxLeaf the
     * sum can exceed it in principle; not seen in the measurements). */
    /* With the pinned cuts each piece carries its steps (6587 leaves
     * measured, al F1 + be F2 with F1, F2 ~3300 each), so the bound is two
     * pieces at fiMaxLeaf. */
    /* Each piece of the split is badly conditioned in machine arithmetic and
     * is integrated a second time with factored logands (FactoredLogands.m);
     * for both pieces that answer keeps RootSums and is not taken, so the
     * answer is the same and the time about doubles (31.8 s -> 61.8 s
     * measured alone): the bound is 120 s. */
    TR_TRUE("Module[{r = fiRun[(al x^2 + be)/((3 x^4 - 4) (x^2 + 1)^(1/4))]}, r[[3]] && r[[1]] < 120 && r[[2]] <= 2 fiMaxLeaf && FreeQ[r[[4]], RootSum | Complex]]");  /* real, leaf 3600-5500 (RootSums, <= 800, through v0.7067) */
}

#define FI_TIMED(fn) do { clock_t c0 = clock(); fn(); \
    fprintf(stderr, "  %-30s %6.2f s\n", #fn, (double)(clock() - c0) / CLOCKS_PER_SEC); } while (0)

int main(void) {
    /* five fixtures of the genus-1 family, each now presented continuous
     * (pinned cuts: 12-16 s apiece, 8-10 s before); with the ideal tests
     * the suite runs past the 120 s unit watchdog of test_utils.h (91 s at
     * v0.7116) */
    /* each badly conditioned member of the family is integrated a second
     * time with factored orbit logands (FactoredLogands.m: the answers were
     * wrong in machine arithmetic near the real poles), 20-35 s more apiece:
     * past the 300 s of v0.7116 */
    alarm(600);
    tr_init();
    define_helpers();
    FI_TIMED(test_ffreduce_direct);
    FI_TIMED(test_param_split);
    FI_TIMED(test_spec_class_differential);
    FI_TIMED(test_fixtures);
    printf("trager_fast_ideals: %d assertions passed\n", tr_assertions);
    return 0;
}
