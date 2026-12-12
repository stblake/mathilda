/* test_trager_param_round4.c
 *
 * Trager over Q(params), round 4 (docs/notes/TRAGER_PARAMETERS.md, sections
 * 21-26):
 *
 *   - torsion of residue divisors on general plane curves over Q(params): the
 *     order at a good specialisation, then one principality test over
 *     Q(params) (Theorem T4, tragerOption["ParamGeneralTorsion"]);
 *   - speed: no Simplify of parametric log arguments in the presentation,
 *     Kummer exponents reduced to [0, 1) over Q(params)
 *     (tragerOption["KummerReduceExponents"]), the rational piece of a Kummer
 *     split with parameters, Round 2's kernels, the trace certificate's first
 *     good points under a budget (tragerOption["TraceSpecializationPoints"]);
 *   - residue minimal polynomials with parametric coefficients by
 *     specialise-and-prove (Lemma R'', tragerOption["ParamResidueMinimalPolynomial"]);
 *   - even-quartic RootSums over Q(params) denested (Lemma B,
 *     RootSumPresent`Private`$ParamBiquadraticDenest);
 *   - the feature-matrix gaps: radical constants with parameters
 *     (tragerOption["ConstantsAsParameters"]), parameters through one product
 *     (tragerOption["ParamMonomial"]), Kauers' heuristic over Q(params).
 * Fixtures carry time and LeafCount bounds; each new route has its switch.
 */
#include "trager_test_utils.h"

#include <string.h>
#include <time.h>

static void define_helpers(void) {
    char* r = tr_eval(
        /* {seconds, LeafCount, verified, result} of the raw worker */
        "t4Run[f_] := Module[{t, r}, {t, r} = AbsoluteTiming[Integrate`Trager[f, x]];"
        "  {t, LeafCount[r], !ListQ[r] && FreeQ[r, Integrate] && TrueQ[PossibleZeroQ[D[r, x] - f]], r}]; "
        "t4NonElem[f_] := Module[{t, r}, {t, r} = AbsoluteTiming[Integrate`Trager[f, x]];"
        "  {t, MatchQ[r, {\"not elementary\", _String}], r}]; "
        "t4Kauers[f_] := Module[{t, r}, {t, r} = AbsoluteTiming[Integrate`TragerKauers[f, x]];"
        "  {t, LeafCount[r], !ListQ[r] && FreeQ[r, Integrate] && TrueQ[PossibleZeroQ[D[r, x] - f]], r}]; "
        "True");
    free(r);
}

/* ---- 1. torsion on general curves over Q(params) ------------------------ */

static void test_param_general_torsion(void) {
    /* tq-04: y^2 = x (x^2 + (b^2 - 2a) x + a^2), P = (a, a b) of order 4, the
     * integrand Log[(y - b x)^2/x]/4 written on the compositum Sqrt[x] Sqrt[...]
     * (two monomials in one Kummer class: the general engine).  It declined
     * with the Internal gfModParameter before */
    TR_TRUE("Module[{r = t4Run[D[Log[Sqrt[x] Sqrt[x^2 + (1 - 2 a) x + a^2] - x], x]/2 - 1/(4 x)]},"
            " r[[3]] && r[[1]] < 20 && r[[2]] <= 60]");
    TR_TRUE("Module[{r = t4Run[D[Log[Sqrt[x] Sqrt[x^2 + (b^2 - 2 a) x + a^2] - b x], x]/2 - 1/(4 x)]},"
            " r[[3]] && r[[1]] < 40 && r[[2]] <= 70]");
    /* tq-05: order 3 on Sqrt[x + 1] Sqrt[x^2 + (a^2 - 1) x + (1 + a)^2] */
    TR_TRUE("Module[{r = t4Run[D[Log[Sqrt[x + 1] Sqrt[x^2 + (a^2 - 1) x + (1 + a)^2] - a x - 1 - a], x]/3]},"
            " r[[3]] && r[[1]] < 20]");
    /* the switch: the former failure, never an answer */
    TR_TRUE("Module[{r, f = D[Log[Sqrt[x] Sqrt[x^2 + (1 - 2 a) x + a^2] - x], x]/2 - 1/(4 x)},"
            " tragerOption[\"ParamGeneralTorsion\"] = False;"
            " r = Block[{tragerParams = {a}}, catchTrager[tragerIntegrateGeneralSurface[f, x, \"Trager\"]]];"
            " tragerOption[\"ParamGeneralTorsion\"] = True;"
            " tragerFailQ[r] && r[[1]] =!= \"NonElementary\"]");
    /* the baseline agrees */
    TR_TRUE("Module[{r = t4Run[D[Log[Sqrt[x] Sqrt[x^2 - x + 1] - x], x]/2 - 1/(4 x)]}, r[[3]]]");
}

/* ---- 2. speed ----------------------------------------------------------- */

static void test_param_speed(void) {
    /* n5-11/a: 48-61 s in rounds 2-3 (a Simplify of a parametric log argument
     * that its budget could not stop), a RootSum; now real */
    TR_TRUE("Module[{r = t4Run[((2 x + 1)/(x + a))^(1/6)]}, r[[3]] && r[[1]] < 15 && FreeQ[r[[4]], RootSum]]");
    /* kc-01: two monomials with a rational quotient are one Kummer piece */
    TR_TRUE("Module[{r = t4Run[D[Sqrt[x + a] (x + b)^(1/3), x]]}, r[[3]] && r[[1]] < 5 && r[[2]] <= 20]");
    TR_TRUE("Block[{KummerRadicals`$ReduceExponents = True},"
            " Length[KummerRadicals`KummerSplit[D[Sqrt[x + a] (x + 2)^(1/3), x], x]] === 1 &&"
            " TrueQ[KummerRadicals`KummerSplit[D[Sqrt[x + a] (x + 2)^(1/3), x], x][[1, 3]]]]");
    TR_TRUE("Length[KummerRadicals`KummerSplit[D[Sqrt[x + a] (x + 2)^(1/3), x], x]] === 2");
    /* kc-03/ab: the rational piece of the Kummer split, with parameters */
    TR_TRUE("Module[{r = t4Run[D[Log[Sqrt[x - a] + Sqrt[x - b] + x], x]]}, r[[3]] && r[[1]] < 40]");
    /* hg-05/b: the trace certificate's good points under a budget */
    TR_TRUE("Module[{r = t4NonElem[1/((x - b) (x^5 + 1)^(1/4))]}, r[[2]] && r[[1]] < 30]");
    /* the kernel by an integer projection equals the plain elimination */
    TR_TRUE("Module[{A = Table[Mod[i^2 + 3 j + i j, 7] - 3, {i, 12}, {j, 4}]},"
            " A = Join[A, {A[[1]] + A[[2]], 2 A[[3]] - A[[5]]}];"
            " Sort[kNullSpaceRight[fieldQ[], A]] === Sort[NullSpace[A]] || "
            " (Length[kNullSpaceRight[fieldQ[], A]] === Length[NullSpace[A]] &&"
            "  AllTrue[kNullSpaceRight[fieldQ[], A], A . # === ConstantArray[0, Length[A]] &])]");
    TR_TRUE("Module[{A = {{1, 2, 3}, {2, 4, 6}, {1, 0, 1}, {0, 1, 1}, {3, 2, 5}, {1, 1, 2}}},"
            " AllTrue[kNullSpaceRight[fieldQ[], A], A . # === {0, 0, 0, 0, 0, 0} &] && Length[kNullSpaceRight[fieldQ[], A]] === 1]");
}

/* ---- 3. residues by specialise-and-prove (Lemma R'') -------------------- */

static void test_param_residues(void) {
    /* deg Bp = 1: mu = W - (a + b^3) is the resultant itself, the route is
     * not taken (the bound d0 < deg Bp) */
    TR_TRUE("Block[{tragerParams = {a, b}}, residueMinimalPolynomial[1, x - b, 2, x^3 + a, x - b, x, W]] === None");
    /* a minimal polynomial with parametric coefficients below deg Bp: h is
     * (a + b)/4 at both roots of x^2 + b */
    TR_TRUE("Module[{mu = Block[{tragerParams = {a, b}}, residueMinimalPolynomialParam[1, x^2 + b, 2, x^2 (a + b), x^2 + b, x, W, 1]]},"
            " mu =!= None && Together[mu - (W - (a + b)/4)] === 0]");
    /* above the degree bound: the resultant (None here) */
    TR_TRUE("Block[{tragerParams = {a, b}}, residueMinimalPolynomialParam[1, x^4 + b x + 1, 2, x^3 + a, x^4 + b x + 1, x, W, 4]] === None");
    /* the same verdict by both routes on a third-kind integrand */
    TR_TRUE("Module[{r1, r2, f = 1/((x^2 + b) Sqrt[x^3 + a])},"
            " r1 = Integrate`Trager[f, x];"
            " tragerOption[\"ParamResidueMinimalPolynomial\"] = False;"
            " r2 = Integrate`Trager[f, x];"
            " tragerOption[\"ParamResidueMinimalPolynomial\"] = True;"
            " MatchQ[r1, {\"not elementary\", _}] && MatchQ[r2, {\"not elementary\", _}]]");
}

/* ---- 4. presentation and the matrix gaps -------------------------------- */

static void test_param_present(void) {
    /* rp-01: the denested biquadratic, real (626 leaves at round 3) */
    TR_TRUE("t4bq = t4Run[1/((x^2 + x + a) Sqrt[x])]; t4bq[[3]] && FreeQ[t4bq[[4]], RootSum | Complex] && t4bq[[2]] <= 400");
    TR_TRUE("Module[{r = t4Run[1/((x^2 + b x + a) Sqrt[x])]}, r[[3]] && FreeQ[r[[4]], RootSum] && r[[2]] <= 450]");
    /* the switch: the former, larger real form */
    TR_TRUE("Module[{r}, RootSumPresent`Private`$ParamBiquadraticDenest = False;"
            " r = t4Run[1/((x^2 + x + a) Sqrt[x])];"
            " RootSumPresent`Private`$ParamBiquadraticDenest = True;"
            " r[[3]] && FreeQ[r[[4]], RootSum] && r[[2]] > t4bq[[2]]]");
    /* ac-06: Sqrt[2] with parameters, the constant taken as a parameter */
    TR_TRUE("Module[{r = t4Run[D[Log[x + b + Sqrt[x^4 + Sqrt[2] a]], x]]}, r[[3]] && r[[1]] < 10]");
    TR_TRUE("Module[{r = t4Run[1/((x^2 + b) Sqrt[x^2 + Sqrt[3]])]}, r[[3]]]");
    /* ac-05: a generic certificate proves nothing at Sqrt[2]; since round 5
     * the certificate is read at a good point (b0, Sqrt[2]) over Q(Sqrt[2])
     * (Theorem GC, test_trager_param_round5.c) */
    TR_TRUE("MatchQ[Integrate`Trager[1/((x - b) Sqrt[x^3 + Sqrt[2]]), x], {\"not elementary\", _String?(StringContainsQ[#, \"Theorem GC\"] &)}]");
    TR_TRUE("Module[{r}, tragerOption[\"ConstantsAsParameters\"] = False;"
            " r = Integrate`Trager[D[Log[x + b + Sqrt[x^4 + Sqrt[2] a]], x], x];"
            " tragerOption[\"ConstantsAsParameters\"] = True;"
            " MatchQ[r, {\"implementation incomplete\", _}]]");
    /* ns-01/ab: a b as one parameter (14.6 s and a 6800-leaf RootSum before) */
    TR_TRUE("Module[{r = t4Run[Sqrt[1 - a b x^2 + x Sqrt[a b x^2 - 1]]]}, r[[3]] && r[[1]] < 15 && FreeQ[r[[4]], RootSum]]");
    TR_TRUE("Module[{r = t4Run[1/((x^2 + a/b) Sqrt[x^2 + 1])]}, r[[3]]]");
}

/* ---- 5. Kauers' heuristic over Q(params) -------------------------------- */

static void test_param_kauers(void) {
    /* Groebner bases over Q(params): the parameters are units, not variables */
    TR_TRUE("Block[{tragerParams = {b}}, groebnerLex[{(x - b)^2, x - b, Y^2 - x^2 - 1}, {x, Y}]] ==="
            " Sort[{x - b, Y^2 - 1 - b^2}]");
    /* answers (189 internal errors of the audit before) */
    TR_TRUE("Module[{r = t4Kauers[1/((x - b) Sqrt[x^2 + 1])]}, r[[3]] && r[[1]] < 10]");
    TR_TRUE("Module[{r = t4Kauers[Sqrt[x^2 + a]/(x - b)]}, r[[3]] && r[[1]] < 10]");
    TR_TRUE("Module[{r = t4Kauers[1/((x^2 + b) Sqrt[x^2 + a])]}, r[[3]] && r[[1]] < 10]");
    /* no principal power at a specialisation: Kauers' heuristic declines at
     * once, and Trager's construction for the component (overnight 5) gives
     * Trager's own certificate, as fast (0.3 s) */
    TR_TRUE("Module[{t, r}, {t, r} = AbsoluteTiming[Integrate`TragerKauers[1/((x - b) Sqrt[x^3 + a]), x]];"
            " t < 10 && r === Integrate`Trager[1/((x - b) Sqrt[x^3 + a]), x] && r[[1]] === \"not elementary\"]");
}

#define T4_TIMED(fn) do { clock_t c0 = clock(); fn(); \
    fprintf(stderr, "  %-34s %6.2f s\n", #fn, (double)(clock() - c0) / CLOCKS_PER_SEC); } while (0)

/* five groups, one ctest each (the 120 s alarm of test_utils.h is per
 * process): "torsion" (1), "speed" (2), "residues" (3), "present" (4),
 * "kauers" (5) */
int main(int argc, char** argv) {
    const char* g = argc > 1 ? argv[1] : "all";
    int all = strcmp(g, "all") == 0;
    tr_init();
    define_helpers();
    if (all || strcmp(g, "torsion") == 0) T4_TIMED(test_param_general_torsion);
    if (all || strcmp(g, "speed") == 0) T4_TIMED(test_param_speed);
    if (all || strcmp(g, "residues") == 0) T4_TIMED(test_param_residues);
    if (all || strcmp(g, "present") == 0) T4_TIMED(test_param_present);
    if (all || strcmp(g, "kauers") == 0) T4_TIMED(test_param_kauers);
    printf("trager_param_round4 (%s): %d assertions passed\n", g, tr_assertions);
    return 0;
}
