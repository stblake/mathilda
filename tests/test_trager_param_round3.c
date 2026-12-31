/* test_trager_param_round3.c
 *
 * Trager over Q(params), round 3 (docs/notes/TRAGER_PARAMETERS.md, sections
 * 16-19):
 *
 *   - general plane curves over Q(params): the integral closure by Round 2
 *     (ParamBasis.m, tragerOption["ParamIntegralBasis"]), the residue
 *     polynomial read at specialisations and proved (Lemma R',
 *     tragerOption["ResidueBySpecialization"]), the native characteristic
 *     polynomial over Q(params)[x] (tragerOption["ParamResidueNorm"]), the
 *     trace certificate at a good specialisation (Theorem G,
 *     tragerOption["ParamGeneralTraceCertificate"]).  Nested radicals Unnest
 *     cannot flatten and composita with two monomials in one Kummer class
 *     declined before;
 *   - RootSum bodies reduced modulo the RootSum polynomial
 *     (tragerOption["RootSumReduceBodies"]) and even quartic RootSums over
 *     Q(params) written out (RootSumPresent`$ParamBiquadratic);
 *   - the residue polynomial of radical curves over Q(params) without the
 *     resultant (Lemma R), inverses modulo a polynomial over Q(params) by one
 *     linear system (tragerOption["ParamCoprimeInverse"]): d-10/ab 8.3 s ->
 *     about 1.4 s.
 * Fixtures carry time and LeafCount bounds; each new route has its switch,
 * and the differentials compare the two routes.
 */
#include "trager_test_utils.h"

#include <string.h>
#include <time.h>

static void define_helpers(void) {
    char* r = tr_eval(
        /* {seconds, LeafCount, verified, result} of the raw worker */
        "t3Run[f_] := Module[{t, r}, {t, r} = AbsoluteTiming[Integrate`Trager[f, x]];"
        "  {t, LeafCount[r], !ListQ[r] && FreeQ[r, Integrate] && TrueQ[PossibleZeroQ[D[r, x] - f]], r}]; "
        "t3NonElem[f_] := Module[{t, r}, {t, r} = AbsoluteTiming[Integrate`Trager[f, x]];"
        "  {t, MatchQ[r, {\"not elementary\", _String}], r}]; "
        "True");
    free(r);
}

/* ---- 1. general curves over Q(params) ---------------------------------- */

static void test_param_integral_basis(void) {
    /* y^2 = (z + a)^2 (z^3 + 1): the basis {1, y/(z + a)} */
    TR_TRUE("paramIntegralBasisData[y^2 - (z + a)^2 (z^3 + 1), y, z, fieldFn[{a}]] ==="
            " {{{a + z, 0}, {0, 1}}, {a + z, a + z}}");
    /* y^3 = z^2 (z + a): {1, y, y^2/z} */
    TR_TRUE("paramIntegralBasisData[y^3 - z^2 (z + a), y, z, fieldFn[{a}]] ==="
            " {{{z, 0, 0}, {0, z, 0}, {0, 0, 1}}, {z, z, z}}");
    /* a nonsingular quartic: the power basis */
    TR_TRUE("paramIntegralBasisData[(y^2 - z)^2 - a (z^3 + b), y, z, fieldFn[{a, b}]] ==="
            " {IdentityMatrix[4], {1, 1, 1, 1}}");
    /* the basis specialised agrees with the van Hoeij kernel's at that point:
     * the same denominators (y^2 = (z + 10/3)^2 (z^3 + 1)) */
    TR_TRUE("Module[{r = paramIntegralBasisData[y^4 - z (z^2 + a)^2, y, z, fieldFn[{a}]] /. a -> 10/3,"
            "  c = AlgebraicCurve[y^4 - z (z^2 + 10/3)^2, {z, y}][\"IntegralBasisData\"]},"
            " Sort[Exponent[#, z] & /@ (Last /@ c)] === Sort[Table[If[r[[1, i, i]] === 1, Exponent[r[[2, i]], z], 0], {i, 4}]]]");
}

static void test_param_general_answers(void) {
    /* gp-02: an algebraic answer */
    TR_TRUE("t3gp02 = t3Run[D[x Sqrt[a + Sqrt[x^3 + 1]], x]]; t3gp02[[3]]");
    TR_TRUE("t3gp02[[1]] < 20 && t3gp02[[2]] <= 40");
    /* gp-03: a logarithm (the residue polynomial by Lemma R', the native
     * characteristic polynomial): 87 s and a timeout before those */
    TR_TRUE("t3gp03 = t3Run[D[Log[x + Sqrt[a + Sqrt[x^3 + 1]]], x]]; t3gp03[[3]]");
    TR_TRUE("t3gp03[[1]] < 60 && t3gp03[[2]] <= 40");
    /* gp-04, gp-10: two more algebraic answers */
    TR_TRUE("Module[{r = t3Run[D[x^2 Sqrt[x + a Sqrt[x^3 + 1]], x]]}, r[[3]] && r[[1]] < 30 && r[[2]] <= 40]");
    TR_TRUE("Module[{r = t3Run[D[Sqrt[x - a] Sqrt[x^3 + 1] + Sqrt[(x - a) (x^3 + 1)], x]]},"
            " r[[3]] && r[[1]] < 20 && r[[2]] <= 60]");
}

static void test_param_general_certificates(void) {
    /* gp-01, gp-05: a pole at infinity of the Hermite remainder (exact: the
     * basis over Q(params) is the integral closure) */
    TR_TRUE("Module[{r = t3NonElem[1/Sqrt[a + Sqrt[x^3 + 1]]]}, r[[2]] && r[[1]] < 20]");
    TR_TRUE("Module[{r = t3NonElem[1/(x^2 Sqrt[a + Sqrt[x^3 + 1]])]}, r[[2]] && r[[1]] < 20]");
    /* gp-09: two monomials in one Kummer class, a holomorphic remainder */
    TR_TRUE("Module[{t, r}, {t, r} = AbsoluteTiming[TragerIntegrate[1/(Sqrt[x] Sqrt[x^3 + a]) + 1/Sqrt[x^4 + a x], x]];"
            " MatchQ[r, {\"not elementary\", _String}] && t < 20]");
    /* it is 0 for x < -a^(1/3), where the two terms cancel: Integrate itself
     * gives no "not elementary" (v0.7673) */
    TR_TRUE("!t3NonElem[1/(Sqrt[x] Sqrt[x^3 + a]) + 1/Sqrt[x^4 + a x]][[2]]");
    /* gp-06, gp-07: the trace certificate at a good specialisation (Theorem G) */
    TR_TRUE("Module[{r = t3NonElem[1/((x - b) Sqrt[a + Sqrt[x^3 + 1]])]},"
            " r[[2]] && r[[1]] < 30 && StringContainsQ[r[[3, 2]], \"good specialisation\"]]");
    TR_TRUE("Module[{r = t3NonElem[1/((x - 2) Sqrt[x + a Sqrt[x^3 + 1]])]}, r[[2]] && r[[1]] < 30]");
    /* the baselines agree */
    TR_TRUE("MatchQ[Integrate`Trager[1/((x - 2) Sqrt[2 + Sqrt[x^3 + 1]]), x], {\"not elementary\", _}]");
}

static void test_param_general_switches(void) {
    /* without the basis over Q(params) the former decline */
    TR_TRUE("Module[{r}, tragerOption[\"ParamIntegralBasis\"] = False;"
            " r = Integrate`Trager[D[x Sqrt[a + Sqrt[x^3 + 1]], x], x];"
            " tragerOption[\"ParamIntegralBasis\"] = True;"
            " MatchQ[r, {\"implementation incomplete\" | \"failed\", _}]]");
    /* without the trace certificate at a specialisation: no wrong verdict
     * (a decline or a timeout-free failure, never an answer) */
    TR_TRUE("Module[{r}, tragerOption[\"ParamGeneralTraceCertificate\"] = False;"
            " r = TimeConstrained[Integrate`Trager[1/((x - 2) Sqrt[x + a Sqrt[x^3 + 1]]), x], 30, $Aborted];"
            " tragerOption[\"ParamGeneralTraceCertificate\"] = True;"
            " r === $Aborted || ListQ[r]]");
    /* the residue polynomial by specialisation against the resultant, on a
     * remainder with a logarithmic part and a holomorphic rest (gp-11): the
     * same certificate, or no verdict in time by the resultant */
    TR_TRUE("Module[{r1, r2, f = D[Log[1 + x + Sqrt[x + 1] Sqrt[x^3 + a]], x] + 1/Sqrt[(x + 1) (x^3 + a)]},"
            " r1 = Integrate`Trager[f, x];"
            " tragerOption[\"ResidueBySpecialization\"] = False;"
            " r2 = TimeConstrained[Integrate`Trager[f, x], 40, $Aborted];"
            " tragerOption[\"ResidueBySpecialization\"] = True;"
            " MatchQ[r1, {\"not elementary\", _}] && (r2 === $Aborted || MatchQ[r2, {\"not elementary\", _}])]");
}

/* ---- 2. RootSum bodies in lowest form ---------------------------------- */

static void test_rootsum_reduce(void) {
    /* gc-06's cube-root family: Log[(a - 2 - u r^2)/(a - 2)] over r^3 = a - 2
     * is Log[u - r] up to a constant */
    TR_TRUE("rootSumReduceBodies[RootSum[2 - a + #1^3 &, Log[(-2 + a - (a + x)^(1/3) #1^2)/(-2 + a)] #1 &], x] ==="
            " RootSum[2 - a + #1^3 &, Log[(a + x)^(1/3) - #1] #1 &]");
    /* a body already in lowest form is kept */
    TR_TRUE("rootSumReduceBodies[RootSum[#1^3 - 2 &, Log[x - #1] #1 &], x] === RootSum[#1^3 - 2 &, Log[x - #1] #1 &]");
    /* gc-06/a: 0.9 s and leaf 132 before (1.6 s, leaf 162 in the round-2 audit) */
    TR_TRUE("Module[{r = t3Run[(Sqrt[x] + (x + a)^(1/3))/(x + 2)]}, r[[3]] && r[[1]] < 3 && r[[2]] <= 160]");
    TR_TRUE("Module[{r = t3Run[(Sqrt[x] + (x + a)^(1/3))/(x + b)]}, r[[3]] && r[[1]] < 3 && r[[2]] <= 170 && FreeQ[r[[4]], RootSum]]");
    TR_TRUE("Module[{r = t3Run[(x + a)^(1/3)/(x + 2)]}, r[[3]] && r[[1]] < 3 && r[[2]] <= 130]");
    /* the switch: both routes verify */
    TR_TRUE("Module[{r}, tragerOption[\"RootSumReduceBodies\"] = False;"
            " r = t3Run[(Sqrt[x] + (x + a)^(1/3))/(x + 2)];"
            " tragerOption[\"RootSumReduceBodies\"] = True; r[[3]]]");
}

static void test_param_biquadratic(void) {
    /* RootSum[1 + (1 - 4a) #^2 + a (1 - 4a)^2 #^4 &, ...] written out: a real
     * form whatever its size (the user's rule) */
    TR_TRUE("t3bq = t3Run[1/((x^2 + x + a) Sqrt[x])]; t3bq[[3]] && FreeQ[t3bq[[4]], RootSum | Complex]");
    TR_TRUE("t3bq[[1]] < 10 && t3bq[[2]] <= 1000");
    TR_TRUE("Module[{r = t3Run[1/((x^2 + b x + a) Sqrt[x])]}, r[[3]] && FreeQ[r[[4]], RootSum] && r[[1]] < 15]");
    /* the switch restores the RootSum */
    TR_TRUE("Module[{r}, RootSumPresent`Private`$ParamBiquadratic = False;"
            " r = t3Run[1/((x^2 + x + a) Sqrt[x])];"
            " RootSumPresent`Private`$ParamBiquadratic = True; r[[3]] && !FreeQ[r[[4]], RootSum]]");
}

/* ---- 3. the residue polynomial and inverses over Q(params) ------------- */

static void test_residue_specialisation(void) {
    /* d-10/ab: 8.3 s in the round-2 audit (50x its baseline) */
    TR_TRUE("t3d10 = t3Run[D[Log[(x^2 + b) Sqrt[x^3 + a] + x^3 + 1], x]]; t3d10[[3]]");
    TR_TRUE("t3d10[[1]] < 5 && t3d10[[2]] <= 80");
    /* the minimal polynomial of the residue function: W - 1/4, proved */
    TR_TRUE("Module[{N0 = -4 a x - 3 b x^2 + 6 a b x^2 - 7 x^4 + 2 a x^4 + 3 b x^5 - x^7,"
            "  E0 = -2 a + 2 a^2 b^2 + 4 a^2 b x^2 - 2 x^3 - 4 a x^3 + 4 a b^2 x^3 + 2 a^2 x^4 + 8 a b x^5 - 4 x^6"
            "       - 2 a x^6 + 2 b^2 x^6 + 4 a x^7 + 4 b x^8 - 2 x^9 + 2 x^10},"
            " Block[{tragerParams = {a, b}}, residueMinimalPolynomial[N0, E0, 2, a + x^3,"
            "   branchFreeDenominator[E0, a + x^3, x], x, W]] === -1/4 + W]");
    /* the switches: the same answer by the resultant and the Euclidean inverse */
    TR_TRUE("Module[{r}, tragerOption[\"ResidueBySpecialization\"] = False; tragerOption[\"ParamCoprimeInverse\"] = False;"
            " r = t3Run[D[Log[(x^2 + b) Sqrt[x^3 + a] + x^3 + 1], x]];"
            " tragerOption[\"ResidueBySpecialization\"] = True; tragerOption[\"ParamCoprimeInverse\"] = True;"
            " r[[3]] && r[[4]] === t3d10[[4]]]");
    /* the inverse by one linear system */
    TR_TRUE("Module[{F = fieldFn[{a, b}], p = x^3 + a x + b, q = x^2 + b x + a^2, s},"
            " s = kInvMod[F, q, p, x]; kRem[F, kc[F, s q], p, x] === 1]");
    TR_TRUE("kInvMod[fieldFn[{a}], x - a, (x - a) (x + 1), x] === None");
}

#define T3_TIMED(fn) do { clock_t c0 = clock(); fn(); \
    fprintf(stderr, "  %-34s %6.2f s\n", #fn, (double)(clock() - c0) / CLOCKS_PER_SEC); } while (0)

/* three groups, one ctest each (the 120 s alarm of test_utils.h is per
 * process): "general" (sections 1), "switches", "present" (2 and 3) */
int main(int argc, char** argv) {
    const char* g = argc > 1 ? argv[1] : "all";
    int all = strcmp(g, "all") == 0;
    tr_init();
    define_helpers();
    if (all || strcmp(g, "general") == 0) {
        T3_TIMED(test_param_integral_basis);
        T3_TIMED(test_param_general_answers);
        T3_TIMED(test_param_general_certificates);
    }
    if (all || strcmp(g, "switches") == 0) {
        T3_TIMED(test_param_general_switches);
    }
    if (all || strcmp(g, "present") == 0) {
        T3_TIMED(test_rootsum_reduce);
        T3_TIMED(test_param_biquadratic);
        T3_TIMED(test_residue_specialisation);
    }
    printf("trager_param_round3 (%s): %d assertions passed\n", g, tr_assertions);
    return 0;
}
