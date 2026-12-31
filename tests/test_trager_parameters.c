/* test_trager_parameters.c
 *
 * Trager's algorithm over Q(params): the fixes of the parameters audit
 * (docs/notes/TRAGER_PARAMETERS.md, tools/trager_param_audit.py).
 *
 *   - Root numericalisation with machine-real COMPLEX coefficients at an MPFR
 *     precision takes the exact dyadic value of the body first.  Before, the
 *     complex path expanded the body in doubles, so every root came out at 53
 *     bits whatever the rung. PossibleZeroQ, which samples parameters at
 *     complex points, then read the residual of a correct RootSum answer as
 *     nonzero, and Trager failed its own check (AntiderivativeCheckFailed):
 *     1/((x^4 + b)^2 (x^4 + a)^(1/4)) and x^6/((b + x^4)(2 x^4 - a)^(3/4)).
 *   - paramGoodSpecialization compares the squarefree DECOMPOSITION of the
 *     curve (each multiplicity with its total degree), not a factorisation:
 *     tragerSquareFreeList returns irreducible factors over Q(params) (two
 *     quadratics) and their product at a rational point (one quartic). So no
 *     point was ever good (internal NoGoodParameterSpecialization).
 *     tragerOption["SpecializationProfile"] -> False restores the former test,
 *     and a differential checks it.
 * Fixtures carry time and LeafCount bounds.
 */
#include "trager_test_utils.h"

#include <time.h>

static void define_helpers(void) {
    char* r = tr_eval(
        /* {seconds, LeafCount, verified, result} under Method -> "Trager" */
        "tpRun[f_] := Module[{t, r}, {t, r} = AbsoluteTiming[Integrate[f, x, Method -> \"Trager\"]];"
        "  {t, LeafCount[r], FreeQ[r, Integrate] && TrueQ[PossibleZeroQ[D[r, x] - f]], r}]; "
        /* the raw worker's result, for a decline reason */
        "tpRaw[f_] := Integrate`Trager[f, x]; "
        "True");
    free(r);
}

static void test_root_complex_machine(void) {
    /* a Root with machine complex coefficients at 60 digits equals the Root
     * of the exact dyadic coefficients (the machine real IS that rational);
     * before the fix they differed at 2*10^-17 */
    TR_TRUE("Module[{bm = 0.28059127483090757 - 7.752483274415395 I, be, rt, rm, re},"
            " be = SetPrecision[bm, Infinity];"
            " rt[b_] := With[{bb = b}, Root[#^4 + (1 - 2 bb + bb^2)/(64 bb^2) # + (3 - bb)/(7 bb) &, 2]];"
            " rm = N[rt[bm], 60]; re = N[rt[be], 60]; Abs[rm - re] < 10^-55]");
    /* the real path, fixed before (v0.6091), stays so */
    TR_TRUE("Module[{bm = -1.72194, be, rt},"
            " be = SetPrecision[bm, Infinity];"
            " rt[b_] := With[{bb = b}, Root[#^3 + (1 - 2 bb + bb^2)/(64 bb^2) # - bb &, 1]];"
            " Abs[N[rt[bm], 60] - N[rt[be], 60]] < 10^-55]");
    /* a machine request is still a machine number */
    TR_TRUE("MachineNumberQ[Re[N[With[{bb = 0.3 - 7.7 I}, Root[#^4 + bb # + 1 &, 2]]]]]");
}

/* A certificate must hold for generic parameters: the branch of Sqrt[a^2 x^2]
 * was read at a > 0, and the first two integrands, zero for a < 0 < x, were
 * certified from v0.6587 to v0.7650 (tragerParamGuard). */
static void test_certificate_branch(void) {
    TR_TRUE("First[Integrate`Trager[(a x + Sqrt[a^2 x^2])/Sqrt[x^3 + 1], x]] === \"implementation incomplete\"");
    TR_TRUE("First[Integrate`Trager[(Sqrt[a^2 + a^2 x] + a Sqrt[1 + x])/Sqrt[x^3 + 2], x]] === \"implementation incomplete\"");
    TR_TRUE("First[Integrate`Trager[1/Sqrt[x^3 + a], x]] === \"not elementary\"");
    TR_TRUE("First[Trager`Private`tragerParamGuard[{\"not elementary\", \"r\"}, Sqrt[a^2 x^2], x]] === \"implementation incomplete\"");
    TR_TRUE("Trager`Private`tragerParamGuard[{\"not elementary\", \"r\"}, Sqrt[x + a], x] === {\"not elementary\", \"r\"}");
}

static void test_pzq_rootsum_parameters(void) {
    /* the witness of the audit: correct, verified, inside the bounds (it
     * failed its check after ~30 s at v0.7066) */
    TR_TRUE("Module[{r = tpRun[1/((x^4 + b)^2 (x^4 + a)^(1/4))]}, r[[3]] && r[[1]] < 90 && r[[2]] <= 600]");
    /* the minimal-field example with symbolic constants */
    TR_TRUE("Module[{r = tpRun[x^6/((b + x^4) (2 x^4 - a)^(3/4))]}, r[[3]] && r[[1]] < 40 && r[[2]] <= 500]");
    TR_TRUE("Module[{r = tpRun[x^6/((2 + x^4) (2 x^4 - a)^(3/4))]}, r[[3]] && r[[1]] < 40 && r[[2]] <= 500]");
    /* the falsifiers stay false */
    TR_FALSE("PossibleZeroQ[With[{c = (1 - 2 b + b^2)/(64 b^2)}, D[RootSum[#^4 + c &, # Log[x - #] &], x] + 4 c/(x^4 + c) + 10^-8]]");
    TR_TRUE("PossibleZeroQ[With[{c = (1 - 2 b + b^2)/(64 b^2)}, D[RootSum[#^4 + c &, # Log[x - #] &], x] + 4 c/(x^4 + c)]]");
}

static void test_specialization_profile(void) {
    /* the profile: multiplicities with total degrees */
    TR_TRUE("paramSquarefreeProfile[(x^2 + a) (x^2 + b x + 1), x] === paramSquarefreeProfile[x^4 + 3 x^2 + 1, x]");
    TR_TRUE("paramSquarefreeProfile[(x^2 + a)^2 (x + b), x] =!= paramSquarefreeProfile[(x^2 + 1) (x + 2)^2, x]");
    TR_TRUE("paramSquarefreeProfile[(x^2 + a)^2 (x + b), x] === {{1, 1}, {2, 2}}");
    /* c3-09 (goursat-020 with parameters): NoGoodParameterSpecialization before */
    TR_TRUE("Module[{r = tpRun[(x^2 + 2)/((x^2 + 1) (x^3 + a x)^(1/3))]}, r[[3]] && r[[1]] < 30 && r[[2]] <= 400]");
    TR_TRUE("Module[{r = tpRun[(x^2 + b)/((x^2 + 1) (x^3 + a x)^(1/3))]}, r[[3]] && r[[1]] < 60 && r[[2]] <= 400]");
    /* the elliptic image of the s(c x - s) family over Q(b, c): two quadratic
     * factors of the curve over Q(b, c), one quartic at every rational point */
    TR_TRUE("Module[{r = tpRun[Sqrt[(-2 b^2 - b^2 c + 4 b x^2 - 2 x^4 + c x^4)/(2 x^2)] (1/2 - (b + x^2)/(4 x^2))/2]},"
            " r[[3]] && r[[1]] < 30 && r[[2]] <= 600]");
}

static void test_profile_differential(void) {
    /* the former test declines where the new one answers; both agree where
     * the curve does not split over Q(params) */
    TR_TRUE("Block[{}, tragerOption[\"SpecializationProfile\"] = False;"
            " With[{r = tpRaw[(x^2 + 2)/((x^2 + 1) (x^3 + a x)^(1/3))]},"
            "  tragerOption[\"SpecializationProfile\"] = True;"
            "  MatchQ[r, {\"failed\", s_String /; StringContainsQ[s, \"NoGoodParameterSpecialization\"]}]]]");
    TR_TRUE("Module[{f = 1/((x - b) Sqrt[x^3 + a]), r1, r2},"
            " r1 = tpRaw[f]; tragerOption[\"SpecializationProfile\"] = False; r2 = tpRaw[f];"
            " tragerOption[\"SpecializationProfile\"] = True;"
            " r1[[1]] === r2[[1]] === \"not elementary\"]");
    TR_TRUE("Module[{f = x/((x^2 + b) Sqrt[x^4 + a]), r1, r2},"
            " r1 = tpRaw[f]; tragerOption[\"SpecializationProfile\"] = False; r2 = tpRaw[f];"
            " tragerOption[\"SpecializationProfile\"] = True;"
            " FreeQ[r1, Integrate`Trager] && !ListQ[r1] && PossibleZeroQ[D[r1 - r2, x]]]");
}

static void test_specialized_residual(void) {
    /* the orbit log part over Q(params) is taken on the residual at two
     * specialisations; the answer is proved by the final check */
    TR_TRUE("tragerLogRoutes = {}; Module[{r = tpRun[1/((x^4 + b)^2 (x^4 + a)^(1/4))]},"
            " r[[3]] && r[[1]] < 20 && MemberQ[tragerLogRoutes, \"SpecializedResidual\"]]");
    /* the exact residual (the former route) gives the same answer, slower */
    TR_TRUE("Module[{f = (x^2 + b)/((x^2 + 1) (x^3 + a x)^(1/3)), r1, r2},"
            " r1 = tpRaw[f]; tragerOption[\"SpecializedResidual\"] = False; tragerLogRoutes = {};"
            " r2 = tpRaw[f]; tragerOption[\"SpecializedResidual\"] = True;"
            " !MemberQ[tragerLogRoutes, \"SpecializedResidual\"] && !ListQ[r1] && !ListQ[r2] &&"
            " PossibleZeroQ[D[r1 - r2, x]]]");
    /* a wrong log part taken on the specialised residual (here: the first log
     * terms dropped) fails the final check, and the integration runs again
     * on the exact residual: still a verified answer, never a wrong one */
    TR_TRUE("Module[{f = (x^2 + b)/((x^2 + 1) (x^3 + a x)^(1/3)), r},"
            " tpN = 0; DownValues[tpKle] = DownValues[kauersLogExpressions] /. kauersLogExpressions -> tpKle;"
            " r = Block[{kauersLogExpressions}, "
            "   kauersLogExpressions[c_, l_, y_] := If[++tpN == 1, {}, tpKle[c, l, y]];"
            "   tpRaw[f]];"
            " tpN >= 2 && !ListQ[r] && PossibleZeroQ[D[r, x] - f]]");
    /* a certificate is never taken from the specialised residual */
    TR_TRUE("MatchQ[Block[{paramResidualZeroQ = (True &)}, tpRaw[1/((x - b) Sqrt[x^4 + a])]], {\"not elementary\", _}]");
}

static void test_param_radicals(void) {
    /* a radical of a parameter: the constant field Q(a)(Sqrt[a]) is Q(kappa)
     * with a = kappa^2.  Each verdict comes from the integrand over Q(kappa),
     * and each answer is checked at kappa = Sqrt[a] */
    TR_TRUE("Module[{r = tpRun[1/((x - Sqrt[a]) Sqrt[x^2 + 1])]}, r[[3]] && r[[1]] < 10 && r[[2]] <= 60]");
    TR_TRUE("Module[{r = tpRun[x/((x^2 + Sqrt[a]) Sqrt[x^4 + 1])]}, r[[3]] && r[[1]] < 10 && r[[2]] <= 60]");
    /* round 4: the denested biquadratic writes its RootSum out (leaf 152 with
     * a RootSum before, about 2300 real now: a real form wins whatever its size) */
    TR_TRUE("Module[{r = tpRun[(x + a^(1/3))/((x^3 + a) Sqrt[x^2 + 1])]}, r[[3]] && r[[1]] < 30 && r[[2]] <= 3000]");
    TR_TRUE("MatchQ[tpRaw[1/((x - Sqrt[a]) Sqrt[x^3 + 1])], {\"not elementary\", _}]");
    TR_TRUE("MatchQ[tpRaw[1/Sqrt[x^3 + Sqrt[a]]], {\"not elementary\", _}]");
    /* two square-root parameters beside a cube root (timed out before) */
    TR_TRUE("Module[{t, r}, {t, r} = AbsoluteTiming[tpRaw[1/((x - Sqrt[a] - Sqrt[b]) (x^3 + 1)^(1/3))]];"
            " t < 10 && MatchQ[r, {\"not elementary\", s_String /; StringContainsQ[s, \"Sqrt[a]\"]}]]");
    /* the specialisations agree: Sqrt[a] = 2 */
    TR_TRUE("MatchQ[tpRaw[1/((x - 2) (x^3 + 1)^(1/3))], {\"not elementary\", _}]");
    /* the former route: out of scope */
    TR_TRUE("Module[{r}, tragerOption[\"ParamRadicals\"] = False; r = tpRaw[1/((x - Sqrt[a]) Sqrt[x^2 + 1])];"
            " tragerOption[\"ParamRadicals\"] = True; MatchQ[r, {\"implementation incomplete\", _}]]");
    /* a radical of a multiple of a parameter (Sqrt[2 a]) is not taken */
    TR_TRUE("MatchQ[tpRaw[1/((x - Sqrt[2 a]) Sqrt[x^2 + 1])], {\"implementation incomplete\", _}]");
    /* a compositum over Q(params) the Kummer split cannot reach names the
     * limitation when the general engine has no basis over Q(params) (with
     * both on it answers this one, tests/test_trager_param_fields.c) */
    TR_TRUE("Module[{r}, tragerOption[\"KummerRationalize\"] = False; tragerOption[\"ParamIntegralBasis\"] = False;"
            " r = tpRaw[1/(Sqrt[x + a] + Sqrt[x - b])];"
            " tragerOption[\"KummerRationalize\"] = True; tragerOption[\"ParamIntegralBasis\"] = True;"
            " MatchQ[r, {\"implementation incomplete\","
            " s_String /; StringContainsQ[s, \"general-curve engine does not take symbolic parameters\"]}]]");
}

/* KauersPrincipal over Q(b) finds the generator of the square of the
 * principal ideal (x - b, Y - Z f') on Y^2 = x^2 + 1.  It returned None while
 * a Together inside its SelectFirst predicate answered in the internal
 * expanded form (SelectFirst was not on the evaluator's eval_transparent
 * list, src/core.c); tests/test_ratfun.c pins the form itself. */
static void test_kauers_principal_param(void) {
    TR_TRUE("Module[{gens, base, J, J2, g},"
            " gens = {Y^2 - x^2 - 1, x - b, Y - Z D[(x - b) (x^2 + 1), x], (1 + b^2) Z^2 - 1};"
            " base = {Y^2 - x^2 - 1, (1 + b^2) Z^2 - 1};"
            " J = Trager`WithParameters[{b}, Trager`GroebnerLex[gens, {x, Y, Z}]];"
            " J2 = Trager`WithParameters[{b}, Trager`GroebnerLex[Join[Flatten[Outer[Times, J, J]], base], {x, Y, Z}]];"
            " g = Trager`WithParameters[{b}, Trager`KauersPrincipal[J2, base, {x, Y, Z}]];"
            " g =!= None && !FreeQ[g, x]]");
}

#define TP_TIMED(fn) do { clock_t c0 = clock(); fn(); \
    fprintf(stderr, "  %-32s %6.2f s\n", #fn, (double)(clock() - c0) / CLOCKS_PER_SEC); } while (0)

int main(void) {
    tr_init();
    define_helpers();
    TP_TIMED(test_root_complex_machine);
    TP_TIMED(test_specialization_profile);
    TP_TIMED(test_profile_differential);
    TP_TIMED(test_certificate_branch);
    TP_TIMED(test_pzq_rootsum_parameters);
    TP_TIMED(test_specialized_residual);
    TP_TIMED(test_param_radicals);
    TP_TIMED(test_kauers_principal_param);
    printf("trager_parameters: %d assertions passed\n", tr_assertions);
    return 0;
}
