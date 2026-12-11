/* test_trager_param_nested.c
 *
 * Nested radicals with parameters: the family Sqrt[s (c x - s)], with
 * s = Sqrt[a x^2 - b] (b - a x^2 + c x s = s (c x - s)), over Q(a, b, c).
 * See docs/notes/TRAGER_PARAMETERS.md, section 6.
 *
 * Unnest's Euler step on the inner conic s^2 = a x^2 - b needs alpha with
 * alpha^2 = a. Over Q(a, b) there is none, and no rational point either, so
 * every member declined as "implementation incomplete (nested radicals)".
 * Unnest`paramSquareUnnest now writes a = kappa^2 (kappa a new parameter):
 *   - this is the same function over the constant field Q(a, ...)(Sqrt[a]);
 *   - the answer is mapped back with kappa = Sqrt[a] and verified;
 *   - a certificate over the larger constant field is one over Q(params).
 * Trager integrates the image over its own parameters (kappa, b, c).
 * Unnest`$ParameterSquares = False restores the former decline (differential
 * below).
 *
 * Every answer must pass PossibleZeroQ[D[F, x] - f], with no numeric
 * fallback, and stay inside the time and LeafCount bounds. Each member is
 * also run at rational specialisations: the generic answer must specialise
 * to an answer of the specialised integrand, and the verdicts must agree
 * there. One special value is legitimate: nr-04 is elementary exactly when
 * c^2 = a.
 */
#include "trager_test_utils.h"

#include <time.h>

static void define_helpers(void) {
    char* r = tr_eval(
        "npS = Sqrt[-b + a x^2]; npQ = b - a x^2 + c x npS; "
        "npF[1] = Sqrt[npQ]; "                          /* user example 1 */
        "npF[2] = npS/npQ^(3/2); "                      /* example 2 */
        "npF[3] = 1/npQ^(3/2); "                        /* example 3: algebraic */
        "npF[4] = Sqrt[npQ]/(b + a x^2)^2; "            /* example 4 */
        "npF[5] = Sqrt[npQ]/(b - a x^2 - c x npS); "    /* example 5: the conjugate */
        /* {seconds, LeafCount, verified (PossibleZeroQ only), result} */
        "npRun[f_] := Module[{t, r}, {t, r} = AbsoluteTiming[Integrate[f, x, Method -> \"Trager\"]];"
        "  {t, LeafCount[r], FreeQ[r, Integrate] && TrueQ[PossibleZeroQ[D[r, x] - f]], r}]; "
        "npRaw[f_] := Integrate`Trager[f, x]; "
        /* each example integrated once; the later sections reuse the answer */
        "npRunK[k_] := npRunK[k] = npRun[npF[k]]; "
        /* the generic answer F at a rational point s, against f at s: D[F(s)] - f(s) = 0 */
        "npSpecOK[F_, f_, s_] := TrueQ[PossibleZeroQ[D[F /. s, x] - (f /. s)]]; "
        /* rational points off the special locus c^2 = a (where the generic
         * answers of 1 and 4 have a pole in their coefficients) */
        "npPts = {{a -> 1, b -> 1, c -> 3}, {a -> 4, b -> 1, c -> 1}, {a -> 2, b -> 3, c -> 5}, {a -> 3, b -> -2, c -> 7}}; "
        "True");
    free(r);
}

static void test_unnest(void) {
    /* the image of a parameter square: flat radicals, kappa in place of a */
    TR_TRUE("Module[{u = Unnest`UnnestRadicals[npF[1], x]}, ListQ[u] && !Unnest`NestedRadicalQ[u[[1]], u[[2]]] && FreeQ[u[[1]], a]]");
    /* with a numeric, nothing changes: the Euler parameter is x + s */
    TR_TRUE("ListQ[Unnest`UnnestRadicals[npF[1] /. a -> 1, x]]");
    /* the former decline */
    TR_TRUE("Block[{Unnest`$ParameterSquares = False}, Unnest`UnnestRadicals[npF[1], x] === $Failed]");
    /* -a, and a rational multiple of a: kappa^2/r */
    TR_TRUE("ListQ[Unnest`UnnestRadicals[Sqrt[b + a x^2 + c x Sqrt[b - a x^2]], x]]");
    TR_TRUE("ListQ[Unnest`UnnestRadicals[Sqrt[b - 3 a x^2 + c x Sqrt[3 a x^2 - b]], x]]");
    /* two odd parameters in the leading coefficient: no candidate (declines as before) */
    TR_TRUE("Unnest`UnnestRadicals[Sqrt[1 - a b x^2 + x Sqrt[a b x^2 - 1]], x] === $Failed");
    /* ... Trager's general-curve engine over Q(params) answers it (round 3:
     * an integral basis over Q(params) by Round 2; verified, about 12 s) */
    TR_TRUE("Module[{t, r}, {t, r} = AbsoluteTiming[npRaw[Sqrt[1 - a b x^2 + x Sqrt[a b x^2 - 1]]]];"
            " !ListQ[r] && FreeQ[r, Integrate] && t < 60]");
    /* ... and without it (and without the product a b as one parameter,
     * round 4) the decline names the limitation */
    TR_TRUE("Module[{r}, Trager`Private`tragerOption[\"ParamIntegralBasis\"] = False;"
            " Trager`Private`tragerOption[\"ParamMonomial\"] = False;"
            " r = npRaw[Sqrt[1 - a b x^2 + x Sqrt[a b x^2 - 1]]];"
            " Trager`Private`tragerOption[\"ParamIntegralBasis\"] = True;"
            " Trager`Private`tragerOption[\"ParamMonomial\"] = True;"
            " MatchQ[r, {\"implementation incomplete\","
            " s_String /; StringContainsQ[s, \"Q(parameters)\"] && StringContainsQ[s, \"general-curve engine\"]}]]");
}

static void test_examples(void) {
    /* 1: elementary over Q(a, b, c) */
    TR_TRUE("Module[{r = npRunK[1]}, r[[3]] && r[[1]] < 60 && r[[2]] <= 2000 && FreeQ[r[[4]], Integrate`Trager]]");
    /* 2: not elementary over Q(a, b, c) (elementary exactly when c^2 = a) */
    TR_TRUE("MatchQ[npRaw[npF[2]], {\"not elementary\", _String}]");
    /* 3: purely algebraic -- Hermite only, no Log, ArcTan or RootSum */
    TR_TRUE("Module[{r = npRunK[3]}, r[[3]] && r[[1]] < 10 && r[[2]] <= 400 &&"
            " FreeQ[r[[4]], Log | ArcTan | ArcTanh | RootSum | Root]]");
    /* 4: elementary, with a log part over Q(a, b, c)(Sqrt[a]) */
    TR_TRUE("Module[{r = npRunK[4]}, r[[3]] && r[[1]] < 90 && r[[2]] <= 8000]");
    /* 5: elementary; integrand mixes both conjugates of the nested radical */
    TR_TRUE("Module[{r = npRunK[5]}, r[[3]] && r[[1]] < 60 && r[[2]] <= 3000]");
}

static void test_one_parameter(void) {
    /* each parameter alone (the others at 1, 1, 1) */
    TR_TRUE("AllTrue[{1, 3, 5}, Module[{r = npRun[npF[#] /. {b -> 1, c -> 1}]}, r[[3]] && r[[1]] < 30] &]");
    TR_TRUE("AllTrue[{1, 3, 5}, Module[{r = npRun[npF[#] /. {a -> 1, c -> 1}]}, r[[3]] && r[[1]] < 30] &]");
    TR_TRUE("AllTrue[{1, 3, 5}, Module[{r = npRun[npF[#] /. {a -> 1, b -> 1}]}, r[[3]] && r[[1]] < 30] &]");
    /* 2 with c alone: not elementary generically, elementary at c = 1 = Sqrt[a] */
    TR_TRUE("MatchQ[npRaw[npF[2] /. {a -> 1, b -> 1}], {\"not elementary\", _}]");
    TR_TRUE("!ListQ[npRaw[npF[2] /. {a -> 1, b -> 1, c -> 1}]]");
}

static void test_specialisation(void) {
    /* the generic answers specialise to answers at rational points */
    TR_TRUE("Module[{F = npRunK[3][[4]]}, AllTrue[npPts, npSpecOK[F, npF[3], #] &]]");
    TR_TRUE("Module[{F = npRunK[1][[4]]}, AllTrue[npPts, npSpecOK[F, npF[1], #] &]]");
    /* c^2 = a is a special value: the generic answer of 1 is singular there
     * (coefficients with a pole at c = Sqrt[a]), while the specialised
     * integrand is elementary -- the legitimate failure of a generic answer */
    TR_TRUE("Module[{F = npRunK[1][[4]]},"
            " !FreeQ[Quiet[F /. {a -> 1, b -> 1, c -> 1}], ComplexInfinity | Indeterminate] &&"
            " !ListQ[npRaw[npF[1] /. {a -> 1, b -> 1, c -> 1}]]]");
    /* and the rational specialisations are decided the same way */
    TR_TRUE("AllTrue[npPts, !ListQ[npRaw[npF[3] /. #]] &]");
    TR_TRUE("AllTrue[npPts, !ListQ[npRaw[npF[1] /. #]] &]");
    /* example 2: not elementary at the points with c^2 != a */
    TR_TRUE("AllTrue[{{a -> 2, b -> 3, c -> 5}, {a -> 3, b -> -2, c -> 7}, {a -> 4, b -> 1, c -> 1}},"
            " MatchQ[npRaw[npF[2] /. #], {\"not elementary\", _}] &]");
    TR_TRUE("!ListQ[npRaw[npF[2] /. {a -> 4, b -> 1, c -> 2}]]");
}

static void test_differential(void) {
    /* the former route (no parameter squares, and no general-curve basis
     * over Q(params), round 3) declines with "nested radicals"; the new one answers */
    TR_TRUE("Module[{r}, Trager`Private`tragerOption[\"ParamIntegralBasis\"] = False;"
            " r = Block[{Unnest`$ParameterSquares = False}, npRaw[npF[3]]];"
            " Trager`Private`tragerOption[\"ParamIntegralBasis\"] = True;"
            " MatchQ[r, {\"implementation incomplete\", s_String /; StringStartsQ[s, \"nested radicals\"]}]]");
    TR_TRUE("Module[{r}, Trager`Private`tragerOption[\"ParamIntegralBasis\"] = False;"
            " r = Block[{Unnest`$ParameterSquares = False}, npRaw[npF[1]]];"
            " Trager`Private`tragerOption[\"ParamIntegralBasis\"] = True;"
            " MatchQ[r, {\"implementation incomplete\", s_String /; StringStartsQ[s, \"nested radicals\"]}]]");
    /* a numeric leading coefficient: both routes give the same answer */
    TR_TRUE("Module[{f = npF[1] /. a -> 1, r1, r2}, r1 = npRaw[f];"
            " r2 = Block[{Unnest`$ParameterSquares = False}, npRaw[f]]; r1 === r2]");
}

#define NP_TIMED(fn) do { clock_t c0 = clock(); fn(); \
    fprintf(stderr, "  %-24s %6.2f s\n", #fn, (double)(clock() - c0) / CLOCKS_PER_SEC); } while (0)

int main(void) {
    tr_init();
    define_helpers();
    NP_TIMED(test_unnest);
    NP_TIMED(test_differential);
    NP_TIMED(test_examples);
    NP_TIMED(test_one_parameter);
    NP_TIMED(test_specialisation);
    printf("trager_param_nested: %d assertions passed\n", tr_assertions);
    return 0;
}
