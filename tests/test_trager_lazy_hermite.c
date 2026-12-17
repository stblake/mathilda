/* test_trager_lazy_hermite.c
 *
 * Unit tests for Bronstein's lazy Hermite reduction (INRIA RR-3562, 1998),
 * src/internal/trager/LazyHermite.m, and its wiring into the general-curve
 * engine (GeneralPipeline.m, the "AlgebraicPart" -> "BronsteinLazy" setting).
 *
 * The suitable basis (the I-basis, [RR] Sec 3) is pinned down by its DEFINING
 * properties, checked against the integral basis of generalCurve:
 *   - its derivation denominator E is squarefree;
 *   - every element is integral (its coordinates on the integral basis are
 *     polynomials);
 *   - the module contains the power basis (Winv is polynomial);
 *   - the derivation, however it was formed, agrees with the one rebuilt from
 *     the power basis (compared with rcZeroQ: kc over Q(params) is not a
 *     syntactically canonical form, so === can fail on equal polynomials).
 * The lazy reduction is checked by f = v' + r exactly, r with a squarefree
 * denominator on the final basis, including a case that extends the module
 * ([RR] Lemma 6 through the kernel modulo G) and integrands with poles over
 * singular points.  End to end, a zero remainder must give the same verified
 * antiderivative as the integral-basis route, a nonzero one must fall back to
 * it (the remainder of a lazy reduction proves nothing: Chen, Du and Kauers
 * 2021, Example 3), and the Integrate Method sub-option must reach the engine
 * only on the explicit stage.
 *
 * Top-level names carry a `t` prefix (Trager`Private` is on $ContextPath).
 */
#include "trager_test_utils.h"

static void setup(void) {
    char* s = tr_eval(
        "tQ = fieldQ[];"
        /* the monic shifted model the pipeline builds (generalShiftedModel) */
        "tShiftG[f_] := generalShiftedModel[baseField[], 1, f, y, x, z, y][\"g\"];"
        "tShiftGK[f_] := Lookup[generalShiftedModel[baseField[], 1, f, y, x, z, y], {\"g\", \"k\"}];"
        /* properties of a suitable basis on a curve g(z, y) */
        "tSuitableQ[F_, {tg_, tK_}] := Module[{tB0, tB, tBf, tn, tw},"
        "  tB0 = lazyPowerRecord[F, tg, y, z]; tB = lazySuitableBasis[F, tB0];"
        "  tBf = generalCurve[tg, y, z, tK, F]; tn = tB[\"m\"]; tw = lazyWinv[F, tB];"
        "  lazySquarefreeQ[F, tB[\"E\"], z] &&"
        "  AllTrue[Flatten[Table[Together[Sum[tB[\"R\"][[i, tia]]/tB[\"L\"] tBf[\"Winv\"][[tia, j]], {tia, tn}]], {i, tn}, {j, tn}]], PolynomialQ[#, z] &] &&"
        "  AllTrue[Flatten[tw[\"Winv\"]], PolynomialQ[#, z] &] &&"
        "  With[{em = lazyDerivation[F, tw, tw[\"R\"], tw[\"L\"], tw[\"Winv\"]]},"
        "    rcZeroQ[F, em[[1]] - tB[\"E\"]] && AllTrue[Flatten[em[[2]] - tB[\"Md\"]], rcZeroQ[F, #] &]]];"
        /* the lazy reduction of the integrand f(x, y) on the shifted curve:
           {identity f = v' + r, r squarefree on the final basis, r == 0, extensions} */
        "tLazy[F_, tF_, tf_] := Module[{tsm, tB0, tfe, tl, tBf, tw},"
        "  tsm = generalShiftedModel[F, tf, tF, y, x, z, y];"
        "  tB0 = lazyPowerRecord[F, tsm[\"g\"], y, z];"
        "  tfe = lazyPowerElement[F, tB0, tsm[\"fz\"], y];"
        "  tl = lazyHermiteReduce[F, tB0, tfe]; tBf = tl[\"Basis\"];"
        "  tw = lazyToW[F, tBf, tl[\"Remainder\"]];"
        "  {AllTrue[MapThread[rcZeroQ[F, #1 - #2] &, {tfe,"
        "     lazyToPower[F, tBf, lazyD[F, tBf, lazyToW[F, tBf, tl[\"Algebraic\"]]]] + tl[\"Remainder\"]}], TrueQ],"
        "   With[{d = commonDenominator[tw, z]}, Exponent[PolynomialGCD[d, D[d, z]], z] <= 0],"
        "   AllTrue[tl[\"Remainder\"], rcZeroQ[F, #] &], tl[\"Extensions\"]}];"
        "tDv[tg_, tF_] := Together[D[tg, x] - D[tg, y] D[tF, x]/D[tF, y]];"
        "True");
    free(s);
}

/* ---- the suitable basis ----------------------------------------------------- */
static void test_suitable(void) {
    /* the cusp y^2 = z^3 (z + 1): the power basis is already suitable (E = z (z + 1)
     * is squarefree) though y/z is integral and not in it -- suitable is weaker
     * than integral ([RR] Sec 3; Chen, Du and Kauers 2021, Sec 2) */
    TR_TRUE("Module[{tB = lazySuitableBasis[tQ, lazyPowerRecord[tQ, y^2 - z^3 (z + 1), y, z]]},"
            " tB[\"Steps\"] === 0 && tB[\"E\"] === z + z^2]");
    /* curves over Q whose power basis is not suitable: smooth, cusps, tacnodes,
     * higher degree in y (the benchmark 276 families S and D, small) */
    const char* curves[] = {
        "y^3 - x^2 (x + 1)",
        "y^4 + (x^4 - 3)^2 y + (x^4 - 3)^3",
        "y^4 - 2 (x^6 - 2) y^2 + (x^6 - 2)^2 - (x^6 - 2)^3 x",
        "y^5 + (x^6 + x + 1)^3 y + (x^6 + x + 1)^4",
        "y^6 + (x^4 - 2)^7 y + (x^4 - 2)^9",
        "y^3 + x y + x^3 + 1",
    };
    for (size_t k = 0; k < sizeof curves / sizeof curves[0]; k++) {
        char buf[512];
        snprintf(buf, sizeof buf, "tSuitableQ[tQ, tShiftGK[%s]]", curves[k]);
        TR_TRUE(buf);
    }
    /* the extension loop runs: S8 needs several steps */
    TR_TRUE("lazySuitableBasis[tQ, lazyPowerRecord[tQ, tShiftG[y^6 + (x^6 + x + 1)^4 y + (x^6 + x + 1)^5], y, z]][\"Steps\"] >= 2");
    /* both derivation routes give the same record */
    TR_TRUE("Module[{tg = tShiftG[y^5 + (x^6 + x + 1)^3 y + (x^6 + x + 1)^4], tb1, tb2},"
            " tb1 = Block[{}, tragerOption[\"LazyDerivation\"] = \"Update\"; lazySuitableBasis[tQ, lazyPowerRecord[tQ, tg, y, z]]];"
            " tb2 = Block[{}, tragerOption[\"LazyDerivation\"] = \"Rebuild\"; lazySuitableBasis[tQ, lazyPowerRecord[tQ, tg, y, z]]];"
            " rcZeroQ[tQ, tb1[\"E\"] - tb2[\"E\"]] && AllTrue[Flatten[tb1[\"Md\"] - tb2[\"Md\"]], rcZeroQ[tQ, #] &]]");
    /* over Q(a): the tacnode family of benchmark 276 */
    TR_TRUE("Block[{tragerParams = {tpa}}, tSuitableQ[baseField[], tShiftGK[y^4 - 2 (x^4 - tpa) y^2 + (x^4 - tpa)^2 - (x^4 - tpa)^3 x]]]");
}

/* ---- the lazy reduction ----------------------------------------------------- */
static void test_reduce(void) {
    /* poles over singular points, at branch points, and the benchmark integrand */
    const char* cases[][2] = {
        {"y^3 - x^2 (x + 1)", "y/x^3"},
        {"y^3 - x^2 (x + 1)", "y^2/(x^4 (x + 1)^2)"},
        {"y^3 - y - x", "1/(y^2 (x - 1)^2)"},
        {"y^3 + x y + x^3 + 1", "x/(y^3 (x + 2)^3)"},
        {"y^4 - x^3 - x", "y^3/x^4"},
        {"y^3 - 3 y - 2 x^2", "1/((y - 1)^2 (x - 3)^2)"},
    };
    for (size_t k = 0; k < sizeof cases / sizeof cases[0]; k++) {
        char buf[512];
        snprintf(buf, sizeof buf, "Take[tLazy[tQ, %s, %s], 2] === {True, True}", cases[k][0], cases[k][1]);
        TR_TRUE(buf);
    }
    /* a purely algebraic integral reduces to zero, on curves of benchmark 276 */
    TR_TRUE("Take[tLazy[tQ, y^4 + (x^4 - 3)^2 y + (x^4 - 3)^3, tDv[y/(x - 7), y^4 + (x^4 - 3)^2 y + (x^4 - 3)^3]], 3] === {True, True, True}");
    TR_TRUE("Take[tLazy[tQ, y^5 + (x^6 + x + 1)^3 y + (x^6 + x + 1)^4, tDv[y^2/(x - 7)^2, y^5 + (x^6 + x + 1)^3 y + (x^6 + x + 1)^4]], 3] === {True, True, True}");
    /* the module extension of [RR] Lemma 6 (kernel modulo G): P1 of benchmark 276 */
    TR_TRUE("Block[{tragerParams = {tpa}}, Module[{tF = y^4 + tpa (x^6 - 3)^2 y + (x^6 - 3)^3, tr},"
            " tr = tLazy[baseField[], tF, tDv[y/(x - 7), tF]];"
            " Take[tr, 3] === {True, True, True} && tr[[4]] >= 1]]");
    /* the kernel modulo G: T . S == 0 (mod G1), G1 | G, T not 0 mod G1, on a
     * matrix singular modulo a product (the split on a zero divisor) */
    TR_TRUE("Module[{tS = {{z^2 - 1, z - 1}, {z + 1, 1}}, tr},"
            " tr = lazyKernelMod[tQ, tS, (z - 1) (z + 1), z];"
            " ListQ[tr] && PolynomialRemainder[Expand[(z - 1) (z + 1)], tr[[1]], z] === 0 && Exponent[tr[[1]], z] > 0 && !AllTrue[tr[[2]], PolynomialRemainder[#, tr[[1]], z] === 0 &] &&"
            " AllTrue[tr[[2]] . tS, PolynomialRemainder[Expand[#], tr[[1]], z] === 0 &]]");
    TR_TRUE("lazyKernelMod[tQ, {{1, 0}, {0, 1}}, z - 1, z] === None");
}

/* ---- end to end -------------------------------------------------------------- */
static void test_integrate(void) {
    /* the lazy route and the integral-basis route give verified answers that
     * differ by a constant, on algebraic integrals over Q and Q(a) */
    const char* curves[] = {
        "y^4 + (x^4 - 3)^2 y + (x^4 - 3)^3",
        "y^4 - 2 (x^6 - 2) y^2 + (x^6 - 2)^2 - (x^6 - 2)^3 x",
        "y^4 - 2 (x^4 - tpa) y^2 + (x^4 - tpa)^2 - (x^4 - tpa)^3 x",
        "y^4 + tpa (x^6 - 3)^2 y + (x^6 - 3)^3",
    };
    for (size_t k = 0; k < sizeof curves / sizeof curves[0]; k++) {
        char buf[1024];
        snprintf(buf, sizeof buf,
            "Module[{tF = %s, tf, tr1, tr2}, tf = tDv[y/(x - 7), tF];"
            " tr1 = TragerIntegrateCurve[tf, {tF, y}, x, \"Trager\", \"AlgebraicPart\" -> \"BronsteinLazy\"];"
            " tr2 = TragerIntegrateCurve[tf, {tF, y}, x, \"Trager\"];"
            " !ListQ[tr1] && PossibleZeroQ[Together[tDv[tr1, tF] - tf]] &&"
            " PossibleZeroQ[Together[tDv[tr1 - tr2, tF]]]]",
            curves[k]);
        TR_TRUE(buf);
    }
    /* the lazy route really skipped the integral basis */
    TR_TRUE("Module[{tF = y^4 - 2 (x^6 - 2) y^2 + (x^6 - 2)^2 - (x^6 - 2)^3 x, tf, tr},"
            " tf = tDv[y/(x - 7), tF];"
            " tr = TragerIntegrateCurve[tf, {tF, y}, x, \"Trager\", \"AlgebraicPart\" -> \"BronsteinLazy\"];"
            " !ListQ[tr] && $LastEngine === \"General\" && tragerLastAlgebraicPart === \"BronsteinLazy\"]");
    /* a log part: the lazy remainder is not zero, and the integral-basis route
     * answers as it does without the setting.  The integrand's own logarithm
     * (curveOwnLogand, v0.7311) would answer Log[x + y] before either route,
     * so it is off here: this is a test of the fallback */
    TR_TRUE("Module[{tF = y^3 - y - x, tf = tDv[Log[x + y], y^3 - y - x], tr1, tr2},"
            " tragerOption[\"CurveOwnLogand\"] = False;"
            " tr1 = TragerIntegrateCurve[tf, {tF, y}, x, \"Trager\", \"AlgebraicPart\" -> \"BronsteinLazy\"];"
            " tr2 = TragerIntegrateCurve[tf, {tF, y}, x, \"Trager\"];"
            " tragerOption[\"CurveOwnLogand\"] = True;"
            " !ListQ[tr1] && PossibleZeroQ[Together[tDv[tr1 - tr2, tF]]] && tragerLastAlgebraicPart === \"Trager\"]");
    /* a non-elementary integral: dx/y^2 is holomorphic on the Fermat cubic
     * (genus 1), so the same certificate both ways */
    TR_TRUE("Module[{tF = y^3 + x^3 + 1, tr1, tr2},"
            " tr1 = TragerIntegrateCurve[1/y^2, {tF, y}, x, \"Trager\", \"AlgebraicPart\" -> \"BronsteinLazy\"];"
            " tr2 = TragerIntegrateCurve[1/y^2, {tF, y}, x, \"Trager\"];"
            " ListQ[tr1] && First[tr1] === \"not elementary\" && First[tr1] === First[tr2]]");
    /* an invalid value is a failure, not a silent default */
    TR_TRUE("MatchQ[TragerIntegrateCurve[1/y, {y^3 - y - x, y}, x, \"Trager\", \"AlgebraicPart\" -> \"Nope\"], {\"failed\", _String}]");
}

/* ---- Integrate's Method sub-option ------------------------------------------- */
static void test_method_option(void) {
    /* accepted on both Trager methods, answered as without it */
    TR_TRUE("Module[{tf = Together[D[Sqrt[x^3 + 1]/x, x]]},"
            " PossibleZeroQ[Together[D[Integrate[tf, x, Method -> {\"Trager\", \"AlgebraicPart\" -> \"BronsteinLazy\"}], x] - tf]]]");
    TR_TRUE("Quiet[Check[Integrate[1/Sqrt[x^3 + 1], x, Method -> {\"TragerKauers\", \"AlgebraicPart\" -> \"Trager\"}], \"msg\", Integrate::bdmtdopt]] =!= \"msg\"");
    /* through Integrate to the general engine (a Root integrand: RootCurve), the
     * lazy route answers, and the plain method still builds the basis */
    TR_TRUE("Module[{tF = y^5 + (x^6 + x + 1)^3 y + (x^6 + x + 1)^4, tw, tf, tr1, tr2, tp1, tp2},"
            " tw = Root[#^5 + (x^6 + x + 1)^3 # + (x^6 + x + 1)^4 &, 1];"
            " tf = tDv[y/(x - 7), tF] /. y -> tw;"
            " tr1 = Integrate[tf, x, Method -> {\"Trager\", \"AlgebraicPart\" -> \"BronsteinLazy\"}]; tp1 = tragerLastAlgebraicPart;"
            " tr2 = Integrate[tf, x, Method -> \"Trager\"]; tp2 = tragerLastAlgebraicPart;"
            " tr1 === tr2 && tr1 === tw/(x - 7) && tp1 === \"BronsteinLazy\" && tp2 === \"Trager\"]");
    /* an invalid value: Integrate::bdmtdopt, and the call stays unevaluated */
    TR_TRUE("Quiet[Check[Integrate[x, x, Method -> {\"Trager\", \"AlgebraicPart\" -> \"Nope\"}], \"msg\", Integrate::bdmtdopt]] === \"msg\"");
    TR_TRUE("Head[Quiet[Integrate[x, x, Method -> {\"Trager\", \"AlgebraicPart\" -> \"Nope\"}]]] === Integrate");
    /* not a sub-option of other methods */
    TR_TRUE("Head[Quiet[Integrate[x, x, Method -> {\"Risch\", \"AlgebraicPart\" -> \"BronsteinLazy\"}]]] === Integrate");
}

int main(void) {
    tr_init();
    setup();
    test_suitable();
    test_reduce();
    test_integrate();
    test_method_option();
    printf("trager_lazy_hermite: %d assertions passed\n", tr_assertions);
    return 0;
}
