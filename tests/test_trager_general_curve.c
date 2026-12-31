/* test_trager_general_curve.c
 *
 * Unit tests for Trager's algorithm on GENERAL curves F(x, y) = 0:
 *   src/internal/trager/CurveGeneral.m   the basis record (generalCurve):
 *       van Hoeij integral basis normalised at infinity, structure
 *       constants, derivation matrix, genus, dim L(0);
 *   the general branches of Arithmetic.m (afTimes, afTimesPoly, afD,
 *       afFromY, afToY) and Hermite.m (hermiteSolveGeneral, [T] eq. (11));
 *   src/internal/trager/GeneralPipeline.m  shift, residues R(Z), the
 *       residue divisors delta_alpha = <D> + <D, G - alpha D'>^e, the
 *       logarithmic part and the end-to-end integrateGeneralCurve.
 *
 * The record is pinned down by its DEFINING properties on a set of curves
 * of genus 0..3, smooth and singular, radical and not:
 *   - the structure constants are polynomials, commutative and associative,
 *     and reproduce the curve (y * y^(n-1) = y^n reduced by g);
 *   - afD is a derivation (Leibniz) and agrees with differentiating the
 *     expression afToY under y' = -g_z/g_y;
 *   - genus = Sum delta - n + 1 equals AlgebraicCurveGenus of the curve
 *     (two independent routes: Riemann-Hurwitz / Plucker in C);
 *   - dim L(0) = 1 (the curves are absolutely irreducible), w_0 = 1;
 *   - the derivation denominator E is squarefree ([T] p.45 Lemma 1);
 *   - on a radical curve the general record has the genus of curveGenus.
 * Hermite reduction is checked by f = v' + r with a squarefree remainder
 * denominator, including integrands with poles over singular points (where
 * the congruence of [T] eq. (11) is genuinely coupled).  Every end-to-end
 * antiderivative is checked by differentiation on the curve; the
 * non-elementary verdicts are the classical ones (a nonzero holomorphic
 * differential in positive genus).
 *
 * Top-level names carry a `t` prefix (Trager`Private` is on $ContextPath).
 */
#include "trager_test_utils.h"

static void setup(void) {
    char* s = tr_eval(
        "tQ = fieldQ[];"
        /* curves F(x, y) and their genus over Q-bar */
        "tCurves = {y^2 - x^3 - 1, y^2 - x^2 - 1, y^3 - y - x, y^3 + x y + x^3 + 1,"
        "  y^3 - x^2 (x + 1), y^4 - x^3 - x, y^3 - 3 y - 2 x^2, y^2 - x^5 + x,"
        "  y^4 + x^4 - 1, y^3 + x^3 y + x};"
        /* the shifted model g(z, y) at the pipeline's shift point */
        "tShift[f_] := shiftedCurve[f, y, x, generalShiftPoint[f, y, x, 1], z];"
        "tBs = generalCurve[tShift[#], y, z] & /@ tCurves;"
        /* reduce an expression in y modulo g (rational in z) */
        "tRed[tB_, e_] := Module[{tt = Together[e]},"
        "  Together[PolynomialRemainder[Expand[Numerator[tt]], tB[\"g\"], y]/Denominator[tt]]];"
        /* the derivation d/dz on Q(z)(y) */
        "tDz[tB_, e_] := Together[D[e, z] - D[e, y] D[tB[\"g\"], z]/D[tB[\"g\"], y]];"
        "tElt[tB_, k_] := Table[(i + k + 1 + z^Mod[i k + 1, 3])/(z + i + k + 3), {i, 0, tB[\"m\"] - 1}];"
        "tPolyElt[tB_, k_] := Table[z^Mod[i + k, 3] + i - k, {i, 0, tB[\"m\"] - 1}];"
        "tSame[F_, ta_, tb_] := afZeroQ[F, afMinus[F, ta, tb]];"
        "True");
    free(s);
}

/* ---- the record ------------------------------------------------------------ */
static void test_record(void) {
    /* hand values: y^2 = x^3 + 1 at a = 0, g = z^3 y^2 - 1 - z^3 */
    TR_TRUE("Module[{tb = generalCurve[z^3 y^2 - 1 - z^3, y, z]},"
            " tb[\"W\"] === {{1, 0}, {0, z^2}} && tb[\"delta\"] === {0, 2} && tb[\"genus\"] === 1 &&"
            " tb[\"dimL1\"] === 1 && tb[\"E\"] === Expand[z (1 + z^3)]]");
    /* the conic: genus 0, w_1 = z y */
    TR_TRUE("Module[{tb = generalCurve[z^2 y^2 - 1 - z^2, y, z]}, tb[\"W\"] === {{1, 0}, {0, z}} && tb[\"genus\"] === 0]");
    /* not absolutely irreducible: l(0) = d = 2, and the genus is that of a component
       over K0, (Sum delta - n)/d + 1 -- y^2 = +-Sqrt[2] (x^6 + 1) has genus 2, and
       y^2 = +-Sqrt[2] (x^2 + 1) genus 0 (Sum delta - n + 1 gave 3 and 1) */
    TR_TRUE("Module[{tb = generalCurve[y^4 - 2 (x^6 + 1)^2, y, x, 3]},"
            " tb[\"delta\"] === {0, 0, 3, 3} && tb[\"dimL1\"] === 2 && tb[\"genus\"] === 2]");
    TR_TRUE("Module[{tb = generalCurve[y^4 - 2 (x^2 + 1)^2, y, x, 1]},"
            " tb[\"dimL1\"] === 2 && tb[\"genus\"] === 0]");
    /* infinity must be ordinary: an unshifted curve is refused (internal) */
    TR_TRUE("MatchQ[catchTrager[generalCurve[y^2 - 1 - 3 z - 2 z^2, y, z]], tragerFail[\"Internal\", \"generalCurveInfinityNotOrdinary\", _]]");
    TR_TRUE("ordinaryAtInfinityQ[tQ, z^3 y^2 - 1 - z^3, y, z]");
    TR_FALSE("ordinaryAtInfinityQ[tQ, y^2 - z^3 - 1, y, z]");
    for (int k = 1; k <= 10; k++) {
        char buf[1024];
#define CHK(expr) do { snprintf(buf, sizeof buf, "With[{tB = tBs[[%d]], tC = tCurves[[%d]]}, " expr "]", k, k); TR_TRUE(buf); } while (0)
        CHK("AssociationQ[tB] && generalCurveQ[tB]");
        /* genus: Sum delta - n + 1 against the C genus (two routes inside) */
        CHK("tB[\"genus\"] === AlgebraicCurveGenus[tC, {x, y}]");
        CHK("tB[\"genus\"] === AlgebraicCurveGenus[tB[\"g\"], {z, y}]");
        CHK("tB[\"dimL1\"] === 1 && tB[\"delta\"][[1]] === 0 && tB[\"W\"][[1]] === UnitVector[tB[\"m\"], 1]");
        CHK("OrderedQ[tB[\"delta\"]]");
        /* W Winv = 1 */
        CHK("Together[tB[\"W\"] . tB[\"Winv\"]] === IdentityMatrix[tB[\"m\"]]");
        /* structure constants are polynomials in z */
        CHK("AllTrue[Flatten[tB[\"tensor\"], 2], PolynomialQ[#[[2]], z] &]");
        /* E squarefree, Md polynomial */
        CHK("Exponent[PolynomialGCD[tB[\"E\"], D[tB[\"E\"], z]], z] === 0 && AllTrue[Flatten[tB[\"Md\"]], PolynomialQ[#, z] &]");
        /* ring laws */
        CHK("Module[{ta = tElt[tB, 1], tb = tElt[tB, 2]}, tSame[tQ, afTimes[tQ, tB, ta, tb], afTimes[tQ, tB, tb, ta]]]");
        CHK("Module[{ta = tElt[tB, 1], tb = tElt[tB, 2], tc = tPolyElt[tB, 3]},"
            " tSame[tQ, afTimes[tQ, tB, afTimes[tQ, tB, ta, tb], tc], afTimes[tQ, tB, ta, afTimes[tQ, tB, tb, tc]]]]");
        /* the curve itself: y y^(n-1) = y^n reduced */
        CHK("tSame[tQ, afTimes[tQ, tB, afFromY[tQ, tB, y, y], afFromY[tQ, tB, y^(tB[\"m\"] - 1), y]], afFromY[tQ, tB, y^tB[\"m\"], y]]");
        /* afToY / afFromY round trip; afToY of a product is the reduced product */
        CHK("Module[{ta = tElt[tB, 2]}, tSame[tQ, afFromY[tQ, tB, afToY[tB, ta, y], y], ta]]");
        CHK("Module[{ta = tElt[tB, 1], tb = tPolyElt[tB, 2]},"
            " Together[tRed[tB, afToY[tB, afTimes[tQ, tB, ta, tb], y] - afToY[tB, ta, y] afToY[tB, tb, y]]] === 0]");
        /* integral elements multiply to integral elements (afTimesPoly) */
        CHK("Module[{ta = tPolyElt[tB, 1], tb = tPolyElt[tB, 4]}, afTimesPoly[tQ, tB, ta, tb] === afCanon[tQ, afTimes[tQ, tB, ta, tb]] && afPolynomialQ[tQ, afTimesPoly[tQ, tB, ta, tb]]]");
        /* derivation: Leibniz, and agreement with d/dz on expressions */
        CHK("Module[{ta = tElt[tB, 1], tb = tElt[tB, 3]},"
            " tSame[tQ, afD[tQ, tB, afTimes[tQ, tB, ta, tb]],"
            "   afPlus[tQ, afTimes[tQ, tB, afD[tQ, tB, ta], tb], afTimes[tQ, tB, ta, afD[tQ, tB, tb]]]]]");
        CHK("Module[{ta = tElt[tB, 2]},"
            " Together[tRed[tB, afToY[tB, afD[tQ, tB, ta], y] - tDz[tB, afToY[tB, ta, y]]]] === 0]");
        /* division */
        CHK("Module[{ta = tElt[tB, 1], tb = tElt[tB, 2]}, tSame[tQ, afTimes[tQ, tB, afDivide[tQ, tB, ta, tb], tb], ta]]");
        /* the norm of y is (-1)^n g(z, 0)/lc_y g */
        CHK("rcZeroQ[tQ, afNorm[tQ, tB, afFromY[tQ, tB, y, y]] - (-1)^tB[\"m\"] (tB[\"g\"] /. y -> 0)/Coefficient[tB[\"g\"], y, tB[\"m\"]]]");
#undef CHK
    }
    /* radical curves through the general record keep their genus */
    TR_TRUE("AllTrue[{{2, x^3 + 1}, {3, x^2 (x + 1)}, {4, x^3 (x^2 + 1)}, {5, x^2 (x - 1)^3}, {6, x^3 (x + 1)^2}},"
            " generalCurve[tShift[y^#[[1]] - #[[2]]], y, z][\"genus\"] === curveGenus[#[[1]], #[[2]], x] &]");
}

/* ---- Hermite reduction on the coupled system -------------------------------- */
static void test_hermite(void) {
    /* f = v' + r, r with squarefree denominator, for integrands with poles at
     * ordinary points, at branch points and over singular points */
    const char* cases[][2] = {
        {"y^3 - x^2 (x + 1)", "y/x^3"},            /* pole over the cusp */
        {"y^3 - x^2 (x + 1)", "y^2/(x^4 (x + 1)^2)"},
        {"y^3 - y - x", "1/(y^2 (x - 1)^2)"},
        {"y^3 + x y + x^3 + 1", "x/(y^3 (x + 2)^3)"},
        {"y^4 - x^3 - x", "y^3/x^4"},
        {"y^2 - x^5 + x", "1/(y^3)"},
        {"y^4 + x^4 - 1", "x^2/(y^5)"},
        {"y^3 - 3 y - 2 x^2", "1/((y - 1)^2 (x - 3)^2)"},
    };
    for (size_t k = 0; k < sizeof cases / sizeof cases[0]; k++) {
        char buf[2048];
        snprintf(buf, sizeof buf,
            "Module[{tF = %s, tf = %s, ta, tg, tB, tfe, th},"
            " ta = generalShiftPoint[tF, y, x, Denominator[Together[tf]]];"
            " tg = shiftedCurve[tF, y, x, ta, z]; tB = generalCurve[tg, y, z];"
            " tfe = elementFromExpr[tQ, tB, Together[-(tf /. x -> ta + 1/z)/z^2], y];"
            " th = hermiteReduce[tB, tfe];"
            " tSame[tQ, tfe, afPlus[tQ, afD[tQ, tB, th[\"Algebraic\"]], th[\"Remainder\"]]] &&"
            " squarefreeDenominatorQ[th[\"Remainder\"], z]]",
            cases[k][0], cases[k][1]);
        TR_TRUE(buf);
    }
    /* the system is genuinely coupled on a non-radical curve: the derivation
     * matrix has off-diagonal entries (y^3 - y - x and the smooth cubic) */
    TR_TRUE("AllTrue[{tBs[[3]], tBs[[4]]}, AnyTrue[Flatten[Table[If[i =!= j, #[\"Md\"][[i, j]], 0], {i, #[\"m\"]}, {j, #[\"m\"]}]], # =!= 0 &] &]");
}

/* ---- residues and divisors -------------------------------------------------- */
static void test_residues(void) {
    /* 1/sqrt(x^2 + 1): the remainder -w1/(z (1 + z^2)) has residues +-1 at z = 0 */
    TR_TRUE("Module[{tB = generalCurve[z^2 y^2 - 1 - z^2, y, z], tZ},"
            " generalResiduePolynomial[tQ, tB, {0, -1}, Expand[z (1 + z^2)], tZ] === tZ^2 - 1]");
    /* no nonzero residue: the polynomial is 1 */
    TR_TRUE("Module[{tB = generalCurve[z^3 y^2 - 1 - z^3, y, z], tZ},"
            " generalResiduePolynomial[tQ, tB, {0, 1}, Expand[z (1 + z^3)], tZ] === 1]");
    /* the branch-place divisor: on y^2 = x (shifted), the place over the
     * branch point has ramification 2, and delta_alpha carries it */
    TR_TRUE("Module[{tg = shiftedCurve[y^2 - x, y, x, 1, z], tB, tI},"
            " tB = generalCurve[tg, y, z];"
            " tI = residueDivisorIdeal[tQ, tB, {1, 0}, Expand[z + 1], 1, 2];"
            " idealDegree[tQ, tB, tI] === 2]");
    /* idealSum: O + I = O */
    TR_TRUE("Module[{tB = tBs[[1]], tI}, tI = idealFromGenerators[tQ, tB, {{z, 0}}];"
            " idealSum[tQ, tB, idealUnit[tB], tI][\"M\"] === IdentityMatrix[2]]");
    /* curveDiscriminant: the finite branch points (y^2 = x^3 + 1, shifted at 0:
     * z = 0 (x = infinity) and the roots of 1 + z^3) */
    TR_TRUE("Module[{tB = tBs[[1]], td}, td = curveDiscriminant[tQ, tB];"
            " Exponent[PolynomialGCD[td, Expand[z (1 + z^3)]], z] === 4]");
}

/* ---- end to end ------------------------------------------------------------- */
static void tg_check(const char* F, const char* f) {
    char buf[4096];
    snprintf(buf, sizeof buf,
        "Module[{tF = %s, tf = %s, tr, tad, tchk},"
        " tr = catchTrager[integrateGeneralCurve[tf, tF, y, x, \"Trager\"]];"
        " If[!AssociationQ[tr], tr,"
        "  tad = generalAntiderivative[tr];"
        "  tchk = Together[D[tad /. y -> tyy[x], x] /. Derivative[1][tyy][x] -> (-D[tF, x]/D[tF, y] /. y -> tyy[x]) /. tyy[x] -> y] - tf;"
        "  PolynomialRemainder[Numerator[Together[tchk]], tF, y] === 0]]",
        F, f);
    TR_TRUE(buf);
}

static void tg_nonelem(const char* F, const char* f) {
    char buf[2048];
    snprintf(buf, sizeof buf,
        "MatchQ[catchTrager[integrateGeneralCurve[%s, %s, y, x, \"Trager\"]], tragerFail[\"NonElementary\", __]]",
        f, F);
    TR_TRUE(buf);
}

static void test_integrate(void) {
    /* genus 0 */
    tg_check("y^2 - x^2 - 1", "1/y");
    tg_check("y^2 - x^2 - 1", "x/y");
    tg_check("y^3 - y - x", "y");
    tg_check("y^3 - y - x", "1/y");
    tg_check("y^3 - y - x", "y^2/(x + 1)");
    tg_check("y^3 - x^2 (x + 1)", "1/y");                /* singular cubic, genus 0 */
    tg_check("y^3 - x^2 (x + 1)", "y/(x (x + 1))");
    tg_check("y^3 - 3 y - 2 x^2", "x/(y^2 - 1)");
    /* positive genus, elementary */
    tg_check("y^2 - x^3 - 1", "1/(x y)");
    tg_check("y^2 - x^3 - 1", "(3 x^2)/(2 y)");          /* d/dx y */
    tg_check("y^3 + x y + x^3 + 1", "x/y^2");
    /* positive genus, not elementary */
    tg_nonelem("y^2 - x^3 - 1", "1/y");
    tg_nonelem("y^2 - x^3 - 1", "x/y");
    tg_nonelem("y^3 + x y + x^3 + 1", "1/(3 y^2 + x)");  /* the holomorphic differential dx/F_y */
    tg_nonelem("y^4 + x^4 - 1", "1/y^3");                /* genus 3, holomorphic */
}

/* The orbit construction (generalOrbitLogPart): residues in an irreducible
 * factor of R of degree 6, whose splitting field the Q-basis route had to
 * build (degree up to 720; > 400 s).  Over Q(gamma), one orbit at a time,
 * the answer is a RootSum, verified on the curve. */
static void test_orbit(void) {
    tg_check("y^3 - y - x", "(3 x - 1)/((2 x^2 + 2 x + 2) y)");
    /* a degree-8 RootSum that RootSum itself cannot sum to a rational
     * function: the final check falls back to points on the curve */
    TR_TRUE("Module[{tr = catchTrager[integrateGeneralCurve[(y^3 + y^2 - x^2)/(3 x^2 - 2 x + 1), y^4 - x y^2 - x^3, y, x, \"Trager\"]]},"
            " AssociationQ[tr] && curveAntiderivativeQ[(y^3 + y^2 - x^2)/(3 x^2 - 2 x + 1), generalAntiderivative[tr], y^4 - x y^2 - x^3, y, x]]");
    TR_TRUE("curveAntiderivativeAtPointsQ[(y^3 - y - x)/(x + y) + RootSum[#^3 - x &, #^3 &] - 3 x, y^3 - y - x, y, x]");
    TR_FALSE("curveAntiderivativeAtPointsQ[(y - 1)/(3 y^2 - 1), y^3 - y - x, y, x]");
    TR_TRUE("Module[{tr = catchTrager[integrateGeneralCurve[(3 x - 1)/((2 x^2 + 2 x + 2) y), y^3 - y - x, y, x, \"Trager\"]]},"
            " AssociationQ[tr] && MemberQ[tr[\"Logs\"], {_, _RootSum, \"RootSum\"}]]");
    /* the derivation E w_i' = Sum_j M_ij w_j over GF(31) (a frame of the
     * degree-6 curve of (1 + x)^(1/3)/(Sqrt[x] + 1)): formed with polynomial
     * vectors (35 s -> 0.3 s), checked on the curve modulo g and 31 */
    TR_TRUE("Module[{g = 1 + 12 u + 9 u^2 + u^3 + 29 u^4 + 11 u^5 + 17 u^6 + 5 V + 12 u V + 10 u^2 V + 17 u^3 V + 2 u^4 V + 25 u^5 V"
            " + 12 V^2 + u V^2 + 15 u^2 V^2 + 26 u^3 V^2 + 21 u^4 V^2 + 6 V^3 + 25 u V^3 + 19 u^2 V^3 + 25 u^3 V^3 + 25 V^4 + 23 u V^4"
            " + 30 u^2 V^4 + V^6, Bp, vp = Table[V^j, {j, 0, 5}]},"
            " Bp = generalCurve[g, V, u, 1, fieldGF[31]];"
            " AllTrue[Range[6], Function[i, With[{wi = Together[Bp[\"W\"][[i]] . vp], md = Together[Bp[\"Md\"][[i]] . (Bp[\"W\"] . vp)]},"
            "   PolynomialRemainder[Numerator[Together[D[wi, u] - D[wi, V] D[g, u]/D[g, V] - md/Bp[\"E\"], Modulus -> 31]], g, V, Modulus -> 31] === 0]]]]");
    TR_TRUE("kLCM[fieldGF[31], {1, 1, 2}, u] === 1");
    TR_TRUE("kLCM[fieldGF[31], {u + 1, u^2 - 1, 32 u + 1}, u] === 30 + u^2");
    /* the trace of an element of Q[t]/(t^2 - 2): Tr(a + b t) = 2 a */
    TR_TRUE("generalTraceToQ[extField[tq, tq^2 - 2], {3 + 5 tq, x tq}] === {6, 0}");
}

/* ---- dispatch: the simple-radical engine is the fast path ------------------- */
static void test_dispatch(void) {
    /* flat and unnestable inputs never reach the general engine */
    const char* radical[] = {"1/Sqrt[x^2 + 1]", "Sqrt[x + Sqrt[x]]", "1/(x Sqrt[1 + Sqrt[x]])",
                             "Sqrt[x + 2 Sqrt[x - 1]]", "(Sqrt[x] + (1 + x)^(1/3))/x",
                             "1/(x Sqrt[1 + Sqrt[1 + x^3]])"};
    for (size_t k = 0; k < sizeof radical / sizeof radical[0]; k++) {
        char buf[1024];
        snprintf(buf, sizeof buf,
                 "Module[{tF = Integrate[%s, x, Method -> \"Trager\"]}, FreeQ[tF, Integrate] &&"
                 " PossibleZeroQ[D[tF, x] - (%s)] && Trager`$LastEngine === \"Radical\"]",
                 radical[k], radical[k]);
        TR_TRUE(buf);
    }
    /* a nested radical Unnest cannot flatten: the general engine proves it
     * not elementary (FriCAS agrees) */
    TR_TRUE("MatchQ[Quiet[Integrate`Trager[Sqrt[1 + Sqrt[1 + x^3]], x]], {\"not elementary\", _String}] &&"
            " Trager`$LastEngine === \"General\"");
    /* off: the old diagnosis */
    TR_TRUE("Block[{Trager`$GeneralCurves = False}, MatchQ[Quiet[Integrate`Trager[Sqrt[1 + Sqrt[1 + x^3]], x]],"
            " {\"implementation incomplete\" | \"failed\", _String}]]");
    /* the curve-level entry on arbitrary curves */
    TR_TRUE("Module[{tr = Trager`TragerIntegrateCurve[1/y, {y^3 - y - x, y}, x]},"
            " curveAntiderivativeQ[1/y, tr, y^3 - y - x, y, x] && Trager`$LastEngine === \"General\"]");
    TR_TRUE("Module[{tr = Trager`TragerIntegrateCurve[y/(x^2 + 1), {y^3 + y + x^2, y}, x]},"
            " ListQ[tr] || curveAntiderivativeQ[y/(x^2 + 1), tr, y^3 + y + x^2, y, x]]");
    TR_TRUE("MatchQ[Trager`TragerIntegrateCurve[1/y, {y^2 - x^3 - 1, y}, x], {\"not elementary\", _String}]");
    /* a non-monic curve x y^2 = x^2 + 1 (y not integral; genus 1): d(2 y) is
     * found, dx/(x y) = dx/Sqrt[x (x^2 + 1)] is the holomorphic differential */
    TR_TRUE("Module[{tr = Trager`TragerIntegrateCurve[(x^2 - 1)/(x^2 y), {x y^2 - x^2 - 1, y}, x]},"
            " !ListQ[tr] && curveAntiderivativeQ[(x^2 - 1)/(x^2 y), tr, x y^2 - x^2 - 1, y, x]]");
    TR_TRUE("MatchQ[Trager`TragerIntegrateCurve[1/(x y), {x y^2 - x^2 - 1, y}, x], {\"not elementary\", _String}]");
}

/* ---- torsion by reduction mod p (P7b) ------------------------------------------ */
static void test_torsion(void) {
    /* the class number from the place counts: #E(GF(5)) = 9 for y^2 = x^3 + x + 1 */
    TR_TRUE("generalClassNumber[y^2 - z^3 - z - 1, y, z, 5, 1] === 9");
    /* genus 2, supersingular mod 7: L(T) = 1 + 49 T^4 */
    TR_TRUE("generalClassNumber[y^2 - z^5 - 1, y, z, 7, 2] === 50");
    TR_TRUE("generalClassNumber[y^2 - z^2 - 1, y, z, 7, 0] === 1");
    /* torsion of order 8 (the classic x/Sqrt[x^4 + 10 x^2 - 96 x - 71]) in a
     * model the radical engine cannot take: a log of coefficient 1/8, verified */
    tg_check("Expand[(y - x)^2 - (x^4 + 10 x^2 - 96 x - 71)]", "x/(y - x)");
    TR_TRUE("Module[{tr = catchTrager[integrateGeneralCurve[x/(y - x), Expand[(y - x)^2 - (x^4 + 10 x^2 - 96 x - 71)], y, x, \"Trager\"]]},"
            " AssociationQ[tr] && tr[\"Logs\"][[All, 1]] === {1/8}]");
    /* a torsion residue divisor on the smooth cubic y^3 = x^3 + 1 */
    tg_check("y^3 - x^3 - 1", "x/y^2");
    /* infinite order: the orders modulo two good primes disagree (FriCAS agrees
     * the integral is not elementary) */
    tg_nonelem("Expand[(y - x)^2 - (x^4 + 10 x^2 - 96 x - 70)]", "x/(y - x)");
    TR_TRUE("MatchQ[catchTrager[integrateGeneralCurve[x/(y - x), Expand[(y - x)^2 - (x^4 + 10 x^2 - 96 x - 70)], y, x, \"Trager\"]],"
            " tragerFail[\"NonElementary\", _String?(StringContainsQ[#, \"disagree\"] &), ___]]");
    /* the order mod p one prime of h at a time agrees with the former
     * strip-one-factor-at-a-time search, on every class the pipeline asks for;
     * and the class through the degree-0 lattice (generalClassModPLattice, the
     * route for large coefficients) has the same order as the class reduced
     * from the ideal product itself, on those classes and on multiples */
    /* (global helper names: a rule stored from inside Module would carry its
     * renamed locals) */
    TR_TRUE("tOrdRef[md_, c_] := Module[{Fp = md[\"F\"], Bp = md[\"Bp\"], cl, o = md[\"h\"]},"
            "   cl = jacWithGenerators[Fp, Bp, generalClassModP[md, c]];"
            "   If[jacZeroQ[cl], Return[1, Module]];"
            "   If[!jacZeroQ[jacMultiple[Fp, Bp, cl, o]], Return[\"lagrange\", Module]];"
            "   Do[While[Mod[o, pr] === 0 && o > 1 && jacZeroQ[jacMultiple[Fp, Bp, cl, o/pr]], o = o/pr],"
            "     {pr, First /@ FactorInteger[md[\"h\"]]}];"
            "   o];"
            " tOrdWith[md_, c_, k_] := Block[{}, tragerOption[\"DirectClassMaxCoefficient\"] = k;"
            "   With[{o = generalOrderModP[md, c]}, tragerOption[\"DirectClassMaxCoefficient\"] = 8; o]];"
            " tOrdOrig = DownValues[generalOrderModP]; tOrdCalls = {}; tOrdIn = False;"
            " DownValues[generalOrderModP] = Prepend[tOrdOrig, HoldPattern[generalOrderModP[md_, c_]] /; !tOrdIn :>"
            "   Block[{tOrdIn = True}, With[{a = generalOrderModP[md, c]}, AppendTo[tOrdCalls, {md, c, a === tOrdRef[md, c]}]; a]]];"
            " catchTrager[integrateGeneralCurve[x/(y - x), Expand[(y - x)^2 - (x^4 + 10 x^2 - 96 x - 70)], y, x, \"Trager\"]];"
            " DownValues[generalOrderModP] = tOrdOrig;"
            " Length[tOrdCalls] >= 2 && And @@ tOrdCalls[[All, 3]] &&"
            " And @@ Flatten[Table[tOrdWith[e[[1]], j e[[2]], -1] === tOrdWith[e[[1]], j e[[2]], Infinity],"
            "   {e, tOrdCalls}, {j, {1, 3, 7}}]]");
}

/* ---- the general record over a number field (P2b) ---------------------------- */
static void test_number_field(void) {
    /* y^2 = Sqrt[2] x^3 + 1 shifted to x = 1 + 1/z: genus 1 over Q(Sqrt[2]) */
    TR_TRUE("Module[{tF = fieldNF[tt, tt^2 - 2, Sqrt[2]], tg, tb},"
            " tg = Expand[z^4 (Expand[y^2 - tt x^3 - 1] /. {x -> 1 + 1/z, y -> tyy/z^2})] /. tyy -> y;"
            " tb = generalCurve[tg, y, z, 2, tF];"
            " tb[\"genus\"] === 1 && tb[\"dimL1\"] === 1 && tb[\"delta\"] === {0, 2}]");
    /* the node at x = Sqrt[2] (slopes outside K): genus 0, w_1 = y/(x - Sqrt[2]) up to a unit */
    TR_TRUE("Module[{tF = fieldNF[tt, tt^2 - 2, Sqrt[2]], tg, tb},"
            " tg = Expand[z^4 (Expand[y^2 - (x - tt)^2 (x + 5)] /. {x -> 1 + 1/z, y -> tyy/z^2})] /. tyy -> y;"
            " tb = generalCurve[tg, y, z, 2, tF];"
            " tb[\"genus\"] === 0 && tb[\"dimL1\"] === 1]");
}

/* ---- the record on monic models: W^(-1) by division at infinity ---------------- */
/* The pipeline's curves are monic in y (generalBaseStage: y -> Yv/z^k), so y is
 * integral and W^(-1) is polynomial: the record takes it by division at
 * infinity on the reduced basis (reducedCoordinates), the structure constants
 * and the derivation from polynomial vectors (generalCurveIntegralY).  The
 * adjugate route (generalCurveAdjugate, the route of the non-monic curves
 * above, and the reference) must give the same record, and the native kernels
 * (FLINT`PolynomialReducedCoordinates, FLINT`PolynomialStructureConstants)
 * the same values as the package code. */
static void test_record_routes(void) {
    char* s = tr_eval(
        "tMon[f_] := Module[{n = Exponent[f, y], lc, Fm, k, a},"
        "  lc = Coefficient[f, y, n];"
        "  Fm = Expand[Together[lc^(n - 1) (f /. y -> tyh/lc)]];"
        "  k = Max[0, Max[Table[Ceiling[Exponent[Coefficient[Fm, tyh, j], x]/(n - j)], {j, 0, n - 1}]]];"
        "  a = generalShiftPoint[f, y, x, 1];"
        "  {Expand[Together[z^(n k) (Fm /. {x -> a + 1/z, tyh -> y/z^k})]], k}];"
        "tMons = tMon /@ tCurves;"
        /* the record's pieces again: L and the rows R = L W */
        "tPieces[F_, tB_, mk_] := Module[{L = Last[generalCurveData[mk[[1]], y, z, F][[2]]]},"
        "  {L, Map[kc[F, rc[F, # L]] &, tB[\"W\"], {2}]}];"
        "tSameQ[F_, a_, b_] := AllTrue[Flatten[{a - b}], rcZeroQ[F, #] &];"
        "tTensorMat[tB_, T_] := Table[Sum[c[[2]] UnitVector[tB[\"m\"], c[[1]] + 1], {c, T[[i, j]]}], {i, tB[\"m\"]}, {j, tB[\"m\"]}];"
        /* the record against the adjugate route on the same rows */
        "tRouteQ[F_, mk_] := Module[{tB = generalCurve[mk[[1]], y, z, mk[[2]], F], L, R, alt},"
        "  {L, R} = tPieces[F, tB, mk];"
        "  alt = generalCurveAdjugate[F, tB[\"g\"], y, z, tB[\"m\"], tB[\"h\"], L, R, tB[\"W\"], tB[\"delta\"]];"
        "  AllTrue[Flatten[tB[\"Winv\"]], PolynomialQ[#, z] &] &&"
        "  tSameQ[F, tB[\"Winv\"], alt[[1]]] &&"
        "  tSameQ[F, tTensorMat[tB, tB[\"tensor\"]], tTensorMat[tB, alt[[2]]]] &&"
        "  kc[F, tB[\"E\"] - alt[[3]]] === 0 && tSameQ[F, tB[\"Md\"], alt[[4]]]];"
        "True");
    free(s);
    for (int k = 1; k <= 10; k++) {
        char buf[1024];
        snprintf(buf, sizeof buf, "tRouteQ[tQ, tMons[[%d]]]", k);
        TR_TRUE(buf);
        snprintf(buf, sizeof buf, "With[{mk = tMons[[%d]]}, tRouteQ[fieldGF[37], {gfMod[mk[[1]], 37], mk[[2]]}]]", k);
        TR_TRUE(buf);
        /* the record's defining properties on the monic model */
        snprintf(buf, sizeof buf, "With[{tB = generalCurve[tMons[[%d, 1]], y, z, tMons[[%d, 2]]], tC = tCurves[[%d]]},"
                 " tB[\"genus\"] === AlgebraicCurveGenus[tC, {x, y}] && tB[\"dimL1\"] === 1 &&"
                 " Together[tB[\"W\"] . tB[\"Winv\"]] === IdentityMatrix[tB[\"m\"]] &&"
                 " Module[{ta = tElt[tB, 2]}, Together[tRed[tB, afToY[tB, afD[tQ, tB, ta], y] - tDz[tB, afToY[tB, ta, y]]]] === 0]]",
                 k, k, k);
        TR_TRUE(buf);
    }
    TR_TRUE("AllTrue[tMons[[{1, 4, 6, 10}]], tRouteQ[fieldNF[tt, tt^2 + 1, I], #] &]");
    /* native kernels against the package code, on the same inputs */
    TR_TRUE("AllTrue[{tQ, fieldGF[37], fieldNF[tt, tt^2 + 1, I]}, Function[F, AllTrue[tMons[[{4, 6, 9, 10}]], Function[mk,"
            " Module[{g = If[F[\"Type\"] === \"GF\", gfMod[mk[[1]], 37], mk[[1]]], tB, L, R, n, d, vs, nat, ref, gl, tn, tr},"
            "  tB = generalCurve[g, y, z, mk[[2]], F]; {L, R} = tPieces[F, tB, {g, mk[[2]]}]; n = tB[\"m\"];"
            "  d = Table[mk[[2]] j, {j, 0, n - 1}];"
            "  SeedRandom[n]; vs = Table[kc[F, Sum[(RandomInteger[{-3, 3}] + z^RandomInteger[{0, 2}]) R[[i]], {i, n}]], {3}];"
            "  nat = reducedCoordinates[F, R, d, z, vs];"
            "  tragerOption[\"NativeKernels\"] = False;"
            "  ref = reducedCoordinates[F, R, d, z, vs];"
            "  tr = generalCurveIntegralY[F, g, y, z, n, tB[\"h\"], L, R, tB[\"W\"], tB[\"Winv\"], tB[\"delta\"]];"
            "  tragerOption[\"NativeKernels\"] = True;"
            "  gl = kc[F, #] & /@ CoefficientList[g, y];"
            "  tn = FLINT`PolynomialStructureConstants[R, tB[\"Winv\"], gl, L, z, Sequence @@ nativeOpts[F]];"
            "  ListQ[nat] && nat === ref && Map[kc[F, #] &, nat . R, {2}] === vs &&"
            "  tSameQ[F, tTensorMat[tB, tr[[2]]], tTensorMat[tB, tB[\"tensor\"]]] &&"
            "  Table[Select[Table[{k - 1, rc[F, tn[[i, j, k]]]}, {k, n}], #[[2]] =!= 0 &], {i, n}, {j, n}] === tB[\"tensor\"]]]]]]");
    /* the residue norm as chi(Z D') against the bivariate determinant, and the
     * division by one fraction-free solve against the adjugate route */
    TR_TRUE("AllTrue[{tQ, fieldGF[37], fieldNF[tt, tt^2 + 1, I]}, Function[F, AllTrue[tMons[[{4, 6, 9, 10}]], Function[mk,"
            " Module[{g = If[F[\"Type\"] === \"GF\", gfMod[mk[[1]], 37], mk[[1]]], tB, n, G, Dn, el, ref, a, b, q1, q2},"
            "  tB = generalCurve[g, y, z, mk[[2]], F]; n = tB[\"m\"];"
            "  SeedRandom[n + 1]; G = Table[RandomInteger[{-3, 3}] + z^RandomInteger[{0, 3}], {n}]; Dn = z^3 + 2 z + 5;"
            "  el = MapIndexed[#1 + If[First[#2] === 1, ZZ D[Dn, z], 0] &, -G];"
            "  ref = Expand[Det[Table[afTensorProduct[tB, afUnit[tB, i], el], {i, 0, n - 1}]]];"
            "  a = tElt[tB, 1]; b = tElt[tB, 2];"
            "  q1 = afDivide[F, tB, a, b];"
            "  tragerOption[\"NativeKernels\"] = False; q2 = afDivide[F, tB, a, b]; tragerOption[\"NativeKernels\"] = True;"
            "  kc[F, generalResidueNorm[F, tB, G, Dn, ZZ] - ref] === 0 && AllTrue[q1 - q2, rcZeroQ[F, #] &]]]]]]");
    /* a vector outside the row module, and an unreduced basis: no coordinates */
    TR_TRUE("Module[{R = {{z, 0}, {0, z}}, a, b}, a = reducedCoordinates[tQ, R, {0, 0}, z, {{1, 0}}];"
            " tragerOption[\"NativeKernels\"] = False; b = reducedCoordinates[tQ, R, {0, 0}, z, {{1, 0}}];"
            " tragerOption[\"NativeKernels\"] = True; a === None && b === None]");
    TR_TRUE("reducedCoordinates[tQ, {{1, z}, {1, z}}, {0, 0}, z, {{1, z}}] === None");
}

/* ---- the native Products kernel on general records (P4) ------------------------ */
static void test_native(void) {
    /* y^3 + x y + x^3 + 1 shifted: structure constants with several terms per
     * entry; ideal products, powers, inverses and element inverses through the
     * C kernel agree with the package's own arithmetic */
    TR_TRUE("Module[{tg, tb, tI, tJ, cmp},"
            " tg = Expand[z^3 (Expand[y^3 + x y + x^3 + 1] /. {x -> 2 + 1/z, y -> tyy/z})] /. tyy -> y;"
            " tb = generalCurve[tg, y, z, 1];"
            " tI = idealFromGenerators[fieldQ[], tb, {{z + 3, 0, 0}, {z^2 + 1, z, 1}}];"
            " tJ = idealFromGenerators[fieldQ[], tb, {{z - 1, 0, 0}, {2, 1 + z, z}}];"
            " cmp[nat_] := Block[{}, tragerOption[\"NativeKernels\"] = nat;"
            "   {idealTimes[fieldQ[], tb, tI, tJ], idealPower[fieldQ[], tb, tI, 3],"
            "    elementInverse[fieldQ[], tb, {z^2 + 1, z, 1}], idealInverse[fieldQ[], tb, tJ]}];"
            " Max[Length /@ Flatten[tb[\"tensor\"], 1]] >= 2 &&"
            " With[{a = cmp[True], b = cmp[False]}, tragerOption[\"NativeKernels\"] = True; a === b]]");
    /* the ideal inverse with its Hermite forms modulo det M (and nrm den)
     * equals the plain one (tragerOption["ModularIdeals"] -> False), over Q
     * and over Q(2^(1/3)), on integral and fractional ideals, and inverts */
    TR_TRUE("Module[{tg, tb, tK, tbK, tI, tJ, tIK, tJK, inv},"
            " tg = Expand[z^3 (Expand[y^3 + x y + x^3 + 1] /. {x -> 2 + 1/z, y -> tyy/z})] /. tyy -> y;"
            " tb = generalCurve[tg, y, z, 1];"
            " tK = fieldNF[t, t^3 - 2, 2^(1/3)];"
            " tbK = generalCurve[tg, y, z, 1, tK];"
            " tI = idealFromGenerators[fieldQ[], tb, {{(z + 3) (z^2 + 1), 0, 0}, {z^2 + 1, z, 1}}];"
            " tJ = idealTimes[fieldQ[], tb, tI, idealInverse[fieldQ[], tb,"
            "   idealFromGenerators[fieldQ[], tb, {{(z - 1)^2, 0, 0}, {2, 1 + z, z}}]]];"
            " tIK = idealFromGenerators[tK, tbK, {{(z + t)^2 (z - 1), 0, 0}, {z - t, t z, 1}}];"
            " tJK = idealPower[tK, tbK, tIK, 2];"
            " inv[F_, B_, I_, mod_] := Block[{}, tragerOption[\"ModularIdeals\"] = mod;"
            "   With[{r = idealInverse[F, B, I]}, tragerOption[\"ModularIdeals\"] = True; r]];"
            " And @@ Table[With[{a = inv[c[[1]], c[[2]], c[[3]], True], b = inv[c[[1]], c[[2]], c[[3]], False]},"
            "     a === b && idealEqualQ[c[[1]], c[[2]], idealTimes[c[[1]], c[[2]], c[[3]], a], idealUnit[c[[2]]]]],"
            "   {c, {{fieldQ[], tb, tI}, {fieldQ[], tb, tJ}, {tK, tbK, tIK}, {tK, tbK, tJK}}}]]");
    /* a residue ideal <D, h> modulo D (idealFromGenerators[.., D]) is the plain
     * one, and the support gcd(D, Res_Z(nrm, f)) from the norm reduced mod D
     * (residueResultantModD) is the one from the full resultant */
    TR_TRUE("Module[{tg, tK, tbK, D, h, nrm, f},"
            " tg = Expand[z^3 (Expand[y^3 + x y + x^3 + 1] /. {x -> 2 + 1/z, y -> tyy/z})] /. tyy -> y;"
            " tK = fieldNF[t, t^3 - 2, 2^(1/3)];"
            " tbK = generalCurve[tg, y, z, 1, tK];"
            " D = kc[tK, (z - t) (z^2 + z + 1) (z + 3)];"
            " h = {kc[tK, z^2 - t], z + 1, t z};"
            " nrm = kc[tK, Expand[(Z^3 - (z + t) Z + z^2 - 1) (Z - 2 z)]];"
            " f = kc[tK, Z^2 - t Z + 1];"
            " idealFromGenerators[tK, tbK, {D afOne[tbK], h}, D] === idealFromGenerators[tK, tbK, {D afOne[tbK], h}] &&"
            /* J^e + D O in one form modulo D equals the product-then-sum route */
            " With[{J = idealFromGenerators[tK, tbK, {D afOne[tbK], h}, D]},"
            "   And @@ Table[idealPowerPlusD[tK, tbK, J, e, D] ==="
            "     Block[{}, tragerOption[\"ModularIdeals\"] = False;"
            "       With[{r = idealPowerPlusD[tK, tbK, J, e, D]}, tragerOption[\"ModularIdeals\"] = True; r]], {e, 2, 4}]] &&"
            " kGCD[tK, D, residueResultantModD[tK, tbK, nrm, D, f, Z], z] ==="
            "   kGCD[tK, D, kc[tK, Resultant[nrm, f, Z]], z] &&"
            " kGCD[tK, D, residueResultantModD[tK, tbK, nrm, D, Z - 2 z, Z], z] ==="
            "   kGCD[tK, D, kc[tK, Resultant[nrm, Z - 2 z, Z]], z]]");
}

/* ---- P8b: constants, the constant field K0, Kauers ------------------------ */
static void test_constants(void) {
    /* the base stages over Q(constants) as a number field, the log part with
     * the constants as radicals; every answer checked on the curve */
    TR_TRUE("Block[{tragerAlgConstants = {Sqrt[2]}},"
            " Module[{r = generalAntiderivative[integrateGeneralCurve[x^2/y, y^2 - Sqrt[2] (x^3 + 1), y, x, \"Trager\"]]},"
            "  Together[r - Sqrt[2] y/3] === 0 && curveAntiderivativeQ[x^2/y, r, y^2 - Sqrt[2] (x^3 + 1), y, x]]]");
    TR_TRUE("Block[{tragerAlgConstants = {Sqrt[2]}},"
            " Module[{r = generalAntiderivative[integrateGeneralCurve[1/(x y), y^2 - Sqrt[2] x - 1, y, x, \"Trager\"]]},"
            "  !FreeQ[r, Log] && curveAntiderivativeQ[1/(x y), r, y^2 - Sqrt[2] x - 1, y, x]]]");
    TR_TRUE("Block[{tragerAlgConstants = {Sqrt[3]}},"
            " Module[{r = generalAntiderivative[integrateGeneralCurve[1/y, y^3 - y - Sqrt[3] x, y, x, \"Trager\"]]},"
            "  curveAntiderivativeQ[1/y, r, y^3 - y - Sqrt[3] x, y, x]]]");
    /* an elliptic curve over Q(Sqrt[2]): the holomorphic dx/y */
    TR_TRUE("Block[{tragerAlgConstants = {Sqrt[2]}},"
            " MatchQ[catchTrager[integrateGeneralCurve[1/y, y^2 - Sqrt[2] (x^3 + 1), y, x, \"Trager\"]], tragerFail[\"NonElementary\", __]]]");
    /* the record over Q(Sqrt[2]) read back: the same record as built with the
     * constant written out, W Winv = 1 */
    TR_TRUE("Block[{tragerAlgConstants = {Sqrt[2]}},"
            " Module[{K0 = constNF[], tb},"
            "  tb = generalNFRecordBack[K0, Block[{tragerBaseOverride = K0}, generalCurve[kc[K0, z^3 y^2 - Sqrt[2] (1 + z^3)], y, z, 0, K0]]];"
            "  tb[\"genus\"] === 1 && Together[tb[\"W\"] . tb[\"Winv\"]] === IdentityMatrix[2] && KeyExistsQ[tb, \"NF\"]]]");
    /* constants the curve does not need are split off by linearity */
    TR_TRUE("Block[{tragerAlgConstants = {3^(1/3), Sqrt[3]}},"
            " Module[{ps = constantSplit[3^(1/3) x/(9 + Sqrt[3] Sqrt[27 - x^3])^(1/3) + (9 + Sqrt[3] Sqrt[27 - x^3])^(1/3),"
            "    -(9 + Sqrt[3] yy)^2 + 27 - x^3, x]},"
            "  Sort[ps[[All, 1]]] === {1, 3^(1/3)} && ps[[All, 3]] === {{Sqrt[3]}, {Sqrt[3]}} && FreeQ[ps[[All, 2]], 3^(1/3)]]]");
    /* nothing to split: the integrand's constants are the curve's */
    TR_TRUE("Block[{tragerAlgConstants = {Sqrt[3]}}, constantSplit[Sqrt[3] x, y^2 - Sqrt[3] x, x] === {{1, Sqrt[3] x, {Sqrt[3]}}}]");
    /* [T] Ch 3: y^4 - 2 (x^3 + 1)^2 is irreducible over Q, split over Q(Sqrt[2]) */
    TR_TRUE("Module[{cf = generalConstantField[y^4 - 2 (x^3 + 1)^2, y, x]},"
            " AssociationQ[cf] && MemberQ[{Sqrt[2], -Sqrt[2]}, cf[\"c\"]] && Exponent[cf[\"F1\"], y] === 2]");
    TR_TRUE("generalConstantField[y^3 - y - x, y, x] === None");
    TR_EQ("Trager`TragerIntegrateCurve[x^2/y, {y^4 - 2 (x^3 + 1)^2, y}, x]", "y^3/(3 + 3 x^3)");
    TR_TRUE("MatchQ[Trager`TragerIntegrateCurve[1/y, {y^4 - 2 (x^3 + 1)^2, y}, x], {\"not elementary\", __}]");
    /* a RootSum answer over Q, the constant written as the function gamma */
    TR_TRUE("Module[{r = Trager`TragerIntegrateCurve[1/(x y), {y^4 - 2 (x + 1)^2, y}, x]},"
            " !ListQ[r] && FreeQ[r, Sqrt[2]] && curveAntiderivativeQ[1/(x y), r, y^4 - 2 (x + 1)^2, y, x]]");
    /* Kauers' heuristic on a general curve: compact logands, verified */
    TR_EQ("Trager`TragerIntegrateCurve[1/y, {y^3 - y - x, y}, x, \"Kauers\"]", "3/2 y^2 - Log[y]");
    TR_TRUE("Module[{r = Trager`TragerIntegrateCurve[x/((x^2 - 2) y), {y^3 - y - x, y}, x, \"Kauers\"]},"
            " !ListQ[r] && !FreeQ[r, RootSum] && curveAntiderivativeQ[x/((x^2 - 2) y), r, y^3 - y - x, y, x]]");
    /* a heuristic decline is never a certificate: alone (the former route)
     * it declines; by default Trager's construction takes the component
     * (tragerOption["GeneralKauersFallback"], R6-C03) and answers, verified */
    TR_TRUE("tragerOption[\"GeneralKauersFallback\"] = False;"
            " With[{r = MatchQ[Trager`TragerIntegrateCurve[(y^3 + y^2 - x^2)/(3 x^2 - 2 x + 1), {y^4 - x y^2 - x^3, y}, x, \"Kauers\"],"
            " {\"failed\", __}]}, tragerOption[\"GeneralKauersFallback\"] = True; r]");
    TR_TRUE("Module[{r = Trager`TragerIntegrateCurve[(y^3 + y^2 - x^2)/(3 x^2 - 2 x + 1), {y^4 - x y^2 - x^3, y}, x, \"Kauers\"]},"
            " !ListQ[r] && curveAntiderivativeQ[(y^3 + y^2 - x^2)/(3 x^2 - 2 x + 1), r, y^4 - x y^2 - x^3, y, x]]");
}

/* ---- the remaining stress timeouts (unreleased) ---------------------------- */
/* Each new route against the one it short-cuts (tragerOption switches):
 *   - the curve of the integrand's own minimal polynomial (resultants), where
 *     the integrand generates a proper subfield of its atoms' tower;
 *   - the class number at a prime only on demand: the small multiples, the
 *     second prime of the two-prime rule and the screening prime without it;
 *   - the residue field generator scaled (t^6 + 2^30 3^5 7^30 -> t^6 + 243);
 *   - basis divisors that are Galois images of earlier ones;
 *   - the orbits first in positive genus. */
static void test_remaining_routes(void) {
    /* the integrand's field: (Sqrt[x]/Sqrt[x + 1])^(1/2) has degree 4 over
     * Q(x), its three atoms span degree 8 */
    TR_TRUE("Block[{tragerAlgConstants = {}}, Module[{c1 = curveFromRadicals[(Sqrt[x]/Sqrt[x + 1])^(1/2), x, yy], c2},"
            " tragerOption[\"IntegrandField\"] = False;"
            " c2 = curveFromRadicals[(Sqrt[x]/Sqrt[x + 1])^(1/2), x, yy];"
            " tragerOption[\"IntegrandField\"] = True;"
            " Exponent[c1[\"F\"], yy] === 4 && c1[\"f\"] === yy && Exponent[c2[\"F\"], yy] === 8 &&"
            " Abs[N[c1[\"F\"] /. {x -> 3/7, yy -> c1[\"theta\"] /. x -> 3/7}, 60]] < 10^-40]]");
    /* both curves give the same antiderivative (up to a constant) */
    {
        const char* fs[] = {"(Sqrt[x]/Sqrt[x + 1])^(1/2)", "1/(x (Sqrt[x]/Sqrt[x + 1])^(1/2))"};
        for (size_t k = 0; k < sizeof fs / sizeof fs[0]; k++) {
            char buf[1024];
            snprintf(buf, sizeof buf,
                     "Block[{tragerAlgConstants = {}, Trager`$GeneralCurves = True}, Module[{a1, a2},"
                     " a1 = tragerIntegrateGeneralSurface[%s, x, \"Trager\"];"
                     " tragerOption[\"IntegrandField\"] = False;"
                     " a2 = tragerIntegrateGeneralSurface[%s, x, \"Trager\"];"
                     " tragerOption[\"IntegrandField\"] = True;"
                     " FreeQ[{a1, a2}, tragerFail] && PossibleZeroQ[D[a1 - a2, x]] && PossibleZeroQ[D[a1, x] - (%s)]]]",
                     fs[k], fs[k], fs[k]);
            TR_TRUE(buf);
        }
    }
    /* a tower the Groebner basis did not finish (the DDI inverse_function_2
     * (iii) problem): a degree-9 curve in y = the integrand, x-degree 1 */
    TR_TRUE("Block[{tragerAlgConstants = {}}, Module[{c = curveFromRadicals["
            "((Sqrt[x^3 + 81 x^2] + 9 x)^(2/3) - x)^(1/3)/(Sqrt[x^3 + 81 x^2] + 9 x)^(1/9), x, yy]},"
            " Expand[c[\"F\"] - (yy^9 + 3 x yy^3 - 18 x)] === 0 && c[\"f\"] === yy]]");
    /* the class number on demand: forced for every prime (order 0), the
     * same verdicts as computing it with each prime -- the order-8 log and
     * the infinite-order certificate through generalOrderModPGiven */
    TR_TRUE("Module[{run}, run[lazy_] := Block[{}, tragerOption[\"LazyClassNumber\"] = lazy;"
            "   tragerOption[\"EagerClassNumberMaxOrder\"] = 0;"
            "   With[{r = {catchTrager[integrateGeneralCurve[x/(y - x), Expand[(y - x)^2 - (x^4 + 10 x^2 - 96 x - 71)], y, x, \"Trager\"]],"
            "              catchTrager[integrateGeneralCurve[x/(y - x), Expand[(y - x)^2 - (x^4 + 10 x^2 - 96 x - 70)], y, x, \"Trager\"]]}},"
            "     tragerOption[\"LazyClassNumber\"] = True; tragerOption[\"EagerClassNumberMaxOrder\"] = 10^6; r]];"
            " With[{a = run[True], b = run[False]},"
            "  AssociationQ[a[[1]]] && a[[1]][\"Logs\"][[All, 1]] === {1/8} && b[[1]][\"Logs\"][[All, 1]] === {1/8} &&"
            "  MatchQ[a[[2]], tragerFail[\"NonElementary\", _String?(StringContainsQ[#, \"disagree\"] &), ___]] &&"
            "  MatchQ[b[[2]], tragerFail[\"NonElementary\", _String?(StringContainsQ[#, \"disagree\"] &), ___]]]]");
    /* the scaled residue field: the same roots, a smaller generator */
    TR_TRUE("Module[{mu = t^6 + 2^30 3^5 7^30, rf, sf, d = 2^5 7^5},"
            " rf = <|\"F\" -> fieldNF[t, mu, Root[#^6 + 2^30 3^5 7^30 &, 1]],"
            "        \"roots\" -> {t^3/(2^15 7^15), -t^3/(2^15 7^15)}|>;"
            " sf = scaledResidueField[rf];"
            " sf[\"F\"][\"mu\"] === t^6 + 243 &&"
            " AllTrue[sf[\"roots\"], kc[sf[\"F\"], #^2 + 243] === 0 &] &&"
            " Abs[N[sf[\"F\"][\"theta\"] - rf[\"F\"][\"theta\"]/d, 40]] < 10^-30 &&"
            " Max[Abs[N[(sf[\"roots\"] /. t -> sf[\"F\"][\"theta\"]) - (rf[\"roots\"] /. t -> rf[\"F\"][\"theta\"]), 40]]] < 10^-30]");
    /* the automorphisms of the splitting field of Z^3 - 2 permute its roots */
    TR_TRUE("Module[{rf = residueField[Z^3 - 2, Z, tz], au},"
            " au = generalBasisAutomorphisms[rf[\"F\"], rf[\"roots\"]];"
            " Length[au] === 5 && Sort[au[[All, 2]]] === Rest[Sort[Permutations[{1, 2, 3}]]] &&"
            " AllTrue[au, Function[a, And @@ Table[kc[rf[\"F\"], rf[\"roots\"][[i]] /. tz -> a[[1]]] === rf[\"roots\"][[a[[2, i]]]],"
            "   {i, 3}]]]]");
    /* the image of a generator: sigma(u) for the divisor whose coefficient
     * vector is the permuted one; none for an unrelated vector */
    TR_TRUE("Module[{rf = residueField[Z^3 - 2, Z, tz], au, a, img},"
            " au = generalBasisAutomorphisms[rf[\"F\"], rf[\"roots\"]]; a = First[au];"
            " img = generalBasisImage[rf[\"F\"], {a}, {{{1, 0, -1}, 3, {tz + x, 0}}}, {1, 0, -1}[[Ordering[a[[2]]]]]];"
            " img === {3, {rc[rf[\"F\"], a[[1]] + x], 0}} &&"
            " generalBasisImage[rf[\"F\"], {a}, {{{1, 0, -1}, 3, {tz, 0}}}, {5, 0, -5}] === None]");
    /* the orbits first, or the Q-basis first: both complete, the same integral */
    {
        const char* cs[][2] = {{"y^3 + x y + x^3 + 1", "x/y^2"}, {"y^3 - y - x", "(3 x - 1)/((2 x^2 + 2 x + 2) y)"}};
        for (size_t k = 0; k < sizeof cs / sizeof cs[0]; k++) {
            char buf[1024];
            snprintf(buf, sizeof buf,
                     "Module[{a1, a2}, a1 = generalAntiderivative[integrateGeneralCurve[%s, %s, y, x, \"Trager\"]];"
                     " tragerOption[\"GeneralOrbitsFirst\"] = False;"
                     " a2 = generalAntiderivative[integrateGeneralCurve[%s, %s, y, x, \"Trager\"]];"
                     " tragerOption[\"GeneralOrbitsFirst\"] = True;"
                     " curveAntiderivativeQ[%s, a1, %s, y, x] && curveAntiderivativeQ[%s, a2, %s, y, x]]",
                     cs[k][1], cs[k][0], cs[k][1], cs[k][0], cs[k][1], cs[k][0], cs[k][1], cs[k][0]);
            TR_TRUE(buf);
        }
    }
}

/* ---- principality from images (unreleased: nested_17-iv) ------------------ */
/* Every route keeps its former twin as the reference:
 *   - normalizeAtInfinity's weak Popov form from images (ModularWeakPopov):
 *     the same rows and orders as the direct reduction;
 *   - principalGenerator's test modulo a prime and its regular row from images
 *     (ModularPrincipalTest): the same verdicts and generators as the full
 *     form, on non-principal ideals and on the principal 8 delta of the
 *     order-8 example (its Logs identical);
 *   - the small multiples without ideal powers (ModularSmallMultiples), on
 *     the order-8 example with the frame mod p switched off (no good primes:
 *     the branch of nested_17-iv): the same N = 8 and Logs as the exact
 *     powers; and a wrong shortcut generator is caught by the residual and
 *     the construction reruns without shortcuts;
 *   - products with a factor written by two generators (TwoGeneratorProducts):
 *     the same canonical ideals. */
static void test_modular_principal(void) {
    TR_TRUE("Module[{tg, tb, tK, tbK, tI, tJ, tIK, tJK, tP, tPK, ids, nrm, pg},"
            " tg = Expand[z^3 (Expand[y^3 + x y + x^3 + 1] /. {x -> 2 + 1/z, y -> tyy/z})] /. tyy -> y;"
            " tb = generalCurve[tg, y, z, 1];"
            " tK = fieldNF[t, t^3 - 2, 2^(1/3)];"
            " tbK = generalCurve[tg, y, z, 1, tK];"
            " tI = idealFromGenerators[fieldQ[], tb, {{(z + 3) (z^2 + 1), 0, 0}, {z^2 + 1, z, 1}}];"
            " tJ = idealTimes[fieldQ[], tb, tI, idealInverse[fieldQ[], tb,"
            "   idealFromGenerators[fieldQ[], tb, {{(z - 1)^2, 0, 0}, {2, 1 + z, z}}]]];"
            " tIK = idealFromGenerators[tK, tbK, {{(z + t)^2 (z - 1), 0, 0}, {z - t, t z, 1}}];"
            " tJK = idealPower[tK, tbK, tIK, 3];"
            /* a proper ideal (diagonal {1, 1, z}) and its powers */
            " tP = idealFromGenerators[fieldQ[], tb, {{z^2 (z + 1), 0, 0}, {z, 1, 1}}];"
            " tPK = idealFromGenerators[tK, tbK, {{z^2 (z + t), 0, 0}, {z, 1, 1}}];"
            " ids = {{fieldQ[], tb, tI}, {fieldQ[], tb, tJ}, {tK, tbK, tIK}, {tK, tbK, tJK},"
            "        {fieldQ[], tb, idealPower[fieldQ[], tb, tP, 4]}, {tK, tbK, idealPower[tK, tbK, tPK, 3]},"
            "        {tK, tbK, idealPower[tK, tbK, tPK, -2]},"
            "        {fieldQ[], tb, <|\"M\" -> tI[\"M\"], \"den\" -> z^20|>}, {tK, tbK, <|\"M\" -> tJK[\"M\"], \"den\" -> z^30|>}};"
            " nrm[F_, B_, I_, mod_] := Block[{}, tragerOption[\"ModularWeakPopov\"] = mod;"
            "   With[{r = normalizeAtInfinity[F, B, I[\"M\"], I[\"den\"], z]}, tragerOption[\"ModularWeakPopov\"] = True; r]];"
            " pg[F_, B_, I_, mod_] := Block[{}, tragerOption[\"ModularPrincipalTest\"] = mod;"
            "   With[{r = principalGenerator[F, B, I]}, tragerOption[\"ModularPrincipalTest\"] = True; r]];"
            " And @@ Table[nrm[c[[1]], c[[2]], c[[3]], True] === nrm[c[[1]], c[[2]], c[[3]], False] &&"
            "              pg[c[[1]], c[[2]], c[[3]], True] === pg[c[[1]], c[[2]], c[[3]], False], {c, ids}] &&"
            /* the large denominators make the last two \"principal\" in the
               kernel's sense (a regular row exists): both routes return it */
            " pg[fieldQ[], tb, ids[[8, 3]], True] =!= None && pg[tK, tbK, ids[[9, 3]], True] =!= None &&"
            /* products with a factor written by two generators: the same ideals,
               integral and fractional factors, over Q and Q(2^(1/3)) */
            " And @@ Table[idealTimesTwoGenerator[c[[1]], c[[2]], c[[3]], c[[4]]] === idealTimes[c[[1]], c[[2]], c[[3]], c[[4]]],"
            "   {c, {{fieldQ[], tb, idealPower[fieldQ[], tb, tP, 3], tP}, {fieldQ[], tb, tJ, idealInverse[fieldQ[], tb, tP]},"
            "        {tK, tbK, idealPower[tK, tbK, tPK, 2], tPK}, {tK, tbK, tPK, idealPower[tK, tbK, tPK, -2]},"
            "        {tK, tbK, tJK, idealUnit[tbK]}}}] &&"
            " idealTwoGenerators[tK, tbK, tPK] =!= None && idealTwoGenerators[tK, tbK, idealPower[tK, tbK, tPK, 3]] =!= None &&"
            " idealTwoGenerators[fieldQ[], tb, tP] =!= None]");
    /* the order-8 torsion divisor: the principal 8 delta through the regular
     * row from images, against the full form */
    TR_TRUE("Module[{g = Expand[(y - x)^2 - (x^4 + 10 x^2 - 96 x - 71)], run},"
            " run[mod_] := Block[{}, tragerOption[\"ModularPrincipalTest\"] = mod;"
            "   With[{r = catchTrager[integrateGeneralCurve[x/(y - x), g, y, x, \"Trager\"]]},"
            "     tragerOption[\"ModularPrincipalTest\"] = True; r]];"
            " With[{a = run[True], b = run[False]}, AssociationQ[a] && a[\"Logs\"][[All, 1]] === {1/8} && a === b]]");
    /* the small multiples without ideal powers: no frame mod p (the good
     * primes switched off), so the multiples N delta are searched; global
     * helper names for the stored rules (see test_torsion) */
    TR_TRUE("tNoFrame = False; tGPOrig = DownValues[generalGoodPrimes];"
            " DownValues[generalGoodPrimes] = Prepend[tGPOrig,"
            "   HoldPattern[generalGoodPrimes[___]] /; TrueQ[tNoFrame] :> throwDecline[\"test: no frame mod p\"]];"
            " tSMCalls = 0; tSMOrig = DownValues[generalSmallMultipleModular];"
            " DownValues[generalSmallMultipleModular] = Prepend[tSMOrig,"
            "   HoldPattern[generalSmallMultipleModular[a___]] /; !TrueQ[tSMIn] :>"
            "     Block[{tSMIn = True}, tSMCalls++; With[{r = generalSmallMultipleModular[a]}, tSMLast = r;"
            "       If[TrueQ[tSMBogus] && ListQ[r], {r[[1]], rc[{a}[[1]], #] & /@ (2 r[[2]] + afOne[{a}[[2]]])}, r]]]];"
            " tRun[mod_] := Block[{}, tragerOption[\"ModularSmallMultiples\"] = mod;"
            "   With[{r = catchTrager[integrateGeneralCurve[x/(y - x), Expand[(y - x)^2 - (x^4 + 10 x^2 - 96 x - 71)], y, x, \"Trager\"]]},"
            "     tragerOption[\"ModularSmallMultiples\"] = True; r]];"
            " tNoFrame = True;"
            " tA = tRun[True]; tCallsA = tSMCalls; tLastA = tSMLast; tB = tRun[False];"
            " tSMBogus = True; tC = tRun[True]; tSMBogus = False;"
            " tNoFrame = False; DownValues[generalGoodPrimes] = tGPOrig; DownValues[generalSmallMultipleModular] = tSMOrig;"
            " AssociationQ[tA] && tA[\"Logs\"][[All, 1]] === {1/8} && tA === tB && tCallsA >= 1 &&"
            " MatchQ[tLastA, {8, _List}] && tC === tA");
}

int main(void) {
    /* the shared alarm(120) of test_utils.h is a wall-clock hang guard, too
     * short for this suite's ~50-100 s of work on a slow CI runner */
    alarm(400);
    tr_init();
    setup();
    test_record();
    test_record_routes();
    test_hermite();
    test_residues();
    test_integrate();
    test_orbit();
    test_torsion();
    test_number_field();
    test_native();
    test_dispatch();
    test_constants();
    test_remaining_routes();
    test_modular_principal();
    printf("trager_general_curve: %d assertions passed\n", tr_assertions);
    return 0;
}
