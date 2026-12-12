/* test_trager_param_round5.c
 *
 * Trager over Q(params), round 5 (docs/notes/TRAGER_PARAMETERS.md, sections
 * 27-32), one ctest group per gap:
 *
 *   "constants" (gap 1)  algebraic constants beside parameters: the
 *                        certificate at s = theta read at a good point
 *                        (p0, theta) over the number field Q(theta)
 *                        (Theorem GC, src/internal/trager/ConstPoint.m) for
 *                        Sqrt[2], I, 2^(1/3), Root and nested constants; a
 *                        constant on the special locus is never certified;
 *   "speed"     (gap 2)  the general engine over Q(params): the native
 *                        reduced row echelon form (FLINT`FieldRowReduce,
 *                        fraction-free) and the residue resultant factor by
 *                        factor (Lemma F); TragerIntegrateCurve declares the
 *                        parameters of its curve (adversarial review C09);
 *   "kauers"    (gap 3)  Kauers' heuristic on general curves over Q(params);
 *   "residues"  (gap 4)  Lemma R'' in every degree (the native linear system);
 *   "present"   (gap 5)  the Kummer pieces' logarithms as the integrand's own
 *                        logarithm (kc-03, kc-06).
 *
 * Every integration is pinned (Integrate`Trager, Integrate`TragerKauers,
 * TragerIntegrateCurve); time bounds are generous (an order of magnitude
 * above the measured time) so that machine load does not decide them.
 * Answers are checked by PossibleZeroQ and numerically at random complex
 * points and random parameter values (r5Num).
 */
#include "trager_test_utils.h"

#include <string.h>
#include <time.h>

static void define_helpers(void) {
    char* r = tr_eval(
        /* {seconds, LeafCount, verified, result} of the pinned worker */
        "r5Run[f_] := Module[{t, r}, {t, r} = AbsoluteTiming[Integrate`Trager[f, x]];"
        "  {t, LeafCount[r], !ListQ[r] && FreeQ[r, Integrate] && TrueQ[PossibleZeroQ[D[r, x] - f]], r}]; "
        "r5Kauers[f_] := Module[{t, r}, {t, r} = AbsoluteTiming[Integrate`TragerKauers[f, x]];"
        "  {t, LeafCount[r], !ListQ[r] && FreeQ[r, Integrate] && TrueQ[PossibleZeroQ[D[r, x] - f]], r}]; "
        /* a NonElementary verdict that holds at the constants' values */
        "r5GC[f_] := Module[{r = Integrate`Trager[f, x]},"
        "  MatchQ[r, {\"not elementary\", s_String /; StringContainsQ[s, \"Theorem GC\"]}]]; "
        /* D[F, x] - f at three random complex points, the parameters at random
         * rationals: a numeric check independent of PossibleZeroQ */
        "r5Num[f_, F_] := Module[{ps = Complement[Cases[{f}, s_Symbol /; Context[s] =!= \"System`\", Infinity], {x}], d = D[F, x] - f},"
        "  AllTrue[Range[3], Function[k, Module[{pt = Append[Thread[ps -> (Table[(13 i + 7 k)/(5 + i + k), {i, Length[ps]}])],"
        "      x -> (11 k + 3)/(7 + k) + I (2 k + 1)/(3 + k)]}, Abs[N[d /. pt, 30]] < 10^-15]]]]; "
        "True");
    free(r);
}

/* ---- 1. constants beside parameters (Theorem GC) ------------------------ */

static void test_constants(void) {
    /* the canonical case: no certificate before round 5 */
    TR_TRUE("r5GC[1/((x - b) Sqrt[x^3 + Sqrt[2]])]");
    /* I, a cube root, a constant inside a cube root */
    TR_TRUE("r5GC[1/((x - b) Sqrt[x^3 + I])]");
    TR_TRUE("r5GC[1/((x - b) Sqrt[x^3 + 1 + I])]");
    TR_TRUE("r5GC[1/((x - b) Sqrt[x^3 + 2^(1/3)])]");
    TR_TRUE("r5GC[1/((x - b) (x^3 + Sqrt[3])^(1/3))]");
    /* Root constants and nested radicals of constants (taken as parameters,
     * the point over the general constant field) */
    TR_TRUE("r5GC[1/((x - b) Sqrt[x^3 + Root[#^3 - # - 1 &, 1]])]");
    TR_TRUE("r5GC[1/((x - b) Sqrt[x^3 + Sqrt[1 + Sqrt[2]]])]");
    /* a compositum whose Kummer split has one class (an identity) */
    TR_TRUE("r5GC[1/((x - b) Sqrt[x] Sqrt[x^3 + Sqrt[2]])]");
    /* kind (ii): no residues, a nonzero holomorphic remainder */
    TR_TRUE("r5GC[1/Sqrt[x^3 + Sqrt[2] + b]]");
    /* through Lemma M (c = Sqrt[2] b) and with two parameters */
    TR_TRUE("r5GC[x^3/Sqrt[x^3 + Sqrt[2] b]]");
    TR_TRUE("r5GC[1/((x^2 + b) Sqrt[x^3 + Sqrt[2] a])]");
    /* SOUNDNESS: the coefficient 1/(Sqrt[2] - 1) - 1 - Sqrt[2] is 0, so the
     * point (0, b) has order 3 and the integral is elementary, while for a
     * generic s in place of Sqrt[2] it is not.  Never a NonElementary */
    TR_TRUE("!MatchQ[Integrate`Trager[b/(x Sqrt[x^3 + (1/(Sqrt[2] - 1) - 1 - Sqrt[2]) x^2 + b^2]), x], {\"not elementary\", _}]");
    TR_TRUE("constPointZeroQ[1/(Sqrt[2] - 1) - 1 - Sqrt[2]] && !constPointZeroQ[1/(Sqrt[2] - 1) - Sqrt[2]]");
    /* answers are unchanged, verified exactly and numerically */
    TR_TRUE("Module[{f = D[Log[x + b + Sqrt[x^4 + Sqrt[2] a]], x], r}, r = r5Run[f]; r[[3]] && r5Num[f, r[[4]]]]");
    TR_TRUE("Module[{f = D[Log[x + b + Sqrt[x^3 + Root[#^3 - # - 1 &, 1]]], x], r}, r = r5Run[f]; r[[3]] && r5Num[f, r[[4]]]]");
    TR_TRUE("Module[{f = (1 + Sqrt[2]) b/(x Sqrt[x^3 + b^2]), r}, r = r5Run[f]; r[[3]] && r5Num[f, r[[4]]]]");
    /* the switch: the former decline */
    TR_TRUE("Module[{r}, tragerOption[\"ConstPointCertificate\"] = False;"
            " r = Integrate`Trager[1/((x - b) Sqrt[x^3 + Sqrt[2]]), x];"
            " tragerOption[\"ConstPointCertificate\"] = True;"
            " MatchQ[r, {\"implementation incomplete\", _}]]");
}

/* ---- 2. the general engine over Q(params) ------------------------------- */

static void test_speed(void) {
    /* mp-05/abc: a timeout (over 150 s) before; Round 2's eliminations and
     * the residue resultant were the two hot spots */
    TR_TRUE("Module[{t, r}, {t, r} = AbsoluteTiming[Integrate`Trager[1/((x - c) Sqrt[a + Sqrt[x^3 + b]]), x]];"
            " t < 90 && MatchQ[r, {\"not elementary\", _}]]");
    /* the native reduced row echelon form is the package's own */
    TR_TRUE("Module[{F = fieldFn[{a, b}, {t, t^2 - 2, None}], A, r1, r2},"
            " A = {{a, 1, t, a b}, {2 a, 2, 2 t, 2 a b}, {1, b, 0, t}, {a + 1, 1 + b, t, a b + t}};"
            " tragerOption[\"NativeRowReduce\"] = False; r1 = kRowEchelon[F, A, False];"
            " tragerOption[\"NativeRowReduce\"] = True; r2 = kRowEchelon[F, A, False];"
            " r1 === r2 && r2[[2]] === {1, 2} && r2[[1, 3]] === {0, 0, 0, 0}]");
    TR_TRUE("MatchQ[FLINT`FieldRowReduce[{{a, 1}, {2 a, 2}}, z, \"Parameters\" -> {a}], {{{1, 1/a}, {0, 0}}, {1}}]");
    /* Lemma F: the residue polynomial factor by factor equals the joint one */
    TR_TRUE("Module[{B = <|\"x\" -> z|>, nrm = Z^2 (z - a) - z^3 - b, Dn = (z - a) (z^2 - b), r1, r2},"
            " r1 = Block[{tragerParams = {a, b}}, residueFromNorm[B, nrm, Dn, Z]];"
            " tragerOption[\"ResidueNormByFactors\"] = False;"
            " r2 = Block[{tragerParams = {a, b}}, residueFromNorm[B, nrm, Dn, Z]];"
            " tragerOption[\"ResidueNormByFactors\"] = True;"
            " Expand[Together[r1 - r2]] === 0]");
    /* gp-03/a, answered */
    TR_TRUE("Module[{r = r5Run[D[Log[x + Sqrt[a + Sqrt[x^3 + 1]]], x]]}, r[[3]] && r[[1]] < 120]");
    /* C09: the parameter of the curve is declared (a decline integralBasis before) */
    TR_TRUE("Module[{F = y^3 + a x y + x^3 + 1, f, r}, f = (-D[F, x]/D[F, y] + a)/(y + a x);"
            " r = Trager`TragerIntegrateCurve[f, {F, y}, x];"
            " !ListQ[r] && curveAntiderivativeQ[f, r, F, y, x]]");
    TR_TRUE("Module[{F = y^3 + a x y + x^3 + b, f, r}, f = 1/((x - 2) y);"
            " r = Trager`TragerIntegrateCurve[f, {F, y}, x];"
            " MatchQ[r, {\"not elementary\", _}] || (!ListQ[r] && curveAntiderivativeQ[f, r, F, y, x])]");
}

/* ---- 3. Kauers' heuristic on general curves over Q(params) -------------- */

static void test_kauers(void) {
    /* general curves over Q(a) under Kauers' method: the heuristic declined
     * "over Q only" before; its Groebner basis over Q(a) can be out of reach
     * (100 s without an answer), so Trager's construction takes the component
     * after tragerOption["KauersBudget"] -- answered and verified on the curve */
    TR_TRUE("Module[{F = y^3 - x^3 - a, u = y - x - 1, f, r},"
            " f = Together[(D[u, x] - D[u, y] D[F, x]/D[F, y])/u];"
            " r = Trager`TragerIntegrateCurve[f, {F, y}, x, \"Kauers\"];"
            " !ListQ[r] && curveAntiderivativeQ[f, r, F, y, x]]");
    TR_TRUE("Module[{F = y^3 + a x y + x^3 + 1, f, r}, f = (-D[F, x]/D[F, y] + a)/(y + a x);"
            " r = Trager`TragerIntegrateCurve[f, {F, y}, x, \"Kauers\"];"
            " !ListQ[r] && curveAntiderivativeQ[f, r, F, y, x]]");
    /* a certificate is kept (the trace certificate before the log part) */
    TR_TRUE("MatchQ[Trager`TragerIntegrateCurve[1/((x - 2) y), {y^4 - 2 a y^2 + a^2 - x^3 - 1, y}, x, \"Kauers\"], {\"not elementary\", _}]");
    /* the pinned entry on a nested radical over Q(a) */
    TR_TRUE("Module[{f = D[Log[x + Sqrt[x + a Sqrt[x^3 + 1]]], x], r}, r = r5Kauers[f]; r[[3]]]");
    /* the switches: without the heuristic over Q(params) and without the
     * fallback, the former decline (never an answer, never a certificate) */
    TR_TRUE("Module[{F = y^3 - x^3 - a, u = y - x - 1, f, r},"
            " f = Together[(D[u, x] - D[u, y] D[F, x]/D[F, y])/u];"
            " tragerOption[\"ParamGeneralKauers\"] = False; tragerOption[\"ParamGeneralKauersFallback\"] = False;"
            " r = Trager`TragerIntegrateCurve[f, {F, y}, x, \"Kauers\"];"
            " tragerOption[\"ParamGeneralKauers\"] = True; tragerOption[\"ParamGeneralKauersFallback\"] = True;"
            " MatchQ[r, {\"failed\", _}]]");
}

/* ---- 4. Lemma R'' in every degree --------------------------------------- */

static void test_residues(void) {
    /* even h on Bp = q(x^2): mu of degree deg q with parametric coefficients
     * (degree 3, 4, 5); before round 5 only degree <= 2 was taken */
    TR_TRUE("Block[{tragerParams = {a, b}}, Module[{mu, S, sf},"
            " mu = residueMinimalPolynomialParam[1, x^6 + a x^2 + b, 2, x^2 + 1, x^6 + a x^2 + b, x, W, 3];"
            " S = Expand[Resultant[W D[x^6 + a x^2 + b, x]^2 - (x^2 + 1), x^6 + a x^2 + b, x]];"
            " sf = Times @@ (First /@ Select[FactorSquareFreeList[S], !FreeQ[#[[1]], W] &]);"
            " mu =!= None && Exponent[mu, W] === 3 && Expand[Together[sf/Coefficient[sf, W, 3] - mu]] === 0]]");
    /* the linear system of Lemma R'' itself (the resultant given no time) */
    TR_TRUE("Block[{tragerParams = {a, b}}, Module[{mu, S, sf, B = x^8 + a x^4 + b x^2 + 1},"
            " tragerOption[\"ParamResidueResultantBudget\"] = 0;"
            " mu = residueMinimalPolynomialParam[1, B, 2, x^2 + a, B, x, W, 4];"
            " tragerOption[\"ParamResidueResultantBudget\"] = 1.5;"
            " S = Expand[Resultant[W D[B, x]^2 - (x^2 + a), B, x]];"
            " sf = Times @@ (First /@ Select[FactorSquareFreeList[S], !FreeQ[#[[1]], W] &]);"
            " mu =!= None && Exponent[mu, W] === 4 && Expand[Together[sf/Coefficient[sf, W, 4] - mu]] === 0]]");
    TR_TRUE("Block[{tragerParams = {a, b}}, Module[{mu, S, sf, B = x^10 + a x^6 + b x^2 + 1},"
            " tragerOption[\"ParamResidueResultantBudget\"] = 0;"
            " mu = residueMinimalPolynomialParam[1, B, 2, x^4 + b, B, x, W, 5];"
            " tragerOption[\"ParamResidueResultantBudget\"] = 1.5;"
            " S = Expand[Resultant[W D[B, x]^2 - (x^4 + b), B, x]];"
            " sf = Times @@ (First /@ Select[FactorSquareFreeList[S], !FreeQ[#[[1]], W] &]);"
            " mu =!= None && Exponent[mu, W] === 5 && Expand[Together[sf/Coefficient[sf, W, 5] - mu]] === 0]]");
    /* d < d0 is never a solution: the degree 2 lower bound of a degree-3 mu */
    TR_TRUE("Block[{tragerParams = {a, b}}, tragerOption[\"ParamResidueResultantBudget\"] = 0;"
            " With[{mu = residueMinimalPolynomialParam[1, x^6 + a x^2 + b, 2, x^2 + 1, x^6 + a x^2 + b, x, W, 2]},"
            " tragerOption[\"ParamResidueResultantBudget\"] = 1.5; mu =!= None && Exponent[mu, W] === 3]]");
}

/* ---- 5. compact forms of Kummer answers --------------------------------- */

static void test_present(void) {
    /* kc-03/ab and kc-06/ab: 222 and 210 leaves before (the four pieces'
     * logarithms), now the integrand's own logarithm */
    TR_TRUE("Module[{f = D[Log[Sqrt[x - a] + Sqrt[x - b] + x], x], r}, r = r5Run[f];"
            " r[[3]] && r[[2]] <= 30 && r5Num[f, r[[4]]]]");
    TR_TRUE("Module[{f = D[Log[x + Sqrt[x^2 + a] + Sqrt[x^2 + b]], x], r}, r = r5Run[f];"
            " r[[3]] && r[[2]] <= 30 && r5Num[f, r[[4]]]]");
    TR_TRUE("Module[{f = D[Log[Sqrt[x - a] + Sqrt[x - 2] + x], x], r}, r = r5Run[f]; r[[3]] && r[[2]] <= 30]");
    TR_TRUE("Module[{f = D[Log[x + Sqrt[x^2 + a] + Sqrt[x^2 + 2]], x], r}, r = r5Run[f]; r[[3]] && r[[2]] <= 30]");
    /* a rational multiple */
    TR_TRUE("Module[{f = 3 D[Log[x + Sqrt[x^2 + a] + Sqrt[x^2 + b]], x]/2, r}, r = r5Run[f]; r[[3]] && r[[2]] <= 40]");
    /* the switch: the pieces' sum, still verified */
    TR_TRUE("Module[{f = D[Log[Sqrt[x - a] + Sqrt[x - b] + x], x], r},"
            " tragerOption[\"KummerOwnLogand\"] = False; r = r5Run[f]; tragerOption[\"KummerOwnLogand\"] = True;"
            " r[[3]] && r[[2]] > 30]");
}

#define T5_TIMED(fn) do { clock_t c0 = clock(); fn(); \
    fprintf(stderr, "  %-34s %6.2f s\n", #fn, (double)(clock() - c0) / CLOCKS_PER_SEC); } while (0)

/* five groups, one ctest each (the alarm of test_utils.h is per process) */
int main(int argc, char** argv) {
    const char* g = argc > 1 ? argv[1] : "all";
    int all = strcmp(g, "all") == 0;
    tr_init();
    define_helpers();
    if (all || strcmp(g, "constants") == 0) T5_TIMED(test_constants);
    if (all || strcmp(g, "speed") == 0) T5_TIMED(test_speed);
    if (all || strcmp(g, "kauers") == 0) T5_TIMED(test_kauers);
    if (all || strcmp(g, "residues") == 0) T5_TIMED(test_residues);
    if (all || strcmp(g, "present") == 0) T5_TIMED(test_present);
    printf("trager_param_round5 (%s): %d assertions passed\n", g, tr_assertions);
    return 0;
}
