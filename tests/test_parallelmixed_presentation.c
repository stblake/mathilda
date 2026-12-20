/* test_parallelmixed_presentation.c
 *
 * The presentation of correct answers from the parallel integrator
 * (src/internal/mixed/ParallelMixed.m, src/internal/ParallelMixedSpecial.m):
 *
 *   - a real cubic with one real root takes the real reduction
 *     (RealCubicData / RealCubicEllInt): EllipticF / EllipticE with a REAL
 *     modulus in (0, 1), the answer real on the whole real domain of the
 *     integrand -- 1/Sqrt[1 + x^3] used to come back with modulus
 *     (1 - I Sqrt[3])/2 and (-1)^(1/3) in the amplitude;
 *   - an answer carrying one square root is written in x and y = Sqrt[q]
 *     (pmtRadicalPresent): the conic parametrisation's rational functions of
 *     w = (-1 + Sqrt[1 + x^2])/x reduced modulo y^2 = q, log pairs written as
 *     one ArcTanh oriented to be real (Trager`RealArcTanhForm);
 *   - logarithms gathered PowerExpand-free (pmtLogMerge): -1/3 Log[x] -
 *     1/6 Log[1/3 x^2] is -2/3 Log[x].
 *
 * Each answer is checked three ways: its shape (leaf count / exact form), that
 * it verifies (PossibleZeroQ[D[F, x] - f]), and that it is real, with a
 * derivative equal to f, at sample points of the real domain of f.
 */
#include "trager_test_utils.h"

static void define_helpers(void) {
    char* r = tr_eval(
        /* verified as an antiderivative */
        "presVer[F_, f_] := TrueQ[PossibleZeroQ[D[F, x] - f]]; "
        /* real, and D[F] == f numerically, at every sample point */
        "presReal[F_, f_, pts_] := AllTrue[pts, Function[t, "
        "  With[{v = N[F /. x -> t], d = N[(D[F, x] - f) /. x -> t]}, "
        "    NumericQ[v] && Abs[Im[v]] < 10^-10 && Abs[d] < 10^-8]]]; "
        /* every elliptic modulus real, in (0, 1) */
        "presRealModulus[F_] := With[{ms = Cases[F, (EllipticF | EllipticE)[_, m_] :> m, Infinity]}, "
        "  ms =!= {} && AllTrue[ms, Abs[Im[N[#]]] < 10^-14 && 0 < Re[N[#]] < 1 &]]; "
        "pmsI[f_] := Integrate[f, x, Method -> \"ParallelMixedSpecial\"]; "
        "pmtI[f_] := Integrate[f, x, Method -> \"ParallelMixedTower\"]; True");
    free(r);
}

/* G3a: the real reduction of a cubic with one real root */
static void test_real_modulus(void) {
    const char* pts = "{-0.95, -1/2, 0, 0.4, 0.8, 1, 2, 5, 30}";
    char buf[1024];

    TR_TRUE("F1 = pmsI[1/Sqrt[1 + x^3]]; FreeQ[F1, Complex] && presRealModulus[F1]");
    TR_TRUE("presVer[F1, 1/Sqrt[1 + x^3]]");
    snprintf(buf, sizeof buf, "presReal[F1, 1/Sqrt[1 + x^3], %s]", pts);
    TR_TRUE(buf);
    TR_TRUE("LeafCount[F1] < 100");
    /* the classical modulus (2 + Sqrt[3])/4 and amplitude */
    TR_TRUE("MemberQ[Cases[F1, EllipticF[a_, m_] :> {a, m}, Infinity], "
            "{2 ArcTan[Sqrt[(1 + x)/Sqrt[3]]], (2 + Sqrt[3])/4}]");

    TR_TRUE("F2 = pmsI[Sqrt[1 + x^3]]; FreeQ[F2, Complex] && presRealModulus[F2]");
    TR_TRUE("presVer[F2, Sqrt[1 + x^3]]");
    snprintf(buf, sizeof buf, "presReal[F2, Sqrt[1 + x^3], %s]", pts);
    TR_TRUE(buf);
    TR_TRUE("LeafCount[F2] < 120");

    TR_TRUE("F3 = pmsI[1/((x - 2) Sqrt[1 + x^3])]; FreeQ[F3, Complex] && presRealModulus[F3]");
    TR_TRUE("presVer[F3, 1/((x - 2) Sqrt[1 + x^3])]");
    snprintf(buf, sizeof buf, "presReal[F3, 1/((x - 2) Sqrt[1 + x^3]), %s]",
             "{-0.95, -1/2, 0, 0.4, 1, 3, 5, 30}");
    TR_TRUE(buf);
    TR_TRUE("LeafCount[F3] < 200");

    /* the first-moment kernel (EllipticE with the same real modulus) */
    TR_TRUE("F4 = pmsI[x/Sqrt[1 + x^3]]; FreeQ[F4, Complex] && presRealModulus[F4] && presVer[F4, x/Sqrt[1 + x^3]]");
    snprintf(buf, sizeof buf, "presReal[F4, x/Sqrt[1 + x^3], %s]", pts);
    TR_TRUE(buf);

    /* a negative leading coefficient: the real domain is x < (2/3)^(1/3) */
    TR_TRUE("F5 = pmsI[1/Sqrt[2 - 3 x^3]]; FreeQ[F5, Complex] && presRealModulus[F5] && presVer[F5, 1/Sqrt[2 - 3 x^3]]");
    TR_TRUE("presReal[F5, 1/Sqrt[2 - 3 x^3], {-30, -5, -1, 0, 0.5, 0.85}]");

    /* the real root not at an integer translate: (x - 2) (x^2 + 1) */
    TR_TRUE("F6 = pmsI[(1 + x)/Sqrt[(x - 2) (x^2 + 1)]]; FreeQ[F6, Complex] && presRealModulus[F6] && "
            "presVer[F6, (1 + x)/Sqrt[(x - 2) (x^2 + 1)]]");
    TR_TRUE("presReal[F6, (1 + x)/Sqrt[(x - 2) (x^2 + 1)], {2.01, 2.5, 3, 7, 40}]");
}

/* G3b: answers in x and Sqrt[q] (the conic route and log pairs) */
static void test_radical_form(void) {
    TR_TRUE("G1 = pmtI[(x^2 - 2)/(x^2 + 1)^(5/2)]; G1 === -x (2 + x^2)/(1 + x^2)^(3/2)");
    TR_TRUE("presVer[G1, (x^2 - 2)/(x^2 + 1)^(5/2)] && "
            "presReal[G1, (x^2 - 2)/(x^2 + 1)^(5/2), {-7, -1, -0.3, 0.2, 1, 3, 50}]");

    TR_TRUE("G2 = pmtI[1/(Sqrt[1 + x^2] (2 + x^2))]; G2 === ArcTanh[x/(Sqrt[2] Sqrt[1 + x^2])]/Sqrt[2]");
    TR_TRUE("presVer[G2, 1/(Sqrt[1 + x^2] (2 + x^2))] && "
            "presReal[G2, 1/(Sqrt[1 + x^2] (2 + x^2)), {-7, -1, -0.3, 0.2, 1, 3, 50}]");

    /* was -1/2 Log[-x - Sqrt[...]] + 1/2 Log[-x + Sqrt[...]]: Im = -Pi/2 everywhere */
    TR_TRUE("G3 = pmtI[(x^4 - 1)/((x^4 + 1) Sqrt[x^4 + x^2 + 1])]; G3 === -ArcTanh[x/Sqrt[1 + x^2 + x^4]]");
    TR_TRUE("presVer[G3, (x^4 - 1)/((x^4 + 1) Sqrt[x^4 + x^2 + 1])] && "
            "presReal[G3, (x^4 - 1)/((x^4 + 1) Sqrt[x^4 + x^2 + 1]), {-7, -1, -0.3, 0.2, 1, 3, 50}]");
}

/* G3c: logarithms gathered without PowerExpand */
static void test_log_merge(void) {
    TR_TRUE("LoadModule[\"mixed/ParallelMixed.m\"]");
    TR_TRUE("ParallelMixed`Private`pmtLogMerge[-1/2 Log[x] - 1/4 Log[x^2/3] + Log[1 + x], {x}] === "
            "-Log[x] + Log[1 + x]");
    /* no standalone Log[x]: Log[x^2] stays (real for x < 0, Log[x] is not) */
    TR_TRUE("ParallelMixed`Private`pmtLogMerge[Log[x^2] + Log[1 + x], {x}] === Log[x^2] + Log[1 + x]");
    /* a positive rational factor of an argument is dropped, a negative one is not */
    TR_TRUE("ParallelMixed`Private`pmtLogMerge[Log[(1 + x^3)/3] + Log[x], {x}] === Log[1 + x^3] + Log[x]");
    TR_TRUE("ParallelMixed`Private`pmtLogMerge[Log[-x^2] + Log[x], {x}] === Log[-x^2] + Log[x]");
    /* the m = 3 pair form of y/(x - 1) on y^3 = x^2 (x - 1) */
    TR_TRUE("T3 = ParallelMixed`Tower[{x}, {{1, 0}}, x^2 (x - 1), 3]; "
            "H = ParallelMixed`ParallelIntegrateMixed[{0, 1/(x - 1), 0}, T3]; "
            "FreeQ[H, Log[x^2/3]] && Coefficient[H, Log[x]] === -2/3");
    TR_TRUE("PossibleZeroQ[D[H, x] - (x^2 (x - 1))^(1/3)/(x - 1)]");
    TR_TRUE("presReal[H, (x^2 (x - 1))^(1/3)/(x - 1), {1.1, 2, 5, 40}]");
}

int main(void) {
    tr_init();
    define_helpers();
    test_real_modulus();
    test_radical_form();
    test_log_merge();
    printf("parallelmixed_presentation: %d assertions passed\n", tr_assertions);
    return 0;
}
