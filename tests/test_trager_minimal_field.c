/* test_trager_minimal_field.c
 *
 * The logarithmic part over the field of one residue (docs/notes/TRAGER_PLAN.md,
 * "Answer form: Trager vs FriCAS vs Goursat", "The minimal-field log part").
 * When the field of all residues is larger than the field of one, the log part
 * is built one Galois orbit of residues at a time over K(gamma) -- the plain
 * orbit divisor, the symmetrised divisor of a residue set closed under the
 * e-th roots of unity, and orbit classes of factors whose roots are rational
 * multiples of one another -- and Trager's Q-basis over the splitting field is
 * the fallback.  Every answer is verified by differentiation; the former route
 * (tragerOption["MinimalFieldLogPart"] -> False) is kept and compared.
 */
#include "trager_test_utils.h"

static void define_helpers(void) {
    /* the largest degree of a RootSum polynomial or Root object in e */
    char* r = tr_eval(
        "mfMaxDeg[e_] := Max[1, Cases[e, RootSum[q_, _] :> Exponent[q[mfZ], mfZ], {0, Infinity}],"
        "  Cases[e, Root[q_, _] :> Exponent[q[mfZ], mfZ], {0, Infinity}]]; "
        "mfRun[f_] := Block[{}, tragerLogRoutes = {}; Integrate[f, x, Method -> \"Trager\"]]; "
        "mfOld[f_] := Block[{}, tragerOption[\"MinimalFieldLogPart\"] = False; tragerLogRoutes = {};"
        "  With[{r = Integrate[f, x, Method -> \"Trager\"]}, tragerOption[\"MinimalFieldLogPart\"] = True; r]]; True");
    free(r);
}

static void test_helpers(void) {
    /* the residue set of S(Z^e) is closed under the e-th roots of unity */
    TR_TRUE("residueSymmetry[Z^6 + 3 Z^3 + 1, Z] === 3");
    TR_TRUE("residueSymmetry[Z^4 - 2, Z] === 4");
    TR_TRUE("residueSymmetry[Z^2 + Z + 1, Z] === 1");
    /* orbit classes: roots 3 gamma of 176 Z^2 - 81 against gamma of 176 Z^2 - 9 */
    TR_TRUE("orbitScale[Z^2 - 9/176, Z^2 - 81/176, Z] === 3");
    TR_TRUE("orbitScale[Z^3 - 2, Z^3 + 16, Z] === -2");
    TR_TRUE("orbitScale[Z^2 - 2, Z^2 - 3, Z] === None");
    TR_TRUE("orbitScaleGroups[{Z^2 - 9/176, Z^4 + 3/20 Z^2 + 1/160, Z^2 - 81/176}, Z] ==="
            " {{Z^2 - 9/176, {{1, Z^2 - 9/176}, {3, Z^2 - 81/176}}}, {Z^4 + 3/20 Z^2 + 1/160, {{1, Z^4 + 3/20 Z^2 + 1/160}}}}");
}

static void test_reproducers(void) {
    /* the welz case: a degree-32 Root with 70-digit coefficients before; now
     * two quartic families, about 30 times faster (presented as real ArcTan /
     * ArcTanh terms by algebraic/RootSumPresent.m, so at most degree 4) */
    TR_ANTIDERIV("x^6/((2 + x^4) (2 x^4 - 3)^(3/4))", "Trager");
    TR_TRUE("With[{r = mfRun[x^6/((2 + x^4) (2 x^4 - 3)^(3/4))]},"
            " PossibleZeroQ[D[r, x] - x^6/((2 + x^4) (2 x^4 - 3)^(3/4))] && mfMaxDeg[r] <= 4 && FreeQ[r, Root] &&"
            " MemberQ[tragerLogRoutes, \"Orbit\" | \"SymmetrisedOrbit\"] && FreeQ[tragerLogRoutes, \"QBasis\"]]");
    /* Root[#^6 + 14693280768 &] with I, Sqrt[3], (-1)^(1/6), 2^(1/3) before;
     * one cubic family now, as GeneralisedGoursat */
    TR_TRUE("With[{r = mfRun[x/((x^3 - 1)^(1/3) (1 + x^3))]},"
            " PossibleZeroQ[D[r, x] - x/((x^3 - 1)^(1/3) (1 + x^3))] && mfMaxDeg[r] <= 3 && FreeQ[r, Complex | Root]]");
    /* two quadratic orbits over Q(Sqrt[10]) and Q(Sqrt[3]) instead of their quartic compositum */
    TR_TRUE("With[{r = mfRun[(1 + 3 x^3)/(Sqrt[3 + x^3] (x + 2 x^4))]},"
            " PossibleZeroQ[D[r, x] - (1 + 3 x^3)/(Sqrt[3 + x^3] (x + 2 x^4))] && FreeQ[r, Root] &&"
            " !FreeQ[r, Sqrt[10] | Sqrt[5/2] | Sqrt[2/5]] && tragerLogRoutes === {\"Orbit\"}]");
    /* the former route is kept (its Root constants, polynomials in the
     * primitive element of the field of all residues, are written in radicals
     * by the presentation since rootConstantsRadical, adversarial C14) */
    TR_TRUE("With[{r = mfOld[(1 + 3 x^3)/(Sqrt[3 + x^3] (x + 2 x^4))]},"
            " PossibleZeroQ[D[r, x] - (1 + 3 x^3)/(Sqrt[3 + x^3] (x + 2 x^4))] && FreeQ[r, Root] && MemberQ[tragerLogRoutes, \"QBasis\"]]");
}

static void test_scaled_orbits(void) {
    /* residues 3 gamma and gamma from two quadratic factors (a Q-linear relation
     * across orbits): their orbit divisors fail alone, the orbit class succeeds;
     * before, the Q-basis over a degree-16 field (leaf ~10800) */
    TR_TRUE("Module[{f = (162 - 108 x - 450 x^2 + 765 x^3 - 9 x^4 - 96 x^5 + 129 x^6 - 108 x^7 - 162 x^8 - 27 x^9 - 9 x^10)/"
            "  (Sqrt[3 + x^3] (96 - 264 x + 32 x^3 + 11 x^4 + 96 x^6 - 264 x^7 + 32 x^9 + 11 x^10)), r},"
            " r = mfRun[f]; PossibleZeroQ[D[r, x] - f] && FreeQ[r, Root] && mfMaxDeg[r] <= 4 && FreeQ[tragerLogRoutes, \"QBasis\"]]");
    /* without the orbit classes the same integrand falls back to the splitting
     * field when the trace integrals are off too (with them on, they answer:
     * test_trager_trace_integrals.c, group scaled) */
    TR_TRUE("Module[{f = (162 - 108 x - 450 x^2 + 765 x^3 - 9 x^4 - 96 x^5 + 129 x^6 - 108 x^7 - 162 x^8 - 27 x^9 - 9 x^10)/"
            "  (Sqrt[3 + x^3] (96 - 264 x + 32 x^3 + 11 x^4 + 96 x^6 - 264 x^7 + 32 x^9 + 11 x^10)), r},"
            " tragerOption[\"ScaledOrbits\"] = False; tragerOption[\"TraceIntegralLogPart\"] = False; r = mfRun[f];"
            " tragerOption[\"ScaledOrbits\"] = True; tragerOption[\"TraceIntegralLogPart\"] = True;"
            " PossibleZeroQ[D[r, x] - f] && tragerLogRoutes === {\"OrbitFailed\", \"QBasis\"}]");
}

static void test_symmetrised_divisor(void) {
    /* the symmetrised orbit divisor on y^4 = G (residues gamma, I gamma, -gamma,
     * -I gamma): forced on the remainder of 1/(x (x^4 + 1)^(1/4)), Y = y^3 on
     * Y^4 = (x^4 + 1)^3, its log part has exactly the residues (zero residual) */
    char* r = tr_eval(
        "mfCtx[cc_, mm_Integer, GG_] := Module[{F0 = fieldQ[], B0, f0, sh, z0, w0, B1, her, r0, cr, num, den, rs},"
        "  B0 = curveBasis[mm, GG, x]; f0 = PadRight[{0, Together[cc]}, mm];"
        "  If[regularAtInfinityQ[F0, B0, f0], w0 = x; B1 = B0,"
        "    z0 = Unique[\"z\"]; sh = shiftCurve[cc, mm, GG, x, z0]; w0 = z0;"
        "    B1 = curveBasis[mm, sh[\"G\"], z0]; f0 = PadRight[{0, sh[\"c\"]}, mm]];"
        "  her = hermiteReduce[B1, f0]; r0 = her[\"Remainder\"]; cr = Together[r0[[2]]];"
        "  num = Numerator[cr]; den = Denominator[cr];"
        "  rs = componentResiduePolynomial[num, den, mm, B1[\"G\"], w0];"
        "  Join[rs, <|\"B\" -> B1, \"genus\" -> curveGenus[mm, GG, x], \"N\" -> num, \"E\" -> den,"
        "    \"Ep\" -> Expand[D[den, w0]], \"Ysym\" -> Unique[\"Yk\"], \"rem\" -> r0|>]]; True");
    free(r);
    TR_TRUE("Module[{ctx = mfCtx[1/(x (x^4 + 1)), 4, (x^4 + 1)^3], orb},"
            " orb = tragerOrbitLogTerms[ctx, True];"
            " residueSymmetry[ctx[\"R\"], ctx[\"Z\"]] === 4 && ListQ[orb] && orb =!= {} &&"
            " afZeroQ[baseField[], kauersResidual[ctx, ctx[\"rem\"], orb]]]");
}

static void test_genus0_multiquadratic(void) {
    /* genus 0, residues from two quadratic factors: two quadratic orbits, not
     * the quartic compositum */
    TR_TRUE("With[{r = mfRun[(2 x^2)/(-2 x^2 + 3 x - 1)/Sqrt[x + 2]]},"
            " PossibleZeroQ[D[r, x] - (2 x^2)/(-2 x^2 + 3 x - 1)/Sqrt[x + 2]] && FreeQ[r, Root]]");
    TR_TRUE("With[{r = mfRun[Sqrt[(2 x - 1)/(3 x + 5)]/(x + 1)]},"
            " PossibleZeroQ[D[r, x] - Sqrt[(2 x - 1)/(3 x + 5)]/(x + 1)] && FreeQ[r, Root | Complex]]");
}

static void test_nonelementary_unchanged(void) {
    /* certificates do not depend on the order of the constructions */
    TR_TRUE("Trager`TragerIntegrate[1/((x - 3) Sqrt[x^3 - 2]), x][[1]] === \"not elementary\"");
    TR_TRUE("Trager`TragerIntegrate[x/((x^2 - 3) Sqrt[x^5 + 2 x + 3]), x][[1]] === \"not elementary\"");
    TR_TRUE("Trager`TragerIntegrate[1/((x^2 + 2) (x^3 + 1)^(1/3)), x][[1]] === \"not elementary\"");
    TR_TRUE("Trager`TragerIntegrate[1/((x^2 + 2) Sqrt[x^4 + 1]), x][[1]] === \"not elementary\"");
}

#include <time.h>
#define TC_TIMED(fn) do { clock_t c0 = clock(); fn(); \
    fprintf(stderr, "  %-28s %6.2f s\n", #fn, (double)(clock() - c0) / CLOCKS_PER_SEC); } while (0)

int main(void) {
    tr_init();
    define_helpers();
    TC_TIMED(test_helpers);
    TC_TIMED(test_reproducers);
    TC_TIMED(test_scaled_orbits);
    TC_TIMED(test_symmetrised_divisor);
    TC_TIMED(test_genus0_multiquadratic);
    TC_TIMED(test_nonelementary_unchanged);
    printf("trager_minimal_field: %d assertions passed\n", tr_assertions);
    return 0;
}
