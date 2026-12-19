/* test_trager_trace_integrals.c
 *
 * The logarithmic part from the trace integrals (src/internal/trager/
 * TraceIntegrals.m; T. Combot, "Elementary integration of superelliptic
 * integrals", ISSAC '21, Theorem 1 and ElementaryIntegrate).  Between the
 * per-orbit construction and the Q-basis construction over the splitting
 * field, the trace divisors over Q(gamma) -- already compensated -- give the
 * log part by a rational linear system; the answer is taken only when the
 * exact residual is zero, and any failure falls through to the former route.
 *
 * The witnesses: Integrate D[RootSum[q, # Log[y - b - #(x - a)] &]] on a curve
 * y^n = G through the rational point (a, b) of infinite order.  Every logand
 * vanishes at (a, b), so the residue divisor of one root of q is the divisor
 * of its logand minus (a, b): of infinite order, and the orbit construction
 * fails; the trace divisor n Delta(gamma) - Sum Delta(gamma_k) is principal.
 *
 * Every elementary answer is checked by PossibleZeroQ[D[F, x] - f] (the
 * project's verifier).  One group per process (the 120 s alarm).
 */
#include "trager_test_utils.h"

/* The witnesses are square roots whose a_0 and a_1 y residue families could
 * recombine, which the whole-curve route takes first since v0.7320 (R4-E02,
 * wholeCurveGate2Q).  The tests run under the default options: until the
 * general engine had the trace integrals too (generalTraceIntegralLogPart),
 * that route went to the Q-basis construction over the splitting field --
 * 537 s and 28,103 leaves on the quartic witness -- and tiRun used to switch
 * it off, which hid the regression.  tiRadical runs the component route (the
 * radical engine's own trace integrals). */
static void define_helpers(void) {
    char* r = tr_eval(
        "tiLine[q_, G_, n_, a_, b_] := Module[{yp}, yp = D[G, x]/(n tiY^(n - 1));"
        "  Together[RootSum[q, Function[g, g (yp - g)/(tiY - b - g (x - a))]] /. tiY -> G^(1/n)]]; "
        "tiRun[f_] := (tragerLogRoutes = {}; Integrate[f, x, Method -> \"Trager\"]); "
        "tiRadical[f_] := (tragerLogRoutes = {}; Trager`WithTragerOptions[{\"WholeCurveLogPart\" -> False}, Integrate[f, x, Method -> \"Trager\"]]); "
        "tiOK[f_, F_] := FreeQ[F, Integrate] && TrueQ[PossibleZeroQ[D[F, x] - f]]; "
        "tiTrace[] := MemberQ[tragerLogRoutes, \"TraceIntegral\"] && FreeQ[tragerLogRoutes, \"QBasis\" | \"GeneralQBasis\"]; True");
    free(r);
}

/* the pieces: the solver and the divisor of a functional */
static void test_units(void) {
    TR_TRUE("traceSolve[{{1, 2, 0}, {0, 0, 1}}, {3, 4}] === {3, 0, 4}");
    TR_TRUE("traceSolve[{{1, 1}, {2, 2}}, {1, 3}] === $Failed");
    TR_TRUE("traceDivisorVector[{2/3, -1/3}] === {{2, -1}, 3}");
    TR_TRUE("traceDivisorVector[{0, 0}] === None");
    /* power sums by Newton's identities: Z^2 - 3Z + 2, roots 1 and 2 */
    TR_TRUE("traceIntegralPowerSums[fieldQ[], Z^2 - 3 Z + 2, Z, 3] === {2, 3, 5, 9}");
}

/* the quartic witness: the splitting field (degree 24) took 135 s and gave
 * 210525 leaves; the trace integrals answer in a few seconds.  By default on
 * the whole curve (general engine): 704 leaves; by the components 2293 */
static void test_quartic(void) {
    TR_TRUE("Module[{f = tiLine[Function[Z, Z^4 + Z + 1], x^3 - 2, 2, 3, 5], F},"
            " F = tiRun[f]; tiOK[f, F] && tiTrace[] && MemberQ[tragerLogRoutes, \"WholeCurve\"] && LeafCount[F] < 1500]");
    TR_TRUE("Module[{f = tiLine[Function[Z, Z^4 + Z + 1], x^3 - 2, 2, 3, 5], F},"
            " F = tiRadical[f]; tiOK[f, F] && tiTrace[] && LeafCount[F] < 5000]");
}

/* a quintic residue polynomial (Galois group S5, splitting field of degree 120) */
static void test_quintic(void) {
    TR_TRUE("Module[{f = tiLine[Function[Z, Z^5 - Z - 1], x^3 - 2, 2, 3, 5], F},"
            " F = tiRun[f]; tiOK[f, F] && tiTrace[] && LeafCount[F] < 2500]");
}

/* genus 2: y^2 = x^5 - x + 1 through (1, 1) */
static void test_genus2(void) {
    TR_TRUE("Module[{f = tiLine[Function[Z, Z^4 + 2 Z + 2], x^5 - x + 1, 2, 1, 1], F},"
            " F = tiRun[f]; tiOK[f, F] && tiTrace[] && LeafCount[F] < 3000]");
}

/* tragerOption["TraceIntegralLogPart"] -> False restores the former route,
 * and its answer verifies too (a quartic with a nonzero trace: residues also
 * at (a, b) and at infinity; 25 s and 29307 leaves the former way).  The
 * former route is timed on the components: on the whole curve it is the
 * general engine's Q-basis over the splitting field */
static void test_option(void) {
    TR_TRUE("Module[{f = tiLine[Function[Z, Z^4 - Z^3 + 2 Z + 1], x^3 - 2, 2, 3, 5], F, G, rOn, rOff},"
            " F = tiRun[f]; rOn = tragerLogRoutes;"
            " tragerOption[\"TraceIntegralLogPart\"] = False; G = tiRadical[f]; rOff = tragerLogRoutes;"
            " tragerOption[\"TraceIntegralLogPart\"] = True;"
            " tiOK[f, F] && tiOK[f, G] && MemberQ[rOn, \"TraceIntegral\"] && FreeQ[rOn, \"QBasis\" | \"GeneralQBasis\"] &&"
            " LeafCount[F] < 6000 && rOff === {\"OrbitFailed\", \"QBasis\"}]");
}

/* residue factors of degree 3 at most keep the Q-basis construction
 * (tragerOption["TraceIntegralMinDegree"]): its answer was the faster end to
 * end there */
static void test_cubic(void) {
    TR_TRUE("Module[{f = tiLine[Function[Z, Z^3 + Z^2 + 2], x^3 - 2, 2, 3, 5], F},"
            " F = tiRadical[f]; tiOK[f, F] && tragerLogRoutes === {\"OrbitFailed\", \"QBasis\"}]");
    /* by default on the whole curve: the general engine's Q-basis, no trace step */
    TR_TRUE("Module[{f = tiLine[Function[Z, Z^3 + Z^2 + 2], x^3 - 2, 2, 3, 5], F},"
            " F = tiRun[f]; tiOK[f, F] && tragerLogRoutes === {\"GeneralQBasis\", \"WholeCurve\"} && LeafCount[F] < 3500]");
}

/* soundness: the residues of the cubic witness plus a holomorphic
 * differential (the cubic taken by the trace integrals for this test).  The trace
 * integrals find the log part with the right residues, the residual (the
 * first-kind part) is not zero: no answer and NO verdict from this step --
 * the Q-basis construction over the splitting field certifies, as before */
static void test_nonelementary(void) {
    TR_TRUE("Module[{f = tiLine[Function[Z, Z^3 + Z + 1], x^3 - 2, 2, 3, 5] + 1/Sqrt[x^3 - 2], r},"
            " tragerOption[\"TraceIntegralMinDegree\"] = 3;"
            " tragerLogRoutes = {}; r = Trager`WithTragerOptions[{\"WholeCurveLogPart\" -> False}, Trager`TragerIntegrate[f, x]];"
            " tragerOption[\"TraceIntegralMinDegree\"] = 4;"
            " r[[1]] === \"not elementary\" && MemberQ[tragerLogRoutes, \"TraceIntegralFailed\"] &&"
            " MemberQ[tragerLogRoutes, \"QBasis\"]]");
    /* the same on the whole curve: the general engine's trace step fails, its
     * Q-basis construction certifies */
    TR_TRUE("Module[{f = tiLine[Function[Z, Z^3 + Z + 1], x^3 - 2, 2, 3, 5] + 1/Sqrt[x^3 - 2], r},"
            " tragerOption[\"TraceIntegralMinDegree\"] = 3;"
            " tragerLogRoutes = {}; r = Trager`TragerIntegrate[f, x];"
            " tragerOption[\"TraceIntegralMinDegree\"] = 4;"
            " r[[1]] === \"not elementary\" &&"
            " tragerLogRoutes === {\"TraceIntegralFailed\", \"GeneralQBasis\", \"WholeCurve\"}]");
}

/* residues 3 gamma and gamma (scaled orbits): with the orbit classes off the
 * trace integrals answer instead of the splitting field (degree 16) */
static void test_scaled(void) {
    TR_TRUE("Module[{f = (162 - 108 x - 450 x^2 + 765 x^3 - 9 x^4 - 96 x^5 + 129 x^6 - 108 x^7 - 162 x^8 - 27 x^9 - 9 x^10)/"
            "  (Sqrt[3 + x^3] (96 - 264 x + 32 x^3 + 11 x^4 + 96 x^6 - 264 x^7 + 32 x^9 + 11 x^10)), F},"
            " tragerOption[\"ScaledOrbits\"] = False; F = tiRun[f]; tragerOption[\"ScaledOrbits\"] = True;"
            " tiOK[f, F] && MemberQ[tragerLogRoutes, \"TraceIntegral\"] && FreeQ[tragerLogRoutes, \"QBasis\"]]");
}

/* the orbit construction still answers first where it can */
static void test_orbit_first(void) {
    TR_TRUE("Module[{f = (1 + 3 x^3)/(Sqrt[3 + x^3] (x + 2 x^4)), F},"
            " F = tiRun[f]; tiOK[f, F] && tragerLogRoutes === {\"Orbit\"}]");
}

/* R4-E02's witness keeps the whole curve and its one family (162 leaves; the
 * components gave 4022 to 6832); residues of degree 3, no trace step */
static void test_e02(void) {
    TR_TRUE("Module[{f = (3 + 9 x^2)/(2 Sqrt[x^3 + x + 1] - Sqrt[x^3 + x + 1]^4), F},"
            " F = tiRun[f]; tiOK[f, F] && tragerLogRoutes === {\"WholeCurve\"} && LeafCount[F] <= 162]");
}

int main(int argc, char** argv) {
    tr_init();
    define_helpers();
    const char* g = argc > 1 ? argv[1] : "units";
    if (!strcmp(g, "units")) test_units();
    else if (!strcmp(g, "quartic")) test_quartic();
    else if (!strcmp(g, "quintic")) test_quintic();
    else if (!strcmp(g, "genus2")) test_genus2();
    else if (!strcmp(g, "option")) test_option();
    else if (!strcmp(g, "cubic")) test_cubic();
    else if (!strcmp(g, "nonelem")) test_nonelementary();
    else if (!strcmp(g, "scaled")) test_scaled();
    else if (!strcmp(g, "orbit")) test_orbit_first();
    else if (!strcmp(g, "e02")) test_e02();
    else { fprintf(stderr, "unknown group %s\n", g); return 2; }
    printf("trager_trace_integrals %s: %d assertions passed\n", g, tr_assertions);
    return 0;
}
