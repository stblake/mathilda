/* test_integrate_generalised_goursat.c
 *
 * Unit tests for Integrate's Method -> "GeneralisedGoursat": the .m package
 * src/internal/goursat/ (a port of the sympy reference goursat.py of the
 * cube-root Goursat paper, 2026-11-26).
 *
 * Every reduction is checked two ways: its verdict (elementary /
 * non-elementary / undecided) against independent ground truth -- Chebyshev's
 * theorem, the paper's worked examples and its "Sample results" table, the
 * review's counterexamples -- and its answer by the package's exact verifier
 * (formal differentiation on y^n = R), which is itself checked to REJECT
 * tampered answers.  The end-to-end tests go through Integrate[..., Method ->
 * "GeneralisedGoursat"] and re-check by PossibleZeroQ.  The large constructed
 * corpora (tests/data/generalised_goursat/) run in the nightly
 * generalised_goursat_stress_tests.
 */

#include "core.h"
#include "test_utils.h"
#include "expr.h"
#include "eval.h"
#include "parse.h"
#include "symtab.h"

#include <stdbool.h>
#include <stdio.h>
#include <string.h>

/* Evaluate `input`, assert its printed form equals `expected`. */
static void check_eq(const char* input, const char* expected) {
    Expr* p = parse_expression(input);
    ASSERT(p != NULL);
    Expr* r = evaluate(p);
    char* s = expr_to_string(r);
    if (strcmp(s, expected) != 0) {
        fprintf(stderr, "FAIL: %s\n  expected: %s\n  actual:   %s\n", input, expected, s);
    }
    ASSERT_STR_EQ(s, expected);
    free(s);
    expr_free(p);
    expr_free(r);
}

static void run(const char* input) {
    Expr* p = parse_expression(input);
    ASSERT(p != NULL);
    Expr* r = evaluate(p);
    expr_free(p);
    expr_free(r);
}

/* GoursatReduce[F, R, t, p] has status `status` and its answer verifies. */
static void reduce(const char* F, const char* R, const char* p, const char* status) {
    char buf[2048];
    snprintf(buf, sizeof(buf),
             "With[{gr = GeneralisedGoursat`GoursatReduce[%s, %s, t, %s]},"
             " {gr[\"Status\"], GeneralisedGoursat`GoursatVerify[gr, %s, t]}]",
             F, R, p, F);
    char want[128];
    snprintf(want, sizeof(want), "{\"%s\", True}", status);
    check_eq(buf, want);
}

/* ... and its residual is `residual` (printed form). */
static void reduce_residual(const char* F, const char* R, const char* p,
                            const char* status, const char* residual) {
    reduce(F, R, p, status);
    char buf[2048];
    snprintf(buf, sizeof(buf), "GeneralisedGoursat`GoursatReduce[%s, %s, t, %s][\"Residual\"]",
             F, R, p);
    check_eq(buf, residual);
}

/* GoursatIntegrateAlgebraic[f, t] has status `status` and verifies. */
static void algebraic(const char* f, const char* status) {
    char buf[2048];
    snprintf(buf, sizeof(buf),
             "With[{gr = GeneralisedGoursat`GoursatIntegrateAlgebraic[%s, t]},"
             " {gr[\"Status\"], GeneralisedGoursat`GoursatVerifyExpr[gr, %s, t]}]", f, f);
    char want[128];
    snprintf(want, sizeof(want), "{\"%s\", True}", status);
    check_eq(buf, want);
}

/* Integrate[f, t, Method -> "GeneralisedGoursat"] closes and differentiates back. */
static void ok(const char* f) {
    char buf[2048];
    snprintf(buf, sizeof(buf),
             "FreeQ[Integrate[%s, t, Method -> \"GeneralisedGoursat\"], Integrate]", f);
    check_eq(buf, "True");
    snprintf(buf, sizeof(buf),
             "PossibleZeroQ[D[Integrate[%s, t, Method -> \"GeneralisedGoursat\"], t] - (%s)]", f, f);
    check_eq(buf, "True");
}

/* The method declines: Integrate stays unevaluated. */
static void declines(const char* f) {
    char buf[1024];
    snprintf(buf, sizeof(buf),
             "Head[Integrate[%s, t, Method -> \"GeneralisedGoursat\"]]", f);
    check_eq(buf, "Integrate");
}

/* ------------------------------------------------------------------ */
static void test_building_blocks(void) {
    /* descent along a rational map: (t + 1/t)^2 */
    check_eq("GeneralisedGoursat`GoursatDescend[(t^2 + 1)^2/t^2, t + 1/t, t, x]", "x^2");
    check_eq("GeneralisedGoursat`GoursatDescend[(t^4 + 1)/t^2, t + 1/t, t, x]", "-2 + x^2");
    /* coordinates over Q(z^3), z = t: t^4 = t * t^3 */
    check_eq("GeneralisedGoursat`GoursatCoords[1 + t^4 + t^5, {1, t, t^2}, t^3, t, x]",
             "{1, x, x}");
    /* normal form in Q(t)[y]/(y^3 - R) */
    check_eq("Together[GeneralisedGoursat`GoursatNormalize[y^4 + 1/y, t^3 - 1, t, y, 3] - "
             "((-1 + t^3) y + y^2/(-1 + t^3))]", "0");
    /* covariants: H and G of a cubic satisfy the syzygy G^2 = a3 H^3 + a0 R^2 with
     * x0^2 = 4 w^3 - 27 disc  (H = 3 (b^2-3ac)...): check via the second-level identity */
    check_eq("With[{c = GeneralisedGoursat`GoursatCubicCovariants[t^3 - 1, t]}, c]",
             "{9 t, -27 - 27 t^3}");
    check_eq("With[{c = GeneralisedGoursat`GoursatQuarticCovariants[t^4 - 1, t]}, Expand[c[[1]]]]",
             "-t^2");
    /* the involutions of y^2 = (t^2-1)(t^2-4): t -> -t, 2/t, -2/t */
    check_eq("Sort[GeneralisedGoursat`GoursatInvolutions[(t^2 - 1)(t^2 - 4), t]]",
             "{{0, 1, 0}, {1, 0, -2}, {1, 0, 2}}");
    /* Goursat's F0 is a projection: F0[F0] == F0, F0[F - F0] == 0 (irreducible resolvent) */
    run("gg$F0 = GeneralisedGoursat`GoursatF0[1/(t - 2), t^4 + t + 1, t]");
    check_eq("Together[GeneralisedGoursat`GoursatF0[gg$F0, t^4 + t + 1, t] - gg$F0]", "0");
    check_eq("GeneralisedGoursat`GoursatF0[Together[1/(t - 2) - gg$F0], t^4 + t + 1, t]", "0");
    /* verified rational integration over an algebraic-number field */
    check_eq("With[{P = GeneralisedGoursat`GoursatRationalIntegrate[1/(m^2 - Sqrt[2]), m]},"
             " PossibleZeroQ[D[P, m] - 1/(m^2 - Sqrt[2])]]", "True");
}

static void test_hermite(void) {
    /* an exact differential reduces to zero: F = d(A y^(n-k)) */
    check_eq("Rest[GeneralisedGoursat`GoursatHermite[3 t^4 - 10 t^2 + 4, (t^2-1)(t^2-4), t, 2, 1]]",
             "{0, 0, 1}");
    check_eq("GeneralisedGoursat`GoursatHermite[3 t^4 - 10 t^2 + 4, (t^2-1)(t^2-4), t, 2, 1][[1]]",
             "t");
    check_eq("GeneralisedGoursat`GoursatHermite[t (2 t^3 - 1), t^3 - 1, t, 3, 1][[1]]", "1/2 t^2");
    /* poles at branch points are removed entirely; a pole elsewhere stays simple */
    check_eq("GeneralisedGoursat`GoursatHermite[1/(t - 1)^2, t^3 - 1, t, 3, 1][[3]]", "0");
    check_eq("GeneralisedGoursat`GoursatHermite[1/(t + 3)^2, t^3 - 1, t, 3, 1][[4]]", "3 + t");
}

static void test_classify(void) {
    /* y^2 = cubic: dt/y first kind (not exact, no residues) */
    check_eq("GeneralisedGoursat`GoursatClassify[1, 0, t^3 + 1, t, 2, 1]", "\"second-kind\"");
    /* y^3 = t^3 - 1: dt/y has poles at the three points over infinity */
    check_eq("GeneralisedGoursat`GoursatClassify[1, 0, t^3 - 1, t, 3, 1]", "\"third-kind\"");
    /* t dt/y on y^3 = t^3 - 1: second kind */
    check_eq("GeneralisedGoursat`GoursatClassify[t, 0, t^3 - 1, t, 3, 1]", "\"second-kind\"");
    /* simple poles at non-branch points */
    check_eq("GeneralisedGoursat`GoursatClassify[0, 1, t^3 - 1, t, 3, 1]", "\"third-kind\"");
    check_eq("GeneralisedGoursat`GoursatClassify[0, 0, t^3 - 1, t, 3, 1]", "\"zero\"");
}

/* The paper's "Sample results" table (section Implementation). */
static void test_sample_results(void) {
    reduce_residual("t", "(t^2-1)(t^2-4)", "1/2", "elementary", "0");
    reduce_residual("3 t^4 - 10 t^2 + 4", "(t^2-1)(t^2-4)", "1/2", "elementary", "0");
    reduce("t/(t^3 + 8)", "t^3 - 1", "1/2", "elementary");
    reduce("1/t", "t^3 - 1", "1/2", "elementary");
    reduce_residual("t", "t^3 + 1", "1/2", "non-elementary", "t");
    reduce_residual("1", "t^4 + 1", "1/2", "non-elementary", "1");
    reduce("1", "t^3 - 1", "1/3", "elementary");
    reduce_residual("t", "t^3 - 1", "1/3", "non-elementary", "t");
    reduce_residual("1", "t^2 - 1", "1/3", "non-elementary", "1");
    reduce("t (2 t^3 - 1)", "t^3 - 1", "1/3", "elementary");
    check_eq("GeneralisedGoursat`GoursatReduce[t (2 t^3 - 1), t^3 - 1, t, 1/3][\"Antiderivative\"]",
             "1/2 t^2 y^2");
    reduce("1", "t^3 + t", "1/3", "elementary");
    reduce("1 + 5 t^2 - 7 t/(t^3 + 1)", "t^3 - 1", "1/3", "elementary");
    reduce("1", "t^3 + t + 1", "1/3", "undecided");
    /* second level: the residual is a square-root integral on 4 w^3 - 27 disc */
    reduce("(t^6 - 2 t^3 + 4)/((t^3 - 1) (t^3 - 4))", "t^3 - 2", "2/3", "elementary");
    reduce("t", "t^3 - 1", "2/3", "elementary");
    reduce_residual("1", "t^3 - 1", "2/3", "non-elementary", "1");
}

/* Chebyshev: Int t^m (t^n - 1)^(-p) dt is elementary iff (m+1)/n or
 * (m+1)/n - p is an integer -- independent ground truth for every verdict. */
static void test_chebyshev(void) {
    static const int ns[] = { 3, 3, 2, 2, 3, 4 };
    static const char* ps[] = { "1/3", "2/3", "1/3", "2/3", "1/2", "1/2" };
    static const int pnum[] = { 1, 2, 1, 2, 1, 1 };
    static const int pden[] = { 3, 3, 3, 3, 2, 2 };
    for (int c = 0; c < 6; c++) {
        for (int m = -5; m <= 7; m++) {
            /* (m+1)/n integer, or (m+1)/n - p integer:  (m+1) pden - n pnum  = 0 mod n pden */
            int n = ns[c];
            bool a = ((m + 1) % n) == 0;
            int num = (m + 1) * pden[c] - n * pnum[c];
            bool b = (num % (n * pden[c])) == 0;
            char F[32], R[32];
            snprintf(F, sizeof(F), "t^(%d)", m);
            snprintf(R, sizeof(R), "t^%d - 1", n);
            reduce(F, R, ps[c], (a || b) ? "elementary" : "non-elementary");
        }
    }
}

/* test_goursat.py: the papers' examples and the review's counterexamples. */
static void test_reference_cases(void) {
    reduce("(t^3 - 4)/(t^3 + 8)", "t^3 - 1", "1/2", "elementary");
    reduce("t^2/(t^3 + 8)", "t^3 - 1", "1/2", "elementary");
    reduce("(t + 1)^2/((t + 1)^3 + 2)", "(t + 1)^3 - 2", "1/2", "elementary");
    reduce("t^2/(t^3 + 5)", "t^3 - 2", "1/2", "elementary");
    reduce("t/(t^3 + 2)", "t^4 - t", "1/2", "elementary");
    reduce("1", "t^4 - t", "1/2", "non-elementary");
    reduce("(t - 1)/(t + 2)", "t^3 - 1", "1/2", "elementary");
    reduce("(t - 1)/(t + 2) + t^2/(t^3 + 8) + 1/t", "t^3 - 1", "1/2", "elementary");
    reduce("t^2", "t^4 - 1", "1/2", "non-elementary");
    reduce("1/(t^4 + 3)", "t^4 - 1", "1/2", "undecided");
    reduce("(t^2 - 1)/(t^2 + 1)", "t^4 + 1", "1/2", "elementary");
    reduce("2 t^3 - 1", "t^3 - 1", "2/3", "elementary");
    reduce("(2 t + 5)/(3 t^2 - 12 t + 13)", "(t - 1)(t - 2)(t - 3)", "1/3", "elementary");
    reduce("1", "t^3 + t + 1", "1/2", "non-elementary");
    reduce("(t^3 + 1)/(t^3 - 1)", "t^3 - 1", "2/3", "elementary");
    reduce("1", "(t - 1)(t - 2)(t - 3)", "1/3", "elementary");
    reduce("t", "(t - 1)(t - 2)(t - 3)", "2/3", "non-elementary");
    reduce("1", "t^2 + t + 1", "2/3", "non-elementary");
}

/* The irreducible-resolvent case, which goursat.py leaves unevaluated:
 * carried out over the cubic field (CubicField.m). */
static void test_cubic_field(void) {
    run("gg$Fc = Together[1/(t - 2) - GeneralisedGoursat`GoursatF0[1/(t - 2), t^4 + t + 1, t]]");
    run("gg$rc = GeneralisedGoursat`GoursatReduce[gg$Fc, t^4 + t + 1, t, 1/2]");
    /* Goursat's criterion is decided over Q (the trace): elementary */
    check_eq("gg$rc[\"Status\"]", "\"elementary\"");
    /* the explicit reduction over the cubic field is returned only verified;
     * otherwise (budget, or no verifiable form) it stays goursat.py's
     * unevaluated integral -- never an unverified closed form */
    check_eq("If[FreeQ[gg$rc[\"Antiderivative\"], GeneralisedGoursat`Private`ggIntegral],"
             " GeneralisedGoursat`GoursatVerify[gg$rc, gg$Fc, t], True]", "True");
    /* j = 0 and an irreducible resolvent (R = t^3 + 2, stress_11
     * sqrt-nonelementary #10): the piece over Q(Root[2 + #^3 &, 1]) is
     * computed.  The descent's invariance test compared field elements that
     * carried Root[..]^5, which the canonical form declined to reduce, so the
     * piece failed with "descend: not invariant" and the certified partial
     * answer carried an unevaluated integral */
    run("gg$Fn = (5616 - 26880 t + 27504 t^2 + 2952 t^3 - 10200 t^4 + 1152 t^5 + 72 t^6 - 1080 t^7"
        " - 225 t^8)/(2064 - 3200 t + 2064 t^3 - 1400 t^4 + 516 t^6 + 100 t^7)");
    reduce("gg$Fn", "t^3 + 2", "1/2", "non-elementary");
    check_eq("FreeQ[GeneralisedGoursat`GoursatReduce[gg$Fn, t^3 + 2, t, 1/2][\"Antiderivative\"],"
             " GeneralisedGoursat`Private`ggIntegral]", "True");
    /* tidy rebuilds the outer RootSum over the cubic's roots with its bound
     * variable intact.  It used With to put the tidied body back, and With
     * renames a binder of its body (which holds the node itself) that the
     * injected body mentions: Function[{v$1}, b(v)] came back, the outer sum
     * collapsed, and the reduction of t/(1 + t^2) on t^3 - t + 1 did not verify */
    check_eq("Module[{v, e, r}, e = RootSum @@ {#1^3 - #1 + 1 &, Function @@ {{v},"
             " RootSum[#1^2 + v &, Log[1/(GeneralisedGoursat`y (t - v)) - #1] &]/2}};"
             " r = GeneralisedGoursat`Private`tidyArgs[e, t^3 - t + 1, t, GeneralisedGoursat`y, 2];"
             " {r =!= e, MatchQ[r, RootSum[_, Function[{w_}, b_] /; !FreeQ[b, w]]]}]",
             "{True, True}");
    /* Over Q(theta) (theta = Root[res, 1]) the piece is a formula in theta read
     * at all three conjugates: ratInt takes the RootSum over the rational norm
     * first (a polynomial identity in theta, decided by one power-sum check).
     * The rational integrator's form, normalised for the embedding theta1, made
     * the conjugate check run past its 60 s budget and fail, and both cases
     * below ended UNEVAL (stress_7 sqrt-klein #17, stress_2026 sqrt-mixed #8;
     * now 7 CPU s each, verified) */
    run("gg$Fk = (1557 t^12 - 20892 t^11 + 127761 t^10 - 505578 t^9 + 1487070 t^8 - 3338604 t^7"
        " + 5550174 t^6 - 6236712 t^5 + 3716937 t^4 + 3418200 t^3 - 10920279 t^2 + 9520962 t"
        " - 2807508)/(692 t^11 - 8676 t^10 + 49280 t^9 - 188040 t^8 + 555768 t^7 - 1259040 t^6"
        " + 2203584 t^5 - 2973240 t^4 + 2910660 t^3 - 1516204 t^2 + 47376 t + 182480)");
    run("gg$rk = GeneralisedGoursat`GoursatReduce[gg$Fk, t^3 - 3 t^2 + 3 t + 1, t, 1/2]");
    check_eq("{gg$rk[\"Status\"], FreeQ[gg$rk[\"Antiderivative\"], GeneralisedGoursat`Private`ggIntegral],"
             " GeneralisedGoursat`GoursatVerify[gg$rk, gg$Fk, t]}", "{\"elementary\", True, True}");
    run("gg$Fm = (-359 t^11 + 4290 t^10 - 25382 t^9 + 105132 t^8 - 323406 t^7 + 740292 t^6"
        " - 1281696 t^5 + 1567188 t^4 - 1089567 t^3 + 403858 t^2 - 115806 t + 24688)/(346 t^11"
        " - 4338 t^10 + 24640 t^9 - 94020 t^8 + 277884 t^7 - 629520 t^6 + 1101792 t^5 - 1486620 t^4"
        " + 1455330 t^3 - 758102 t^2 + 23688 t + 91240)");
    run("gg$rm = GeneralisedGoursat`GoursatReduce[gg$Fm, t^3 - 3 t^2 + 3 t + 1, t, 1/2]");
    check_eq("{gg$rm[\"Status\"], FreeQ[gg$rm[\"Antiderivative\"], GeneralisedGoursat`Private`ggIntegral],"
             " GeneralisedGoursat`GoursatVerify[gg$rm, gg$Fm, t]}", "{\"elementary\", True, True}");
    /* A residue factor of degree >= 3 takes the RootSum route first, whatever
     * the CPU budget does (residueFieldSmallQ).  stress_11 cbrt-second-level #14:
     * a first-level rational integrand with the irreducible sextic residue
     * factor 531461 m^6 - 516521772 m^4 + ... ; the system integrator's
     * Cardano radicals (2^(1/3), 5^(1/3), Sqrt[531461], 6th roots) went into the
     * second-level tidy and its extension gcds ran past 120 s whenever the
     * integrator finished inside its 4 s budget, so the verdict depended on the
     * machine's load.  Now 1 CPU s, at any $ModuleNumber. */
    run("gg$F14 = (-600372892610552889 t^24 + 324215088136827601860 t^21 - 33265950477748493501016 t^18"
        " + 1938215034394864620920928 t^15 - 104661882848463774606384192 t^12 + 5651835040295425234605426048 t^9"
        " - 282862239805522194154775104896 t^6 + 8038884351177462298963104610560 t^3"
        " - 43408137670593444477287793563904)/(48029605467340805320 t^24 - 275693577673772101186328256 t^21"
        " + 111660660805082155017265589760 t^18 - 17486002003779021124624267651968 t^15"
        " + 1329532733714256289891228389413760 t^12 - 50989181843019625599404364473138688 t^9"
        " + 949456851822618648712490276602306560 t^6 - 6835797803298065274634545475458379776 t^3"
        " + 3472634677633629959727323873003520)");
    check_eq("Module[{r = Internal`CPUTimeConstrained[GeneralisedGoursat`GoursatReduce[gg$F14, t^3 - 54, t, 2/3], 60, $Failed]},"
             " {r[\"Status\"], FreeQ[r[\"Antiderivative\"], GeneralisedGoursat`Private`ggIntegral],"
             " GeneralisedGoursat`GoursatVerify[r, gg$F14, t]}]", "{\"elementary\", True, True}");
    check_eq("{GeneralisedGoursat`Private`residueFieldSmallQ[(1 + m)/(m^2 + 3), m],"
             " GeneralisedGoursat`Private`residueFieldSmallQ[1/((m^2 + 1) (m^2 - 2)), m],"
             " GeneralisedGoursat`Private`residueFieldSmallQ[1/(m^3 + 2), m],"
             " GeneralisedGoursat`Private`residueFieldSmallQ[1/(m^4 + 2 m^2 + 3), m]}",
             "{True, True, False, False}");
    /* the V4-invariant part of 1/(t-2) is of the third kind: undecided */
    check_eq("GeneralisedGoursat`GoursatReduce[1/(t - 2), t^4 + t + 1, t, 1/2][\"Status\"]",
             "\"undecided\"");
}

static void test_verifier_rejects(void) {
    /* the verifier must say False for a wrong antiderivative */
    run("gg$r = GeneralisedGoursat`GoursatReduce[t, (t^2-1)(t^2-4), t, 1/2]");
    check_eq("GeneralisedGoursat`GoursatVerify[gg$r, t, t]", "True");
    check_eq("GeneralisedGoursat`GoursatVerify[Append[gg$r, \"Antiderivative\" -> 2 gg$r[\"Antiderivative\"]], t, t]",
             "False");
    check_eq("GeneralisedGoursat`GoursatVerify[Append[gg$r, \"Antiderivative\" -> gg$r[\"Antiderivative\"] + Log[t]], t, t]",
             "False");
    run("gg$r = GeneralisedGoursat`GoursatReduce[t/(t^3 + 8), t^3 - 1, t, 1/2]");
    check_eq("GeneralisedGoursat`GoursatVerify[gg$r, t/(t^3 + 8), t]", "True");
    check_eq("GeneralisedGoursat`GoursatVerify[Append[gg$r, \"Antiderivative\" -> 3 gg$r[\"Antiderivative\"]], t/(t^3 + 8), t]",
             "False");
    check_eq("GeneralisedGoursat`GoursatVerify[Append[gg$r, \"Residual\" -> 1], t/(t^3 + 8), t]", "False");
}

/* The front end: any element of Q(t, R^(1/n)), split into eigencomponents. */
static void test_front_end(void) {
    algebraic("(t^2 - 1)/((t^2 + 1) Sqrt[t^4 + 1])", "elementary");
    algebraic("Sqrt[t^4 + 1]/t", "elementary");
    algebraic("1/Sqrt[1 - t^4]", "non-elementary");
    algebraic("1/(t^3 - 1)^(1/3) + t^2", "elementary");
    algebraic("(t^3 + 1)^(2/3)", "elementary");
    algebraic("(t^3 + 1)^(1/3)", "non-elementary");
    algebraic("1/(t (t^2 - 1)^(1/3))", "elementary");
    /* fourth roots (welz_cases.py) and y^2 = Sqrt[R] inside a fourth-root integrand */
    algebraic("((-1 + t) (-3 + 2 t^4)^(1/4))/t^2", "elementary");
    algebraic("(t^4 (-1 + 2 t^4)^(3/4))/(2 + t^4)", "elementary");
    algebraic("1/(t^3 (1 + 2 t^3)^(1/3) (2 + t^6))", "elementary");
    /* Chebyshev's torsion example and the second-level literature case */
    algebraic("t/Sqrt[t^4 + 10 t^2 - 96 t - 71]", "elementary");
    algebraic("(t^6 - 2 t^3 + 4)/((t^3 - 4) (t^3 - 2)^(2/3) (t^3 - 1))", "elementary");
    /* pseudo-elliptic integrands with algebraic coefficients (goursat_examples*.wl) */
    algebraic("(t/(t^2 + 3 - 2 Sqrt[2]))/Sqrt[t^3 + t]", "elementary");
    algebraic("((t - I)/(t + I))/Sqrt[t^4 + 1]", "elementary");
    algebraic("((t + 3 I)^(-1))/(t^2 - 3)^(1/3)", "elementary");
}

/* The package's domain is Q(t, R^(1/n)): an integrand with any other function
 * of t declines.  f[t]/(1 + t^2) was integrated as if f were a constant
 * (a RootSum of f[#] Log[t - #]); the same gate covers a call under the
 * radical's field. */
static void test_domain_gate(void) {
    declines("f[t]/(1 + t^2)");
    declines("f[t]/Sqrt[t^3 + 1]");
    declines("Sin[t]/(1 + t^2)");
    declines("E^t/(1 + t)");
    declines("t^a/Sqrt[t^3 + 1]");
    /* an x-free call is a constant of the field */
    ok("g[a]/(t^3 - 1)^(1/3)");
}

static void test_integrate_method(void) {
    ok("t/Sqrt[(t^2-1)(t^2-4)]");
    ok("1/(t^3-1)^(1/3)");
    ok("t/((t^3 + 8) Sqrt[t^3 - 1])");
    ok("(t^2 - 1)/((t^2 + 1) Sqrt[t^4 + 1])");
    ok("t (2 t^3 - 1)/(t^3 - 1)^(1/3)");
    ok("1/(t^4 - 1)^(1/4)");
}

/* Integrate[f, t, Method -> "GeneralisedGoursat"] is p + Inactive[Integrate][g, t]
 * with D[p, t] + g == f, no special function, within a second. */
static void partial_inactive(const char* f) {
    char buf[2048];
    snprintf(buf, sizeof(buf),
             "Module[{tr = Timing[Integrate[%s, t, Method -> \"GeneralisedGoursat\"]]},"
             " {MatchQ[tr[[2]], p_ + Inactive[Integrate][g_, t] /; PossibleZeroQ[D[p, t] + g - (%s)]],"
             "  FreeQ[tr[[2]], EllipticF | EllipticE | EllipticPi | Hypergeometric2F1 | AppellF1],"
             "  tr[[1]] < 1}]", f, f);
    check_eq(buf, "{True, True, True}");
}

static void test_integrate_partial(void) {
    /* certified non-elementary with an elementary part: the method symbol returns
     * {"not elementary", partial, residual} ... */
    check_eq("Integrate`GeneralisedGoursat[(3 t^4 - 10 t^2 + 5)/Sqrt[(t^2-1)(t^2-4)], t]",
             "{\"not elementary\", t Sqrt[4 - 5 t^2 + t^4], 1/Sqrt[4 - 5 t^2 + t^4]}");
    /* ... and Integrate returns partial + Inactive[Integrate][residual]: an
     * explicit Method runs that method alone, so the certified non-elementary
     * remainder is NOT handed to the rest of the cascade (1/(x^3 Sqrt[x^3 - 1])
     * came back with an EllipticF term, after 0.37 s, where the method's own
     * answer takes 10 ms) */
    partial_inactive("(t^3 + 3)/Sqrt[t^4 + 1]");
    partial_inactive("1/(t^3 Sqrt[t^3 - 1])");
    /* nothing elementary to return: unevaluated */
    declines("1/Sqrt[t^3 + t + 1]");
    declines("1/(t^3 + t + 1)^(1/3)");       /* undecided */
    declines("Sin[t]");                        /* out of shape */
    declines("1/(t^5 + 1)^(1/3)");             /* genus > 1 */
    /* the method symbol answers in the package's own protocol */
    check_eq("Integrate`GeneralisedGoursat[t/(t^3 - 1)^(1/3), t]",
             "{\"not elementary\", 0, t/(-1 + t^3)^(1/3)}");
    check_eq("Integrate`GeneralisedGoursat[Sin[t], t]", "$Failed");
}

/* ------------------------------------------------------------------ */
/* Parity with GoursatAlgebraic: parametric radicands and the cube-root   */
/* third-kind cases (2026-11-27).                                        */
/* ------------------------------------------------------------------ */

/* Integrate`GeneralisedGoursat[f, t] closes within `secs` CPU seconds (Timing, not AbsoluteTiming: wall time balloons on a loaded machine) and its
 * answer differentiates back by PossibleZeroQ -- with every parameter left
 * symbolic (the answer is an identity in k, not a value at a sample k). */
static void ok_within(const char* f, int secs) {
    char buf[4096];
    snprintf(buf, sizeof(buf),
             "Module[{tr = Timing[Integrate`GeneralisedGoursat[%s, t]]},"
             " {FreeQ[tr[[2]], Integrate | $Failed | List], tr[[1]] < %d,"
             "  TrueQ[PossibleZeroQ[D[tr[[2]], t] - (%s)]]}]", f, secs, f);
    check_eq(buf, "{True, True, True}");
}

/* ... declines ($Failed: undecided, never a certificate) within `secs` seconds. */
static void declines_within(const char* f, int secs) {
    char buf[2048];
    snprintf(buf, sizeof(buf),
             "Module[{tr = Timing[Integrate`GeneralisedGoursat[%s, t]]},"
             " {tr[[2]], tr[[1]] < %d}]", f, secs);
    check_eq(buf, "{$Failed, True}");
}

static void test_parametric(void) {
    /* the third-kind k-family of the GoursatAlgebraic suite, k symbolic: the
     * descent runs over Q(k)(Sqrt[-3]) (Hessian roots (1 -+ I Sqrt[3])/(2k - 1
     * -+ I Sqrt[3])); was unevaluated after the 30 s budget */
    ok_within("(2 - (k+1) t)/((1 - (k+1) t) (t (1-t)(1-k t))^(1/3))", 20);
    /* p = 2/3 member (the C method declines it) */
    ok_within("(1 - k t)/((1 + (k - 2) t) (t (1 - t) (1 - k t))^(2/3))", 20);
    /* parametric radicands of the order-3, Klein and pseudo-elliptic shapes */
    ok_within("1/(t^3 - a)^(1/3)", 10);
    ok_within("1/(t (t^3 - a)^(2/3))", 10);
    ok_within("1/(t^4 - a)^(1/4)", 10);
    ok_within("t/Sqrt[(t^2 - a^2)(t^2 - b^2)]", 10);
    ok_within("(t^2 - a b)/(t Sqrt[(t^2 - a^2)(t^2 - b^2)])", 10);
    ok_within("(t - c)/((t + 2 c) Sqrt[t^3 - c^3])", 10);
    /* generic a: the residue divisor is not torsion -- undecided */
    declines_within("1/((t - a) Sqrt[t^3 - t])", 10);
}

static void test_thirdkind_cbrt(void) {
    /* numeric members of the k-family (GoursatAlgebraic: 0.1 s each) */
    ok_within("(2 - 3 t)/((1 - 3 t) (t (1 - t) (1 - 2 t))^(1/3))", 10);
    ok_within("(2 - 4 t)/((1 - 4 t) (t (1 - t) (1 - 3 t))^(1/3))", 10);
    /* non-elementary (Trager certifies both): the reduction ends undecided at
     * a third-kind residual, so the pieces are never integrated (was 24-28 s
     * and 7-9 s) */
    declines_within("(2 + t)/((1 + t + t^2) (2 + t^3)^(1/3))", 5);
    declines_within("(1 - t^3)^(1/3)/(2 + t)", 5);
    /* the second-level chain stops when the next level's integrand is no
     * smaller than this level's (was 30 s, the stage budget) */
    declines_within("(2 - (k+1) t)/((1 - (k+1) t) (t (1-t)(1-k t))^(2/3))", 10);
}

static void test_verifier_rootsum_denominator(void) {
    /* a RootSum whose summand has the root in its denominator (the rational
     * integrator's Log[u - #]/(1029 #)): the exact verifier reads the summand
     * modulo the defining polynomial; it used to put a non-polynomial into
     * CoefficientList and reject a correct antiderivative */
    check_eq("Module[{u, p, rho}, rho = u (49 - 196 I Sqrt[3])/(-429 + 540 I Sqrt[3] + 343 u^3);"
             " p = (49 - 196 I Sqrt[3]) RootSum[-429 + 540 I Sqrt[3] + 343 #1^3 &, Log[u - #1]/(1029 #1) &];"
             " {GeneralisedGoursat`Private`derivZeroQ[p, -rho, u, GeneralisedGoursat`Private`ggY, 1, 1],"
             "  GeneralisedGoursat`Private`derivZeroQ[2 p, -rho, u, GeneralisedGoursat`Private`ggY, 1, 1]}]",
             "{True, False}");
    /* ... and with the root also in a sum in the denominator (z^3/(3 z^5)): the
     * rationality test read a replaced Power[den, -1] without descending into
     * den, called the summand irrational, and fell back to a minute-long
     * PossibleZeroQ (cbrt-symmetric #15 of stress_7) */
    check_eq("Module[{u, p}, p = RootSum[#1^3 - 2 &, (#1^3 Log[u - #1])/(3 #1^5 + #1^2 - #1^2) &];"
             " {GeneralisedGoursat`Private`ratInQ[z^3/(a z^2 + b z^5), z],"
             "  GeneralisedGoursat`Private`derivZeroQ[p, -1/(u^3 - 2), u, GeneralisedGoursat`Private`ggY, 1, 1],"
             "  GeneralisedGoursat`Private`derivZeroQ[2 p, -1/(u^3 - 2), u, GeneralisedGoursat`Private`ggY, 1, 1]}]",
             "{True, True, False}");
}

static void test_normalize_adjugate(void) {
    /* y in a denominator is inverted in Q(t)[y]/(y^n - R) by the adjugate of
     * the multiplication matrix (Cramer), n = 3 and the cofactor path n = 4 */
    check_eq("With[{c = GeneralisedGoursat`GoursatNormalize[1/(1 + t y + y^3), t^4 + 3, t, y, 4]},"
             " {FreeQ[Denominator[Together[c]], y],"
             "  GeneralisedGoursat`GoursatNormalize[c (1 + t y + y^3), t^4 + 3, t, y, 4]}]",
             "{True, 1}");
    /* a back-substituted second-level logarithm argument over
     * Q(Sqrt[3], Sqrt[707], 22^(1/3)) (stress_2026 cbrt-second-level #20):
     * LinearSolve's elimination took 30-47 s on it */
    check_eq("Module[{a, c}, a = (162 Sqrt[707] - 9 22^(1/3) Sqrt[707] - 22^(2/3) Sqrt[707]"
             " + (707 (-108 + 54 t^3))/((2 + t^3) (9 - (18 t y)/(2 + t^3))))/"
             "(Sqrt[707] (-9 Sqrt[3] 22^(1/3) + Sqrt[3] 22^(2/3)));"
             " c = Internal`CPUTimeConstrained[GeneralisedGoursat`GoursatNormalize[a, t^3 + 2, t, y, 3], 20, $Failed];"
             " {c =!= $Failed, FreeQ[Denominator[Together[c]], y],"
             "  PossibleZeroQ[(c - a) /. y -> (t^3 + 2)^(1/3)]}]",
             "{True, True, True}");
}

static void test_integral_cubic_generator(void) {
    /* the cubic indexing the involutions is monic over Z: th -> th/d */
    check_eq("Module[{th}, With[{r = GeneralisedGoursat`Private`involutionFamily[2 t^3 - 6 t^2 + 6 t - 1, t, th][[1]]},"
             " {Coefficient[r, th, 3], AllTrue[CoefficientList[r, th], IntegerQ]}]]", "{1, True}");
    /* so the field arithmetic over Q(Root[res, 1]) is the core's canonical form:
     * the cubic-field piece of stress_2026 sqrt-order3 #21 took 25 s through
     * Together over Root[-1/2 + 3 # - 3 #^2 + #^3 &, 1] and ran out of its 10 s
     * budget, leaving an unevaluated integral (UNEVAL) */
    run("gg$Fo = (-560 + 1876 t - 1947 t^2 - 487 t^3 + 3485 t^4 - 3957 t^5 + 2287 t^6 - 713 t^7 + 96 t^8)/"
        "(1475 - 9135 t + 24778 t^2 - 38702 t^3 + 37935 t^4 - 23803 t^5 + 9296 t^6 - 2016 t^7 + 172 t^8)");
    run("gg$ro = GeneralisedGoursat`GoursatReduce[gg$Fo, 2 t^3 - 6 t^2 + 6 t - 1, t, 1/2]");
    check_eq("{gg$ro[\"Status\"], FreeQ[gg$ro[\"Antiderivative\"], GeneralisedGoursat`Private`ggIntegral],"
             " GeneralisedGoursat`GoursatVerify[gg$ro, gg$Fo, t]}", "{\"elementary\", True, True}");
}

static void test_algnorm_primitive(void) {
    /* the norm over Q of a polynomial over Q(Sqrt[2], Sqrt[3]) by one resultant
     * over a primitive element: degree 8 * 4 = 32, divisible by B.  Eliminating
     * Sqrt[2], Sqrt[3], Sqrt[6] one at a time ran past 300 s (stress_11
     * sqrt-nonelementary #22) */
    check_eq("Module[{B = 65841313 + 27392960 Sqrt[3] - 30148200 Sqrt[2] m - 30553664 Sqrt[6] m"
             " + 42155728 m^2 + 11291580 Sqrt[3] m^2 - 3620160 Sqrt[2] m^3 - 5473608 Sqrt[6] m^3"
             " + 2707986 m^4 + 504480 Sqrt[3] m^4 - 60840 Sqrt[2] m^5 - 156672 Sqrt[6] m^5 + 45040 m^6"
             " + 3380 Sqrt[3] m^6 - 1352 Sqrt[6] m^7 + 169 m^8},"
             " Internal`CPUTimeConstrained[Module[{n = GeneralisedGoursat`Private`algNorm[B, m]},"
             " {Exponent[n, m], FreeQ[n, Power[_?NumericQ, _Rational]],"
             "  Exponent[PolynomialGCD[n, B, Extension -> Automatic], m]}], 10, $Failed]]",
             "{32, True, 8}");
    /* ... with I among the generators */
    check_eq("Module[{B = m^2 + I 2^(1/3) m + 3}, Module[{n = GeneralisedGoursat`Private`algNorm[B, m]},"
             " {Exponent[n, m], FreeQ[n, Complex | Power[_?NumericQ, _Rational]],"
             "  Exponent[PolynomialGCD[n, B, Extension -> Automatic], m]}]]",
             "{12, True, 2}");
}

/* Integrate once, closed and verified: FreeQ[F, Integrate] && PossibleZeroQ[D[F, t] - f]. */
static void goursat_ok(const char* f) {
    char buf[4096];
    snprintf(buf, sizeof(buf),
             "Module[{f = %s, F}, F = Integrate[f, t, Method -> \"GeneralisedGoursat\"];"
             " FreeQ[F, Integrate] && PossibleZeroQ[D[F, t] - f] &&"
             " FreeQ[F, s_Symbol /; StringContainsQ[Context[s], \"Private`\"]]]", f);
    check_eq(buf, "True");
}

/* The eleven cases benchmark 265 scored WRONG at v0.7026: correct answers
 * (|D[F, t] - f| < 10^-40 at real and complex points) whose outer RootSum over
 * a cubic field's conjugates, RootSum[p, Function[{v}, ...]], made
 * PossibleZeroQ sample the bound v as a free variable and read False.  The
 * benchmark's adapter also rejects any answer carrying a package-private
 * symbol, and v was GeneralisedGoursat`Private`v$nnn: the answer must be
 * verified AND free of private symbols (publicBinders renames the binder). */
static void test_benchmark265_cubic_field_verified(void) {
    /* the renamed binder never captures a symbol of the answer, and avoids one
     * the user has given a value */
    check_eq("Module[{F = Block[{}, Global`v = 7; Integrate[(-8 + 16*t + 24*t^2 + 10*t^3 + t^4)/"
             "(Sqrt[10 + 12*t + 6*t^2 + t^3]*(64 + 112*t + 72*t^2 + 16*t^3 + t^4)), t,"
             " Method -> \"GeneralisedGoursat\"]]}, Clear[Global`v];"
             " Cases[F, Function[{p_}, _] :> SymbolName[Unevaluated[p]], {0, Infinity}]]", "{\"w\"}");
    /* G-unit-cubic-field-000 */
    goursat_ok("(-99 - 240*t - 120*t^2 + 244*t^3 + 160*t^4)/(Sqrt[1 + t + t^4]*(584 + 508*t - 1216*t^2 - 608*t^3 + 508*t^4))");
    /* G-ex-examples-024: the same integrand, from the examples corpus */
    goursat_ok("(-99 - 240*t - 120*t^2 + 244*t^3 + 160*t^4)/(Sqrt[1 + t + t^4]*(584 + 508*t - 1216*t^2 - 608*t^3 + 508*t^4))");
    /* G-s2026-sqrt-klein-019 */
    goursat_ok("(-87 + 102*t - 36*t^2 - 6*t^3 + 3*t^4)/(Sqrt[1 + 3*t - 3*t^2 + t^3]*(50 + 8*t - 36*t^2 + 8*t^3 + 2*t^4))");
    /* G-s2026-sqrt-mixed-008 */
    goursat_ok("(24688 - 115806*t + 403858*t^2 - 1089567*t^3 + 1567188*t^4 - 1281696*t^5 + 740292*t^6 - 323406*t^7 + 105132*t^8 - 25382*t^9 + 4290*t^10 - 359*t^11)/(Sqrt[1 + 3*t - 3*t^2 + t^3]*(91240 + 23688*t - 758102*t^2 + 1455330*t^3 - 1486620*t^4 + 1101792*t^5 - 629520*t^6 + 277884*t^7 - 94020*t^8 + 24640*t^9 - 4338*t^10 + 346*t^11))");
    /* G-s2026-sqrt-order3-021 */
    goursat_ok("(-560 + 1876*t - 1947*t^2 - 487*t^3 + 3485*t^4 - 3957*t^5 + 2287*t^6 - 713*t^7 + 96*t^8)/(Sqrt[-1 + 6*t - 6*t^2 + 2*t^3]*(1475 - 9135*t + 24778*t^2 - 38702*t^3 + 37935*t^4 - 23803*t^5 + 9296*t^6 - 2016*t^7 + 172*t^8))");
}

/* Benchmark 265's remaining cases, from the s7 and s11 stress corpora (the
 * same defect; run in the core suite to balance the split). */
static void test_benchmark265_stress_corpora(void) {
    /* G-s7-sqrt-klein-013 */
    goursat_ok("(-8 + 16*t + 24*t^2 + 10*t^3 + t^4)/(Sqrt[10 + 12*t + 6*t^2 + t^3]*(64 + 112*t + 72*t^2 + 16*t^3 + t^4))");
    /* G-s7-sqrt-klein-017 */
    goursat_ok("(-2807508 + 9520962*t - 10920279*t^2 + 3418200*t^3 + 3716937*t^4 - 6236712*t^5 + 5550174*t^6 - 3338604*t^7 + 1487070*t^8 - 505578*t^9 + 127761*t^10 - 20892*t^11 + 1557*t^12)/(Sqrt[1 + 3*t - 3*t^2 + t^3]*(182480 + 47376*t - 1516204*t^2 + 2910660*t^3 - 2973240*t^4 + 2203584*t^5 - 1259040*t^6 + 555768*t^7 - 188040*t^8 + 49280*t^9 - 8676*t^10 + 692*t^11))");
    /* G-s7-sqrt-order3-016 */
    goursat_ok("(-1713 - 57*t + 558*t^2 + 166*t^3 - 13*t^4 + 3*t^5)/(Sqrt[-6 + 6*t + 6*t^2 + 2*t^3]*(372 + 276*t - 312*t^2 - 280*t^3 - 60*t^4 + 4*t^5))");
    /* G-s7-sqrt-order3-023 */
    goursat_ok("(2796 + 12534*t + 14289*t^2 + 2893*t^3 - 4298*t^4 - 2483*t^5 - 316*t^6 - 28*t^7 - 25*t^8)/(Sqrt[1 - 3*t - 3*t^2 - t^3]*(2796*t + 5937*t^2 + 3041*t^3 - 1575*t^4 - 2024*t^5 - 497*t^6 + 93*t^7 + 41*t^8))");
    /* G-s11-sqrt-klein-011 */
    goursat_ok("(409 - 428*t - 168*t^2 - 148*t^3 + 530*t^4 - 324*t^5 + 64*t^6 + 4*t^7 - 3*t^8)/(Sqrt[1 + 3*t - 3*t^2 + t^3]*(100 + 316*t - 324*t^2 - 148*t^3 + 284*t^4 - 108*t^5 + 4*t^6 + 4*t^7))");
    /* G-s11-sqrt-order3-006 */
    goursat_ok("(162 - 108*t - 450*t^2 + 765*t^3 - 9*t^4 - 96*t^5 + 129*t^6 - 108*t^7 - 162*t^8 - 27*t^9 - 9*t^10)/(Sqrt[3 + t^3]*(96 - 264*t + 32*t^3 + 11*t^4 + 96*t^6 - 264*t^7 + 32*t^9 + 11*t^10))");
}

/* Built three times (tests/CMakeLists.txt), one topic per executable, so each
 * stays well inside test_utils.h's 120 s alarm under a loaded ctest (the
 * single suite took 80-110 s on a quiet machine):
 *   GG_SUITE 1  integrate_generalised_goursat_tests: reductions, verifier,
 *               front end, Method plumbing, and benchmark 265's s7/s11 cases;
 *   GG_SUITE 2  integrate_generalised_goursat_fields_tests: cubic and
 *               parametric constant fields, normal forms;
 *   GG_SUITE 3  integrate_generalised_goursat_bench265_tests: the binder
 *               renaming and benchmark 265's unit, examples and s2026 cases.
 * Without the macro every test runs. */
#ifndef GG_SUITE
#define GG_SUITE 0
#endif

int main(void) {
    symtab_init();
    core_init();
    /* load the package through its method symbol (the lazy loader under test) */
    run("Integrate`GeneralisedGoursat[1/Sqrt[t^3 - 1], t]");

    if (GG_SUITE == 0 || GG_SUITE == 1) {
        TEST(test_building_blocks);
        TEST(test_hermite);
        TEST(test_classify);
        TEST(test_sample_results);
        TEST(test_chebyshev);
        TEST(test_reference_cases);
        TEST(test_verifier_rejects);
        TEST(test_front_end);
        TEST(test_domain_gate);
        TEST(test_integrate_method);
        TEST(test_integrate_partial);
        TEST(test_thirdkind_cbrt);
        TEST(test_verifier_rootsum_denominator);
        TEST(test_algnorm_primitive);
        TEST(test_benchmark265_stress_corpora);
    }
    if (GG_SUITE == 0 || GG_SUITE == 2) {
        TEST(test_cubic_field);
        TEST(test_parametric);
        TEST(test_normalize_adjugate);
        TEST(test_integral_cubic_generator);
    }
    if (GG_SUITE == 0 || GG_SUITE == 3) {
        TEST(test_benchmark265_cubic_field_verified);
    }

    printf("All Integrate GeneralisedGoursat tests passed!\n");
    return 0;
}
