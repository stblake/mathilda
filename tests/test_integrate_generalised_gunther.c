/* test_integrate_generalised_gunther.c
 *
 * Unit tests for Integrate's Method -> "GeneralisedGunther": the .m package
 * src/internal/gunther/ (a port of the sympy reference gunther.py of Blake's
 * paper "Guenther's Method as an Algorithm", 2026).
 *
 * The tests follow the paper section by section: the setting (types,
 * normalisation, genus), the Hermite step, residues and the degree, the Pade
 * reconstruction (with the sets Z), the integer N (Riemann-Hurwitz for n >= 3,
 * torsion orders mod p for n = 2), Algorithm G (sums, algebraic residues),
 * genus one (Carlson's R_F), rational radicands, the comparison with Goursat
 * and the stress corpus's curated problems.  Each reduction is checked by its
 * data (N, deg u, g, the Hermite part) against the paper, and every
 * antiderivative by PossibleZeroQ[D[F, x] - f].  Negative cases must DECLINE:
 * the method never reports non-elementarity.  The full 333-problem corpus is
 * run by tools/gunther/gunther_stress.py.
 *
 * Built twice (tests/CMakeLists.txt, GU_SUITE 1 and 2) so that each suite stays
 * well inside the 60 s budget:
 *   GU_SUITE 1  integrate_generalised_gunther_tests: Sections 2-6, the Method
 *               plumbing and the presentation;
 *   GU_SUITE 2  integrate_generalised_gunther_fields_tests: parameters,
 *               number fields, rational radicands, genus one, n = 3..7, the
 *               curated corpus problems.
 * Without the macro every test runs.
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

/* GuntherReduce[f, r, n, m, x] finds pullbacks with fibre data {Ns, ds}
 * (printed lists) and its antiderivative verifies. */
static void reduce_ok(const char* f, const char* r, int n, int m, const char* Ns, const char* ds) {
    char buf[4096], want[512];
    snprintf(buf, sizeof(buf),
             "With[{g = GeneralisedGunther`GuntherReduce[%s, %s, %d, %d, x]},"
             " {g[\"Status\"], g[\"Fibres\"][[All, \"N\"]], g[\"Fibres\"][[All, \"d\"]],"
             "  GeneralisedGunther`GuntherVerify[(%s) (%s)^(-(%d)/%d), g[\"Antiderivative\"], x]}]",
             f, r, n, m, f, r, m, n);
    snprintf(want, sizeof(want), "{\"pullback\", %s, %s, True}", Ns, ds);
    check_eq(buf, want);
}

/* GuntherReduce's verdict is "no" (not a reduced sum of Guenther pullbacks) */
static void reduce_no(const char* f, const char* r, int n, int m) {
    char buf[4096];
    snprintf(buf, sizeof(buf), "GeneralisedGunther`GuntherReduce[%s, %s, %d, %d, x][\"Status\"]", f, r, n, m);
    check_eq(buf, "\"no\"");
}

/* Integrate[f, x, Method -> "GeneralisedGunther"] answers, the answer verifies
 * and has no RootSum left (the shared presentation found a real form). */
static void method_ok(const char* f) {
    char buf[4096];
    snprintf(buf, sizeof(buf),
             "With[{F = Integrate[%s, x, Method -> \"GeneralisedGunther\"]},"
             " {FreeQ[F, Integrate], GeneralisedGunther`GuntherVerify[%s, F, x]}]", f, f);
    check_eq(buf, "{True, True}");
}

static void method_real(const char* f) {
    char buf[4096];
    snprintf(buf, sizeof(buf),
             "With[{F = Integrate[%s, x, Method -> \"GeneralisedGunther\"]},"
             " {FreeQ[F, Integrate | RootSum | Complex], GeneralisedGunther`GuntherVerify[%s, F, x]}]", f, f);
    check_eq(buf, "{True, True}");
}

/* the method declines: Integrate stays unevaluated, the method symbol is $Failed */
static void method_declines(const char* f) {
    char buf[4096];
    snprintf(buf, sizeof(buf),
             "{Head[Integrate[%s, x, Method -> \"GeneralisedGunther\"]], Integrate`GeneralisedGunther[%s, x]}", f, f);
    check_eq(buf, "{Integrate, $Failed}");
}

/* ---- Section 2: setting, types, normalisation ------------------------------ */
static void test_setting(void) {
    /* n-th powers move into f, m normalised into (0, n) */
    check_eq("With[{g = GeneralisedGunther`GuntherReduce[x (3 - 2 x)/(x - 1)^2, x^3 - x + 1, 3, -1, x]},"
             " {g[\"Status\"], g[\"m\"]}]", "{\"pullback\", 2}");
    /* repeated factors in the radicand (curated problem 8, genus 4) */
    reduce_ok("-x (x - 1) (x + 1)^2 (x^2 - x + 4)/(x^5 + 2 x^4 - 2 x^3 - 2 x^2 + x + 1)",
              "x (x - 1)^2 (x + 1)^3", 5, 2, "{1}", "{5}");
    /* the front end splits K(x, R^(1/n)) into eigencomponents */
    method_ok("(x - 1)/((x + 2) Sqrt[x^3 - 1]) + x^2");
    method_ok("x/(x^3 + 8)/Sqrt[x^3 - 1] + D[x Sqrt[x^3 - 1], x]");
}

/* ---- Section 3: the Hermite step ------------------------------------------ */
static void test_hermite(void) {
    /* curated problem 7: a Hermite part and a logarithm, the Moebius step */
    check_eq("With[{g = GeneralisedGunther`GuntherReduce[x (3 - 2 x)/(x - 1)^2, x^3 - x + 1, 3, -1, x]},"
             " {g[\"G\"] =!= 0, g[\"Mobius\"] =!= None,"
             "  GeneralisedGunther`GuntherVerify[x (3 - 2 x) (x^3 - x + 1)^(1/3)/(x - 1)^2, g[\"Antiderivative\"], x]}]",
             "{True, True, True}");
    /* Hermite obstruction: Integral dx/((x + 1) (x^3 + 1)^(1/3)) (Chebyshev) */
    check_eq("With[{g = GeneralisedGunther`GuntherReduce[1/(x + 1), x^3 + 1, 3, 1, x]}, {g[\"Status\"], StringContainsQ[g[\"Reason\"], \"Hermite\"]}]",
             "{\"no\", True}");
    method_declines("1/((x + 1) (x^3 + 1)^(1/3))");
    /* an exact differential: omega1 = 0, the answer is G y^-m alone */
    method_ok("D[x/Sqrt[x^3 + x + 1], x]");
}

/* ---- Sections 4 and 5: residues, the degree, the Pade reconstruction ------ */
static void test_residues_pade(void) {
    /* the paper's example (1.1): q1 = x + 2, lambda = -4, N = 3, d0 = 1,
       u = -2/3 (x - 1)^2/Sqrt[x^3 - 1] */
    check_eq("With[{g = GeneralisedGunther`GuntherReduce[(x - 1)/(x + 2), x^3 - 1, 2, 1, x]},"
             " {g[\"Fibres\"][[1, \"N\"]], g[\"Fibres\"][[1, \"d\"]], g[\"Fibres\"][[1, \"beta\"]], g[\"Fibres\"][[1, \"g\"]]}]",
             "{3, 3, -4, -2/3 (1 - 2 x + x^2)}");
    /* ... presented as the real form */
    check_eq("Integrate[(x - 1)/((x + 2) Sqrt[x^3 - 1]), x, Method -> \"GeneralisedGunther\"]",
             "-2/3 ArcTan[(3 Sqrt[-1 + x^3])/(-1 + x)^2]");
    /* Z non-empty (Section 5): g vanishes on the roots of x^2 - x + 1 */
    check_eq("With[{g = GeneralisedGunther`GuntherReduce[(x + 1)/(x - 1), x^4 + x^2 + 1, 2, 1, x]},"
             " {g[\"Fibres\"][[1, \"N\"]], g[\"Fibres\"][[1, \"d\"]], g[\"Fibres\"][[1, \"Z\"]] =!= {}}]",
             "{2, 2, True}");
    /* curated problem 9: u = 2 (x^2 - 2)/y, Z = roots of x^2 - 2 */
    reduce_ok("6 x/(x^2 - 5)", "(x^2 + 1) (x^2 - 2)", 2, 1, "{1}", "{2}");
    /* curated problem 5: a fibre with multiplicities (2, 1), genus 10 */
    reduce_ok("(x^5 + x^4 + x^3 + x^2 + x + 5)/(x^5 - 1)", "x^6 - x + 1", 5, 1, "{1}", "{6}");
}

/* ---- Section 6: the integer N ---------------------------------------------- */
static void test_order(void) {
    /* n = 2: torsion of order 7 and 9 (problems 1, 2): N is the order */
    reduce_ok("(12 - x)/(12 x)", "4 x^3 + 73 x^2 - 120 x + 144", 2, 1, "{7}", "{7}");
    reduce_ok("(12 - x)/(12 x)", "4 x^3 - 39 x^2 + 72 x + 144", 2, 1, "{9}", "{9}");
    /* on y^2 = x^3 - x^2 + 1/4 the point (0, 1/2) has order 5 (Section 9) */
    reduce_ok("(5 - 2 x)/(5 x)", "x^3 - x^2 + 1/4", 2, 1, "{5}", "{5}");
    /* not torsion: N_5 = 3, N_11 = 6 -- the verdict "no", certified, and a decline */
    check_eq("With[{g = GeneralisedGunther`GuntherReduce[1/(x + 3), x^3 - 1, 2, 1, x]}, g[\"Status\"]]", "\"no\"");
    method_declines("1/((x + 3) Sqrt[x^3 - 1])");
    method_declines("1/(x Sqrt[x^3 + x + 1])");
    /* ... and the non-torsion verdict carries Corollary 6.6's certificate
       (v_3(N_11) != v_3(N_13)) */
    check_eq("StringContainsQ[GeneralisedGunther`GuntherReduce[1/(x + 3), x^3 - 1, 2, 1, x][\"Reason\"], \"(certified)\"]",
             "True");
    /* the quadratic obstruction (corrected Lemma 6.3, Example 6.7): T = 7 but
       g_7 = 1 + x + Sqrt[delta] x^7 is not over Q, so N_Q = 2 T = 14, g_14 = 1 + x.
       delta = 31: N_3 = N_5 = 7, and the old rule (candidates the multiples of
       L = 7 up to 12, certified) said "no"; delta = 19: N_3 = 7, N_11 = 14.  Both
       need 2L among the candidates, and are certified. */
    check_eq("With[{g = GeneralisedGunther`GuntherReduce[(6 x + 7)/x, (1 + x)^2 - 31 x^14, 2, 1, x]},"
             " {g[\"Status\"], g[\"Fibres\"][[All, \"N\"]], g[\"Certified\"]}]", "{\"pullback\", {14}, True}");
    check_eq("With[{g = GeneralisedGunther`GuntherReduce[(6 x + 7)/x, (1 + x)^2 - 19 x^14, 2, 1, x]},"
             " {g[\"Status\"], g[\"Fibres\"][[All, \"N\"]], g[\"Certified\"]}]", "{\"pullback\", {14}, True}");
    method_ok("(6 x + 7)/(x Sqrt[(1 + x)^2 - 31 x^14])");
    method_ok("(6 x + 7)/(x Sqrt[(1 + x)^2 - 19 x^14])");
    /* Example 6.4: T = 1, N_Q = 2 (g_1 = Sqrt[2] (x^2 + Sqrt[2] x + 1) is not
       over Q); N_p = 1 at p = 7, 2 at p = 3, 5: three primes, L = 2, certified */
    check_eq("With[{g = GeneralisedGunther`GuntherReduce[(x^2 - 1)/(x^2 + 1), x^4 + 1, 2, 1, x]},"
             " {g[\"Status\"], g[\"Fibres\"][[All, \"N\"]], g[\"Fibres\"][[All, \"g\"]], g[\"Certified\"]}]",
             "{\"pullback\", {2}, {2 x}, True}");
    method_ok("(x^2 - 1)/((x^2 + 1) Sqrt[x^4 + 1])");
    /* n >= 3: Riemann-Hurwitz allows N = 1 only (problem 4, a seventh root) */
    reduce_ok("(5 x^2 + 7)/(x^7 - x^2 - 1)", "x^2 + 1", 7, 1, "{1}", "{7}");
    /* the third-kind residual that Goursat leaves undecided is rejected here */
    reduce_no("1", "x^3 + x + 1", 3, 1);
}

/* ---- Section 6: Algorithm G -- sums, algebraic residues -------------------- */
static void test_algorithm(void) {
    /* three conjugate u of degree 3: one over Q, a pair over Q(Sqrt[-3]) */
    check_eq("With[{g = GeneralisedGunther`GuntherReduce[x/(x^3 + 8), x^3 - 1, 2, 1, x]},"
             " {Length[g[\"Fibres\"]], g[\"Fibres\"][[All, \"d\"]],"
             "  GeneralisedGunther`GuntherVerify[x/((x^3 + 8) Sqrt[x^3 - 1]), g[\"Antiderivative\"], x]}]",
             "{2, {3, 3}, True}");
    /* curated problem 6: residues in Q(i), one substitution */
    reduce_ok("3 (x^3 + 2)/(x^6 + 2 x^3 + 2)", "x^3 + 2", 3, 1, "{1}", "{3}");
    /* a sum of two pullbacks with disjoint poles (curated) */
    reduce_ok("(-x^5 + 5 x^4 - 5 x^3 - 8 x^2 - 6 x - 3)/(x^6 + 3 x^4 + x^3 + 2 x^2 + 5 x + 2)", "x^3 + x + 1", 2, 1,
              "{1, 1}", "{3, 3}");
    /* curated problem 10: a NON-reduced sum (shared poles) -- answers "no" */
    reduce_no("-(x^2 + 1)/(x^3 + 2)", "x^3 + 1", 3, 1);
    method_declines("-(x^2 + 1)/((x^3 + 2) (x^3 + 1)^(1/3))");
}

/* ---- Comparison with Goursat (Section 9) ------------------------------------ */
static void test_goursat_comparison(void) {
    /* the second level of the cube-root Goursat paper: two fibres, N = 2, d0 = 3 */
    reduce_ok("(x^6 - 2 x^3 + 4)/((x^3 - 1) (x^3 - 4))", "x^3 - 2", 3, 2, "{2, 2}", "{6, 6}");
    /* Goursat's order-3 example: verified; the conjugate pair over Q(Sqrt[-3]) stays a
       RootSum over 1/6561 - #^2/81 + #^4 (a quartic in #^2 with complex roots, which
       the shared presentation does not expand) */
    method_ok("x/((x^3 + 8) Sqrt[x^3 - 1])");
    /* a Klein-group example: N_0 = 2 although N_7 = N_17 = 1 (Proposition 6.3 holds
       only up to a divisor: the candidates are the multiples of lcm(N_p, N_p')) */
    reduce_ok("(x^2 - 1)/(x^2 + 1)", "x^4 + 1", 2, 1, "{2}", "{4}");
    method_real("(x^2 - 1)/((x^2 + 1) Sqrt[x^4 + 1])");
}

/* ---- The presentation under a budget (overnight 2) -------------------------- */
/* GuntherPresent[f, F, x, t, jumping] is anytime: when t runs out it keeps the
 * best verified real form found (RootSumPresent`PresentProgress) instead of
 * falling back to the RootSum.  The expiry is forced deterministically: the
 * candidates are stubbed to one real form that jumps at x = 1 (B01's
 * ArcTan[x Sqrt[1 + x^3]/(x - 1)]) and the repair never returns, so every case
 * holds whatever the machine's load. */
static void test_presentation_budget(void) {
    run("guJ = ArcTan[x Sqrt[1 + x^3]/(x - 1)];"
        " guC = ArcTan[(1 - x - x Sqrt[1 + x^3])/(1 - x + x Sqrt[1 + x^3])]; guF = Together[D[guJ, x]];"
        " guStub[repair_, jmp_, grace_] := Module[{spin = True}, Block[{Trager`Private`presentable,"
        "   RootSumPresent`BoundedCandidates, RootSumPresent`Private`continuousForm},"
        "  Trager`Private`presentable[g_, F_, y_] := RootSumPresent`PresentRootSums[g, F, y, Function[H, PossibleZeroQ[D[H, y] - g]]];"
        "  RootSumPresent`BoundedCandidates[g_, _, y_, _] := (RootSumPresent`Private`$candProgress = {g, y, {guJ}, False}; {guJ});"
        "  RootSumPresent`Private`continuousForm[g_, G_, ___] := If[spin, spin = False;"
        "    If[repair, RootSumPresent`Private`noteRepair[g, guC, {}]]; While[True, Null],"
        "    If[grace, {guC, {}}, {G, {{1., N[Pi]}}}]];"
        "  GeneralisedGunther`GuntherPresent[guF, RootSum[#^3 - # - 1 &, Log[x - #] &], x, 1, jmp]]]");
    check_eq("{PossibleZeroQ[D[guC, x] - guF], Length[RootSumPresent`RealJumps[guF, guJ, x]], RootSumPresent`RealJumps[guF, guC, x]}",
             "{True, 1, {}}");
    /* the cascade's share (jumping False) does not take a jumping form: the
     * answer stays held for Trager; the pinned method gives the verified real
     * form one more repair, and keeps it only when that makes it continuous
     * (a jumping real form must not replace a RootSum that may be continuous);
     * the repair's progress, verified, wins */
    check_eq("guStub[False, False, True] === GeneralisedGunther`Private`$PresentExpired", "True");
    check_eq("guStub[False, True, True] === guC", "True");
    check_eq("guStub[False, True, False] === GeneralisedGunther`Private`$PresentExpired", "True");
    check_eq("guStub[True, False, True] === guC", "True");
    /* the selection: only continuous forms (a jumping record alone gives
     * nothing); a continuous record first; a repair only once verified;
     * nothing recorded for another integrand */
    check_eq("With[{f = 1/(1 + x^2), v = Function[H, PossibleZeroQ[D[H, x] - 1/(1 + x^2)]]},"
             " RootSumPresent`ResetPresentProgress[];"
             " {RootSumPresent`PresentProgress[f, v, 1, True],"
             "  RootSumPresent`Private`noteReal[f, -ArcTan[1/x], {{0., N[Pi]}}];"
             "  RootSumPresent`PresentProgress[f, v, 1, False], RootSumPresent`PresentProgress[f, v, 1, True],"
             "  RootSumPresent`PresentProgress[1/(2 + x^2), v, 1, True],"
             "  RootSumPresent`Private`noteRepair[f, ArcTan[x] + 1, {}]; RootSumPresent`PresentProgress[f, v, 1, False],"
             "  RootSumPresent`Private`noteRepair[f, ArcTan[2 x], {}]; RootSumPresent`PresentProgress[f, v, 1, False],"
             "  RootSumPresent`Private`noteReal[f, ArcTan[x], {}]; RootSumPresent`PresentProgress[f, v, 1, False]}]",
             "{None, None, None, None, 1 + ArcTan[x], None, ArcTan[x]}");
    /* Gunther corpus id 52: its presentation was 6.5 s (the formal-radical
     * mode rebuilt the written-out candidate: no formal radical) and fell back
     * to RootSum[1 + #^5, ...] under load; now ~3.6 s, real and continuous */
    check_eq("With[{f = ((-2 x^6 + 25 x^5 - 53 x^4 - 48 x^3 + 102 x^2 + 39 x - 63)/(5 x^7 - 10 x^6 - 15 x^5 + 100 x^4"
             " - 425 x^3 + 1270 x^2 - 1965 x + 1200)) (x^2 + 3 x + 3)^(-2/5)},"
             " With[{F = Integrate[f, x, Method -> \"GeneralisedGunther\"]},"
             " {FreeQ[F, Integrate | RootSum | Complex], GeneralisedGunther`GuntherVerify[f, F, x], RootSumPresent`RealJumps[f, F, x]}]]",
             "{True, True, {}}");
}

/* ---- Parameters and number fields ------------------------------------------ */
static void test_parameters(void) {
    /* (a x - b)/((a x + b) Sqrt[a^2 x^3 + b^2 x]): g = 4 x, beta = -8/(a b) */
    reduce_ok("(a x - b)/(a x + b)", "a^2 x^3 + b^2 x", 2, 1, "{2}", "{2}");
    /* problem 3: a one-parameter family of order 5 */
    reduce_ok("1/x - (3 - d)/(5 d)", "4 x^3 + (d^2 - 6 d + 1) x^2 + 2 d (d - 1) x + d^2", 2, 1, "{5}", "{5}");
    /* three parameters */
    reduce_ok("(x^2 - 1)/(x^2 + 1)", "a x^4 + b x^3 + c x^2 + b x + a", 2, 1, "{2}", "{4}");
    /* K = Q(Sqrt[2]) */
    reduce_ok("(Sqrt[2] x - 1)/(Sqrt[2] x + 2)", "2 Sqrt[2] x^3 - 1", 2, 1, "{3}", "{3}");
}

/* ---- Section 8: rational radicands ----------------------------------------- */
static void test_rational_radicand(void) {
    /* the fourth family of Section 8, rho = (a x^3 + b)/(c x^3 + d) */
    method_ok("(a c x^6 + 2 b c x^3 + b d) ((a x^3 + b)/(c x^3 + d))^(2/3)/((a x^3 + b) (c x^6 + (d - a) x^3 - b))");
    /* a corpus problem (id 308) */
    method_ok("((x^2 + x + 2)/(x^2 + 2 x + 2))^(-2/3) (27 x^13 + 477 x^12 + 3411 x^11 + 13461 x^10 + 34053 x^9 + 59855 x^8"
              " + 72965 x^7 + 59799 x^6 + 34292 x^5 + 15472 x^4 + 19428 x^3 + 10584 x^2 + 432 x - 12960)/(2187 x^18"
              " + 2187 x^16 - 4374 x^15 + 16767 x^14 - 14580 x^13 + 19524 x^12 - 29580 x^11 + 62052 x^10 - 69984 x^9"
              " + 90894 x^8 - 28356 x^7 + 192888 x^6 + 55584 x^5 + 313227 x^4 + 140442 x^3 + 178362 x^2 + 60768 x + 19032)");
}

/* ---- Section 7: genus one ------------------------------------------------- */
static void test_elliptic(void) {
    /* a first-kind integral: Carlson's R_F, no inactive part */
    check_eq("With[{F = GeneralisedGunther`GuntherElliptic[1, x^3 - 1, x]}, {FreeQ[F, $Failed], Count[F, _CarlsonRF, Infinity], FreeQ[F, Inactive]}]",
             "{True, 1, True}");
    /* an elementary integrand comes back with no special function */
    check_eq("With[{F = GeneralisedGunther`GuntherElliptic[(x - 1)/(x + 2), x^3 - 1, x]}, {FreeQ[F, $Failed], FreeQ[F, CarlsonRF | Inactive]}]",
             "{True, True}");
    /* a third-kind integral (not torsion): the R_J part stays inactive */
    check_eq("With[{F = GeneralisedGunther`GuntherElliptic[1/(x + 3), x^3 - 1, x]}, {FreeQ[F, $Failed], FreeQ[F, Inactive]}]",
             "{True, False}");
    /* the sum of the two: the logarithm of (1.1) plus the inactive third kind */
    check_eq("With[{F = GeneralisedGunther`GuntherElliptic[(x - 1)/(x + 2) + 1/(x + 3), x^3 - 1, x]}, {FreeQ[F, $Failed], FreeQ[F, Log | ArcTan | RootSum]}]",
             "{True, False}");
}

/* ---- n = 3..7 and the curated corpus problems ----------------------------- */
static void test_roots(void) {
    reduce_ok("(2 x^2 - 1)/((x^2 - 1) (3 x^2 - 1))", "2 x^3 - x", 3, 1, "{1, 1}", "{2, 2}");
    reduce_ok("(3 x^2 + 1)/(x^2 - 1)", "x^4 + 6 x^2 + 1", 4, 3, "{4, 4}", "{4, 4}");
    reduce_ok("4 x^4/((x^4 - 1)^2 (x^4 + 1))", "x^8 + 1", 4, -1, "{4}", "{16}");
    /* n = 6 (curated) */
    method_ok("(3 x^3 + 5 x + 6)/((x^6 - x^3 - x - 1) (x^3 + x + 1)^(1/6))");
    /* n = 4, radicand of degree 8: the Moebius step (curated) */
    method_ok("(-7 x^2 - 8 x)/((x + 1) (x^8 + x + 1)^(1/4))");
}

#ifndef GU_SUITE
#define GU_SUITE 0
#endif

int main(void) {
    symtab_init();
    core_init();
    /* load the package through its method symbol (the lazy loader under test) */
    run("Integrate`GeneralisedGunther[1/Sqrt[x^3 - 1], x]");

    if (GU_SUITE == 0 || GU_SUITE == 1) {
        TEST(test_setting);
        TEST(test_hermite);
        TEST(test_residues_pade);
        TEST(test_order);
        TEST(test_algorithm);
        TEST(test_goursat_comparison);
        TEST(test_presentation_budget);
    }
    if (GU_SUITE == 0 || GU_SUITE == 2) {
        TEST(test_parameters);
        TEST(test_rational_radicand);
        TEST(test_elliptic);
        TEST(test_roots);
    }

    printf("All Integrate GeneralisedGunther tests passed!\n");
    return 0;
}
