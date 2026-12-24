/* test_parallelmixed_declines.c
 *
 * The parallel mixed-tower integrator (src/internal/mixed/ParallelMixed.m)
 * consults Trager first on an explicit request for a purely algebraic
 * integrand over one radical (pmtTragerConsult, report G8):
 *   - index m >= 3: Trager's non-elementarity certificate is returned at once
 *     (the method has no non-torsion certificate for m >= 3; its residue-class
 *     search ran past a minute on 1/((x - 2) (x^2 - 1)^(2/3)) before a decline);
 *   - Trager's antiderivative is never returned in the method's place: the
 *     method keeps its own answers and its own declines, but skips the mod-p
 *     non-torsion certificate search, which cannot succeed on an elementary
 *     integral (20 s before the decline of D[Log[1 + x^2 + Sqrt[x^5 + x + 1]], x]);
 *   - index 2: the method's own certificates stand (holomorphic remainder,
 *     Chebyshev's -72 by Proposition 9.4);
 *   - "Prepasses" -> False turns the consultation off;
 *   - ParallelMixedData lists it as the pre-pass "TragerConsult".
 *
 * Time bounds are CPU seconds (Timing), generous: an order of magnitude above
 * the measured cost and below the old one.  Every assertion is a hard failure
 * (exit 1 with the input).
 */
#include "core.h"
#include "test_utils.h"
#include "expr.h"
#include "eval.h"
#include "parse.h"
#include "symtab.h"
#include "print.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static int n_assert = 0;

static char* ev(const char* input) {
    Expr* parsed = parse_expression(input);
    if (!parsed) {
        fprintf(stderr, "FAIL (parse): %s\n", input);
        exit(1);
    }
    Expr* v = evaluate(parsed);
    expr_free(parsed);
    char* s = expr_to_string(v);
    expr_free(v);
    return s;
}

static void eq(const char* input, const char* expected, int line) {
    char* got = ev(input);
    n_assert++;
    if (strcmp(got, expected) != 0) {
        fprintf(stderr, "FAIL line %d\n  input:    %s\n  expected: %s\n  got:      %s\n",
                line, input, expected, got);
        free(got);
        exit(1);
    }
    free(got);
}
#define TRUE_(in) eq((in), "True", __LINE__)

static void run(const char* input) { free(ev(input)); }

/* m >= 3, not elementary: Trager's certificate, at once, on every explicit entry */
static void test_index3_certificates(void) {
    run("f1 = 1/((x - 2) (x^2 - 1)^(2/3)); f2 = 1/((x^2 - 2)^(1/3) (x^2 - 1));");
    TRUE_("With[{t = Timing[Integrate`ParallelMixedTower[f1, x]]},"
          " t[[1]] < 15 && MatchQ[t[[2]], {\"not elementary\", _String}]]");
    TRUE_("With[{t = Timing[Integrate`ParallelMixedTower[f2, x]]},"
          " t[[1]] < 15 && MatchQ[t[[2]], {\"not elementary\", _String}]]");
    TRUE_("With[{t = Timing[Quiet[Integrate[f1, x, Method -> \"ParallelMixedTower\"]]]},"
          " t[[1]] < 15 && Head[t[[2]]] === Integrate]");
    TRUE_("With[{t = Timing[ParallelMixed`ParallelIntegrateMixed[f2, x]]},"
          " t[[1]] < 15 && MatchQ[t[[2]], {\"not elementary\", _String}]]");
    /* introspection: the pre-pass, answered, and the certificate's origin */
    TRUE_("With[{d = ParallelMixed`ParallelMixedData[f1, x]},"
          " d[\"Verdict\"] === \"NotElementary\" && d[\"Certificate\"] === \"Trager\" &&"
          " d[\"Prepasses\"][[1, \"Name\"]] === \"TragerConsult\" && d[\"Prepasses\"][[1, \"Answered\"]] === True]");
    /* the trace says why */
    TRUE_("StringContainsQ[StringJoin[Reap[Block[{Print = Sow[StringJoin[ToString /@ {##}]] &},"
          " ParallelMixed`ParallelIntegrateMixed[f1, x, \"Verbose\" -> True]]][[2, 1]]],"
          " \"pre-pass answered: Trager's certificate\"]");
}

/* Trager proves the integral elementary: the method skips the mod-p certificate
 * search, and its own torsion step (genus 2, places over a quartic field)
 * realises the divisor; it declined here before the step existed */
static void test_elementary_known(void) {
    run("f3 = D[Log[1 + x^2 + Sqrt[x^5 + x + 1]], x];");
    TRUE_("With[{t = Timing[Integrate`ParallelMixedTower[f3, x]]},"
          " t[[1]] < 30 && PossibleZeroQ[D[t[[2]], x] - f3]]");
    TRUE_("With[{d = ParallelMixed`ParallelMixedData[f3, x]},"
          " d[\"Verdict\"] === \"Elementary\" && d[\"Torsion\"][\"NonTorsion\"] === None &&"
          " d[\"Prepasses\"][[1, \"Name\"]] === \"TragerConsult\" && d[\"Prepasses\"][[1, \"Answered\"]] === False &&"
          " d[\"Prepasses\"][[1, \"Attempts\", 1, \"Verdict\"]] === \"Elementary\"]");
    TRUE_("StringContainsQ[StringJoin[Reap[Block[{Print = Sow[StringJoin[ToString /@ {##}]] &},"
          " ParallelMixed`ParallelIntegrateMixed[f3, x, \"Verbose\" -> True]]][[2, 1]]],"
          " \"mod-p non-torsion certificate not sought\"]");
    /* where the method answers, its own answer stands: a torsion divisor of
     * order 6 on y^2 = x^3 + 1, realised by a Miller function */
    run("h = 10 - 6 x + 12 x^2 + x^3 + 6 (1 + x) Sqrt[x^3 + 1]; g = D[h, x]/(6 h);");
    TRUE_("With[{F = ParallelMixed`ParallelIntegrateMixed[g, x]},"
          " ! ListQ[F] && PossibleZeroQ[D[F, x] - g] && ! FreeQ[F, Log]]");
}

/* m = 2: the method's own certificates are kept; "Prepasses" -> False is the
 * method on the tower alone */
static void test_index2_and_off(void) {
    TRUE_("MatchQ[ParallelMixed`ParallelIntegrateMixed[Sqrt[1 + x^3], x],"
          " {\"not elementary\", s_String /; StringStartsQ[s, \"holomorphic remainder\"], ___}]");
    TRUE_("ParallelMixed`ParallelMixedData[x/Sqrt[x^4 + 10 x^2 - 96 x - 72], x][\"Certificate\"] =!= \"Trager\"");
    TRUE_("With[{d = ParallelMixed`ParallelMixedData[Sqrt[1 + x^3], x, \"Prepasses\" -> False]},"
          " ! KeyExistsQ[d, \"Prepasses\"] && d[\"Certificate\"] === \"ResidueFreeRemainder\"]");
    /* not one radical, or not algebraic: no consultation */
    TRUE_("! KeyExistsQ[ParallelMixed`ParallelMixedData[E^x/x, x], \"Prepasses\"]");
    TRUE_("ParallelMixed`Private`pmtSingleRadicalIndex[1/((x - 2) (x^2 - 1)^(2/3)), x] === 3 &&"
          " ParallelMixed`Private`pmtSingleRadicalIndex[Sqrt[x] + x^(1/3), x] === 6 &&"
          " ParallelMixed`Private`pmtSingleRadicalIndex[Sqrt[x] + Sqrt[x + 1], x] === None &&"
          " ParallelMixed`Private`pmtSingleRadicalIndex[a/Sqrt[x^3 + 1], x] === None &&"
          " ParallelMixed`Private`pmtSingleRadicalIndex[Sqrt[2]/Sqrt[x^3 + 1], x] === None &&"
          " ParallelMixed`Private`pmtSingleRadicalIndex[Log[x]/Sqrt[x^3 + 1], x] === None");
}

/* No false certificate on a logarithmic derivative: D log(u) is elementary, so
 * the method on the curve alone ("Prepasses" -> False) never says
 * "NotElementary", also where its residues sit at ramified (branch) places of
 * y^2 = q, of a cube root, and for an even-degree q with two places at
 * infinity (the review of SI II ch. 17: the logand divisor of a residue at a
 * ramified prime p is div(p)/e_p, and "not torsion" certifies only with one
 * place at infinity). */
static void test_logderivatives_never_certified(void) {
    TRUE_("AllTrue[{x^2 + Sqrt[x^3 - x], x + Sqrt[x^3 - x], 1 + Sqrt[x^3 - x],"
          " 1 + x^2 + Sqrt[x^3 - x], 1 + Sqrt[x^3 - x]/x, x + Sqrt[x^4 + 1], x^2 + Sqrt[x^4 + 1],"
          " x^3 + Sqrt[x^6 + x + 1], x + Sqrt[x^3 + 1], 2 + Sqrt[x^3 + 1], x + (x^3 + 1)^(1/3),"
          " 1 + (x^3 - x)^(1/3), x^2 + Sqrt[x^5 - x]},"
          " ParallelMixed`ParallelMixedData[Together[D[Log[#], x]], x, \"Prepasses\" -> False][\"Verdict\"] =!= \"NotElementary\" &]");
    /* even degree, the argument beside InfDivisorData: several logands, both
     * places at infinity in the residue divisor */
    TRUE_("AllTrue[{Log[x^2 + Sqrt[x^4 + x + 1]], 2 Log[x - 1 + Sqrt[x^4 + 3]] + Log[x + Sqrt[x^4 + 3]],"
          " Log[x^3 + x + Sqrt[x^6 + x + 2]]},"
          " Quiet[ParallelMixed`ParallelMixedData[D[#, x], x, \"Prepasses\" -> False]][\"Verdict\"] =!= \"NotElementary\" &]");
}

/* The torsion step of Realise in genus >= 2 (HypSum, Cantor's reduced
 * divisors carrying their function): the residue divisor of Appendix A.3 lies
 * over two primes and is principal only jointly, div((y - i)/(y + i)); it was
 * "torsion divisor not realised" (elliptic cubic models only).  The Miller
 * functions of the orders 5 and 2 on y^2 = x^5 + 1, and no order <= 12 for a
 * point of infinite order. */
static void test_genus2_torsion_step(void) {
    TRUE_("With[{f = (5 x + 1)/((x^2 - 1) Sqrt[(x + 1)^2 (x - 1)^3 - 1])},"
          " With[{d = ParallelMixed`ParallelMixedData[f, x]},"
          " d[\"Verdict\"] === \"Elementary\" && PossibleZeroQ[D[d[\"Result\"], x] - f]]]");
    TRUE_("ParallelMixed`Private`HypSum[x^5 + 1, x, Y, {{{0, 1}, 1}}, 12] === {5, {-1, 1}}");
    TRUE_("With[{r = ParallelMixed`Private`HypSum[x^5 + 1, x, Y, {{{0, 1}, 1}, {{0, -1}, -1}}, 12]},"
          " r[[1]] === 5 && PolynomialRemainder[Expand[Together[x^5 (r[[2, 1]] + r[[2, 2]] Y)] - (Y - 1)^2], Y^2 - x^5 - 1, Y] === 0]");
    TRUE_("ParallelMixed`Private`HypSum[x^5 + 1, x, Y, {{{-1, 0}, 1}}, 12] === {2, {1 + x, 0}}");
    TRUE_("ParallelMixed`Private`HypSum[x^5 + 3, x, Y, {{{1, 2}, 1}}, 12] === None");
}

/* Genus 2 has no Miller functions in the method, so a residue class over a
 * linear prime is realised by the norm search alone, which must reach the
 * order of [P - oo]: y - 1 of norm -x^5 on y^2 = x^5 + 1 (order 5) and
 * y - 2 of norm -x^5 on y^2 = x^5 + 4.  Until the search went past k = 2
 * both were "Failed". */
static void test_genus2_norm_search_realises(void) {
    TRUE_("With[{f = 1/(x Sqrt[x^5 + 1]) + D[x Sqrt[x^5 + 1], x]},"
          " With[{d = ParallelMixed`ParallelMixedData[f, x]},"
          " d[\"Verdict\"] === \"Elementary\" && PossibleZeroQ[D[d[\"Result\"], x] - f]]]");
    TRUE_("With[{f = 1/(x Sqrt[x^5 + 4])},"
          " With[{d = ParallelMixed`ParallelMixedData[f, x, \"Prepasses\" -> False]},"
          " d[\"Verdict\"] === \"Elementary\" && PossibleZeroQ[D[d[\"Result\"], x] - f]]]");
}

int main(void) {
    symtab_init();
    core_init();
    test_load_init_m();          /* chdir to the repo root; LoadModule resolves */
    test_mute_messages();
    TEST(test_index3_certificates);
    TEST(test_elementary_known);
    TEST(test_index2_and_off);
    TEST(test_logderivatives_never_certified);
    TEST(test_genus2_norm_search_realises);
    TEST(test_genus2_torsion_step);
    printf("parallelmixed_declines: %d assertions passed\n", n_assert);
    return 0;
}
