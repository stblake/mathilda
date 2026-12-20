/* test_bertrand_data.c -- Bertrand`BertrandData[f, x] (src/internal/bertrand/
 * Data.m): the intermediate objects of Bertrand's algorithm as an Association
 * -- the model, Hermite data, residues, basis divisors in Mumford form, good
 * primes, orders, generators and the verdict -- and no symbol of a Private
 * context anywhere in it.  The package is NOT preloaded: the first call goes
 * through the C stand-in, which loads it. */
#include "trager_test_utils.h"

/* the Private-context check of every value */
#define NOPRIV(d) "FreeQ[" d ", s_Symbol /; StringContainsQ[Context[s], \"Private\"]]"

static void test_g1_11(void) {
    /* Chebyshev's genus-1 example: even degree, a rational Weierstrass point moved
     * to infinity, one basis divisor of order 16 */
    TR_TRUE("(bd1 = Bertrand`BertrandData[x/Sqrt[x^4 + 10 x^2 - 96 x - 71], x]; AssociationQ[bd1])");
    TR_TRUE(NOPRIV("bd1"));
    TR_EQ("bd1[\"Genus\"]", "1");
    TR_EQ("bd1[\"Verdict\"]", "\"Elementary\"");
    TR_EQ("bd1[\"CandidateOrders\"]", "{16}");
    TR_TRUE("bd1[\"Divisors\"] === {{bd1[\"ModelVariable\"], -1}}");
    TR_TRUE("MatchQ[bd1[\"Transformation\"], x -> _]");
    TR_TRUE("Exponent[bd1[\"OddModel\"], bd1[\"ModelVariable\"]] === 3");
    TR_TRUE("Length[bd1[\"Hermite\"]] === 3");
    TR_TRUE("Length[bd1[\"GoodPrimes\"]] >= 2 && Keys[First[bd1[\"OrdersModP\"]]] === bd1[\"GoodPrimes\"]");
    /* the generator's norm is a constant times A^16 = t^16 (the coefficients
     * are algebraic numbers over Q(theta): each lower one is zero) */
    TR_TRUE("Module[{t = bd1[\"ModelVariable\"], u, v, nrm},"
            " {u, v} = First[bd1[\"Generators\"]];"
            " nrm = Expand[u^2 - bd1[\"OddModel\"] v^2];"
            " Exponent[nrm, t] === 16 && AllTrue[Most[CoefficientList[nrm, t]], PossibleZeroQ]]");
}

static void test_bertrand_genus2(void) {
    /* Bertrand's genus-2 example: 2 Sqrt[x^5+x-1] + Log[(x - y)/(x + y)];
     * E = {x^5 - x^2 + x - 1, x}, principal (order 1) */
    TR_TRUE("(bd2 = Bertrand`BertrandData[(5 x^9 - 5 x^6 + 9 x^5 - 5 x^4 - x^2 + 1)/"
            "((x^5 - x^2 + x - 1) Sqrt[x^5 + x - 1]), x]; AssociationQ[bd2])");
    TR_TRUE(NOPRIV("bd2"));
    TR_EQ("bd2[\"Genus\"]", "2");
    TR_EQ("bd2[\"WeierstrassPoint\"]", "Infinity");
    TR_EQ("bd2[\"Divisors\"]", "{{-1 + x - x^2 + x^5, x}}");
    TR_EQ("bd2[\"CandidateOrders\"]", "{1}");
    TR_EQ("bd2[\"Verdict\"]", "\"Elementary\"");
    TR_TRUE("Length[bd2[\"Residues\"]] === 2 && Length[bd2[\"QBasis\"]] === 1");
}

static void test_constructed_order5(void) {
    /* a constructed genus-2 logarithm whose divisor {x, -3} has order 5 */
    TR_TRUE("(bd3 = Bertrand`BertrandData[Together[D[Log[(x^2 - x + 3 + Sqrt[(x^2 - x + 3)^2 - x^5])/"
            "(x^2 - x + 3 - Sqrt[(x^2 - x + 3)^2 - x^5])], x]], x]; AssociationQ[bd3])");
    TR_TRUE(NOPRIV("bd3"));
    TR_EQ("bd3[\"Genus\"]", "2");
    TR_EQ("bd3[\"Divisors\"]", "{{x, -3}}");
    TR_EQ("bd3[\"CandidateOrders\"]", "{5}");
    TR_EQ("bd3[\"Verdict\"]", "\"Elementary\"");
    TR_TRUE("MatchQ[bd3[\"Generators\"], {{_, _}}]");
}

static void test_infinite_order(void) {
    /* order 5 at p = 3, but infinite overall: a certificate */
    TR_TRUE("(bd4 = Bertrand`BertrandData[1/((x^2 + 1) Sqrt[x^5 - x - 1]), x]; AssociationQ[bd4])");
    TR_TRUE(NOPRIV("bd4"));
    TR_EQ("bd4[\"Verdict\"]", "\"NonElementary\"");
    TR_EQ("First[bd4[\"GoodPrimes\"]]", "3");
    TR_EQ("First[bd4[\"OrdersModP\"]][3]", "5");
    TR_EQ("bd4[\"CandidateOrders\"]", "{Infinity}");
    TR_TRUE("StringQ[bd4[\"Reason\"]] && !KeyExistsQ[bd4, \"Generators\"]");
}

static void test_other_verdicts(void) {
    /* genus 0: a decline, with no model */
    TR_TRUE("With[{d = Bertrand`BertrandData[1/Sqrt[x^2 + 1], x]},"
            " d[\"Verdict\"] === \"Declined\" && StringQ[d[\"Reason\"]] && " NOPRIV("d") "]");
    /* first kind: a certificate before Hermite */
    TR_TRUE("Bertrand`BertrandData[1/Sqrt[x^5 + 1], x][\"Verdict\"] === \"NonElementary\"");
    /* an algebraic integral: the Hermite remainder is zero */
    TR_TRUE("With[{d = Bertrand`BertrandData[Together[D[x^2 Sqrt[x^5 + 1], x]], x]},"
            " d[\"Verdict\"] === \"Elementary\" && d[\"Hermite\"][[2]] === 0]");
    /* the C stand-in is Protected */
    TR_TRUE("MemberQ[Attributes[Bertrand`BertrandData], Protected]");
}

/* the helpers of Data.m directly (the package is loaded by now) */
static void test_helpers(void) {
    /* btDataTorsion: {x, -3} of order 5 on y^2 = (x^2 - x + 3)^2 - x^5 */
    TR_TRUE("With[{d = Bertrand`Private`btDataTorsion[Trager`Private`fieldQ[], Expand[(x^2 - x + 3)^2 - x^5], {{x, -3}}, x]},"
            " d[\"CandidateOrders\"] === {5} && Length[d[\"GoodPrimes\"]] === 5 &&"
            " Union[Values[First[d[\"OrdersModP\"]]]] === {5}]");
    TR_TRUE("Bertrand`Private`btDataTorsion[Trager`Private`fieldQ[], x^5 + 1, {}, x][\"GoodPrimes\"] === {}");
    /* btDataRun is the body of BertrandData */
    TR_TRUE("Bertrand`Private`btDataRun[1/Sqrt[x^2 + 1], x][\"Verdict\"] === \"Declined\"");
    /* over Q the renderers are the identity (up to Together) */
    TR_TRUE("Bertrand`Private`btRenderRational[Trager`Private`fieldQ[], (x^2 - 1)/(x - 1), x] === 1 + x");
    TR_TRUE("Bertrand`Private`btRenderPolynomialOver[Trager`Private`fieldQ[], z^2 - 2] === -2 + z^2");
    /* over Q(Sqrt[2]): the generator s written as Sqrt[2] */
    TR_TRUE("Module[{F = Trager`Private`fieldNF[s, s^2 - 2, Sqrt[2]]},"
            " Bertrand`Private`btRenderPolynomialOver[F, z^2 - s] === -Sqrt[2] + z^2 &&"
            " Bertrand`Private`btRenderRational[F, 1/(x - s), x] === 1/(-Sqrt[2] + x)]");
}

int main(void) {
    tr_init();
    test_g1_11();
    test_bertrand_genus2();
    test_constructed_order5();
    test_infinite_order();
    test_other_verdicts();
    test_helpers();
    printf("bertrand_data_tests: %d assertions passed\n", tr_assertions);
    return 0;
}
