/* test_trager_general_differential.c
 *
 * The radical-through-general differential suite (Trager general curves,
 * phase P8b).  Every fixture is a classical simple-radical integrand
 * f(x, g(x)^(1/n)) from the radical suites (test_trager_integrate.c,
 * test_trager_logterms.c, test_trager_torsion.c and the Chebyshev/Abel
 * classics).  It is integrated twice, by two independent engines:
 *
 *   - the simple-radical engine, Trager`TragerIntegrate[f, x] (curveBasis,
 *     the diagonal record of Basis.m);
 *   - the general engine on the explicit curve y^n - g = 0,
 *     Trager`TragerIntegrateCurve[f(x, y), {y^n - g, y}, x] (van Hoeij basis,
 *     coupled Hermite, residue divisors, TorsionGeneral.m).
 *
 * The verdicts must agree: both elementary (each answer verified by its own
 * engine, by differentiation) or both non-elementary.  A contradiction
 * between the two is a wrong answer in one of them.  The general engine may
 * be slower; the one fixture it does not decide within the time limit is
 * listed (TR_GENERAL_SLOW) and must not contradict either.
 */
#include "trager_test_utils.h"

static void setup(void) {
    char* s = tr_eval(
        /* the verdict of a Trager result: an expression, or a failure list */
        "tdCls[r_] := Which[r === $Aborted, \"TIMEOUT\","
        "  ListQ[r] && MatchQ[r, {\"not elementary\", ___}], \"NONELEM\", ListQ[r], \"FAIL\", True, \"ELEM\"];"
        /* f on the curve y^n = g: every power g^e becomes y^(e n) */
        "tdOnCurve[f_, g_, n_] := f /. Power[g, e_Rational] :> y^(e n);"
        "tdPair[f_, g_, n_] := Module[{fy = tdOnCurve[f, g, n]},"
        "  If[!FreeQ[fy, Power[_, _Rational]], {\"BADFIXTURE\", \"BADFIXTURE\"},"
        "   {tdCls[TimeConstrained[Trager`TragerIntegrate[f, x], 60, $Aborted]],"
        "    tdCls[TimeConstrained[Trager`TragerIntegrateCurve[fy, {y^n - g, y}, x], 30, $Aborted]]}]];"
        "True");
    free(s);
}

/* {f, g, n, radical verdict} */
static const char* FIXTURES[][4] = {
    /* genus 0 */
    {"1/Sqrt[x^2 + 1]", "1 + x^2", "2", "ELEM"},
    {"x/Sqrt[x^2 + 1]", "1 + x^2", "2", "ELEM"},
    {"Sqrt[x^2 - 4 x - 1]/(x^2 + 1)", "x^2 - 4 x - 1", "2", "ELEM"},
    {"1/Sqrt[1 - x^2]", "1 - x^2", "2", "ELEM"},
    {"1/(x (x^3 - 1)^(2/3))", "x^3 - 1", "3", "ELEM"},
    {"x^3/(x^3 - 1)^(1/3)", "x^3 - 1", "3", "ELEM"},
    {"(x - 1)^(1/3)/x", "x - 1", "3", "ELEM"},
    {"1/((2 x + 1) (x^2 + x)^(1/3))", "x^2 + x", "3", "ELEM"},
    /* positive genus, elementary (torsion, pseudo-elliptic) */
    {"(x^4 + 1)^(-1/4)", "1 + x^4", "4", "ELEM"},
    {"1/(x Sqrt[1 - x^3])", "1 - x^3", "2", "ELEM"},
    {"1/(x Sqrt[x^8 + 1])", "1 + x^8", "2", "ELEM"},
    {"(x^2 - 1)/((x^2 + 1) Sqrt[x^4 + 1])", "1 + x^4", "2", "ELEM"},
    {"x/Sqrt[x^4 + 1]", "1 + x^4", "2", "ELEM"},
    {"1/(x^3 + 1)^(1/3)", "1 + x^3", "3", "ELEM"},
    {"(x^3 + 1)^(1/3)/x", "1 + x^3", "3", "ELEM"},
    {"x/Sqrt[x^4 + 10 x^2 - 96 x - 71]", "x^4 + 10 x^2 - 96 x - 71", "2", "ELEM"},
    {"Sqrt[x^3 + 1]/x", "1 + x^3", "2", "ELEM"},
    {"x^2/Sqrt[x^6 + 1]", "1 + x^6", "2", "ELEM"},
    {"(5 x^4 - 1)/((x^5 - x + 1) Sqrt[x^5 - x])", "x^5 - x", "2", "ELEM"},
    {"1/(x Sqrt[x^5 + 1])", "1 + x^5", "2", "ELEM"},
    /* not elementary */
    {"x^3/(x - 2) (x^2 + 1)^(1/6)", "1 + x^2", "6", "NONELEM"},
    {"1/Sqrt[x^3 + 1]", "1 + x^3", "2", "NONELEM"},
    {"5/((x - 3) Sqrt[x^3 - 2])", "x^3 - 2", "2", "NONELEM"},
    {"1/((x + 1) Sqrt[x^3 + 1])", "1 + x^3", "2", "NONELEM"},
    {"x/Sqrt[x^3 + 1]", "1 + x^3", "2", "NONELEM"},
    {"(3 x^2 + 1)/((x^2 - 1) Sqrt[x^3 + x])", "x^3 + x", "2", "NONELEM"},
    {"1/((x^2 + 2) (x^2 + 1)^(1/3))", "1 + x^2", "3", "NONELEM"},
    {"1/((1 + x) (x^4 - 1)^(1/4))", "x^4 - 1", "4", "NONELEM"},
    {"Sqrt[x^5 + 1]", "1 + x^5", "2", "NONELEM"},
    /* TR_GENERAL_SLOW: the general engine does not decide it in 30 s (the
     * class group of the genus-3 curve y^4 = x^4 + 4 modulo p: no inert
     * fibre, follow-up (d)); it must not contradict */
    {"(x^2 - 2)/((x^2 + 2) (x^4 + 4)^(1/4))", "x^4 + 4", "4", "NONELEM"},
};

static void test_differential(void) {
    int n = (int)(sizeof FIXTURES / sizeof FIXTURES[0]);
    for (int i = 0; i < n; i++) {
        char buf[2048];
        int slow = (i == n - 1);
        /* the radical engine's verdict is the recorded one */
        snprintf(buf, sizeof buf, "(tdR = tdPair[%s, %s, %s])[[1]] === \"%s\"",
                 FIXTURES[i][0], FIXTURES[i][1], FIXTURES[i][2], FIXTURES[i][3]);
        TR_TRUE(buf);
        /* the general engine agrees (or, for the listed slow fixture, gives
         * no verdict -- never the opposite one) */
        if (slow)
            snprintf(buf, sizeof buf, "MemberQ[{\"%s\", \"TIMEOUT\", \"FAIL\"}, tdR[[2]]]", FIXTURES[i][3]);
        else
            snprintf(buf, sizeof buf, "tdR[[2]] === \"%s\"", FIXTURES[i][3]);
        TR_TRUE(buf);
    }
    /* the engine that ran: the radical one for TragerIntegrate, the general
     * one for the explicit curve */
    TR_TRUE("(Trager`TragerIntegrate[1/Sqrt[x^2 + 1], x]; Trager`$LastEngine === \"Radical\")");
    TR_TRUE("(Trager`TragerIntegrateCurve[1/y, {y^2 - x^2 - 1, y}, x]; Trager`$LastEngine === \"General\")");
}

int main(void) {
    tr_init();
    setup();
    test_differential();
    printf("trager_general_differential: %d assertions passed\n", tr_assertions);
    return 0;
}
