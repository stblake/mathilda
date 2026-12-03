/* test_bertrand_vs_trager.c -- differential test of Integrate`Bertrand against
 * Integrate`Trager and Integrate`GeneralisedGoursat on one-square-root
 * integrands.  Each method's outcome is reduced to a verdict: "elem" (a
 * verified antiderivative), "nonelem" (a certificate), or "none" (a decline).
 * Bertrand must decide every case here (they are all in its class), and no
 * two methods may disagree when both decide.  The full sweep is benchmark
 * 269 (tools/bertrand/bertrand_stress.py); this is its fast, fixed subset. */
#include "bertrand_test_utils.h"

static const char* VERDICT_DEFS =
    "btTestVerdict[r_, f_] := Which["
    "  MatchQ[r, {\"not elementary\", __}], \"nonelem\","
    "  ListQ[r] || r === $Failed || !FreeQ[r, Integrate | Integrate`Trager | Integrate`Bertrand |"
    "     Integrate`GeneralisedGoursat], \"none\","
    "  TrueQ[PossibleZeroQ[D[r, x] - f]], \"elem\","
    "  True, \"WRONG\"];"
    "btTestAgree[f_] := Module[{b, t, g},"
    "  b = btTestVerdict[Quiet[Integrate`Bertrand[f, x]], f];"
    "  t = btTestVerdict[Quiet[Integrate`Trager[f, x]], f];"
    "  g = btTestVerdict[Quiet[Integrate`GeneralisedGoursat[f, x]], f];"
    "  If[b === \"none\" || b === \"WRONG\" || MemberQ[{t, g}, \"WRONG\"] ||"
    "     (t =!= \"none\" && t =!= b) || (g =!= \"none\" && g =!= b),"
    "    Print[\"DISAGREE \", f, \": Bertrand \", b, \", Trager \", t, \", Goursat \", g]; False, True]];";

static const char* cases[] = {
    /* the paper */
    "(2 + 21 x^5 + 12 x^2 + 5 x^4 + 2 x - 3 x^3)/(2 x Sqrt[x^3 + 1])",
    "1/((x^2 + 1) Sqrt[x^5 - x - 1])",
    "(5 x^9 - 5 x^6 + 9 x^5 - 5 x^4 - x^2 + 1)/((x^5 - x^2 + x - 1) Sqrt[x^5 + x - 1])",
    /* elliptic: torsion, third kind of infinite order, first and second kind */
    "1/(x Sqrt[x^3 + 1])",
    "1/((x - 2) Sqrt[x^3 + 1])",
    "1/((x + 1) Sqrt[x^3 - 1])",
    "1/((x^2 - 2) Sqrt[x^3 + 1])",
    "x/Sqrt[x^3 + 1]",
    "1/Sqrt[x^3 - x]",
    "(x - 1)/((x + 1) Sqrt[x^3 + 1])",
    "D[Log[(x + 2 + Sqrt[(x + 2)^2 - x^3])/(x + 2 - Sqrt[(x + 2)^2 - x^3])], x]",
    /* genus 2 and 3 */
    "1/(x Sqrt[x^5 + 1])",
    "x/((x^2 + 1) Sqrt[x^5 + 1])",
    "D[Log[(x^2 - x + 3 + Sqrt[(x^2 - x + 3)^2 - x^5])/(x^2 - x + 3 - Sqrt[(x^2 - x + 3)^2 - x^5])], x]",
    "1/(x Sqrt[x^7 + 1])",
    "1/((x - 1) Sqrt[x^7 + x + 1])",
    "D[x^2 Sqrt[x^7 - 2] + Log[(1 + x Sqrt[x^7 - 2])/(1 - x Sqrt[x^7 - 2])], x]",
    /* even degree: a rational root, and none */
    "x/Sqrt[x^4 - 1]",
    "1/((x - 3) Sqrt[x^4 - 1])",
    "(x^2 - 1)/((x^2 + 1) Sqrt[x^4 + 1])",
    "(x^2 + 1)/((x^2 - 1) Sqrt[x^4 + 1])",
    "1/Sqrt[x^4 + 1]",
    "x/Sqrt[x^4 + 2 x^2 + 3]",
    "(x^2 - 1)/((x^2 + 1) Sqrt[x^4 + x^2 + 1])",
    "D[Log[x^3 + 1 + Sqrt[(x^3 + 1)^2 - 2]], x]",
    /* square content and rational radicands */
    "1/(x Sqrt[(x^3 + 1)/(x - 1)^2])",
    "x Sqrt[(x^3 + 1) (x + 2)^2]",
    NULL
};

int main(void) {
    bt_init();
    char* r = tr_eval(VERDICT_DEFS);
    free(r);
    char buf[8192];
    for (int i = 0; cases[i]; i++) {
        snprintf(buf, sizeof buf, "btTestAgree[%s]", cases[i]);
        TR_TRUE(buf);
    }
    printf("bertrand_vs_trager_tests: %d assertions passed\n", tr_assertions);
    return 0;
}
