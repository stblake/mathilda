/* test_bertrand_integrate.c -- Integrate[f, x, Method -> "Bertrand"] end to
 * end: the examples of Bertrand's paper (ISSAC '94, Sec 3), constructed
 * elementary integrals (an algebraic part plus logs of known generators, and
 * torsion of every order 2g + 1 up to genus 6), even-degree curves through a
 * rational root and through a root over Q(theta), residue fields of degree 2
 * and 4, non-elementarity certificates of all three kinds, declines, and the
 * Automatic cascade stage (gate, decision predicate). */
#include "bertrand_test_utils.h"

static const char* elementary[] = {
    /* paper Sec 3.1, 3.3 */
    "(2 + 21 x^5 + 12 x^2 + 5 x^4 + 2 x - 3 x^3)/(2 x Sqrt[x^3 + 1])",
    "(5 x^9 - 5 x^6 + 9 x^5 - 5 x^4 - x^2 + 1)/((x^5 - x^2 + x - 1) Sqrt[x^5 + x - 1])",
    "(29 x^44 - 21 x^40 + 51 x^37 - 35 x^33 + 22 x^30 - 94 x^26 + 39 x^25 - 29 x^23 + 48 x^22 - 23 x^21"
    " - 66 x^19 + 32 x^18 - 22 x^16 + 34 x^15 - 16 x^14 + 44 x^8 - 42 x^7 + 10 x^6 + 22 x^5 - 22 x^4"
    " + 10 x^3 - 2 x^2)/((2 x^21 + 2 x^14 - 4 x^3 + 2 x^2 - 2) Sqrt[x^19 + x^12 - 2 x + 1])",
    "1/(x Sqrt[x^3 + 1])",
    /* algebraic part only */
    "D[(x^2 + 1) Sqrt[x^5 + 3 x + 1], x]",
    "D[Sqrt[x^3 - x + 2]/(x - 1)^2, x]",
    "D[x Sqrt[x^7 + 1]/(x^2 + 3), x]",
    /* algebraic part plus a log of an arbitrary generator u + v y */
    "D[x Sqrt[x^5 + 2] + Log[(1 + x Sqrt[x^5 + 2])/(1 - x Sqrt[x^5 + 2])], x]",
    "D[Log[(x^2 + 3 + Sqrt[x^3 + 5])/(x^2 + 3 - Sqrt[x^3 + 5])], x]",
    "D[2 Log[(x - 2 Sqrt[x^5 - x + 7])/(x + 2 Sqrt[x^5 - x + 7])] + 3/2 Log[(x^3 + Sqrt[x^5 - x + 7])/(x^3 - Sqrt[x^5 - x + 7])], x]",
    /* torsion of order 2g + 1: f = u^2 - x^(2g+1), the divisor (0, u(0)) */
    "D[Log[(x + 2 + Sqrt[(x + 2)^2 - x^3])/(x + 2 - Sqrt[(x + 2)^2 - x^3])], x]",
    "D[Log[(x^2 - x + 3 + Sqrt[(x^2 - x + 3)^2 - x^5])/(x^2 - x + 3 - Sqrt[(x^2 - x + 3)^2 - x^5])], x]",
    "D[Log[(2 x^3 + x + 1 + Sqrt[(2 x^3 + x + 1)^2 - x^7])/(2 x^3 + x + 1 - Sqrt[(2 x^3 + x + 1)^2 - x^7])], x]",
    "D[Log[(x^4 + 1 + Sqrt[(x^4 + 1)^2 - x^9])/(x^4 + 1 - Sqrt[(x^4 + 1)^2 - x^9])], x]",
    "D[Log[(x^5 - 2 x + 1 + Sqrt[(x^5 - 2 x + 1)^2 - x^11])/(x^5 - 2 x + 1 - Sqrt[(x^5 - 2 x + 1)^2 - x^11])], x]",
    "D[Log[(x^6 + x^3 + 1 + Sqrt[(x^6 + x^3 + 1)^2 - x^13])/(x^6 + x^3 + 1 - Sqrt[(x^6 + x^3 + 1)^2 - x^13])], x]",
    /* the same divisor scaled: a residue 1/n of a torsion point (order 5) */
    "1/5 D[Log[(x^2 - x + 3 + Sqrt[(x^2 - x + 3)^2 - x^5])/(x^2 - x + 3 - Sqrt[(x^2 - x + 3)^2 - x^5])], x]",
    /* a rational part beside the hyperelliptic one */
    "1/(x^2 + 1) + (2 + 21 x^5 + 12 x^2 + 5 x^4 + 2 x - 3 x^3)/(2 x Sqrt[x^3 + 1])",
    /* square content in the radicand */
    "D[(x^2 + 1) Sqrt[(x^3 + 1) (x + 4)^2] + Log[(1 - Sqrt[(x^3 + 1) (x + 4)^2]/(x + 4))/(1 + Sqrt[(x^3 + 1) (x + 4)^2]/(x + 4))], x]",
    /* even degree, a rational root moved to infinity */
    "x/Sqrt[x^4 - 1]",
    "D[Log[(x^2 + Sqrt[x^4 - 1])/(x^2 - Sqrt[x^4 - 1])] + Sqrt[x^4 - 1]/x, x]",
    "D[Log[x^3 + Sqrt[x^6 - 1]], x]",
    /* even degree, a root over Q(theta) */
    "(x^2 - 1)/((x^2 + 1) Sqrt[x^4 + 1])",
    "(x^2 + 1)/((x^2 - 1) Sqrt[x^4 + 1])",
    "(x^2 - 1)/((x^2 + 1) Sqrt[x^4 + x^2 + 1])",
    "x/Sqrt[x^4 + 2 x^2 + 3]",
    /* residues +-Sqrt[2] (Q(Sqrt[2])), +-Sqrt[3] on genus 2: Galois-conjugate log pairs
       Sqrt[d] (Log[g(Sqrt[d])/g'(Sqrt[d])] - Log[g(-Sqrt[d])/g'(-Sqrt[d])]), differentiated over Q */
    "(-16*x*Sqrt[1 + x^3] - 12*x^2*Sqrt[1 + x^3] - 4*x^4*Sqrt[1 + x^3] + 12*x^5*Sqrt[1 + x^3])/"
    "(-1 + 6*x^2 + x^3 - x^4 + 8*x^5 + x^6 - x^7 + 2*x^8 - x^9)",
    "(-12 - 18*x + 30*x^2 + 18*x^3 - 36*x^4 - 24*x^5 + 12*x^6 - 54*x^7 - 6*x^9 + 18*x^10) Sqrt[1 + x + x^5]/"
    "(-1 - 3*x + 3*x^2 + 11*x^3 - x^4 - 8*x^5 + 2*x^6 + 15*x^7 + 11*x^8 - 6*x^9 + x^10 + 3*x^11 + 6*x^12 - x^13 + 2*x^14 - x^15)",
    /* regression: a bad prime (Q with repeated roots mod 41) passed the good-prime
       test, the image was no Mumford pair, and the screen "refuted" a principal
       divisor -- a false certificate (GeneralisedGoursat corpus, klein-007) */
    /* nested radicals, flattened by Unnest.m first: u = Sqrt[x] (paper Sec 3.3
       pulled back), u = x^(1/3), and an even-degree image over Q(theta) */
    "(1 - x - 5*x^2 + 9*x^(5/2) - 5*x^3 + 5*x^(9/2))/(2*Sqrt[x]*Sqrt[-1 + Sqrt[x] + x^(5/2)]*(-1 + Sqrt[x] - x + x^(5/2)))",
    "(1 - x^(2/3) - 5*x^(4/3) + 9*x^(5/3) - 5*x^2 + 5*x^3)/(3*x^(2/3)*Sqrt[-1 + x^(1/3) + x^(5/3)]*(-1 + x^(1/3) - x^(2/3) + x^(5/3)))",
    "1/(2 Sqrt[x^2 + 10 x - 96 Sqrt[x] - 71])",
    "Sqrt[x]/Sqrt[1 + x^(3/2)]",
    "(-624 + 6060*x - 10200*x^2 + 14307*x^3 - 9645*x^4 + 6378*x^5 - 2130*x^6 + 1335*x^7 - 9*x^8)/(Sqrt[-1 + 4*x - x^2 - 2*x^3]*(4240 - 8768*x + 16296*x^2 - 13888*x^3 + 12873*x^4 - 5852*x^5 + 4606*x^6 - 732*x^7 + 585*x^8))",
    NULL
};

static const char* nonelem[] = {
    "1/((x^2 + 1) Sqrt[x^5 - x - 1])",          /* paper Sec 3.2: infinite order */
    "1/((x^2 - 2) Sqrt[x^3 + 1])",               /* residues in Q(Sqrt[2]), infinite order */
    "1/Sqrt[x^3 + 1]",                           /* first kind */
    "1/Sqrt[x^5 + x + 3]",
    "x/Sqrt[x^5 + x + 3]",
    "x/Sqrt[x^3 + 1]",                           /* second kind at infinity */
    "x^3/Sqrt[x^5 + 1]",
    "Sqrt[x^3 + 1]",
    "Sqrt[x^3 + 1]/x^2",
    "1/Sqrt[x^4 + 1]",                           /* even degree, first kind */
    "1/((x - 3) Sqrt[x^3 + 2])",
    "1/(x Sqrt[x^5 + 1]) + 1/Sqrt[x^5 + 1]",     /* torsion log part plus a first-kind remainder */
    "(2 + 21 x^5 + 12 x^2 + 5 x^4 + 2 x - 3 x^3)/(2 x Sqrt[(x^3 + 1) (x + 4)^2])",   /* Sec 3.1 over x + 4 (Trager agrees) */
    "1/Sqrt[x^3 + Sqrt[x]]",                     /* nested: first kind after unnesting */
    "x/(Sqrt[1 + x^2] Sqrt[3 + Sqrt[1 + x^2] + (1 + x^2)^(5/2)])",   /* nested, conic parametrisation */
    NULL
};

static const char* declines[] = {
    "1/Sqrt[x^2 + 1]",                           /* genus 0 */
    "x Sqrt[(x - 1)^2 (x + 2)]",                 /* genus 0 after the square content */
    "1/(x^3 + 1)^(1/3)",                         /* not a square root */
    "Sqrt[x] + Sqrt[x^3 + 1]",                   /* two radicands */
    "1/Sqrt[x^3 + a]",                           /* a parameter */
    "1/(x Sqrt[x^3 + Sqrt[2]])",                 /* an algebraic constant */
    "Sin[x]/Sqrt[x^3 + 1]",                      /* transcendental */
    "1/(x Sqrt[1 + Sqrt[x]])",                   /* nested, genus 0 after unnesting (Trager's) */
    "1/Sqrt[x + Sqrt[x^3 + 1]]",                 /* nested radicals that Unnest does not flatten */
    NULL
};

int main(void) {
    bt_init();
    int i;
    for (i = 0; elementary[i]; i++) BT_ANTIDERIV(elementary[i]);
    for (i = 0; nonelem[i]; i++) BT_NONELEM(nonelem[i]);
    for (i = 0; declines[i]; i++) BT_DECLINE(declines[i]);

    /* an approximate number: the worker refuses it (Integrate's front end
       rationalises it before any method runs) */
    TR_TRUE("MatchQ[Bertrand`BertrandIntegrate[1/(x Sqrt[x^3 + 1.5]), x], {\"failed\", _String}]");
    /* exact answers: the paper's examples */
    TR_EQ("Integrate[(5 x^9 - 5 x^6 + 9 x^5 - 5 x^4 - x^2 + 1)/((x^5 - x^2 + x - 1) Sqrt[x^5 + x - 1]), x, Method -> \"Bertrand\"]",
          "2 Sqrt[-1 + x + x^5] + Log[(x - Sqrt[-1 + x + x^5])/(x + Sqrt[-1 + x + x^5])]");
    TR_EQ("Integrate[x/Sqrt[x^4 - 1], x, Method -> \"Bertrand\"]", "1/2 Log[x^2 + Sqrt[-1 + x^4]]");
    TR_EQ("Integrate[(x^2 - 1)/((x^2 + 1) Sqrt[x^4 + 1]), x, Method -> \"Bertrand\"]",
          "-ArcTan[(Sqrt[2] x)/Sqrt[1 + x^4]]/Sqrt[2]");
    /* a certificate leaves the call unevaluated */
    TR_TRUE("MatchQ[Quiet[Integrate[1/((x^2 + 1) Sqrt[x^5 - x - 1]), x, Method -> \"Bertrand\"]],"
            " HoldPattern[Integrate[_, x, Method -> \"Bertrand\"]]]");
    /* btUnnested directly: the image of a nested integrand, mapped back and verified */
    TR_TRUE("Module[{f = Sqrt[x]/Sqrt[1 + x^(3/2)], un, F},"
            " un = Unnest`UnnestRadicals[f, x];"
            " F = catchTrager[btUnnested[f, x, un]];"
            " ListQ[un] && !tragerFailQ[F] && PossibleZeroQ[D[F, x] - f]]");
    /* a nested certificate is reported with the image's reason */
    TR_TRUE("StringStartsQ[Bertrand`BertrandIntegrate[1/Sqrt[x^3 + Sqrt[x]], x][[2]], \"after unnesting the radicals: \"]");
    /* the decision predicate */
    TR_FALSE("Bertrand`ElementaryIntegralQ[1/((x^2 + 1) Sqrt[x^5 - x - 1]), x]");
    TR_TRUE("Bertrand`ElementaryIntegralQ[1/(x Sqrt[x^3 + 1]), x]");
    TR_TRUE("MatchQ[Quiet[Bertrand`ElementaryIntegralQ[1/Sqrt[x^2 + 1], x]], _Bertrand`ElementaryIntegralQ]");
    /* the cascade gate */
    TR_TRUE("Integrate`CascadeGateQ[\"Bertrand\", 1/(x Sqrt[x^3 + 1]), x]");
    TR_TRUE("Integrate`CascadeGateQ[\"Bertrand\", x^2 (x^5 + 1)^(3/2) + 1/x, x]");
    TR_FALSE("Integrate`CascadeGateQ[\"Bertrand\", 1/(x^3 + 1)^(1/3), x]");
    TR_FALSE("Integrate`CascadeGateQ[\"Bertrand\", Sqrt[x] + Sqrt[x + 1], x]");
    TR_FALSE("Integrate`CascadeGateQ[\"Bertrand\", Log[x]/Sqrt[x^3 + 1], x]");
    TR_FALSE("Integrate`CascadeGateQ[\"Bertrand\", 1/(x^2 + 1), x]");
    TR_FALSE("Integrate`CascadeGateQ[\"Bertrand\", 1/Sqrt[x^3 + a], x]");
    /* the nested-radical stage's Bertrand gate: outer radicals square roots of one base */
    TR_TRUE("Integrate`CascadeGateQ[\"BertrandNested\", 1/Sqrt[x^3 + Sqrt[x]], x]");
    TR_TRUE("Integrate`CascadeGateQ[\"BertrandNested\", x^(1/3)/Sqrt[1 + x^(1/3) + x^(5/3)], x]");
    TR_FALSE("Integrate`CascadeGateQ[\"BertrandNested\", 1/Sqrt[x^3 + 1], x]");           /* not nested */
    TR_FALSE("Integrate`CascadeGateQ[\"BertrandNested\", (1 + Sqrt[x])^(1/3), x]");        /* outer cube root */
    TR_FALSE("Integrate`CascadeGateQ[\"BertrandNested\", Sqrt[1 + Sqrt[x]] + Sqrt[2 + Sqrt[x]], x]");  /* two outer bases */
    TR_FALSE("Integrate`CascadeGateQ[\"BertrandNested\", Sqrt[a + Sqrt[x]], x]");          /* a parameter */
    TR_FALSE("Integrate`CascadeGateQ[\"BertrandNested\", Sqrt[Sqrt[2] + Sqrt[x]], x]");    /* an algebraic constant */
    /* the cascade's nested stage: Bertrand's answer (the paper's Sec 3.3 under x -> Sqrt[x]) */
    TR_TRUE("Module[{f = (1 - x - 5*x^2 + 9*x^(5/2) - 5*x^3 + 5*x^(9/2))/(2*Sqrt[x]*Sqrt[-1 + Sqrt[x] + x^(5/2)]*(-1 + Sqrt[x] - x + x^(5/2))), F},"
            " F = Integrate[f, x]; FreeQ[F, Integrate] && PossibleZeroQ[D[F, x] - f]]");
    /* ... and a Bertrand certificate there leaves the integral unevaluated */
    TR_TRUE("MatchQ[Quiet[Integrate[1/(2 Sqrt[x] Sqrt[3 + Sqrt[x] + x^(5/2)]), x]], HoldPattern[Integrate[_, x]]]");
    /* the Automatic cascade reaches Bertrand first and keeps its answer */
    TR_EQ("Integrate[(5 x^9 - 5 x^6 + 9 x^5 - 5 x^4 - x^2 + 1)/((x^5 - x^2 + x - 1) Sqrt[x^5 + x - 1]), x]",
          "2 Sqrt[-1 + x + x^5] + Log[(x - Sqrt[-1 + x + x^5])/(x + Sqrt[-1 + x + x^5])]");
    TR_TRUE("MatchQ[Quiet[Integrate[1/((x^2 + 1) Sqrt[x^5 - x - 1]), x]], HoldPattern[Integrate[_, x]]]");
    TR_TRUE("$BertrandCascadeBudget === 10");
    /* the cascade's call leaves a curve needing Q(theta) to Trager; the Method keeps it */
    TR_TRUE("MatchQ[Integrate`BertrandCascade[(x^2 - 1)/((x^2 + 1) Sqrt[x^4 + 1]), x], {\"failed\", _String}]");
    TR_TRUE("!ListQ[Integrate`BertrandCascade[x/Sqrt[x^4 - 1], x]]");             /* a rational root: kept */
    TR_TRUE("!ListQ[Integrate`BertrandCascade[1/(x Sqrt[x^3 + 1]), x]]");          /* odd degree: kept */
    TR_EQ("Integrate[(x^2 - 1)/((x^2 + 1) Sqrt[x^4 + 1]), x]", "-ArcTan[(Sqrt[2] x)/Sqrt[1 + x^4]]/Sqrt[2]");

    printf("bertrand_integrate_tests: %d assertions passed\n", tr_assertions);
    return 0;
}
