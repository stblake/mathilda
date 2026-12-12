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

    /* B01 (adversarial fixes B, v0.7079): Bertrand's answers go through the
     * shared continuity repair (RootSumPresent`PresentContinuous).  The
     * realForm of a conjugate log pair, ArcTan[x Sqrt[1 + x^3]/(x - 1)],
     * jumped by Pi at x = 1 where f is smooth; Gunther corpus id 14,
     * -ArcTan[(3 + 2 x)/(2 (1 + x) Sqrt[...])]/2, by Pi/2 at x = -1.  Each
     * repaired answer verifies, and F(b) - F(a) is the integral across the
     * former jump (20 digits). */
    {
        char* r = tr_eval("btJumpOK[f_, F_, a_, b_] := PossibleZeroQ[D[F, x] - f] &&"
                          " Abs[N[(F /. x -> b) - (F /. x -> a), 20] -"
                          " NIntegrate[f, {x, a, b}, WorkingPrecision -> 30]] < 10^-15; True");
        free(r);
    }
    TR_TRUE("With[{f = (-2 - 5 x^3 + 3 x^4)/(Sqrt[1 + x^3] (2 - 4 x + 4 x^2 + 2 x^5))},"
            " btJumpOK[f, Integrate[f, x, Method -> \"Bertrand\"], 0, 3] && btJumpOK[f, Integrate[f, x], 0, 3]]");
    TR_TRUE("With[{f = ((10 x^6 + 27 x^5 + 3 x^4 - 22 x^3 + 14 x^2 + 4 x - 8)/(8 x^7 + 16 x^6 - 8 x^5 - 8 x^4 + 16 x^3"
            " - 8 x^2 - 8 x + 10)) (x^5 - 2 x^3 + 3 x^2 - 2 x - 1)^(-1/2)},"
            " btJumpOK[f, Integrate[f, x, Method -> \"Bertrand\"], -1925/1000, -368/1000]]");
    /* btContinuous directly: the jumping form is repaired, verified; an answer
     * with neither ArcTan nor RootSum is returned as it is */
    TR_TRUE("With[{f = (-2 - 5 x^3 + 3 x^4)/(Sqrt[1 + x^3] (2 - 4 x + 4 x^2 + 2 x^5))},"
            " With[{G = btContinuous[f, ArcTan[x Sqrt[1 + x^3]/(x - 1)], x]},"
            " G =!= ArcTan[x Sqrt[1 + x^3]/(x - 1)] && btJumpOK[f, G, 0, 3]]]");
    TR_TRUE("btContinuous[1/Sqrt[x^3 + 1], Log[x + Sqrt[x^3 + 1]], x] === Log[x + Sqrt[x^3 + 1]]");
    /* B06 (release blocker, v0.7082): Bertrand's answer is c Log[N/conj(N)] with c
     * imaginary over a complex Root of degree 16 (no RootSum, no Complex head);
     * N/conj(N) has modulus one and passes through -1 near x = -0.0524, a jump
     * of 0.10495 where f is smooth.  RealJumps now sees jumps of Log terms with
     * a non-real coefficient, and the cascade's Bertrand call declines an answer
     * seen to jump, so GeneralisedGunther / Trager answer, whatever the load.
     * Method -> "Bertrand" keeps the answer (correct up to a piecewise constant). */
    TR_TRUE("Module[{f = -((48492 + 81/x^10 + 882/x^9 + 5589/x^8 + 25272/x^7 + 75890/x^6 + 148716/x^5"
            " + 192669/x^4 + 194108/x^3 + 192471/x^2 + 146598/x)/((-89280 + 672/x^10 + 3984/x^9 + 5616/x^8"
            " - 60864/x^7 - 411648/x^6 - 1209888/x^5 - 2036992/x^4 - 2092240/x^3 - 1301136/x^2 - 466464/x)"
            " Sqrt[-9 - x^(-3) - 3/x^2 - 3/x] x^2)), r},"
            " r = Integrate`BertrandCascade[f, x];"
            " MatchQ[r, {\"failed\", _String}] && StringContainsQ[r[[2]], \"jumps on the real line\"]]");
    /* the detector on a Log term: I/10 Log[(x - 1 + I)/(x - 1 - I)] jumps by Pi/5
     * at x = 1, where its derivative 1/(5 (1 + (x - 1)^2)) is smooth */
    TR_TRUE("With[{F = I/10 Log[(x - 1 + I)/(x - 1 - I)]}, With[{j = RootSumPresent`RealJumps[Together[D[F, x]], F, x]},"
            " Length[j] === 1 && Abs[j[[1, 1]] - 1] < 10^-6 && Abs[Abs[j[[1, 2]]] - N[Pi/5]] < 10^-6]]");
    /* an orbit term over a complex residue field, RootSum[#^4 + 1/256, ...],
     * jumped where its logand has a pole (Gunther corpus id 319, x = 1.958):
     * now written in real form and repaired (PresentRootSums) */
    TR_TRUE("With[{f = ((-3 x^12 - 43 x^11 - 168 x^10 - 192 x^9 + 142 x^8 + 298 x^7 - 196 x^6 - 404 x^5 + 33 x^4"
            " + 177 x^3 - 4 x^2 - 28 x + 4)/(162 x^14 - 1188 x^13 + 4322 x^12 - 9728 x^11 + 14880 x^10 - 15512 x^9"
            " + 11188 x^8 - 5200 x^7 + 1692 x^6 - 40 x^5 + 58 x^4 - 64 x^3 - 34 x^2 + 4 x + 4))"
            " ((x^3 + 3 x^2 + x - 1)/(x^2 - 2 x + 2))^(-1/2)},"
            " With[{F = Integrate[f, x, Method -> \"Bertrand\"]}, FreeQ[F, RootSum | Complex] && btJumpOK[f, F, 3/2, 5/2]]]");
    /* a continuous answer is left as it was */
    TR_EQ("Integrate[(x^2 - 1)/((x^2 + 1) Sqrt[x^4 + 1]), x, Method -> \"Bertrand\"]",
          "-ArcTan[(Sqrt[2] x)/Sqrt[1 + x^4]]/Sqrt[2]");

    printf("bertrand_integrate_tests: %d assertions passed\n", tr_assertions);
    return 0;
}
