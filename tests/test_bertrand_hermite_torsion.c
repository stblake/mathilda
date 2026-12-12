/* test_bertrand_hermite_torsion.c -- the stages of src/internal/bertrand/
 * between the model and the log part: Model.m (the integrand on y^2 = f),
 * Hermite.m (finite places, branch places and infinity, with the second-kind
 * certificate), Residues.m (R(z) = S(z^2), the +- pairs, the residue divisors
 * and the basis divisors E_i) and Torsion.m (good primes, the two-prime rule,
 * torsion orders of known families and infinite order). */
#include "bertrand_test_utils.h"

/* B w = d(U w)/dx + P/(Q w) exactly, Q squarefree and coprime to f and P, and
 * deg P < deg Q + g (no pole at infinity). */
static const char* HERMITE_DEFS =
    "btTestHermiteOK[B_, f_] := Module[{h = btHermiteReduce[fieldQ[], B, f, x], U, P, Q, g = btGenus[f, x]},"
    "  U = h[\"U\"]; P = h[\"P\"]; Q = h[\"Q\"];"
    "  Together[B - (D[U, x] + U D[f, x]/(2 f)) - P/(Q f)] === 0 &&"
    "  (P === 0 || (Exponent[PolynomialGCD[Q, D[Q, x]], x] === 0 &&"
    "               Exponent[PolynomialGCD[Q, f], x] === 0 &&"
    "               Exponent[PolynomialGCD[Q, P], x] === 0 &&"
    "               (Exponent[P, x] < Exponent[Q, x] + g) === !h[\"SecondKind\"]))];";

static const char* hermite_cases[][2] = {
    /* {B, f}: B w is the hyperelliptic part */
    {"1/x^2", "x^3 + 1"},
    {"1/(x^3 (x - 2)^2)", "x^5 - x + 3"},
    {"(x^4 + 3)/((x^2 + 1)^3 (x + 5))", "x^5 + 2 x^2 - 1"},
    {"x^7", "x^3 + x + 1"},                                       /* pole at infinity only */
    {"(x^9 - 2 x + 1)/(x - 1)^2", "x^5 + x^4 - 3"},
    {"1/(x^3 + 1)^2", "x^3 + 1"},                                  /* branch places: dx/y^3 */
    {"1/(x (x^3 + 1)^3)", "x^3 + 1"},
    {"(1 + x^2)/((x^5 + x - 1) (x^2 + 1)^2)", "x^5 + x - 1"},      /* branch and ordinary */
    {"1/((x^2 - 2)^4 x^3)", "x^7 + 1"},
    {"(3 x^11 + x)/((x + 1)^2 (x - 3)^3)", "x^5 - 7"},
    {"1/(x^4 - 3)", "x^3 - x"},                                    /* already reduced */
    {NULL, NULL}
};

int main(void) {
    bt_init();
    char* r = tr_eval(HERMITE_DEFS);
    free(r);
    char buf[4096];

    /* ---- Model.m ------------------------------------------------------- */
    TR_TRUE("Module[{m = btModel[(2 + 21 x^5 + 12 x^2 + 5 x^4 + 2 x - 3 x^3)/(2 x Sqrt[x^3 + 1]), x]},"
            " m[\"f\"] === 1 + x^3 && m[\"g\"] === 1 && m[\"A\"] === 0 &&"
            " Together[m[\"B\"] - (2 + 2 x + 12 x^2 - 3 x^3 + 5 x^4 + 21 x^5)/(2 x (1 + x^3))] === 0]");
    /* square content and a rational radicand: f is the squarefree part, A + B w the integrand */
    TR_TRUE("Module[{f0 = x Sqrt[(x^3 + 1) (x - 2)^2/(x - 1)^2] + 1/(x + 1), m},"
            " m = btModel[f0, x];"
            " m[\"f\"] === 1 + x^3 && PossibleZeroQ[m[\"A\"] + m[\"B\"] m[\"w\"] - f0]]");
    TR_TRUE("Module[{f0 = x^2 Sqrt[(x^5 + 1) (x + 3)^2] + 1, m},"
            " m = btModel[f0, x];"
            " PossibleZeroQ[m[\"A\"] + m[\"B\"] m[\"w\"] - f0] && Exponent[m[\"f\"], x] === 5]");
    TR_TRUE("MatchQ[catchTrager[btModel[1/Sqrt[x^2 + 1], x]], tragerFail[\"Decline\", _, _]]");      /* genus 0 */
    TR_TRUE("MatchQ[catchTrager[btModel[(x^3 + 1)^(1/3), x]], tragerFail[\"Decline\", _, _]]");      /* not a square root */
    TR_TRUE("MatchQ[catchTrager[btModel[Sqrt[(x^2 + 1)^3 (x - 1)^2], x]], tragerFail[\"Decline\", _, _]]"); /* genus 0 after content */
    TR_EQ("btGenus[x^5 + 1, x]", "2");
    TR_EQ("btGenus[x^6 + 1, x]", "2");
    TR_EQ("btEvenRoot[x^4 - 1, x][\"a\"]", "-1");
    TR_TRUE("Module[{r = btEvenRoot[x^4 + x^2 + 1, x]}, r[\"mu\"] === 1 + x + x^2 && PossibleZeroQ[(r[\"a\"]^2 + r[\"a\"] + 1)]]");
    TR_TRUE("Module[{om = btOddModel[1/x, x^4 - 1, x, 1, t]}, om[\"g\"] === 1 && Exponent[om[\"f\"], t] === 3 &&"
            " Together[om[\"f\"] - t^4 ((1 + 1/t)^4 - 1)] === 0]");

    /* ---- Hermite.m: the reduction identity on many shapes ------------- */
    for (int i = 0; hermite_cases[i][0]; i++) {
        snprintf(buf, sizeof buf, "btTestHermiteOK[%s, %s]", hermite_cases[i][0], hermite_cases[i][1]);
        TR_TRUE(buf);
    }
    TR_EQ("btSquareFree[fieldQ[], (x - 1)^3 (x^2 + 1) x^2, x]", "{{1 + x^2, 1}, {x, 2}, {-1 + x, 3}}");
    TR_EQ("btSquareFree[fieldQ[], 5, x]", "{}");
    TR_TRUE("Module[{F = fieldNF[t, t^2 - 2, Sqrt[2]]},"
            " btSquareFree[F, kc[F, (x - t)^2 (x + 1)], x] === {{1 + x, 1}, {x - t, 2}}]");
    /* the second-kind certificate: x^k dx / y for g <= k <= 2g - 1 */
    TR_TRUE("MatchQ[catchTrager[btHermite[fieldQ[], x/(x^3 + 1), x^3 + 1, x]], tragerFail[\"NonElementary\", _, _]]");
    TR_TRUE("MatchQ[catchTrager[btHermite[fieldQ[], x^3/(x^5 + 1), x^5 + 1, x]], tragerFail[\"NonElementary\", _, _]]");
    TR_TRUE("MatchQ[catchTrager[btHermite[fieldQ[], x^2/(x^5 + 1), x^5 + 1, x]], tragerFail[\"NonElementary\", _, _]]");
    /* below g, and exact derivatives, do not trip it */
    TR_TRUE("btHermite[fieldQ[], x/(x^5 + 1), x^5 + 1, x][\"P\"] === x");
    TR_TRUE("Module[{B = Together[(D[x^2 Sqrt[x^5 + 1], x])/Sqrt[x^5 + 1]]}, btHermite[fieldQ[], B, x^5 + 1, x][\"P\"] === 0]");
    /* Hermite over Q(Sqrt[2]) */
    TR_TRUE("Module[{F = fieldNF[t, t^2 - 2, Sqrt[2]], h},"
            " h = btHermiteReduce[F, 1/(x - t)^2, kc[F, x^3 + t], x];"
            " h[\"Q\"] === x - t && h[\"SecondKind\"]]");

    /* ---- Residues.m ---------------------------------------------------- */
    TR_EQ("btResiduePolynomial[1, x, 1 + x^3, x, Z]", "-1 + Z^2");                  /* paper Sec 3.1 */
    TR_EQ("btResiduePolynomial[1, 1 + x^2, -1 - x + x^5, x, Z]", "-1/4 + Z^2");     /* paper Sec 3.2 */
    TR_EQ("btResiduePolynomial[1, 1, x^3 + 1, x, Z]", "1");
    TR_TRUE("Module[{R = btResiduePolynomial[x + 1, x^2 - 2, x^5 + 3, x, Z]}, Expand[R - (R /. Z -> -Z)] === 0]");
    TR_EQ("btResidueDivisor[fieldQ[], 1, x, 1 + x^3, 1, x]", "{x, 1}");           /* H[1] = [x, 1] */
    TR_EQ("btResidueDivisor[fieldQ[], 1, x, 1 + x^3, -1, x]", "{x, -1}");
    TR_EQ("btResidueDivisor[fieldQ[], 1, 1 + x^2, -1 - x + x^5, 1/2, x]", "{1 + x^2, -x}");   /* paper: H[1] = [x^2+1, -x] */
    TR_EQ("btPairs[fieldQ[], {1, 3, -1, -3}]", "{{1, 3}, {2, 4}}");
    TR_TRUE("Module[{res = btResidues[fieldQ[], 1, x, 1 + x^3, x]},"
            " res[\"basis\"] === {1} && res[\"E\"] === {{x, 1}} || res[\"basis\"] === {-1} && res[\"E\"] === {{x, -1}}]");
    /* residues +-Sqrt[2]: a quadratic residue field, the pair found, E_i a divisor */
    TR_TRUE("Module[{res = btResidues[fieldQ[], 1, x^2 - 2, x^3 + 1, x], F},"
            " F = res[\"F\"]; F[\"Type\"] === \"NF\" && Length[res[\"E\"]] === Length[res[\"basis\"]] &&"
            " AllTrue[res[\"E\"], btDivisorQ[F, #, res[\"f\"], x] &]]");
    /* a basis divisor with coefficient 2 and -1 is lifted and glued */
    TR_TRUE("Module[{F = fieldQ[], f = x^3 + 1, H, E},"
            " H = {{x - 2, 3}, {x, 1}};"
            " E = btBasisDivisor[F, H, {2, -1}, f, x];"
            " btDivisorQ[F, E, f, x] && E[[1]] === Expand[(x - 2)^2 x] && kRem[F, E[[2]], x, x] === -1]");

    /* ---- Torsion.m ----------------------------------------------------- */
    TR_EQ("btCombineOrders[{3, 5}, {5, 71}]", "Infinity");           /* paper Sec 3.2 */
    TR_EQ("btCombineOrders[{3, 3}, {5, 3}]", "3");
    TR_EQ("btCombineOrders[{3, 2}, {5, 6}]", "6");                   /* the 3-part lives in o2 */
    TR_EQ("btCombineOrders[{5, 6}, {7, 6}]", "6");
    TR_EQ("btCombineOrders[{3, 4}, {5, 4}]", "4");
    TR_EQ("btCombineOrders[{3, 10}, {7, 2}]", "Infinity");
    TR_EQ("btFieldRho[fieldQ[], 7]", "None");
    TR_TRUE("Module[{r = btFieldRho[fieldNF[t, t^2 - 2, Sqrt[2]], 7]}, IntegerQ[r] && Mod[r^2 - 2, 7] === 0]");
    TR_EQ("btFieldRho[fieldNF[t, t^2 - 2, Sqrt[2]], 5]", "$Failed");  /* 2 is not a square mod 5 */
    TR_EQ("btGoodPrimeData[fieldQ[], x^5 + x + 1, {}, x, 3]", "None"); /* bad reduction at 3 */
    TR_TRUE("AssociationQ[btGoodPrimeData[fieldQ[], x^5 + x + 1, {}, x, 5]]");
    TR_TRUE("Module[{gp = btGoodPrimes[fieldQ[], x^3 + 1, {{x, 1}}, x, 2]}, Length[gp] === 2 && gp[[1, \"p\"]] =!= gp[[2, \"p\"]]]");
    /* paper Sec 3.1: [x, 1] on y^2 = x^3 + 1 has order 3 */
    TR_EQ("btTorsionOrders[fieldQ[], x^3 + 1, {{x, 1}}, x]", "{3}");
    /* the family f = u^2 - x^(2g+1): (0, u(0)) has order exactly 2g + 1 */
    TR_EQ("btTorsionOrders[fieldQ[], Expand[(x + 2)^2 - x^3], {{x, 2}}, x]", "{3}");
    TR_EQ("btTorsionOrders[fieldQ[], Expand[(x^2 - x + 3)^2 - x^5], {{x, 3}}, x]", "{5}");
    TR_EQ("btTorsionOrders[fieldQ[], Expand[(2 x^3 + x + 1)^2 - x^7], {{x, 1}}, x]", "{7}");
    TR_EQ("btTorsionOrders[fieldQ[], Expand[(x^4 - x^3 + 2 x + 5)^2 - 3 x^9], {{x, 5}}, x]", "{9}");
    /* paper Sec 3.2: the divisor of 1/((x^2+1) y), y^2 = x^5 - x - 1, has infinite order */
    TR_TRUE("Module[{res = btResidues[fieldQ[], 1, 1 + x^2, -1 - x + x^5, x]},"
            " MatchQ[catchTrager[btTorsionOrders[res[\"F\"], res[\"f\"], res[\"E\"], x]],"
            "        tragerFail[\"NonElementary\", _, _]]]");
    /* btTorsionOrdersAt: the same orders from the good-prime records */
    TR_TRUE("Module[{f = Expand[(x^2 - x + 3)^2 - x^5], gps},"
            " gps = btGoodPrimes[fieldQ[], f, {{x, 3}}, x, 5];"
            " btTorsionOrdersAt[gps, 2, x, 1] === {5}]");
    /* btCombinationOrder: Sum m_k H_k from the reductions only (adversarial
       B09: |m_k| ~ 7 10^13 was built in characteristic 0 and aborted GMP) */
    TR_TRUE("btCombinationOrder[fieldQ[], Expand[(x^2 - x + 3)^2 - x^5], {{x, 3}, {x, 3}}, {5, -3}, x] === {5}");
    TR_TRUE("btCombinationOrder[fieldQ[], Expand[(x^2 - x + 3)^2 - x^5], {{x, 3}}, {66998598342629}, x] === {5}");
    TR_TRUE("btCombinationOrder[fieldQ[], Expand[(x^2 - x + 3)^2 - x^5], {{x, 3}}, {10}, x] === {1}");
    TR_TRUE("Module[{res = btResidues[fieldQ[], 1, 1 + x^2, -1 - x + x^5, x]},"
            " MatchQ[catchTrager[btCombinationOrder[res[\"F\"], res[\"f\"], res[\"E\"], {123456789012345}, x]],"
            "        tragerFail[\"NonElementary\", _, _]]]");
    /* btOrderModP on the reduction of a torsion point agrees with the order */
    TR_EQ("btOrderModP[{x, 3}, btPC[Expand[(x^2 - x + 3)^2 - x^5], 7], 2, x, 7]", "5");

    /* btCandidateOrder: one search at p1, multiples o1 p1^a tested at p2 */
    TR_TRUE("Module[{f = Expand[(x^2 - x + 3)^2 - x^5]},"
            " btCandidateOrder[5, 7, {x, 3}, btPC[f, 11], 2, x, 11] === 5]");
    TR_TRUE("Module[{f = Expand[(x^2 - x + 3)^2 - x^5]},"     /* the order is 5, not 1: o1 = 1 is lifted to 5^1 only if p1 = 5 */
            " btCandidateOrder[1, 5, {x, 3}, btPC[f, 11], 2, x, 11] === 5]");
    TR_EQ("btCandidateOrder[2, 7, {x, 3}, btPC[Expand[(x^2 - x + 3)^2 - x^5], 11], 2, x, 11]", "Infinity");
    /* the screen: a coincidental candidate is refuted at a further prime (1/((x^3 - 2) y), y^2 = x^5 + 1) */
    TR_TRUE("MatchQ[Bertrand`BertrandIntegrate[1/((x^3 - 2) Sqrt[x^5 + 1]), x], {\"not elementary\", _}]");
    /* the residue polynomial over a number field by traces = the resultant over Q */
    TR_TRUE("Module[{F = fieldNF[s, s^2 - 2, Sqrt[2]], P = x + 1, Q = x^2 + x - 3, f = x^5 + x + 1, R1, R2},"
            " R1 = btResiduePolynomialOver[F, P, Q, f, x, Z]; R2 = btResiduePolynomial[P, Q, f, x, Z];"
            " Expand[R1 - R2] === 0]");
    TR_TRUE("Module[{F = fieldNF[s, s^2 - 2, Sqrt[2]], R},"   /* Q = x^2 - Sqrt[2]: residues +-1/(2 x0 w0) */
            " R = btResiduePolynomialOver[F, 1, x^2 - s, x^3 + 1, x, Z];"
            " Exponent[R, Z] === 4 && FreeQ[R, x]]");
    /* orbit factors: even factors weigh 1/2, a factor and its negative one representative */
    TR_EQ("btOrbitFactors[Expand[(Z^2 - 2) (Z - 1) (Z + 1) (Z^2 + Z + 1) (Z^2 - Z + 1)], Z]",
          "{{-1 + Z, 1}, {-2 + Z^2, 1/2}, {1 - Z + Z^2, 1}}");
    /* the per-orbit log part: residues +-Sqrt[2] (a degree-2 orbit), verified */
    TR_TRUE("Module[{f = x^3 + 1, h, R, orb},"
            " h = btHermite[fieldQ[], Together[(-16 x - 12 x^2 - 4 x^4 + 12 x^5)/(-1 + 6 x^2 + x^3 - x^4 + 8 x^5 + x^6 - x^7 + 2 x^8 - x^9)],"
            "   f, x];"
            " R = btResiduePolynomial[h[\"P\"], h[\"Q\"], f, x, Z];"
            " orb = btOrbitLogPart[h[\"P\"], h[\"Q\"], f, x, R, Z];"
            " ListQ[orb] && Length[orb] === 1 && orb[[1, \"q\"]] === -2 + Z^2]");
    /* Delta(f_k) for a non-even factor and the trace certificate */
    TR_TRUE("Module[{K = fieldQ[], D1},"
            " D1 = btFactorDivisor[K, 1, x, 1 + x^3, Z - 1, Z, x];"
            " D1 === {x, 1}]");
    TR_TRUE("MatchQ[catchTrager[btTraceCertificate[1, x^3 - 2, x^5 + 1, x,"
            "   btResiduePolynomial[1, x^3 - 2, x^5 + 1, x, Z], Z]], tragerFail[\"NonElementary\", _, _]]");
    TR_TRUE("catchTrager[btTraceCertificate[1, x, 1 + x^3, x, -1 + Z^2, Z]] === Null");   /* torsion: no verdict */

    /* btNumDen: monic denominator, over Q and Q(Sqrt[2]) */
    TR_EQ("btNumDen[fieldQ[], (x + 1)/(2 x^2 - 4), x]", "{1/2 + 1/2 x, -2 + x^2}");
    TR_TRUE("Module[{F = fieldNF[t, t^2 - 2, Sqrt[2]], nd}, nd = btNumDen[F, 1/(t x + 1), x];"
            " kLC[F, nd[[2]], x] === 1 && kc[F, nd[[1]] (t x + 1) - nd[[2]]] === 0]");
    /* the orbit field of a linear and of a quadratic factor */
    TR_EQ("btOrbitField[Z - 3/2, Z, t][\"alpha\"]", "3/2");
    TR_TRUE("Module[{o = btOrbitField[Z^2 - 2, Z, t]}, o[\"F\"][\"Type\"] === \"NF\" && o[\"alpha\"] === t]");
    /* the exact residual: dx/(x y) on y^2 = x^3 + 1 is (1/3) dlog of the generator of 3 [x, 1];
       (1 + x)/(x y) adds dx/y, a nonzero holomorphic leftover: a certificate */
    TR_TRUE("Module[{g = btGenerator[fieldQ[], x, 1, 3, x^3 + 1, x]},"
            " btResidual[fieldQ[], 1, x, {{1/3, g[[1]], g[[2]]}}, x^3 + 1, x]]");
    TR_TRUE("Module[{g = btGenerator[fieldQ[], x, 1, 3, x^3 + 1, x]},"
            " MatchQ[catchTrager[btResidual[fieldQ[], 1 + x, x, {{1/3, g[[1]], g[[2]]}}, x^3 + 1, x]],"
            "   tragerFail[\"NonElementary\", _, _]]]");
    /* the residue field over Q(theta): rational residues give Q(theta) itself; irrational ones a tower */
    TR_TRUE("Module[{F0 = fieldNF[s, s^2 + s + 1, -1/2 + I Sqrt[3]/2], r},"
            " r = btResidueFieldOver[F0, Z^2 - 1, Z, t];"
            " r[\"F\"][\"mu\"] === 1 + t + t^2 && Sort[r[\"roots\"]] === {-1, 1}]");
    TR_TRUE("Module[{F0 = fieldNF[s, s^2 + s + 1, -1/2 + I Sqrt[3]/2], r, L},"
            " r = btResidueFieldOver[F0, Z^2 + 1, Z, t]; L = r[\"F\"];"
            " Exponent[L[\"mu\"], t] === 4 && AllTrue[r[\"roots\"], kc[L, #^2 + 1] === 0 &] &&"
            " kc[L, (s^2 + s + 1) /. r[\"base\"]] === 0]");

    printf("bertrand_hermite_torsion_tests: %d assertions passed\n", tr_assertions);
    return 0;
}
