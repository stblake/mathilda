/* test_bertrand_mumford.c -- Cantor's arithmetic over GF(p) and the
 * characteristic-0 divisor helpers of src/internal/bertrand/Mumford.m.
 *
 * Over GF(p) the Jacobian of a small curve is enumerated by brute force (all
 * reduced Mumford pairs [a, b]: a monic of degree <= g, deg b < deg a,
 * a | b^2 - f), and the group law is checked against it: closure, identity,
 * inverses, commutativity and associativity on all (or sampled) triples,
 * reduced degree <= g, double-and-add against repeated addition, and the
 * baby-step giant-step order against the order by repeated addition and
 * against #J (Lagrange) and the Weil bound. */
#include "bertrand_test_utils.h"

/* The .m definitions the checks share: the brute-force Jacobian of y^2 = f
 * over GF(p) (genus g) and the naive order. */
static const char* JAC_DEFS =
    "btTestJac[f_, g_, p_] := Module[{as, out = {{1, 0}}},"
    "  as = Flatten[Table[If[d == 0, {}, Map[x^d + Total[#*x^Range[0, d - 1]] &,"
    "         Tuples[Range[0, p - 1], d]]], {d, 1, g}], 1];"
    "  Do[Do[If[btPRem[b^2 - f, a, x, p] === 0,"
    "        AppendTo[out, {btPC[a, p], btPC[b, p]}]],"
    "      {b, Map[Total[#*x^Range[0, Exponent[a, x] - 1]] &,"
    "         Tuples[Range[0, p - 1], Exponent[a, x]]]}], {a, as}];"
    "  out];"
    "btTestNaiveOrder[D_, f_, g_, p_] := Module[{X = D, n = 1},"
    "  While[!btCantorZeroQ[X], X = btCantorAdd[X, D, f, g, x, p]; n++]; n];";

static void jacobian_checks(const char* f, int g, int p, int sample) {
    char buf[8192];
    /* the test curve must have good reduction at p (f squarefree mod p) */
    snprintf(buf, sizeof buf, "Mod[Discriminant[%s, x], %d] =!= 0", f, p);
    TR_TRUE(buf);
    /* closure, identity, inverse, commutativity, reduced degree */
    snprintf(buf, sizeof buf,
        "Module[{J = btTestJac[%s, %d, %d], f = btPC[%s, %d], ok = True},"
        "  Do[With[{s = btCantorAdd[A, B, f, %d, x, %d]},"
        "      ok = ok && MemberQ[J, s] && s === btCantorAdd[B, A, f, %d, x, %d] &&"
        "        btDeg[s[[1]], x] <= %d],"
        "    {A, J}, {B, Take[J, Min[Length[J], %d]]}];"
        "  Do[ok = ok && btCantorAdd[A, {1, 0}, f, %d, x, %d] === A &&"
        "      btCantorZeroQ[btCantorAdd[A, btCantorNeg[A, x, %d], f, %d, x, %d]], {A, J}];"
        "  ok]",
        f, g, p, f, p, g, p, g, p, g, sample, g, p, p, g, p);
    TR_TRUE(buf);
    /* associativity on sampled triples */
    snprintf(buf, sizeof buf,
        "Module[{J = btTestJac[%s, %d, %d], f = btPC[%s, %d], ok = True, S},"
        "  S = Take[J, Min[Length[J], %d]];"
        "  Do[ok = ok && btCantorAdd[btCantorAdd[A, B, f, %d, x, %d], Cc, f, %d, x, %d] ==="
        "      btCantorAdd[A, btCantorAdd[B, Cc, f, %d, x, %d], f, %d, x, %d],"
        "    {A, S}, {B, S}, {Cc, S}];"
        "  ok]",
        f, g, p, f, p, sample, g, p, g, p, g, p, g, p);
    TR_TRUE(buf);
    /* orders: BSGS = naive, divides #J, #J within the Weil interval, multiples */
    snprintf(buf, sizeof buf,
        "Module[{J = btTestJac[%s, %d, %d], f = btPC[%s, %d], ok = True, nJ},"
        "  nJ = Length[J];"
        "  ok = (Sqrt[%d] - 1)^(2 %d) <= nJ <= (Sqrt[%d] + 1)^(2 %d) && nJ <= weilBound[%d, %d];"
        "  Do[With[{o = btOrderModP[A, f, %d, x, %d]},"
        "      ok = ok && o === btTestNaiveOrder[A, f, %d, %d] && Mod[nJ, o] === 0 &&"
        "        btCantorZeroQ[btCantorMultiple[A, o, f, %d, x, %d]] &&"
        "        btCantorMultiple[A, 3, f, %d, x, %d] ==="
        "          btCantorAdd[A, btCantorAdd[A, A, f, %d, x, %d], f, %d, x, %d] &&"
        "        btCantorMultiple[A, -2, f, %d, x, %d] ==="
        "          btCantorNeg[btCantorAdd[A, A, f, %d, x, %d], x, %d]],"
        "    {A, J}];"
        "  ok]",
        f, g, p, f, p, p, g, p, g, p, g,
        g, p, g, p, g, p, g, p, g, p, g, p, g, p, g, p, p);
    TR_TRUE(buf);
}

int main(void) {
    bt_init();
    char* r = tr_eval(JAC_DEFS);
    free(r);

    /* GF(p) helpers */
    TR_EQ("btPC[3 x^2 + 1/2 x - 9, 7]", "5 + 4 x + 3 x^2");
    TR_EQ("btPMonic[3 x^2 + 1, x, 7]", "5 + x^2");
    TR_TRUE("Module[{e = btPXGCD[x^5 + 3 x + 1, x^2 + 2, x, 7]},"
            " e[[1]] === 1 && btPC[e[[2]] (x^5 + 3 x + 1) + e[[3]] (x^2 + 2), 7] === 1]");
    TR_EQ("btPXGCD[(x - 1) (x + 2), (x - 1) (x + 3), x, 11][[1]]", "10 + x");

    /* genus 1 (elliptic curves): every point, all triples */
    jacobian_checks("x^3 + x + 1", 1, 5, 100);
    jacobian_checks("x^3 + 2 x + 3", 1, 7, 100);
    jacobian_checks("x^3 - x + 1", 1, 13, 8);
    /* genus 2: the whole Jacobian over GF(3), GF(5) */
    jacobian_checks("x^5 + 2 x + 1", 2, 3, 6);
    jacobian_checks("x^5 + x + 1", 2, 5, 4);
    jacobian_checks("x^5 + 2 x^3 + x + 3", 2, 5, 5);
    jacobian_checks("2 x^5 + x^2 + 1", 2, 3, 6);   /* non-monic f */
    /* genus 3 over GF(3) */
    jacobian_checks("x^7 + x + 2", 3, 3, 4);

    /* Hensel lifting and CRT over Q and over Q(Sqrt[2]) */
    TR_TRUE("Module[{F = fieldQ[], f = x^3 + 1, a = x - 2, b = 3, bn},"
            " bn = btHensel[F, a, b, 5, f, x];"
            " kRem[F, kc[F, bn^2 - f], kc[F, a^5], x] === 0 && kRem[F, bn - b, a, x] === 0 &&"
            " btDeg[bn, x] < 5]");
    TR_TRUE("Module[{F = fieldQ[], f = x^5 + 3, bn},"     /* (1, 2) on y^2 = x^5 + 3 */
            " bn = btHensel[F, x - 1, 2, 7, f, x];"
            " kRem[F, kc[F, bn^2 - f], kc[F, (x - 1)^7], x] === 0]");
    TR_TRUE("Module[{F = fieldNF[t, t^2 - 2, Sqrt[2]], f = x^3 + 2, bn},"   /* (0, Sqrt[2]) */
            " bn = btHensel[F, x, t, 4, f, x];"
            " kRem[F, kc[F, bn^2 - f], x^4, x] === 0]");
    TR_TRUE("btCRT[fieldQ[], {x - 2, 3}, {1, 0}, x] === {x - 2, 3}");
    TR_TRUE("Module[{F = fieldQ[], f = x^3 + 1, D},"   /* (2, 3) + (0, 1) */
            " D = btCRT[F, {x - 2, 3}, {x, 1}, x];"
            " btDivisorQ[F, D, f, x] && kRem[F, D[[2]], x - 2, x] === 3 && kRem[F, D[[2]], x, x] === 1]");
    TR_FALSE("btDivisorQ[fieldQ[], {x - 2, 2}, x^3 + 1, x]");

    /* the principal generator: n D principal, the norm identity */
    TR_TRUE("Module[{F = fieldQ[], f = x^3 + 1, g},"   /* 3 [x, 1] is principal (paper, Sec 3.1) */
            " g = btGenerator[F, x, 1, 3, f, x];"
            " ListQ[g] && btDeg[kc[F, g[[1]]^2 - f g[[2]]^2], x] === 3 &&"
            " PolynomialRemainder[Expand[g[[1]]^2 - f g[[2]]^2], x^3, x] === 0]");
    TR_EQ("btGenerator[fieldQ[], x, 1, 2, x^3 + 1, x]", "None");
    TR_EQ("btGenerator[fieldQ[], x, 1, 1, x^3 + 1, x]", "None");
    /* genus 2, order 5 of the Weierstrass-point-free family f = u^2 - x^5 */
    TR_TRUE("Module[{F = fieldQ[], f = Expand[(1 + x + x^2)^2 - x^5], g},"
            " g = btGenerator[F, x, 1, 5, f, x];"
            " ListQ[g] && Expand[g[[1]]^2 - f g[[2]]^2] === Expand[x^5 Coefficient[Expand[g[[1]]^2 - f g[[2]]^2], x, 5]]]");
    TR_EQ("btGenerator[fieldQ[], x, 1, 4, Expand[(1 + x + x^2)^2 - x^5], x]", "None");

    /* composition and reduction separately: (0,1) + (0,1) on y^2 = x^3 + 1 over GF(7) */
    TR_TRUE("Module[{c = btCantorCompose[{x, 1}, {x, 1}, x^3 + 1, x, 7]},"
            " c[[1]] === x^2 && btPRem[c[[2]]^2 - (x^3 + 1), x^2, x, 7] === 0 &&"
            " btCantorReduce[c, x^3 + 1, 1, x, 7] === btCantorAdd[{x, 1}, {x, 1}, x^3 + 1, 1, x, 7]]");
    TR_EQ("btCantorReduce[{1, 0}, x^3 + 1, 1, x, 7]", "{1, 0}");
    TR_EQ("btPQuo[x^5 + 3 x + 1, x^2 + 2, x, 7]", "5 x + x^3");
    TR_EQ("btPRem[x^5 + 3 x + 1, x^2 + 2, x, 7]", "1");
    /* the inverse modulo a polynomial over Q and over Q(Sqrt[2]) */
    TR_EQ("Module[{F = fieldQ[]}, kRem[F, kc[F, btModInverse[F, x + 1, x^2 + 1, x] (x + 1)], x^2 + 1, x]]", "1");
    TR_EQ("Module[{F = fieldNF[t, t^2 - 2, Sqrt[2]]}, kRem[F, kc[F, btModInverse[F, x + t, x^2 - 3, x] (x + t)], x^2 - 3, x]]", "1");
    TR_TRUE("MatchQ[catchTrager[btModInverse[fieldQ[], x - 1, x^2 - 1, x]], tragerFail[\"Internal\", _, _]]");
    /* the package's settings */
    TR_TRUE("btOption[\"FirstPrime\"] === 3 && btOption[\"Primes\"] === 2 && btOption[\"ScreenPrimes\"] === 3 &&"
            " btOption[\"OrbitThreshold\"] === 8");

    printf("bertrand_mumford_tests: %d assertions passed\n", tr_assertions);
    return 0;
}
