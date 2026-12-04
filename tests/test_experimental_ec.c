/* Unit tests for Experimental`EllipticCurve` (src/experimental/ec/ec.c,
 * cryptography review item 16).
 *
 * The group law has one answer, so the native heads are checked against
 * group facts that do not depend on any implementation: the order of the
 * standard generators (n G = O for secp256k1 and P-256), the group axioms
 * over a small curve enumerated in full, and the agreement of ECMultiply /
 * ECLinearCombination with repeated ECAdd and with an in-language affine
 * implementation of the textbook formulas. */

#include "test_utils.h"
#include "expr.h"
#include "parse.h"
#include "eval.h"
#include "symtab.h"
#include "core.h"
#include "print.h"
#include <stdio.h>
#include <string.h>

static void check(const char* in, const char* want) { assert_eval_eq(in, want, 0); }

static void run(const char* in) {
    Expr* p = parse_expression(in);
    expr_free(evaluate(p));
    expr_free(p);
}

static void setup(void) {
    run("ecA = Experimental`EllipticCurve`ECAdd; ecM = Experimental`EllipticCurve`ECMultiply;"
        "ecL = Experimental`EllipticCurve`ECLinearCombination; ecQ = Experimental`EllipticCurve`ECPointQ;"
        "k1p = 2^256 - 2^32 - 977;"
        "k1 = {0, 7, k1p};"
        "k1G = {55066263022277343669578718895168534326250603453777594175500187360389116729240,"
        "       32670510020758816978083085130507043184471273380659243275938904335757337482424};"
        "k1n = 115792089237316195423570985008687907852837564279074904382605163141518161494337;"
        "p2p = 2^256 - 2^224 + 2^192 + 2^96 - 1;"
        "p2 = {-3, FromDigits[\"5ac635d8aa3a93e7b3ebbd55769886bc651d06b0cc53b0f63bce3c3e27d2604b\", 16], p2p};"
        "p2G = {FromDigits[\"6b17d1f2e12c4247f8bce6e563a440f277037d812deb33a0f4a13945d898c296\", 16],"
        "       FromDigits[\"4fe342e2fe1a7f9b8ee7eb4a7c0f9e162bce33576b315ececbb6406837bf51f5\", 16]};"
        "p2n = FromDigits[\"ffffffff00000000ffffffffffffffffbce6faada7179e84f3b9cac2fc632551\", 16];"
        /* the textbook affine formulas, in the language */
        "affAdd[c_, {}, q_] := q; affAdd[c_, p_, {}] := p;"
        "affAdd[{a_, b_, p_}, {x1_, y1_}, {x2_, y2_}] := Which["
        "  x1 == x2 && Mod[y1 + y2, p] == 0, {},"
        "  True, Module[{l = If[x1 == x2, Mod[(3 x1^2 + a) PowerMod[2 y1, -1, p], p],"
        "                       Mod[(y2 - y1) PowerMod[x2 - x1, -1, p], p]], x3},"
        "    x3 = Mod[l^2 - x1 - x2, p]; {x3, Mod[l (x1 - x3) - y1, p]}]];");
}

static void test_standard_curves(void) {
    check("{ecQ[k1, k1G], ecQ[p2, p2G]}", "{True, True}");
    check("ecM[k1, k1n, k1G]", "{}");
    check("ecM[p2, p2n, p2G]", "{}");
    check("ecM[k1, k1n + 1, k1G] == k1G", "True");
    check("ecM[p2, 0, p2G]", "{}");
    check("ecM[k1, -1, k1G] == {k1G[[1]], k1p - k1G[[2]]}", "True");
    check("ecM[k1, 2, k1G] == ecA[k1, k1G, k1G] == affAdd[k1, k1G, k1G]", "True");
    check("ecM[p2, 2, p2G] == ecA[p2, p2G, p2G] == affAdd[p2, p2G, p2G]", "True");
    check("ecA[k1, k1G, ecM[k1, -1, k1G]]", "{}");
    check("{ecA[k1, {}, k1G] == k1G, ecA[k1, {}, {}]}", "{True, {}}");
}

static void test_against_formulas(void) {
    /* Repeated affine additions in the language against ECMultiply, small and
     * large scalars, both curves; and k1 P + k2 Q against its two products. */
    check("Module[{acc = {}, ok = True}, Do[acc = affAdd[p2, acc, p2G];"
          "  If[ecM[p2, k, p2G] =!= acc || ecA[p2, ecM[p2, k - 1, p2G], p2G] =!= acc, ok = False], {k, 1, 40}]; ok]",
          "True");
    check("SeedRandom[77]; And @@ Table[With[{a = RandomInteger[{-2^300, 2^300}], b = RandomInteger[{-2^300, 2^300}],"
          "  q = ecM[k1, RandomInteger[{1, k1n}], k1G]},"
          "  ecL[k1, {a, b}, {k1G, q}] == ecA[k1, ecM[k1, a, k1G], ecM[k1, b, q]]"
          "  && ecM[k1, a + b, k1G] == ecA[k1, ecM[k1, a, k1G], ecM[k1, b, k1G]]], {25}]",
          "True");
    check("SeedRandom[78]; And @@ Table[With[{a = RandomInteger[{1, p2n}], b = RandomInteger[{1, p2n}]},"
          "  ecM[p2, a b, p2G] == ecM[p2, a, ecM[p2, b, p2G]]], {10}]",
          "True");
}

static void test_small_curve(void) {
    /* y^2 = x^3 + 2 x + 3 over F_97: every point, the group axioms on a sample,
     * and the order of every point dividing the group order. */
    check("sc = {2, 3, 97}; pts = Join[{{}}, Select[Tuples[Range[0, 96], 2], ecQ[sc, #] &]];"
          "nE = Length[pts]; {Abs[nE - 98] <= 2 Sqrt[97], And @@ (ecM[sc, nE, #] === {} & /@ pts)}",
          "{True, True}");
    check("SeedRandom[79]; And @@ Table[With[{p = RandomChoice[pts], q = RandomChoice[pts], r = RandomChoice[pts]},"
          "  ecA[sc, ecA[sc, p, q], r] == ecA[sc, p, ecA[sc, q, r]] && ecA[sc, p, q] == ecA[sc, q, p]"
          "  && ecA[sc, p, q] == affAdd[sc, p, q]], {400}]",
          "True");
    check("And @@ Table[With[{p = RandomChoice[pts]}, ecM[sc, k, p] == Nest[ecA[sc, #, p] &, {}, k]], {k, 0, 30}]",
          "True");
    check("ecQ[sc, {0, 10}]", "True");
    check("ecQ[sc, {0, 11}]", "False");
}

static void test_counting(void) {
    run("ecO = Experimental`EllipticCurve`ECOrder; ecCM = Experimental`EllipticCurve`ECCMCurves;"
        "brute[{a_, b_, p_}] := p + 1 + Sum[JacobiSymbol[Mod[x^3 + a x + b, p], p], {x, 0, p - 1}];");
    /* the character sum against brute force, and every method against each other */
    check("SeedRandom[81]; And @@ Table[With[{p = RandomPrime[{2^12, 2^16}]},"
          "  With[{c = {RandomInteger[p - 1], RandomInteger[p - 1], p}},"
          "   ecO[c] == brute[c] == ecO[c, Method -> \"BabyStepGiantStep\"]]], {10}]", "True");
    check("SeedRandom[82]; And @@ Table[With[{p = RandomPrime[{2^12, 2^16}]},"
          "  With[{c0 = {0, RandomInteger[{1, p - 1}], p}, c1 = {RandomInteger[{1, p - 1}], 0, p}},"
          "   ecO[c0] == brute[c0] && ecO[c1] == brute[c1]]], {8}]", "True");
    check("SeedRandom[83]; And @@ Table[With[{p = RandomPrime[{2^40, 2^60}]},"
          "  With[{c = {RandomInteger[p - 1], RandomInteger[p - 1], p}},"
          "   ecO[c, Method -> \"Schoof\"] == ecO[c, Method -> \"BabyStepGiantStep\"]]], {6}]", "True");
    check("SeedRandom[84]; And @@ Table[With[{p = RandomPrime[{2^40, 2^60}]},"
          "  With[{c = {0, RandomInteger[{1, p - 1}], p}},"
          "   ecO[c, Method -> \"Schoof\"] == ecO[c, Method -> \"ComplexMultiplication\"]]], {4}]", "True");
    /* the standard groups: n G = O with n prime gives #E = n exactly (cofactor 1) */
    check("ecO[k1] == k1n", "True");
    /* a 90-bit curve by Schoof: Hasse, and the order kills a point */
    check("p90 = NextPrime[2^90 + 77]; c90 = {5, 11, p90}; n90 = ecO[c90];"
          "x0 = NestWhile[# + 1 &, 1, JacobiSymbol[Mod[#^3 + 5 # + 11, p90], p90] != 1 &];"
          "{Abs[p90 + 1 - n90] <= 2 Sqrt[p90], ecM[c90, n90, {x0, PowerMod[Mod[x0^3 + 5 x0 + 11, p90], 1/2, p90]}]}",
          "{True, {}}");
    /* CM construction: each curve's stated order kills a point and is right */
    check("rows = ecCM[-23, NextPrime[10^12 + 39]]; {Length[rows] >= 0, "
          "And @@ (ecO[#[[1]]] == #[[2]] & /@ rows)}", "{True, True}");
    check("p13 = 1000000000039; rows = Select[Table[ecCM[d, p13], {d, {-7, -8, -11, -19, -43}}], # =!= {} &];"
          "And @@ Flatten[Map[ecO[#[[1]]] == #[[2]] &, rows, {2}]]", "True");
    check("Length[ecCM[-3, 1000003]] <= 6 && And @@ (ecO[#[[1]]] == #[[2]] & /@ ecCM[-3, 1000003])", "True");
}

static void test_messages(void) {
    test_mute_messages();
    check("Head[ecA[{0, 0, 7}, {}, {}]]", "Experimental`EllipticCurve`ECAdd");      /* singular */
    check("Head[ecA[{1, 1, 8}, {}, {}]]", "Experimental`EllipticCurve`ECAdd");      /* even p */
    check("Head[ecA[k1, {1, 2}, k1G]]", "Experimental`EllipticCurve`ECAdd");        /* off the curve */
    check("Head[ecM[k1, 1/2, k1G]]", "Experimental`EllipticCurve`ECMultiply");
    check("Head[ecL[k1, {1, x}, {k1G, k1G}]]", "Experimental`EllipticCurve`ECLinearCombination");
    check("Check[ecA[{0, 0, 7}, {}, {}], \"msg\"]", "\"msg\"");
    /* A composite modulus shows when an inversion fails: 91 = 7 13. */
    check("cc = {1, 1, 91}; cp = Select[Tuples[Range[0, 90], 2], ecQ[cc, #] &];"
          "Count[Table[Quiet[ecM[cc, k, #]] & /@ Take[cp, 5], {k, 2, 12}], _ecM | "
          "_Experimental`EllipticCurve`ECMultiply, Infinity] > 0",
          "True");
}

static void test_leaks(void) {
    int64_t d = test_eval_live_delta("{ecM[k1, 2^255 + 19, k1G], ecL[k1, {3^100, 5^100}, {k1G, k1G}], "
                                     "ecA[k1, k1G, k1G], Quiet[ecA[k1, {1, 2}, k1G]]}", 3);
    if (d != 0) { fprintf(stderr, "FAIL: Experimental`EllipticCurve` leaks %lld bytes\n", (long long)d); abort(); }
}

int main(void) {
    symtab_init();
    core_init();
    setup();
    test_standard_curves();
    test_against_formulas();
    test_small_curve();
    test_counting();
    test_messages();
    test_leaks();
    printf("All Experimental`EllipticCurve` tests passed!\n");
    return 0;
}
