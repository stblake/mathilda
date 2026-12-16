/* test_trager_adversarial_r5.c
 *
 * Regression tests for the fifth adversarial review of the Trager integrator
 * (docs/notes/TRAGER_ADVERSARIAL_R5.md): the routes of v0.7296-v0.7298 --
 * components once over Q(s) (genericComponentAnswer), kLCM modulo mu, and
 * Tuitman over a number field (TuitmanK.m).  Each group is one finding;
 * answers are checked at points of every component (r5Curve).
 */
#include "trager_test_utils.h"

static void define_helpers(void) {
    char* r = tr_eval(
        "Integrate[1/Sqrt[x^3 + 1], x, Method -> \"Trager\"]; "
        "r5dl[u_, F_] := Together[(D[u, x] - D[u, y] D[F, x]/D[F, y])/u]; "
        "r5Curve[f_, F_] := Module[{G = Trager`TragerIntegrateCurve[f, {F, y}, x], d, n = Exponent[F, y]},"
        "  If[ListQ[G], G, d = D[G, x] - D[G, y] D[F, x]/D[F, y] - f;"
        "   Max[Flatten[Table[Abs[Quiet[N[d /. {x -> x0, y -> y0}, 40]]],"
        "     {x0, {2/7, -5/3, 11/4 + I/3}}, {y0, y /. NSolve[(F /. x -> x0) == 0, y, WorkingPrecision -> 60]}]]] < 10^-20]]; "
        "True");
    free(r);
}

/* R5-D01: a certificate on y^4 - 3 Sqrt[2] (x^3 + 1)^2 became an internal
 * failure (generalGoodPrimeBound) when v0.7296 turned every general K0
 * generator into a Root object; only split spellings are converted now. */
static void test_d01(void) {
    TR_TRUE("With[{P1 = y^4 - 3 Sqrt[2] (x^3 + 1)^2},"
            " MatchQ[Trager`TragerIntegrateCurve[1/((x - 2) y) + r5dl[x + y, P1], {P1, y}, x], {\"not elementary\", _}]]");
}

/* R5-A01/A02/A05/A08: the Q(s) route after a short first try, budgeted;
 * guard points where everything is regular; [K:Q] from the generator;
 * theta = c first; logarithms reduced modulo c's polynomial. */
static void test_a(void) {
    TR_TRUE("With[{F = y^6 - Sqrt[2] (x^2 + 1)^2}, r5Curve[r5dl[y^2 + 1, F], F]]");
    TR_TRUE("With[{F = y^4 - I (x^3 + 1)^2}, r5Curve[Together[1/(x^2 - y^2/(x^3 + 1)) + 1/(17 x - 37)], F]]");
    TR_TRUE("MatchQ[Trager`TragerIntegrateCurve[1/(x y), {y^4 - (Sqrt[2] + Sqrt[3]) (x^3 + x)^2, y}, x], {\"not elementary\", _}]");
    TR_TRUE("With[{F = y^4 - 3 Sqrt[2] (x^3 + 1)^2},"
            " With[{G = Trager`TragerIntegrateCurve[r5dl[y^2 - (x^3 + 1), F], {F, y}, x]}, !ListQ[G] && LeafCount[G] <= 20]]");
    TR_TRUE("With[{F = (y^3 + 1)^2 - Sqrt[2] x^2 y^2},"
            " Trager`TragerIntegrateCurve[Together[D[x y, x] - D[x y, y] D[F, x]/D[F, y]], {F, y}, x] === x y]");
}

/* R5-C01: the record over K is memoised per constant field (a stale mu gave
 * declines at good primes); R5-C02: malformed data never crash the entry. */
static void test_c(void) {
    TR_TRUE("With[{g = y^3 + y^2 + Sqrt[2] z^4 + 1},"
            " Block[{Trager`Private`tragerAlgConstants = {Sqrt[2]}}, Trager`Private`tuitmanKLPolynomial[g, y, z, 23, 3]];"
            " Block[{Trager`Private`tragerAlgConstants = {Sqrt[2], Sqrt[3]}},"
            "  Trager`Private`tuitmanKLPolynomial[g, y, z, 23, 3] === {1, -6, 23, 0, 529, -3174, 12167}]]");
    TR_TRUE("Head[AlgebraicCurve[y^3 + z^4 + 1, {z, y}][\"TuitmanLPolynomialData\","
            " {0, 3, 3, 1, {{1}, {0}, {0}, {1}}, Table[{0}, 9], {{0}, {0}, {0}}, Table[{0}, 9], {0, 2, 3}, {1, 0, 1},"
            "  Table[{0}, 27], Table[{0}, 9], {{0}, {0}, {0}}, {{0}, {0}, {0}}, {0}, {1}, {{0, 1}}, {1}, {0, 0, 0}, {0, 0, 0},"
            "  {{1}, {1}, {1}}, {{1}, {1}, {1}}, 0}, 41, 60]] =!= List");
}

/* R5-B01/B02/B03: rc over GF(p) cancelled before mapping the constants and
 * left a fraction with an unmapped Sqrt[2] or I unevaluated; a denominator p
 * divides was read as generalModPRemainderNotPolynomial (or a reduction of
 * the wrong degree, generalGoodPrimeBound) instead of a bad prime. */
static void test_b(void) {
    TR_TRUE("With[{F = y^2 - Expand[(x - I)^2 (x^3 + 1)]},"
            " r5Curve[(1/3) r5dl[y/(x - I) - 1, F] + Together[D[y/(x - I)^2, x] - D[y/(x - I)^2, y] D[F, x]/D[F, y]], F]]");
    TR_TRUE("With[{a = (-1 + Sqrt[-3])/2}, With[{F = y^2 - Expand[(x - a)^2 (x^3 + 1)]},"
            " r5Curve[(1/3) r5dl[y/(x - a) - 1, F] + Together[D[y/(x - a)^2, x] - D[y/(x - a)^2, y] D[F, x]/D[F, y]], F]]]");
    TR_TRUE("MatchQ[Trager`TragerIntegrateCurve[1/y, {y^2 - Expand[(x - Sqrt[2])^2 (x^17 + 3)], y}, x], {\"not elementary\", _}]");
    TR_TRUE("MatchQ[Trager`TragerIntegrateCurve[1/y, {y^2 - Expand[(x - (Sqrt[2] + Sqrt[3]))^2 (x^3 + 1)], y}, x], {\"not elementary\", _}]");
}

/* R5-A03: a Root constant in the equation (its component constants are
 * radicals of the Root); R5-A04: a numeric factor the curve does not carry,
 * pulled out before the constants are declared. */
static void test_a34(void) {
    TR_TRUE("r5Curve[x^2/y, y^4 - Root[#^3 - # - 1 &, 1] (x^3 + 1)^2]");
    TR_TRUE("r5Curve[1/(x y), y^4 - Root[#^3 - # - 1 &, 1] (x^3 + 1)^2]");
    TR_TRUE("r5Curve[18^(1/4) x^2/y, y^4 - 3 Sqrt[2] (x^3 + 1)^2]");
    /* the A04 variant: 18^(1/4) inside the logand splits the curve; the
     * integral on each component, joined by the idempotents */
    TR_TRUE("With[{F = y^4 - 3 Sqrt[2] (x^3 + 1)^2}, r5Curve[r5dl[y - 18^(1/4) x, F], F]]");
    /* R5-D07: y^3/(x (x^3 + 1)^2) = 3 Sqrt[2]/(x y) on the curve: 3611 leaves
     * at v0.7298, 141 since the canonical log coefficients (v0.7301) */
    TR_TRUE("With[{F = y^4 - 3 Sqrt[2] (x^3 + 1)^2}, r5Curve[y^3/(x (x^3 + 1)^2), F] &&"
            " LeafCount[Trager`TragerIntegrateCurve[y^3/(x (x^3 + 1)^2), {F, y}, x]] <= 200]");
}

/* R5-B04/B05/B06/D03: residue fields under Q(i) with no radical constant.
 * fieldOfRoot returned the relative Q[t]/(q) for a Gaussian q, and
 * fieldConstRep read the absent "consts" (Replace[I, Missing[...]]): the trace
 * certificate saw 0/0 functionals and the Q-basis over the splitting field
 * hung (>180 s; now ~1 s).  The rational residue under Q(i) is no longer
 * read over Q (B05a, >300 s -> 6 s). */
static void test_qi(void) {
    TR_TRUE("MatchQ[Trager`TragerIntegrateCurve[1/((x - 3) y), {y^3 + y^2 + Expand[(x - 1)^2 (x - I)^2 (x + 2)], y}, x], {\"not elementary\", _}]");
    TR_TRUE("MatchQ[Trager`TragerIntegrateCurve[1/((x - 2) y), {y^3 + y^2 + Expand[(x^2 + 1) (x - I) (x^3 + 1)], y}, x], {\"not elementary\", _}]");
    TR_TRUE("With[{F = y^3 + y^2 + Expand[(x - I)^2 (x^3 + 1)]}, r5Curve[r5dl[x + y, F] + r5dl[y - x, F], F]]");
}

/* R5-D02: the component -3 I - 3 I x^3 + 3^(3/4) y^2 of y^4 + Sqrt[3] (x^3 + 1)^2
 * is over K0 = Q(I 3^(1/4)) though neither I nor 3^(3/4) is: the Q(s) route
 * maps its monic coefficients whole (and not c's atoms).  >180 s -> <1 s. */
static void test_d02(void) {
    TR_TRUE("r5Curve[1/(x y), y^4 + Sqrt[3] (x^3 + 1)^2]");
    TR_TRUE("With[{P1 = y^4 - 3 Sqrt[2] (x^3 + 1)^2}, r5Curve[1/(x y) + r5dl[x + y, P1], P1]]");
}

/* R5-D04: the residue polynomial over Q(Sqrt[2]) needs Res_x(nrm, Dn) at
 * x-degrees 75 and 26: as a resultant in Q[t, x] 2.4 s per interpolation
 * node, > 180 s in all; natively (FLINT`PolynomialFieldResultant, multimodular
 * with a proven bound) 7 ms per node, 3.3 s in all. */
static void test_d04(void) {
    TR_TRUE("FLINT`PolynomialFieldResultant[3 x^3 + t x + 1/2, x^2 - t/3 x + 5, x, Extension -> {t, t^2 - 2/9}] ==="
            " PolynomialRemainder[Together[Resultant[3 x^3 + t x + 1/2, x^2 - t/3 x + 5, x]], t^2 - 2/9, t]");
    TR_TRUE("With[{F = y^3 + y^2 + Expand[(x^2 - 2) (x - Sqrt[2]) (x^6 + 1)]}, r5Curve[r5dl[x + y, F], F]]");
}

/* R5-B07: a basis divisor 4 delta_1 - 5 delta_2 with delta_2 = 4 P (one
 * place of ramification 4) is 4 div(x + y); its generator was found as
 * (x + y)^4 with 130-digit coefficients (161 s).  Divided by the common
 * factor its ramification carries (reducedResidueDivisors): 3 s, and an
 * 18-leaf answer. */
static void test_b07(void) {
    TR_TRUE("With[{F = y^4 + y^3 + Expand[(x - Sqrt[2])^2 (x^3 + 1)]},"
            " With[{f = r5dl[x + y, F] + Together[D[y/(x - Sqrt[2]), x] - D[y/(x - Sqrt[2]), y] D[F, x]/D[F, y]]},"
            "  r5Curve[f, F] && LeafCount[Trager`TragerIntegrateCurve[f, {F, y}, x]] <= 60]]");
    /* rational residues under 2^(1/3): the residue field is the constant
     * field (constNF[]), not Q with the radical an opaque atom that the native
     * kernels could not read (67 s -> 2.4 s) */
    TR_TRUE("With[{F = y^3 + y^2 + Expand[(x - 2^(1/3))^2 (x^3 + 1)]}, r5Curve[r5dl[x + y, F] + r5dl[y - x, F], F]]");
}

#define R5_GROUP(name, fn) \
    if (all || strcmp(g, name) == 0) { fn(); printf("  %s ok\n", name); fflush(stdout); }

int main(int argc, char** argv) {
    const char* g = argc > 1 ? argv[1] : "all";
    int all = strcmp(g, "all") == 0;
    tr_init();
    define_helpers();
    R5_GROUP("d01", test_d01);
    R5_GROUP("a", test_a);
    R5_GROUP("c", test_c);
    R5_GROUP("b", test_b);
    R5_GROUP("a34", test_a34);
    R5_GROUP("qi", test_qi);
    R5_GROUP("d02", test_d02);
    R5_GROUP("d04", test_d04);
    R5_GROUP("b07", test_b07);
    printf("trager_adversarial_r5 (%s): %d assertions passed\n", g, tr_assertions);
    return 0;
}
