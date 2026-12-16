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
    printf("trager_adversarial_r5 (%s): %d assertions passed\n", g, tr_assertions);
    return 0;
}
