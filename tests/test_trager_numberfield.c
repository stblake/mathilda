/* test_trager_numberfield.c -- Trager's algorithm over a general number field
 * of constants (src/internal/trager/Constants.m): nested radicals, Root
 * objects and AlgebraicNumber constants in the integrand, beside the radicals
 * of rationals Phase 4.3 already took.
 *
 * Every antiderivative is checked twice, independently of the package:
 *   - PossibleZeroQ[D[F, x] - f] alone (no numeric backstop, unlike
 *     TR_ANTIDERIV), and
 *   - |D[F, x] - f| < 10^-25 at a real and a complex point with 30-digit
 *     arithmetic (inputs at 40 digits).
 * Non-elementary verdicts are those of TragerIntegrate (the package's own
 * certificates), each a first-kind differential or a residue divisor of
 * infinite order by reduction modulo two primes of degree 1 of the constant
 * field.
 */

#include "trager_test_utils.h"

/* Integrate[f, x, Method -> "Trager"] is a verified antiderivative. */
static void tn_antideriv(const char* f, const char* file, int line) {
    char buf[8192];
    snprintf(buf, sizeof buf,
             "Module[{tnF = Integrate[%s, x, Method -> \"Trager\"], tnD},"
             " tnD = D[tnF, x] - (%s);"
             " FreeQ[tnF, Integrate] && TrueQ[PossibleZeroQ[tnD]] &&"
             " AllTrue[{N[7/3, 40], N[-1/2 + 2 I, 40]},"
             "   TrueQ[Abs[N[tnD /. x -> #, 30]] < 10^-25] &]]",
             f, f);
    tr_eq(buf, "True", file, line);
}
#define TN_ANTIDERIV(f) tn_antideriv((f), __FILE__, __LINE__)

/* TragerIntegrate[f, x] is a "not elementary" certificate. */
static void tn_nonelem(const char* f, const char* file, int line) {
    char buf[4096];
    snprintf(buf, sizeof buf, "First[TragerIntegrate[%s, x]] === \"not elementary\"", f);
    tr_eq(buf, "True", file, line);
}
#define TN_NONELEM(f) tn_nonelem((f), __FILE__, __LINE__)

/* The constant field: generators, dependent atoms, the tower basis. */
static void test_constant_field(void) {
    /* the integrand of the reported example: Sqrt[23 + 17 Sqrt[2]] and
     * Sqrt[82 + 58 Sqrt[2]] lie in Q(Sqrt[2], Sqrt[1 + Sqrt[2]]) */
    TR_EQ("prepareConstantField[(1 + 6 Sqrt[23 + 17 Sqrt[2]] + x)/((6 Sqrt[82 + 58 Sqrt[2]] + 3 Sqrt[1 + Sqrt[2]] x) Sqrt[x^3 - 30 x - 56]), x][\"gens\"]",
          "{Sqrt[2], Sqrt[1 + Sqrt[2]]}");
    /* (3 + Sqrt[2]) Sqrt[1 + Sqrt[2]], derived by hand: (23 + 17 Sqrt[2])/(1 + Sqrt[2]) = (3 + Sqrt[2])^2 */
    TR_TRUE("With[{pc = prepareConstantField[(Sqrt[1 + Sqrt[2]] + Sqrt[23 + 17 Sqrt[2]])/Sqrt[x^3 - 1], x]},"
            " FreeQ[pc[\"f\"], 23 + 17 Sqrt[2]] && RootReduce[Expand[pc[\"f\"] Sqrt[x^3 - 1]] - (4 + Sqrt[2]) Sqrt[1 + Sqrt[2]]] === 0]");
    /* radicals of rationals only: the Phase 4.3 path, untouched */
    TR_EQ("prepareConstantField[Sqrt[2]/Sqrt[x^3 + 1], x]", "None");
    /* a Root generator, and an AlgebraicNumber written in its generator */
    TR_EQ("prepareConstantField[1/((x - Root[#^3 - # - 1 &, 1]) Sqrt[x^2 + 1]), x][\"gens\"]",
          "{Root[#1^3 - #1 - 1 &, 1]}");
    TR_TRUE("FreeQ[prepareConstantField[AlgebraicNumber[Sqrt[2], {1, 1}]/Sqrt[x^3 + 1], x][\"f\"], AlgebraicNumber]");
    /* the tower basis and the read-back: [K : Q] = 4, and the generator of K
     * reads back as the constant it stands for */
    TR_EQ("constTowerMonomials[{Sqrt[2], Sqrt[1 + Sqrt[2]]}]",
          "{1, Sqrt[1 + Sqrt[2]], Sqrt[2], Sqrt[2] Sqrt[1 + Sqrt[2]]}");
    TR_TRUE("Block[{tragerGeneralConstants = True, tragerAlgConstants = {Sqrt[2], Sqrt[1 + Sqrt[2]]}},"
            " With[{F = constNF[]}, RootReduce[constFieldReadback[F, F[\"t\"]] - F[\"theta\"]] === 0 &&"
            " kc[fieldQ[], Sqrt[1 + Sqrt[2]]^2 - 1 - Sqrt[2]] === 0]]");
    /* an atom outside the declared field is refused, never a wrong reduction
     * (an invariant failure: every atom of the data is in the field) */
    TR_TRUE("Block[{tragerGeneralConstants = True, tragerAlgConstants = {Sqrt[2], Sqrt[1 + Sqrt[2]]}},"
            " First[catchTrager[kc[fieldQ[], x + Sqrt[3]]]] === \"Internal\"]");
}

static void test_elementary(void) {
    /* the reported example: elliptic curve y^2 = x^3 - 30 x - 56 over
     * K = Q(Sqrt[1 + Sqrt[2]]), four dependent constants */
    TN_ANTIDERIV("(34 + 9*Sqrt[2] + 6*Sqrt[23 + 17*Sqrt[2]] + 7*x)/((-26 - 18*Sqrt[2] + 6*Sqrt[82 + 58*Sqrt[2]]"
                 " + 2*(1 + 3*Sqrt[1 + Sqrt[2]])*x + x^2)*Sqrt[-56 - 30*x + x^3])");
    /* genus 0, a nested radical pole */
    TN_ANTIDERIV("1/((x - Sqrt[1 + Sqrt[2]]) Sqrt[x^2 + 1])");
    /* a Root constant (the real root of x^3 - x - 1) */
    TN_ANTIDERIV("1/((x - Root[#^3 - # - 1 &, 1]) Sqrt[x^2 + 1])");
    /* AlgebraicNumber over Q(Sqrt[2]) */
    TN_ANTIDERIV("AlgebraicNumber[Sqrt[2], {1, 1}]/((x - Sqrt[2]) Sqrt[x^2 - 3])");
    /* nested radicals in the pole and in the radicand */
    TN_ANTIDERIV("1/((x - Sqrt[3 + Sqrt[5]]) Sqrt[x^2 + Sqrt[5]])");
    /* an algebraic part only (Hermite reduction over Q(Sqrt[3], Sqrt[2 + Sqrt[3]])) */
    TN_ANTIDERIV("(x + Sqrt[2 + Sqrt[3]])/(x^2 + Sqrt[3] x + 1)^(3/2)");
    /* a radicand over K, logarithmic part over a degree-2 residue field */
    TN_ANTIDERIV("Sqrt[x^2 + Sqrt[1 + Sqrt[2]]]/x");
}

static void test_nonelementary(void) {
    /* first kind: holomorphic differential on an elliptic curve over K */
    TN_NONELEM("1/Sqrt[x^3 - Sqrt[1 + Sqrt[2]] x + 1]");
    /* residue divisors of infinite order (reduction at two degree-1 primes) */
    TN_NONELEM("x/((x - Sqrt[1 + Sqrt[2]]) Sqrt[x^3 + 1])");
    /* dependent atoms: Sqrt[6 + 4 Sqrt[2]] = 2 + Sqrt[2] */
    TN_NONELEM("1/((x - Sqrt[2] - Sqrt[6 + 4 Sqrt[2]]) Sqrt[x^4 + 1])");
}

int main(void) {
    tr_init();
    test_constant_field();
    test_elementary();
    test_nonelementary();
    printf("trager_numberfield_tests: %d assertions passed\n", tr_assertions);
    return 0;
}
