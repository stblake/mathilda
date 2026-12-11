/* test_trager_primitive_element.c
 *
 * Root constants without a primitive element from ToNumberField (Trager
 * completeness, item 3; docs/notes/TRAGER_PLAN.md "Root constants without a
 * primitive element").  The compositum of a quintic and a septic Root object
 * (degree 35) is out of ToNumberField's reach.  The constant field is then
 * presented by the field of the integrand's coefficients (constCoefficientField)
 * or by Trager's primitive element (constPrimitiveElement), one Root object;
 * residues +-gamma are decided over the orbit field (quadraticOrbitBasisLogPart).
 */
#include "trager_test_utils.h"

static void test_primitive_element(void) {
    /* Trager's primitive element of Q(r1, r2), degree 35: each generator a
     * polynomial in theta, checked exactly by the minimal polynomials */
    TR_TRUE("Module[{pe = constPrimitiveElement[{Root[#^5 - # - 1 &, 1], Root[#^7 - # - 3 &, 1]}], t},"
            " t = pe[\"t\"]; Exponent[pe[\"mu\"], t] === 35 && Head[pe[\"theta\"]] === Root &&"
            " PolynomialRemainder[Expand[pe[\"reps\"][[1, 2]]^5 - pe[\"reps\"][[1, 2]] - 1], pe[\"mu\"], t] === 0 &&"
            " PolynomialRemainder[Expand[pe[\"reps\"][[2, 2]]^7 - pe[\"reps\"][[2, 2]] - 3], pe[\"mu\"], t] === 0]");
    TR_TRUE("constFieldDegree[{Root[#^5 - # - 1 &, 1], Root[#^7 - # - 3 &, 1]}] === 35");
    /* theta back in the generators: an exact linear identity */
    TR_TRUE("With[{gs = {Root[#^5 - # - 1 &, 1], Root[#^7 - # - 3 &, 1]}}, With[{pe = constPrimitiveElement[gs]},"
            " cpNumZeroQ[constPrimitiveBack[pe, gs], zz, pe[\"theta\"], pe[\"theta\"]]]]");
    /* a generator already in the field: no larger field */
    TR_TRUE("With[{pe = constPrimitiveElement[{Root[#^3 - 2 &, 1], Root[#^3 - 2 &, 1]^2 + 1}]}, Exponent[pe[\"mu\"], pe[\"t\"]] === 3]");
    /* the field of the coefficients: the one constant c = -r1 r2, its own
     * minimal polynomial of degree 35 (3-digit coefficients) */
    TR_TRUE("With[{cf = constCoefficientField[1/((x - Root[#^5 - # - 1 &, 1] Root[#^7 - # - 3 &, 1]) Sqrt[x^3 + 1]), x]},"
            " AssociationQ[cf] && Length[cf[\"gens\"]] === 1 && Head[cf[\"gens\"][[1]]] === Root &&"
            " Max[Abs[CoefficientList[cf[\"gens\"][[1, 1]][zz], zz]]] < 1000]");
}

static void test_witness(void) {
    /* formerly Trager:algebraic-constant (Constants.m) */
    TR_TRUE("Trager`TragerIntegrate[1/((x - Root[#^5 - # - 1 &, 1] Root[#^7 - # - 3 &, 1] Root[#^5 - 2 # - 1 &, 1]) Sqrt[x^3 + 1]), x][[1]]"
            " === \"not elementary\"");
    /* the old route (every memoised degree cleared -- a memo keyed by Root
     * objects now hits, so the cached degree would skip the site): the site */
    TR_TRUE("Block[{}, tragerOption[\"ConstantPrimitiveElement\"] = False;"
            " DownValues[constFieldDegree] = Select[DownValues[constFieldDegree], !FreeQ[#[[1]], Pattern] || #[[1]] === HoldPattern[constFieldDegree[{}]] &];"
            " With[{r = Trager`TragerIntegrate[1/((x - Root[#^5 - # - 1 &, 1] Root[#^7 - # - 3 &, 1]) Sqrt[x^3 + 1]), x]},"
            "  tragerOption[\"ConstantPrimitiveElement\"] = True; r[[1]] === \"implementation incomplete\"]]");
    /* residues +-gamma over a general constant field of small degree: the
     * orbit field's Q-basis construction */
    TR_TRUE("Trager`TragerIntegrate[1/((x - Root[#^3 - # - 1 &, 1]) Sqrt[x^3 + 1]), x][[1]] === \"not elementary\"");
}

#include <time.h>
#define TC_TIMED(fn) do { clock_t c0 = clock(); fn(); \
    fprintf(stderr, "  %-22s %6.2f s\n", #fn, (double)(clock() - c0) / CLOCKS_PER_SEC); } while (0)

int main(void) {
    tr_init();
    TC_TIMED(test_primitive_element);
    TC_TIMED(test_witness);
    printf("trager_primitive_element: %d assertions passed\n", tr_assertions);
    return 0;
}
