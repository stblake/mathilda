/* test_goursat_reduce_data.c -- the public data of GeneralisedGoursat`
 * GoursatReduce: the "Log" records' reduced rational integrands rho are written
 * in public symbols (GeneralisedGoursat`m, `u, `w), and the second level is
 * exposed as "Level2" (X = H/R, Y = T/(R y), Y^2 = R2(X)), with no symbol of a
 * Private context anywhere in the result. */
#include "trager_test_utils.h"

#define NOPRIV(d) "FreeQ[" d ", s_Symbol /; StringContainsQ[Context[s], \"Private\"]]"

int main(void) {
    tr_init();
    char* r = tr_eval("LoadModule[\"goursat/GeneralisedGoursat.m\"]");
    free(r);
    /* a pseudo-elliptic square root: Goursat's involutions, rho in GeneralisedGoursat`m */
    TR_TRUE("(gr1 = GeneralisedGoursat`GoursatReduce[(t^4 + 2 t^3 - 4)/t^2, (t^2 - 1) (t^2 - 4), t, 1/2];"
            " AssociationQ[gr1])");
    TR_TRUE(NOPRIV("gr1"));
    TR_TRUE("AnyTrue[gr1[\"Log\"], KeyExistsQ[#, \"rho\"] && !FreeQ[#[\"rho\"], GeneralisedGoursat`m] &]");
    /* Chebyshev's x/Sqrt[x^4 + 10 x^2 - 96 x - 71]: the second level */
    TR_TRUE("(gr2 = GeneralisedGoursat`GoursatReduce[x, x^4 + 10 x^2 - 96 x - 71, x, 1/2];"
            " AssociationQ[gr2])");
    TR_TRUE(NOPRIV("gr2"));
    TR_TRUE("KeyExistsQ[gr2, \"Level2\"]");
    TR_TRUE("gr2[\"Level2\"][\"Variables\"] === {GeneralisedGoursat`X1, GeneralisedGoursat`Y1}");
    TR_TRUE("Exponent[gr2[\"Level2\"][\"R2\"], GeneralisedGoursat`X1] === 3");
    /* X = H/R with H the Hessian of R */
    TR_TRUE("With[{H = First[GeneralisedGoursat`GoursatQuarticCovariants[x^4 + 10 x^2 - 96 x - 71, x]]},"
            " Together[gr2[\"Level2\"][\"X\"] - H/(x^4 + 10 x^2 - 96 x - 71)] === 0]");
    TR_TRUE("AssociationQ[gr2[\"Level2\"][\"Reduction\"]]");
    /* no second level: no key */
    TR_TRUE("!KeyExistsQ[GeneralisedGoursat`GoursatReduce[1, t^3 + 1, t, 1/2], \"Level2\"]");
    printf("goursat_reduce_data_tests: %d assertions passed\n", tr_assertions);
    return 0;
}
