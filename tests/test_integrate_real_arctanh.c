/* test_integrate_real_arctanh.c -- the Automatic Integrate writes every
 * hyperbolic arctangent of an algebraic antiderivative so that it is real
 * wherever the integrand is (SI II, Lemma ch15:lem:orient).
 *
 * For real t with |t| != 1, ArcTanh[t] and ArcTanh[1/t] have one derivative
 * and at most one of them is real.  The Trager stages present their answers
 * so; the substitution stages (ChebychevAlgebraic, LinearRatioRadicals) did
 * not, and Integrate[1/(x Sqrt[x^5 + 1]), x] was -2/5 ArcTanh[1/Sqrt[1 + x^5]],
 * -0.967 + 0.628 I at x = -1/2, where the integrand is real.  The final step
 * of the Automatic cascade now applies Trager`RealArcTanhForm: ArcTanh[1/t]
 * when |t| > 1 wherever f is real, the double angle ArcTanh[2 t/(1 + t^2)]/2
 * when neither spelling is real on every interval. */
#include "trager_test_utils.h"

/* F = Integrate[f, x] verifies and is real at every sample point where f is
 * real and finite. */
static void real_ok(const char* f, const char* pts, const char* file, int line) {
    char buf[4096];
    snprintf(buf, sizeof buf,
             "Module[{f = %s, F, ok}, F = Integrate[f, x];"
             " FreeQ[F, Integrate] && PossibleZeroQ[D[F, x] - f] &&"
             " AllTrue[%s, Function[p, With[{v = N[f /. x -> p], w = N[F /. x -> p]},"
             "   !(NumberQ[v] && Abs[Im[v]] < 10^-12) || (NumberQ[w] && Abs[Im[w]] < 10^-9)]]]]",
             f, pts);
    tr_eq(buf, "True", file, line);
}
#define REAL_OK(f, pts) real_ok((f), (pts), __FILE__, __LINE__)

int main(void) {
    tr_init();

    /* the defect: |1/Sqrt[1 + x^5]| > 1 on (-1, 0), < 1 on (0, Infinity) */
    TR_EQ("Integrate[1/(x Sqrt[x^5 + 1]), x]",
          "-1/5 ArcTanh[(2 Sqrt[1 + x^5])/(2 + x^5)]");
    REAL_OK("1/(x Sqrt[x^5 + 1])", "{-0.9, -1/2, -0.1, 1/2, 2, 7}");
    REAL_OK("1/(x Sqrt[x^3 + 1])", "{-0.9, -1/2, -0.1, 1/2, 2, 7}");
    /* real on x < -1 too (ArcTanh[1/Sqrt[1 + 1/x]] was not) */
    REAL_OK("Sqrt[1 + 1/x]/(x + 2)", "{-7, -3, -3/2, 1/2, 2, 7}");
    /* already real: unchanged */
    TR_EQ("Integrate[1/(x Sqrt[1 - x^2]), x]", "-ArcTanh[Sqrt[1 - x^2]]");
    REAL_OK("1/(x (x^4 + 1)^(1/4))", "{-3, -1/2, 1/2, 3}");

    /* the public pass itself */
    TR_EQ("Trager`RealArcTanhForm[1/(x Sqrt[x^5 + 1]), -2/5 ArcTanh[1/Sqrt[1 + x^5]], x]",
          "-1/5 ArcTanh[(2 Sqrt[1 + x^5])/(2 + x^5)]");
    /* a pinned method keeps its own answer */
    TR_EQ("Integrate[1/(x Sqrt[x^5 + 1]), x, Method -> \"ChebychevAlgebraic\"]",
          "-2/5 ArcTanh[1/Sqrt[1 + x^5]]");

    /* the definite integral across the branch point -1 is unchanged */
    TR_TRUE("Abs[N[Integrate[Sqrt[1 + 1/x]/(x + 2), {x, -1, 1}]] - "
            "(0.98591097482699283 + 0.92015118451061011 I)] < 10^-12");

    printf("integrate_real_arctanh_tests: %d assertions passed\n", tr_assertions);
    return 0;
}
