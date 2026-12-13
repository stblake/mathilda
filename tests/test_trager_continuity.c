/* test_trager_continuity.c
 *
 * Continuity of the real answers of Integrate's Method -> "Trager" on the
 * real domain of the integrand (fix C04), and the complex logarithms of
 * constant modulus written as ArcTan (fix C13).
 *
 * C04: ArcTan[P/Q] jumps by Pi where Q changes sign and P does not.  The
 * continuity repair (src/internal/algebraic/RootSumPresent.m, ContinuityRepair)
 * had no candidate for the half-angle cube-root ArcTans of these answers,
 * because it ran Rioboo's algorithm "in a radical" with x^(1/3), x^(2/3) and x
 * as three independent symbols.  On a uniformising parameter t (t = b^(1/n) for
 * a linear radicand, t = x/b^(1/n) or b^(1/n)/x for b = c x^n + d) the argument
 * is a rational function of t alone, and Rioboo's sum of ArcTans of
 * polynomials in t -- or the half angle, when P^2 + Q^2 is a square in Q[t] --
 * cannot jump where t is real.
 *
 * Every answer is checked three ways, independently of the repair:
 *   - PossibleZeroQ[D[F, x] - f];
 *   - RealJumps[f, F, x] === {} (the numeric jump detector);
 *   - the piecewise integral check: NIntegrate[f, {x, a, b}] = F(b) - F(a) on
 *     an interval of the real domain across the point where the answer used
 *     to jump (a jump of F shows up there as a difference of J).
 * The method is pinned (Method -> "Trager"), so the answer does not depend on
 * which cascade stage wins under load; the repair finds these forms in its
 * first, cheap phase (uniformForms), far inside its CPU budget.
 */
#include "trager_test_utils.h"

static void define_helpers(void) {
    char* r = tr_eval(
        "LoadModule[\"algebraic/RootSumPresent.m\"]; "
        /* integrate, verify, and check continuity across [a, b] */
        "tcF[f_] := Integrate[f, x, Method -> \"Trager\"]; "
        "tcNI[f_, F_, a_, b_] := With[{i = NIntegrate[f, {x, a, b}], d = N[(F /. x -> b) - (F /. x -> a)]},"
        "  NumberQ[i] && NumberQ[d] && Abs[Re[d] - i] < 10^-6 (1 + Abs[i])]; "
        "tcOK[f_, a_, b_] := Module[{F = tcF[f]}, FreeQ[F, Integrate | RootSum | Complex] &&"
        "  TrueQ[PossibleZeroQ[D[F, x] - f]] && RootSumPresent`RealJumps[f, F, x] === {} && tcNI[f, F, a, b]]; "
        "True");
    free(r);
}

/* The review's reproducers: each answer jumped (by Pi Sqrt[3]/2,
 * Pi/(2 Sqrt[3]), 1.258, 4.081, 10.88) at the point inside [a, b]. */
static void test_c04_reproducers(void) {
    TR_TRUE("tcOK[x^(1/3)/(1 + x), 1, 4]");                       /* jumped at 2.549 */
    TR_TRUE("tcOK[(x^3 + 1)^(1/3)/x^2, -19/20, -1/2]");          /* at -2^(-1/3) */
    TR_TRUE("tcOK[2/(x^(2/3) (3 + x^2)), 1, 3]");                 /* at Sqrt[3] */
    TR_TRUE("tcOK[3/(x^(5/3) (1 + x^2)), 3/10, 1]");              /* at 0.6263 */
    TR_TRUE("tcOK[(x - 3 x^2)/(x^(4/3) (1 + x)), 1, 4]");         /* at 2.549 */
    /* the continuous form of the first is the textbook one, a polynomial in x^(1/3) */
    TR_TRUE("With[{F = tcF[x^(1/3)/(1 + x)]}, Cases[F, ArcTan[a_] :> a, Infinity] =!= {} &&"
            " AllTrue[Cases[F, ArcTan[a_] :> a, Infinity], PolynomialQ[# /. x^(1/3) -> t /. x^(2/3) -> t^2, t] &]]");
}

/* From the random sweep (p(x)^(1/3)/q(x), seed 7): answers that jumped. */
static void test_c04_sweep(void) {
    TR_TRUE("tcOK[x^(7/3)/(2 + 2 x), 1, 4]");                     /* jumped at 2.549 */
    /* jumped at 0.2849: the uniform form had to be tried before the forms whose
       construction spent the whole budget on the constants (5 + Sqrt[10])^(1/3) */
    TR_TRUE("tcOK[(1 - 3 x)^(1/3)/(-3 + 2 x + 3 x^2), 0, 8/25]");
}

/* The pieces of the repair. */
static void test_c04_pieces(void) {
    /* a linear radicand: t = x^(1/3), x = t^3, the argument a rational function of t */
    TR_TRUE("With[{u = RootSumPresent`Private`uniformizations[Sqrt[3] (2 x^(1/3) - 1)/(2 x^(2/3) - 2 x^(1/3) - 1), x]},"
            " Length[u] === 1 && FreeQ[u[[1, 1]], x] && PolynomialQ[Denominator[Together[u[[1, 1]]]], u[[1, 2]]]]");
    /* a binomial radicand: t = x/(x^3 + 1)^(1/3) and its reciprocal */
    TR_TRUE("Length[RootSumPresent`Private`uniformizations[(1 + 3 x^2 (1 + x^3)^(1/3))/(x (1 + x^3)^(2/3) + 2 x^3 + 1), x]] === 2");
    /* two radicands, or a radicand of degree 2 with a cube root: no parameter */
    TR_TRUE("RootSumPresent`Private`uniformizations[x^(1/3)/(1 + (x + 1)^(1/3)), x] === {}");
    TR_TRUE("RootSumPresent`Private`uniformizations[x/(1 + (x^2 + 1)^(1/3)), x] === {}");
    /* the forms have the derivative of the ArcTan they replace */
    TR_TRUE("With[{a = Sqrt[3] (2 x^(1/3) - 1)/(2 x^(2/3) - 2 x^(1/3) - 1)},"
            " With[{fs = RootSumPresent`Private`uniformForms[a, x]}, fs =!= {} &&"
            "  AllTrue[fs, PossibleZeroQ[D[# - ArcTan[a], x]] &]]]");
    /* the two-argument ArcTan[q, p] jumps by 2 Pi where p changes sign with
       q < 0 (and not where q does) */
    TR_TRUE("With[{j = RootSumPresent`RealJumps[-1/(1 + x^2), ArcTan[x^2 - 1, x], x]},"
            " Length[j] === 1 && Abs[j[[1, 1]]] < 10^-6 && Abs[j[[1, 2]] - 2 N[Pi]] < 10^-6]");
    TR_TRUE("RootSumPresent`RealJumps[1/(1 + x^2), ArcTan[1, x], x] === {}");
    /* the two-argument forms have the derivative of the ArcTan */
    TR_TRUE("With[{a = x Sqrt[x^2 + 1]/(x^2 - 2)},"
            " AllTrue[RootSumPresent`Private`atan2Forms[a, x], PossibleZeroQ[D[# - ArcTan[a], x]] &]]");
}

/* C13: I k Log[u] with |u| constant comes back as an ArcTan. */
static void test_c13(void) {
    /* D[ArcTan[Sqrt[x^2 + 1] Sqrt[x^2 + 2]], x], Together'd: was
       (-I/2) Log[(1 + 3 x^2 + x^4 - 2 I Sqrt[1 + x^2] Sqrt[2 + x^2])/(3 + 3 x^2 + x^4)] */
    TR_TRUE("Module[{f = Together[D[ArcTan[Sqrt[x^2 + 1] Sqrt[x^2 + 2]], x]], F},"
            " F = tcF[f]; FreeQ[F, Complex | Log | RootSum] && !FreeQ[F, ArcTan] &&"
            " TrueQ[PossibleZeroQ[D[F, x] - f]] && RootSumPresent`RealJumps[f, F, x] === {} && tcNI[f, F, -3, 2]]");
    /* D[ArcTan[y], x] on plane curves (the general engine): real ArcTans,
       verified modulo the curve */
    TR_TRUE("AllTrue[{y^2 - x^3 - 1, y^3 - x^2 - 1, y^3 + x y - x^2 - 1, y^3 + y - x},"
            " Function[c, Module[{f = Together[-D[c, x]/D[c, y]/(1 + y^2)], r},"
            "  r = Trager`TragerIntegrateCurve[f, {c, y}, x];"
            "  !ListQ[r] && FreeQ[r, Complex | Log] && !FreeQ[r, ArcTan] &&"
            "  Trager`Private`curveAntiderivativeQ[f, r, c, y, x]]]]");
    /* the pieces: a modulus-one argument is recognised, any other is not */
    TR_TRUE("Trager`Private`unitLogTerm[(-I/2) Log[(x^2 - 1 - 2 I x)/(x^2 + 1)], x] =!="
            " (-I/2) Log[(x^2 - 1 - 2 I x)/(x^2 + 1)]");
    TR_TRUE("Trager`Private`unitLogTerm[(-I/2) Log[(x^2 - 1 - 2 I x)/(x^2 + 2)], x] ==="
            " (-I/2) Log[(x^2 - 1 - 2 I x)/(x^2 + 2)]");   /* |u| = (x^2+1)/(x^2+2): not constant */
    TR_TRUE("Trager`Private`unitLogTerm[(-I/2) Log[(x^2 - 1 - 2 I x)/(x^2 + 2) + x], x] ==="
            " (-I/2) Log[(x^2 - 1 - 2 I x)/(x^2 + 2) + x]");
}

#include <time.h>
#define TC_TIMED(fn) do { clock_t c0 = clock(); fn(); \
    fprintf(stderr, "  %-24s %6.2f s\n", #fn, (double)(clock() - c0) / CLOCKS_PER_SEC); } while (0)

int main(void) {
    tr_init();
    define_helpers();
    TC_TIMED(test_c04_reproducers);
    TC_TIMED(test_c04_sweep);
    TC_TIMED(test_c04_pieces);
    TC_TIMED(test_c13);
    printf("trager_continuity: %d assertions passed\n", tr_assertions);
    return 0;
}
