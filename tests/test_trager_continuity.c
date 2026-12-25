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

/* The real form of the answer (SI II ch15): where f is real on an interval,
 * the presented antiderivative must be real, defined and continuous there,
 * and at a finite end of the real domain its value must be the one-sided
 * limit from inside.  Each answer is checked
 *   - real and defined (a number with no imaginary part) at sample points of
 *     every component of the real domain (rfReal);
 *   - continuous on a grid of each interval, the intervals split at the poles
 *     of f: F(b) - F(a) against NIntegrate on every grid step, so a jump of F
 *     anywhere shows as a difference (rfGrid);
 *   - correct: PossibleZeroQ[D[F, x] - f]. */
static void define_realform_helpers(void) {
    char* r = tr_eval(
        "rfVal[F_, p_] := Quiet[N[F /. x -> p, 20]]; "
        "rfReal[F_, pts_List] := AllTrue[pts, With[{v = rfVal[F, #]}, NumberQ[v] && Abs[Im[v]] < 10^-12 (1 + Abs[v])] &]; "
        "rfStep[f_, F_, a_, b_] := With[{i = NIntegrate[f, {x, a, b}], d = rfVal[F, b] - rfVal[F, a]},"
        "  NumberQ[i] && NumberQ[d] && Abs[Im[d]] < 10^-10 && Abs[Re[d] - i] < 10^-6 (1 + Abs[i])]; "
        "rfGrid[f_, F_, {a_, b_}, n_] := AllTrue[Partition[a + (b - a) Range[0, n]/n, 2, 1], rfStep[f, F, #[[1]], #[[2]]] &]; "
        "rfLimit[F_, q_, s_] := Abs[rfVal[F, q] - rfVal[F, q + s 10^-40]] < 10^-10; "
        "True");
    free(r);
}

/* 1/(x Sqrt[x^5 + 1]): the real domain is (-1, 0) U (0, Infinity).  The answer
 * was -2/5 ArcTanh[1/Sqrt[1 + x^5]], -0.967 + 0.628 I at x = -1/2: |t| < 1 on
 * x > 0 but > 1 on (-1, 0), so neither ArcTanh[t] nor ArcTanh[1/t] is real on
 * both (Lemma ch15:lem:orient); ArcTanh[2 t/(1 + t^2)]/2 is. */
static void test_realform_arctanh_orientation(void) {
    TR_TRUE("rfF1 = Integrate[1/(x Sqrt[x^5 + 1]), x, Method -> \"Trager\"]; FreeQ[rfF1, Integrate | Complex]");
    TR_TRUE("TrueQ[PossibleZeroQ[D[rfF1, x] - 1/(x Sqrt[x^5 + 1])]]");
    TR_TRUE("rfReal[rfF1, {-99/100, -9/10, -1/2, -1/5, -1/100, 1/100, 1/5, 1, 3, 10}]");
    TR_TRUE("rfGrid[1/(x Sqrt[x^5 + 1]), rfF1, {-49/50, -1/50}, 8] && rfGrid[1/(x Sqrt[x^5 + 1]), rfF1, {1/50, 4}, 8]");
    /* the end x = -1: defined, the limit from the right */
    TR_TRUE("rfLimit[rfF1, -1, 1]");
    /* the rule itself: one sample per interval between the exact critical points */
    TR_TRUE("arcTanhOrientation[1/Sqrt[1 + x^5], x] === \"Log\"");
    TR_TRUE("arcTanhOrientation[(x^4 + 1)^(1/4), x] === \"Reciprocal\"");
    TR_TRUE("arcTanhOrientation[1/(x^4 + 1)^(1/4), x] === \"Direct\"");
    TR_TRUE("arcTanhRealForm[1/Sqrt[1 + x^5], x] === ArcTanh[2 Sqrt[1 + x^5]/(2 + x^5)]/2");
    TR_TRUE("PossibleZeroQ[D[arcTanhRealForm[1/Sqrt[1 + x^5], x] - ArcTanh[1/Sqrt[1 + x^5]], x]]");
    /* nested radicals (the fallback sample): 1/(x Sqrt[Sqrt[2] + Sqrt[x^3 + 1]]),
       real on (-1, 0) and x > 0, was complex on (-1, 0) */
    TR_TRUE("rfF6 = Integrate[1/(x Sqrt[Sqrt[2] + Sqrt[x^3 + 1]]), x, Method -> \"Trager\"];"
            " rfReal[rfF6, {-99/100, -1/2, -1/10, 1/10, 1, 5}]");
    /* a substitution u = x^k keeps the orientation of x's real line:
       1/(x (x^4 + 1)^(1/4)) keeps ArcTanh[1/y] (mixed only in u = x^4 < 0),
       1/(x Sqrt[x^3 + 8]) is mixed in x as well (|t| > 1 on (-2, 0)) */
    TR_TRUE("!FreeQ[Integrate[1/(x (x^4 + 1)^(1/4)), x, Method -> \"Trager\"], ArcTanh[1/(1 + x^4)^(1/4)]]");
    TR_TRUE("rfReal[Integrate[1/(x Sqrt[x^3 + 8]), x, Method -> \"Trager\"], {-19/10, -1, -1/10, 1/10, 1, 5}]");
    /* the ArcTanh pair (1 + 3 x^3)/(Sqrt[3 + x^3] (x + 2 x^4)): |Sqrt[3]/y| > 1
       on x < 0 and < 1 on x > 0, real domain x > -3^(1/3) less the poles */
    TR_TRUE("rfF2 = Integrate[(1 + 3 x^3)/(Sqrt[3 + x^3] (x + 2 x^4)), x, Method -> \"Trager\"];"
            " TrueQ[PossibleZeroQ[D[rfF2, x] - (1 + 3 x^3)/(Sqrt[3 + x^3] (x + 2 x^4))]] &&"
            " rfReal[rfF2, {-7/5, -1, -1/2, -1/10, 1/10, 1, 5}]");
}

/* (3 - x^2)/((1 - x^2)(x^4 - 6 x^2 + 1)^(1/4)), real on |x| < Sqrt[2] - 1 and
 * |x| > Sqrt[2] + 1.  The answer's ArcTan argument was w^3 (1 + x^2 - w^2)/
 * (2 x w^4) (w the radical): 0/0 at x = 0, inside the domain (Indeterminate,
 * with messages).  Its numerator made free of w by the conjugate cofactor,
 * the common x cancels: 4 x/(w (1 + x^2 + w^2)), 0 at x = 0. */
static void test_realform_removable(void) {
    TR_TRUE("rfF3 = Integrate[(3 - x^2)/((1 - x^2)(x^4 - 6 x^2 + 1)^(1/4)), x, Method -> \"Trager\"]; FreeQ[rfF3, Integrate | Complex]");
    TR_TRUE("TrueQ[PossibleZeroQ[D[rfF3, x] - (3 - x^2)/((1 - x^2)(x^4 - 6 x^2 + 1)^(1/4))]]");
    TR_TRUE("Check[Quiet[rfF3 /. x -> 0] === 0, False]");
    TR_TRUE("rfReal[rfF3, {-2/5, -1/5, 0, 1/1000, 1/5, 2/5, 5/2, 3, 10, -5/2, -10}]");
    TR_TRUE("With[{f = (3 - x^2)/((1 - x^2)(x^4 - 6 x^2 + 1)^(1/4))},"
            " rfGrid[f, rfF3, {-2/5, 2/5}, 8] && rfGrid[f, rfF3, {5/2, 8}, 6] && rfGrid[f, rfF3, {-8, -5/2}, 6]]");
    /* the piece: the argument respelled, the same function */
    TR_TRUE("With[{a = ((-1 + 6 x^2 - x^4) (1 - 6 x^2 + x^4)^(1/4) + (1 + x^2) (1 - 6 x^2 + x^4)^(3/4))/(2 x - 12 x^3 + 2 x^5)},"
            " With[{b = removableArg[(3 - x^2)/((1 - x^2)(x^4 - 6 x^2 + 1)^(1/4)), a, x]},"
            "  b =!= a && (b /. x -> 0) === 0 && Abs[N[(a - b) /. x -> 1/5]] < 10^-12]]");
}

/* E1 (SI2_EXAMPLES), x^4 (x^2 - 1)^(1/4)/(3 x^4 - 4): real for |x| >= 1, poles
 * at +-(4/3)^(1/4).  Its continuous answer had a two-argument ArcTan on its
 * cut at both branch points, approached from below at x = -1: the value there
 * was -0.0123 against the limit -0.1299 from the left.  A step that is 1 at
 * x = -1 and outside the domain (and undone at x = 1, where the domain
 * resumes) makes the value the limit; StepCertificate proves it from the sign
 * of the leading Puiseux coefficient. */
static void test_realform_endpoints(void) {
    /* On failure the answer itself is printed as "got:" (an intermittent
     * Linux-CI failure under parallel load returned within ~1 s, against
     * 16-50 s when it passes; the answer is the evidence). */
    TR_TRUE("rfF4 = Integrate[x^4 (x^2 - 1)^(1/4)/(3 x^4 - 4), x, Method -> \"Trager\"]; "
            "If[FreeQ[rfF4, Integrate | Complex | RootSum], True, InputForm[rfF4]]");
    TR_TRUE("TrueQ[PossibleZeroQ[D[rfF4, x] - x^4 (x^2 - 1)^(1/4)/(3 x^4 - 4)]]");
    TR_TRUE("RootSumPresent`StepCertificate[rfF4, x]");
    TR_TRUE("rfLimit[rfF4, -1, -1] && rfLimit[rfF4, 1, 1]");
    TR_TRUE("RootSumPresent`EndpointJumps[x^4 (x^2 - 1)^(1/4)/(3 x^4 - 4), rfF4, x] === {}");
    TR_TRUE("rfReal[rfF4, {-9, -2, -27/25, -1, 1, 27/25, 2, 9}]");
    TR_TRUE("With[{f = x^4 (x^2 - 1)^(1/4)/(3 x^4 - 4)},"
            " rfGrid[f, rfF4, {1, 107/100}, 4] && rfGrid[f, rfF4, {27/25, 9}, 10] &&"
            " rfGrid[f, rfF4, {-107/100, -1}, 4] && rfGrid[f, rfF4, {-9, -27/25}, 10]]");
    /* the certificate at an end: v = x (x^2 - 1)^(1/4) tends to 0 from below
       left of -1 (a value 2 Pi above the limit), from above right of 1 */
    TR_TRUE("RootSumPresent`StepCertificate[ArcTan[-1, x (x^2 - 1)^(1/4)] - 2 Pi UnitStep[x + 1] + 2 Pi UnitStep[x - 1], x]");
    TR_TRUE("!RootSumPresent`StepCertificate[ArcTan[-1, x (x^2 - 1)^(1/4)] - 2 Pi UnitStep[x - 1] + 2 Pi UnitStep[x + 1], x]");
}

static void test_realform_companion(void) {
    /* its companion real on the whole line: the steps at 0 and +-3/4 keep the
       value at each step point equal to both one-sided limits */
    TR_TRUE("rfF5 = Integrate[(4 x^2 - 5)/((3 x^4 - 4)(x^2 + 1)^(1/4)), x, Method -> \"Trager\"];"
            " RootSumPresent`StepCertificate[rfF5, x] && AllTrue[{-3/4, 0, 3/4}, rfLimit[rfF5, #, -1] && rfLimit[rfF5, #, 1] &]");
}

/* Run as ctest groups (argv[1]; "all" runs every one): the whole suite took
 * 86-98 s, against the 120 s alarm of tests/test_utils.h, and timed out on a
 * loaded CI runner. */
#define TC_GROUP(name, fn) if (all || strcmp(g, name) == 0) TC_TIMED(fn)

int main(int argc, char** argv) {
    const char* g = argc > 1 ? argv[1] : "all";
    int all = strcmp(g, "all") == 0;
    tr_init();
    define_helpers();
    define_realform_helpers();
    TC_GROUP("core", test_c04_reproducers);
    TC_GROUP("core", test_c04_sweep);
    TC_GROUP("core", test_c04_pieces);
    TC_GROUP("core", test_c13);
    TC_GROUP("core", test_realform_arctanh_orientation);
    TC_GROUP("core", test_realform_removable);
    TC_GROUP("endpoints", test_realform_endpoints);
    TC_GROUP("companion", test_realform_companion);
    printf("trager_continuity: %d assertions passed\n", tr_assertions);
    return 0;
}
