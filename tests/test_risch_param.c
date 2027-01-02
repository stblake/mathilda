/* test_risch_param.c -- Bronstein campaign II, Phase 1: Chapter 7 in C.
 *
 *  - Risch`LimitedIntegrate: [SI] §7.2 (f == D[v] + Sum c_i w_i) as the
 *    parametric Risch DE with f = 0; the book's Example 7.2.2, m > 1, an
 *    exponential tower, the certified "NoSolution";
 *  - the cancellation case decided linearly (rde_cancel_linear): the
 *    log-derivative branch (-b = Dz/z) and D H = c, which integrated in K and
 *    folded new logarithms before (the approach [SI] p. 245 calls incomplete);
 *  - RdeBoundDegreePrim's limited integration as a parametric Risch DE over k
 *    (rc_limited_integrate_prim);
 *  - the field integrator's limited integration at a theta^{>=1} coefficient
 *    over a logarithm (rt_limited_field_integrate_std), elementary route first;
 *  - a cost guard: integrands with symbolic parameters, where running the
 *    parametric route first cost 10x;
 *  - the hypertangent top (Phase 1 part 2): D H = c by NoCancel2 (the log/exp
 *    cancellation pass certified D[x Tan[x]^2] without an antiderivative at
 *    v0.7761), the parametric Risch DE with a tangent top (NoCancel2/3 and
 *    PolyRischDECancelTan with the k(i) unknowns split into real parts);
 *  - the theta^0 coefficient over li(u) = Ei(Log u) (Lemma T23.1): the residue
 *    at Log[u] = 0 pins the only constant c, then one elementary integration
 *    decides.
 * Every solution is checked against its equation exactly.
 */
#include "core.h"
#include "test_utils.h"
#include "expr.h"
#include "eval.h"
#include "parse.h"
#include "symtab.h"
#include "print.h"

#include <stdio.h>
#include <string.h>

static void test_limited_integrate(void) {
    /* [SI] Example 7.2.2: Int x/Log[x]^2 in terms of Li(x^2): c = 2, v = -x^2/Log[x] */
    assert_eval_eq("Risch`LimitedIntegrate[x/Log[x]^2, {x/Log[x]}, x]", "{-x^2/Log[x], {2}}", 0);
    /* li is not elementary: no v and constant c with 1/Log[x] = D v + c/x */
    assert_eval_eq("Risch`LimitedIntegrate[1/Log[x], {1/x}, x]", "\"NoSolution\"", 0);
    assert_eval_eq("Risch`LimitedIntegrate[E^x^2, {1}, x]", "\"NoSolution\"", 0);
    /* m = 2: every solution satisfies the identity (it is not unique here:
       Log[x] is in the field) */
    assert_eval_eq("With[{r = Risch`LimitedIntegrate[Expand[D[x Log[x], x] + 3/x + 2/(x + 1)], {1/x, 1/(x + 1)}, x]},"
                   " Together[D[r[[1]], x] + r[[2]] . {1/x, 1/(x + 1)} - (D[x Log[x], x] + 3/x + 2/(x + 1))]]", "0", 0);
    assert_eval_eq("Risch`LimitedIntegrate[Expand[D[x Log[x], x] + 3/x + 2/(x + 1)], {1/x, 1/(x + 1)}, x][[2, 2]]", "2", 0);
    /* an exponential tower */
    assert_eval_eq("Risch`LimitedIntegrate[Expand[D[x E^x Log[x], x]] + 5 E^x/x, {E^x/x}, x]", "{E^x x Log[x], {5}}", 0);
    /* m = 0 is in-field integration */
    assert_eval_eq("Risch`LimitedIntegrate[Log[x], {}, x]", "{-x + x Log[x], {}}", 0);
    /* malformed calls stay unevaluated */
    assert_eval_eq("Head[Risch`LimitedIntegrate[Log[x], 1/x, x]]", "Risch`LimitedIntegrate", 0);
}

static void test_cancellation_linear(void) {
    /* -b = 1/x = D x/x: the log-derivative branch, y = x Log[x]^2/2 */
    assert_eval_eq("Risch`RischDECertified[-1/x, Log[x], x, {Log[x]}]", "1/2 x Log[x]^2", 0);
    /* its solution would need Log[1 + x]: proved none in the field */
    assert_eval_eq("Risch`RischDECertified[-1/x, x/(x + 1), x, {Log[x]}]", "\"NoSolution\"", 0);
    /* D H = c */
    assert_eval_eq("Risch`RischDECertified[0, Log[x]^2, x, {Log[x]}]", "2 x - 2 x Log[x] + x Log[x]^2", 0);
    assert_eval_eq("Risch`RischDECertified[0, Log[x]/x + 1/(x + 1), x, {Log[x]}]", "\"NoSolution\"", 0);
    /* a two-level tower: D H = c over Log[Log[x]] */
    assert_eval_eq("With[{y = Risch`RischDECertified[0, Expand[D[Log[Log[x]]^2 Log[x], x]], x, {Log[x], Log[Log[x]]}]},"
                   " Together[D[y, x] - D[Log[Log[x]]^2 Log[x], x]]]", "0", 0);
    /* and the exponential top: -b = D z/z + m eta */
    assert_eval_eq("With[{y = Risch`RischDECertified[-1 - 1/x, Expand[D[x E^x Log[x], x] - (1 + 1/x) x E^x Log[x]], x, {Log[x], E^x}]},"
                   " Together[D[y, x] - (1 + 1/x) y - (D[x E^x Log[x], x] - (1 + 1/x) x E^x Log[x])]]", "0", 0);
}

static void test_bound_degree_prim(void) {
    /* RdeBoundDegreePrim's limited integration decides the degree bound: the
       solution y = Log[x]^3 of degree 3 is found */
    assert_eval_eq("With[{f = -3/(x Log[x]), y0 = x Log[x]^3}, With[{y = Risch`RischDECertified[f, Together[D[y0, x] + f y0], x, {Log[x]}]},"
                   " Together[D[y, x] + f y - (D[y0, x] + f y0)]]]", "0", 0);
    assert_eval_eq("With[{y = Risch`RischDECertified[1/x, Expand[D[Log[x]^3 x, x] + Log[x]^3], x, {Log[x]}]},"
                   " Together[D[y, x] + y/x - (D[Log[x]^3 x, x] + Log[x]^3)]]", "0", 0);
}

static void test_field_limited(void) {
    /* theta^{>=1} coefficients over a logarithm */
    assert_eval_eq("Risch`ElementaryIntegralQ[Log[Log[x]]/(x Log[x]), x]", "True", 0);
    /* Int Log[x] Log[1 + x] needs Li2(-x); its derivative is elementary */
    assert_eval_eq("Risch`ElementaryIntegralQ[Log[x] Log[1 + x], x]", "False", 0);
    assert_eval_eq("Risch`ElementaryIntegralQ[Expand[D[Log[x] Log[1 + x], x]], x]", "True", 0);
    assert_eval_eq("Risch`ElementaryIntegralQ[Log[1 + x]/x, x]", "False", 0);
    assert_eval_eq("Risch`ElementaryIntegralQ[Log[x]^2/(1 + x), x]", "False", 0);
    /* a parameter: decided at once by the elementary route (the parametric
       route first cost 19-30 s each here, campaign II review) */
    assert_eval_eq("TimeConstrained[Risch`ElementaryIntegralQ[Expand[D[2 Log[1 + u]^3 - 2 u^2 ArcTan[u]^2 Log[a + u^2]"
                   " + 2 u Log[a + u]^2 Log[a + u^2], u]], u], 10, $Aborted]", "True", 0);
    assert_eval_eq("TimeConstrained[Risch`ElementaryIntegralQ[Expand[D[u ArcTan[u] Log[-b + u] - u Log[1 + u] Log[-b + u]^2"
                   " - 2 Log[a + u]^2 Log[1 + a u], u]], u], 10, $Aborted]", "True", 0);
}

static void test_tangent_top(void) {
    /* D y = g with a hypertangent top: b = 0 is NoCancel2 (regression v0.7761:
       each of these was certified "NoSolution") */
    assert_eval_eq("Risch`RischDECertified[0, Together[D[x Tan[x]^2, x]], x, {Tan[x]}]", "x Tan[x]^2", 0);
    assert_eval_eq("Risch`RischDECertified[0, Together[D[Tan[x]^3/x, x]], x, {Tan[x]}]", "Tan[x]^3/x", 0);
    assert_eval_eq("Risch`RischDECertified[0, Together[D[x^2 Tan[x] + x Tan[x]^3, x]], x, {Tan[x]}]",
                   "x^2 Tan[x] + x Tan[x]^3", 0);
    assert_eval_eq("Risch`RischDECertified[0, Together[D[Tan[x]/x, x]], x, {Tan[x]}]", "Tan[x]/x", 0);
    /* Int Tan = Log[1 + Tan^2]/2 is outside K: a true "no" */
    assert_eval_eq("Risch`RischDECertified[0, Tan[x], x, {Tan[x]}]", "\"NoSolution\"", 0);
    /* LimitedIntegrate over a tangent top (the parametric tangent boxes) */
    assert_eval_eq("Risch`LimitedIntegrate[D[x Tan[x]^2, x] + 3 Tan[x]/(1 + x^2), {Tan[x]/(1 + x^2)}, x, {Tan[x]}]",
                   "{x Tan[x]^2, {3}}", 0);
    assert_eval_eq("Risch`LimitedIntegrate[D[Tan[x]/x, x] + 2 Tan[x], {Tan[x]}, x, {Tan[x]}]", "{Tan[x]/x, {2}}", 0);
    assert_eval_eq("Risch`LimitedIntegrate[D[x^2 Tan[x]^3, x] - 5 x Tan[x]^2, {x Tan[x]^2}, x, {Tan[x]}]",
                   "{x^2 Tan[x]^3, {-5}}", 0);
    assert_eval_eq("Risch`LimitedIntegrate[D[x Tan[x]^2 Log[x], x] + 7 Tan[x]^2/x, {Tan[x]^2/x}, x, {Log[x], Tan[x]}]",
                   "{x Log[x] Tan[x]^2, {7}}", 0);
    /* Int (x - c) Tan[x] needs Li2 for every c */
    assert_eval_eq("Risch`LimitedIntegrate[x Tan[x], {Tan[x]}, x, {Tan[x]}]", "\"NoSolution\"", 0);
    /* the resonance f = -2 Tan[x] (NoCancel3 -> PolyRischDECancelTan) with
       parametric right-hand sides: each answer satisfies its identity */
    assert_eval_eq("With[{gs = {2 x (1 + Tan[x]^2) + 2 Tan[x] - 4 x Tan[x]^2 + 3 (x + (1 + x) Tan[x]), 2, x + (1 + x) Tan[x]}},"
                   " With[{r = Risch`ParametricRischDE[-2 Tan[x], gs, x, {Tan[x]}]},"
                   " Together[(D[r[[1]], x] - 2 Tan[x] r[[1]] - gs[[1]] - r[[2]] . Rest[gs]) /. Sec[x] -> Sqrt[1 + Tan[x]^2]]]]",
                   "0", 0);
    assert_eval_eq("With[{y0 = x Tan[x]^2 + Tan[x]/x, f = -Tan[x] + 1/x},"
                   " With[{gs = {Together[D[y0, x] + f y0 + 2 Tan[x]^2 - x], Tan[x]^2, x}},"
                   " With[{r = Risch`ParametricRischDE[f, gs, x, {Tan[x]}]},"
                   " Together[(D[r[[1]], x] + f r[[1]] - gs[[1]] - r[[2]] . Rest[gs]) /. Sec[x] -> Sqrt[1 + Tan[x]^2]]]]]", "0", 0);
    /* a tangent in the middle of the tower: exponential top over Tan[x] */
    assert_eval_eq("With[{y0 = Tan[x] E^x + x E^(2 x)},"
                   " With[{gs = {Together[D[y0, x] - Tan[x] y0 - 4 E^x/x], E^x/x}},"
                   " With[{r = Risch`ParametricRischDE[-Tan[x], gs, x, {Tan[x], E^x}]},"
                   " {r[[2]], Together[(D[r[[1]], x] - Tan[x] r[[1]] - gs[[1]] - r[[2]] . Rest[gs]) /. Sec[x] -> Sqrt[1 + Tan[x]^2]]}]]]",
                   "{{4}, 0}", 0);
}

/* PolyRischDECancelTan over data carrying I (sqrt(-1) in k): p = tau^2 + 1
   splits and q mod p is fixed by q(i) and q(-i) (Lemma T22.2, the CRT route) */
static void test_tangent_gaussian(void) {
    assert_eval_eq("Risch`RischDECertified[-2 Tan[x] + I, Together[D[Tan[x]^2 + 3 Tan[x] + I, x] + (-2 Tan[x] + I) (Tan[x]^2 + 3 Tan[x] + I)], x, {Tan[x]}]",
                   "I + 3 Tan[x] + Tan[x]^2", 0);
    assert_eval_eq("Risch`RischDECertified[-4 Tan[x] + 2 I, Together[D[Tan[x]^4 + I Tan[x]^2 + 1, x] + (-4 Tan[x] + 2 I) (Tan[x]^4 + I Tan[x]^2 + 1)], x, {Tan[x]}]",
                   "1 + I Tan[x]^2 + Tan[x]^4", 0);
    assert_eval_eq("Risch`RischDECertified[-2 Tan[x] + I/x, Together[D[x Tan[x]^2 + I, x] + (-2 Tan[x] + I/x) (x Tan[x]^2 + I)], x, {Tan[x]}]",
                   "I + x Tan[x]^2", 0);
    /* (D + 3 I)(D^2 + 1) a = 2/x has no rational solution: a true "no" */
    assert_eval_eq("Risch`RischDECertified[-2 Tan[x] + I, 1/x, x, {Tan[x]}]", "\"NoSolution\"", 0);
    /* a complex c forced by a right-hand side outside the image */
    assert_eval_eq("Risch`ParametricRischDE[-2 Tan[x], {Together[D[Tan[x]^2, x] - 2 Tan[x]^3 - (1 + I)/x], 1/x}, x, {Tan[x]}]",
                   "{1/2 (-1 + Tan[x]^2), {1 + I}}", 0);
}

/* several new logarithms at once (Lemma T24.1): Log[1 + 3 E^(2u) + E^(4u)]
   - 2 Log[1 + E^(2u)] is the level Log[1 + G^2], G = E^u/(1 + E^(2u)), though
   neither logarithm alone is in the tower's span (limhunt, undecided before) */
static void test_multilog(void) {
    assert_eval_eq("With[{G = E^u/(1 + E^(2 u))}, Risch`ElementaryIntegralQ[Expand[D[Log[u]^2 Log[1 + G^2] + Log[E^u + u] G^2/(1 + G^2), u]], u]]",
                   "True", 0);
    assert_eval_eq("With[{G = E^u/(1 + E^(2 u))}, Risch`ElementaryIntegralQ[Expand[D[Log[u] Log[1 + G^2] + u Log[1 + G^2]^2, u]], u]]",
                   "True", 0);
    /* review 2027-01-02, class B: ArcTanh[1 + 2u] is logs of real factors, not the
       irreducible-quadratic ArcTan of the dilogarithm obstruction (was False) */
    assert_eval_eq("Risch`ElementaryIntegralQ[Expand[D[Log[(1 + E^u u)/(1 + u)] Log[2 + u^2], u]], u]", "True", 0);
    assert_eval_eq("Risch`ElementaryIntegralQ[Expand[D[Log[3 + u] (ArcTanh[u] + Log[3 (1 + 2 u)^2/(2 + u)]) + Log[3 + u]^2/2, u]], u]",
                   "True", 0);
    /* class A: a RootSum's bound Log[q(Z)] is no new tower logarithm (was False;
       elementary by construction, so anything but False) */
    assert_eval_eq("Risch`ElementaryIntegralQ[Expand[D[(2 ArcTan[E^u] + Log[(1 - I E^u) (2 + E^u)]) Log[1 + u], u]], u] =!= False",
                   "True", 0);
    /* a basis logarithm survives: Int Log[u] E^u/(2 + E^u) needs a dilogarithm */
    assert_eval_eq("With[{G = E^u/(1 + E^(2 u))}, Risch`ElementaryIntegralQ[Expand[D[Log[u] Log[1 + G^2], u] + Log[u] D[Log[2 + E^u], u]], u]]",
                   "False", 0);
}

/* transcendental constants beside logarithms, under Schanuel's conjecture
   (Lemma T25.1): undecided before v0.7769 */
static void test_schanuel(void) {
    assert_eval_eq("Risch`ElementaryIntegralQ[Log[2] Log[u]/(1 + u), u]", "False", 0);
    assert_eval_eq("Risch`ElementaryIntegralQ[Pi Log[u]/(1 + u), u]", "False", 0);
    assert_eval_eq("Risch`ElementaryIntegralQ[Log[u]/(u + Log[2]), u]", "False", 0);
    assert_eval_eq("Risch`ElementaryIntegralQ[Log[-3] Log[u]/(1 + u), u]", "False", 0);
    assert_eval_eq("Risch`ElementaryIntegralQ[D[2 Erf[u] - u ExpIntegralEi[2 u] Log[u], u], u]", "False", 0);
    /* elementary by construction */
    assert_eval_eq("Risch`ElementaryIntegralQ[Expand[D[Log[2] Log[u]^2 + Pi u Log[u], u]], u]", "True", 0);
    assert_eval_eq("Risch`ElementaryIntegralQ[Expand[D[Log[2] Log[u] Log[1 + u] + Pi ArcTan[u]^2, u]], u]", "True", 0);
    assert_eval_eq("Risch`ElementaryIntegralQ[Log[2] Log[u] Log[2 u]/u, u]", "True", 0);
    /* review 2027-01-02: D[Erf[u]] = 2 E^(-u^2)/Sqrt[Pi] brought Pi back beside its
       parameter, and these elementary integrands were certified False */
    assert_eval_eq("Risch`ElementaryIntegralQ[Expand[D[Erf[u] (Log[2] + Log[u]), u]], u] =!= False", "True", 0);
    assert_eval_eq("Risch`ElementaryIntegralQ[Expand[D[Log[2] Erfi[u] + Erfi[u] Log[u], u]], u] =!= False", "True", 0);
    /* a content too big to factor cheaply is left inside its kernel (it ran
       past 80 s in FactorInteger) */
    assert_eval_eq("TimeConstrained[Risch`ElementaryIntegralQ[Log[2] Log[NextPrime[2^140] NextPrime[2^150] u]/(1 + u), u], 10, $TO]",
                   "False", 0);
    /* outside the route: EulerGamma and Log[Log[2]] are no basis constants, and
       2^u would create Log[2] inside the decision */
    assert_eval_eq("Head[Quiet[Risch`ElementaryIntegralQ[EulerGamma Log[u]/(1 + u), u]]] === Risch`ElementaryIntegralQ", "True", 0);
    assert_eval_eq("Head[Quiet[Risch`ElementaryIntegralQ[Log[Log[2]] Log[u]/(1 + u), u]]] === Risch`ElementaryIntegralQ", "True", 0);
    assert_eval_eq("Head[Quiet[Risch`ElementaryIntegralQ[2^u Log[2] Log[u]/(1 + u), u]]] === Risch`ElementaryIntegralQ", "True", 0);
}

static void test_li_bottom(void) {
    /* v0.7765 freed the derivation's rules before the Hermite reduction read
       them: these recursed without bound, ignored TimeConstrained or grew past
       5 GB (li over an exponential, li over Tan) */
    assert_eval_eq("Risch`ElementaryIntegralQ[LogIntegral[x] E^x, x]", "False", 0);
    assert_eval_eq("Risch`ElementaryIntegralQ[D[-2 + 2 LogIntegral[x] + (1 + x) LogIntegral[x]^2 - 3 Log[1 + Tan[x/2]^2], x], x]",
                   "True", 0);
    /* undecided before (the c = 0 attempt only) */
    assert_eval_eq("Risch`ElementaryIntegralQ[LogIntegral[x], x]", "False", 0);
    assert_eval_eq("Risch`ElementaryIntegralQ[x LogIntegral[x], x]", "False", 0);
    assert_eval_eq("Risch`ElementaryIntegralQ[1/Log[x] + LogIntegral[x], x]", "False", 0);
    assert_eval_eq("Risch`ElementaryIntegralQ[Log[x] LogIntegral[x], x]", "False", 0);
    assert_eval_eq("Risch`ElementaryIntegralQ[x/Log[x] + LogIntegral[x^2], x]", "False", 0);
    /* elementary: the pinned c is the right one (c != 0 needs the li term) */
    assert_eval_eq("Risch`ElementaryIntegralQ[LogIntegral[x]/x, x]", "True", 0);
    assert_eval_eq("Risch`ElementaryIntegralQ[(1 + Log[x]) LogIntegral[x], x]", "True", 0);
    assert_eval_eq("Risch`ElementaryIntegralQ[Expand[D[x^2 LogIntegral[x] + x Log[x], x]], x]", "True", 0);
    assert_eval_eq("Risch`ElementaryIntegralQ[Expand[D[(x + Log[x]) LogIntegral[x] - x^2/2 + 3 LogIntegral[x], x]], x]", "True", 0);
}

int main(void) {
    symtab_init();
    core_init();
    printf("=== Campaign II Phase 1: Chapter 7 (limited integration, linear cancellation) ===\n");
    TEST(test_limited_integrate);
    TEST(test_cancellation_linear);
    TEST(test_bound_degree_prim);
    TEST(test_field_limited);
    TEST(test_tangent_top);
    TEST(test_tangent_gaussian);
    TEST(test_multilog);
    TEST(test_schanuel);
    TEST(test_li_bottom);
    printf("All Chapter 7 tests passed.\n");
    symtab_clear();
    return 0;
}
