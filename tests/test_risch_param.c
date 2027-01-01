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
 *    parametric route first cost 10x.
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

int main(void) {
    symtab_init();
    core_init();
    printf("=== Campaign II Phase 1: Chapter 7 (limited integration, linear cancellation) ===\n");
    TEST(test_limited_integrate);
    TEST(test_cancellation_linear);
    TEST(test_bound_degree_prim);
    TEST(test_field_limited);
    printf("All Chapter 7 tests passed.\n");
    symtab_clear();
    return 0;
}
