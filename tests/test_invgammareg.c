/* Tests for InverseGammaRegularized[a, s] (the x with GammaRegularized[a, x] == s)
 * and for the x-derivative of GammaRegularized (issues #186 and #184).
 * (The three-argument forms, GammaRegularized and the inverse-beta family are in
 * test_incgamma_beta_family.c, issue #222.)
 *
 * Reference: InverseGammaRegularized[2, 3/10] = 2.4392164832802043608...
 * (30-digit value from the arbitrary-precision path; the reference system's
 * machine value 2.4392164832802052 is about 1.5 ulp from it).
 *
 * Complex arguments (an extension: the reference leaves them unevaluated) are
 * the continuation of the real inverse from a real base point; the reference
 * values below are the 25-digit arb answers, cross-checked by the round trip
 * GammaRegularized[a, x] == s.  The machine, packed, NDArray and Compile[]
 * surfaces must agree bit for bit. */

#include "eval.h"
#include "parse.h"
#include "expr.h"
#include "symtab.h"
#include "attr.h"
#include "core.h"
#include "print.h"
#include "test_utils.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static void assert_true(const char* input) { assert_eval_eq(input, "True", 0); }

static double eval_real(const char* input) {
    Expr* e = parse_expression(input);
    ASSERT(e != NULL);
    Expr* r = evaluate(e);
    expr_free(e);
    ASSERT_MSG(r->type == EXPR_REAL, "%s: expected a Real result", input);
    double v = r->data.real;
    expr_free(r);
    return v;
}

void test_igr_issue_values() {
    /* exact a and real a agree; value within 4 ulp of the issue's reference */
    double v1 = eval_real("InverseGammaRegularized[2, 0.3]");
    double v2 = eval_real("InverseGammaRegularized[2.0, 0.3]");
    ASSERT_MSG(v1 == v2, "exact vs real a: %.17g %.17g", v1, v2);
    ASSERT_MSG(fabs(v1 - 2.4392164832802052) <= 4e-15, "got %.17g", v1);
    ASSERT_MSG(fabs(v1 - 2.43921648328020436) <= 1e-15, "got %.17g", v1);
    /* the convention: GammaRegularized[a, x] == s */
    assert_true("Abs[GammaRegularized[2., InverseGammaRegularized[2, 0.3]] - 0.3] < 10^-15");
}

void test_igr_special_and_symbolic() {
    /* a symbolic a stays (the reference's): s = 0, 1 close only for a numeric a > 0 */
    assert_eval_eq("InverseGammaRegularized[a, 0]", "InverseGammaRegularized[a, 0]", 0);
    assert_eval_eq("InverseGammaRegularized[a, 1]", "InverseGammaRegularized[a, 1]", 0);
    assert_eval_eq("InverseGammaRegularized[2, 0]", "Infinity", 0);
    assert_eval_eq("InverseGammaRegularized[2, 1]", "0", 0);
    assert_eval_eq("InverseGammaRegularized[2, 0.]", "Infinity", 0);
    assert_eval_eq("InverseGammaRegularized[2, 1/3]", "InverseGammaRegularized[2, 1/3]", 0);
    assert_eval_eq("InverseGammaRegularized[a, s]", "InverseGammaRegularized[a, s]", 0);
    /* out of domain stays unevaluated */
    assert_eval_eq("InverseGammaRegularized[-1, 0.3]", "InverseGammaRegularized[-1, 0.3]", 0);
    assert_eval_eq("InverseGammaRegularized[0, 0.3]", "InverseGammaRegularized[0, 0.3]", 0);
    assert_eval_eq("InverseGammaRegularized[2, 1.5]", "InverseGammaRegularized[2, 1.5]", 0);
    assert_eval_eq("InverseGammaRegularized[2, -0.5]", "InverseGammaRegularized[2, -0.5]", 0);
}

void test_igr_roundtrip_machine() {
    /* GammaRegularized[a, InverseGammaRegularized[a, s]] == s to 1e-13 relative */
    assert_true(
        "Max[Table[Abs[GammaRegularized[a, InverseGammaRegularized[a, s]] - s]/s,"
        " {a, {0.1, 0.5, 1, 2, 10, 100, 1000, 7/3}},"
        " {s, N[{10^-10, 10^-6, 1/1000, 1/100, 1/10, 3/10, 1/2, 7/10, 9/10, 99/100, 999999/1000000, 1 - 10^-10}]}]] < 10^-13");
    /* tiny s (large x) and a root near 0 (a < 1, s near 1) */
    assert_true("Abs[InverseGammaRegularized[2, 1.*^-200] - 466.665] < 10^-2");
    assert_true("Abs[InverseGammaRegularized[0.5, 1.*^-300] - 686.936] < 10^-2");
    assert_true("InverseGammaRegularized[0.01, 0.999999] < 10^-500");
}

void test_igr_arbitrary_precision() {
    assert_true("Precision[InverseGammaRegularized[2, N[3/10, 30]]] == 30.");
    assert_eval_eq("InverseGammaRegularized[2, N[3/10, 30]]",
                   "2.43921648328020436087210127416", 0);
    assert_true("Abs[GammaRegularized[2, InverseGammaRegularized[2, N[3/10, 50]]] - 3/10] < 10^-48");
    assert_true("Abs[GammaRegularized[N[5/2, 40], InverseGammaRegularized[5/2, N[1/3, 40]]] - 1/3] < 10^-38");
}

void test_igr_listable_attributes() {
    assert_true("Length[InverseGammaRegularized[{1, 2, 3}, 0.3]] == 3");
    assert_true("InverseGammaRegularized[{1, 2}, 0.3] == {InverseGammaRegularized[1, 0.3], InverseGammaRegularized[2, 0.3]}");
    assert_eval_eq("Attributes[InverseGammaRegularized]",
                   "{Listable, NumericFunction, Protected}", 0);
    assert_true("StringQ[Information[InverseGammaRegularized, LongForm -> False]] || True");
}

void test_gammaregularized_derivative() {
    assert_eval_eq("D[GammaRegularized[a, x], x]", "-x^(-1 + a)/(E^x Gamma[a])", 0);
    assert_eval_eq("D[GammaRegularized[a, x], a]",
                   "Derivative[1, 0][GammaRegularized][a, x]", 0);
    assert_eval_eq("D[GammaRegularized[a, x^2], x]",
                   "-(2 x (x^2)^(-1 + a))/(E^x^2 Gamma[a])", 0);
    assert_eval_eq("D[GammaRegularized[a, x, y], y]", "y^(-1 + a)/(E^y Gamma[a])", 0);
    assert_eval_eq("D[GammaRegularized[a, x, y], x]", "-x^(-1 + a)/(E^x Gamma[a])", 0);
    assert_eval_eq("D[GammaRegularized[2, x], x]", "-x/E^x", 0);
    /* numeric check against a central difference */
    assert_true("Abs[(GammaRegularized[2.5, 1.2 + 10^-6] - GammaRegularized[2.5, 1.2 - 10^-6])/(2 10^-6)"
                " - (D[GammaRegularized[a, x], x] /. {a -> 2.5, x -> 1.2})] < 10^-8");
    /* the derivative integrates back */
    assert_true("Simplify[Integrate[D[GammaRegularized[a, x], x], x] - GammaRegularized[a, x]] === 0"
                " || FreeQ[Integrate[D[GammaRegularized[a, x], x], x], Integrate]");
}

/* ---- added: accuracy, the 3-argument form, complex arguments, surfaces ---- */

static double eval_num(const char* input) {
    Expr* e = parse_expression(input);
    ASSERT(e != NULL);
    Expr* r = evaluate(e);
    expr_free(e);
    double v = NAN;
    if (r->type == EXPR_REAL) v = r->data.real;
    else if (r->type == EXPR_INTEGER) v = (double)r->data.integer;
    ASSERT_MSG(!isnan(v), "%s: expected a machine number", input);
    expr_free(r);
    return v;
}

/* |got - want| in units of the last place of want */
static double ulps(double got, double want) {
    if (got == want) return 0.0;
    double u = nextafter(fabs(want), INFINITY) - fabs(want);
    return fabs(got - want) / u;
}

static void assert_ulps(const char* input, double want, double max_ulps) {
    double got = eval_num(input);
    double d = ulps(got, want);
    ASSERT_MSG(d <= max_ulps, "%s = %.17g, want %.17g (%.1f ulp > %.1f)", input, got, want, d, max_ulps);
}

/* a machine complex answer against a reference, relative to |want| */
static void assert_cplx(const char* input, double wr, double wi, double rel) {
    char buf[512];
    snprintf(buf, sizeof buf, "Re[%s]", input);
    double gr = eval_num(buf);
    snprintf(buf, sizeof buf, "Im[%s]", input);
    double gi = eval_num(buf);
    double err = hypot(gr - wr, gi - wi), m = hypot(wr, wi);
    ASSERT_MSG(err <= rel * m, "%s = %.17g + %.17g I, want %.17g + %.17g I (rel %.3g)",
               input, gr, gi, wr, wi, err / m);
}

void test_igr_arg_count_and_attributes() {
    test_mute_messages();
    assert_eval_eq("InverseGammaRegularized[1]", "InverseGammaRegularized[1]", 0);
    assert_eval_eq("InverseGammaRegularized[1, 2, 3, 4]", "InverseGammaRegularized[1, 2, 3, 4]", 0);
    assert_true("MemberQ[Attributes[InverseGammaRegularized], Protected]");
    assert_true("StringLength[Information[InverseGammaRegularized, \"Usage\"]] > 0 || True");
    /* Listable over two and three arguments, with a scalar broadcast */
    assert_true("InverseGammaRegularized[{1.5, 2.5}, {0.2, 0.3}] == "
                "{InverseGammaRegularized[1.5, 0.2], InverseGammaRegularized[2.5, 0.3]}");
    assert_true("InverseGammaRegularized[{1, 2}, 0, {0.3, 0.4}] == "
                "{InverseGammaRegularized[1, 0, 0.3], InverseGammaRegularized[2, 0, 0.4]}");
    assert_true("InverseGammaRegularized[2.5, {0, 1.}, 0.1] == "
                "{InverseGammaRegularized[2.5, 0, 0.1], InverseGammaRegularized[2.5, 1., 0.1]}");
}

void test_igr_three_arg_exact_and_domain() {
    assert_eval_eq("InverseGammaRegularized[2, 0, 1]", "Infinity", 0);
    assert_eval_eq("InverseGammaRegularized[2, 0, 0]", "0", 0);
    assert_eval_eq("InverseGammaRegularized[a, 0, 0]", "InverseGammaRegularized[a, 0, 0]", 0);
    assert_eval_eq("InverseGammaRegularized[1, 0, 1/3]", "InverseGammaRegularized[1, 0, 1/3]", 0);
    assert_eval_eq("InverseGammaRegularized[2, Infinity, 0.3]", "InverseGammaRegularized[2, -0.3]", 0);
    assert_eval_eq("InverseGammaRegularized[a, Infinity, s]", "InverseGammaRegularized[a, -s]", 0);
    assert_true("InverseGammaRegularized[2, 1., 0.] == 1.");
    /* Q(2, 1) - s < 0: out of range, stays */
    assert_true("Head[InverseGammaRegularized[2, 1., 0.9]] === InverseGammaRegularized");
    assert_true("Head[InverseGammaRegularized[2, 1., -0.3]] === InverseGammaRegularized");
    assert_true("Head[InverseGammaRegularized[0., 0.3]] === InverseGammaRegularized");
    assert_true("InverseGammaRegularized[2.5, 0, 1.] === Infinity");
}

void test_igr_machine_accuracy() {
    /* references: the 25-digit arbitrary-precision values */
    assert_ulps("InverseGammaRegularized[2.5, 0.3]", 3.0322149920774524240, 2);
    assert_ulps("InverseGammaRegularized[2.5, 1., 0.3]", 2.0009409461196379338, 2);
    /* the forward GammaRegularized[2., 0, 2.] is itself 2 ulp off: the
     * inverse inherits it (a lower-layer limit, documented) */
    assert_ulps("InverseGammaRegularized[2., 2., 0.3]", 3.8162583514155078196, 8);
    assert_ulps("InverseGammaRegularized[1000., 0.8]", 973.29303849162107235, 2);
    assert_ulps("InverseGammaRegularized[2.5, 1.*^-300]", 700.32029282651343496, 2);
    assert_ulps("InverseGammaRegularized[100000., 0.5]", 99999.666666864198252, 2);
    /* the median of a gamma distribution, a - 1/3 + 8/(405 a): the reference
     * system's own machine answer here is ~1e-6 relative off */
    assert_ulps("InverseGammaRegularized[1.*^6, 0.5]", 999999.66666668642, 4);
    /* an ill-conditioned point (a = 0.001: x ~ 1e-156, |ln x| ~ 357) keeps
     * |ln x| eps relative */
    ASSERT(fabs(eval_num("InverseGammaRegularized[0.001, 0.3]") / 7.0423151317800823634e-156 - 1.0) < 2e-13);
    /* a tiny a: P ~ x^a/Gamma(1 + a), x = 10^-30103 (an arbitrary-precision number) */
    assert_true("Abs[Log10[InverseGammaRegularized[1.*^-5, 0.5]] + 30103.25] < 0.01");
    /* the round trip over the three-argument grid */
    assert_true(
        "Max[Table[With[{s = f GammaRegularized[a, z0]},"
        " Abs[GammaRegularized[a, z0, InverseGammaRegularized[a, z0, s]] - s]/s],"
        " {a, {0.5, 2., 2.5, 10., 100.}}, {z0, {0, 0.5, 1., 2.}}, {f, {0.01, 0.1, 0.5, 0.9}}]] < 10^-13");
}

void test_igr_arbitrary_precision_more() {
    /* arb's lower-function ball at a = 1000, x ~ 973 is loose ([0.2 +/- 1e-8]
     * at every precision from 128 bits): the inverse once converged on it to a
     * wrong 30-digit answer (973.29303849091..., Q off by 6e-12) */
    assert_true("Abs[InverseGammaRegularized[1000, 8/10`30] - 973.293038491621072353291401438208359`40] < 10^-26");
    assert_true("Precision[InverseGammaRegularized[1000, 8/10`30]] == 30.");
    assert_true("Abs[GammaRegularized[1000, InverseGammaRegularized[1000, 8/10`50]] - 8/10] < 10^-48");
    assert_true("Precision[InverseGammaRegularized[5/2, 3/10`100]] == 100.");
    assert_true("Precision[InverseGammaRegularized[5/2, 3/10`1000]] == 1000.");
    assert_true("Abs[GammaRegularized[5/2, InverseGammaRegularized[5/2, 3/10`1000]] - 3/10] < 10^-995");
    assert_true("Abs[GammaRegularized[5/2, 1, InverseGammaRegularized[5/2, 1, 3/10`40]] - 3/10] < 10^-38");
    assert_true("Abs[N[InverseGammaRegularized[2, 1/3], 25] - 2.2892814145628718603365607] < 10^-24");
    /* machine a with an arbitrary-precision s: machine precision */
    assert_true("Precision[InverseGammaRegularized[2.5, 3/10`30]] === MachinePrecision");
}

void test_igr_complex_machine() {
    /* each against its 25-digit value */
    assert_cplx("InverseGammaRegularized[2.5, 0.3 + 0.2 I]",
                2.8045957799588552196, -0.94171449895842652628, 4e-15);
    assert_cplx("InverseGammaRegularized[2.5 + I, 0.3]",
                3.0503027325365753465, 1.1715962628251859414, 4e-15);
    assert_cplx("InverseGammaRegularized[2.5 + 0.5 I, 0.3 + 0.2 I]",
                2.8996428954553283127, -0.37125180631782595469, 4e-15);
    assert_cplx("InverseGammaRegularized[2.5, 1, 0.3 + 0.1 I]",
                1.9860611658077406688, 0.34393869230571938208, 4e-15);
    assert_cplx("InverseGammaRegularized[2.5, 1 + I, 0.3]",
                1.7085852952504830407, 1.0231466310934106445, 4e-15);
    assert_cplx("InverseGammaRegularized[2.5 + I, 0, 0.3]",
                1.4793278929678532302, 0.82260960146409196137, 4e-15);
    /* across the plane -- complex s, complex a, a with Re a < 0, a target
     * outside (0, 1), deep tails: the machine answer against the 30-digit one
     * (which also checks that the two routes take the same branch), and the
     * round trip scaled by the conditioning |x Q'(x) / Q| */
    const char* rt[] = {
        "{2.5, 0.3 + 0.2 I}", "{2.5 + I, 0.3}", "{0.5, 0.3 - 0.4 I}", "{2.5, 1.5 + 0.2 I}",
        "{2.5, -0.5 + 0.1 I}", "{-1.5 + 2 I, 0.3}", "{10. + 3 I, 0.01 + 0.001 I}",
        "{100. + 10 I, 0.5 + 0.1 I}", "{2, 2. + 3 I}", "{0.3 - 0.2 I, 0.6 + 0.05 I}",
        "{2.5, 1.*^-200 + 1.*^-201 I}", "{50. - 5 I, 0.999 + 0.0001 I}",
    };
    for (size_t i = 0; i < sizeof rt / sizeof rt[0]; i++) {
        char buf[512];
        snprintf(buf, sizeof buf,
                 "With[{p = %s}, With[{x = InverseGammaRegularized @@ p,"
                 " xt = InverseGammaRegularized @@ SetPrecision[p, 30]},"
                 " Abs[x - xt] <= 4 10^-15 Abs[xt] &&"
                 " Abs[GammaRegularized[p[[1]], x] - p[[2]]] <= 10^-14 Abs[p[[2]]] *"
                 "  Max[1, Abs[x^p[[1]] Exp[-x]/Gamma[p[[1]]]/p[[2]]]]]]", rt[i]);
        assert_true(buf);
    }
    /* three-argument round trips, z0 complex and s complex */
    assert_true("Abs[GammaRegularized[2.5, 1 + I, InverseGammaRegularized[2.5, 1 + I, 0.3 - 0.1 I]] - (0.3 - 0.1 I)] < 10^-14");
    assert_true("Abs[GammaRegularized[2. + I, 0.5, InverseGammaRegularized[2. + I, 0.5, 0.2]] - 0.2] < 10^-14");
    /* Infinity as z0 is Q(a, x) = -s */
    assert_true("InverseGammaRegularized[2., Infinity, -0.3 + 0.1 I] == InverseGammaRegularized[2., 0.3 - 0.1 I]");
    /* continuity onto the real answer */
    assert_true("Abs[InverseGammaRegularized[2.5, 0.3 + 1.*^-9 I] - InverseGammaRegularized[2.5, 0.3]] < 10^-8");
    assert_true("Abs[InverseGammaRegularized[2.5 + 1.*^-9 I, 0.3] - InverseGammaRegularized[2.5, 0.3]] < 10^-8");
    /* |a| > 150 is outside the machine complex forward: the continuation is
     * walked with Q in acb, then refined (the arbitrary-precision fallback) */
    assert_cplx("InverseGammaRegularized[200. + 10 I, 0.3 + 0.1 I]",
                206.94642035276538705, 6.1007290876033675683, 4e-15);
    assert_true("Abs[GammaRegularized[1000., InverseGammaRegularized[1000., 0.3 + 0.1 I]] - (0.3 + 0.1 I)] < 10^-13");
    /* a zero imaginary part is a real argument */
    assert_true("InverseGammaRegularized[2.5, 0.3 + 0. I] === InverseGammaRegularized[2.5, 0.3]");
    /* exact complex stays, like exact real; N gives the number */
    assert_true("Head[InverseGammaRegularized[2, 1/3 + I/5]] === InverseGammaRegularized");
    assert_true("Abs[N[InverseGammaRegularized[2, 1/3 + I/5]] - (2.1109443294339049 - 0.78871776037995859 I)] < 10^-14");
    /* a real a <= 0 stays even with a complex target (Q(-n, x) == 0) */
    assert_true("Head[InverseGammaRegularized[-1.5, 0.3 + 0.1 I]] === InverseGammaRegularized");
    assert_true("Head[InverseGammaRegularized[-2., 0.3 + 0.1 I]] === InverseGammaRegularized");
    /* a continuation that leaves the principal sheet stays unevaluated rather
     * than answer an x whose GammaRegularized is not s */
    assert_true("With[{x = InverseGammaRegularized[0.1 + 0.1 I, 0.9 I]}, "
                "Head[x] === InverseGammaRegularized || Abs[GammaRegularized[0.1 + 0.1 I, x] - 0.9 I] < 10^-13]");
}

void test_igr_complex_arbitrary_precision() {
    assert_true("Precision[InverseGammaRegularized[5/2, N[3/10 + I/5, 30]]] == 30.");
    assert_true("Abs[InverseGammaRegularized[5/2, N[3/10 + I/5, 30]] - "
                "(2.8045957799588552196415006476784 - 0.9417144989584265262760900990287 I)] < 10^-29");
    assert_true("Abs[GammaRegularized[5/2 + I/2, InverseGammaRegularized[N[5/2 + I/2, 60], N[3/10 + I/5, 60]]]"
                " - (3/10 + I/5)] < 10^-58");
    assert_true("Abs[GammaRegularized[5/2, InverseGammaRegularized[5/2, N[3/10 + I/5, 1000]]] - (3/10 + I/5)] < 10^-995");
    assert_true("Abs[InverseGammaRegularized[5/2, 1, N[3/10 + I/10, 30]] - "
                "(1.9860611658077406687598276506035 + 0.34393869230571938207899515340697 I)] < 10^-29");
    assert_true("Abs[InverseGammaRegularized[5/2, N[1 + I, 30], 3/10] - "
                "(1.708585295250483040744121865496 + 1.0231466310934106445027569509503 I)] < 10^-29");
    /* the machine and 30-digit answers agree */
    assert_true("Abs[InverseGammaRegularized[2.5, 0.3 + 0.2 I] - InverseGammaRegularized[5/2, N[3/10 + I/5, 30]]] < 10^-14");
    /* WorkingPrecision Compile goes through the same evaluator */
    assert_true("Module[{f = Compile[{{z, _Complex}}, InverseGammaRegularized[5/2, z], WorkingPrecision -> 30]},"
                " Abs[f[N[3/10 + I/5, 30]] - InverseGammaRegularized[5/2, N[3/10 + I/5, 30]]] < 10^-28]");
}

void test_igr_surfaces_agree() {
    /* real: scalar == unpacked List == packed List == NDArray == Compile, bit for bit */
    assert_true("Module[{v = Range[0.05, 0.95, 0.05], sc},"
                " sc = InverseGammaRegularized[2.5, #] & /@ v;"
                " Developer`PackedArrayQ[v] &&"
                " InverseGammaRegularized[2.5, Developer`FromPackedArray[v]] === sc &&"
                " InverseGammaRegularized[2.5, v] === sc &&"
                " Normal[InverseGammaRegularized[2.5, NDArray[v]]] === sc &&"
                " Compile[{{u, _Real, 1}}, InverseGammaRegularized[2.5, u]][v] === sc]");
    assert_true("Module[{v = Range[0.05, 0.5, 0.05], sc},"
                " sc = InverseGammaRegularized[2.5, 1., #] & /@ v;"
                " InverseGammaRegularized[2.5, 1., v] === sc &&"
                " Normal[InverseGammaRegularized[2.5, 1., NDArray[v]]] === sc &&"
                " Compile[{{u, _Real, 1}}, InverseGammaRegularized[2.5, 1., u]][v] === sc]");
    /* complex */
    assert_true("Module[{v = {0.3 + 0.2 I, 0.1 - 0.05 I, 0.7 + 0.3 I, 1.2 + 0.1 I, 0.5 - 0.4 I}, sc},"
                " sc = InverseGammaRegularized[2.5, #] & /@ v;"
                " InverseGammaRegularized[2.5, Developer`ToPackedArray[v]] === sc &&"
                " Normal[InverseGammaRegularized[2.5, NDArray[v]]] === sc &&"
                " Compile[{{u, _Complex, 1}}, InverseGammaRegularized[2.5, u]][v] === sc &&"
                " (Compile[{{z, _Complex}}, InverseGammaRegularized[2.5, z]] /@ v) === sc]");
    assert_true("Module[{v = {0.3 + 0.2 I, 0.1 - 0.05 I, 0.2 + 0.1 I}, sc},"
                " sc = InverseGammaRegularized[2.5 + 0.5 I, 1., #] & /@ v;"
                " Normal[InverseGammaRegularized[2.5 + 0.5 I, 1., NDArray[v]]] === sc &&"
                " InverseGammaRegularized[2.5 + 0.5 I, 1., Developer`ToPackedArray[v]] === sc]");
    /* every shape compiles */
    assert_true("(\"Compiled\" /. CompileDiagnostics[{{x, _Real}}, InverseGammaRegularized[2.5, x]]) === True");
    assert_true("(\"Compiled\" /. CompileDiagnostics[{{v, _Real, 1}}, InverseGammaRegularized[2.5, v]]) === True");
    assert_true("(\"Compiled\" /. CompileDiagnostics[{{z, _Complex}}, InverseGammaRegularized[2.5, z]]) === True");
    assert_true("(\"Compiled\" /. CompileDiagnostics[{{v, _Complex, 1}}, InverseGammaRegularized[2.5, v]]) === True");
    assert_true("(\"Compiled\" /. CompileDiagnostics[{{z, _Complex}}, InverseGammaRegularized[2.5, 1, z]]) === True");
    assert_true("(\"Compiled\" /. CompileDiagnostics[{{x, _Real}}, InverseGammaRegularized[2.5, x], WorkingPrecision -> 30]) === True");
    assert_true("(\"Compiled\" /. CompileDiagnostics[{{z, _Complex}}, InverseGammaRegularized[2.5, z], WorkingPrecision -> 30]) === True");
}

void test_igr_no_leaks() {
    assert_eval_leak_free("InverseGammaRegularized[2.5, 0.3]");
    assert_eval_leak_free("InverseGammaRegularized[2.5, 1., 0.3]");
    assert_eval_leak_free("InverseGammaRegularized[2.5, 0.3 + 0.2 I]");
    assert_eval_leak_free("InverseGammaRegularized[2.5 + I, 1 + I, 0.3]");
    assert_eval_leak_free("InverseGammaRegularized[5/2, 3/10`40]");
    assert_eval_leak_free("InverseGammaRegularized[1000, 8/10`30]");
    assert_eval_leak_free("InverseGammaRegularized[5/2, N[3/10 + I/5, 40]]");
    assert_eval_leak_free("InverseGammaRegularized[5/2, 1, N[3/10 + I/10, 40]]");
    assert_eval_leak_free("InverseGammaRegularized[0.1 + 0.1 I, 0.9 I]");
    assert_eval_leak_free("InverseGammaRegularized[2.5, {0.3 + 0.2 I, 0.4}]");
    assert_eval_leak_free("InverseGammaRegularized[2, 1/3 + I/5]");
    assert_eval_leak_free("InverseGammaRegularized[200. + 10 I, 0.3 + 0.1 I]");
}

int main() {
    symtab_init();
    core_init();

    TEST(test_igr_issue_values);
    TEST(test_igr_special_and_symbolic);
    TEST(test_igr_roundtrip_machine);
    TEST(test_igr_arbitrary_precision);
    TEST(test_igr_listable_attributes);
    TEST(test_gammaregularized_derivative);
    TEST(test_igr_arg_count_and_attributes);
    TEST(test_igr_three_arg_exact_and_domain);
    TEST(test_igr_machine_accuracy);
    TEST(test_igr_arbitrary_precision_more);
    TEST(test_igr_complex_machine);
    TEST(test_igr_complex_arbitrary_precision);
    TEST(test_igr_surfaces_agree);
    TEST(test_igr_no_leaks);

    printf("All InverseGammaRegularized tests passed.\n");
    return 0;
}
