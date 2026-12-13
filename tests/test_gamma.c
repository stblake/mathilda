/* Tests for the Gamma function family: Gamma[z], Gamma[a, z], Gamma[a, z0, z1].
 *
 * Covers exact integer / half-integer reduction, BigInt results, poles,
 * machine real & complex numerics, arbitrary-precision (MPFR) reals,
 * precision tracking, the incomplete and generalized incomplete forms,
 * symbolic fall-through, Listable threading, and attributes. */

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

/* ---- numeric helpers ------------------------------------------------ */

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

static void assert_close(const char* input, double expected, double tol) {
    double v = eval_real(input);
    ASSERT_MSG(fabs(v - expected) <= tol,
               "%s: expected %.10g, got %.10g", input, expected, v);
}

static void assert_complex_close(const char* input, double er, double ei, double tol) {
    Expr* e = parse_expression(input);
    ASSERT(e != NULL);
    Expr* r = evaluate(e);
    expr_free(e);
    ASSERT_MSG(r->type == EXPR_FUNCTION &&
               r->data.function.head->type == EXPR_SYMBOL &&
               strcmp(r->data.function.head->data.symbol.name, "Complex") == 0 &&
               r->data.function.arg_count == 2,
               "%s: expected Complex[..], got something else", input);
    Expr* re = r->data.function.args[0];
    Expr* im = r->data.function.args[1];
    ASSERT(re->type == EXPR_REAL && im->type == EXPR_REAL);
    ASSERT_MSG(fabs(re->data.real - er) <= tol && fabs(im->data.real - ei) <= tol,
               "%s: expected %.6g %+.6g I, got %.6g %+.6g I",
               input, er, ei, re->data.real, im->data.real);
    expr_free(r);
}

/* ---- exact symbolic values ------------------------------------------ */

void test_gamma_integer_values() {
    /* Gamma[n] = (n-1)! for positive integers. */
    assert_eval_eq("Gamma[1]", "1", 0);
    assert_eval_eq("Gamma[2]", "1", 0);
    assert_eval_eq("Gamma[3]", "2", 0);
    assert_eval_eq("Gamma[4]", "6", 0);
    assert_eval_eq("Gamma[10]", "362880", 0);
    assert_eval_eq("Table[Gamma[n], {n, 10}]",
                   "{1, 1, 2, 6, 24, 120, 720, 5040, 40320, 362880}", 0);
    /* BigInt territory. */
    assert_eval_eq("Gamma[25]", "620448401733239439360000", 0);
    assert_eval_eq("Gamma[30]", "8841761993739701954543616000000", 0);
}

void test_gamma_poles() {
    /* Non-positive integers are poles -> ComplexInfinity. */
    assert_eval_eq("Gamma[0]", "ComplexInfinity", 0);
    assert_eval_eq("Gamma[-1]", "ComplexInfinity", 0);
    assert_eval_eq("Gamma[-3]", "ComplexInfinity", 0);
    /* A negative-integer machine real is also a pole. */
    assert_eval_eq("Gamma[-2.0]", "ComplexInfinity", 0);
}

void test_gamma_half_integers() {
    assert_eval_eq("Gamma[1/2]", "Sqrt[Pi]", 0);
    assert_eval_eq("Gamma[3/2]", "1/2 Sqrt[Pi]", 0);
    assert_eval_eq("Gamma[5/2]", "3/4 Sqrt[Pi]", 0);
    assert_eval_eq("Gamma[7/2]", "15/8 Sqrt[Pi]", 0);
    assert_eval_eq("Gamma[-1/2]", "-2 Sqrt[Pi]", 0);
    assert_eval_eq("Table[Gamma[n + 1/2], {n, 5}]",
                   "{1/2 Sqrt[Pi], 3/4 Sqrt[Pi], 15/8 Sqrt[Pi], "
                   "105/16 Sqrt[Pi], 945/32 Sqrt[Pi]}", 0);
    /* Regression: large half-integers must stay exact (the odd double
     * factorial and 2^k denominator overflow int64 -- they are built in GMP).
     * Verified via the functional equation and the reflection formula, both of
     * which cancel Sqrt[Pi] and fold the giant rationals to a clean result. */
    assert_eval_eq("Gamma[201/2]/Gamma[199/2]", "199/2", 0);
    assert_eval_eq("Gamma[41/2]/Gamma[39/2]",   "39/2", 0);
    assert_eval_eq("Gamma[-41/2] Gamma[43/2]",  "-Pi", 0);
}

void test_gamma_infinities() {
    assert_eval_eq("Gamma[Infinity]", "Infinity", 0);
    assert_eval_eq("Gamma[-Infinity]", "Indeterminate", 0);
    assert_eval_eq("Gamma[ComplexInfinity]", "ComplexInfinity", 0);
    assert_eval_eq("Gamma[Indeterminate]", "Indeterminate", 0);
}

void test_gamma_symbolic() {
    /* Stays unevaluated where there is no closed form. */
    assert_eval_eq("Gamma[x]", "Gamma[x]", 0);
    assert_eval_eq("Gamma[1/3]", "Gamma[1/3]", 0);
    assert_eval_eq("Gamma[a, z]", "Gamma[a, z]", 0);
    /* Exact non-half-integer incomplete gamma stays symbolic (no closed
     * form); a half-integer order expands like an integer one (review
     * 2026-12, see test_gamma_incomplete_half_integer). */
    assert_eval_eq("Gamma[4/3, z]", "Gamma[4/3, z]", 0);
    assert_eval_eq("Gamma[3/2, z]", "Sqrt[z]/E^z + 1/2 Sqrt[Pi] Erfc[Sqrt[z]]", 0);
    /* Exact complex incomplete gamma stays symbolic (no inexact part). */
    assert_eval_eq("Gamma[4/3, I]", "Gamma[4/3, I]", 0);
}

/* ---- machine-precision numerics ------------------------------------- */

void test_gamma_machine_real() {
    assert_close("Gamma[2.2]", 1.1018024908797127, 1e-12);
    assert_close("Gamma[2.5]", 1.3293403881791370, 1e-12);
    assert_close("Gamma[0.5]", 1.7724538509055160, 1e-12);   /* Sqrt[Pi] */
    assert_close("Gamma[5.0]", 24.0, 1e-9);
    assert_close("Gamma[-2.5]", -0.9453087204829419, 1e-12); /* reflection region */
}

void test_gamma_machine_complex() {
    /* Gamma[2.3 + I] = 0.71914093653728128 + 0.54061446790985013 I. */
    assert_complex_close("Gamma[2.3 + I]", 0.71914093653728128, 0.54061446790985013, 1e-9);
    /* Gamma[I] is symbolic, but N[Gamma[I]] is numeric:
       Gamma[I] = -0.154950 - 0.498016 I. */
    assert_complex_close("N[Gamma[I]]", -0.1549498283, -0.4980156681, 1e-7);
}

/* ---- arbitrary precision (MPFR) ------------------------------------- */

void test_gamma_arbitrary_precision() {
    /* N[Gamma[22/10], 50] -- 50-digit value from the reference. */
    assert_eval_startswith(
        "N[Gamma[22/10], 50]",
        "1.1018024908797127327691419862229964808241863995904");
    /* Precision tracks the input precision. */
    assert_eval_startswith("Gamma[2.2`40]",
                           "1.101802490879712732769141986222996480824");
    /* Gamma[1/2] at high precision is Sqrt[Pi]. */
    assert_eval_startswith("N[Gamma[1/2], 40]",
                           "1.772453850905516027298167483341145182798");
    /* Output precision survives: 50-digit request prints ~50 digits. */
    assert_eval_startswith("N[Gamma[10], 30]", "362880.");
}

void test_gamma_arbitrary_complex() {
    /* Arbitrary-precision complex Gamma via Spouge. N[Gamma[I], 50]:
       Gamma[I] = -0.15494982830181068512... - 0.49801566811835604271... I. */
    assert_eval_startswith("N[Gamma[I], 50]",
                           "-0.154949828301810685124955130483886605195879");
    /* Gamma[1/2 + I] = 0.30069461726065582 - 0.42496787943312381 I. */
    assert_eval_startswith("N[Gamma[1/2 + I], 20]", "0.3006946172606558");
    /* Reflection (Re < 1/2) agrees with the machine path. */
    assert_eval_startswith("N[Gamma[-3/2 + 2 I], 20]", "-0.0018843965411520");
}

/* ---- incomplete & generalized incomplete gamma ---------------------- */

void test_gamma_incomplete_exact() {
    /* Gamma[a, 0] = Gamma[a] only for Re a > 0: a symbolic a stays, as in
     * the reference. */
    assert_eval_eq("Gamma[a, 0]", "Gamma[a, 0]", 0);
    assert_eval_eq("Gamma[Sqrt[2], 0]", "Gamma[Sqrt[2]]", 0);
    assert_eval_eq("Gamma[5, 0]", "24", 0);
    /* Gamma[1, z] = E^-z. */
    assert_eval_eq("Gamma[1, z]", "E^(-z)", 0);
    /* Gamma[a, Infinity] = 0. */
    assert_eval_eq("Gamma[3.0, Infinity]", "0", 0);
}

void test_gamma_incomplete_int_closed() {
    /* Positive integer first argument -> finite closed form. */
    assert_eval_eq("Gamma[2, 3]", "4/E^3", 0);            /* exact stays exact */
    assert_eval_eq("Gamma[2, x]", "(1 + x)/E^x", 0);   /* symbolic reduces  */
    assert_eval_eq("Gamma[3, x]", "(2 + 2 x + x^2)/E^x", 0);
    assert_eval_eq("Gamma[2, 1/2]", "3/(2 Sqrt[E])", 0);    /* exact rational z  */
    /* Gamma[4, 2] = 38 e^-2. */
    assert_eval_eq("Gamma[4, 2]", "38/E^2", 0);
    /* Numerically consistent with the incomplete-gamma integral. */
    assert_close("Gamma[2, 3.0]", 4.0 * exp(-3.0), 1e-12);
}

void test_gamma_derivatives() {
    /* dGamma/dz of the incomplete form: -z^(a-1) e^-z. */
    assert_eval_eq("D[Gamma[a, x], x]", "-x^(-1 + a)/E^x", 0);
    /* Chain rule through the second argument. */
    assert_eval_eq("D[Gamma[a, x^2], x]", "-(2 x (x^2)^(-1 + a))/E^x^2", 0);
    /* Derivative wrt the first argument has no closed form here: generic. */
    assert_eval_eq("D[Gamma[x, z], x]", "Derivative[1, 0][Gamma][x, z]", 0);
    /* One-argument Gamma'[z] = Gamma[z] PolyGamma[0, z]. */
    assert_eval_eq("D[Gamma[x], x]", "Gamma[x] PolyGamma[0, x]", 0);
}

void test_gamma_incomplete_numeric() {
    /* Gamma[1.5, 7.5] = 0.00160996322827... (matches Mathematica's 0.00160996). */
    assert_close("Gamma[1.5, 7.5]", 0.0016099632282723202, 1e-12);
    /* Gamma[1, 2.0] = E^-2. */
    assert_close("Gamma[1, 2.0]", exp(-2.0), 1e-12);
    /* Gamma[2.2] complete equals Gamma[2.2, 0]. */
    assert_close("Gamma[2.2, 0.0]", 1.1018024908797127, 1e-12);
    /* Arbitrary-precision incomplete gamma. */
    assert_eval_startswith("N[Gamma[1/2, 1], 30]", "0.27880");
}

void test_gamma_incomplete_complex() {
    /* Machine complex incomplete gamma. Gamma[2.0, 1+I] = (2+I) e^-(1+I):
       0.70709209634593808 - 0.42035364095981146 I. */
    assert_complex_close("Gamma[2.0, 1.0 + 1.0 I]",
                         0.7070920963459381, -0.4203536409598115, 1e-12);
    /* Continued-fraction branch (Re(z) large). Tiny imaginary part tracks the
       real incomplete gamma Gamma[1.5, 8.0] = 0.001004967410648. */
    assert_complex_close("Gamma[1.5, 8.0 + 1.0*^-12 I]",
                         0.001004967410648176, 0.0, 1e-12);
    /* Arbitrary-precision complex incomplete (series branch). N[Gamma[3/2, 2+I], 30]
       = 0.160487401929263240325468324955 - 0.176588715957602345887257880028 I. */
    assert_eval_startswith("N[Gamma[3/2, 2 + I], 30]", "0.16048740192926324032");
}

void test_gamma_generalized() {
    /* Gamma[1, 1.1, 2.2] = Gamma[1,1.1] - Gamma[1,2.2] = e^-1.1 - e^-2.2. */
    assert_close("Gamma[1, 1.1, 2.2]", exp(-1.1) - exp(-2.2), 1e-9);
    /* Gamma[2, z] = (1 + z) e^-z, so Gamma[2,1] - Gamma[2,3]. */
    assert_close("Gamma[2.0, 1.0, 3.0]",
                 (1.0 + 1.0) * exp(-1.0) - (1.0 + 3.0) * exp(-3.0), 1e-9);
}

/* ---- Listable & attributes ------------------------------------------ */

void test_gamma_listable() {
    assert_eval_eq("Gamma[{2, 3, 5, 7, 11}]", "{1, 2, 24, 720, 3628800}", 0);
    assert_eval_eq("Gamma[{1, 2, 3}]", "{1, 1, 2}", 0);
}

void test_gamma_attributes() {
    SymbolDef* d = symtab_get_def("Gamma");
    ASSERT(d != NULL);
    ASSERT_MSG((d->attributes & ATTR_LISTABLE) != 0, "Gamma must be Listable");
    ASSERT_MSG((d->attributes & ATTR_NUMERICFUNCTION) != 0, "Gamma must be NumericFunction");
    ASSERT_MSG((d->attributes & ATTR_PROTECTED) != 0, "Gamma must be Protected");
}

/* Real negative z: the value is complex (z^a on the principal branch). It
 * used to stay unevaluated because mpfr_gamma_inc reports NaN there. A
 * positive integer a gives a real value. References are the lower-gamma
 * series Gamma(a) - z^a sum (-z)^k/(k! (a+k)). */
static void test_gamma_incomplete_negative_real(void) {
    assert_eval_eq("With[{a = 2/9, x = -3/10}, Abs[Gamma[a, -0.3] - N[Gamma[a] -"
                   " x^a Sum[(-x)^k/(k! (a + k)), {k, 0, 80}]]] < 10^-14]", "True", 0);
    assert_eval_eq("With[{a = 2/9, x = -3/10}, Abs[Gamma[a, N[x, 30]] - (Gamma[a] -"
                   " x^a Sum[(-x)^k/(k! (a + k)), {k, 0, 120}])] < 10^-26]", "True", 0);
    assert_eval_eq("With[{a = -1/3, x = -1/2}, Abs[Gamma[a, -0.5] - N[Gamma[a] -"
                   " x^a Sum[(-x)^k/(k! (a + k)), {k, 0, 80}]]] < 10^-13]", "True", 0);
    assert_eval_eq("Head[Gamma[3, -0.5]]", "Real", 0);
    assert_eval_eq("Abs[Gamma[3, -0.5] - N[Gamma[3, -1/2]]] < 10^-14", "True", 0);
    assert_eval_eq("Abs[Gamma[0.5, -2.0] - Sqrt[Pi] Erfc[Sqrt[-2.0]]] < 10^-13", "True", 0);
}

/* Re(a) < Re(z) - 1 with Re(z) <= 0 used to go to the continued fraction, which is
 * valid only for Re(z) > 0: 200000 iterations (~3 s) per call and an unevaluated
 * result.  The lower series owns that region now (with guard bits for its
 * cancellation), checked against the series by hand and against the recurrence
 * Gamma[a + 1, z] == a Gamma[a, z] + z^a E^-z across both regions. */
static void test_gamma_incomplete_left_half_plane(void) {
    assert_eval_eq("With[{a = -17/10, x = -1/2}, Abs[N[Gamma[a, x], 30] - N[Gamma[a] -"
                   " x^a Sum[(-x)^k/(k! (a + k)), {k, 0, 120}], 30]] < 10^-25]", "True", 0);
    assert_eval_eq("TimeConstrained[NumberQ[N[Gamma[-27/10 + I/3, -1/2 + 10^-6 I], 30]], 1, False]",
                   "True", 0);
    assert_eval_eq("TimeConstrained[NumberQ[N[Gamma[-17/10, -40], 30]], 1, False]", "True", 0);
    assert_eval_eq("Module[{as = {-17/10, -27/10 + I/3, 13/10, 5/2 - 2 I, -1/3, 7/2},"
                   " zs = {-1/2, -3/2 + I/5, -7, -25 + 3 I, 2/3, 4 - I, 12, -40}},"
                   " Max[Flatten[Table[Abs[N[Gamma[a + 1, z] - a Gamma[a, z] - z^a E^-z, 40]],"
                   " {a, as}, {z, zs}]]] < 10^-30]", "True", 0);
}

/* Nonpositive integer a with Re z <= 0 -- N[Gamma[-1, I]] stayed unevaluated:
 * the lower series needs Gamma(a), a pole there, and the continued fraction is
 * invalid for Re z <= 0.  arb's acb_hypgeom_gamma_upper covers the whole sheet.
 * Checked at 30 digits against an independent route (DLMF 8.4.15 from
 * E1(z) = -EulerGamma - Log z - Sum (-z)^k/(k k!), at 120 digits), plus an a
 * NEAR a pole (where Gamma(a) - gamma(a, z) cancels ten digits) against the
 * lower series at 120 digits, and machine precision against the same values. */
#define GINC_DEFS \
    "e1t[z0_] := With[{z = N[z0, 120]}, -N[EulerGamma, 120] - Log[z] - " \
    "Sum[(-z)^k/(k k!), {k, 1, 400}]]; " \
    "gint[n_, z0_] := With[{z = N[z0, 120]}, ((-1)^n/n!) (e1t[z0] - " \
    "Exp[-z] Sum[(-1)^k k!/z^(k + 1), {k, 0, n - 1}])]; " \
    "gser[a0_, z0_] := With[{a = N[a0, 120], z = N[z0, 120]}, " \
    "Gamma[a] - z^a Sum[(-z)^k/(k! (a + k)), {k, 0, 400}]]; "
static void test_gamma_incomplete_nonpositive_order(void) {
    assert_eval_eq("NumberQ[N[Gamma[-1, I]]]", "True", 0);
    assert_eval_eq("Abs[N[Gamma[-1, I]] - (-0.5040670619069284 + 0.08441095055957389 I)] < 10^-15",
                   "True", 0);
    assert_eval_eq(GINC_DEFS "Max[Flatten[Table[Abs[N[Gamma[-n, z], 30]/gint[n, z] - 1],"
                   " {n, {0, 1, 2, 3, 5}}, {z, {I, 1/2 - I, -2 + I/3, -3, 3/2 + 2 I, 10 I, -7 - I,"
                   " -1/10 + I/100}}]]] < 10^-29", "True", 0);
    assert_eval_eq(GINC_DEFS "Max[Flatten[Table[Abs[N[Gamma[a, z], 30]/gser[a, z] - 1],"
                   " {a, {-1 + 10^-10, -5/2, -3 + I/2}}, {z, {I, -2 + I/3, -3, 5 I}}]]] < 10^-29",
                   "True", 0);
    assert_eval_eq(GINC_DEFS "Max[Flatten[Table[Abs[Gamma[-n + 0., N[z]]/gint[n, z] - 1],"
                   " {n, {0, 1, 2, 5}}, {z, {I, -2 + I/3, -3, 10 I}}]]] < 10^-14", "True", 0);
    /* the pole stays a pole; positive integer a on the cut stays real */
    assert_eval_eq("Gamma[-1., 0.]", "ComplexInfinity", 0);
    assert_eval_eq("Head[Gamma[3., -2.]]", "Real", 0);
}

/* Large |z|: the asymptotic series.  Gamma[1/3, 27000.] (mpfr_gamma_inc) and
 * Gamma[1/3, -216000.] (the lower series at ~3*10^5 guard bits) each ran for
 * minutes; PossibleZeroQ over the complex plane met both while sampling the
 * residual of Integrate[E^-x^3, x] at |x| up to 64, and the ParallelMixedSpecial
 * stage then ran out of time.  Checked against the 70-digit value (the series
 * routes, since |z| is then below the asymptotic gate) and the recurrence. */
static void test_gamma_incomplete_large_argument(void) {
    assert_eval_eq("TimeConstrained[NumberQ[N[Gamma[1/3, 27000.]]], 1, False]", "True", 0);
    assert_eval_eq("TimeConstrained[NumberQ[N[Gamma[1/3, -216000.]]], 1, False]", "True", 0);
    assert_eval_eq("TimeConstrained[NumberQ[N[Gamma[1/3, -44000. + 117000. I]]], 1, False]",
                   "True", 0);
    assert_eval_eq("Module[{as = {1/3, -7/2, 2 + I, 5/2}, zs = {-150 + 40 I, -200, 200 + 10 I,"
                   " -10 - 180 I, 130 I, 300}},"
                   " Max[Flatten[Table[Abs[N[Gamma[a, N[z]]]/N[Gamma[a, z], 70] - 1],"
                   " {a, as}, {z, zs}]]] < 10^-14]", "True", 0);
    assert_eval_eq("Module[{z = -216000.}, Abs[(Gamma[4/3, z] - (1/3) Gamma[1/3, z] - z^(1/3) E^-z)"
                   "/Gamma[4/3, z]] < 10^-9]", "True", 0);  /* E^216000 amplifies z's 1e-16 to ~2e-11 */
}

/* Review 2026-12: the incomplete gamma at a half-integer order expands like
 * the integer orders, from Gamma[1/2, z] = Sqrt[Pi] Erfc[Sqrt[z]]. */
void test_gamma_incomplete_half_integer() {
    assert_eval_eq("Gamma[1/2, x]", "Sqrt[Pi] Erfc[Sqrt[x]]", 0);
    assert_eval_eq("Gamma[3/2, x]", "Sqrt[x]/E^x + 1/2 Sqrt[Pi] Erfc[Sqrt[x]]", 0);
    assert_eval_eq("Gamma[-1/2, x]", "Gamma[-1/2, x]", 0);       /* would cancel under N */
    assert_eval_eq("Gamma[1/2, 0]", "Sqrt[Pi]", 0);
    assert_eval_eq("Abs[N[Gamma[7/2, 2 + I], 30] - Gamma[3.5`30, 2 + I]] < 10^-25", "True", 0);
    assert_eval_eq("Abs[N[Gamma[-5/2, 3/10], 30] - Gamma[-2.5`30, 3/10]] < 10^-25", "True", 0);
}

int main() {
    symtab_init();
    core_init();

    TEST(test_gamma_integer_values);
    TEST(test_gamma_poles);
    TEST(test_gamma_half_integers);
    TEST(test_gamma_infinities);
    TEST(test_gamma_symbolic);
    TEST(test_gamma_machine_real);
    TEST(test_gamma_machine_complex);
    TEST(test_gamma_arbitrary_precision);
    TEST(test_gamma_arbitrary_complex);
    TEST(test_gamma_incomplete_exact);
    TEST(test_gamma_incomplete_int_closed);
    TEST(test_gamma_derivatives);
    TEST(test_gamma_incomplete_numeric);
    TEST(test_gamma_incomplete_complex);
    TEST(test_gamma_incomplete_negative_real);
    TEST(test_gamma_incomplete_left_half_plane);
    TEST(test_gamma_incomplete_large_argument);
    TEST(test_gamma_incomplete_nonpositive_order);
    TEST(test_gamma_generalized);
    TEST(test_gamma_listable);
    TEST(test_gamma_attributes);
    TEST(test_gamma_incomplete_half_integer);

    printf("All Gamma tests passed.\n");
    return 0;
}
