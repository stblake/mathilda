/* test_integrate_polylog.c
 *
 * The PolyLogLadder Integrate stage (src/internal/PolyLogLadder.m, wired in
 * src/calculus/integrate.c) and the pieces it relies on:
 *   - log-kernel ladder: R(x) Log[a x + b]^k with poles anywhere;
 *   - trig route: polynomial x rational trig/hyperbolic -> exponential ladder;
 *   - E^(I q Pi) for integer / half-integer q (power.c), PolyLog[2, +-I]
 *     (polylog.c), the Newton-Leibniz real-form finishing pass and its radical
 *     endpoint pole test (integrate_newton_leibniz.c).
 *
 * Antiderivatives are checked by differentiation at a numeric point (their
 * surface form is not pinned); definite values against independently known
 * closed forms.
 */

#include "core.h"
#include "test_utils.h"
#include "expr.h"
#include "eval.h"
#include "parse.h"
#include "symtab.h"

#include <stdio.h>
#include <string.h>

static void check_eq(const char* input, const char* expected) {
    Expr* p = parse_expression(input);
    ASSERT(p != NULL);
    Expr* r = evaluate(p);
    char* s = expr_to_string(r);
    if (strcmp(s, expected) != 0) {
        fprintf(stderr, "FAIL: %s\n  expected: %s\n  actual:   %s\n",
                input, expected, s);
    }
    ASSERT_STR_EQ(s, expected);
    free(s);
    expr_free(p);
    expr_free(r);
}

/* D[Integrate[f, x], x] == f at x = 37/100 (and the stage closed it). */
static void check_antideriv(const char* f) {
    char buf[1024];
    snprintf(buf, sizeof buf,
             "Module[{F = Integrate[%s, x]}, If[!FreeQ[F, Integrate], \"open\", "
             "Chop[N[(D[F, x] - (%s)) /. x -> 37/100, 20], 10^-12]]]", f, f);
    check_eq(buf, "0");
}

static void test_log_ladder(void) {
    check_antideriv("Log[x]/(1 + x^2)");
    check_antideriv("Log[1 + x]/(1 + x^2)");
    check_antideriv("Log[x]/(x - I)");
    check_antideriv("Log[x]^2/(1 + x)");
    check_antideriv("Log[x]^3/(1 - x)");
    check_antideriv("x Log[x]/(1 + x)^2");
    check_antideriv("Log[x]/(1 + x)^3");
    check_antideriv("(1 + x^2) Log[2 x + 1]^2/(x^2 - 3)");
    check_antideriv("Log[x]/(x^3 + 1) + Log[1 - x]/x");
    /* symbolic parameter.  The FreeQ guard matters: D of an unevaluated
     * Integrate is the integrand, so without it a DECLINE passed this check --
     * which hid that the package's Sum iterator t captured the user's t. */
    check_eq("Module[{F = Integrate[Log[1 + t x]/(1 + x^2), x]}, If[!FreeQ[F, Integrate], \"open\", "
             "Chop[N[(D[F, x] - Log[1 + t x]/(1 + x^2)) /. {x -> 37/100, t -> 1/3}, 20], 10^-12]]]", "0");
}

/* The package is read in a private context: no pattern variable, Module local
 * or Sum/Do iterator of PolyLogLadder.m may be the user's symbol.  Parameters
 * named like the package's own names (t, c, k, n, j, b, m, W) must integrate
 * exactly as a neutral name does. */
static void test_ladder_scoping(void) {
    const char* const names[] = { "t", "c", "k", "n", "j", "b", "m", "W", "s" };
    char buf[1024];
    for (size_t i = 0; i < sizeof(names) / sizeof(names[0]); i++) {
        const char* p = names[i];
        snprintf(buf, sizeof buf,
                 "Module[{F = Integrate[Log[1 + %s x]/(1 + x^2), x]}, If[!FreeQ[F, Integrate], \"open\", "
                 "Chop[N[(D[F, x] - Log[1 + %s x]/(1 + x^2)) /. {x -> 37/100, %s -> 1/3}, 20], 10^-12]]]",
                 p, p, p);
        check_eq(buf, "0");
        snprintf(buf, sizeof buf,
                 "Module[{F = Integrate[Log[x]^2/(x - %s), x]}, If[!FreeQ[F, Integrate], \"open\", "
                 "Chop[N[(D[F, x] - Log[x]^2/(x - %s)) /. {x -> 37/100, %s -> 5/3}, 20], 10^-12]]]",
                 p, p, p);
        check_eq(buf, "0");
    }
    /* Log[x]/(x - c) hit $RecursionLimit (c captured) both pinned and in the
     * Automatic cascade; it is the one-step ladder */
    check_eq("Integrate[Log[x]/(x - c), x, Method -> \"PolyLogLadder\"]",
             "Log[x] Log[1 - x/c] + PolyLog[2, x/c]");
    check_eq("Integrate[Log[x]/(x - c), x]", "Log[x] Log[1 - x/c] + PolyLog[2, x/c]");
    /* a proper rational part has polynomial quotient 0: no Do::iterb from the
     * package's polynomial-part loop when it is called directly */
    check_eq("Check[PolyLogLadder`Run[Log[x]/(x - c), x], \"msg\"]",
             "Log[x] Log[1 - x/c] + PolyLog[2, x/c]");
}

static void test_trig_route(void) {
    check_antideriv("x^2 Csc[x]");
    check_antideriv("x Cot[x]");
    check_antideriv("x Tan[x]");
    check_antideriv("x^2 Sec[x]^2");
    check_antideriv("x^3 Csc[2 x]");
    check_antideriv("x Sin[x]/(Cos[x] + Sin[x])");
    check_antideriv("x Csch[x]");
    check_antideriv("x/(1 + Cosh[x])");
}

static void test_log_trig(void) {
    check_antideriv("Log[Sin[x]]");
    check_antideriv("x Log[Sin[x]]");
    check_antideriv("Log[Cot[x]]");
    check_antideriv("x^2 Log[2 Cos[x]]");
    check_antideriv("Log[Cosh[x]]");
    check_antideriv("Log[Tan[x]]");
    check_eq("Integrate[x Log[Sin[x]], {x, 0, Pi}]", "-1/2 Pi^2 Log[2]");
    check_eq("Chop[N[Integrate[Log[Sin[x]], {x, 0, Pi/4}] + (2 Catalan + Pi Log[2])/4]]", "0");
    check_eq("Chop[N[Integrate[Log[Cot[x/2]^2], {x, 0, Pi/2}] - 4 Catalan]]", "0");
}

static void test_definite(void) {
    check_eq("Integrate[Log[x]/(1 + x^2), {x, 0, 1}]", "-Catalan");
    check_eq("Integrate[Log[x]^2/(1 + x), {x, 0, 1}]", "3/2 Zeta[3]");
    check_eq("Integrate[x Csc[x], {x, 0, Pi/2}]", "2 Catalan");
    check_eq("Chop[N[Integrate[Log[1 + x]/(1 + x^2), {x, 0, 1}] - Pi Log[2]/8]]", "0");
    /* radical endpoint: no false divergence */
    check_eq("Chop[N[Integrate[Log[x]/(1 + x^2), {x, 0, 2 - Sqrt[3]}] + 0.6106437294514793]]", "0");
    /* Values at roots of unity folded by Integrate's final pass: conjugate
     * pairs of PolyLog / Log[1 + w] cancel their imaginary parts exactly.
     * The pre-fold Newton-Leibniz values are checked to 30 digits too. */
    check_eq("Integrate[ArcTan[x]/x, {x, 0, 1}]", "Catalan");
    check_eq("Integrate[x Log[2 Cos[x]], {x, 0, Pi/2}]", "-7/16 Zeta[3]");
    check_eq("Abs[N[PolyLog[3, I] + PolyLog[3, -I] - Zeta[3]/4 + 7 Zeta[3]/16, 40]] < 10^-30", "True");
    check_eq("Abs[N[Integrate[ArcTan[x]/x, {x, 0, 1}, Method -> \"NewtonLeibniz\"] - Catalan, 40]]"
             " < 10^-30", "True");
    /* a lone complex Log value is not "simpler" expanded: left as it was */
    check_eq("Integrate[1/(x + I), {x, 0, 1}] === Log[1 + I] - I Pi/2", "True");
}

static void test_support(void) {
    check_eq("{E^(I Pi), E^(-I Pi/2), E^(2 I Pi), E^(3 I Pi/2)}", "{-1, -I, 1, -I}");
    check_eq("E^(I Pi/4)", "E^((1/4*I) Pi)");
    check_eq("PolyLog[2, I]", "I Catalan - 1/48 Pi^2");
    check_eq("PolyLog[2, -I]", "-I Catalan - 1/48 Pi^2");
}

/* PossibleZeroQ[D[Integrate[f, x], x] - f] (and the stage closed it).  The
 * difference is expanded first: PossibleZeroQ answers the same either way, in
 * milliseconds instead of up to 20 s on the collected form. */
static void check_antideriv_pzq(const char* f) {
    char buf[1024];
    snprintf(buf, sizeof buf,
             "Module[{F = Integrate[%s, x]}, If[!FreeQ[F, Integrate], \"open\", "
             "PossibleZeroQ[Expand[D[F, x] - (%s)]]]]", f, f);
    check_eq(buf, "True");
}

/* Integrate[f, {x, a, b}] closes and agrees with NIntegrate to 1e-8. */
static void check_definite_numeric(const char* f, const char* a, const char* b) {
    char buf[1024];
    snprintf(buf, sizeof buf,
             "Module[{v = Integrate[%s, {x, %s, %s}]}, If[!FreeQ[v, Integrate], \"open\", "
             "Abs[N[v] - NIntegrate[%s, {x, %s, %s}]] < 10^-8]]", f, a, b, f, a, b);
    check_eq(buf, "True");
}

/* Integrate[f, {x, a, b}] equals `expected` exactly (Expand of the difference). */
static void check_definite_exact(const char* f, const char* a, const char* b,
                                 const char* expected) {
    char buf[1024];
    snprintf(buf, sizeof buf, "Expand[Integrate[%s, {x, %s, %s}] - (%s)]", f, a, b, expected);
    check_eq(buf, "0");
}

/* R(x) PolyLog[n, a(x)], a Moebius or monomial: the order is lowered by parts
 * down to the log ladder. */
static void test_polylog_kernel_antiderivatives(void) {
    /* polynomial x PolyLog[n, linear] */
    check_antideriv_pzq("PolyLog[2, x]");
    check_antideriv_pzq("x PolyLog[2, x]");
    check_antideriv_pzq("x^2 PolyLog[3, 1 - x]");
    check_antideriv_pzq("(1 + x)^3 PolyLog[4, 1 + 2 x]");
    check_antideriv_pzq("x^3 PolyLog[4, 2 x]");
    /* polynomial x PolyLog[n, 1/linear] */
    check_antideriv_pzq("x^2 PolyLog[3, 1/(x + 1)]");
    check_antideriv_pzq("(x - 1)^2 PolyLog[3, 1/x]");
    check_antideriv_pzq("x PolyLog[2, 1/(2 x + 3)]");
    check_antideriv_pzq("x^2 PolyLog[4, 1/(1 + x)]");
    /* Laurent weights, general Moebius arguments, monomial arguments */
    check_antideriv_pzq("PolyLog[3, x]/x^2");
    check_antideriv_pzq("((1 - z)/z)^2 PolyLog[3, z] (-(1/z^2)) /. z -> x");
    check_antideriv_pzq("x PolyLog[2, (x + 1)/(x + 2)]");
    check_antideriv_pzq("PolyLog[3, (x + 1)/(x + 2)]");
    check_antideriv_pzq("x PolyLog[2, x^2]");
    check_antideriv_pzq("x^3 PolyLog[3, -x^2]");
    /* the unit pole: INT Li_n(x)/(x - 1), n = 2, 3 */
    check_antideriv_pzq("PolyLog[2, x]/(1 - x)");
    check_antideriv_pzq("PolyLog[3, x]/(1 - x)");
    /* two kernels and a rational part */
    check_antideriv_pzq("x PolyLog[2, x] + PolyLog[3, 1/(1 + x)] + 1/(1 + x)");
    /* a symbolic coefficient */
    check_antideriv_pzq("x PolyLog[2, a x]");
}

static void test_polylog_kernel_definite(void) {
    /* ISSAC '97 problem 8 and its two substituted forms: 1/4 Zeta[3] -
     * Pi^2 Log[2]/18 + Log[2]^3/9 - 4/9 Log[2]^2 + 35/27 Log[2] - Pi^2/36 -
     * 17/108, derived by the order-lowering recursion by hand and checked
     * against 45-digit quadrature. */
    const char* p8 = "1/4 Zeta[3] - 1/18 Pi^2 Log[2] + 1/9 Log[2]^3 - 4/9 Log[2]^2"
                     " + 35/27 Log[2] - 1/36 Pi^2 - 17/108";
    check_definite_exact("x^2 PolyLog[3, 1/(x + 1)]", "0", "1", p8);
    check_definite_exact("((1 - x)/x)^2 PolyLog[3, x] (-(1/x^2))", "1", "1/2", p8);
    check_definite_exact("(x - 1)^2 PolyLog[3, 1/x]", "1", "2", p8);
    check_eq("Abs[N[Integrate[x^2 PolyLog[3, 1/(x + 1)], {x, 0, 1}], 40] - "
             "0.210882859565593511770577788604274882724924559`45] < 10^-38", "True");
    /* series values, Sum 1/(k^n (k + m)) */
    check_definite_exact("PolyLog[2, x]", "0", "1", "Pi^2/6 - 1");
    check_definite_exact("x^2 PolyLog[2, x]", "0", "1", "Pi^2/18 - 11/54");
    check_definite_exact("x PolyLog[3, x]", "0", "1", "3/16 - Pi^2/24 + Zeta[3]/2");
    check_definite_exact("PolyLog[3, 1 - x]", "0", "1", "Zeta[3] - Pi^2/6 + 1");
    check_definite_exact("PolyLog[4, x]", "0", "1", "Pi^4/90 - Zeta[3] + Pi^2/6 - 1");
    check_definite_exact("x PolyLog[2, x^2]", "0", "1", "(Pi^2/6 - 1)/2");
    check_definite_exact("x^3 PolyLog[3, -x^2]", "0", "1", "-3/16 Zeta[3] + Pi^2/96 - 1/32");
    /* against quadrature */
    check_definite_numeric("x PolyLog[4, 1/(1 + x)]", "0", "1");
    check_definite_numeric("PolyLog[3, (x + 1)/(x + 2)]", "0", "1");
    check_definite_numeric("x^2 PolyLog[2, 1/(2 x + 3)]", "0", "2");
    check_definite_numeric("(1 + x)^2 PolyLog[4, (1 - x)/2]", "0", "1");
}

/* A complex-valued integrand (PolyLog past its branch point x = 1): the value
 * is complex, not a divergence, and is checked against complex quadrature.
 * PolyLog takes the value approached from below the cut, Im Li_2(2) = -Pi Log[2]. */
static void test_polylog_branch(void) {
    check_eq("Expand[FunctionExpand[PolyLog[2, 2]]]", "1/4 Pi^2 - I Pi Log[2]");
    check_eq("Abs[N[FunctionExpand[PolyLog[3, 2]] - PolyLog[3, 2], 40]] < 10^-35", "True");
    check_eq("Abs[N[FunctionExpand[PolyLog[2, 2]] - PolyLog[2, 2], 40]] < 10^-35", "True");
    check_eq("Abs[N[Integrate[PolyLog[2, x]/x, {x, 1, 2}] - "
             "(Pi^2 Log[2]/4 - I Pi Log[2]^2/2 - Zeta[3]/8), 30]] < 10^-25", "True");
    check_eq("Abs[N[Integrate[x PolyLog[2, x], {x, 0, 2}] - "
             "(-1 + Pi^2/2 + I (3 Pi/4 - 2 Pi Log[2])), 30]] < 10^-25", "True");
    check_definite_numeric("PolyLog[2, x]", "1/2", "2");
    /* other integrands that are complex inside the interval */
    check_eq("Integrate[Sqrt[x - 1], {x, 0, 2}]", "2/3 + 2/3*I");
    check_eq("Integrate[Log[x], {x, -1, 1}]", "-2 + I Pi");
    /* a real integrand's complex artifact is still a divergence */
    check_eq("Integrate[Tan[x], {x, 0, 2}]", "Integrate[Tan[x], {x, 0, 2}]");
}

/* Integrate[f, {x, a, b}] equals `expected` exactly, and `expected` itself
 * agrees with a 40-digit NIntegrate to 30 digits (so the closed form is
 * checked independently of the code under test). */
static void check_definite_closed(const char* f, const char* a, const char* b,
                                  const char* expected) {
    check_definite_exact(f, a, b, expected);
    char buf[1024];
    snprintf(buf, sizeof buf,
             "Abs[N[%s, 40] - NIntegrate[%s, {x, %s, %s}, WorkingPrecision -> 40]] < 10^-30",
             expected, f, a, b);
    check_eq(buf, "True");
}

/* Log of a real polynomial without real roots, split over its conjugate roots
 * (Log[1 + x^2] = Log[1 - I x] + Log[1 + I x] on the real line), and products
 * of two linear logs, polarised into squares with the Moebius kernel
 * Log[w_i] - Log[w_j].  Closed forms derived by hand: x = Tan[t] for the
 * 1/(1 + x^2) weights (Int_0^(Pi/4) Log[Cos[t]] = -Pi Log[2]/4 + Catalan/2),
 * termwise series (Int_0^1 x^(n-1) Log[x] = -1/n^2) and the polarisation
 * 2 Log[1 - x] Log[1 + x] = Log[1 - x]^2 + Log[1 + x]^2 - Log[(1 - x)/(1 + x)]^2
 * with u = (1 - x)/(1 + x) (Int_0^1 Log[u]^2 2/(1 - u^2) = 7 Zeta[3]/2). */
static void test_log_quadratic_and_products(void) {
    /* rational x Log[quadratic] */
    check_definite_closed("Log[1 + x^2]/(1 + x^2)", "0", "1", "Pi Log[2]/2 - Catalan");
    check_definite_closed("Log[1 + x^2]/x", "0", "1", "Pi^2/24");
    check_definite_closed("Log[1 + x^2]/(1 + x)", "0", "1", "3/4 Log[2]^2 - Pi^2/48");
    check_definite_closed("x Log[1 + x^2]/(1 + x^2)", "0", "1", "Log[2]^2/4");
    /* 1 + x + x^2 = (x - w)(x - w^2), w a primitive cube root of unity:
     * Log[1 - x^3] - Log[1 - x] termwise, -Pi^2/18 + Pi^2/6 */
    check_definite_closed("Log[1 + x + x^2]/x", "0", "1", "Pi^2/9");
    /* x = Tan[t]: Int_0^(Pi/4) -2 Cos[t]^2 Log[Cos[t]] */
    check_definite_closed("Log[1 + x^2]/(1 + x^2)^2", "0", "1",
                          "1/4 - Catalan/2 - Pi/8 + Log[2]/4 + Pi Log[2]/4");
    /* products of two logs */
    check_definite_closed("Log[1 - x] Log[1 + x]/x", "0", "1", "-5 Zeta[3]/8");
    check_definite_closed("Log[x] Log[1 + x]/x", "0", "1", "-3 Zeta[3]/4");
    check_definite_closed("Log[1 - x] Log[1 + x]", "0", "1",
                          "2 - Pi^2/6 + Log[2]^2 - 2 Log[2]");
    check_definite_closed("Log[1 - x] Log[1 + x]/(1 + x)", "0", "1",
                          "Zeta[3]/8 - Pi^2 Log[2]/12 + Log[2]^3/3");
    /* t = x^2: (1/4) Int_0^1 Log[t] Log[1 + t]/t, (1/2) Int_0^1 Log[1 + t]^2/t */
    check_definite_closed("Log[x] Log[1 + x^2]/x", "0", "1", "-3 Zeta[3]/16");
    check_definite_closed("Log[1 + x^2]^2/x", "0", "1", "Zeta[3]/8");
    /* real kernels oriented |u| <= 1: a real closed form, no PolyLog on its cut */
    check_definite_numeric("Log[1 + x] Log[2 + x]/(1 + x)", "0", "1");
    check_eq("FreeQ[Integrate[Log[1 + x] Log[2 + x]/(1 + x), {x, 0, 1}], Complex]", "True");
    /* a Moebius kernel: 2 Sum 1/(2k + 1)^2 */
    check_definite_closed("Log[(1 + x)/(1 - x)]/x", "0", "1", "Pi^2/4");
    /* antiderivatives differentiate back */
    check_antideriv_pzq("Log[1 + x^2]/(1 + x^2)");
    check_antideriv_pzq("Log[1 - x] Log[1 + x]/x");
    check_antideriv("Log[1 + x + x^2]/x");
    check_antideriv("Log[x^2 + 2 x + 5]/(x + 3)");
    check_antideriv("Log[2 + x] Log[3 - x]/(x + 1)");
}

/* The values those ladders leave at the endpoints. */
static void test_polylog_values(void) {
    /* anharmonic images of a closed point: (1 + I)/2 -> -I (Landen),
     * 1 + I -> -I (reflection) */
    check_eq("FunctionExpand[PolyLog[2, (1 + I)/2]]",
             "I Catalan + 5/96 Pi^2 + (-1/8*I) Pi Log[2] - 1/8 Log[2]^2");
    check_eq("FunctionExpand[PolyLog[2, 1 + I]]", "I Catalan + 1/16 Pi^2 + (1/4*I) Pi Log[2]");
    check_eq("Abs[N[FunctionExpand[PolyLog[2, 1/2 - I/2]] - PolyLog[2, 1/2 - I/2], 40]] < 10^-35", "True");
    check_eq("Abs[N[FunctionExpand[PolyLog[2, 1 + (-1)^(1/3)]] - PolyLog[2, 1 + (-1)^(1/3)], 40]] < 10^-35",
             "True");
    /* no closed image: left alone */
    check_eq("FunctionExpand[PolyLog[2, 2 I]] === PolyLog[2, 2 I]", "True");
    /* complex PolyLog at arbitrary precision (arb off the cut) agrees with the
     * closed form; Li_2(-2) through the same route */
    check_eq("Abs[N[PolyLog[2, (1 + I)/2], 50] - N[I Catalan + 5/96 Pi^2 - I/8 Pi Log[2] - Log[2]^2/8, 50]]"
             " < 10^-45", "True");
    check_eq("Abs[N[PolyLog[2, -2], 30] - N[-Pi^2/6 - Log[2]^2/2 - PolyLog[2, -1/2], 30]] < 10^-25", "True");
    /* the series of PolyLog at 0, and the endpoint limit it decides */
    check_eq("Normal[Series[PolyLog[2, t], {t, 0, 3}]]", "t + 1/4 t^2 + 1/9 t^3");
    check_eq("Normal[Series[PolyLog[3, 2 t^2], {t, 0, 4}]]", "2 t^2 + 1/2 t^4");
    check_eq("Limit[Log[t] PolyLog[2, t], t -> 0]", "0");
    check_eq("Limit[Log[1 - x] PolyLog[2, 1 - x], x -> 1, Direction -> \"FromBelow\"]", "0");
}

/* The Log-of-a-trig route kept D = Log[G] - L at its value near x = 37/100:
 * the antiderivative held only on that interval.  Past the pole of Tan[2 x]
 * at Pi/4, Integrate[Log[-I + Tan[2 x]], x] was off by 2 Pi I (FriCAS
 * comparison, benchmark 259 tani-rand-9).  Now D stays symbolic (correct on
 * every interval); a definite integral fixes it on its own interval. */
static void test_log_trig_every_interval(void) {
    const char* fs[] = { "Log[-I + Tan[x]]", "I x^2 Log[-I + Tan[2 x]]", "x Log[Tan[x]]",
                         "Log[1 + Tan[x]]", "x^2 Log[Sin[x]]", "Log[Cos[x]]", "x Log[1 + Cosh[x]]" };
    for (size_t i = 0; i < sizeof fs / sizeof fs[0]; i++) {
        char buf[600];
        snprintf(buf, sizeof buf,
            "With[{f = %s}, With[{F = Integrate[f, x]}, FreeQ[F, Integrate] && "
            "AllTrue[{1/3, 2, 3, -1, -5/2, 5}, Abs[N[(D[F, x] - f) /. x -> #, 30]] < 10^-15 &]]]", fs[i]);
        check_eq(buf, "True");
    }
    /* across the pole at Pi/2 the symbolic antiderivative jumps by -Pi^2 I, and
     * Newton-Leibniz's Limit does not see the jump: it gave +4.2776 I where the
     * value is 2.17711201856134 - 4.70236474060939 I (30-digit NIntegrate on
     * [0, Pi/2] + [Pi/2, 3]).  Now the stage declines there: unevaluated, or
     * right -- never the telescoped value. */
    check_eq("With[{r = Quiet[Integrate[Log[-I + Tan[x]], {x, 0, 3}, Method -> \"NewtonLeibniz\"]]}, "
             "Head[r] === Integrate || Abs[N[r - (2.17711201856134272208 - 4.70236474060939026366 I), 20]] < 10^-12]",
             "True");
    /* the definite mode leaves no trace: the indefinite answer stays general */
    check_eq("(Integrate[x Log[2 Cos[x]], {x, 0, Pi/2}]; "
             "!FreeQ[Integrate[x Log[2 Cos[x]], x], Log[2 Cos[x]]])", "True");
}

/* Campaign D7: the exponential ladder takes exponentials with no trig head
 * (x E^(2 x)/(1 + E^x)) and affine kernel arguments (Tanh[1 + x], integrated
 * in y = 1 + x), and Ei/Erf/li factors close by parts (integrate.c,
 * integrate_specialbyparts_try). */
static void test_exp_and_affine_routes(void) {
    check_antideriv("x E^(2 x)/(1 + E^x)");
    check_antideriv("x E^((5 x)/2)/(1 + E^x)");
    check_antideriv("x^2 Tanh[1 + x]^2");
    check_antideriv("I x^2 Tan[1 + x]^2");
    check_antideriv("x E^x/(3 - E^x)");
    check_definite_numeric("x E^(2 x)/(1 + E^x)", "-2", "3");
    check_definite_numeric("x^2 Tanh[1 + x]^2", "-4", "3");
    check_definite_numeric("x E^x/(E^x - 5)", "-1", "1");
    check_definite_numeric("x/(2 + E^(2 x))", "-3", "3");
    /* no polynomial weight: still the other stages' business */
    check_eq("PolyLogLadder`TrigRun[E^x/(1 + E^x), x]", "$Failed");
}

static void test_special_by_parts(void) {
    check_antideriv_pzq("E^x ExpIntegralEi[x]");
    check_antideriv_pzq("Log[x] LogIntegral[x]");
    check_antideriv_pzq("x Log[x] LogIntegral[x]");
    check_antideriv_pzq("E^x x Erf[x]");
    check_antideriv_pzq("x Erf[x^2]/E^x^2");
    check_antideriv_pzq("ExpIntegralEi[x]/x^2");
    /* LogByParts accepts on PossibleZeroQ when Simplify leaves Cosh/Sinh beside E^x */
    check_antideriv_pzq("Log[1 + E^x] Tanh[x]^2");
    /* DerivativeDivides writes ArcTanh[Tanh[x]] back as x (a continuous antiderivative) */
    check_eq("Integrate[Tanh[x]^2, x]", "x - Tanh[x]");
    check_eq("Integrate[Tan[x]^2, x]", "-x + Tan[x]");
    check_eq("Integrate[Tan[x]^2, {x, 0, 1}]", "-1 + Tan[1]");
    check_eq("Block[{u = 5}, Integrate[Coth[x]^2, x]]", "x - Coth[x]");
    /* the exponential-only route is for the user's integrand only: through a
     * substitution it gave cancelling PolyLogs and an open definite integral */
    check_eq("Integrate[(1 + x)^(-1) - (x Log[x])/(1 + x)^2 + Log[x]/(1 + x), x]",
             "-2 ArcTanh[1 + 2 x] - Log[x]/(1 + x) + Log[1 + x]");
    check_eq("Integrate[Log[t]/(1 + t^2)^3, {t, 0, 1}]", "1/16 (-1 - 6 Catalan - 2 Pi)");
}

int main(void) {
    symtab_init();
    core_init();

    TEST(test_log_ladder);
    TEST(test_ladder_scoping);
    TEST(test_trig_route);
    TEST(test_log_trig);
    TEST(test_definite);
    TEST(test_support);
    TEST(test_polylog_kernel_antiderivatives);
    TEST(test_polylog_kernel_definite);
    TEST(test_polylog_branch);
    TEST(test_log_quadratic_and_products);
    TEST(test_polylog_values);
    TEST(test_log_trig_every_interval);
    TEST(test_exp_and_affine_routes);
    TEST(test_special_by_parts);

    printf("All Integrate PolyLogLadder tests passed!\n");
    return 0;
}
