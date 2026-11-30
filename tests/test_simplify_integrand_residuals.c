/* Simplify[D[F, x] - f] on the residuals of correct antiderivatives: the classes the
 * Simplify testbed (benchmark 267, tools/simplify_testbed/) found and fixed, each
 * pinned by its smallest reproducer -- and, beside it, a soundness sibling: a wrong
 * antiderivative of the same shape, which must NOT simplify to 0.
 *
 * Every reproducer is a real answer from benchmarks 256-266 (the source system is
 * named), reduced to the form its class needs. */

#include "eval.h"
#include "parse.h"
#include "expr.h"
#include "symtab.h"
#include "core.h"
#include "print.h"
#include "test_utils.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* Simplify[input] is exactly 0. */
static void assert_simplifies_to_zero(const char* input) {
    char buf[8192];
    snprintf(buf, sizeof buf, "Simplify[%s]", input);
    assert_eval_eq(buf, "0", 0);
}

/* Simplify[input] is NOT 0 (a wrong antiderivative's residual). */
static void assert_not_zero(const char* input) {
    char buf[8192];
    snprintf(buf, sizeof buf, "Simplify[%s] === 0", input);
    assert_eval_eq(buf, "False", 0);
}

/* ---- RootSum: a body rational in the root over non-rational coefficients ----------
 * D of a RootSum log part over a radical of x is RootSum[p, R(#, Sqrt[3 + x]) &]; its
 * value is the trace of R over the coefficient field.  The structural gate refused any
 * non-arithmetic coefficient (Sqrt[3 + x]), so the RootSum stayed unevaluated. */
void test_rootsum_radical_coefficients(void) {
    /* Mathilda's own answer, benchmark 257 */
    assert_simplifies_to_zero(
        "D[(69*Sqrt[3 + x] + 14*x*Sqrt[3 + x])/(21 + 7*x) + RootSum[1/175616 - (107*#1^2)/686 + #1^4 &, "
        "Log[(605 - 62276*Sqrt[3 + x]*#1 + 395136*Sqrt[3 + x]*#1^3)/605]*#1 &], x] - "
        "x^3/((3 + x)^(3/2)*(-1 - 2*x + x^2))");
    /* the trace itself: RootSum[#^3 - 2, # s/(1 + # s)] = 6 s^3/(1 + 2 s^3), s = Sqrt[x] */
    assert_simplifies_to_zero("RootSum[#^3 - 2 &, # Sqrt[x]/(1 + # Sqrt[x]) &] - 6 x^(3/2)/(1 + 2 x^(3/2))");
    /* Mathilda's answer, benchmark 265: the trace over Q(E^x, Sqrt[1 + E^(2 x)]) is taken
     * over independent symbols for the kernels (over the kernels themselves the trace alone ran past 20 s) */
    assert_simplifies_to_zero(
        "D[RootSum[9/64 + #1^2/4 + #1^4 &, Log[(-3*Sqrt[1 + (E^x)^2] + 2*#1 - 5*E^x*#1 - 16*#1^3 "
        "- 8*E^x*#1^3)/(6*E^x)]*#1 &]/2, x] - (E^x*(1 + E^x))/(Sqrt[1 + E^(2*x)]*(1 + 2*E^(2*x)))");
    /* a Log body is still not arithmetic in the root: left alone */
    assert_eval_eq("Head[RootSum[#^3 - 2 &, Log[Sqrt[x] - #] &]]", "RootSum", 0);
}

void test_rootsum_soundness(void) {
    /* the same answer with the rational part's coefficient 69 -> 70: wrong */
    assert_not_zero(
        "D[(70*Sqrt[3 + x] + 14*x*Sqrt[3 + x])/(21 + 7*x) + RootSum[1/175616 - (107*#1^2)/686 + #1^4 &, "
        "Log[(605 - 62276*Sqrt[3 + x]*#1 + 395136*Sqrt[3 + x]*#1^3)/605]*#1 &], x] - "
        "x^3/((3 + x)^(3/2)*(-1 - 2*x + x^2))");
}

/* ---- 2F1(a, b; b + 1; z): the reducible family ------------------------------------
 * F(a + 1, b; b + 1) = (b (1 - z)^(-a) - (b - a) F(a, b; b + 1))/a.  sympy writes
 * Integrate[x^m (u + v x^n)^p, x] in this family; D of it gives the a + 1 neighbour. */
void test_f21_reducible(void) {
    /* sympy's answer, benchmark 256 */
    assert_simplifies_to_zero(
        "D[(2^(1/3)*x^2*Gamma[2/5]*HypergeometricPFQ[{2/5, 2/3}, {7/5}, (x^5*Exp[I*Pi])/2])/(10*Gamma[7/5]), x]"
        " - x/(2 + x^5)^(2/3)");
    /* the recurrence itself, both orders of the upper parameters */
    assert_simplifies_to_zero(
        "Hypergeometric2F1[5/3, 7/5, 12/5, z] - (7/5 (1 - z)^(-2/3) - (7/5 - 2/3) Hypergeometric2F1[2/3, 7/5, 12/5, z])/(2/3)");
    assert_simplifies_to_zero(
        "Hypergeometric2F1[b, 1 + a, 1 + b, z] - (b (1 - z)^(-a) - (b - a) Hypergeometric2F1[a, b, 1 + b, z])/a");
    /* two steps */
    assert_simplifies_to_zero(
        "Hypergeometric2F1[2 + a, b, 1 + b, z] - ((b (1 - z)^(-1 - a) - (b - 1 - a) "
        "((b (1 - z)^(-a) - (b - a) Hypergeometric2F1[a, b, 1 + b, z])/a))/(1 + a))");
}

/* The contiguous-relation walk passes points where its raise divides by zero (c = a or
 * c = b); those are declines inside an internal probe, so no Power::infy reaches the user
 * and Check keeps its success branch (the reference's answer for 1/Sqrt[1 + x^3], benchmark 256). */
void test_f21_no_message_leak(void) {
    assert_eval_eq(
        "Check[Simplify[D[x*Hypergeometric2F1[1/3, 1/2, 4/3, -x^3], x] - 1/Sqrt[1 + x^3]], \"leaked\"]",
        "0", 0);
}

void test_f21_soundness(void) {
    /* not reducible: c - b = 2 */
    assert_not_zero("Hypergeometric2F1[5/3, 7/5, 17/5, z] - Hypergeometric2F1[2/3, 7/5, 17/5, z]");
    /* reducible family, wrong coefficient */
    assert_not_zero(
        "Hypergeometric2F1[5/3, 7/5, 12/5, z] - (7/5 (1 - z)^(-2/3) - Hypergeometric2F1[2/3, 7/5, 12/5, z])/(2/3)");
}

/* ---- SinIntegral and Sinc ---------------------------------------------------------- */
void test_sinintegral_sinc(void) {
    assert_eval_eq("D[SinIntegral[x], x]", "Sin[x]/x", 0);
    /* Mathilda's answer, benchmark 264 */
    assert_simplifies_to_zero(
        "D[Log[E^(2*x) + x] + SinIntegral[x], x] - (x + 2*E^(2*x)*x + E^(2*x)*Sin[x] + x*Sin[x])/(x*(E^(2*x) + x))");
    assert_simplifies_to_zero("Sinc[x] - Sin[x]/x");
    assert_simplifies_to_zero("x Sinc[x] - Sin[x]");
    /* Sinc keeps its name where nothing cancels */
    assert_eval_eq("Simplify[Sinc[x]]", "Sinc[x]", 0);
    assert_eval_eq("Simplify[Sinc[x] + Cos[x]]", "Cos[x] + Sinc[x]", 0);
    assert_not_zero("Sinc[2 x] - Sin[x]/x");
}

/* ---- Log over its content ------------------------------------------------------------
 * Log[c w] = Log[c] + Log[w] (c > 0) and Log[w^p] = p Log[w] (-1 < p <= 1) hold on the
 * principal branch for every complex w, so a Log written over its content and the same
 * Log written whole must cancel. */
void test_log_content(void) {
    /* Maxima's answer, benchmark 263 */
    assert_simplifies_to_zero(
        "D[2*Log[x + 1]*Log[3*x + 3] - 2*(Log[x + 1]*Log[3*x + 3] - (Log[x + 1]^2 + 2*Log[3]*Log[x + 1])/2), x]"
        " - (2*Log[3 + 3*x])/(1 + x)");
    /* Mathilda's answer, benchmark 264: D[ExpIntegralEi[3 Log[Sqrt[x]]]] holds 1/Log[Sqrt[x]] */
    assert_simplifies_to_zero(
        "D[-(E^(2*x^2)*x*Sqrt[1 + x^3]) + ExpIntegralEi[3*Log[Sqrt[x]]], x] - ((-3*E^(2*x^2)*x^3)/(2*Sqrt[1 + x^3])"
        " - E^(2*x^2)*Sqrt[1 + x^3] - 4*E^(2*x^2)*x^2*Sqrt[1 + x^3] + Sqrt[x]/Log[x])");
    assert_simplifies_to_zero("Log[2] + Log[1 + x] - Log[2 + 2 x]");
    assert_simplifies_to_zero("x Log[3] + x Log[1 + x] - x Log[3 + 3 x]");
    assert_simplifies_to_zero("1/Log[Sqrt[x]] - 2/Log[x]");
    assert_simplifies_to_zero("Log[-2 x] - Log[2] - Log[-x]");
    /* the vocabulary stays where nothing cancels */
    assert_eval_eq("Simplify[Log[2 + 2 x]]", "Log[2 + 2 x]", 0);
    assert_eval_eq("Simplify[Log[Sqrt[x]]]", "Log[Sqrt[x]]", 0);
    assert_eval_eq("Simplify[Log[6 x] - Log[x]]", "Log[6]", 0);
}

void test_log_content_soundness(void) {
    /* exponents outside (-1, 1]: false on part of the plane */
    assert_not_zero("Log[x^2] - 2 Log[x]");
    assert_not_zero("Log[1/x] + Log[x]");
    assert_not_zero("Log[x^(3/2)] - 3/2 Log[x]");
    /* only the positive content comes out: Log[-2 - 2 x] = Log[2] + Log[-1 - x] */
    assert_not_zero("Log[-2 - 2 x] - Log[2] - Log[1 + x]");
}

/* ---- Euler's formula at trig-rational kernelisation -----------------------------------
 * E^(k I u) beside Cos[u]/Sin[u] (and E^(k u) beside Cosh[u]/Sinh[u]) is the same kernel:
 * E^(I u) = Cos[u] + I Sin[u].  Left opaque, the trig-rational fast path returned a
 * non-zero "simpler" form that the first-winner chain then kept. */
void test_euler_kernels(void) {
    /* Mathilda's PolyLog answer for x Tan[x], benchmark 262 */
    assert_simplifies_to_zero(
        "D[(-1/2*I)*x^2 - x*Log[1 - I*E^((-I)*x)] - x*Log[1 + I*E^((-I)*x)] - I*PolyLog[2, (-I)*E^((-I)*x)]"
        " - I*PolyLog[2, I*E^((-I)*x)], x] - x Tan[x]");
    /* Mathilda's RischTranscendental answer, benchmark 263 */
    assert_simplifies_to_zero("D[(E^((-4*I)*x)*(-1 - (4*I)*x))/16, x] - (x*(I + Tan[2*x]))/(-I + Tan[2*x])");
    /* the hyperbolic twin, benchmark 264 */
    assert_simplifies_to_zero(
        "D[(-1 - x)/2 - (E^2*ExpIntegralEi[-2 - 2*x])/4 + Log[1 + x]/(4*E^(2*x)) + ((1 + x)*Log[1 + x])/2, x]"
        " - Log[1 + x]/(1 + Coth[x])");
    assert_simplifies_to_zero("E^x Cosh[x] - Cosh[x]^2 - Sinh[x] Cosh[x]");
    /* a Cosh[x] inside a Log is not a kernel of the rational function: E^(-x) beside it
     * stays one kernel (the reference's answer, benchmark 257) */
    assert_simplifies_to_zero(
        "D[(-8/E^x + 2*x + 2*Sqrt[15]*ArcTan[(1 - 4*E^x)/Sqrt[15]] + (4*Log[2 + 2/E^(2*x) - E^(-x)])/E^x"
        " - Log[2 - E^x + 2*E^(2*x)])/4, x] + Log[2 + 2/E^(2*x) - Cosh[x] + Sinh[x]]/E^x");
}

void test_euler_kernels_soundness(void) {
    /* a different argument is a different kernel */
    assert_not_zero("E^(I x) - Cos[y] - I Sin[x]");
    /* E^(2 x) is not a multiple of I x */
    assert_not_zero("E^(2 x) Cos[x] - Cos[x]");
    assert_not_zero("E^(2 I x) Cos[x] - Cos[x]");
}

/* ---- transcendental atoms beside Root constants ------------------------------------
 * The radical function field declined on the Log factor, the generator engine on the
 * Root constant, so neither reached the residual and the bottom-up search timed out.
 * With the Log as an indeterminate the field decides it (an identity over independent
 * indeterminates holds at every specialisation). */
#define ROOT_LOG_F "(16*Sqrt[2]*ArcTan[(3^(1/4)*(1 + x)^(1/4))/Sqrt[2]])/(7*3^(3/4)) - " \
    "(16*Sqrt[2]*Log[Sqrt[2]/3^(1/4) + (1 + x)^(1/4)])/(7*3^(3/4)) - " \
    "(8*Sqrt[2]*Log[(2 + Sqrt[3]*Sqrt[1 + x])/Sqrt[3]])/(7*3^(3/4)) + (112*(1 + x)^(3/4) - " \
    "48*(1 + x)^(7/4) - 196*(1 + x)^(3/4)*Log[-1 + 3*x] + 84*(1 + x)^(7/4)*Log[-1 + 3*x] + " \
    "84*Log[-1 + 3*x]*Root[-4 + 3*#1^4 &, 2]^3)/147"
void test_root_constant_log_atoms(void) {
    /* Mathilda's ParallelMixedTower answer, benchmark 261 */
    assert_simplifies_to_zero("D[" ROOT_LOG_F ", x] - (x*Log[-1 + 3*x])/(1 + x)^(1/4)");
}

void test_root_constant_log_atoms_soundness(void) {
    /* A nonzero residual of this shape still runs into the bottom-up search, so the
     * check is on the decider, which answers in well under a second: within 5 s
     * Simplify must not have said 0. */
    assert_eval_eq("TimeConstrained[Simplify[D[" ROOT_LOG_F ", x] - (x*Log[-1 + 3*x])/(1 + x)^(1/4) /. "
                   "Root[-4 + 3*#1^4 &, 2] -> Root[-4 + 3*#1^4 &, 1]], 5, $Aborted] === 0", "False", 0);
    assert_eval_eq("TimeConstrained[Simplify[D[" ROOT_LOG_F ", x] - (x*Log[-1 + 3*x])/(1 + x)^(1/4)"
                   " + Log[-1 + 3*x]/100], 5, $Aborted] === 0", "False", 0);
}

/* ---- A constant exponential is not a transcendental atom -----------------------------
 * Simplify's trig retry turns Cos[Pi/8], Sin[Pi/8] into E^(+-I Pi/8); with Log[x] under
 * a radical the atom layer of the field engine read E^(I Pi/8) as a FREE generator beside
 * omega = I, although it is algebraic over it (g^4 = omega), and canonicalised a nonzero
 * residual to 0. A constant atom now declines the layer, as a constant kernel did. */
void test_constant_exp_atom_soundness(void) {
    /* = -4 Sqrt[1 + L] (3 + 2 L + L^2)/(5 + 4 L + L^2), L = Log[x] */
    assert_not_zero("Sqrt[1 + Log[x]] (-8 - 6 Sqrt[2] - 8 Log[x] - 4 Sqrt[2] Log[x] - 2 Sqrt[2] Log[x]^2 "
        "- 8 Cos[Pi/8] Sin[Pi/8] - 8 Cos[Pi/8] Log[x]^2 Sin[Pi/8] + 16 Sin[Pi/8]^2 + 16 Log[x] Sin[Pi/8]^2)/"
        "(4 + 3 Sqrt[2] + 4 Log[x] + 2 Sqrt[2] Log[x] + Sqrt[2] Log[x]^2 - 8 Sin[Pi/8]^2 - 8 Log[x] Sin[Pi/8]^2)");
    /* Axiom's (wrong) antiderivative of Sqrt[1 + Log[x]]/(x + x Log[x]^2), benchmark 261 */
    assert_eval_eq("TimeConstrained[Simplify[D[(2^(1/4) Cos[Pi/8] Log[2 2^(1/4) Sin[Pi/8] Sqrt[Log[x] + 1] "
        "+ Sqrt[2] Sin[Pi/8]^2 + Log[x] + Sqrt[2] Cos[Pi/8]^2 + 1] - 2^(1/4) Cos[Pi/8] Log[-2 2^(1/4) Sin[Pi/8] "
        "Sqrt[Log[x] + 1] + Sqrt[2] Sin[Pi/8]^2 + Log[x] + Sqrt[2] Cos[Pi/8]^2 + 1] + 2 2^(1/4) Sin[Pi/8] "
        "ArcTan[2^(1/4) Cos[Pi/8]/(Sqrt[Log[x] + 1] - 2^(1/4) Sin[Pi/8])] + 2 2^(1/4) Sin[Pi/8] "
        "ArcTan[2^(1/4) Cos[Pi/8]/(Sqrt[Log[x] + 1] + 2^(1/4) Sin[Pi/8])])/2, x] - "
        "Sqrt[1 + Log[x]]/(x + x Log[x]^2)], 20, $Aborted] === 0", "False", 0);
}

/* ---- A vanishing factor of a late stage's product ---------------------------------
 * TrigRationalTop / TogetherExtension handed back a product whose sum factor is 0 only
 * to the deciders at the head of the core chain, so Simplify of Simplify's answer was 0
 * (314 of 1 940 benchmark-267 residues).  Each sum factor is now decided once more. */
void test_zero_factor(void) {
    /* sympy's answer, benchmark 261: TrigRationalTop left x Sqrt[2 + 3 x] (-Log[3] - Log[2 + x] + Log[6 + 3 x]) */
    assert_simplifies_to_zero("D[(2*(3*x + 2)^(5/2)*Log[3*x + 6])/45 - (2*(3*x + 2)^(5/2)*Log[3])/45 "
        "- (4*(3*x + 2)^(5/2))/225 - (4*(3*x + 2)^(3/2)*Log[3*x + 6])/27 + (4*(3*x + 2)^(3/2)*Log[3])/27 "
        "+ (88*(3*x + 2)^(3/2))/405 - (352*Sqrt[3*x + 2])/135 + (704*ArcTan[Sqrt[3*x + 2]/2])/135, x] "
        "- x*Sqrt[2 + 3*x]*Log[2 + x]");
    /* Mathilda's answer, benchmark 261: (-1 - 3 E^x + E^x (3 + E^(-x)))/(3 + E^(-x))^(1/6) */
    assert_simplifies_to_zero("D[3^(1/3)*ArcTan[-(1/Sqrt[3]) + (2*(3 + E^(-x))^(1/6))/3^(2/3)] "
        "+ 3^(1/3)*ArcTan[1/Sqrt[3] + (2*(3 + E^(-x))^(1/6))/3^(2/3)] - (2*ArcTanh[3^(1/6)/(3 + E^(-x))^(1/6)])/3^(1/6) "
        "+ Log[3^(1/3) - 3^(1/6)*(3 + E^(-x))^(1/6) + (3 + E^(-x))^(1/3)]/(2*3^(1/6)) "
        "- Log[3^(1/3) + 3^(1/6)*(3 + E^(-x))^(1/6) + (3 + E^(-x))^(1/3)]/(2*3^(1/6)), x] + 1/(3 + E^(-x))^(1/6)");
    /* soundness: the same answer with Log[3] -> Log[2] in one term (a nonzero factor) */
    assert_not_zero("D[(2*(3*x + 2)^(5/2)*Log[3*x + 6])/45 - (2*(3*x + 2)^(5/2)*Log[2])/45 "
        "- (4*(3*x + 2)^(5/2))/225 - (4*(3*x + 2)^(3/2)*Log[3*x + 6])/27 + (4*(3*x + 2)^(3/2)*Log[3])/27 "
        "+ (88*(3*x + 2)^(3/2))/405 - (352*Sqrt[3*x + 2])/135 + (704*ArcTan[Sqrt[3*x + 2]/2])/135, x] "
        "- x*Sqrt[2 + 3*x]*Log[2 + x]");
}

/* ---- Session state a timed-out Simplify leaves behind ------------------------------
 * A TimeConstrained that unwinds by its jump skips the frames between the deadline and
 * its own setjmp, so every nesting counter those frames had raised stays raised unless
 * it is registered with tc_register_unwind_counter.  Benchmark 267 found two that were
 * not, both batch-order dependent (each case alone gave 0):
 *   - the Times trig canonicaliser's suppress counter (trig_canon.c, raised by
 *     Simplify's trig transforms): once left at 1, Cos[x] Sec[x] stayed unevaluated for
 *     the rest of the session, and every Log[Sec[x] (x Cos[x] + Sin[x])] - Log[x +
 *     Tan[x]]-shaped residual after it (3 FriCAS answers, benchmark 259) stayed non-zero;
 *   - simp_log_apply's recursion guard, which closed the Log fusion the same way.
 * The matcher's recursion depth and Trace's suppression were in the same state.  The
 * polluter is a FriCAS residual whose Simplify runs past a 5 s budget (benchmark 261). */
#include "trig_canon.h"
#include "match.h"
#include "simp/simp_log.h"
#define TC_POLLUTER_F \
    "((((((Sinh[(x)+(1)])^(3))+(((((3)*(Cosh[(x)+(1)]))+(((((((((-(1))))*(x))+(((-(1))))))*(S" \
    "inh[1]))+(((((((-(1))))*(x))+(((-(1))))))*(Cosh[1]))))))*((Sinh[(x)+(1)])^(2))))+((((((3" \
    ")*((Cosh[(x)+(1)])^(2)))+((((((((2)*(x))+(2)))*(Sinh[1]))+(((((2)*(x))+(2)))*(Cosh[1])))" \
    ")*(Cosh[(x)+(1)])))+(((-(1))))))*(Sinh[(x)+(1)])))+((((((Cosh[(x)+(1)])^(3))+((((((((((-" \
    "(1))))*(x))+(((-(1))))))*(Sinh[1]))+(((((((-(1))))*(x))+(((-(1))))))*(Cosh[1]))))*((Cosh" \
    "[(x)+(1)])^(2))))+((((-(1))))*(Cosh[(x)+(1)])))+(((((((((-(3))))*(x))+(((-(3))))))*(Sinh" \
    "[1]))+(((((((-(3))))*(x))+(((-(3))))))*(Cosh[1]))))))))/((((((((((x)+(1)))*(Sinh[1]))+((" \
    "((x)+(1)))*(Cosh[1]))))*((Sinh[(x)+(1)])^(2)))+(((((((((2)*(x))+(2)))*(Sinh[1]))+(((((2)" \
    "*(x))+(2)))*(Cosh[1]))))*(Cosh[(x)+(1)]))*(Sinh[(x)+(1)])))+(((((((((x)+(1)))*(Sinh[1]))" \
    "+((((x)+(1)))*(Cosh[1]))))*((Cosh[(x)+(1)])^(2)))+(((((((((-(1))))*(x))+(((-(1))))))*(Si" \
    "nh[1]))+(((((((-(1))))*(x))+(((-(1))))))*(Cosh[1]))))))))"
#define TC_POLLUTER_DF \
    "-(E^x/(1 + x)^2) + E^x/(1 + x) + (2*Csch[1 + x]*Sech[1 + x])/(1 + Tanh[1 + x])^2 + (2*Cs" \
    "ch[1 + x]^2)/(1 + Tanh[1 + x])"
void test_timeout_leaves_no_state(void) {
    char buf[8192];
    const char* budgets[] = { "2", "5" };
    for (size_t i = 0; i < 2; i++) {
        snprintf(buf, sizeof buf, "TimeConstrained[Simplify[D[ToExpression[%s], x] - (%s)], %s, 0]; 0",
                 "\"" TC_POLLUTER_F "\"", TC_POLLUTER_DF, budgets[i]);
        assert_eval_eq(buf, "0", 0);
        ASSERT(*trig_canon_suppress_counter() == 0);
        ASSERT(*match_recursion_depth_counter() == 0);
        ASSERT(*eval_trace_suppress_counter() == 0);
        ASSERT(*simp_log_depth_counter() == 0);
        assert_eval_eq("Cos[x] Sec[x]", "1", 0);
        assert_eval_eq("Expand[Sec[x] (x Cos[x] + Sin[x])]", "x + Tan[x]", 0);
        assert_simplifies_to_zero("Log[Sec[x]*(x*Cos[x] + Sin[x])] - Log[x + Tan[x]]");
        assert_simplifies_to_zero("Log[Sech[x]*(x*Cosh[x] + Sinh[x])] - Log[x + Tanh[x]]");
    }
}

int main(void) {
    symtab_init();
    core_init();

    TEST(test_rootsum_radical_coefficients);
    TEST(test_rootsum_soundness);
    TEST(test_f21_reducible);
    TEST(test_f21_no_message_leak);
    TEST(test_f21_soundness);
    TEST(test_sinintegral_sinc);
    TEST(test_log_content);
    TEST(test_log_content_soundness);
    TEST(test_euler_kernels);
    TEST(test_euler_kernels_soundness);
    TEST(test_root_constant_log_atoms);
    TEST(test_root_constant_log_atoms_soundness);
    TEST(test_constant_exp_atom_soundness);
    TEST(test_zero_factor);
    TEST(test_timeout_leaves_no_state);

    printf("All Simplify integrand-residual tests passed.\n");
    return 0;
}
