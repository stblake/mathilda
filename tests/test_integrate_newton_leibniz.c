/* test_integrate_newton_leibniz.c
 *
 * Unit + stress tests for definite integration by the Newton-Leibniz rule
 * (the fundamental theorem of calculus):
 *
 *   Integrate[f, {x, a, b}]                       (automatic dispatch)
 *   Integrate[f, {x, a, b}, Method -> "NewtonLeibniz"]
 *   Integrate`NewtonLeibniz[f, {x, a, b}]         (explicit entry point)
 *   Integrate`SingularPoints[expr, {x, a, b}]     (the pole detector)
 *
 * Correctness is asserted three ways:
 *   1. exact closed-form results for textbook integrals,
 *   2. the detector's interior-pole list on hand-checked rational inputs,
 *   3. a numeric differential cross-check against NIntegrate for a stress
 *      batch (the symbolic definite value must agree with the numerical one).
 */

#include "core.h"
#include "test_utils.h"
#include "expr.h"
#include "eval.h"
#include "parse.h"
#include "symtab.h"
#include "message.h"

#include <stdio.h>
#include <string.h>

/* Evaluate `input`, assert its printed form equals `expected`. */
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

/* Assert Integrate[f, {x, a, b}] agrees numerically with NIntegrate. */
static void num_match(const char* f, const char* a, const char* b) {
    char buf[2048];
    snprintf(buf, sizeof(buf),
             "N[Abs[Integrate[%s, {x, %s, %s}] - "
             "NIntegrate[%s, {x, %s, %s}]]] < 1/100000000",
             f, a, b, f, a, b);
    check_eq(buf, "True");
}

/* ------------------------------------------------------------------ */
/* 1. Pole detector: interior real roots of Denominator[Together[.]].   */
/* ------------------------------------------------------------------ */
static void test_detector(void) {
    check_eq("Integrate`SingularPoints[1/(x - 1), {x, 0, 3}]",  "{1}");
    check_eq("Integrate`SingularPoints[1/(x - 1), {x, 2, 3}]",  "{}");
    check_eq("Integrate`SingularPoints[1/((x - 1)(x - 2)), {x, 0, 3}]", "{1, 2}");
    check_eq("Integrate`SingularPoints[1/(x^2 + 1), {x, -5, 5}]", "{}");
    /* Pole exactly on an endpoint is NOT interior. */
    check_eq("Integrate`SingularPoints[1/(x - 1), {x, 1, 3}]",  "{}");
    /* No x in the denominator -> no poles. */
    check_eq("Integrate`SingularPoints[x^2 + 3 x, {x, -5, 5}]", "{}");
    /* Sorted ascending, several interior. */
    check_eq("Integrate`SingularPoints[1/((x + 1) x (x - 1)), {x, -2, 2}]",
             "{-1, 0, 1}");
    /* Reversed limits (a > b): interior classification is orientation-
     * independent, so the pole between the bounds is still detected. */
    check_eq("Integrate`SingularPoints[1/(x - 1), {x, 3, 0}]",  "{1}");
    check_eq("Integrate`SingularPoints[1/((x - 1)(x - 2)), {x, 3, 0}]", "{1, 2}");
    check_eq("Integrate`SingularPoints[1/(x - 1), {x, 3, 2}]",  "{}");
}

/* ------------------------------------------------------------------ */
/* 2. Core FTC on proper integrals (continuous antiderivative).         */
/* ------------------------------------------------------------------ */
static void test_proper(void) {
    check_eq("Integrate[x^2, {x, 0, 1}]",        "1/3");
    check_eq("Integrate[Sin[x], {x, 0, Pi}]",    "2");
    check_eq("Integrate[1/(1 + x^2), {x, 0, 1}]", "1/4 Pi");
    check_eq("Integrate[E^x, {x, 0, 1}]",        "-1 + E");
    check_eq("Integrate[Cos[x], {x, 0, Pi/2}]",  "1");
    /* Pole of the integrand strictly OUTSIDE the interval: proper. */
    check_eq("Integrate[1/x^3, {x, 1, 2}]",      "3/8");
    check_eq("Integrate[1/x^2, {x, -2, -1}]",    "1/2");
    check_eq("Integrate[1/x, {x, 1, 2}]",        "Log[2]");
    check_eq("Integrate[1/x, {x, 1, E}]",        "1");
}

/* ------------------------------------------------------------------ */
/* 3. Improper integrals: one-sided limits, infinite bounds.            */
/* ------------------------------------------------------------------ */
/* Antiderivatives in incomplete Gamma[-n, c x] (the tables' form for
 * Cos[x]/x^(n+1)): Newton-Leibniz needs their limits at 0, where the poles of
 * the Gamma terms cancel the integrand's own and their logarithms leave the
 * constant, and at Infinity along I x.  Integrate[(1 - Cos[x^2])/x^3, {x, 0,
 * Infinity}] was Pi/4 until DerivativeDivides closed its Cos[x^2]/x^3 piece
 * over u = x^2 (v0.6796), which handed the Gamma form to Limit, which had no
 * series for Gamma[s, z] at z = 0. */
static void test_nl_incomplete_gamma_endpoints(void) {
    check_eq("Integrate[(1 - Cos[x^2])/x^3, {x, 0, Infinity}]", "1/4 Pi");
    check_eq("Integrate[(1 - Cos[x])/x^2, {x, 0, Infinity}]",   "1/2 Pi");
    check_eq("Integrate[(1 - Cos[2 x^2])/x^3, {x, 0, Infinity}]", "1/2 Pi");
    /* = Cos[1] + SinIntegral[1] - 1 = 0.4863853762... (NIntegrate agrees);
     * not num_match: N does not yet evaluate Gamma[-1., I] */
    check_eq("Integrate[(1 - Cos[x])/x^2, {x, 0, 1}]",
             "-1 + 1/2 Pi + 1/2 (-I Gamma[-1, -I] + I Gamma[-1, I])");
    /* the endpoint limits themselves */
    check_eq("Limit[1/2 (I Gamma[-1, -I x] - I Gamma[-1, I x]) + 1/x, x -> 0, "
             "Direction -> \"FromAbove\"]", "1/2 Pi");
    check_eq("Limit[1/2 (I Gamma[-1, -I x] - I Gamma[-1, I x]), x -> Infinity]", "0");
    check_eq("Limit[Gamma[0, x] + Log[x], x -> 0]", "-EulerGamma");
    check_eq("Limit[Gamma[-2, x] - 1/(2 x^2) + 1/x + Log[x]/2, x -> 0]",
             "1/4 (3 - 2 EulerGamma)");
    check_eq("Limit[Gamma[1/2, x], x -> 0]", "Sqrt[Pi]");
}

static void test_improper(void) {
    /* Integrable endpoint singularity of the integrand. */
    check_eq("Integrate[1/Sqrt[x], {x, 0, 1}]",         "2");
    /* Infinite upper bound. */
    check_eq("Integrate[1/(1 + x^2), {x, 0, Infinity}]", "1/2 Pi");
    check_eq("Integrate[E^(-x), {x, 0, Infinity}]",      "1");
    check_eq("Integrate[1/x^2, {x, 1, Infinity}]",       "1");
    /* Issue #41: endpoint singularity (x=1) AND infinite upper bound at once.
     * Antiderivative is Sqrt[2] ArcTan[Sqrt[-1+x]/Sqrt[2]]; the endpoint value
     * Limit[Sqrt[2] ArcTan[Sqrt[-1+x]/Sqrt[2]], x -> Infinity] = Pi/Sqrt[2]
     * used to hang the whole integral. */
    check_eq("Integrate[1/((x + 1) Sqrt[x - 1]), {x, 1, Infinity}]",
             "Pi/Sqrt[2]");
}

/* ------------------------------------------------------------------ */
/* 4. Divergent integrals: interior pole -> Integrate::idiv + unevaluated. */
/* ------------------------------------------------------------------ */
static void test_divergent(void) {
    /* Genuine divergence emits Integrate::idiv (to stderr) and leaves the
     * integral unevaluated, matching Mathematica.  The warning does not affect
     * the printed result compared here. */
    check_eq("Integrate[1/x^2, {x, -1, 1}]", "Integrate[1/x^2, {x, -1, 1}]");
    check_eq("Integrate[1/x, {x, -1, 1}]",   "Integrate[1/x, {x, -1, 1}]");
    /* Reversed limits (a > b) with an interior pole are equally divergent:
     * the pole at 0 lies between the bounds regardless of orientation, so this
     * must NOT collapse to a spurious finite branch value (e.g. I Pi). */
    check_eq("Integrate[1/x, {x, 1, -1}]",    "Integrate[1/x, {x, 1, -1}]");
    check_eq("Integrate[1/x, {x, 2, -2}]",    "Integrate[1/x, {x, 2, -2}]");
    check_eq("Integrate[1/(x - 3), {x, 5, 1}]",
             "Integrate[1/(-3 + x), {x, 5, 1}]");
    /* Interior poles at x = +/-1 with F = -ArcTanh[x]: the one-sided boundary
     * values are +/-ArcTanh[1] = +/-Infinity.  These must NOT cancel to a
     * spurious finite branch residue (regression: previously returned -I Pi). */
    check_eq("Integrate[1/(x^2 - 1), {x, -Infinity, Infinity}]",
             "Integrate[1/(-1 + x^2), {x, -Infinity, Infinity}]");
    check_eq("Integrate[1/(x^2 - 1), {x, -Infinity, Infinity}, "
             "Method -> \"NewtonLeibniz\"]",
             "Integrate[1/(-1 + x^2), {x, -Infinity, Infinity}, "
             "Method -> \"NewtonLeibniz\"]");
    check_eq("Integrate[1/(1 - x^2), {x, 0, 2}]",
             "Integrate[1/(1 - x^2), {x, 0, 2}]");
}

/* ------------------------------------------------------------------ */
/* 4c. Reversed limits without an interior pole: Integrate[.,{x,a,b}]    */
/*     with a > b is the negation of the forward integral.               */
/* ------------------------------------------------------------------ */
static void test_reversed_limits(void) {
    check_eq("Integrate[x^2, {x, 1, 0}]",     "-1/3");
    check_eq("Integrate[Sin[x], {x, Pi, 0}]", "-2");
    check_eq("Integrate[1/x, {x, E, 1}]",     "-1");
    /* Reversed with a pole strictly OUTSIDE [min,max]: still proper. */
    check_eq("Integrate[1/x^2, {x, 2, 1}]",   "-1/2");
}

/* ------------------------------------------------------------------ */
/* 4b. Continuous branch-form antiderivatives (Weierstrass): the Floor-  */
/*     corrected antiderivative is continuous, so F(b)-F(a) is exact once */
/*     spurious F-denominator poles are ignored and the value is          */
/*     cross-checked against NIntegrate.                                  */
/* ------------------------------------------------------------------ */
static void test_continuous_periodic(void) {
    check_eq("Integrate[1/(2 + Cos[x]), {x, 0, 2 Pi}]",   "(2 Pi)/Sqrt[3]");
    check_eq("Integrate[1/(5 + 4 Cos[x]), {x, 0, 2 Pi}]", "2/3 Pi");
    check_eq("Integrate[1/(3 + 2 Sin[x]), {x, 0, 2 Pi}]", "(2 Pi)/Sqrt[5]");
    check_eq("Integrate[Cos[x]^2, {x, 0, 2 Pi}]",         "Pi");
    check_eq("Integrate[Sin[x]^2, {x, 0, 2 Pi}]",         "Pi");
}

/* ------------------------------------------------------------------ */
/* 5. Iterated / multiple integrals (inner = last spec, done first).    */
/* ------------------------------------------------------------------ */
static void test_iterated(void) {
    check_eq("Integrate[x y, {x, 0, 1}, {y, 0, 1}]", "1/4");
    check_eq("Integrate[x, {x, 0, 1}, {y, 0, 1}, {z, 0, 1}]", "1/2");
    /* Inner bound depends on the outer variable. */
    check_eq("Integrate[1, {x, 0, 1}, {y, 0, x}]",   "1/2");
}

/* Issue #231: the inner integral is taken knowing the outer variables'
 * ranges, as if the user had restated them as Assumptions. */
static void test_iterated_outer_ranges(void) {
    check_eq("Integrate[Abs[x + y], {x, 0, 1}, {y, 0, 1}]", "1");
    check_eq("Integrate[Abs[r], {s, 0, 4}, {r, 0, 2 + Cos[Pi s]}]", "9");
    check_eq("Integrate[Abs[r (r Cos[t] - 5)], {t, 0, 2 Pi}, {r, 0, 2}]", "20 Pi");
    check_eq("Integrate[E^(-x y), {x, 1, 2}, {y, 0, Infinity}]", "Log[2]");
    /* the outer range is open: at x = 0 the inner integral diverges */
    check_eq("Chop[Integrate[x^2 y E^(-0.8 x - 0.3 x y), {x, 0, Infinity}, "
             "{y, 0, Infinity}] - 13.888888888888889, 10^-10]", "0");
    /* a reversed outer range, a dependent inner limit, three levels */
    check_eq("Integrate[Abs[x + y], {x, 1, 0}, {y, 0, 1}]", "-1");
    check_eq("Integrate[Abs[x - y], {x, 0, 1}, {y, 0, 1}]", "1/3");
    check_eq("Integrate[Abs[x - y], {x, 0, 1}, {y, 0, x}]", "1/6");
    check_eq("Integrate[Abs[x + y], {x, -1, 1}, {y, -1, 1}]", "8/3");
    check_eq("Integrate[r^2 Abs[Sin[p]], {r, 0, 1}, {t, 0, 2 Pi}, {p, 0, Pi}]",
             "4/3 Pi");
    /* the range facts join the ambient assumptions, not replace them */
    check_eq("Assuming[c > 0, Integrate[Abs[x + y], {x, 0, c}, {y, 0, 1}]]",
             "1/2 c + 1/2 c^2");
    /* a limit not known to be real adds no fact */
    check_eq("Integrate[E^(-x y), {x, a, 2}, {y, 0, Infinity}]",
             "Integrate[E^(-x y), {x, a, 2}, {y, 0, Infinity}]");
    /* a variable rebound further in is not the outer one */
    check_eq("Integrate[Abs[x], {x, 0, 1}, {x, -1, 1}]", "1");
}

/* ------------------------------------------------------------------ */
/* 6. Explicit entry point, Method selection, Method pass-through.      */
/* ------------------------------------------------------------------ */
static void test_entry_points(void) {
    check_eq("Integrate`NewtonLeibniz[x^2, {x, 0, 1}]",              "1/3");
    check_eq("Integrate[x^2, {x, 0, 1}, Method -> \"NewtonLeibniz\"]", "1/3");
    /* Method pass-through to the inner indefinite integration. */
    check_eq("Integrate[x^3, {x, 0, 2}, Method -> \"BronsteinRational\"]", "4");
    /* Symbolic bounds with a pole-free antiderivative. */
    check_eq("Integrate[2 x, {x, a, b}]", "-a^2 + b^2");
}

/* ------------------------------------------------------------------ */
/* 7. Unevaluated when the antiderivative is unknown (no wrong value).  */
/* ------------------------------------------------------------------ */
static void test_unevaluated(void) {
    /* No closed-form antiderivative -> stays a definite Integrate. */
    check_eq("Head[Integrate[Sin[x^2 + Log[x]] Cos[x], {x, 0, 1}]]", "Integrate");
    /* Gaussian: the strict Newton-Leibniz method now closes it directly. The
     * antiderivative is (Sqrt[Pi]/2) Erf[x], and constant-factor linearity in
     * Limit resolves Limit[(Sqrt[Pi]/2) Erf[x], x -> Infinity] = Sqrt[Pi]/2,
     * so the boundary difference evaluates to Sqrt[Pi]. (The auto-dispatch
     * also closes it via the even-symmetry -> half-line Ramanujan route.) */
    check_eq("Integrate[E^(-x^2), {x, -Infinity, Infinity}, "
             "Method -> \"NewtonLeibniz\"]", "Sqrt[Pi]");
    check_eq("Integrate[E^(-x^2), {x, -Infinity, Infinity}]", "Sqrt[Pi]");
}

/* ------------------------------------------------------------------ */
/* 8. Stress: symbolic definite value vs NIntegrate.                    */
/* ------------------------------------------------------------------ */
static void test_stress_numeric(void) {
    num_match("x^3 - 2 x + 1", "-1", "2");
    num_match("x Exp[x]",      "0",  "1");
    num_match("Tan[x]",        "0",  "Pi/4");
    num_match("Log[x]",        "1",  "2");
    num_match("x/(1 + x^2)",   "0",  "1");
    num_match("1/Sqrt[1 - x^2]", "0", "1/2");
    num_match("Cosh[x]",       "0",  "1");
    num_match("Sinh[x]",       "0",  "2");
    num_match("x^2 Exp[-x]",   "0",  "1");
    num_match("1/(x^2 + 4)",   "0",  "2");
    num_match("1/(x^2 + 1)^2", "0",  "1");
    num_match("x Log[x]",      "1",  "2");
    /* Pole of the integrand outside the interval: still proper. */
    num_match("1/(1 - x)",     "2",  "5");
    num_match("1/x^3",         "1",  "3");
    /* Continuous branch-form (Weierstrass) antiderivatives. */
    num_match("1/(2 + Cos[x])",   "0", "2 Pi");
    num_match("1/(5 + 4 Cos[x])", "0", "2 Pi");
    num_match("1/(3 + 2 Sin[x])", "0", "2 Pi");
}


/* Evaluate `input`, assert its printed form is `expected` AND that no message
 * fired while it ran -- the direct guard against an internal probe's
 * diagnostic reaching an enclosing Check[] (which would then return its
 * failure branch for a successful computation). */
static void check_quiet(const char* input, const char* expected) {
    unsigned long fired0 = mth_msg_fired_count();
    Expr* p = parse_expression(input);
    ASSERT(p != NULL);
    Expr* r = evaluate(p);
    char* s = expr_to_string(r);
    if (strcmp(s, expected) != 0)
        fprintf(stderr, "FAIL: %s\n  expected: %s\n  actual:   %s\n", input, expected, s);
    ASSERT_STR_EQ(s, expected);
    if (mth_msg_fired_count() != fired0)
        fprintf(stderr, "FAIL: %s fired a message\n", input);
    ASSERT(mth_msg_fired_count() == fired0);
    free(s);
    expr_free(p);
    expr_free(r);
}

/* -------------------------------------------------------------------------
 * A never-vanishing factor in the denominator.  Together[E^-t/t^2] has the
 * denominator t^2 E^t; Solve cannot treat it as a unit, so the pole set went
 * undecidable and every improper e^{-t}/t^n integral declined -- and with a
 * parameter the cascade fell through to DiffUnderInt, which ground for a
 * minute probing bases outside the assumed domain (x = -1 under x > 0).
 * References (the reference system): 1/E + ExpIntegralEi[-1];
 * E^-x - x Gamma[0, x] (= E^-x + x ExpIntegralEi[-x] for x > 0).
 * ---------------------------------------------------------------------- */
static void test_nl_exponential_denominator(void) {
    check_quiet("Integrate[Exp[-t]/t^2, {t, 1, Infinity}]", "1/E + ExpIntegralEi[-1]");
    check_quiet("Integrate[Exp[-x t]/t^2, {t, 1, Infinity}, Assumptions -> x > 0]",
                "E^(-x) + x ExpIntegralEi[-x]");
    /* Equal to the other form. The difference is an exact zero, which
     * N[.., 30] cannot certify (N::meprec at the precision cap), so it is
     * tested as a zero. */
    check_quiet("PossibleZeroQ[(E^(-x) + x ExpIntegralEi[-x]) - (E^-x - x Gamma[0, x]) /. x -> 7/3]",
                "True");
    /* DiffUnderInt pinned: silent (no idiv from its probes, no base outside
     * x > 0).  Since v0.6621 the Risch integrator decides the Ei tower its
     * parameter integral produces (campaign step 3b), so it answers, with the
     * same closed form; before, it declined. */
    check_quiet("Integrate`DiffUnderInt[Exp[-x t]/t^2, {t, 1, Infinity}, Assumptions -> x > 0]",
                "E^(-x) + x ExpIntegralEi[-x]");
}

/* The antiderivative of Log[t]/(1 + t^2)^n carries ArcTanh[1 +/- 2 I t]; its
 * Series at the t = 0 branch point dropped the Log of the inner slope
 * (-Log[2 I]/2), so every n >= 2 was off by a multiple of Pi (n = 2 by
 * -Pi/4).  And Limit at Infinity of the rational antiderivative's
 * Log[1 + x + x^2] - Log[1 - x + x^2], scaled, split a Log across a sign
 * change and came back -15/16 I Pi, so Newton-Leibniz called the convergent
 * x^4/(1 + x^2 + x^4)^3 divergent.  Reference values. */
static void test_nl_branch_point_antiderivatives(void) {
    check_eq("Integrate[Log[t]/(1 + t^2)^2, {t, 0, 1}]", "1/8 (-4 Catalan - Pi)");
    check_eq("Integrate[Log[t]/(1 + t^2)^3, {t, 0, 1}]", "1/16 (-1 - 6 Catalan - 2 Pi)");
    /* Mathar M8659, both instantiations. */
    check_eq("Abs[N[Integrate[Log[t]/(1 + t^2)^7, {t, 0, 7/4}] + 0.6655494122101222]] < 10^-10",
             "True");
    check_eq("Abs[N[Integrate[Log[t]/(1 + t^2)^3, {t, 0, 1/5}] + 0.5070095992828864]] < 10^-10",
             "True");
    check_eq("Integrate[x^4/(1 + x^2 + x^4)^3, {x, 0, Infinity}, Method -> \"NewtonLeibniz\"]",
             "Pi/(48 Sqrt[3])");
    check_eq("Limit[3/32 (Log[1 + x + x^2] - Log[1 - x + x^2]), x -> Infinity]", "0");
}

/* Mathar M14298 (symbolic form) recursed without end in the power-generator
 * abstraction: a Together nested inside another read the outer table's
 * ExpSplit`g0 as its own.  It must return (here unevaluated), not crash. */
static void test_nl_nested_expsplit_no_crash(void) {
    check_eq("Head[Quiet[Integrate[s^(1 + mu) (1 - s^2)^nu BesselJ[mu, s t], {s, 0, 1}, "
             "Assumptions -> mu > 0 && nu > 0 && t > 0]]] =!= Null", "True");
}

/* An elliptic antiderivative is cross-checked.  For Mathar M6771 the indefinite
 * cascade returns EllipticE/EllipticF of ArcSin[Sqrt[9/(8 (x - 5/8))]], whose
 * argument exceeds 1 on [5/6, 5/4]: there it is an antiderivative of -f, and it
 * telescoped to -0.12793.  The cross-check rejects it and the elliptic stage
 * answers.  (Reached once DerivativeDivides stopped grinding on the elliptic
 * kernel; before, the integral timed out.)  Reference value. */
static void test_nl_elliptic_antiderivative_crosschecked(void) {
    check_eq("Abs[N[Integrate[Sqrt[((5/4 - x) (-5/8 + x))/(7/4 - x)], {x, 5/6, 5/4}] - "
             "0.1279340024731467]] < 10^-10", "True");
}

/* Evaluate Check[input, "msg"] and assert it prints `expected`: the value is
 * right AND no user-visible message (one an enclosing Check would see) fired.
 * Internal probes that run under Quiet may still bump mth_msg_fired_count, so
 * this is the user-facing criterion check_quiet is too strict for. */
static void check_nomsg(const char* input, const char* expected) {
    char buf[4096];
    snprintf(buf, sizeof(buf), "Check[%s, \"msg\"]", input);
    check_eq(buf, expected);
}

/* Sqrt[1 - Cos[k x]]: the elliptic recogniser read the base S (1 - m Sin^2)
 * with S = A + B = 0 and divided by it, so the indefinite integral was
 * Indeterminate (Power::infy, Infinity::indet) and pre-empted the cascade;
 * Newton-Leibniz then telescoped that "antiderivative" and reported the
 * convergent integral over {0, 1} as divergent (Integrate::idiv).  A non-finite
 * antiderivative is now "no antiderivative" (silent decline), and the
 * degenerate base is declined.  Reference values derived from
 * Sqrt[1 - Cos[x]] = Sqrt[2] Abs[Sin[x/2]]. */
static void test_nl_degenerate_trig_radical(void) {
    check_nomsg("Integrate[Sqrt[1 - Cos[x]], x]", "-2 Sqrt[1 - Cos[x]] Cot[1/2 x]");
    check_nomsg("Integrate[Sqrt[1 - Cos[2 x]], x]", "-Sqrt[1 - Cos[2 x]] Cot[x]");
    check_nomsg("Integrate[Sqrt[1 - Cos[2 x]], {x, 0, 2 Pi}]", "4 Sqrt[2]");
    check_nomsg("Abs[N[Integrate[Sqrt[1 - Cos[x]], {x, 0, 1}] - 2 Sqrt[2] (1 - Cos[1/2])]] < 10^-12",
                "True");
    /* across the kink at 2 Pi: 2 Sqrt[2] (2 + 2 - 2 Cos[5])... checked numerically */
    num_match("Sqrt[1 - Cos[x]]", "0", "10");
    num_match("Sqrt[1 - Cos[3 x]]", "0", "5");
    num_match("1/Sqrt[1 - Cos[x]]", "1", "3");
}

/* An endpoint at a pole of Tan[x/2] in the continuous Weierstrass form
 * (2/Sqrt[3]) ArcTan[Tan[x/2]/Sqrt[3]] + (2 Pi/Sqrt[3]) Floor[(x - Pi)/(2 Pi)]:
 * substitution is singular there, and the one-sided Limit could not pass the
 * Floor inside the sum, so the integrals stayed unevaluated.  Values: the
 * period integral 2 Pi/Sqrt[A^2 - B^2] times the number of periods. */
static void test_nl_weierstrass_pole_endpoint(void) {
    check_nomsg("Integrate[1/(2 + Cos[x]), {x, 0, 3 Pi}]", "Sqrt[3] Pi");
    check_nomsg("Integrate[1/(1 + Sin[x]^2), {x, 0, 3 Pi}]", "(3 Pi)/Sqrt[2]");
    check_nomsg("Integrate[1/(2 + Cos[x]), {x, -Pi, 5 Pi}]", "2 Sqrt[3] Pi");
    check_nomsg("Integrate[1/(5 - 4 Cos[x]), {x, 0, 7 Pi}]", "7/3 Pi");
    num_match("1/(3 + Sin[x])", "Pi", "4 Pi");
}

/* x^n on [0, 1]: the boundary value 0^(1 + n) needs Refine / Limit to read
 * the sign of the exponent from the assumptions. */
static void test_nl_symbolic_power_at_zero(void) {
    check_nomsg("Integrate[x^n, {x, 0, 1}, Method -> \"NewtonLeibniz\", Assumptions -> n > -1]",
                "1/(1 + n)");
    check_nomsg("Integrate[x^(2 a - 1), {x, 0, 1}, Method -> \"NewtonLeibniz\", Assumptions -> a > 0]",
                "1/(2 a)");
}

/* A pole inside a head's argument (the 0 of E^(1/x)) is a singular point
 * Together[f] does not expose: Newton-Leibniz telescoped across it and
 * returned a finite value for a divergent integral, and King's reflected sum
 * of Tan[x] (0) made Integrate[Tan[x], {x, -2, 2}] "0". */
static void test_nl_hidden_poles(void) {
    check_eq("Integrate`SingularPoints[E^(1/x) x, {x, -1, 1}]", "{0}");
    check_eq("Integrate`SingularPoints[Sin[1/(x - 1/2)], {x, 0, 1}]", "{1/2}");
    check_eq("Head[Quiet[Integrate[E^(1/x) x, {x, -1, 1}]]]", "Integrate");
    check_eq("Head[Quiet[Integrate[Tan[x], {x, -2, 2}]]]", "Integrate");
    check_eq("Head[Quiet[Integrate[Tan[x], {x, -2, 2}, Method -> \"King\"]]]", "Integrate");
    /* convergent neighbours unaffected */
    check_nomsg("Integrate[Tan[x]^3, {x, -1, 1}]", "0");
}

/* A principal value with no Assumptions came back as Re[-ArcTanh[2]]: Re
 * could not evaluate ArcTanh on its cut, nor see the exact zero in
 * Log[-1/2] + Log[2]. */
static void test_nl_principal_value_real_form(void) {
    check_nomsg("Integrate[1/(1 - x^2), {x, 0, 2}, PrincipalValue -> True]", "1/2 Log[3]");
    check_nomsg("Integrate[1/(1 - x^2), {x, 0, 3}, PrincipalValue -> True]", "1/2 Log[2]");
}

/* A lower endpoint ON a branch cut, reached from off the axis.  The
 * antiderivative of Cos[x]^2/(a^2 + x^2) carries Ei[-2 a -/+ 2 I x]; at
 * x = 0 they sit on Ei's cut, where the value is the real mean of the two
 * sides, so substituting x = 0 dropped -(Pi/(4 a)) E^(2 a) and the integral
 * gained a growing exponential (5/4 Pi + 5 Pi/(4 E^(2/5)) - 5/4 E^(2/5) Pi
 * for a = 1/5; Mathar M7996).  The endpoint is now the one-sided Limit.
 * True value (Pi/(4 a)) (1 + E^(-2 a)). */
static void test_nl_endpoint_on_branch_cut(void) {
    check_nomsg("Integrate[Cos[x]^2/(1/25 + x^2), {x, 0, Infinity}]",
                "5/4 Pi + (5 Pi)/(4 E^(2/5))");
    check_nomsg("Integrate[Cos[x]^2/(1 + x^2), {x, 0, Infinity}]", "1/4 Pi + Pi/(4 E^2)");
    /* a = 7/4, m = 3: Cos^6 = (10 + 15 Cos[2x] + 6 Cos[4x] + Cos[6x])/32 and
     * Integrate[Cos[k x]/(a^2 + x^2), {x, 0, Infinity}] = Pi E^(-k a)/(2 a)
     * give (Pi/(64 a)) (10 + 15 E^(-2a) + 6 E^(-4a) + E^(-6a)). */
    check_eq("Simplify[Integrate[Cos[x]^6/(49/16 + x^2), {x, 0, Infinity}] - "
             "Pi/112 (10 + 15 E^(-7/2) + 6 E^-7 + E^(-21/2))]", "0");
    check_eq("Abs[N[Integrate[Cos[x]^6/(49/16 + x^2), {x, 0, Infinity}], 30] - "
             "NIntegrate[Cos[x]^6/(49/16 + x^2), {x, 0, Infinity}, WorkingPrecision -> 30]]"
             " < 10^-20", "True");
}

/* Integrate[(1 - Sin[x]/x)/x^a, {x, 0, Infinity}] for 1 < a < 3 (Mathar
 * M8152) was 0, with Greater::nord messages: the lower endpoint's limit read
 * Gamma[-a, I x] at x = 0 as Gamma[-a] (true only for Re(-a) > 0) and the
 * parametric power x^(1 - a) as the husk 0^(1 - a), which Together dropped.
 * Now Gamma[s, g] is expanded at g = 0 and a husk is never a limit; the value
 * is Gamma[-a] Sin[Pi a/2], positive on (1, 3).  Checked against NIntegrate
 * at WorkingPrecision 30 on both sides of a = 2. */
static void test_nl_parametric_power_endpoint(void) {
    check_nomsg("Integrate[(1 - Sin[x]/x)/x^a, {x, 0, Infinity}, Assumptions -> 1 < a < 3 && a != 2]",
                "(1/2*I) (-I)^a Gamma[-a] + (-1/2*I) I^a Gamma[-a]");
    const char* as[] = { "11/10", "7/4", "9/4", "29/10", NULL };
    for (int i = 0; as[i]; i++) {
        char buf[1024];
        snprintf(buf, sizeof buf,
                 "Abs[N[Integrate[(1 - Sin[x]/x)/x^a, {x, 0, Infinity}, "
                 "Assumptions -> 1 < a < 3 && a != 2] /. a -> %s, 30] - NIntegrate[(1 - Sin[x]/x)/x^(%s), "
                 "{x, 0, Infinity}, WorkingPrecision -> 30]] < 10^-15", as[i], as[i]);
        check_eq(buf, "True");
    }
}

/* #182: Assumptions defaults to $Assumptions, so Assuming[...] reaches a definite
 * Integrate exactly as the option does.  Without it the symbolic bound gave the
 * conditional t > 0 answer; with t > 2 in scope it is the plain value.  An
 * explicit option still wins over the ambient value, and the scope is left on exit. */
static void test_nl_assuming_default_assumptions(void) {
    check_eq("Assuming[t > 2, Integrate[Log[x], {x, 2, t}]]",
             "2 - t - 2 Log[2] + t Log[t]");
    check_eq("Integrate[Log[x], {x, 2, t}]",
             "ConditionalExpression[2 - t - 2 Log[2] + t Log[t], t > 0]");
    check_eq("Assuming[t > 2, Assuming[t < 10, Integrate[Log[x], {x, 2, t}]]]",
             "2 - t - 2 Log[2] + t Log[t]");
    check_eq("Assuming[t > 2, Integrate[Log[x], {x, 2, t}, Assumptions -> t > 5]]",
             "2 - t - 2 Log[2] + t Log[t]");
    check_eq("Assuming[a > 0, Integrate[Exp[-a x], {x, 0, Infinity}]]", "1/a");
    check_eq("$Assumptions", "True");
}

/* #183: sin^2 + cos^2 with a symbolic coefficient is a constant the interval
 * stages could not see.  The 2 Pi forms did not return (the symmetry stage halved
 * the period without end until $RecursionLimit), [0, 1] stayed unevaluated, and the
 * iterated form aborted.  The integrand now meets Simplify first when a Plus
 * carries both Sin^even and Cos^even; the symmetry descent is depth-capped. */
static void test_nl_pythagorean_symbolic_coefficient(void) {
    check_nomsg("Integrate[a Cos[v]^2 + a Sin[v]^2, {v, 0, 2 Pi}]", "2 a Pi");
    check_nomsg("Integrate[1/(r^2 Cos[t]^2 + r^2 Sin[t]^2), {t, 0, 2 Pi}]", "(2 Pi)/r^2");
    check_nomsg("Integrate[1/(r^2 Cos[t]^2 + r^2 Sin[t]^2), {t, 0, 1}]", "1/r^2");
    check_nomsg("Integrate[1/(r^2 Cos[t]^2 + r^2 Sin[t]^2), t]", "t/r^2");
    check_nomsg("Integrate[(w Cos[v])^2 w + (w Sin[v])^2 w, {w, 0, 2}, {v, 0, 2 Pi}]", "8 Pi");
    check_nomsg("Integrate[a Cos[2 v]^2 + a Sin[2 v]^2, {v, 0, 2 Pi}]", "2 a Pi");
    check_nomsg("Integrate[Sqrt[a Cos[t]^2 + a Sin[t]^2], {t, 0, 2 Pi}]", "2 Sqrt[a] Pi");
    check_nomsg("Integrate[Cos[t]^4 + 2 b Cos[t]^2 Sin[t]^2 + Sin[t]^4, {t, 0, Pi}]",
                "1/4 (3 + b) Pi");
    /* the symmetry descent itself: a constant integrand has every period */
    check_eq("Integrate[a Cos[2 v]^2 + a Sin[2 v]^2, {v, 0, 2 Pi}, Method -> \"Symmetry\"]",
             "2 a Pi");
    /* a genuinely trigonometric integrand is untouched */
    check_nomsg("Integrate[Cos[v]^2 Cos[2 v], {v, 0, 2 Pi}]", "1/2 Pi");
}

/* Issue #225: the variable of a definite integral is local, so its name may
 * appear in its own limits; the t of the limit is then free.  These used to
 * give the value at an infinite limit (Integrate[E^(-t), {t, 0, t}] was 1) or
 * stay unevaluated.  Values from the reference (equal forms). */
static void test_limit_names_variable(void) {
    check_eq("Integrate[E^(-t), {t, 0, t}]", "1 - E^(-t)");
    check_eq("Integrate[E^(-t) Sin[t], {t, 0, t}]", "1/2 - (Cos[t] + Sin[t])/(2 E^t)");
    check_eq("Integrate[E^(-t), {t, 0, 2 t}]", "1 - E^(-2 t)");
    check_eq("Integrate[1, {t, 0, t}]", "t");
    check_eq("Integrate[2 t, {t, 0, t}]", "t^2");
    check_eq("Integrate[Sin[t], {t, 0, t}]", "1 - Cos[t]");
    check_eq("Integrate[1, {t, t, 1}]", "1 - t");
    check_eq("Integrate[t, {t, t, t^2}]", "-1/2 t^2 + 1/2 t^4");
    check_eq("Integrate[E^(-t^2), {t, -t, t}]", "Sqrt[Pi] Erf[t]");
    check_eq("Integrate[1/t, {t, 1, t}, Assumptions -> t > 1]", "Log[t]");
    check_eq("Integrate[Exp[-s t], {t, 0, t}]", "1/s - 1/(E^(s t) s)");
    /* the same as with another name for the variable */
    check_eq("Integrate[1/(1 + t^2), {t, 0, t}] === Integrate[1/(1 + x^2), {x, 0, t}]", "True");
    /* a contour spec */
    check_eq("Integrate[t, {t, 0, I t}]", "-1/2 t^2");
    check_eq("Integrate[t, {t, 0, t, 2 t}]", "2 t^2");
    /* iterated: an inner limit naming the outer variable is bound by it; an
     * outer limit naming it is free */
    check_eq("Integrate[x y, {x, 0, x}, {y, 0, x}]", "1/8 x^4");
    check_eq("Integrate[t y, {t, 0, t}, {y, 0, t}]", "1/8 t^4");
    check_eq("Integrate[t, {t, 0, 1}, {t, 0, t}]", "1/6");
    /* an integral that does not close stays as written, with no t$nnn */
    check_eq("Integrate[f[t], {t, 0, t}]", "Integrate[f[t], {t, 0, t}]");
    check_eq("Quiet[Integrate[1/t^2, {t, -1, t}, Assumptions -> t > 1]]",
             "Integrate[1/t^2, {t, -1, t}, Assumptions -> t > 1]");
}

/* Issue #272: a one-sided limit at a finite point expands on its own side from
 * the start, so a Newton-Leibniz endpoint at an algebraic branch point
 * (x = 2 Sqrt[3]) no longer canonicalises symbolic branch phases (1.7 s). */
static void test_algebraic_endpoint_side(void) {
    check_eq("With[{t = AbsoluteTiming[Integrate[(12 - x^2)^(3/2), {x, -2 Sqrt[3], 2 Sqrt[3]}]]}, "
             "{t[[1]] < 0.5, t[[2]]}]", "{True, 54 Pi}");
    check_eq("With[{t = AbsoluteTiming[Integrate[(2 - x^2)^(3/2), {x, -Sqrt[2], Sqrt[2]}]]}, "
             "{t[[1]] < 0.5, t[[2]]}]", "{True, 3/2 Pi}");
    check_eq("Integrate[(12 - x^2)^(3/2), {x, 0, 2 Sqrt[3]}]", "27 Pi");
    /* = 54 Pi - 54 I Log[4 Sqrt[3]]; the spelling follows the path (v0.7555
     * reads Arg of a real function through Sign), the value is unchanged. */
    check_eq("Limit[Integrate[(12 - x^2)^(3/2), x], x -> 2 Sqrt[3], Direction -> \"FromBelow\"]",
             "1/4 (216 Pi - (216*I) Log[4 Sqrt[3]])");
}

/* Issue #273: an ArcTan of an x-quotient in the antiderivative is a jump
 * hazard only at a zero of a denominator base inside (a, b); when Reduce
 * proves there is none, under the assumptions and on a proved forward range,
 * no numeric cross-check (impossible with a symbolic parameter) is needed. */
static void test_arctan_quotient_certificate(void) {
    check_eq("Integrate[Sqrt[1 + a - y^2], {y, -Sqrt[1 + a], Sqrt[1 + a]}, Assumptions -> a > 0]",
             "1/2 (1 + a) Pi");
    check_eq("Integrate[Sqrt[1 + a - y^2], {y, -1, 1}, Assumptions -> a > 0]",
             "Sqrt[a] + (1 + a) ArcTan[1/Sqrt[a]]");
    check_eq("Integrate[Sqrt[a + b - y^2], {y, -Sqrt[a + b], Sqrt[a + b]}, Assumptions -> a > 0 && b > 0]",
             "1/2 (a + b) Pi");
    check_eq("Integrate[y^2 Sqrt[1 + a - y^2], {y, -Sqrt[1 + a], Sqrt[1 + a]}, Assumptions -> a > 0]",
             "1/8 (1 + a)^2 Pi");
    /* an unproved orientation keeps the hazard: the sign-aware answer */
    check_eq("Integrate[Sqrt[s^2 - x^2], {x, 0, s}]", "1/4 Pi s Sqrt[s^2]");
    /* a pole inside the range is still found */
    check_eq("Quiet[Integrate[Sqrt[1 - x^2]/x, {x, -1, 1}]]",
             "Integrate[Sqrt[1 - x^2]/x, {x, -1, 1}]");
}

/* -------------------------------------------------------------------------
 * The branch cuts of the special functions (review 2026-12-30, W1).
 * E^(-I x)/(x - I) integrates to E ExpIntegralEi[-1 - I x], whose argument
 * crosses the cut of Ei at x = 0; telescoped over R without that breakpoint
 * the integral was -2 I E Pi.  Truth by residues: every pole is in the upper
 * half-plane and E^(-I x) closes in the lower one, so the value is 0;
 * Cos[x]/(x - I) and Sin[x]/(x - I) pick up half of 2 Pi I E^(-1).  The
 * finite cases are checked against NIntegrate.
 * ---------------------------------------------------------------------- */
static void test_nl_special_function_cuts(void) {
    check_eq("Integrate[E^(-I x)/(x - I), {x, -Infinity, Infinity}]", "0");
    check_eq("Integrate[E^(I x)/(x + I), {x, -Infinity, Infinity}]", "0");
    check_eq("Integrate[E^(-I x)/(x - I)^2, {x, -Infinity, Infinity}]", "0");
    check_eq("Integrate[E^(-I x)/((x - I) (x - 2 I)), {x, -Infinity, Infinity}]", "0");
    check_eq("Integrate[E^(-I x)/(x - 1 - I), {x, -Infinity, Infinity}]", "0");
    check_eq("Integrate[E^(-I x)/(x - I), {x, -Infinity, Infinity}, "
             "Method -> \"NewtonLeibniz\"]", "0");
    check_eq("Integrate[Cos[x]/(x - I), {x, -Infinity, Infinity}, "
             "Method -> \"NewtonLeibniz\"]", "(I Pi)/E");
    check_eq("Integrate[Sin[x]/(x - I), {x, -Infinity, Infinity}, "
             "Method -> \"NewtonLeibniz\"]", "Pi/E");
    check_eq("Integrate[E^(I x)/(x - 2 - I), {x, -Infinity, Infinity}, "
             "Method -> \"NewtonLeibniz\"]", "(2*I) E^(-1 + 2*I) Pi");
    /* an endpoint strictly inside the cut: F(0+), not the principal value */
    check_eq("Integrate[E^(-I x)/(x - I), {x, 0, Infinity}]", "-E ExpIntegralEi[-1]");
    /* PolyLog[2, .] crossing (1, oo) once per period (was unevaluated) */
    check_eq("Abs[N[Integrate[Log[2 + Sin[x]], {x, 0, 2 Pi}] - 2 Pi Log[(2 + Sqrt[3])/2]]] < 10^-12",
             "True");
    /* (the finite-range crossings of Ei, ArcSin, ArcSinh, a fractional power
     * and PolyLog: integrate_branch_jumps_tests) */
    /* li(x) jumps by I Pi at x = 0: li(0-) = Ei(-Infinity + I Pi) = I Pi */
    check_eq("Integrate[1/Log[x], {x, -1, 1/2}]",
             "I Pi - LogIntegral[-1] + LogIntegral[1/2]");
}

/* -------------------------------------------------------------------------
 * The parameter values an antiderivative excludes (review 2026-12-30, W3).
 * Sin[n x]/n holds for n != 0; refined under Element[n, Integers] the value
 * was 0 for every n, wrong at n = 0 (2 Pi).  The orthogonality integrals were
 * 0 at n == m the same way.  The excluded values now get their own value.
 * With no assumption the generic Sin[2 n Pi]/n (undefined at n = 0) stays.
 * ---------------------------------------------------------------------- */
static void test_nl_parameter_cases(void) {
    check_eq("Integrate[Cos[n x], {x, 0, 2 Pi}, Assumptions -> Element[n, Integers]]",
             "Piecewise[{{2 Pi, n == 0}}, 0]");
    check_eq("Integrate[Cos[n x], {x, 0, Pi}, Assumptions -> Element[n, Integers]]",
             "Piecewise[{{Pi, n == 0}}, 0]");
    check_eq("Integrate[Cos[n x]^2, {x, 0, 2 Pi}, Assumptions -> Element[n, Integers]]",
             "Piecewise[{{2 Pi, n == 0}}, Pi]");
    check_eq("Integrate[Sin[n x]^2, {x, 0, Pi}, Assumptions -> Element[n, Integers]]",
             "Piecewise[{{0, n == 0}}, 1/2 Pi]");
    check_eq("Integrate[Sin[n x] Sin[m x], {x, 0, Pi}, "
             "Assumptions -> Element[n | m, Integers] && n > 0 && m > 0]",
             "Piecewise[{{1/2 Pi, m == n}}, 0]");
    check_eq("Integrate[Cos[n x] Cos[m x], {x, 0, 2 Pi}, "
             "Assumptions -> Element[n | m, Integers] && n > 0 && m > 0]",
             "Piecewise[{{Pi, m == n}}, 0]");
    check_eq("Integrate[E^(I (n - m) x), {x, 0, 2 Pi}, "
             "Assumptions -> Element[n | m, Integers]]",
             "Piecewise[{{2 Pi, m == n}}, 0]");
    /* every case of the general one, at the points */
    check_eq("With[{r = Integrate[Cos[n x] Cos[m x], {x, 0, Pi}, "
             "Assumptions -> Element[n | m, Integers]]}, "
             "{r /. {n -> 2, m -> 3}, r /. {n -> 2, m -> 2}, r /. {n -> 2, m -> -2}, "
             "r /. {n -> 0, m -> 0}}]", "{0, 1/2 Pi, 1/2 Pi, Pi}");
    /* the excluded value is excluded by the assumptions: no split */
    check_eq("Integrate[Cos[n x], {x, 0, 2 Pi}, "
             "Assumptions -> Element[n, Integers] && n != 0]", "0");
    check_eq("Integrate[Sin[n x] Sin[m x], {x, 0, Pi}, Assumptions -> "
             "Element[n | m, Integers] && n > 0 && m > 0 && n != m]", "0");
    /* undefined at the excluded value: the generic answer */
    check_eq("Integrate[Cos[n x], {x, 0, 2 Pi}]", "Sin[2 n Pi]/n");
}

/* -------------------------------------------------------------------------
 * Parametric poles that are never real (review 2026-12-30, W7).  Solve over
 * the Reals keeps x -> I a and x -> a +- I; no assumption could place them
 * against the bounds, and a smooth integrand was declared divergent.  With a
 * parameter, a Log on its cut at a breakpoint is read from each side exactly:
 * Log[a + I x] at x = 0 under a < 0 jumps by 2 Pi I.
 * ---------------------------------------------------------------------- */
static void test_nl_nonreal_parametric_poles(void) {
    check_quiet("Integrate[1/((x - a)^2 + 1), {x, 0, 1}, Assumptions -> Element[a, Reals]]",
                "-ArcTan[-1 + a] + ArcTan[a]");
    check_quiet("Integrate[1/((x - a)^2 + 1), {x, 0, 1}, Assumptions -> a > 0]",
                "-ArcTan[-1 + a] + ArcTan[a]");
    check_quiet("Integrate[1/(x - I a), {x, -1, 1}, Assumptions -> a > 0]",
                "-Log[-I + a] + Log[I + a]");
    check_quiet("Integrate[1/(x - I a), {x, -1, 1}, Assumptions -> a < 0]",
                "-(2*I) Pi - Log[-I + a] + Log[I + a]");
    check_eq("With[{r = Integrate[1/(x - I a), {x, -1, 1}, Assumptions -> a < 0]}, "
             "Chop[N[{r /. a -> -1/2, r /. a -> -3} - 2 I ArcTan[1/{-1/2, -3}]]]]", "{0, 0}");
    /* a sign the assumptions do not give: held, and no false divergence */
    check_quiet("Integrate[1/(x - I a), {x, -1, 1}, Assumptions -> Element[a, Reals] && a != 0]",
                "Integrate[1/(-I a + x), {x, -1, 1}, Assumptions -> Element[a, Reals] && a != 0]");
    check_quiet("Integrate[1/Sqrt[x^2 + a], {x, 0, 1}, Assumptions -> a > 0, "
                "Method -> \"NewtonLeibniz\"]", "-Log[2 Sqrt[a]] + Log[2 + 2 Sqrt[1 + a]]");
}

/* -------------------------------------------------------------------------
 * An infinite endpoint of a divergent integral (review 2026-12-30, E368):
 * the limit at infinity of the incomplete-Gamma antiderivative of
 * x^(p-1) Cos[x] with p > 1 ran past a minute.  The convergence certificate
 * proves the divergence first (and every limit at infinity has a budget).
 * The zero integrand a piecewise split hands the stage stays 0.
 * ---------------------------------------------------------------------- */
static void test_nl_infinite_endpoint_divergence(void) {
    check_eq("Check[Integrate[x^(p - 1) Cos[x], {x, 0, Infinity}, Assumptions -> p > 1], "
             "\"idiv\"]", "\"idiv\"");
    check_eq("Integrate[x^(p - 1) Cos[x], {x, 0, Infinity}, Assumptions -> 0 < p < 1]",
             "Cos[1/2 p Pi] Gamma[p]");
    check_quiet("Integrate[E^(-x - y) Boole[y < x], {x, 0, Infinity}, {y, 0, Infinity}]",
                "1/2");
}

/* -------------------------------------------------------------------------
 * A periodic pole family against a symbolic bound (review 2026-12-30, E238):
 * Tan[x] on {0, b} under 0 < b < Pi/2 has no pole inside; under 2 < b < 3
 * the pole Pi/2 is inside and the integral diverges.
 * ---------------------------------------------------------------------- */
static void test_nl_periodic_poles_symbolic_bound(void) {
    check_quiet("Integrate[Tan[x], {x, 0, b}, Assumptions -> 0 < b < Pi/2]", "-Log[Cos[b]]");
    check_eq("Check[Integrate[Tan[x], {x, 0, b}, Assumptions -> 2 < b < 3], \"idiv\"]",
             "\"idiv\"");
}

/* Issue #282: a symbolic bound whose antiderivative needs the continuity
 * certificate (a polylogarithm ladder in E^(I x), a RootSum, a head with
 * unknown cuts) closes when F is continuous on the hull of every admitted
 * interval -- checked numerically at several admitted values of the bound
 * and by differentiation -- and stays unevaluated when the admitted range
 * reaches a pole or a cut of F. */
static void sym_bound_match(const char* f, const char* a, const char* b,
                            const char* as, const char* tv) {
    char buf[4096];
    /* closed, matches NIntegrate at t = tv, and d/dt of it is the integrand */
    snprintf(buf, sizeof(buf),
             "Module[{r = Integrate[%s, {x, %s, %s}, Assumptions -> %s]}, "
             "FreeQ[r, Integrate] && "
             "Abs[N[(r /. t -> %s) - NIntegrate[%s, Evaluate[{x, %s, %s} /. t -> %s]]]] < 10^-9 && "
             "Abs[N[(D[r, t] - D[%s, t] (%s /. x -> %s) + D[%s, t] (%s /. x -> %s)) "
             "/. t -> %s]] < 10^-9]",
             f, a, b, as, tv, f, a, b, tv, b, f, b, a, f, a, tv);
    check_eq(buf, "True");
}

static void test_nl_symbolic_bound_hull_certificate(void) {
    /* the issue's integrand and its siblings, several admitted t each */
    const char* tvs[] = { "1/10", "1/2", "99/100" };
    for (int i = 0; i < 3; i++) {
        sym_bound_match("x Tan[x]", "-1", "t", "0 < t < 1", tvs[i]);
        sym_bound_match("x^2 Tan[x]", "-1", "t", "0 < t < 1", tvs[i]);
        sym_bound_match("x Sec[x]", "-1", "t", "0 < t < 1", tvs[i]);
        sym_bound_match("1/(x^5 + x + 3)", "0", "t", "0 < t < 1", tvs[i]);
    }
    sym_bound_match("Tan[x]", "-1", "t", "0 < t < 1", "1/2");
    sym_bound_match("Sec[x]^2", "-1", "t", "0 < t < 1", "1/2");
    sym_bound_match("x Sec[x]^2", "-1", "t", "0 < t < 1", "1/2");
    sym_bound_match("1/(x - 2)", "0", "t", "0 < t < 1", "1/2");
    sym_bound_match("x Cot[x]", "1", "t", "1 < t < 3", "29/10");
    sym_bound_match("x Cot[x]", "1", "t", "1 < t < 3", "11/10");
    sym_bound_match("x Tan[x]", "2", "t", "2 < t < 4", "39/10");
    sym_bound_match("x Tan[x]", "0", "t", "0 < t < Pi/2", "157/100");  /* range reaches the pole */
    sym_bound_match("x Tan[2 x]", "-1/2", "t", "0 < t < 1/2", "49/100");
    sym_bound_match("x/(2 + Sin[x])", "0", "t", "0 < t < 3", "29/10");
    sym_bound_match("1/(2 + Cos[x])", "0", "t", "0 < t < 5", "49/10");
    /* a symbolic lower bound, and both bounds symbolic */
    sym_bound_match("x Tan[x]", "t", "1", "-1 < t < 0", "-9/10");
    sym_bound_match("x Tan[x]", "-t", "t", "0 < t < 1", "99/100");
    sym_bound_match("x Tan[x]", "-1", "2 t", "0 < t < 1/2", "49/100");
    /* t -> 1-: the value tends to the integral over {-1, 1} */
    check_eq("Module[{r = Integrate[x Tan[x], {x, -1, t}, Assumptions -> 0 < t < 1]}, "
             "Abs[N[(r /. t -> 1) - NIntegrate[x Tan[x], {x, -1, 1}]]] < 10^-9]", "True");
    /* a pole of the integrand inside the admitted range: no finite value */
    check_eq("FreeQ[Integrate[x Tan[x], {x, -1, t}, Assumptions -> 0 < t < 2], Integrate]",
             "False");
    check_eq("FreeQ[Integrate[x Csc[x]^2, {x, 1, t}, Assumptions -> 1 < t < 4], Integrate]",
             "False");
    /* a jump of F (the cut of PolyLog[2, -(2 + Sqrt[3]) E^(-I x)] at x = Pi)
     * inside the admitted range: refused, never F(t) - F(0) */
    check_eq("FreeQ[Integrate[x/(2 + Cos[x]), {x, 0, t}, Assumptions -> 0 < t < 5], Integrate]",
             "False");
    /* an unbounded range certifies nothing */
    check_eq("FreeQ[Integrate[x Tan[x], {x, -1, t}, Assumptions -> t > 0], Integrate]",
             "False");
}

/* -------------------------------------------------------------------------
 * Issue #312: endpoints that are the symbolic roots of a radicand.  The
 * radicand 225 - 25 x^2 - 9 y^2 at y = (5/3) Sqrt[9 - x^2] substitutes to
 * 225 - 25 x^2 - 25 (9 - x^2), a zero Plus does not show; the boundary value
 * read ArcTan[(5 Sqrt[9 - x^2])/Sqrt[<that>]] as finite, a later Expand met
 * 1/0 (Power::infy) and the triple integral ran on.  Values checked against
 * NIntegrate and Pi a^2/(2 b) for INT Sqrt[a^2 - b^2 y^2] between its roots.
 * ---------------------------------------------------------------------- */
static void test_nl_radicand_root_endpoints(void) {
    /* the issue's ellipsoid, and the same after the z integration.  Check,
     * not check_quiet: the cascade's ParallelMixed probe of the outer x
     * integral raises its own internal message under Quiet, which is
     * invisible to the user and to Check */
    check_eq("Check[Integrate[3 x^2 - y, {x, -3, 3}, {y, -(5/3) Sqrt[9 - x^2], "
             "(5/3) Sqrt[9 - x^2]}, {z, (1/15) (45 - 2 Sqrt[225 - 25 x^2 - 9 y^2]), "
             "(1/15) (45 + 2 Sqrt[225 - 25 x^2 - 9 y^2])}], \"msg\"]", "216 Pi");
    check_eq("Check[Integrate[(4/15) (3 x^2 - y) Sqrt[225 - 25 x^2 - 9 y^2], {x, -3, 3}, "
             "{y, -5/3 Sqrt[9 - x^2], 5/3 Sqrt[9 - x^2]}], \"msg\"]", "216 Pi");
    /* the inner semicircle integral alone: Pi (225 - 25 x^2)/6 */
    check_quiet("Simplify[Integrate[Sqrt[225 - 25 x^2 - 9 y^2], {y, -5/3 Sqrt[9 - x^2], "
                "5/3 Sqrt[9 - x^2]}, Assumptions -> -3 < x < 3] - Pi (225 - 25 x^2)/6, "
                "-3 < x < 3]", "0");
    /* the odd part over the symmetric range */
    check_quiet("Integrate[y Sqrt[225 - 25 x^2 - 9 y^2], {y, -5/3 Sqrt[9 - x^2], "
                "5/3 Sqrt[9 - x^2]}, Assumptions -> -3 < x < 3]", "0");
    /* ellipsoids, sphere, a weighted ellipse */
    check_quiet("Integrate[1, {x, -2, 2}, {y, -3 Sqrt[1 - x^2/4], 3 Sqrt[1 - x^2/4]}, "
                "{z, -5 Sqrt[1 - x^2/4 - y^2/9], 5 Sqrt[1 - x^2/4 - y^2/9]}]", "40 Pi");
    check_quiet("Integrate[1, {x, -1, 1}, {y, -Sqrt[1 - x^2], Sqrt[1 - x^2]}, "
                "{z, -Sqrt[1 - x^2 - y^2], Sqrt[1 - x^2 - y^2]}]", "4/3 Pi");
    check_quiet("Integrate[(x + 2 y^2) Sqrt[16 - 4 x^2 - y^2], {x, -2, 2}, "
                "{y, -2 Sqrt[4 - x^2], 2 Sqrt[4 - x^2]}]", "2048/15 Pi");
    /* symbolic semi-axes: the Log-form antiderivative's boundary values */
    check_quiet("Integrate[Sqrt[1 - y^2/b^2], {y, -b, b}, Assumptions -> b > 0]",
                "1/2 b Pi");
    /* (Check: the residue stage's FindInstance probe compares under Quiet) */
    check_eq("Check[Integrate[2 c Sqrt[1 - x^2/a^2 - y^2/b^2], {x, -a, a}, "
             "{y, -b Sqrt[1 - x^2/a^2], b Sqrt[1 - x^2/a^2]}, "
             "Assumptions -> a > 0 && b > 0 && c > 0], \"msg\"]", "4/3 a b c Pi");
    /* the plain cases stay as they were */
    check_quiet("Integrate[Sqrt[r^2 - y^2], {y, -r, r}, Assumptions -> r > 0]",
                "1/2 Pi r^2");
    check_quiet("Integrate[y^2 Sqrt[1 - y^2], {y, -1, 1}]", "1/8 Pi");
}

int main(void) {
    /* The shared alarm(120) in test_utils.h is too short for this suite:
     * ~70 s on an M-series laptop, 89 s on a loaded CI runner and over 120 s
     * on another (2027-01-01); the radicand-root, degenerate trig-radical and
     * numeric stress cases are ~45 s of that between them. */
    alarm(300);
    symtab_init();
    core_init();
    test_load_init_m();   /* production environment: init.m loaded */

    TEST(test_nl_endpoint_on_branch_cut);
    TEST(test_nl_parametric_power_endpoint);

    TEST(test_nl_degenerate_trig_radical);
    TEST(test_nl_weierstrass_pole_endpoint);
    TEST(test_nl_symbolic_power_at_zero);
    TEST(test_nl_hidden_poles);
    TEST(test_nl_principal_value_real_form);

    TEST(test_nl_elliptic_antiderivative_crosschecked);

    TEST(test_nl_branch_point_antiderivatives);
    TEST(test_nl_nested_expsplit_no_crash);

    TEST(test_detector);
    TEST(test_proper);
    TEST(test_improper);
    TEST(test_nl_incomplete_gamma_endpoints);
    TEST(test_divergent);
    TEST(test_reversed_limits);
    TEST(test_continuous_periodic);
    TEST(test_iterated);
    TEST(test_iterated_outer_ranges);
    TEST(test_entry_points);
    TEST(test_unevaluated);
    TEST(test_stress_numeric);

    TEST(test_nl_exponential_denominator);
    TEST(test_nl_assuming_default_assumptions);
    TEST(test_nl_pythagorean_symbolic_coefficient);
    TEST(test_limit_names_variable);
    TEST(test_algebraic_endpoint_side);
    TEST(test_arctan_quotient_certificate);
    TEST(test_nl_special_function_cuts);
    TEST(test_nl_parameter_cases);
    TEST(test_nl_nonreal_parametric_poles);
    TEST(test_nl_infinite_endpoint_divergence);
    TEST(test_nl_periodic_poles_symbolic_bound);
    TEST(test_nl_symbolic_bound_hull_certificate);
    TEST(test_nl_radicand_root_endpoints);
    printf("All Integrate NewtonLeibniz tests passed!\n");
    return 0;
}
