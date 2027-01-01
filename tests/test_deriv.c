/*
 * test_deriv.c -- Correctness tests for the native D, Dt, Derivative.
 *
 * Exercises the full dispatch surface of src/deriv.c: the partial-
 * derivative fast paths for Plus/Times/Power/List, every elementary
 * unary function derivative, the chain rule on unknown single and
 * multi-argument functions, Derivative[n][f][g] reduction, higher-order
 * derivatives via {x, n}, mixed derivatives via D[f, x, y, ...], and
 * the full complement of Dt (total) identities.
 */

#include "test_utils.h"
#include "eval.h"
#include "parse.h"
#include "expr.h"
#include "symtab.h"
#include "core.h"
#include "print.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* Compare evaluate(input) against expected, in FullForm so intermediate
 * orderings don't trip us up. */
static void check(const char* input, const char* expected) {
    Expr* e = parse_expression(input);
    ASSERT_MSG(e != NULL, "Failed to parse: %s", input);
    Expr* v = evaluate(e);
    char* got = expr_to_string_fullform(v);
    ASSERT_MSG(strcmp(got, expected) == 0,
               "Derivative mismatch for %s:\n    expected: %s\n    got:      %s",
               input, expected, got);
    free(got);
    expr_free(v);
    expr_free(e);
}

/* Symbolic-equality check: reduce (lhs) - (rhs) via Expand[Together[...]]
 * and require the final form to be 0. Handy when the canonical form
 * from the printer differs from our hard-coded spelling. */
static void check_zero(const char* expr) {
    char buf[1024];
    snprintf(buf, sizeof(buf), "Expand[Together[%s]]", expr);
    Expr* e = parse_expression(buf);
    ASSERT_MSG(e != NULL, "Failed to parse: %s", buf);
    Expr* v = evaluate(e);
    char* got = expr_to_string_fullform(v);
    ASSERT_MSG(strcmp(got, "0") == 0,
               "Expected zero for %s, got %s", expr, got);
    free(got);
    expr_free(v);
    expr_free(e);
}

/* --- Base cases & structural rules ------------------------------------ */
static void test_base_cases(void) {
    check("D[5, x]", "0");
    check("D[Pi, x]", "0");
    check("D[x, x]", "1");
    check("D[y, x]", "0");
    check("D[x, y]", "0");
}

/* --- Sum, product and power rules ------------------------------------- */
static void test_algebraic_rules(void) {
    check("D[a x + b y, x]", "a");
    check("D[x^2, x]", "Times[2, x]");
    check("D[x^3, x]", "Times[3, Power[x, 2]]");
    /* product rule on three factors */
    check_zero("D[x y z, x] - y z");
    check_zero("D[x y z, y] - x z");
    /* f^g with both varying -- x^x */
    check_zero("D[x^x, x] - x^x (1 + Log[x])");
}

/* --- Elementary unary chain rules ------------------------------------- */
static void test_elementary_chain(void) {
    check_zero("D[Sin[x], x] - Cos[x]");
    check_zero("D[Cos[x], x] + Sin[x]");
    check_zero("D[Tan[x], x] - Sec[x]^2");
    check_zero("D[Cot[x], x] + Csc[x]^2");
    check_zero("D[Sec[x], x] - Sec[x] Tan[x]");
    check_zero("D[Csc[x], x] + Csc[x] Cot[x]");

    check_zero("D[ArcSin[x], x] - 1/Sqrt[1 - x^2]");
    check_zero("D[ArcCos[x], x] + 1/Sqrt[1 - x^2]");
    check_zero("D[ArcTan[x], x] - 1/(1 + x^2)");
    check_zero("D[ArcCot[x], x] + 1/(1 + x^2)");

    check_zero("D[Sinh[x], x] - Cosh[x]");
    check_zero("D[Cosh[x], x] - Sinh[x]");
    check_zero("D[Tanh[x], x] - Sech[x]^2");

    check_zero("D[Exp[x], x] - Exp[x]");
    check_zero("D[Log[x], x] - 1/x");
    check_zero("D[Sqrt[x], x] - 1/(2 Sqrt[x])");

    /* chain rule with a non-trivial inner argument */
    check_zero("D[Sin[x^2], x] - 2 x Cos[x^2]");
    check_zero("D[Exp[a x], x] - a Exp[a x]");
    check_zero("D[Log[b, x], x] - 1/(x Log[b])");
}

/* --- Unknown-function chain rule (Derivative introduction) ------------ */
static void test_chain_unknown(void) {
    check("D[f[x], x]", "Derivative[1][f][x]");
    check_zero("D[f[g[x]], x] - Derivative[1][f][g[x]] Derivative[1][g][x]");
    check("D[f[x, y], x]", "Derivative[1, 0][f][x, y]");
    check("D[f[x, y], y]", "Derivative[0, 1][f][x, y]");
}

/* --- Chain on existing Derivative expressions ------------------------- */
static void test_chain_on_derivative(void) {
    check("D[Derivative[2][f][x], x]", "Derivative[3][f][x]");
    check_zero("D[Derivative[1][f][x^2], x] - 2 x Derivative[2][f][x^2]");
}

/* --- Higher-order derivatives and mixed partials ---------------------- */
static void test_higher_order(void) {
    check("D[x^3, {x, 2}]", "Times[6, x]");
    check("D[x^3, {x, 3}]", "6");
    check("D[x^3, {x, 0}]", "Power[x, 3]");
    check_zero("D[Sin[a x], {x, 2}] + a^2 Sin[a x]");
    /* mixed partial should commute */
    check_zero("D[x^2 y^3, x, y] - D[x^2 y^3, y, x]");
    check_zero("D[x^2 y^3, x, y] - 6 x y^2");
}

/* --- Threading across lists ------------------------------------------- */
static void test_list_threading(void) {
    check("D[{x, x^2, Sin[x]}, x]", "List[1, Times[2, x], Cos[x]]");
}

/* --- Piecewise / UnitStep higher derivatives -------------------------- */
static void test_piecewise_deriv(void) {
    /* D differentiates each Piecewise value (the conditions ride through);
     * because Piecewise is HoldAll the value derivatives must be reduced. */
    check("D[Piecewise[{{x^2, x > 0}, {x^3, x < 0}}, 1], x]",
          "Piecewise[List[List[Times[2, x], Greater[x, 0]], "
          "List[Times[3, Power[x, 2]], Less[x, 0]]], 0]");
    /* D[Indeterminate, x] = Indeterminate (not 0). */
    check("D[Indeterminate, x]", "Indeterminate");
    /* UnitStep' is a Piecewise; every higher derivative must reproduce the
     * same Piecewise[{{Indeterminate, x == 0}}, 0] rather than degrade into
     * Derivative[1,0][Piecewise][...] garbage. */
    const char* ustep = "Piecewise[List[List[Indeterminate, Equal[x, 0]]], 0]";
    check("D[UnitStep[x], {x, 1}]", ustep);
    check("D[UnitStep[x], {x, 2}]", ustep);
    check("D[UnitStep[x], {x, 3}]", ustep);
    check("D[UnitStep[x], {x, 5}]", ustep);
}

/* --- Piecewise derivatives of the integer-rounding functions ---------- */
static void test_rounding_deriv(void) {
    /* Floor'/Ceiling' are 0 off the integer jump set, Indeterminate on it. */
    check("D[Floor[x], x]",
          "Piecewise[List[List[0, Greater[x, Floor[x]]]], Indeterminate]");
    check("D[Ceiling[x], x]",
          "Piecewise[List[List[0, Less[x, Ceiling[x]]]], Indeterminate]");
    /* Round' jump set is the half-integers. */
    check("D[Round[x], x]",
          "Piecewise[List[List[0, And[NotElement[Plus[Rational[-1, 2], Re[x]], "
          "Integers], NotElement[Plus[Rational[-1, 2], Im[x]], Integers]]]], "
          "Indeterminate]");
    /* IntegerPart' = 0, FractionalPart' = 1, off the integer jump set. */
    check("D[IntegerPart[x], x]",
          "Piecewise[List[List[0, And[Or[Equal[Re[x], 0], NotElement[Re[x], "
          "Integers]], Or[Equal[Im[x], 0], NotElement[Im[x], Integers]]]]], "
          "Indeterminate]");
    check("D[FractionalPart[x], x]",
          "Piecewise[List[List[1, And[Or[Equal[Re[x], 0], NotElement[Re[x], "
          "Integers]], Or[Equal[Im[x], 0], NotElement[Im[x], Integers]]]]], "
          "Indeterminate]");
    /* Chain rule: the D[g, x] factor rides through. */
    check("D[Floor[3 x], x]",
          "Times[3, Piecewise[List[List[0, Greater[Times[3, x], "
          "Floor[Times[3, x]]]]], Indeterminate]]");
}

/* --- Total derivative (Dt) -------------------------------------------- */
static void test_dt(void) {
    check("Dt[5]", "0");
    check("Dt[Pi]", "0");
    check("Dt[E]", "0");
    check("Dt[I]", "0");
    check("Dt[x]", "Dt[x]");
    /* Known elementary functions still fire. */
    check_zero("Dt[Sin[x]] - Cos[x] Dt[x]");
    check_zero("Dt[y^2] - 2 y Dt[y]");
    /* Dt[f, x] is the TOTAL derivative: variables other than x are
     * implicit functions of x, so they do not vanish (unlike D). */
    check("Dt[x^2, x]", "Times[2, x]");
    check("Dt[x, x]", "1");
    check("Dt[n, x]", "Dt[n, x]");      /* irreducible, stays unevaluated */
    check("Dt[Pi, x]", "0");            /* distinguished constant vanishes */
    check_zero("Dt[y^2, x] - 2 y Dt[y, x]");
    check_zero("Dt[a x, x] - (a + x Dt[a, x])");
    check_zero("Dt[a x + b, x] - (a + x Dt[a, x] + Dt[b, x])");
    check("Dt[x^2, {x, 2}]", "2");
}

/* --- Distribution over Equal -------------------------------------------- */
static void test_equal_distribution(void) {
    /* MMA: D[a == b, x] -> 0 == 0 -> True (both sides x-free).
     * (a == a evaluates to True *before* reaching D, so the canonical
     * test uses two distinct symbols.) */
    check("D[a == b, x]", "True");
    /* Plus inside Equal -- the classic implicit-circle setup. */
    check("D[x^2 + y^2 == 1, x]", "Equal[Times[2, x], 0]");
    /* Both sides depend on x. */
    check("D[Sin[x] == Cos[x], x]",
          "Equal[Cos[x], Times[-1, Sin[x]]]");
    /* Chained Equal: parser produces a single Inequality node, and D
     * distributes through each value slot, leaving the Equal operator
     * symbols verbatim. */
    /* a == b == c parses to the variadic Equal (review W12) */
    check("D[Sin[x] == Cos[x] == Tan[x], x]",
          "Equal[Cos[x], Times[-1, Sin[x]], Power[Sec[x], 2]]");
    check("D[Sin[x] == Cos[x] < Tan[x], x]",
          "Inequality[Cos[x], Equal, Times[-1, Sin[x]], Less, Power[Sec[x], 2]]");
}

/* --- NonConstants option ------------------------------------------------ */
static void test_nonconstants(void) {
    /* The implicit-derivative base case: a symbol declared NonConstant
     * produces a literally-unevaluated D[sym, var, NonConstants -> {...}]. */
    check("D[y, x, NonConstants -> {y}]",
          "D[y, x, Rule[NonConstants, List[y]]]");
    /* Single-symbol shorthand canonicalises to a List. */
    check("D[y, x, NonConstants -> y]",
          "D[y, x, Rule[NonConstants, List[y]]]");
    /* Constant short-circuit must NOT fire on symbols that mention a
     * declared-non-constant symbol. */
    check_zero("D[2 y, x, NonConstants -> {y}] - 2 D[y, x, NonConstants -> {y}]");
    /* Symbols not in the list still vanish. */
    check("D[z, x, NonConstants -> {y}]", "0");
    /* x itself differentiates to 1, regardless of NonConstants. */
    check("D[x, x, NonConstants -> {y}]", "1");
    /* The full implicit-circle worked example from the MMA docs. */
    check_zero("D[x^2 + y^2 == 1, x, NonConstants -> y] - "
               "(2 x + 2 y D[y, x, NonConstants -> {y}] == 0)");
    /* Multiple non-constant symbols. */
    check_zero("D[x + y + z, x, NonConstants -> {y, z}] - "
               "(1 + D[y, x, NonConstants -> {y, z}] + "
               "D[z, x, NonConstants -> {y, z}])");
}

/* An undifferentiable SUBexpression must not take the whole call down.
 *
 * compute_deriv returns NULL for "I cannot differentiate this", which is
 * a valid answer only at the top level. Every recursive site stores the
 * result straight into an argument slot, and a NULL there is dereferenced
 * unconditionally by evaluate_step -- i.e. a segfault. deriv_of now emits
 * the inert D[g, x] instead, so each case below both survives and gives
 * the Mathematica answer: whatever can be differentiated is, and only the
 * opaque part stays inert.
 *
 * Inactive[Integrate][f[u], Sqrt[x]] is the witness: an inert integral
 * whose integration "variable" is not a symbol. Reached in the wild from
 * Integrate[1/((x^2 - 3x + 1) Sqrt[x^3 - x]), x], which segfaulted. */
static void test_undifferentiable_subexpression(void) {
    /* The witness used to be Inactive[Integrate][f[u], Sqrt[x]]; the reference
     * differentiates that by the Leibniz rule (see test_compound_head), so a
     * held expression, which it keeps inert, stands in. */
    const char* INT = "Hold[x]";
    const char* DINT = "D[Hold[x], x]";
    char buf[512], exp[512];

    /* Bare: already worked -- compute_deriv's own NULL keeps D unevaluated. */
    snprintf(buf, sizeof(buf), "D[%s, x]", INT);
    check(buf, DINT);

    /* Plus: the sum rule. The differentiable term still differentiates. */
    snprintf(buf, sizeof(buf), "D[%s + 1, x]", INT);
    check(buf, DINT);
    snprintf(buf, sizeof(buf), "D[1 + %s + 2, x]", INT);
    check(buf, DINT);
    snprintf(buf, sizeof(buf), "D[%s + g[x], x]", INT);
    snprintf(exp, sizeof(exp), "Plus[%s, Derivative[1][g][x]]", DINT);
    check(buf, exp);

    /* Times: the product rule. */
    snprintf(buf, sizeof(buf), "D[2 %s, x]", INT);
    snprintf(exp, sizeof(exp), "Times[2, %s]", DINT);
    check(buf, exp);

    /* Power and composition: the chain rule. */
    snprintf(buf, sizeof(buf), "D[%s^2, x]", INT);
    snprintf(exp, sizeof(exp),
             "Times[2, %s, Hold[x]]",
             DINT);
    check(buf, exp);
    snprintf(buf, sizeof(buf), "D[Sin[%s], x]", INT);
    snprintf(exp, sizeof(exp),
             "Times[Cos[Hold[x]], %s]",
             DINT);
    check(buf, exp);

    /* List threading. */
    snprintf(buf, sizeof(buf), "D[{%s + 1}, x]", INT);
    snprintf(exp, sizeof(exp), "List[%s]", DINT);
    check(buf, exp);

    /* Dt takes the same recursion. The wrap stays D, not Dt, on purpose:
     * re-emitting Dt re-enters builtin_dt and recurses without bound
     * (see the note at deriv.c:2850). */
    snprintf(buf, sizeof(buf), "Dt[%s + 1, x]", INT);
    check(buf, DINT);

    /* Cancellation and free-of still short-circuit to 0. */
    snprintf(buf, sizeof(buf), "D[%s - %s, x]", INT, INT);
    check(buf, "0");
    snprintf(buf, sizeof(buf), "D[%s + 1, y]", INT);
    check(buf, "0");
}

/* A compound head is an unknown function of its arguments, as in the
 * reference; a head depending on x adds the term through the head. FeynCalc's
 * FCLoopGLIDifferentiate differentiates GLI[topo, {..}][m]. */
static void test_compound_head(void) {
    check("D[g[a][x], x]", "Derivative[1][g[a]][x]");
    check("D[g[a, {1}][x], x]", "Derivative[1][g[a, List[1]]][x]");
    check("D[g[a][x, y], x]", "Derivative[1, 0][g[a]][x, y]");
    check("D[g[a][x^2], x]", "Times[2, x, Derivative[1][g[a]][Power[x, 2]]]");
    check("D[g[a][x], {x, 2}]", "Derivative[2][g[a]][x]");
    check("D[g[a][y], x]", "0");
    check("D[g[x][y], x]", "Derivative[1][g][x][y]");
    check("D[g[x][x], x]", "Plus[Derivative[1][g[x]][x], Derivative[1][g][x][x]]");
    /* inactive integral: the Leibniz rule over a non-list variable, inert otherwise */
    check("D[Inactive[Integrate][f[u], Sqrt[x]], x]", "Times[Rational[1, 2], Power[x, Rational[-1, 2]], f[u]]");
    check("D[Inactive[Integrate][f[x, u], u], x]", "Inactive[Integrate][Derivative[1, 0][f][x, u], u]");
    check("D[Inactive[Integrate][f[u], {u, Sqrt[x]}], x]",
          "D[Inactive[Integrate][f[u], List[u, Power[x, Rational[1, 2]]]], x]");
    /* a fixed limit contributes no term, even where the integrand has a pole
     * there (it was 0 times ComplexInfinity: Indeterminate) */
    check("D[Inactive[Integrate][1/Sqrt[t^3 - 1], {t, 1, Y}], Y]", "Power[Plus[-1, Power[Y, 3]], Rational[-1, 2]]");
    check("D[Inactive[Integrate][1/(t - 1), {t, 1, x^2}], x]", "Times[2, x, Power[Plus[-1, Power[x, 2]], -1]]");
    check("D[Inactive[Integrate][f[t], {t, 1, 2}], x]", "0");
    check("D[Integrate[f[t], {t, 1, 2}], x]", "0");
}

/* --- D through an unevaluated Sum / Product ---------------------------- */
/* The bound index must not leak: D[Sum[x^k/k, {k, 1, n}], x] used to give
 * x^(-1 + k) Derivative[1, 0][Sum][x^k/k, {k, 1, n}]. */
static void test_d_through_sum(void) {
    /* sum_{k=1}^n x^(k-1) = (x^n - 1)/(x - 1) */
    check_zero("D[Sum[x^k/k, {k, 1, n}], x] - (x^n - 1)/(x - 1)");
    check("D[Sum[Sin[k x]/k^2, {k, 1, n}], {x, 2}]",
          "Sum[Times[-1, Sin[Times[k, x]]], List[k, 1, n]]");
    check("D[Sum[a[k] x^k, {k, 0, n}], x]",
          "Sum[Times[k, Power[x, Plus[-1, k]], a[k]], List[k, 0, n]]");
    /* index in two iterators, inner limit free of x */
    check("D[Sum[a[k] x^k, {k, 0, n}, {j, 1, m}], x]",
          "Sum[Times[k, m, Power[x, Plus[-1, k]], a[k]], List[k, 0, n]]");
    /* a limit depending on x: no term-wise rule -- stays an inert D */
    check("D[Sum[f[k] x^k, {k, 1, x}], x]",
          "D[Sum[Times[f[k], Power[x, k]], List[k, 1, x]], x]");
    /* ... unless the Sum closes (LerchPhi), when D is that of the closed form;
     * the value at 3/10 is its central difference at 40 digits */
    check("Abs[N[D[Sum[x^k/k, {k, 1, x}], x] /. x -> 3/10, 20] - 0.80614582460536749424] < 10^-15", "True");
    /* Product: Product[f] Sum[D[f]/f] */
    check("D[Product[f[k] x, {k, 1, n}], x]",
          "Times[n, Power[x, -1], Product[Times[f[k], x], List[k, 1, n]]]");
}

/* --- Applied derivatives of built-in numeric functions ------------------ */
/* Derivative[..][f][args] with f a built-in NumericFunction takes the value D
 * gives; an order derivative of a Bessel function (no closed form) has a
 * numeric value at inexact arguments.  Expected values from mpmath:
 *   mp.diff(lambda v: besselj(v, 0.625), 0.375) = -0.691633765976691104...
 *   besseli -0.877960260054631376, bessely -0.922112965352250710,
 *   besselk 0.310128368665707364;  d/dz J_{3/8}(5/8) = 0.247419323528419. */
static void test_builtin_applied_derivative(void) {
    check("Derivative[1][Sin][x]", "Cos[x]");
    check("Derivative[0, 1][BesselJ][n, z]",
          "Times[Rational[1, 2], Plus[BesselJ[Plus[-1, n], z], Times[-1, BesselJ[Plus[1, n], z]]]]");
    /* no closed form in the order: stays inert, and does not recurse */
    check("Derivative[1, 0][BesselJ][n, z]", "Derivative[1, 0][BesselJ][n, z]");
    check("Derivative[1][f][x]", "Derivative[1][f][x]");
    /* the inverse-function rule: (f^-1)' = 1/f'(f^-1), to any order */
    check("D[InverseFunction[f][x], x]",
          "Power[Derivative[1][f][InverseFunction[f][x]], -1]");
    check("D[InverseFunction[f][x], {x, 2}]",
          "Times[-1, Power[Derivative[1][f][InverseFunction[f][x]], -3], "
          "Derivative[2][f][InverseFunction[f][x]]]");
    check("InverseFunction[f]'", "Function[Power[Derivative[1][f][InverseFunction[f][Slot[1]]], -1]]");
    check("D[InverseFunction[f][g[x]], x]",
          "Times[Power[Derivative[1][f][InverseFunction[f][g[x]]], -1], Derivative[1][g][x]]");
    /* consistent with a named inverse: f = Exp gives 1/Exp[Log[x]] = 1/x */
    check("D[InverseFunction[f][x], x] /. f -> Exp", "Power[x, -1]");
    check("Abs[N[Derivative[0, 1][BesselJ][3/8, 5/8]] - 0.247419323528419] < 1*^-13", "True");
    check("Abs[Derivative[1][Gamma][0.5] - (-3.4802309069132620)] < 1*^-12", "True");
    check("Abs[N[Derivative[1, 0][BesselJ][3/8, 5/8]] - (-0.69163376597669110428)] < 1*^-14", "True");
    check("Abs[Derivative[1, 0][BesselJ][N[3/8, 30], N[5/8, 30]] - "
          "(-0.691633765976691104277513251373`30)] < 1*^-27", "True");
    check("Abs[Derivative[1, 0][BesselI][0.375, 0.625] - (-0.87796026005463137604)] < 1*^-14", "True");
    check("Abs[Derivative[1, 0][BesselY][0.375, 0.625] - (-0.92211296535225071044)] < 1*^-14", "True");
    check("Abs[Derivative[1, 0][BesselK][0.375, 0.625] - 0.31012836866570736393] < 1*^-14", "True");
    /* integer order: Y and K need a non-integer order -- stays inert */
    check("Head[Derivative[1, 0][BesselY][1.0, 0.625]]", "Derivative[1, 0][BesselY]");
}

/* --- Derivative of a built-in function symbol, as an operator ----------- */
/* Derivative[n..][f] with f a built-in NumericFunction is the closed form of
 * D[f[#1..], ...] as a pure Function, eta-reduced to a bare symbol. */
static void test_builtin_symbol_derivative(void) {
    check("Derivative[10][Exp]", "Exp");
    check("Derivative[1][Exp]", "Exp");
    check("Derivative[1][Sin]", "Cos");
    check("Derivative[2][Sin]", "Function[Times[-1, Sin[Slot[1]]]]");
    check("Derivative[1][Log]", "Function[Power[Slot[1], -1]]");
    check("Derivative[0, 1][BesselJ]",
          "Function[Times[Rational[1, 2], Plus[BesselJ[Plus[-1, Slot[1]], Slot[2]], "
          "Times[-1, BesselJ[Plus[1, Slot[1]], Slot[2]]]]]]");
    check("Derivative[2][Sin][x]", "Times[-1, Sin[x]]");
    check("Sin''[x]", "Times[-1, Sin[x]]");
    /* no closed form, or not a built-in: stays inert (and does not recurse) */
    check("Derivative[1, 0][BesselJ]", "Derivative[1, 0][BesselJ]");
    check("Derivative[1][f]", "Derivative[1][f]");
    check("Derivative[2][f][x]", "Derivative[2][f][x]");
    /* the operator in a consumer */
    check("GaussianQuadratureError[5, Exp, 0, 1]", "Times[Rational[1, 2534876467200], Exp]");
}

/* A constant base differentiates as a^b Log[a] b', without the a^(b - 1) a
 * factorisation that is a^b only for a != 0: D[0^p, p] was Indeterminate. */
static void test_constant_base_power(void) {
    check("D[0^p, p] === -(0^p Infinity)", "True");
    check("D[0^(1 - a), a] === 0^(1 - a) Infinity", "True");
    check("D[c^(1 - x), x] === -(c^(1 - x) Log[c])", "True");
    check("D[2^x, x] === 2^x Log[2]", "True");
    check("D[x^x, x] === x^(-1 + x) (x + x Log[x])", "True");
}

/* Every inverse trig / hyperbolic derivative agrees with a central finite
 * difference of the principal-branch function, at real points on both sides
 * of every cut and at complex points (review_2 W2, W3: D[ArcCosh[x], x] was
 * +0.4828 at -2.3 and D[ArcSech[x], x] was -2.0004 at -0.7). */
static void test_inverse_derivative_branches(void) {
    check("Module[{fs = {ArcSin, ArcCos, ArcTan, ArcCot, ArcSec, ArcCsc, ArcSinh, ArcCosh, "
          "ArcTanh, ArcCoth, ArcSech, ArcCsch}, pts = {-2.3, -0.7, 0.4, 1.9, -2.3 + 0.1 I, "
          "-0.7 + 0.1 I, 0.4 - 0.3 I, 1.9 - 0.2 I, 0.1 + 0.3 I}, h = 10^-6}, "
          "Max[Flatten[Table[Abs[(D[f[x], x] /. x -> p) - (f[p + h] - f[p - h])/(2 h)], "
          "{f, fs}, {p, pts}]]] < 10^-4]", "True");
    check("Sign[N[D[ArcCosh[x], x] /. x -> -23/10]]", "-1");
    check("Sign[Re[N[D[ArcSech[x], x] /. x -> -7/10]]]", "1");
    /* Series reuses the derivative: ArcCosh at -3 */
    check("Abs[(Normal[Series[ArcCosh[x], {x, -3, 1}]] /. x -> -3.001) - ArcCosh[-3.001]] < 10^-5",
          "True");
}

/* D threads into the branches of If / Which (W8): no Derivative[0, 0, 1][If]. */
static void test_if_which_deriv(void) {
    check("D[If[x > 0, x^2, x^3], x] === If[x > 0, 2 x, 3 x^2]", "True");
    check("D[Which[x < 0, Sin[x], True, x^2], x] === Which[x < 0, Cos[x], True, 2 x]", "True");
    check("FreeQ[D[If[x > 0, x^2, x^3], {x, 2}], Derivative]", "True");
}

/* A timeout inside the closed-form memo's D must not leave a permanent
 * decline (review_2 section 5 item 5): after the cut-short call the closed
 * form of the same operator is still found. */
static void test_closed_form_memo_after_abort(void) {
    check("TimeConstrained[Derivative[0, 14][BesselJ][n, z], 0.002, Null]; "
          "FreeQ[Derivative[0, 14][BesselJ][n, z], Derivative]", "True");
}

/* D through a RootSum: the held body is evaluated first (a symbol with a value
 * was taken for a constant), a global value of the bound variable does not
 * apply to it, and roots that depend on x move (t' = -P_x/P_t). */
static void test_rootsum_body(void) {
    check("Block[{dy = x^2}, Together[D[RootSum[#^2 + 1 &, Log[x - # dy] &], x] - (2 + 4 x^2)/(x + x^3)]]", "0");
    check("Block[{dt = 5}, Together[D[RootSum[Function[dt, dt^3 - dt - 1], Function[dt, Log[x - dt] dt]], x]"
          " - (3 + 2 x)/(-1 - x + x^3)]]", "0");
    check("Together[D[RootSum[#^2 - x &, Log[1 + x + #] &], x] - D[Log[(1 + x)^2 - x], x]]", "0");
    check("Together[D[RootSum[Function[t, t^2 - x], Function[t, Log[1 + x + t]]], x] - D[Log[(1 + x)^2 - x], x]]", "0");
    check("Together[Dt[RootSum[#^2 - a &, Log[b + #] &]] - (2 b Dt[b] - Dt[a])/(b^2 - a)]", "0");
    /* nested RootSums: the root of the inner sum (its own #1) is not the outer
     * one, and a parameter spelled {v} is a bound variable (D stayed
     * unevaluated inside a stored Goursat residual, which PossibleZeroQ then
     * read as zero); each against the explicit sum over the roots, at x = 1/3 */
    check("Abs[N[(D[RootSum[#^2 - 2 &, Function[{v}, Log[x - v] RootSum[#^2 - 3 &, Log[x + v #] &]]], x]"
          " - D[Sum[Log[x - v] Sum[Log[x + v w], {w, {Sqrt[3], -Sqrt[3]}}], {v, {Sqrt[2], -Sqrt[2]}}], x]) /. x -> 1/3, 30]] < 10^-20", "True");
    check("Abs[N[(D[RootSum[#^2 - 2 &, Log[x - #] RootSum[#^2 - 3 &, Log[x + #] &] &], x]"
          " - D[Sum[Log[x - v], {v, {Sqrt[2], -Sqrt[2]}}] Sum[Log[x + w], {w, {Sqrt[3], -Sqrt[3]}}], x]) /. x -> 1/3, 30]] < 10^-20", "True");
    check("Together[D[RootSum[#^2 - x &, Function[{v}, Log[1 + x + v]]], x] - D[Log[(1 + x)^2 - x], x]]", "0");
}

#if UP_VALUES
static void test_derivative_with_d_rule(void) {
    check("dPair /: D[dPair[a_,b_],v_Symbol] := dPair[D[a,v],D[b,v]]","Null");
    check("dLine[t_] := dPair[t,1]","Null");
    check("dSurface[u_,v_] := dPair[u v,u+v]","Null");
    /* Direct D and Derivative have different default dispatch. */
    check("Length[UpValues[dPair]]","1");
    check("D[dPair[t,1],t]","dPair[1, 0]");
    check("D[dLine[t],t]","dPair[1, 0]");
    check("D[dPair[1,0],t]","dPair[0, 0]");
    check("D[Evaluate[dLine[t]],t]","dPair[1, 0]");
    check("D[dLine[t],{t,2}] === Derivative[2,0][dPair][t,1]","True");
    check("dLine'[t] === Derivative[1,0][dPair][t,1]","True");
    check("dLine''[t] === Derivative[2,0][dPair][t,1]","True");
    check("dLine''[2] === Derivative[2,0][dPair][2,1]","True");
    check("Derivative[1][Function[t,dPair[t,t]]][3] === "
          "Derivative[0,1][dPair][3,3]+Derivative[1,0][dPair][3,3]","True");
    check("Derivative[1,1][dSurface][u,v] === "
          "Derivative[0,2][dPair][u v,u+v]+Derivative[1,0][dPair][u v,u+v]+"
          "u Derivative[1,1][dPair][u v,u+v]+v (Derivative[1,1][dPair][u v,u+v]+"
          "u Derivative[2,0][dPair][u v,u+v])","True");
    check("SetAttributes[dPair,UpValuesBeforeThreading]","Null");
    check("dLine''[t] === Derivative[2,0][dPair][t,1]","True");
    check("SetAttributes[dPair,UpValuesForDerivative]","Null");
    check("Attributes[dPair]","List[UpValuesBeforeThreading, UpValuesForDerivative]");
    check("dLine'[t]","dPair[1, 0]");
    check("dLine''[t]","dPair[0, 0]");
    check("dLine''[2]","dPair[0, 0]");
    check("Derivative[1,1][dSurface][u,v]","dPair[1, 0]");
    check("Derivative[1][Function[t,dPair[t,t]]][3]","dPair[1, 1]");
    check("ClearAttributes[dPair,UpValuesForDerivative]","Null");
    check("dLine''[t] === Derivative[2,0][dPair][t,1]","True");
    check("D[dLine[t],t]","dPair[1, 0]");
    /* An unrelated rule must still fall through to the scalar derivative. */
    check("SetAttributes[dOther,UpValuesForDerivative]","Null");
    check("dOther /: h[dOther[a_]] := a","Null");
    check("dFallback[t_] := dOther[t]","Null");
    check("dFallback'[t] === D[dOther[t],t]","True");
}
#endif

/* Issue #359: Derivative and InverseFunction find the definition of an indexed
 * name, g[1][x_] := ... (a SubValue), as they find a symbol's. */
static void test_derivative_of_indexed_name(void) {
    check("(g359[1][x_] := x^3; Subscript[f359, 1][x_] := x^2; k359[a_][x_, y_] := a x^2 y;"
          " r359[1][2][x_] := Sin[x]; m359[1][x_Integer] := x; h359[x_] := x^2;"
          " w359[1][x_] := Map[#^2 &, {x}]; q359[a_][x_] := a x + 1; 0)", "0");
    check("g359[1]'[2]", "12");
    check("Derivative[1][g359[1]]", "Function[Times[3, Power[Slot[1], 2]]]");
    check("h359'", "Function[Times[2, Slot[1]]]");
    check("{Subscript[f359, 1]'[3], Subscript[f359, 1]'[x], Subscript[f359, 1]''[x]}",
          "List[6, Times[2, x], 2]");
    check("Derivative[1, 1][k359[3]][x, y]", "Times[6, x]");
    check("r359[1][2]''[x]", "Times[-1, Sin[x]]");
    /* a body with slots of its own keeps its named parameter */
    check("w359[1]'[x]", "List[Times[2, x]]");
    check("Derivative[0][g359[1]]", "g359[1]");
    /* no rule for this index, or none that applies to a symbol: inert */
    check("g359[2]'[x]", "Derivative[1][g359[2]][x]");
    check("m359[1]'[x]", "Derivative[1][m359[1]][x]");
    check("D[g359[2][x], x]", "Derivative[1][g359[2]][x]");
    /* the user's own rule for the derivative wins */
    check("(Derivative[1][g359[1]] = Cos; g359[1]'[0])", "1");
    check("{InverseFunction[q359[2]][7], q359[2][InverseFunction[q359[2]][y]]}", "List[3, y]");
    check("InverseFunction[q359[a]][y]", "Times[Power[a, -1], Plus[-1, y]]");
    check("InverseFunction[g359[2]][y]", "InverseFunction[g359[2]][y]");
    check("InverseFunction[q359[x]][y]", "InverseFunction[q359[x]][y]");   /* x is the rule's variable */
}

int main(void) {
    symtab_init();
    core_init();

    TEST(test_base_cases);
    TEST(test_builtin_symbol_derivative);
    TEST(test_compound_head);
    TEST(test_algebraic_rules);
    TEST(test_elementary_chain);
    TEST(test_chain_unknown);
    TEST(test_chain_on_derivative);
    TEST(test_higher_order);
    TEST(test_list_threading);
    TEST(test_piecewise_deriv);
    TEST(test_rounding_deriv);
    TEST(test_dt);
    TEST(test_equal_distribution);
    TEST(test_nonconstants);
    TEST(test_rootsum_body);
    TEST(test_undifferentiable_subexpression);
    TEST(test_d_through_sum);
    TEST(test_builtin_applied_derivative);
    TEST(test_constant_base_power);
    TEST(test_inverse_derivative_branches);
    TEST(test_if_which_deriv);
    TEST(test_closed_form_memo_after_abort);
#if UP_VALUES
    TEST(test_derivative_with_d_rule);
    TEST(test_derivative_of_indexed_name);
#endif

    printf("All derivative tests passed.\n");
    return 0;
}
