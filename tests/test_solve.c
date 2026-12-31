/*
 * test_solve.c
 *
 * Unit tests for `Solve` (src/solve.c) and the polynomial-equality
 * specialist `Solve`SolvePolynomialEquality` (src/solvepoly.c).
 *
 * Outputs are compared against FullForm strings, so the canonical
 * representation of a Solve result (List[List[Rule[var, val]], ...])
 * is asserted exactly.  Order of solutions matches the per-degree
 * solver -- when the order changes intentionally, update the strings.
 */

#include <stdio.h>
#include <assert.h>
#include <string.h>
#include <stdlib.h>

#include "expr.h"
#include "parse.h"
#include "eval.h"
#include "symtab.h"
#include "core.h"
#include "print.h"
#include "test_utils.h"

static void run_test(const char* input, const char* expected) {
    Expr* e = parse_expression(input);
    if (!e) {
        printf("FAIL: failed to parse: %s\n", input);
        ASSERT(0);
        return;
    }
    Expr* res = evaluate(e);
    char* res_str = expr_to_string_fullform(res);
    if (strcmp(res_str, expected) != 0) {
        printf("FAIL: %s\n  expected: %s\n  got:      %s\n",
               input, expected, res_str);
        free(res_str);
        expr_free(res);
        expr_free(e);
        ASSERT(0);
        return;
    }
    printf("PASS: %s -> %s\n", input, res_str);
    free(res_str);
    expr_free(res);
    expr_free(e);
}

/* Linear: a x + b == 0  →  -b/a. */
static void test_linear(void) {
    run_test("Solve[2 x + 3 == 0, x]",
             "List[List[Rule[x, Rational[-3, 2]]]]");
    run_test("Solve[2 x + 3 == 1, x]",
             "List[List[Rule[x, -1]]]");
    run_test("Solve[x == 7, x]",
             "List[List[Rule[x, 7]]]");
}

/* Quadratic with real roots (no Reals constraint needed). */
static void test_quadratic_real(void) {
    run_test("Solve[x^2 - 5 x + 6 == 0, x]",
             "List[List[Rule[x, 2]], List[Rule[x, 3]]]");
}

/* Quadratic with imaginary roots; Reals filter prunes to {}. */
static void test_quadratic_complex_and_reals(void) {
    run_test("Solve[x^2 + 1 == 0, x]",
             "List[List[Rule[x, Complex[0, -1]]], "
                  "List[Rule[x, Complex[0, 1]]]]");
    run_test("Solve[x^2 + 1 == 0, x, Reals]",
             "List[]");
}

/* Exact coefficients: the square factor Sqrt[D] pulls out cancels against
 * -b and 2a (x^2 - 6 x + 7 gave (6 - 2 Sqrt[2])/2); an irreducible
 * numerator keeps its denominator. */
static void test_quadratic_content_cancelled(void) {
    run_test("Solve[x^2 - 6 x + 7 == 0, x]",
             "List[List[Rule[x, Plus[3, Times[-1, Power[2, Rational[1, 2]]]]]], "
                  "List[Rule[x, Plus[3, Power[2, Rational[1, 2]]]]]]");
    run_test("Solve[x^2 + 2 x + 3 == 0, x]",
             "List[List[Rule[x, Plus[-1, Times[Complex[0, -1], Power[2, Rational[1, 2]]]]]], "
                  "List[Rule[x, Plus[-1, Times[Complex[0, 1], Power[2, Rational[1, 2]]]]]]]");
    run_test("Solve[2 x^2 + 2 x - 1 == 0, x]",
             "List[List[Rule[x, Times[Rational[1, 2], Plus[-1, Times[-1, Power[3, Rational[1, 2]]]]]]], "
                  "List[Rule[x, Times[Rational[1, 2], Plus[-1, Power[3, Rational[1, 2]]]]]]]");
    run_test("Solve[x^2 - 5 x - 2 == 0, x]",
             "List[List[Rule[x, Times[Rational[1, 2], Plus[5, Times[-1, Power[33, Rational[1, 2]]]]]]], "
                  "List[Rule[x, Times[Rational[1, 2], Plus[5, Power[33, Rational[1, 2]]]]]]]");
}

/* InverseFunction of a named function is its principal inverse; of a pure
 * function, the pure function Solve inverts it to (one solution, the
 * principal member of a periodic family). */
static void test_inverse_function(void) {
    run_test("InverseFunction[Exp][2]", "Log[2]");
    run_test("{InverseFunction[Sin], InverseFunction[ArcCosh], InverseFunction[Erf], InverseFunction[Log]}",
             "List[ArcSin, Cosh, InverseErf, Exp]");
    run_test("InverseFunction[Sqrt][y]", "Power[y, 2]");
    run_test("InverseFunction[# + 1 &][y]", "Plus[-1, y]");
    run_test("InverseFunction[2 # &][y]", "Times[Rational[1, 2], y]");
    run_test("InverseFunction[Function[x, 3 x - 7]][y]", "Times[Rational[1, 3], Plus[7, y]]");
    run_test("InverseFunction[Exp[#] + 1 &][y]", "Log[Plus[-1, y]]");
    run_test("Composition[InverseFunction[2 # + 1 &], 2 # + 1 &][x]", "x");
    /* no single inverse: stays symbolic */
    run_test("InverseFunction[#^2 &]", "InverseFunction[Function[Power[Slot[1], 2]]]");
    run_test("InverseFunction[f]", "InverseFunction[f]");
    run_test("InverseFunction[g[#] &]", "InverseFunction[Function[g[Slot[1]]]]");
}

/* Issue #346: InverseFunction of a symbol defined by the single rule
 * f[x_] := body inverts body as the pure function Function[x, body]; a
 * user-given inverse keeps winning; several rules, a condition, a restricted
 * or extra argument, or a self-referential body stay symbolic.
 * f[InverseFunction[f][y]] is y for any f; InverseFunction[f][y] for an
 * inexact y is a numeric root of f[x] == y. */
static void test_inverse_function_definition(void) {
    run_test("ifa[x_] := 2 x + 1; InverseFunction[ifa][7]", "3");
    run_test("InverseFunction[ifa]", "Function[Times[Rational[1, 2], Plus[-1, Slot[1]]]]");
    run_test("ifa[InverseFunction[ifa][y]]", "y");
    run_test("ifb[x_] := E^x; InverseFunction[ifb][y]", "Log[y]");
    run_test("ifc[x_] := (x + 1)/(x - 2); InverseFunction[ifc][y]",
             "Times[Power[Plus[-1, y], -1], Plus[1, Times[2, y]]]");
    run_test("ifd[x_] := x + E^x; InverseFunction[ifd][1.]", "0.0");
    run_test("ife[x_] = 3 x - 4; InverseFunction[ife][y]", "Times[Rational[1, 3], Plus[4, y]]");
    run_test("iff[x_] := Module[{t = 2}, t x + 5]; InverseFunction[iff][11]", "3");
    /* a user-given inverse wins */
    run_test("ifg /: InverseFunction[ifg] = ifgInv; ifg[x_] := 3 x; InverseFunction[ifg]", "ifgInv");
    /* not a single unconditional one-argument rule: symbolic */
    run_test("ifh[x_, y_] := x + y; InverseFunction[ifh]", "InverseFunction[ifh]");
    run_test("ifi[x_] := 2 x; ifi[0] = 1; InverseFunction[ifi]", "InverseFunction[ifi]");
    run_test("ifj[x_Real] := 2 x; InverseFunction[ifj]", "InverseFunction[ifj]");
    run_test("ifk[x_] := x^3 /; x > 0; InverseFunction[ifk]", "InverseFunction[ifk]");
    run_test("ifl[x_] := ifl[x - 1] + 1; InverseFunction[ifl]", "InverseFunction[ifl]");
    run_test("ifm[x_] := x^2; InverseFunction[ifm]", "InverseFunction[ifm]");
    /* f[InverseFunction[f][y]] -> y for any f, not the other order */
    run_test("ifu[InverseFunction[ifu][y]]", "y");
    run_test("InverseFunction[ifu][ifu[y]]", "InverseFunction[ifu][ifu[y]]");
    run_test("Hold[InverseFunction[Hold][y]]", "Hold[InverseFunction[Hold][y]]");
    /* numeric inversion where no closed form exists */
    run_test("ifn[x_] := x + Sin[x]; InverseFunction[ifn]", "InverseFunction[ifn]");
    run_test("Abs[InverseFunction[ifn][1.] - 0.5109734293885691] < 10^-12", "True");
    run_test("Abs[InverseFunction[ifn][N[1, 30]] - 0.510973429388569109520013971145`30] < 10^-25", "True");
    run_test("Abs[ifn[InverseFunction[ifn][1.5 + 0.5 I]] - (1.5 + 0.5 I)] < 10^-12", "True");
    run_test("InverseFunction[ifn][1]", "InverseFunction[ifn][1]");
    run_test("ifn[InverseFunction[ifn][y]]", "y");
    run_test("InverseFunction[ifu][1.]", "InverseFunction[ifu][1.0]");
    run_test("Abs[InverseFunction[ArcTan[#] + # &][2.] - 1.146469886105407] < 10^-12", "True");
    run_test("ClearAll[ifa, ifb, ifc, ifd, ife, iff, ifg, ifh, ifi, ifj, ifk, ifl, ifm, ifn]", "Null");
}

/* Multiplicity: (x-1)^2 == 0 emits x -> 1 twice. */
static void test_multiplicity(void) {
    run_test("Solve[(x-1)^2 == 0, x]",
             "List[List[Rule[x, 1]], List[Rule[x, 1]]]");
}

/* Pre-factored cubic.  The canonical post-solve sort orders real roots
 * by numerical value, so the result emerges as 1, 2, 3 regardless of
 * the factor order in the input. */
static void test_pre_factored_cubic(void) {
    run_test("Solve[(x-1)(x-2)(x-3) == 0, x]",
             "List[List[Rule[x, 1]], List[Rule[x, 2]], "
                  "List[Rule[x, 3]]]");
}

/* Binomial x^4 - 1 = 0 over Complexes vs Reals.  Real roots (-1, 1)
 * come first sorted numerically; complex roots follow with
 * Complex[0, -1] (= -I) before Complex[0, 1] (= I) by canonical
 * argument order. */
static void test_binomial(void) {
    run_test("Solve[x^4 - 1 == 0, x]",
             "List[List[Rule[x, -1]], List[Rule[x, 1]], "
                  "List[Rule[x, Complex[0, -1]]], "
                  "List[Rule[x, Complex[0, 1]]]]");
    run_test("Solve[x^4 - 1 == 0, x, Reals]",
             "List[List[Rule[x, -1]], List[Rule[x, 1]]]");
}

/* Root-of-unity binomials x^n + 1 = 0.  The k-th root is (-1)^((2k+1)/n);
 * the polynomial solver constructs each root as the principal n-th root
 * times Power[-1, 2k/n] (rather than Exp[2 k Pi I / n], which would
 * expand via Euler's formula into trigonometric sums for non-special
 * angles).  Power then canonicalises each Power[-1, p/q] to the standard
 * `sign * (-1)^(r/q)` form.  The canonical Solve sort then orders the
 * results by (-1)-exponent mod 1, matching Mathematica's output (the
 * real root -1 first, then the primitive 2n-th roots interleaved by
 * canonical exponent 1/n, 2/n, ..., (n-1)/n). */
static void test_root_of_unity_odd(void) {
    /* x^5 + 1 = 0  ->  {-1, (-1)^(1/5), -(-1)^(2/5),
     *                   (-1)^(3/5), -(-1)^(4/5)}. */
    run_test("Solve[x^5 + 1 == 0, x]",
             "List[List[Rule[x, -1]], "
                  "List[Rule[x, Power[-1, Rational[1, 5]]]], "
                  "List[Rule[x, Times[-1, Power[-1, Rational[2, 5]]]]], "
                  "List[Rule[x, Power[-1, Rational[3, 5]]]], "
                  "List[Rule[x, Times[-1, Power[-1, Rational[4, 5]]]]]]");
    /* x^3 + 1 = 0 -- the simplest odd-degree case. */
    run_test("Solve[x^3 + 1 == 0, x]",
             "List[List[Rule[x, -1]], "
                  "List[Rule[x, Power[-1, Rational[1, 3]]]], "
                  "List[Rule[x, Times[-1, Power[-1, Rational[2, 3]]]]]]");
}

/* x^5 - 2 = 0: positive constant.  Roots share the magnitude 2^(1/5);
 * the canonical Solve sort orders them by (-1)-exponent mod 1, i.e.
 * 0, 1/5, 2/5, 3/5, 4/5.  Each non-principal root is
 * `sign * (-1)^(p/5) * 2^(1/5)`, except that (-1)^(1/5) 2^(1/5) merges to
 * (-2)^(1/5) (the sign joins the radical with its own exponent), giving
 * -(-2)^(1/5) -- exactly the reference's list, order included. */
static void test_binomial_positive_constant(void) {
    run_test("Solve[x^5 - 2 == 0, x]",
             "List[List[Rule[x, Times[-1, Power[-2, Rational[1, 5]]]]], "
                  "List[Rule[x, Power[2, Rational[1, 5]]]], "
                  "List[Rule[x, Times[Power[-1, Rational[2, 5]], "
                                     "Power[2, Rational[1, 5]]]]], "
                  "List[Rule[x, Times[-1, Power[-1, Rational[3, 5]], "
                                     "Power[2, Rational[1, 5]]]]], "
                  "List[Rule[x, Times[Power[-1, Rational[4, 5]], "
                                     "Power[2, Rational[1, 5]]]]]]");
}

/* Biquadratic x^4 - 5 x^2 + 4 = 0  --  four real radical roots, no
 * Quartics option required.  All concrete reals, sorted numerically. */
static void test_biquadratic(void) {
    run_test("Solve[x^4 - 5 x^2 + 4 == 0, x]",
             "List[List[Rule[x, -2]], List[Rule[x, -1]], "
                  "List[Rule[x, 1]], List[Rule[x, 2]]]");
    /* Same result regardless of Quartics -> False. */
    run_test("Solve[x^4 - 5 x^2 + 4 == 0, x, Quartics -> False]",
             "List[List[Rule[x, -2]], List[Rule[x, -1]], "
                  "List[Rule[x, 1]], List[Rule[x, 2]]]");
}

/* Cubic default: held Root[] objects.  Cardano kicks in only when
 * Cubics -> True (covered separately). */
static void test_cubic_root_default(void) {
    run_test("Solve[x^3 + x + 1 == 0, x]",
             "List[List[Rule[x, "
               "Root[Function[Plus[1, Slot[1], Power[Slot[1], 3]]], 1]]], "
                  "List[Rule[x, "
               "Root[Function[Plus[1, Slot[1], Power[Slot[1], 3]]], 2]]], "
                  "List[Rule[x, "
               "Root[Function[Plus[1, Slot[1], Power[Slot[1], 3]]], 3]]]]");
}

/* Quintic: 5 held Root[] objects. */
static void test_quintic(void) {
    run_test("Solve[x^5 - x - 1 == 0, x]",
             "List[List[Rule[x, Root[Function[Plus[-1, Times[-1, Slot[1]], "
               "Power[Slot[1], 5]]], 1]]], "
                  "List[Rule[x, Root[Function[Plus[-1, Times[-1, Slot[1]], "
               "Power[Slot[1], 5]]], 2]]], "
                  "List[Rule[x, Root[Function[Plus[-1, Times[-1, Slot[1]], "
               "Power[Slot[1], 5]]], 3]]], "
                  "List[Rule[x, Root[Function[Plus[-1, Times[-1, Slot[1]], "
               "Power[Slot[1], 5]]], 4]]], "
                  "List[Rule[x, Root[Function[Plus[-1, Times[-1, Slot[1]], "
               "Power[Slot[1], 5]]], 5]]]]");
}

/* Mixed factor list: one linear factor (root x=1) plus an
 * irreducible quintic (5 Root[] objects). */
static void test_mixed(void) {
    run_test("Solve[(x-1)(x^5 - x - 1) == 0, x]",
             "List[List[Rule[x, 1]], "
                  "List[Rule[x, Root[Function[Plus[-1, Times[-1, Slot[1]], "
               "Power[Slot[1], 5]]], 1]]], "
                  "List[Rule[x, Root[Function[Plus[-1, Times[-1, Slot[1]], "
               "Power[Slot[1], 5]]], 2]]], "
                  "List[Rule[x, Root[Function[Plus[-1, Times[-1, Slot[1]], "
               "Power[Slot[1], 5]]], 3]]], "
                  "List[Rule[x, Root[Function[Plus[-1, Times[-1, Slot[1]], "
               "Power[Slot[1], 5]]], 4]]], "
                  "List[Rule[x, Root[Function[Plus[-1, Times[-1, Slot[1]], "
               "Power[Slot[1], 5]]], 5]]]]");
}

/* Trivial / tautology / free-of-var cases that simplify before
 * reaching the polynomial dispatcher. */
static void test_trivial(void) {
    run_test("Solve[1 == 0, x]",  "List[]");
    run_test("Solve[0 == 0, x]",  "List[List[]]");
    /* Treat unknown constant y as a parameter (constant in x);
     * y is not provably zero, so no solutions in x. */
    run_test("Solve[y == 0, x]",  "List[]");
}

/* Hidden-zero leading coefficient.  The collected x^2 coefficient
 * Sqrt[5 + 2 Sqrt[6]] - Sqrt[3] - Sqrt[2] does not collapse under
 * rational normalisation, but PossibleZeroQ recognises it as zero via
 * the Stage-2 numeric ladder.  The solvepoly pre-pass strips it and the
 * equation reduces to the linear -x - 1 == 0  ->  x = -1.  Without the
 * pre-pass the quadratic formula divides by the hidden-zero `a` and
 * yields ComplexInfinity / Indeterminate after numericalisation. */
static void test_hidden_zero_leading_coeff(void) {
    run_test(
        "Solve[Sqrt[5 + 2 Sqrt[6]] x^2 - Sqrt[3] x^2 - Sqrt[2] x^2 - x "
        "- 1 == 0, x]",
        "List[List[Rule[x, -1]]]");
}

/* Hidden-zero constant.  The equation Sqrt[5 + 2 Sqrt[6]] - Sqrt[3]
 * - Sqrt[2] == 0 is a tautology (LHS is provably zero); the
 * coefficient-zero pre-pass collapses it to { {} }. */
static void test_hidden_zero_constant(void) {
    run_test(
        "Solve[Sqrt[5 + 2 Sqrt[6]] - Sqrt[3] - Sqrt[2] == 0, x]",
        "List[List[]]");
}

/* Polynomial decomposition (Maxima `polydecomp`), m=2 inner case.
 * The input polynomial is irreducible over Q, so Factor leaves it as
 * one piece and the slow path would emit six monolithic Root[f, k]
 * rules.  The polydecomp pass recognises that
 *   x^6 + 3x^5 + 3x^4 + x^3 + 2x^2 + 2x - 5
 *     = (x^2 + x)^3 + 2 (x^2 + x) - 5
 * with h(x) = x^2 + x and g(y) = y^3 + 2 y - 5, then solves each
 * piece -- giving 6 explicit solutions of the form
 *   (-1 +- Sqrt[1 + 4 Root[y^3 + 2 y - 5, k]]) / 2. */
static void test_polydecomp_canonical(void) {
    /* The full expansion is unwieldy; verify the structural
     * invariants instead: the result has 6 entries and the first
     * value is no longer a bare Root[f, 1] but a Times/Plus
     * expression carrying the inner cubic's Root[g, k] object. */
    run_test(
        "Length[Solve[x^6 + 3 x^5 + 3 x^4 + x^3 + 2 x^2 + 2 x - 5 == 0, x]]",
        "6");
    run_test(
        "Head[Solve[x^6 + 3 x^5 + 3 x^4 + x^3 + 2 x^2 + 2 x - 5 == 0, x]"
        "[[1, 1, 2]]]",
        "Times");
    /* And the inner Root holds the decomposed cubic g(y) = y^3+2y-5. */
    run_test(
        "MemberQ["
        "Solve[x^6 + 3 x^5 + 3 x^4 + x^3 + 2 x^2 + 2 x - 5 == 0, x],"
        "Root[Function[Plus[-5, Power[Slot[1], 3], Times[2, Slot[1]]]], 1],"
        "Infinity]",
        "True");
}

/* Trig canonicalisation pre-pass (Maxima trig-cannon / trig-subst-p).
 * The inverse-function isolator cannot peel `Sin[x] + Cos[x] == 1`
 * because two trig heads over var appear; TrigToExp + the
 * `u = Exp[I var]` substitution turns it into a polynomial in u,
 * which the polynomial specialist solves, and each u-root is then
 * unwound through peel_exp into the periodic var-family.  The two
 * resulting branches are x = 2 k Pi (textbook root from Sin = 0,
 * Cos = 1) and x = Pi/2 + 2 k Pi (the -I Log[I] constant now collapses
 * to Pi/2 under the consistent complex canonical ordering). */
static void test_trig_pre_pass_sin_plus_cos(void) {
    run_test("Solve[Sin[x] + Cos[x] == 1, x]",
             "List[List[Rule[x, ConditionalExpression[Times[2, "
                 "Pi, C[1]], "
                 "Element[C[1], Integers]]]], "
                  "List[Rule[x, "
                 "ConditionalExpression[Plus[Times[Rational[1, "
                       "2], Pi], Times[2, Pi, C[1]]], "
                 "Element[C[1], Integers]]]]]");
}

/* Single-head Tan also routes through the pre-pass (the inverse-
 * function isolator does peel bare Tan == c, but Tan - 1/2 == 0 with
 * the additive shift goes through the polynomial-then-trig fallback);
 * TrigToExp reduces Tan to E^(I var), giving a Laurent polynomial in
 * u with a single root unwinding to `C[1] Pi + ArcTan[1/2]`. */
static void test_trig_pre_pass_tan(void) {
    run_test("Solve[Tan[x] - 1/2 == 0, x]",
             "List[List[Rule[x, "
                 "ConditionalExpression[Plus[ArcTan[Rational[1, 2]], Times[Pi, C[1]]], "
                 "Element[C[1], Integers]]]]]");
}

/* Mixed polynomial / trig terms abort the pre-pass: the bare `x`
 * outside any Power[E, m I x] makes the substitution invalid, so
 * solvetrig declines and the call returns unevaluated. */
static void test_trig_pre_pass_aborts_on_mixed(void) {
    run_test("Solve[Sin[x] + x == 0, x]",
             "Solve[Equal[Plus[x, Sin[x]], 0], x]");
}

/* Exponent-GCD substitution (Maxima solventh): polynomials whose
 * nonzero coefficients all sit at exponents that share a common
 * factor g >= 2 are solved by substituting u = x^g, recursing on the
 * smaller u-polynomial, then expanding x^g - u_i = 0 for each
 * u-root.  Subsumes the existing two-term biquadratic fast path. */
static void test_gcd_exponents_three_term(void) {
    /* x^6 - 5 x^3 + 6 == 0 -- u^2 - 5 u + 6 = (u-2)(u-3); each u-root
     * spawns three cube roots, six in total. */
    run_test("Solve[x^6 - 5 x^3 + 6 == 0, x]",
             "List[List[Rule[x, Times[-1, Power[-3, Rational[1, 3]]]]], "
                  "List[Rule[x, Times[-1, Power[-2, Rational[1, 3]]]]], "
                  "List[Rule[x, Power[2, Rational[1, 3]]]], "
                  "List[Rule[x, Times[Power[-1, Rational[2, 3]], "
                                       "Power[2, Rational[1, 3]]]]], "
                  "List[Rule[x, Power[3, Rational[1, 3]]]], "
                  "List[Rule[x, Times[Power[-1, Rational[2, 3]], "
                                       "Power[3, Rational[1, 3]]]]]]");
    /* (-(-1)^(1/3) b^(1/3) is -(-b)^(1/3) in the canonical radical form; the
     * list, order included, is the reference's) */
}

static void test_gcd_exponents_zero_term(void) {
    /* x^6 + x^3 == 0 -- u^2 + u = u(u+1).  u = 0 contributes a triple
     * root at x = 0; u = -1 contributes the three cube roots of -1. */
    run_test("Solve[x^6 + x^3 == 0, x]",
             "List[List[Rule[x, -1]], "
                  "List[Rule[x, 0]], "
                  "List[Rule[x, 0]], "
                  "List[Rule[x, 0]], "
                  "List[Rule[x, Power[-1, Rational[1, 3]]]], "
                  "List[Rule[x, Times[-1, Power[-1, Rational[2, 3]]]]]]");
}

static void test_gcd_exponents_reals(void) {
    /* Reals domain: only the two real cube roots survive. */
    run_test("Solve[x^6 - 5 x^3 + 6 == 0, x, Reals]",
             "List[List[Rule[x, Power[2, Rational[1, 3]]]], "
                  "List[Rule[x, Power[3, Rational[1, 3]]]]]");
}

static void test_gcd_exponents_integers_empty(void) {
    /* Integers domain: u-roots 2 and 3 are integers but their cube
     * roots are irrational, so the integer filter empties the list. */
    run_test("Solve[x^6 - 5 x^3 + 6 == 0, x, Integers]",
             "List[]");
}

/* Abs[u] == 0 reduces to u == 0 before dispatch (Maxima `easy-cases`
 * mabs).  The polynomial path then solves u directly. */
static void test_abs_zero_shortcut(void) {
    run_test("Solve[Abs[x] == 0, x]",
             "List[List[Rule[x, 0]]]");
    run_test("Solve[Abs[x - 1] == 0, x]",
             "List[List[Rule[x, 1]]]");
    /* Reversed orientation: 0 == Abs[u] is the same shortcut. */
    run_test("Solve[0 == Abs[x^2 - 3 x + 2], x]",
             "List[List[Rule[x, 1]], List[Rule[x, 2]]]");
    /* Abs[u] == c for c > 0 is inverted to u == +-c (the reference's
     * answer, with Solve::ifun). */
    run_test("Solve[Abs[x] == 1, x]",
             "List[List[Rule[x, -1]], List[Rule[x, 1]]]");
}

/* Piecewise heads split on their cases through Reduce (expected values are the
 * reference's): Solve agrees with Reduce over Integers / Reals, and over the
 * Complexes a single Abs[u] == c is inverted to u == +-c. */
static void test_piecewise_heads(void) {
    run_test("Solve[Abs[x - 3] + Abs[x + 1] == 10, x, Integers]",
             "List[List[Rule[x, -4]], List[Rule[x, 6]]]");
    run_test("Solve[Abs[x - 3] + Abs[x + 1] == 10, x, Reals]",
             "List[List[Rule[x, -4]], List[Rule[x, 6]]]");
    run_test("Solve[Abs[x - 3] + Abs[x + 1] == 10, x]",
             "List[List[Rule[x, -4]], List[Rule[x, 6]]]");
    run_test("Solve[Abs[2 x - 1] == 5, x, Integers]",
             "List[List[Rule[x, -2]], List[Rule[x, 3]]]");
    run_test("Solve[Abs[2 x - 1] == 5, x]", "List[List[Rule[x, -2]], List[Rule[x, 3]]]");
    run_test("Solve[Abs[x^2 - 4] == 5, x, Reals]", "List[List[Rule[x, -3]], List[Rule[x, 3]]]");
    run_test("Solve[Abs[x^2 - 4] == 5, x]",
             "List[List[Rule[x, -3]], List[Rule[x, Complex[0, -1]]], "
             "List[Rule[x, Complex[0, 1]]], List[Rule[x, 3]]]");
    run_test("Solve[Abs[x] + Abs[y] == 2, {x, y}, Integers]",
             "List[List[Rule[x, -2], Rule[y, 0]], List[Rule[x, -1], Rule[y, -1]], "
             "List[Rule[x, -1], Rule[y, 1]], List[Rule[x, 0], Rule[y, -2]], "
             "List[Rule[x, 0], Rule[y, 2]], List[Rule[x, 1], Rule[y, -1]], "
             "List[Rule[x, 1], Rule[y, 1]], List[Rule[x, 2], Rule[y, 0]]]");
    run_test("Solve[Max[x, 3] == 5, x, Integers]", "List[List[Rule[x, 5]]]");
    run_test("Solve[Max[x, 3] == 5, x]", "List[List[Rule[x, 5]]]");
    run_test("Solve[Min[x, 2] == 1, x, Reals]", "List[List[Rule[x, 1]]]");
    run_test("Solve[x > 0 && x < 5 && Abs[x - 2] == 1, x, Integers]",
             "List[List[Rule[x, 1]], List[Rule[x, 3]]]");
    run_test("Solve[Abs[x] == -1, x]", "List[]");
    run_test("Solve[Piecewise[{{x, x < 0}}, x^2] == 4, x, Integers]",
             "List[List[Rule[x, 2]]]");
    /* Systems: the points in canonical order, as the reference lists them. */
    run_test("Solve[Abs[x] + Abs[y] == 2 && x == y, {x, y}, Reals]",
             "List[List[Rule[x, -1], Rule[y, -1]], List[Rule[x, 1], Rule[y, 1]]]");
    run_test("Solve[{Abs[x] == 2, x + y == 1}, {x, y}, Reals]",
             "List[List[Rule[x, -2], Rule[y, 3]], List[Rule[x, 2], Rule[y, -1]]]");
}

/* Non-polynomial input with no peelable head over var: Solve leaves
 * the call unevaluated.  (Sin[x] == 0 used to land here; it is now
 * handled by the inverse-function specialist -- see test_inverse_*.) */
static void test_non_polynomial(void) {
    /* Sum of two var-carrying terms with no shared peelable head -- the
     * isolation pre-pass declines and we fall through unevaluated. */
    run_test("Solve[Sin[x] + x == 0, x]",
             "Solve[Equal[Plus[x, Sin[x]], 0], x]");
}

/* ------------------------------------------------------------------ *
 *  Inverse-function specialist (src/solveinv.c) tests.                *
 * ------------------------------------------------------------------ */

/* Log[x] == a -- single-branch peel with strip predicate.  When a is
 * symbolic, ConditionalExpression stays wrapped; when a is concrete
 * (Im[1] = 0) the predicate evaluates to True and the wrapper
 * collapses to the bare value. */
static void test_inverse_log(void) {
    run_test("Solve[Log[x] == a, x]",
             "List[List[Rule[x, "
               "ConditionalExpression[Power[E, a], "
                 "Inequality[Times[-1, Pi], Less, Im[a], LessEqual, Pi]]]]]");
    run_test("Solve[Log[x] == 1, x]",
             "List[List[Rule[x, E]]]");
}

/* Exp[x] == a -- single branch with C[1] integer-parameter family.
 * Exp[x] canonicalises to Power[E, x], so this also exercises the
 * Power[E, g(x)] branch in the isolation pass. */
static void test_inverse_exp(void) {
    run_test("Solve[Exp[x] == a, x]",
             "List[List[Rule[x, "
               "ConditionalExpression[Plus[Times[Complex[0, "
                 "2], Pi, C[1]], Log[a]], "
                 "Element[C[1], Integers]]]]]");
}

/* General log/exp transcendental solving.  Logarithmic equations combine
 * Sum c_i Log[u_i(t)] -> single Log[Prod u_i^c_i] (simp_log_fuse_all, wired
 * into solveinv_drive) then peel + solve the rational/algebraic core;
 * exponential equations gather E^a E^b/E^c -> E^(a+b-c) (free in the
 * evaluator) and substitute u = Exp[t] (try_exp_kernel).  The full residual
 * back-substitution of 31 equations lives in tests/solve_corpus.m; here we
 * pin one exact form and check solution counts (plus a lenient residual test
 * for the Root/branch-heavy cases the corpus ladder cannot certify). */
static void test_transcendental_log_exp(void) {
    /* Linear log: Log[2t] - Log[t+x] fuses to Log[2t/(t+x)], peels, solves
     * linear -> t = -E^C1 x / (-2 + E^C1) (the reference's form of the root).
     * Generic, with no strip: the principal strip of the fused Log is not the
     * branch condition of Log[2t] - Log[x+t], which is a winding of the two
     * separate logs (issue #311). */
    run_test("Solve[Log[2 t] - Log[x + t] == C[1], t]",
             "List[List[Rule[t, "
               "Times[-1, Power[E, C[1]], "
                     "Power[Plus[-2, Power[E, C[1]]], -1], x]]]]");

    /* Counts across the technique groups (deterministic). */
    run_test("Length[Solve[Log[t] + Log[x - t] == C[1], t]]", "2");         /* quadratic */
    run_test("Length[Solve[3 Log[t] - Log[t^3 - x] == C[1], t]]", "3");     /* cubic */
    run_test("Length[Solve[Log[t^2 - x^2] - Log[t - x] == C[1], t]]", "1"); /* Cancel->linear */
    run_test("Length[Solve[Exp[2 t] - x Exp[t] + C[1] == 0, t]]", "2");     /* u=Exp[t] quad */
    run_test("Length[Solve[Exp[t]/(x - Exp[t]) == C[1], t]]", "1");         /* rational in u */

    /* Root[]- / branch-heavy closed forms: count + lenient residual test. */
    run_test("Length[Solve[Exp[3 t] - x Exp[t] == C[1], t]]", "3");
    run_test("AllTrue[Solve[Exp[3 t] - x Exp[t] == C[1], t] /. "
             "ConditionalExpression[a_, b_] :> a, "
             "PossibleZeroQ[(Exp[3 t] - x Exp[t] - C[1]) /. #] &]", "True");
    run_test("Length[Solve[Exp[t] + C[1] Exp[-t] == x, t]]", "2");
    /* The answer holds for integer C[2] only (its condition): check it at
     * C[2] = 0.  PossibleZeroQ samples C[2] as a generic number. */
    run_test("AllTrue[Solve[Exp[t] + C[1] Exp[-t] == x, t] /. "
             "ConditionalExpression[a_, b_] :> (a /. C[2] -> 0), "
             "PossibleZeroQ[(Exp[t] + C[1] Exp[-t] - x) /. #] &]", "True");
    run_test("Length[Solve[Exp[Sqrt[t]] Exp[x] == C[1], t]]", "1");
    run_test("Length[Solve[Exp[a t] Exp[b t]/Exp[c t + d] == C[1], t]]", "1");
}

/* Generalized two-argument trig/hyperbolic equations (solvetrigpair.c).
 * Structural / count / residual assertions -- the ConditionalExpression
 * families with symbolic parameters are not string-stable. */
static void test_trig_pair(void) {
    /* Spurious-pole traps -> no solution (pole gate). */
    run_test("Solve[Sec[x + y] - Tan[x + y] == 0, y]", "List[]");
    run_test("Solve[Csc[x + y] - Cot[x + y] == 0, y]", "List[]");
    run_test("Solve[Csch[x + y] - Coth[x + y] == 0, y]", "List[]");
    /* Contradiction -> no solution. */
    run_test("Solve[Coth[x + y] - Tanh[x + y] == 0, y]", "List[]");
    /* Parity identities -> all y ({{}}). */
    run_test("Solve[Tan[x + y] + Tan[-x - y] == 0, y]", "List[List[]]");
    run_test("Solve[Sinh[x + y] + Sinh[-x - y] == 0, y]", "List[List[]]");
    run_test("Solve[Cosh[x + y] - Cosh[-x - y] == 0, y]", "List[List[]]");

    /* Solved families: deterministic counts. */
    run_test("Length[Solve[Tan[x + y] - Tan[x - 2 y] == 0, y]]", "2");
    run_test("Length[Solve[Sin[x + y] - Sin[x - 2 y] == 0, y]]", "4");
    run_test("Length[Solve[Sec[x + y] - Sec[x - 2 y] == 0, y]]", "4");
    run_test("Length[Solve[Sinh[a x + b y] - Sinh[c x + d y] == 0, y]]", "4"); /* symbolic */
    run_test("Length[Solve[Tanh[x + y] - Tanh[x - 2 y] == 0, y]]", "2");
    run_test("Length[Solve[Tan[x^2 + y] - Tan[x^2 - 2 y] == 0, y]]", "2");     /* higher mult */
    run_test("Length[Solve[Cosh[x + y] + Cosh[x - y] == 2, y]]", "2");         /* collapse */
    /* Engine 2.  The quartic in the root variable has no constant term; its
     * root 0 gave two bogus families y = -I Log[+-Sqrt[0]].  Factor now treats
     * E^(-2 I x) as a generator and splits that root off: 3 roots x 2 signs. */
    run_test("Length[Solve[Tan[x + y] - Tan[x - 2 y] == 1, y]]", "6");

    /* Residuals verify (lenient, back-substitute one family at C[1]->1). */
    run_test("PossibleZeroQ[(Sin[x + y] - Sin[x - 2 y]) /. "
             "(Solve[Sin[x + y] - Sin[x - 2 y] == 0, y][[1]] /. C[1] -> 1)]", "True");
    run_test("PossibleZeroQ[(Tan[x + y] - Cot[x - 2 y]) /. "
             "(Solve[Tan[x + y] - Cot[x - 2 y] == 0, y][[1]] /. C[1] -> 1)]", "True");

    /* Symbolic-coefficient mixed Sinh/Cosh has no generator -> declines. */
    run_test("Head[Solve[Sinh[a x + b y] + Cosh[c x + d y] == 0, y]]", "Solve");
}

/* b^x == a for a var-free constant base b != E -- reduced through
 * Power[b, g] -> Exp[g * Log[b]] inside try_isolate_payload so we
 * reuse peel_exp's principal + 2 Pi I C[k] family.  Mirrors
 * Maxima's usolve `mexpt` constant-base branch but with the full
 * multi-branch complex log. */
static void test_inverse_power_const_base(void) {
    run_test("Solve[2^x == 5, x]",
             "List[List[Rule[x, ConditionalExpression[Plus[Times[Complex[0, 2], Pi, C[1], Power[Log[2], -1]], Times[Power[Log[2], -1], Log[5]]], Element[C[1], Integers]]]]]");
    /* b^x == 1 -> x == 2 Pi I C[k] / Log[b] (constant Log[1] drops). */
    run_test("Solve[3^x == 1, x]",
             "List[List[Rule[x, ConditionalExpression[Times[Complex[0, "
                 "2], Pi, C[1], Power[Log[3], -1]], "
                 "Element[C[1], Integers]]]]]");
    /* Quadratic exponent: 2^(x^2) == 16 -- linear in u = x^2 via
     * peel_exp, then solvepoly's binomial root yields x = +-Sqrt[..].
     * Verified on the principal branch (C[1] -> 0): both roots
     * simplify back to the expected real pair {-2, 2}. */
    run_test("Simplify[Solve[2^(x^2) == 16, x] /. C[1] -> 0]",
             "List[List[Rule[x, -2]], List[Rule[x, 2]]]");
}

/* Sin[x] == a -- two-branch fan-out with shared C[1]. */
static void test_inverse_sin(void) {
    run_test("Solve[Sin[x] == a, x]",
             "List[List[Rule[x, "
               "ConditionalExpression[Plus[Pi, "
                 "Times[-1, ArcSin[a]], Times[2, Pi, C[1]]], "
                 "Element[C[1], Integers]]]], "
                  "List[Rule[x, "
               "ConditionalExpression[Plus[ArcSin[a], "
                 "Times[2, Pi, C[1]]], "
                 "Element[C[1], Integers]]]]]");
}

/* Sin[x] == 1/2 -- concrete a: ArcSin[1/2] = Pi/6 substitutes in. */
static void test_inverse_sin_concrete(void) {
    run_test("Solve[Sin[x] == 1/2, x]",
             "List[List[Rule[x, "
               "ConditionalExpression[Plus[Times[Rational[5, "
                 "6], Pi], Times[2, Pi, C[1]]], "
                 "Element[C[1], Integers]]]], "
                  "List[Rule[x, "
               "ConditionalExpression[Plus[Times[Rational[1, "
                 "6], Pi], Times[2, Pi, C[1]]], "
                 "Element[C[1], Integers]]]]]");
}

/* review_2 W18: the two branches coincide (offsets a whole period apart):
 * one family, not the same family twice. */
static void test_inverse_trig_coincident_branches(void) {
    run_test("Length[Solve[Cos[x] == 1, x]]", "1");
    run_test("Solve[Cos[x] == 1, x]",
             "List[List[Rule[x, ConditionalExpression[Times[2, Pi, C[1]], "
               "Element[C[1], Integers]]]]]");
    run_test("Solve[Cos[x] == -1, x]",
             "List[List[Rule[x, ConditionalExpression[Plus[Pi, Times[2, Pi, C[1]]], "
               "Element[C[1], Integers]]]]]");
    run_test("Solve[Sin[x] == -1, x]",
             "List[List[Rule[x, ConditionalExpression[Plus[Times[Rational[-1, 2], Pi], "
               "Times[2, Pi, C[1]]], Element[C[1], Integers]]]]]");
    run_test("Length[Solve[Sin[x] == 1, x]]", "1");
    run_test("Length[Solve[Cosh[x] == 1, x]]", "1");
    /* distinct branches stay two */
    run_test("Length[Solve[Sin[x] == 0, x]]", "2");
    run_test("Length[Solve[Cos[x] == 1/2, x]]", "2");
}

/* Tan[x] == a -- single-branch family with Pi-period. */
static void test_inverse_tan(void) {
    run_test("Solve[Tan[x] == a, x]",
             "List[List[Rule[x, "
               "ConditionalExpression[Plus[ArcTan[a], "
                 "Times[Pi, C[1]]], "
                 "Element[C[1], Integers]]]]]");
}

/* Over Reals a periodic family reduces to its real members: an imaginary
 * period (Sinh/Cosh/Tanh/Coth/Sech/Csch, Exp: 2 I Pi C[k] or I Pi C[k]) leaves
 * at most one, at C[k] = -Im[offset]/Im[period]; a real period keeps the whole
 * family when its offset is real and drops it otherwise.  Expected values are
 * the reference's (wolframscript, 2026-12-14), up to the spelling of
 * ArcSech[1/2] (= ArcCosh[2]) and ArcCsch[2] (= ArcSinh[1/2]). */
static void test_reals_family_collapse(void) {
    run_test("Solve[Sinh[x - 1] == 0, x, Reals] === {{x -> 1}}", "True");
    run_test("Solve[Sinh[x] == 2, x, Reals] === {{x -> ArcSinh[2]}}", "True");
    run_test("Solve[Cosh[x] == 2, x, Reals] === {{x -> -ArcCosh[2]}, {x -> ArcCosh[2]}}", "True");
    run_test("Solve[Cosh[x] == 1/2, x, Reals]", "List[]");
    run_test("Solve[Cosh[x] == -2, x, Reals]", "List[]");
    run_test("Solve[Cosh[x] == 1, x, Reals] === {{x -> 0}}", "True");
    run_test("Solve[Tanh[x] == 1/2, x, Reals] === {{x -> ArcTanh[1/2]}}", "True");
    run_test("Solve[Tanh[x] == 2, x, Reals]", "List[]");
    run_test("Solve[Coth[x] == 2, x, Reals] === {{x -> ArcCoth[2]}}", "True");
    run_test("Solve[Coth[x] == 1/2, x, Reals]", "List[]");
    run_test("Solve[Coth[x] == -3, x, Reals] === {{x -> -ArcCoth[3]}}", "True");
    run_test("Solve[Sech[x] == 1/2, x, Reals] === {{x -> -ArcSech[1/2]}, {x -> ArcSech[1/2]}}", "True");
    run_test("Solve[Sech[x] == 2, x, Reals]", "List[]");
    run_test("Solve[Csch[x] == 2, x, Reals] === {{x -> ArcCsch[2]}}", "True");
    run_test("Solve[Csch[x] == -1, x, Reals] === {{x -> -ArcCsch[1]}}", "True");
    run_test("Solve[Sin[I x] == 0, x, Reals] === {{x -> 0}}", "True");
    run_test("Solve[Cos[I x] == 2, x, Reals] === {{x -> -ArcCosh[2]}, {x -> ArcCosh[2]}}", "True");
    run_test("Solve[Sinh[x]^2 == 1, x, Reals] === {{x -> -ArcSinh[1]}, {x -> ArcSinh[1]}}", "True");
    run_test("Solve[Sinh[x]^2 == -1, x, Reals]", "List[]");
    run_test("Solve[Cosh[x]^2 == 4, x, Reals] === {{x -> -ArcCosh[2]}, {x -> ArcCosh[2]}}", "True");
    run_test("Solve[Sinh[2 x] == 0, x, Reals] === {{x -> 0}}", "True");
    run_test("Solve[Sinh[x] + 1 == 0, x, Reals] === {{x -> -ArcSinh[1]}}", "True");
    run_test("Solve[Cosh[x - 2] == 1, x, Reals] === {{x -> 2}}", "True");
    run_test("Solve[Cosh[x] == 2 && x > 0, x, Reals] === {{x -> ArcCosh[2]}}", "True");
    run_test("Solve[Sinh[x - 1] == 0 && x > 0, x] === {{x -> 1}}", "True");
    run_test("Solve[{Sinh[x] == y, y == 1}, {x, y}, Reals] === {{x -> ArcSinh[1], y -> 1}}", "True");
    /* Parametric offsets carry their reality condition. */
    run_test("Solve[Sinh[x] == a, x, Reals] === {{x -> ArcSinh[a]}}", "True");
    run_test("Solve[Cosh[x] == a, x, Reals] === "
             "{{x -> ConditionalExpression[-ArcCosh[a], a >= 1]}, "
             "{x -> ConditionalExpression[ArcCosh[a], a >= 1]}}", "True");
    run_test("Solve[Tanh[x] == a, x, Reals] === "
             "{{x -> ConditionalExpression[ArcTanh[a], Inequality[-1, Less, a, Less, 1]]}}", "True");
    run_test("Solve[Sin[x] == a, x, Reals] === "
             "{{x -> ConditionalExpression[Pi - ArcSin[a] + 2 Pi C[1], Inequality[-1, LessEqual, a, LessEqual, 1] && Element[C[1], Integers]]}, "
             "{x -> ConditionalExpression[ArcSin[a] + 2 Pi C[1], Inequality[-1, LessEqual, a, LessEqual, 1] && Element[C[1], Integers]]}}", "True");
    /* Real period, non-real offset: no real member. */
    run_test("Solve[Sin[x] == 2, x, Reals]", "List[]");
    /* Real families are kept whole; the default domain is unchanged. */
    run_test("Length[Solve[Sin[x] == 1/2, x, Reals]]", "2");
    run_test("Solve[Sinh[x - 1] == 0, x] === "
             "{{x -> ConditionalExpression[1 + I Pi + 2 I Pi C[1], Element[C[1], Integers]]}, "
             "{x -> ConditionalExpression[1 + 2 I Pi C[1], Element[C[1], Integers]]}}", "True");
    /* Reduce re-collapses Solve's collapsed rows: conditions appear once. */
    run_test("Reduce[Sin[x] == a, x, Reals] === "
             "(Inequality[-1, LessEqual, a, LessEqual, 1] && Element[C[1], Integers] && x == Pi - ArcSin[a] + 2 Pi C[1] || "
             "Inequality[-1, LessEqual, a, LessEqual, 1] && Element[C[1], Integers] && x == ArcSin[a] + 2 Pi C[1])", "True");
    run_test("Reduce[Sinh[x - 1] == 0, x, Reals]", "Equal[x, 1]");
}

/* Additive isolation: 2 Sin[x] - 1 == 0  ->  Sin[x] == 1/2.
 * Both factors of the Times and the additive shift are stripped
 * cleanly before the head dispatch. */
static void test_inverse_isolation(void) {
    run_test("Solve[2 Sin[x] - 1 == 0, x]",
             "List[List[Rule[x, "
               "ConditionalExpression[Plus[Times[Rational[5, "
                 "6], Pi], Times[2, Pi, C[1]]], "
                 "Element[C[1], Integers]]]], "
                  "List[Rule[x, "
               "ConditionalExpression[Plus[Times[Rational[1, "
                 "6], Pi], Times[2, Pi, C[1]]], "
                 "Element[C[1], Integers]]]]]");
}

/* The headline composite case from the user's prompt:
 *   Solve[Log[x^2 + 1] + 1 == 0, x]
 * Peel Log -> 1 + x^2 == E^-1, the inner is a binomial that
 * solvepoly handles.  Expected ±I Sqrt[1 - 1/E]; Mathilda's
 * canonical form is ±Sqrt[-E (-1 + E)]/E (mathematically equivalent). */
static void test_inverse_log_composite(void) {
    run_test("Solve[Log[x^2 + 1] + 1 == 0, x]",
             "List[List[Rule[x, "
               "Times[-1, Power[E, -1], "
                     "Power[Times[-1, Plus[-1, E], E], Rational[1, 2]]]]], "
                  "List[Rule[x, "
               "Times[Power[E, -1], "
                     "Power[Times[-1, Plus[-1, E], E], Rational[1, 2]]]]]]");
}

/* ArcSin[x] == a -- inverse-of-inverse with the principal-strip
 * vertical-strip predicate on Re[a], Im[a]. */
static void test_inverse_arcsin(void) {
    run_test("Solve[ArcSin[x] == a, x]",
             "List[List[Rule[x, "
               "ConditionalExpression[Sin[a], "
                 "Or["
                   "And[Equal[Re[a], Times[Rational[-1, 2], Pi]], "
                       "GreaterEqual[Im[a], 0]], "
                   "Inequality[Times[Rational[-1, 2], Pi], Less, Re[a], "
                              "Less, Times[Rational[1, 2], Pi]], "
                   "And[Equal[Re[a], Times[Rational[1, 2], Pi]], "
                       "LessEqual[Im[a], 0]]]]]]]");
}

/* Sin[x] == 0 -- old test_non_polynomial case, now handled. */
static void test_inverse_sin_zero(void) {
    run_test("Solve[Sin[x] == 0, x]",
             "List[List[Rule[x, "
               "ConditionalExpression[Plus[Pi, "
                 "Times[2, Pi, C[1]]], "
                 "Element[C[1], Integers]]]], "
                  "List[Rule[x, "
               "ConditionalExpression[Times[2, "
                 "Pi, C[1]], "
                 "Element[C[1], Integers]]]]]");
}

/* InverseFunctions -> False disables the specialist entirely; Solve
 * falls through to solverad which also declines, returning
 * unevaluated. */
static void test_inverse_disabled(void) {
    run_test("Solve[Sin[x] == a, x, InverseFunctions -> False]",
             "Solve[Equal[Sin[x], a], x, Rule[InverseFunctions, False]]");
}

/* Single equation with multi-variable list -- the linear-system
 * specialist solves for the rightmost variable (here `y` is absent
 * from the equation, so `x` becomes the pivot and `y` stays free).
 * Emits Solve::svars; only the pivot variable's rule appears. */
static void test_multivariate_one_eq_one_pivot(void) {
    run_test("Solve[x + 1 == 0, {x, y}]",
             "List[List[Rule[x, -1]]]");
}

/* Cardano via Cubics -> True for the binomial x^3 - 1 = 0 (the
 * binomial fast-path actually handles this without invoking Cardano,
 * so we test x^3 + x + 1 == 0 with Cubics -> True to exercise the
 * full general-cubic branch). */
static void test_cubic_radical(void) {
    /* Just count solutions for the Cardano output: pre-computing the
     * exact FullForm is brittle (algebraic simplification rounds it
     * out across versions).  We check that the result is a length-3
     * outer List of length-1 inner Lists of Rules. */
    Expr* e = parse_expression("Solve[x^3 + x + 1 == 0, x, Cubics -> True]");
    ASSERT(e);
    Expr* res = evaluate(e);
    ASSERT(res);
    ASSERT(res->type == EXPR_FUNCTION);
    ASSERT(res->data.function.arg_count == 3);
    for (size_t i = 0; i < 3; i++) {
        Expr* inner = res->data.function.args[i];
        ASSERT(inner->type == EXPR_FUNCTION);
        ASSERT(inner->data.function.arg_count == 1);
        Expr* rule = inner->data.function.args[0];
        ASSERT(rule->type == EXPR_FUNCTION);
        ASSERT(rule->data.function.head->type == EXPR_SYMBOL);
        ASSERT(strcmp(rule->data.function.head->data.symbol.name, "Rule") == 0);
        /* RHS should NOT be a held Root[] -- Cubics -> True must emit
         * a radical expression. */
        Expr* rhs = rule->data.function.args[1];
        if (rhs->type == EXPR_FUNCTION
            && rhs->data.function.head->type == EXPR_SYMBOL
            && strcmp(rhs->data.function.head->data.symbol.name, "Root") == 0) {
            printf("FAIL: Cubics -> True still emitted Root[] for "
                   "x^3 + x + 1 == 0\n");
            ASSERT(0);
        }
    }
    printf("PASS: Solve[x^3 + x + 1 == 0, x, Cubics -> True] -- 3 radical rules\n");
    expr_free(res);
    expr_free(e);
}

/* n-quadratic n=3: x^6 - 9 x^3 + 8 = 0  -- u = x^3 gives u in {1, 8},
 * then cube roots.  Just check we get 6 rules. */
static void test_nquadratic_n3(void) {
    Expr* e = parse_expression("Solve[x^6 - 9 x^3 + 8 == 0, x]");
    ASSERT(e);
    Expr* res = evaluate(e);
    ASSERT(res);
    ASSERT(res->type == EXPR_FUNCTION);
    ASSERT(res->data.function.head->type == EXPR_SYMBOL);
    ASSERT(strcmp(res->data.function.head->data.symbol.name, "List") == 0);
    if (res->data.function.arg_count != 6) {
        printf("FAIL: Solve[x^6 - 9 x^3 + 8 == 0, x] -- expected 6 rules, got %zu\n",
               res->data.function.arg_count);
        ASSERT(0);
    } else {
        printf("PASS: Solve[x^6 - 9 x^3 + 8 == 0, x] -- 6 rules\n");
    }
    expr_free(res);
    expr_free(e);
}

/* ------------------------------------------------------------------ *
 *  Rational equalities (Together + cross-multiplication path).        *
 *                                                                    *
 *  Each side of the input is brought to a single fraction via         *
 *  Together; the equation N1/D1 == N2/D2 is then cleared to           *
 *  N1*D2 - N2*D1 == 0 and solved polynomially.  Spurious roots        *
 *  introduced at the poles of the original denominators are dropped   *
 *  by the extraneous-root filter (only candidates that *provably*     *
 *  zero D1*D2 are removed; symbolic / undetermined values are kept).  *
 * ------------------------------------------------------------------ */

/* Parametric: a/x + b == 0  →  x = -a/b. */
static void test_rational_parametric(void) {
    run_test("Solve[a/x + b == 0, x]",
             "List[List[Rule[x, Times[-1, a, Power[b, -1]]]]]");
    run_test("Solve[a/x + b == 0, x, Reals]",
             "List[List[Rule[x, Times[-1, a, Power[b, -1]]]]]");
}

/* Concrete one-sided fraction: 1/(x-1) == 2  →  x = 3/2. */
static void test_rational_one_sided(void) {
    run_test("Solve[1/(x-1) == 2, x]",
             "List[List[Rule[x, Rational[3, 2]]]]");
    /* (x+1)/(x-1) == 3  →  3(x-1) = x+1  →  x = 2 */
    run_test("Solve[(x+1)/(x-1) == 3, x]",
             "List[List[Rule[x, 2]]]");
    /* (x-2)/(x-1) == 0  →  x = 2 (no extraneous root at x=1). */
    run_test("Solve[(x-2)/(x-1) == 0, x]",
             "List[List[Rule[x, 2]]]");
}

/* Two-sided cross-multiplication: 1/x == 1/(x+1)  →  no solution. */
static void test_rational_cross_mult(void) {
    /* x+1 = x  →  1 = 0, no soln. */
    run_test("Solve[1/x == 1/(x+1), x]",
             "List[]");
    /* 1/(x-1) - 1/(x+1) == 0  →  2 = 0, no soln. */
    run_test("Solve[1/(x-1) - 1/(x+1) == 0, x]",
             "List[]");
    /* 1/(x-1) + 1/(x+1) == 0  →  2x = 0  →  x = 0. */
    run_test("Solve[1/(x-1) + 1/(x+1) == 0, x]",
             "List[List[Rule[x, 0]]]");
    /* (x-1)/(x+1) == (x+2)/(x-2)  →  x = 0. */
    run_test("Solve[(x-1)/(x+1) == (x+2)/(x-2), x]",
             "List[List[Rule[x, 0]]]");
    /* Parametric cross-mult: a/(x-1) == b/(x+1)  →  x = -(a+b)/(a-b). */
    Expr* e = parse_expression("Solve[a/(x-1) == b/(x+1), x]");
    ASSERT(e);
    Expr* res = evaluate(e);
    ASSERT(res && res->type == EXPR_FUNCTION);
    ASSERT(res->data.function.arg_count == 1);
    printf("PASS: Solve[a/(x-1) == b/(x+1), x] -- 1 parametric rule\n");
    expr_free(res);
    expr_free(e);
}

/* Extraneous-root filtering: solutions that make a cleared
 * denominator vanish must be dropped. */
static void test_rational_extraneous(void) {
    /* x(x-1) = 2(x-1)  →  x ∈ {1, 2}, but x=1 makes (x-1)=0
     * extraneous.  Keep only x=2. */
    run_test("Solve[x/(x-1) == 2/(x-1), x]",
             "List[List[Rule[x, 2]]]");
    /* 2/(x^2-1) == 1/(x-1).  Cross-mult: 2(x-1) = x^2-1
     * = (x-1)(x+1)  ⇒  (x-1)((x+1) - 2) = (x-1)(x-1) = 0.
     * x=1 is extraneous on both sides; result is {}. */
    run_test("Solve[2/(x^2-1) == 1/(x-1), x]",
             "List[]");
    /* (x^2 - 1)/(x - 1) == 0.  Together cancels to (x+1),
     * yielding x = -1 directly (no x=1 to filter). */
    run_test("Solve[(x^2-1)/(x-1) == 0, x]",
             "List[List[Rule[x, -1]]]");
}

/* Mixed polynomial+rational: x + 1/x == 5/2  →  2x^2 - 5x + 2 = 0. */
static void test_rational_mixed_poly(void) {
    run_test("Solve[x + 1/x == 5/2, x]",
             "List[List[Rule[x, Rational[1, 2]]], "
                  "List[Rule[x, 2]]]");
    /* x/(x+1) + (x+1)/x == 2.  Expands to 1 = 0, no soln. */
    run_test("Solve[x/(x+1) + (x+1)/x == 2, x]",
             "List[]");
}

/* Pure-denominator equations: 1/x^2 == 4  →  x^2 = 1/4. */
static void test_rational_denominator_only(void) {
    run_test("Solve[1/x^2 == 4, x]",
             "List[List[Rule[x, Rational[-1, 2]]], "
                  "List[Rule[x, Rational[1, 2]]]]");
    run_test("Solve[1/x^2 == 4, x, Reals]",
             "List[List[Rule[x, Rational[-1, 2]]], "
                  "List[Rule[x, Rational[1, 2]]]]");
    /* 1/x^2 == -4 has no real solution (Reals filter). */
    run_test("Solve[1/x^2 == -4, x, Reals]",
             "List[]");
}

/* Regression: rational equation that cross-multiplies to a quadratic
 * with zero constant term, e.g. a/x + b == c/x  →  b x^2 + (a - c) x == 0.
 * Must factor out x rather than apply the quadratic formula; otherwise
 * a spurious Sqrt[(a-c)^2] term appears that cannot simplify for
 * symbolic a, c. */
static void test_rational_quadratic_zero_const(void) {
    run_test("Solve[a/x + b == c/x, x]",     /* (-a + c)/b, as the reference */
             "List[List[Rule[x, Times[Power[b, -1], "
                                        "Plus[Times[-1, a], c]]]]]");
}

/* Sum-of-fractions reduction: 1/(x-1) - 2/(x+1) == 0  →  -x + 3 = 0. */
static void test_rational_sum_of_fractions(void) {
    run_test("Solve[1/(x-1) - 2/(x+1) == 0, x]",
             "List[List[Rule[x, 3]]]");
    /* 1/x + 1/(x-1) == 0  →  (x-1)+x = 0  →  x = 1/2. */
    run_test("Solve[1/x + 1/(x-1) == 0, x]",
             "List[List[Rule[x, Rational[1, 2]]]]");
    /* 1/x^2 - 1/(x+1)^2 == 0  →  (x+1)^2 - x^2 = 2x+1 = 0  →  x = -1/2. */
    run_test("Solve[1/x^2 - 1/(x+1)^2 == 0, x]",
             "List[List[Rule[x, Rational[-1, 2]]]]");
}

/* ------------------------------------------------------------------ *
 *  Reals domain: extended coverage.                                   *
 *                                                                    *
 *  Many cases below are regressions for the per-degree branches.      *
 *  In particular the odd-degree-binomial test for negative bases      *
 *  (x^3 + 1, x^5 + 32, x^7 + 128) exercises the sign-aware real-root  *
 *  selector in solve_binomial -- without it, Mathilda would emit the  *
 *  complex principal root `(-c)^(1/n)` instead of `-c^(1/n)`.         *
 * ------------------------------------------------------------------ */

/* Linear over Reals always has the unique solution -b/a, even when    *
 * that value happens to be rational rather than integer. */
static void test_reals_linear(void) {
    run_test("Solve[2 x + 3 == 0, x, Reals]",
             "List[List[Rule[x, Rational[-3, 2]]]]");
    run_test("Solve[x - 7 == 0, x, Reals]",
             "List[List[Rule[x, 7]]]");
}

/* Quadratic, discriminant-aware: Δ > 0 → 2 real, Δ = 0 → 1 real, Δ < 0
 * → 0 real.  D = 0 case ensures the merged single root path works. */
static void test_reals_quadratic_discriminant(void) {
    /* Δ = 1 - 0 - 0... actually 25 - 24 = 1 > 0 → 2 real roots. */
    run_test("Solve[x^2 - 5 x + 6 == 0, x, Reals]",
             "List[List[Rule[x, 2]], List[Rule[x, 3]]]");
    /* Δ = 0: x^2 + 2 x + 1 = (x+1)^2.  Multiplicity-2 root -1 is
     * emitted twice -- the Reals path preserves multiplicity in step
     * with the default Complexes path. */
    run_test("Solve[x^2 + 2 x + 1 == 0, x, Reals]",
             "List[List[Rule[x, -1]], List[Rule[x, -1]]]");
    /* Δ < 0: no real solutions. */
    run_test("Solve[x^2 + 2 x + 5 == 0, x, Reals]",
             "List[]");
    /* Δ < 0 binomial form. */
    run_test("Solve[x^2 + 2 == 0, x, Reals]",
             "List[]");
    /* Irrational real roots:  x^2 - 2 == 0 → ±Sqrt[2].  Canonical
     * order puts -Sqrt[2] first via concrete-vs-symbolic interleave. */
    run_test("Solve[x^2 - 2 == 0, x, Reals]",
             "List[List[Rule[x, Times[-1, Power[2, Rational[1, 2]]]]], "
                  "List[Rule[x, Power[2, Rational[1, 2]]]]]");
}

/* Even-degree binomial: sign of -b/a decides 0 / 1 / 2 real roots. */
static void test_reals_binomial_even(void) {
    /* x^4 - 1 → ±1 over Reals; bare classifier hits the binomial fast
     * path.  (The existing test_binomial covers this too -- duplicated
     * here for the domain coverage matrix.) */
    run_test("Solve[x^4 - 1 == 0, x, Reals]",
             "List[List[Rule[x, -1]], List[Rule[x, 1]]]");
    /* x^4 + 1 == 0 has no real roots. */
    run_test("Solve[x^4 + 1 == 0, x, Reals]",
             "List[]");
    /* x^2 - 16 ==  0 → ±4. */
    run_test("Solve[x^2 - 16 == 0, x, Reals]",
             "List[List[Rule[x, -4]], List[Rule[x, 4]]]");
}

/* Odd-degree binomial: the unique real root.  The negative-base cases
 * here are the regression for the solve_binomial sign-aware selector. */
static void test_reals_binomial_odd(void) {
    /* x^3 + 1 == 0  →  the real cube root of -1 is -1. */
    run_test("Solve[x^3 + 1 == 0, x, Reals]",
             "List[List[Rule[x, -1]]]");
    /* x^3 - 8 == 0  →  real cube root of 8 is 2 (already worked
     * pre-fix because sign is positive). */
    run_test("Solve[x^3 - 8 == 0, x, Reals]",
             "List[List[Rule[x, 2]]]");
    /* x^5 + 32 == 0  →  real fifth root of -32 is -2. */
    run_test("Solve[x^5 + 32 == 0, x, Reals]",
             "List[List[Rule[x, -2]]]");
    /* x^5 - 32 == 0  →  real fifth root of 32 is 2. */
    run_test("Solve[x^5 - 32 == 0, x, Reals]",
             "List[List[Rule[x, 2]]]");
    /* x^7 + 128 == 0  →  real seventh root of -128 is -2. */
    run_test("Solve[x^7 + 128 == 0, x, Reals]",
             "List[List[Rule[x, -2]]]");
    /* x^3 == 0  →  x = 0 (zero-base edge case). */
    run_test("Solve[x^3 == 0, x, Reals]",
             "List[List[Rule[x, 0]]]");
    /* Rational real root: 8 x^3 - 1 == 0  →  x = 1/2. */
    run_test("Solve[8 x^3 - 1 == 0, x, Reals]",
             "List[List[Rule[x, Rational[1, 2]]]]");
}

/* n-quadratic (u = x^n).  All four sub-cases of inner-quadratic root
 * sign × outer-binomial parity exercised. */
static void test_reals_nquadratic(void) {
    /* u^2 - 5 u + 4 == 0 with u = x^2: u ∈ {1, 4}, both ≥ 0 → x in
     * {-2, -1, 1, 2}. */
    run_test("Solve[x^4 - 5 x^2 + 4 == 0, x, Reals]",
             "List[List[Rule[x, -2]], List[Rule[x, -1]], "
                  "List[Rule[x, 1]], List[Rule[x, 2]]]");
    /* u^2 + 5 u + 4 == 0 with u = x^2: u ∈ {-1, -4}, both < 0 →
     * x has no real solution. */
    run_test("Solve[x^4 + 5 x^2 + 4 == 0, x, Reals]",
             "List[]");
    /* u^2 - 3 u - 4 == 0 with u = x^2: u ∈ {-1, 4}.  u=-1 gives no
     * real x; u=4 gives x ∈ {-2, 2}. */
    run_test("Solve[x^4 - 3 x^2 - 4 == 0, x, Reals]",
             "List[List[Rule[x, -2]], List[Rule[x, 2]]]");
    /* n = 3: u^2 - 9 u + 8 == 0  →  u ∈ {1, 8}, cube roots give
     * x ∈ {1, 2}. */
    run_test("Solve[x^6 - 9 x^3 + 8 == 0, x, Reals]",
             "List[List[Rule[x, 1]], List[Rule[x, 2]]]");
}

/* Slow-path factoring lets a polynomial with all-rational roots
 * decompose into degree-1 factors, even at higher degrees -- so
 * `Solve[x^3 - 6 x^2 + 11 x - 6 == 0, x, Reals]` is fully closed-form. */
static void test_reals_factored_cubic(void) {
    run_test("Solve[x^3 - 6 x^2 + 11 x - 6 == 0, x, Reals]",
             "List[List[Rule[x, 1]], List[Rule[x, 2]], "
                  "List[Rule[x, 3]]]");
    /* Mixed factor list: dropping a x^2 + 1 leaves only the real roots. */
    run_test("Solve[(x-1)(x-2)(x^2+1) == 0, x, Reals]",
             "List[List[Rule[x, 1]], List[Rule[x, 2]]]");
}

/* Parametric / symbolic input over Reals: when neither side is
 * concrete, we keep the symbolic answer (the solver cannot prove the
 * candidate is complex). */
static void test_reals_parametric(void) {
    run_test("Solve[a x + b == 0, x, Reals]",
             "List[List[Rule[x, Times[-1, Power[a, -1], b]]]]");
    run_test("Solve[a/x + b == 0, x, Reals]",
             "List[List[Rule[x, Times[-1, a, Power[b, -1]]]]]");
}

/* Tautology / contradiction / non-polynomial under Reals follow the
 * same routing as the default-domain path. */
static void test_reals_edge_cases(void) {
    run_test("Solve[0 == 0, x, Reals]",  "List[List[]]");
    run_test("Solve[1 == 0, x, Reals]",  "List[]");
    /* Non-polynomial input that the inverse specialist also cannot
     * handle (mixed transcendental + polynomial term): still
     * unevaluated, including Reals. */
    run_test("Solve[Sin[x] + x == 0, x, Reals]",
             "Solve[Equal[Plus[x, Sin[x]], 0], x, Reals]");
}

/* ------------------------------------------------------------------ *
 *  Integers domain.                                                   *
 *                                                                    *
 *  The Integers filter is applied as a post-pass on the Reals solver: *
 *  every candidate value is checked to be a *provably* concrete       *
 *  integer (EXPR_INTEGER or EXPR_BIGINT).  Rationals, irrationals     *
 *  (Sqrt[2], etc.), held Root[]'s, and symbolic residues are dropped. *
 * ------------------------------------------------------------------ */

/* Linear: integer iff -b/a collapses to an integer literal. */
static void test_integers_linear(void) {
    run_test("Solve[x - 7 == 0, x, Integers]",
             "List[List[Rule[x, 7]]]");
    /* x = -3/2: not an integer → dropped. */
    run_test("Solve[2 x + 3 == 0, x, Integers]",
             "List[]");
    /* Already integer-valued, but as a Rational the canonical form
     * would still be `7`. */
    run_test("Solve[3 x - 21 == 0, x, Integers]",
             "List[List[Rule[x, 7]]]");
}

/* Quadratic: roots that happen to be integers are kept; rationals,
 * irrationals, and complex roots are dropped. */
static void test_integers_quadratic(void) {
    /* Integer roots: 2 and 3. */
    run_test("Solve[x^2 - 5 x + 6 == 0, x, Integers]",
             "List[List[Rule[x, 2]], List[Rule[x, 3]]]");
    /* x = 1/2 (drop) and x = 3 (keep). */
    run_test("Solve[2 x^2 - 7 x + 3 == 0, x, Integers]",
             "List[List[Rule[x, 3]]]");
    /* Irrational roots ±Sqrt[2] dropped. */
    run_test("Solve[x^2 - 2 == 0, x, Integers]",
             "List[]");
    /* Complex roots dropped (would already be empty under Reals). */
    run_test("Solve[x^2 + 1 == 0, x, Integers]",
             "List[]");
    /* Δ = 0, integer double root: emitted twice (multiplicity
     * preserved through the integer filter). */
    run_test("Solve[x^2 + 2 x + 1 == 0, x, Integers]",
             "List[List[Rule[x, -1]], List[Rule[x, -1]]]");
}

/* Binomial: integer iff -b/a is a perfect n-th power. */
static void test_integers_binomial(void) {
    /* x^2 - 4 = 0  →  ±2, both integers. */
    run_test("Solve[x^2 - 4 == 0, x, Integers]",
             "List[List[Rule[x, -2]], List[Rule[x, 2]]]");
    /* x^2 - 5 = 0  →  ±Sqrt[5], dropped. */
    run_test("Solve[x^2 - 5 == 0, x, Integers]",
             "List[]");
    /* x^4 - 1 = 0 over Reals gives ±1, both integers. */
    run_test("Solve[x^4 - 1 == 0, x, Integers]",
             "List[List[Rule[x, -1]], List[Rule[x, 1]]]");
    /* Odd-degree binomial: integer real root. */
    run_test("Solve[x^3 - 8 == 0, x, Integers]",
             "List[List[Rule[x, 2]]]");
    /* Odd-degree binomial with negative base: relies on the
     * sign-aware real-root selector for the value to surface as
     * `-1` rather than `(-1)^(1/3)` (which would not type-match). */
    run_test("Solve[x^3 + 1 == 0, x, Integers]",
             "List[List[Rule[x, -1]]]");
    run_test("Solve[x^5 + 32 == 0, x, Integers]",
             "List[List[Rule[x, -2]]]");
    run_test("Solve[x^5 - 32 == 0, x, Integers]",
             "List[List[Rule[x, 2]]]");
    /* x^5 ± 1.  Integer roots: -1 and 1. */
    run_test("Solve[x^5 + 1 == 0, x, Integers]",
             "List[List[Rule[x, -1]]]");
    run_test("Solve[x^5 - 1 == 0, x, Integers]",
             "List[List[Rule[x, 1]]]");
    /* 8 x^3 - 1 = 0  →  x = 1/2 (Rational, dropped). */
    run_test("Solve[8 x^3 - 1 == 0, x, Integers]",
             "List[]");
}

/* n-quadratic over Integers: same pipeline as Reals, then filter. */
static void test_integers_nquadratic(void) {
    /* u in {1, 4} gives x in {-2, -1, 1, 2}; all integers. */
    run_test("Solve[x^4 - 5 x^2 + 4 == 0, x, Integers]",
             "List[List[Rule[x, -2]], List[Rule[x, -1]], "
                  "List[Rule[x, 1]], List[Rule[x, 2]]]");
    /* All-complex (Reals → {}). */
    run_test("Solve[x^4 + 5 x^2 + 4 == 0, x, Integers]",
             "List[]");
    /* Mixed: only u = 4 gives real x ∈ {-2, 2}; both integers. */
    run_test("Solve[x^4 - 3 x^2 - 4 == 0, x, Integers]",
             "List[List[Rule[x, -2]], List[Rule[x, 2]]]");
    /* n = 3: u in {1, 8} → x in {1, 2}, both integers. */
    run_test("Solve[x^6 - 9 x^3 + 8 == 0, x, Integers]",
             "List[List[Rule[x, 1]], List[Rule[x, 2]]]");
}

/* Factored cubic with integer roots: slow path produces three linear
 * factors and each linear root is integer-typed.  The default
 * `Cubics -> False` does NOT obstruct the result because the cubic
 * is reducible and never reaches the Root[] branch. */
static void test_integers_factored_cubic(void) {
    run_test("Solve[x^3 - 6 x^2 + 11 x - 6 == 0, x, Integers]",
             "List[List[Rule[x, 1]], List[Rule[x, 2]], "
                  "List[Rule[x, 3]]]");
    /* Pre-factored form: same answer. */
    run_test("Solve[(x-1)(x-2)(x-3) == 0, x, Integers]",
             "List[List[Rule[x, 1]], List[Rule[x, 2]], "
                  "List[Rule[x, 3]]]");
    /* Mixed: irreducible x^2+1 → 0 real roots → filtered out; the
     * two integer linear roots survive. */
    run_test("Solve[(x-1)(x-2)(x^2+1) == 0, x, Integers]",
             "List[List[Rule[x, 1]], List[Rule[x, 2]]]");
}

/* Irreducible cubic of degree 3 with no integer roots: the default
 * Cubics -> False path emits 3 Root[] objects which all fail the
 * integer test → result is {}.  An irreducible cubic that happens to
 * have a rational root (impossible -- it would factor) does not arise
 * here; the rational-root case routes via factoring. */
static void test_integers_irreducible_cubic(void) {
    run_test("Solve[x^3 + x + 1 == 0, x, Integers]",
             "List[]");
}

/* Multiplicity is preserved by the integers filter: each integer copy
 * is kept independently. */
static void test_integers_multiplicity(void) {
    run_test("Solve[(x-1)^2 == 0, x, Integers]",
             "List[List[Rule[x, 1]], List[Rule[x, 1]]]");
    run_test("Solve[(x-1)^2 (x-2) == 0, x, Integers]",
             "List[List[Rule[x, 1]], List[Rule[x, 1]], "
                  "List[Rule[x, 2]]]");
}

/* Parametric over Integers: the parameters are integers too, and the
 * reference answers with a parametrised family (Solve[a x + b == 0, x,
 * Integers] is x -> C[1] with a, C[1] integers and b + a C[1] == 0), so the
 * {} the Complexes-oriented specialists produced was wrong; until the family
 * is built, Solve stays unevaluated. */
static void test_integers_parametric(void) {
    run_test("Solve[a x + b == 0, x, Integers]",
             "Solve[Equal[Plus[b, Times[a, x]], 0], x, Integers]");
    run_test("Solve[a/x + b == 0, x, Integers]",
             "Solve[Equal[Plus[b, Times[a, Power[x, -1]]], 0], x, Integers]");
    run_test("Solve[y == x^2, y, Integers]",
             "Solve[Equal[y, Power[x, 2]], y, Integers]");
}

/* Rational equations under Integers: the cross-multiplication
 * pipeline still runs, then both the extraneous-root filter and the
 * integer filter apply. */
static void test_integers_rational(void) {
    /* 1/(x-1) == 2 → x = 3/2.  Not integer. */
    run_test("Solve[1/(x-1) == 2, x, Integers]",
             "List[]");
    /* (x+1)/(x-1) == 3 → x = 2.  Integer. */
    run_test("Solve[(x+1)/(x-1) == 3, x, Integers]",
             "List[List[Rule[x, 2]]]");
    /* 1/x^2 == 4 → x = ±1/2.  Rationals dropped. */
    run_test("Solve[1/x^2 == 4, x, Integers]",
             "List[]");
}

/* Tautology / contradiction / non-polynomial under Integers. */
static void test_integers_edge_cases(void) {
    run_test("Solve[0 == 0, x, Integers]",  "List[List[]]");
    run_test("Solve[1 == 0, x, Integers]",  "List[]");
    /* Non-polynomial input that the inverse specialist also cannot
     * handle: unevaluated. */
    run_test("Solve[Sin[x] + x == 0, x, Integers]",
             "Solve[Equal[Plus[x, Sin[x]], 0], x, Integers]");
}

/* Inverse-function families intersected with the integers (expected values
 * are the reference's).  Sin[x] == 0 is x == 0 (Pi is irrational); a rational
 * period and offset give a residue class; a symbolic period keeps only the
 * parameter-independent member; an undecidable membership stays unevaluated. */
static void test_integers_inverse_families(void) {
    run_test("Solve[Sin[x] == 0, x, Integers]", "List[List[Rule[x, 0]]]");
    run_test("Solve[Cosh[x] == 1, x, Integers]", "List[List[Rule[x, 0]]]");
    run_test("Solve[Sinh[x] == 0, x, Integers]", "List[List[Rule[x, 0]]]");
    run_test("Solve[Sin[x] == 1, x, Integers]", "List[]");
    run_test("Solve[Cos[x] == 1/2, x, Integers]", "List[]");
    run_test("Solve[Sin[Pi x] == 0, x, Integers]",
             "List[List[Rule[x, ConditionalExpression[C[1], Element[C[1], Integers]]]]]");
    run_test("Solve[Sin[Pi x/2] == 1, x, Integers]",
             "List[List[Rule[x, ConditionalExpression[Plus[1, Times[4, C[1]]], "
             "Element[C[1], Integers]]]]]");
    run_test("Solve[Sin[Pi x/2] == -1, x, Integers]",
             "List[List[Rule[x, ConditionalExpression[Plus[3, Times[4, C[1]]], "
             "Element[C[1], Integers]]]]]");
    run_test("Solve[Cos[Pi x/3] == 1/2, x, Integers]",
             "List[List[Rule[x, ConditionalExpression[Plus[1, Times[6, C[1]]], "
             "Element[C[1], Integers]]]], List[Rule[x, ConditionalExpression[Plus[5, "
             "Times[6, C[1]]], Element[C[1], Integers]]]]]");
    run_test("Solve[Tan[Pi x/4] == 1, x, Integers]",
             "List[List[Rule[x, ConditionalExpression[Plus[1, Times[4, C[1]]], "
             "Element[C[1], Integers]]]]]");
    run_test("Solve[E^x == 2, x, Integers]", "List[]");
    run_test("Solve[E^x == E^3, x, Integers]", "List[List[Rule[x, 3]]]");
    run_test("Solve[Sin[a x] == 0, x, Integers]", "List[List[Rule[x, 0]]]");
    run_test("Solve[Sin[x] == Sin[1], x, Integers]", "List[List[Rule[x, 1]]]");
    run_test("Solve[Cos[x] == Cos[2], x, Integers]",
             "List[List[Rule[x, -2]], List[Rule[x, 2]]]");
    run_test("Solve[Sin[Pi x^2] == 0, x, Integers]",
             "Solve[Equal[Sin[Times[Pi, Power[x, 2]]], 0], x, Integers]");
    /* Side relations: the members that satisfy them. */
    run_test("Solve[Sin[x] == 0 && x > 0, x, Integers]", "List[]");
    run_test("Solve[Sin[Pi x/2] == 1 && 0 < x < 10, x, Integers]",
             "List[List[Rule[x, 1]], List[Rule[x, 5]], List[Rule[x, 9]]]");
    /* Reduce reformats the same families. */
    run_test("Reduce[Sin[x] == 0, x, Integers]", "Equal[x, 0]");
    run_test("Reduce[Sin[Pi x] == 0, x, Integers]",
             "And[Element[C[1], Integers], Equal[x, C[1]]]");
    run_test("Reduce[Sin[Pi x/2] == 1, x, Integers]",
             "And[Element[C[1], Integers], Equal[x, Plus[1, Times[4, C[1]]]]]");
}

/* Over the Reals a parametric right side carries its reality condition (the
 * reference's answers): f(x) == g with f real on the reals forces g real, so
 * the never-real branch I Pi - ArcSinh[Sqrt[a]] is dropped. */
static void test_reals_parametric_offsets(void) {
    run_test("Solve[Sinh[x] == Sqrt[a], x, Reals]",
             "List[List[Rule[x, ConditionalExpression[ArcSinh[Power[a, Rational[1, 2]]], "
             "GreaterEqual[a, 0]]]]]");
    run_test("Solve[Cosh[x] == Sqrt[a], x, Reals]",
             "List[List[Rule[x, ConditionalExpression[Times[-1, ArcCosh[Power[a, Rational[1, 2]]]], "
             "GreaterEqual[a, 1]]]], List[Rule[x, ConditionalExpression[ArcCosh[Power[a, "
             "Rational[1, 2]]], GreaterEqual[a, 1]]]]]");
    run_test("Solve[Tanh[x] == a^2, x, Reals]",
             "List[List[Rule[x, ConditionalExpression[ArcTanh[Power[a, 2]], "
             "Inequality[-1, Less, a, Less, 1]]]]]");
    run_test("Solve[E^x == Sqrt[a], x, Reals]",
             "List[List[Rule[x, ConditionalExpression[Log[Power[a, Rational[1, 2]]], "
             "Greater[a, 0]]]]]");
    run_test("Solve[Sinh[x] == 1/a, x, Reals]",
             "List[List[Rule[x, ArcSinh[Power[a, -1]]]]]");
    run_test("Solve[Sinh[x] == a, x, Reals]", "List[List[Rule[x, ArcSinh[a]]]]");
    run_test("Reduce[Sinh[x] == Sqrt[a], x, Reals]",
             "And[GreaterEqual[a, 0], Equal[x, ArcSinh[Power[a, Rational[1, 2]]]]]");
    run_test("Reduce[E^x == Sqrt[a], x, Reals]",
             "And[Greater[a, 0], Equal[x, Log[Power[a, Rational[1, 2]]]]]");
}

/* Both inputs evaluate to the same FullForm. */
static void run_same(const char* a, const char* b) {
    Expr* ea = parse_expression(a);
    Expr* eb = parse_expression(b);
    ASSERT(ea && eb);
    Expr* ra = evaluate(ea);
    Expr* rb = evaluate(eb);
    char* sa = expr_to_string_fullform(ra);
    char* sb = expr_to_string_fullform(rb);
    if (strcmp(sa, sb) != 0)
        printf("FAIL: %s\n  vs  %s\n  got: %s\n  and: %s\n", a, b, sa, sb);
    else
        printf("PASS: %s == %s -> %s\n", a, b, sa);
    ASSERT(strcmp(sa, sb) == 0);
    free(sa); free(sb);
    expr_free(ra); expr_free(rb); expr_free(ea); expr_free(eb);
}

/* Issue #261: one equation with a periodic family of solutions and side
 * relations selecting finitely many members.  Each family is intersected with
 * the relations over its integer parameter, whatever head made it periodic;
 * relations on Im[x] / Abs[x] do not force a real variable. */
static void test_family_with_relations(void) {
    run_test("Solve[Sin[x] == 0 && 0 <= x <= 6, x]",
             "List[List[Rule[x, 0]], List[Rule[x, Pi]]]");
    run_test("Solve[Exp[I x] == 1 && 0 <= x <= 13, x]",
             "List[List[Rule[x, 0]], List[Rule[x, Times[2, Pi]]], List[Rule[x, Times[4, Pi]]]]");
    run_test("Solve[Exp[x] == 1 && -10 < Im[x] < 10, x]",
             "List[List[Rule[x, 0]], List[Rule[x, Times[Complex[0, -2], Pi]]], "
             "List[Rule[x, Times[Complex[0, 2], Pi]]]]");
    run_test("Solve[Exp[x] == 1 && Abs[x] < 10, x]",
             "List[List[Rule[x, 0]], List[Rule[x, Times[Complex[0, -2], Pi]]], "
             "List[Rule[x, Times[Complex[0, 2], Pi]]]]");
    run_test("Solve[Exp[2 I x] == -1 && 0 <= x <= 7, x]",
             "List[List[Rule[x, Times[Rational[1, 2], Pi]]], List[Rule[x, Times[Rational[3, 2], Pi]]]]");
    run_test("Solve[Sin[x] == 0 && 0 <= x <= 6 && x != Pi, x]", "List[List[Rule[x, 0]]]");
    run_test("Solve[Sin[x] == 2 && 0 <= x <= 6, x]", "List[]");
}

/* Issue #252: a compound unknown occurring inside an operator that binds one
 * of its symbols is a different object there, and is not substituted; when it
 * cannot be isolated Solve stays unevaluated, and no rule may name its own
 * unknown on the right. */
static void test_scoped_compound_unknown(void) {
    run_test("Solve[Integrate[y'[t]/Sqrt[y[t]], {t, 0, t}] == t, y[t]]",
             "Solve[Equal[Integrate[Times[Power[y[t], Rational[-1, 2]], Derivative[1][y][t]], "
             "List[t, 0, t]], t], y[t]]");
    run_test("Solve[Integrate[y'[t]/y[t]^(2/3), {t, 0, t}] == t, y[t]]",
             "Solve[Equal[Integrate[Times[Power[y[t], Rational[-2, 3]], Derivative[1][y][t]], "
             "List[t, 0, t]], t], y[t]]");
    /* A binder over another symbol leaves the unknown substitutable. */
    run_test("Solve[Integrate[y[t] s, {s, 0, 1}] == 1, y[t]]", "List[List[Rule[y[t], 2]]]");
    run_test("Solve[y[t]^2 == 4, y[t]]",
             "List[List[Rule[y[t], -2]], List[Rule[y[t], 2]]]");
}

/* Issue #258: the variable under constant affine layers -- c (p + q) with c
 * and q free of it, at any depth, and under an invertible head -- is exposed
 * by distributing the coefficient over the one layer, so the unexpanded form
 * gets the expanded form's answer and conditions.  A sum with the variable in
 * two summands is not distributed. */
static void test_affine_layer_peeling(void) {
    const char* erf =
        "List[List[Rule[s, Times[-1, InverseErf[Rational[1, 2]]]]]]";
    run_test("Solve[(1 + Erf[s])/2 == 1/4, s]", erf);
    run_test("Solve[1/2 + Erf[s]/2 == 1/4, s]", erf);
    run_test("Solve[(1 + Erf[s])/2 == 1/4, s, Reals]", erf);
    run_test("Solve[3 (2 + Log[x])/5 == 1, x]",
             "List[List[Rule[x, Power[E, Rational[-1, 3]]]]]");
    run_test("Solve[(a + b Exp[x]) c == d, x]",
             "List[List[Rule[x, ConditionalExpression[Plus[Times[Complex[0, 2], Pi, C[1]], "
             "Log[Times[Power[b, -1], Power[c, -1], Plus[Times[-1, a, c], d]]]], "
             "Element[C[1], Integers]]]]]");
    run_test("Solve[2 (1 + 3 (4 + Sin[x])) == 7, x]",
             "List[List[Rule[x, ConditionalExpression[Plus[Pi, ArcSin[Rational[19, 6]], "
             "Times[2, Pi, C[1]]], Element[C[1], Integers]]]], "
             "List[Rule[x, ConditionalExpression[Plus[Times[-1, ArcSin[Rational[19, 6]]], "
             "Times[2, Pi, C[1]]], Element[C[1], Integers]]]]]");
    run_test("Solve[(1 + ArcTan[x])^3 == 8, x]", "List[List[Rule[x, Tan[1]]]]");
    run_test("Solve[Sqrt[1 + Erfc[s]/3] == 1, s]", "List[]");
    run_test("Solve[Sqrt[1 + Erfc[s]/3] == 2, s]",
             "List[List[Rule[s, InverseErfc[9]]]]");
    run_test("Solve[5 (x Exp[x] + 1) == 2, x]",
             "List[List[Rule[x, ProductLog[Rational[-3, 5]]]]]");
    run_test("Solve[2 (3^x + 1) == 5, x, Reals]",
             "List[List[Rule[x, Times[Log[Rational[3, 2]], Power[Log[3], -1]]]]]");

    /* Expanded and unexpanded forms agree, conditions included. */
    run_same("Solve[(a + b Exp[x]) c == d, x]", "Solve[a c + b c Exp[x] == d, x]");
    run_same("Solve[(a + b Exp[x]) c == d, x, Reals]",
             "Solve[a c + b c Exp[x] == d, x, Reals]");
    run_same("Solve[2 (1 + 3 (4 + Sin[x])) == 7, x]", "Solve[26 + 6 Sin[x] == 7, x]");
    run_same("Solve[3 (2 + Log[x])/5 == 1, x]", "Solve[6/5 + 3 Log[x]/5 == 1, x]");
    run_same("Solve[(1 + Log[x])/(2 + a) == b, x]",
             "Solve[1/(2 + a) + Log[x]/(2 + a) == b, x]");
    run_same("Solve[k (1 + Erf[s])/2 == 1/4, s]", "Solve[k/2 + k Erf[s]/2 == 1/4, s]");
    run_same("Solve[2 (3^x + 1) == 5, x]", "Solve[2 + 2 3^x == 5, x]");
    run_same("Solve[3 (Exp[x] + Exp[2 x]) == 6, x]", "Solve[3 Exp[x] + 3 Exp[2 x] == 6, x]");

    /* Every answer satisfies its equation. */
    run_test("Chop[N[((1 + Erf[s])/2 - 1/4) /. Solve[(1 + Erf[s])/2 == 1/4, s]]]", "List[0]");
    run_test("Chop[N[(2 (1 + 3 (4 + Sin[x])) - 7) /. Solve[2 (1 + 3 (4 + Sin[x])) == 7, x] /. C[1] -> 2]]",
             "List[0, 0]");
    run_test("Chop[N[((1 + ArcTan[x])^3 - 8) /. Solve[(1 + ArcTan[x])^3 == 8, x]]]", "List[0]");
    run_test("Chop[N[(5 (x Exp[x] + 1) - 2) /. Solve[5 (x Exp[x] + 1) == 2, x]]]", "List[0]");
    run_test("Chop[N[(3 (2 + Log[x])/5 - 1) /. Solve[3 (2 + Log[x])/5 == 1, x]]]", "List[0]");
    run_test("Chop[N[((a + b Exp[x]) c - d) /. Solve[(a + b Exp[x]) c == d, x] "
             "/. {C[1] -> 1, a -> 2, b -> 3, c -> 5, d -> 7}]]", "List[0]");
    run_test("Chop[N[(Sqrt[1 + Erfc[s]/3] - 2) /. Solve[Sqrt[1 + Erfc[s]/3] == 2, s]]]", "List[0]");

    /* The variable in two summands: nothing is isolated or distributed. */
    run_test("Solve[2 (x + Sin[x]) == 1, x]",
             "Solve[Equal[Times[2, Plus[x, Sin[x]]], 1], x]");
    run_test("Solve[3 + 2 (x + Sin[x]) == 1, x]",
             "Solve[Equal[Plus[3, Times[2, Plus[x, Sin[x]]]], 1], x]");
    run_test("Solve[x + Erf[x] == 1, x]", "Solve[Equal[Plus[x, Erf[x]], 1], x]");
}

/* The canonical form (src/solve/solve_canon.h, docs/design/
 * solve_canonical_form.md): equivalent spellings reach the same specialist
 * and get the same answer.  Each group pairs a spelling with its canonical
 * twin (run_same) and checks the answer by substitution. */
static void test_canonical_form_groups(void) {
    /* A constant scale, irrational included, is divided out. */
    run_same("Solve[{(2 + Sqrt[3]) (x^2 + y^2) == 25 (2 + Sqrt[3]), "
             "(2 + Sqrt[3]) (x - y) == 2 + Sqrt[3]}, {x, y}]",
             "Solve[{x^2 + y^2 == 25, x - y == 1}, {x, y}]");
    run_same("Solve[{(x + y)/2 == 3/2, 3 (x - y) == 3}, {x, y}]",
             "Solve[{x + y == 3, x - y == 1}, {x, y}]");
    run_test("Solve[(2 + Sqrt[3]) x/(x - 1) == 2 (2 + Sqrt[3])/(x - 1), x]",
             "List[List[Rule[x, 2]]]");                     /* the pole x == 1 is no root */
    run_same("Solve[(2 + Sqrt[3]) (x^2 - 5 x + 6) == 0, x, Integers]",
             "Solve[x^2 - 5 x + 6 == 0, x, Integers]");
    run_same("Solve[(2 + Sqrt[3]) (x^2 + y^2) == 0, {x, y}, Reals]",
             "Solve[x^2 + y^2 == 0, {x, y}, Reals]");
    run_same("Solve[-2 (x^2 - 4 x y + 4 y^2 - 3 x) == 0, {x, y}, Integers]",
             "Solve[x^2 - 4 x y + 4 y^2 - 3 x == 0, {x, y}, Integers]");
    run_test("Union[Flatten[Table[Simplify[(3 x - x^2 + 4 x y - 4 y^2) /. "
             "(Solve[3 x - x^2 + 4 x y - 4 y^2 == 0, {x, y}, Integers] /. C[1] -> k)], {k, -3, 3}]]]",
             "List[0]");                                     /* the negated parabola */

    /* Affine layers over a sum of kernels, and the equation scaled. */
    run_same("Solve[3 (Log[x] + Log[1 + x]) == 3 Log[6], x, Reals]",
             "Solve[Log[x] + Log[1 + x] == Log[6], x, Reals]");
    run_same("Solve[(Log[x] + Log[1 + x])/Log[6] == 1, x, Reals]",
             "Solve[Log[x] + Log[1 + x] == Log[6], x, Reals]");
    run_same("Solve[-2 (Log[x] - Log[x - 1]) == -2, x]",
             "Solve[Log[x] - Log[x - 1] == 1, x]");
    run_same("Solve[(2 + (1 + 2^x)/3)/2 == 5/2, x, Reals]",
             "Solve[(1 + 2^x)/3 == 3, x, Reals]");
    run_same("Solve[(5 - E^(-x) + x)/2 == 5/2, x]", "Solve[x == E^(-x), x]");
    run_same("Solve[{(5 - E^x - y + z)/2 == 5/2, (4 - x + y)/2 == 5/2}, {x, y}]",
             "Solve[{z == E^x + y, y == x + 1}, {x, y}]");

    /* A polynomial in one kernel, factored or expanded: the full families. */
    run_same("Solve[(E^x - 1) (E^x - 2) == 0, x]", "Solve[E^(2 x) - 3 E^x + 2 == 0, x]");
    run_test("Solve[(E^x - 1) (E^x - 2) == 0, x]",
             "List[List[Rule[x, ConditionalExpression[Times[Complex[0, 2], Pi, C[1]], "
             "Element[C[1], Integers]]]], List[Rule[x, ConditionalExpression[Plus[Times["
             "Complex[0, 2], Pi, C[1]], Log[2]], Element[C[1], Integers]]]]]");
    run_same("Solve[(Sin[x] - 1) (2 Sin[x] + 1) == 0, x]",
             "Solve[2 Sin[x]^2 - Sin[x] - 1 == 0, x]");
    run_same("Solve[Sin[x] (2 Cos[x] - 1) == 0, x]", "Solve[2 Cos[x] Sin[x] == Sin[x], x]");
    run_same("Solve[-(E^(x/2) (-2 + E^(x/2))) == 0, x]", "Solve[2 E^(x/2) == E^x, x]");

    /* Several kernels, expanded or factored: the zero-product split. */
    run_same("Solve[y^2 Cos[y] - Cos[y] == 0, y]", "Solve[(y^2 - 1) Cos[y] == 0, y]");
    run_test("Solve[y^2 Cos[y] - Cos[y] == 0, y]",
             "List[List[Rule[y, -1]], List[Rule[y, 1]], List[Rule[y, Times[Rational[-1, 2], Pi]]], "
             "List[Rule[y, Times[Rational[1, 2], Pi]]]]");
    run_same("Solve[2 x^a - 3 x^(1 + a) == 0, x]", "Solve[x^a (2 - 3 x) == 0, x]");

    /* One exponential generator: E^(+-I x), E^(x/2) and E^x, 2^x. */
    run_test("Chop[N[(E^(I x) + E^(-I x) - 1) /. Solve[E^(I x) + E^(-I x) == 1, x] /. C[1] -> 2]]",
             "List[0, 0]");
    run_test("Chop[N[((I/2) E^(-I x) - (I/2) E^(I x) - 1/2) /. "
             "Solve[(I/2) E^(-I x) - (I/2) E^(I x) == 1/2, x] /. C[1] -> -1]]", "List[0, 0]");
    run_test("Chop[N[(E^x + E^(-x) - 3) /. Solve[E^x + E^(-x) == 3, x] /. C[1] -> 1]]",
             "List[0, 0]");
    run_test("Chop[N[(2^x + 2^(x + 1) - 6) /. Solve[2^x + 2^(x + 1) == 6, x] /. C[1] -> 1]]",
             "List[0]");

    /* A pole cancelled by Together is still a pole. */
    run_test("Solve[(Cos[x] Cos[y] - Sin[x] Sin[y])^(-1) - (Cos[y] Sin[x])/(Cos[x] Cos[y] - "
             "Sin[x] Sin[y]) - (Cos[x] Sin[y])/(Cos[x] Cos[y] - Sin[x] Sin[y]) == 0, y]",
             "List[]");

    /* A principal power never equals a value outside its range. */
    run_test("Solve[Sqrt[E^c] == -5, c]", "List[]");
    run_test("Solve[Sqrt[Log[x]] == -2, x]", "List[]");
    run_test("Solve[Sqrt[1 - 4 (1 - E^(-2 c))] == -5, c]", "List[]");

    /* Element conditions are the domain argument when they mean the same. */
    run_same("Solve[E^x == 5 && Element[x, Reals], x]", "Solve[E^x == 5, x, Reals]");
    run_same("Solve[x^2 + 1 == 2 x && Element[x, Reals], x]", "Solve[x^2 + 1 == 2 x, x, Reals]");
    run_same("Solve[x^2 + y^2 == 2 && x == y && Element[{x, y}, Reals], {x, y}]",
             "Solve[{x^2 + y^2 == 2, x == y}, {x, y}, Reals]");
    run_test("Solve[Sqrt[x - 1] == 2 && Element[x, Reals], x]", "List[List[Rule[x, 5]]]");
    run_test("Solve[Log[x] == I Pi && Element[x, Reals], x]", "List[List[Rule[x, -1]]]");
    run_test("Solve[x^(1/3) == -1 && Element[x, Reals], x]", "List[]");

    /* Constraints: scaled bounds, and a list of relations is a conjunction. */
    run_same("Solve[{1 + Factorial[n] == m^2, n > 0, m > 0, n < 30}, {n, m}, Integers]",
             "Solve[1 + Factorial[n] == m^2 && n > 0 && m > 0 && n < 30, {n, m}, Integers]");
    run_same("Solve[3 (1 + Factorial[n]) == 3 m^2 && 3 n > 0 && 3 m > 0 && 3 n < 90, {n, m}, Integers]",
             "Solve[1 + Factorial[n] == m^2 && n > 0 && m > 0 && n < 30, {n, m}, Integers]");
    run_test("Solve[m^2 - Factorial[n] == 1 && n > 0 && m > 0 && n < 30, {n, m}, Integers]",
             "List[List[Rule[n, 4], Rule[m, 5]], List[Rule[n, 5], Rule[m, 11]], "
             "List[Rule[n, 7], Rule[m, 71]]]");
}

/* Issue #163: special functions with a named inverse (expected values are the
 * reference's; Erf[z]^2 == c is the reference's InverseErf[-Sqrt[c]] after
 * InverseErf's odd-symmetry canonicalisation). */
static void test_special_function_inverses(void) {
    run_test("Solve[Erf[z] == c, z]",
             "List[List[Rule[z, InverseErf[c]]]]");
    run_test("Solve[Erfc[z] == c, z]",
             "List[List[Rule[z, InverseErfc[c]]]]");
    run_test("Solve[Erf[2 z + 1] == c, z]",
             "List[List[Rule[z, Times[Rational[1, 2], Plus[-1, InverseErf[c]]]]]]");
    run_test("Solve[Erf[z] == c, z, Reals]",
             "List[List[Rule[z, ConditionalExpression[InverseErf[c], Inequality[-1, Less, c, Less, 1]]]]]");
    run_test("Solve[Erf[z] == 2, z, Reals]",
             "List[]");
    run_test("Solve[InverseErf[z] == c, z]",
             "List[List[Rule[z, Erf[c]]]]");
    run_test("Solve[Erf[z] == Erf[3], z]",
             "List[List[Rule[z, 3]]]");
    run_test("Solve[Erf[z]^2 == c, z]",
             "List[List[Rule[z, Times[-1, InverseErf[Power[c, Rational[1, 2]]]]]], List[Rule[z, InverseErf[Power[c, Rational[1, 2]]]]]]");
    run_test("Solve[GammaRegularized[a, z] == c, z]",
             "List[List[Rule[z, InverseGammaRegularized[a, c]]]]");
    run_test("Solve[BetaRegularized[z, a, b] == c, z]",
             "List[List[Rule[z, InverseBetaRegularized[c, a, b]]]]");
    run_test("Solve[JacobiAmplitude[u, m] == c, u]",
             "List[List[Rule[u, EllipticF[c, m]]]]");
    run_test("Solve[EllipticF[p, m] == c, p]",
             "List[List[Rule[p, JacobiAmplitude[c, m]]]]");
    run_test("Solve[ProductLog[z] == c, z]",
             "List[List[Rule[z, Times[c, Power[E, c]]]]]");
    run_test("Solve[ProductLog[z] == c, z, Reals]",
             "List[List[Rule[z, ConditionalExpression[Times[c, Power[E, c]], GreaterEqual[c, -1]]]]]");
    run_test("Solve[JacobiSN[u, m] == c, u]",
             "List[List[Rule[u, InverseJacobiSN[c, m]]]]");
    run_test("Solve[{Erf[x] == c, y == x}, {x, y}]",
             "List[List[Rule[x, InverseErf[c]], Rule[y, InverseErf[c]]]]");
    run_test("Solve[Gamma[z] == c, z]",
             "Solve[Equal[Gamma[z], c], z]");
}

/* Issue #164: zero products split factor by factor, in one variable and in
 * systems; over the Complexes a transcendental factor gives its principal
 * inverse values (the reference's answers). */
static void test_zero_product_systems(void) {
    /* The reference prints the nonzero roots as +-Sqrt[Pi/2], +-I Sqrt[Pi/2];
     * Mathilda's radical normal form is Sqrt[8 Pi]/4, so compare values. */
    run_test("Simplify[(y /. Solve[{x == 0, y Cos[y^2] == 0}, {x, y}]) - "
             "{0, -Sqrt[Pi/2], -I Sqrt[Pi/2], I Sqrt[Pi/2], Sqrt[Pi/2]}]",
             "List[0, 0, 0, 0, 0]");
    run_test("x /. Solve[{x == 0, y Cos[y^2] == 0}, {x, y}]", "List[0, 0, 0, 0, 0]");
    run_test("Simplify[(y /. Solve[y Cos[y^2] == 0, y]) - "
             "{0, -Sqrt[Pi/2], -I Sqrt[Pi/2], I Sqrt[Pi/2], Sqrt[Pi/2]}]",
             "List[0, 0, 0, 0, 0]");
    run_test("Solve[x Sin[x] == 0, x]",
             "List[List[Rule[x, 0]]]");
    run_test("Solve[{x == y, x Sin[x] == 0}, {x, y}]",
             "List[List[Rule[x, 0], Rule[y, 0]]]");
    run_test("Solve[{x + y == 1, (x - 1) Exp[y] == 0}, {x, y}]",
             "List[List[Rule[x, 1], Rule[y, 0]]]");
    run_test("Solve[(y^2 - 1) Cos[y] == 0, y]",
             "List[List[Rule[y, -1]], List[Rule[y, 1]], List[Rule[y, Times[Rational[-1, 2], Pi]]], List[Rule[y, Times[Rational[1, 2], Pi]]]]");
    run_test("Solve[E^x (x - 1) == 0, x]",
             "List[List[Rule[x, 1]]]");
    run_test("Solve[2^x (x^2 - 1) == 0, x]",
             "List[List[Rule[x, -1]], List[Rule[x, 1]]]");
    run_test("Solve[Log[x] (x - 2) == 0, x]",
             "List[List[Rule[x, 1]], List[Rule[x, 2]]]");
    /* A denominator factor is the rational-function path's: x = 1 is a pole. */
    run_test("Solve[(x^2-1)/(x-1) == 0, x]",
             "List[List[Rule[x, -1]]]");
    /* Over the Reals the non-affine families carry the reference's ranges
     * (C[1] >= 1 for the -Pi/2 branch, C[1] >= 0 for the +Pi/2 branch). */
    run_test("Last /@ (y /. Solve[Cos[y^2] == 0, y, Reals])",
             "List[And[Element[C[1], Integers], GreaterEqual[C[1], 1]], "
             "And[Element[C[1], Integers], GreaterEqual[C[1], 1]], "
             "And[Element[C[1], Integers], GreaterEqual[C[1], 0]], "
             "And[Element[C[1], Integers], GreaterEqual[C[1], 0]]]");
    run_test("Chop[N[(First /@ (y /. Solve[Cos[y^2] == 0, y, Reals])) /. C[1] -> 2] - "
             "N[{-Sqrt[-Pi/2 + 4 Pi], Sqrt[-Pi/2 + 4 Pi], -Sqrt[Pi/2 + 4 Pi], Sqrt[Pi/2 + 4 Pi]}]]",
             "List[0, 0, 0, 0]");
}

/* Issue #165: a factor u^e with a non-rational exponent is zero only
 * conditionally (Re e > 0), and Solve's generic answer drops it, as the
 * reference does; positive rational powers keep their base's roots, and a
 * lone x^a == 0 keeps the inverse-function answer (expected values are the
 * reference's). */
static void test_zero_product_symbolic_powers(void) {
    run_test("Solve[x^a (1 - x)^b (2 - 3 x) == 0, x]",
             "List[List[Rule[x, Rational[2, 3]]]]");
    run_test("Solve[x^a (x - 2) == 0, x]",
             "List[List[Rule[x, 2]]]");
    run_test("Solve[x^a (1 - x)^b == 0, x]",
             "List[]");
    run_test("Solve[x^a (1 - x) == 0, x]",
             "List[List[Rule[x, 1]]]");
    run_test("Solve[x^2 (1 - x)^b (2 - 3 x) == 0, x]",
             "List[List[Rule[x, 0]], List[Rule[x, Rational[2, 3]]]]");
    run_test("Solve[x^Pi (x - 4) == 0, x]",
             "List[List[Rule[x, 4]]]");
    run_test("Solve[x^(-a) (x - 4) == 0, x]",
             "List[List[Rule[x, 4]]]");
    run_test("Solve[x^x (x - 2) == 0, x]",
             "List[List[Rule[x, 2]]]");
    run_test("Solve[x^a (x - 2) (x - 3) == 0, x]",
             "List[List[Rule[x, 2]], List[Rule[x, 3]]]");
    run_test("Solve[(x - 1)^a (x + 1) == 0, x]",
             "List[List[Rule[x, -1]]]");
    run_test("Solve[Sqrt[x] (x - 4) == 0, x]",
             "List[List[Rule[x, 0]], List[Rule[x, 4]]]");
    run_test("Solve[x^(1/3) (x - 2) == 0, x]",
             "List[List[Rule[x, 0]], List[Rule[x, 2]]]");
    run_test("Solve[Sqrt[x - 1] (x - 4) == 0, x]",
             "List[List[Rule[x, 1]], List[Rule[x, 4]]]");
    run_test("Solve[x^a == 0, x]",
             "List[List[Rule[x, Power[0, Power[a, -1]]]]]");
    run_test("Solve[x^a (x - 3) == 0 && x > 0, x]",
             "List[List[Rule[x, 3]]]");
    run_test("Solve[{x^a (2 - 3 x) == 0, y == x}, {x, y}]",
             "List[List[Rule[x, Rational[2, 3]], Rule[y, Rational[2, 3]]]]");
    run_test("Solve[x^(-2) (x - 4) == 0, x]",
             "List[List[Rule[x, 4]]]");
}

/* Issue #162: Solve[eqns, vars, elims] eliminates elims and solves for vars
 * (expected values are the reference's). */
static void test_elimination_form(void) {
    run_test("Solve[{x == t + 1, y == t^2}, y, {t}]",
             "List[List[Rule[y, Power[Plus[-1, x], 2]]]]");
    run_test("Solve[{x == t + 1, y == t^2}, y, t]",
             "List[List[Rule[y, Power[Plus[-1, x], 2]]]]");
    run_test("Solve[{x == s + t, y == s - t, z == s t}, z, {s, t}]",
             "List[List[Rule[z, Times[Rational[1, 4], Plus[Power[x, 2], Times[-1, Power[y, 2]]]]]]]");
    run_test("Solve[{x == 1, y == 2}, y, {t}]",
             "List[]");
    run_test("Solve[{x + y == t, x - y == 1}, {x, y}, t]",
             "List[List[Rule[y, Plus[-1, x]]]]");
    run_test("Solve[{x == Cos[t], y == Sin[t]}, y, {t}]",
             "List[List[Rule[y, Times[-1, Power[Plus[1, Times[-1, Power[x, 2]]], Rational[1, 2]]]]], List[Rule[y, Power[Plus[1, Times[-1, Power[x, 2]]], Rational[1, 2]]]]]");
    run_test("Solve[{a == b + c, b == 2 c}, a, c]",
             "List[List[Rule[a, Times[Rational[3, 2], b]]]]");
    run_test("Solve[{x == t + 1, y == t^2, z == y + t}, {y, z}, {t}]",
             "List[List[Rule[y, Power[Plus[-1, x], 2]], Rule[z, Times[Plus[-1, x], x]]]]");
    run_test("Solve[{x^2 + y^2 == 1, y == t x}, x, {y}]",
             "List[List[Rule[x, Times[-1, Power[Plus[1, Power[t, 2]], Rational[-1, 2]]]]], List[Rule[x, Power[Plus[1, Power[t, 2]], Rational[-1, 2]]]]]");
    run_test("Solve[{x == t + 1, y == t^2}, {x, y}, {t}]",
             "List[List[Rule[y, Power[Plus[-1, x], 2]]]]");
    run_test("Solve[{x == E^t, y == t^2}, y, {t}]",
             "List[List[Rule[y, Power[Log[x], 2]]]]");
    run_test("Solve[{x == t^2 + 1, y == t^4}, y, {t}]",
             "List[List[Rule[y, Power[Plus[-1, x], 2]]]]");
    run_test("Solve[{x + y + z == 1, x - y == t, z == 2 t}, {x, y}, {t, z}]",
             "List[List[Rule[y, Plus[-1, Times[3, x]]]]]");
    run_test("Solve[{x == t + 1}, y, {t}]",
             "List[List[]]");
    run_test("Solve[x == t + 1 && y == t^2, y, t]",
             "List[List[Rule[y, Power[Plus[-1, x], 2]]]]");
    run_test("Solve[{x == Sin[t], y == Cos[t]^2}, y, {t}]",
             "List[List[Rule[y, Plus[1, Times[-1, Power[x, 2]]]]]]");
    run_test("Solve[{x == t + 1, y == t^2}, y, {s}]",
             "List[]");
}

/* Integers: several equations in one variable -- the finite solution set of
 * one supplies the candidates, decided against the rest (the reference's
 * answers). */
static void test_integers_one_var_systems(void) {
    run_test("Solve[{Sin[Pi x] == 0, x^2 == 4}, x, Integers]",
             "List[List[Rule[x, -2]], List[Rule[x, 2]]]");
    run_test("Solve[{Sin[x] == 0, x^2 == 4}, x, Integers]",
             "List[]");
    run_test("Solve[Sin[Pi x] == 0 && x^2 == 4 && x > 0, x, Integers]",
             "List[List[Rule[x, 2]]]");
}

/* The Rationals domain keeps only the provably-rational roots
 * (Integer / BigInt / Rational), mirroring the Integers policy but
 * admitting non-integer rationals. */
static void test_rationals_domain(void) {
    run_test("Solve[x + 1 == 0, x, Rationals]",
             "List[List[Rule[x, -1]]]");
    /* x^2 == 4 → both roots are rational. */
    run_test("Solve[x^2 - 4 == 0, x, Rationals]",
             "List[List[Rule[x, -2]], List[Rule[x, 2]]]");
    /* x^2 == 2 → irrational roots dropped → {}. */
    run_test("Solve[x^2 - 2 == 0, x, Rationals]", "List[]");
    /* Non-integer rational root is kept. */
    run_test("Solve[2 x^2 + 3 x + 1 == 0, x, Rationals]",
             "List[List[Rule[x, -1]], List[Rule[x, Rational[-1, 2]]]]");
}

/* Polynomial in a single transcendental kernel g(x): substitute u=g(x),
 * solve, unwind each root through the inverse peel. */
static void test_poly_in_kernel(void) {
    /* Log[x]^2 - 3 Log[x] + 2 == 0  ->  u=Log[x], u=1,2  ->  x=E, E^2. */
    run_test("Solve[Log[x]^2 - 3 Log[x] + 2 == 0, x]",
             "List[List[Rule[x, E]], List[Rule[x, Power[E, 2]]]]");
    /* Log[x]^3 - 6 Log[x]^2 + 11 Log[x] - 6 == 0  ->  x = E, E^2, E^3. */
    run_test("Solve[Log[x]^3 - 6 Log[x]^2 + 11 Log[x] - 6 == 0, x]",
             "List[List[Rule[x, E]], List[Rule[x, Power[E, 2]]], "
                   "List[Rule[x, Power[E, 3]]]]");
    /* E^x + x == 0 is not a polynomial in one kernel (bare x remains), but it
     * is the Lambert form x + E^x == 0  <=>  x E^-x == -1:  x = -W(1). */
    run_test("Quiet[Solve[E^x + x == 0, x]]",
             "List[List[Rule[x, Times[-1, ProductLog[1]]]]]");
}

/* Domains still outside the recognised set (Algebraics, Booleans,
 * Primes) leave the call unevaluated -- the router declines to
 * dispatch.  This guards against accidentally widening the set. */
static void test_unsupported_domains_unevaluated(void) {
    run_test("Solve[x + 1 == 0, x, Algebraics]",
             "Solve[Equal[Plus[1, x], 0], x, Algebraics]");
}

/* Modulus -> p solves a single-variable polynomial over Z/pZ by residue
 * enumeration; the option must never be silently ignored. */
static void test_modulus_domain(void) {
    /* x^2 = 2 mod 7 -> {3, 4} (3^2=9=2, 4^2=16=2 mod 7). */
    run_test("Solve[x^2 == 2, x, Modulus -> 7]",
             "List[List[Rule[x, 3]], List[Rule[x, 4]]]");
    /* 2 is a non-residue mod 5 -> no solutions. */
    run_test("Solve[x^2 == 2, x, Modulus -> 5]", "List[]");
    /* Linear with a modular inverse: 3 x = 1 mod 7 -> x = 5. */
    run_test("Solve[3 x == 1, x, Modulus -> 7]",
             "List[List[Rule[x, 5]]]");
    /* Irreducible over Q but splits mod 7: x^2+x+1 -> {2, 4}. */
    run_test("Solve[x^2 + x + 1 == 0, x, Modulus -> 7]",
             "List[List[Rule[x, 2]], List[Rule[x, 4]]]");
    /* Refusals stay unevaluated rather than silently ignoring Modulus:
     * non-polynomial equations and a symbolic modulus. */
    run_test("Solve[Sin[x] == 0, x, Modulus -> 7]",
             "Solve[Equal[Sin[x], 0], x, Rule[Modulus, 7]]");
    run_test("Solve[x^2 == 2, x, Modulus -> p]",
             "Solve[Equal[Power[x, 2], 2], x, Rule[Modulus, p]]");

    /* Systems over GF(p): the finite-field Gröbner engine (gbmod.c) solves a
     * prime-modulus system by triangular residue enumeration. */
    run_test("Solve[{x^2 + y^2 == 1, x == y}, {x, y}, Modulus -> 7]",
             "List[List[Rule[x, 2], Rule[y, 2]], List[Rule[x, 5], Rule[y, 5]]]");
    /* Inconsistent modular system -> {}. */
    run_test("Solve[{x + y == 0, x + y == 1}, {x, y}, Modulus -> 5]", "List[]");
    /* A composite modulus is not a field; the system is refused (unevaluated). */
    run_test("Solve[{x^2 + y^2 == 1, x == y}, {x, y}, Modulus -> 6]",
             "Solve[List[Equal[Plus[Power[x, 2], Power[y, 2]], 1], Equal[x, y]], "
             "List[x, y], Rule[Modulus, 6]]");
}

/* VerifySolutions -> True runs a PossibleZeroQ back-substitution filter
 * over the solution set.  Its correctness contract is that it must keep
 * every legitimate solution: verified algebraic roots, symbolically
 * verified parametric solutions, and -- crucially -- undecidable ones
 * (Root[] objects, periodic ConditionalExpression families), which are
 * PossibleZeroQ-unknown and therefore never dropped. */
static void test_verify_solutions(void) {
    /* Ordinary polynomial roots verify and are kept. */
    run_test("Solve[x^2 - 5 x + 6 == 0, x, VerifySolutions -> True]",
             "List[List[Rule[x, 2]], List[Rule[x, 3]]]");
    /* A radical equation whose extraneous root is already dropped by the
     * radical specialist: VerifySolutions keeps the surviving root. */
    run_test("Solve[Sqrt[x + 5] == x - 1, x, VerifySolutions -> True]",
             "List[List[Rule[x, 4]]]");
    /* Undecidable Root[] objects are kept (not dropped as non-zero). */
    run_test("Solve[x^5 - x - 1 == 0, x, VerifySolutions -> True]",
             "List[List[Rule[x, Root[Function[Plus[-1, Times[-1, Slot[1]], "
             "Power[Slot[1], 5]]], 1]]], "
             "List[Rule[x, Root[Function[Plus[-1, Times[-1, Slot[1]], "
             "Power[Slot[1], 5]]], 2]]], "
             "List[Rule[x, Root[Function[Plus[-1, Times[-1, Slot[1]], "
             "Power[Slot[1], 5]]], 3]]], "
             "List[Rule[x, Root[Function[Plus[-1, Times[-1, Slot[1]], "
             "Power[Slot[1], 5]]], 4]]], "
             "List[Rule[x, Root[Function[Plus[-1, Times[-1, Slot[1]], "
             "Power[Slot[1], 5]]], 5]]]]");
}

/* ============================================================ */
/* Linear-system specialist (Solve`SolveLinearSystem) tests.    */
/* ============================================================ */

/* Two integer-coefficient equations in two unknowns; unique solution. */
static void test_linsys_two_eq_two_var_integers(void) {
    run_test("Solve[3 x + 2 y == 11 && x + y == 12, {x, y}]",
             "List[List[Rule[x, -13], Rule[y, 25]]]");
}

/* Symbolic-coefficient 2x2 system.  Mathilda's canonical form may
 * differ from Mathematica's print form, but the values are
 * mathematically identical:
 *   x = (1 - c)/a              <=>  Mathematica: -((-1 + c)/a)
 *   y = (-2 a + b - b c)/(a d) <=>  Mathematica: -((2 a - b + b c)/(a d))  */
static void test_linsys_symbolic_coefficients(void) {
    run_test("Solve[a x + c == 1 && b x - d y == 2, {x, y}]",
             "List[List[Rule[x, Times[Power[a, -1], "
                              "Plus[1, Times[-1, c]]]], "
                       "Rule[y, Times[Power[a, -1], "
                              "Plus[Times[-2, a], b, Times[-1, b, c]], "
                              "Power[d, -1]]]]]");
}

/* Single equation, two-variable list -- underdetermined system.
 * The rightmost variable (y) is the pivot; x is free.
 * Solve::svars warning fires; only the rule for y appears. */
static void test_linsys_underdetermined_emits_svars(void) {
    /* y = 11/2 - 3x/2 = (11 - 3x)/2.  Mathilda's Times canonical:
     *   Rational[1, 2] * Plus[11, -3 x]                                  */
    run_test("Solve[3 x + 2 y == 11, {x, y}]",
             "List[List[Rule[y, Times[Rational[1, 2], "
                              "Plus[11, Times[-3, x]]]]]]");
}

/* Three equations in two unknowns; over-determined inconsistent. */
static void test_linsys_overdetermined_inconsistent(void) {
    run_test("Solve[3 x + 2 y == 11 && x + y == 12 && 3 x + y == 32, {x, y}]",
             "List[]");
}

/* Three equations in two unknowns where the third is implied by the
 * first two -- over-determined but *consistent*.  Result is the same
 * as solving just the first two. */
static void test_linsys_overdetermined_consistent(void) {
    run_test("Solve[3 x + 2 y == 11 && x + y == 12 "
             "      && 4 x + 3 y == 23, {x, y}]",
             "List[List[Rule[x, -13], Rule[y, 25]]]");
}

/* List-form (rather than And-form) input is accepted equally. */
static void test_linsys_list_form_input(void) {
    run_test("Solve[{3 x + 2 y == 11, x + y == 12}, {x, y}]",
             "List[List[Rule[x, -13], Rule[y, 25]]]");
}

/* Three-variable system.  Standard textbook example.
 *    x + y + z = 6
 *    2x - y + z = 3
 *    x + 2y - z = 2     ->   {x, y, z} = {1, 2, 3}                    */
static void test_linsys_three_var(void) {
    run_test("Solve[x + y + z == 6 && 2 x - y + z == 3 "
             "      && x + 2 y - z == 2, {x, y, z}]",
             "List[List[Rule[x, 1], Rule[y, 2], Rule[z, 3]]]");
}

/* Rational-coefficient system. */
static void test_linsys_rational_coefficients(void) {
    /* x/2 + y/3 == 1 && x + y == 5/2
     * From first: 3x + 2y == 6.  Combined with 2x + 2y == 5:
     * x == 1, y == 3/2. */
    run_test("Solve[x/2 + y/3 == 1 && x + y == 5/2, {x, y}]",
             "List[List[Rule[x, 1], Rule[y, Rational[3, 2]]]]");
}

/* Reals domain: pure-real coefficients trivially yield real solutions. */
static void test_linsys_reals_domain(void) {
    run_test("Solve[3 x + 2 y == 11 && x + y == 12, {x, y}, Reals]",
             "List[List[Rule[x, -13], Rule[y, 25]]]");
}

/* Integers domain: unique integer solution survives the filter. */
static void test_linsys_integers_integer_solution(void) {
    run_test("Solve[3 x + 2 y == 11 && x + y == 12, {x, y}, Integers]",
             "List[List[Rule[x, -13], Rule[y, 25]]]");
}

/* Integers domain: rational solution is dropped. */
static void test_linsys_integers_rational_dropped(void) {
    /* 2x + y == 1, x + y == 0  ->  x = 1, y = -1.  Integer, kept. */
    run_test("Solve[2 x + y == 1 && x + y == 0, {x, y}, Integers]",
             "List[List[Rule[x, 1], Rule[y, -1]]]");
    /* 2x + y == 0, 4x + y == 1  ->  x = 1/2, y = -1.  Rational x, dropped. */
    run_test("Solve[2 x + y == 0 && 4 x + y == 1, {x, y}, Integers]",
             "List[]");
}

/* Trivial single Equal expressed via And of one (or via List of one). */
static void test_linsys_single_eq_and_one(void) {
    run_test("Solve[{x + y == 3, x - y == 1}, {x, y}]",
             "List[List[Rule[x, 2], Rule[y, 1]]]");
}

/* Tautological row (0 == 0) inside a conjunction is dropped silently;
 * unique solution is recovered from the remaining equations. */
static void test_linsys_zero_row_consistent(void) {
    run_test("Solve[x + y == 3 && 0 == 0 && x - y == 1, {x, y}]",
             "List[List[Rule[x, 2], Rule[y, 1]]]");
}

/* False conjunct collapses the And to False before the specialist
 * sees the input -- Solve returns {} immediately. */
static void test_linsys_false_conjunct(void) {
    run_test("Solve[x + y == 3 && 1 == 0, {x, y}]",
             "List[]");
}

/* The same, written as a List: a literal True (0 == 0 evaluated away) is an
 * all-zero row and a literal False an inconsistent system.  The List form used
 * to decline the whole system ("not an Equal"). */
static void test_linsys_list_true_false_entries(void) {
    run_test("Solve[{x + y == 3, 0 == 0, x - y == 1}, {x, y}]",
             "List[List[Rule[x, 2], Rule[y, 1]]]");
    run_test("Solve[{x + y == 3, 1 == 0}, {x, y}]", "List[]");
}

/* More than 32 indexed (non-symbol) unknowns: the compound-variable table was
 * a fixed 32 entries, the 33rd unknown stayed unsubstituted, and the
 * symbol-only linear specialist declined the whole system. */
static void test_linsys_many_indexed_unknowns(void) {
    run_test("Module[{s = Solve[Join[Table[c[i] + c[i + 1] == 2 i + 1, {i, 39}], {c[40] == 40}], "
             "Table[c[i], {i, 40}]]}, (Table[c[i], {i, 40}] /. First[s]) === Range[40]]",
             "True");
}

/* Non-affine systems are now dispatched to the nonlinear (0-dimensional
 * polynomial) solver, which returns the exact algebraic solutions. */
static void test_linsys_nonlinear_declined(void) {
    /* x^2 + y == 1, x == y  =>  x^2 + x - 1 == 0  =>  x = (-1 +/- Sqrt[5])/2. */
    run_test("Solve[x^2 + y == 1 && x - y == 0, {x, y}]",
             "List[List[Rule[x, Times[Rational[1, 2], Plus[-1, Times[-1, Power[5, Rational[1, 2]]]]]], Rule[y, Times[Rational[1, 2], Plus[-1, Times[-1, Power[5, Rational[1, 2]]]]]]], List[Rule[x, Times[Rational[1, 2], Plus[-1, Power[5, Rational[1, 2]]]]], Rule[y, Times[Rational[1, 2], Plus[-1, Power[5, Rational[1, 2]]]]]]]");
    /* Cross-term x*y: x y == 1, x + y == 2  =>  x = y = 1 (double root). */
    run_test("Solve[x y == 1 && x + y == 2, {x, y}]",
             "List[List[Rule[x, 1], Rule[y, 1]]]");
}

/* Direct invocation of the qualified builtin Solve`SolveLinearSystem. */
static void test_linsys_qualified_builtin(void) {
    run_test("Solve`SolveLinearSystem[{x + y == 3, x - y == 1}, {x, y}]",
             "List[List[Rule[x, 2], Rule[y, 1]]]");
    run_test("Solve`SolveLinearSystem[{x + y == 0}, {x, y}]",
             "List[List[Rule[y, Times[-1, x]]]]");
}

/* ------------------------------------------------------------------ *
 *  Approximate-number preprocessing.                                  *
 *                                                                    *
 *  An equation containing inexact (Real) numbers is force-rationalised
 *  through src/common.c, dispatched to the exact specialist, and the
 *  bindings are numericalised on the way out so the caller observes
 *  inexact-in / inexact-out semantics (same contract Integrate uses).
 * ------------------------------------------------------------------ */

/* Linear equation with float coefficients: 1.5 x + 3 == 0 -> x == -2.0.
 * Coefficients are rationalised (3/2, 3), solved exactly to -2, then
 * numericalised. */
static void test_approx_linear(void) {
    run_test("Solve[1.5 x + 3 == 0, x]",
             "List[List[Rule[x, -2.0]]]");
}

/* Quadratic with float constant term: x^2 - 2.25 == 0 -> x == ±1.5. */
static void test_approx_quadratic(void) {
    run_test("Solve[x^2 - 2.25 == 0, x]",
             "List[List[Rule[x, -1.5]], List[Rule[x, 1.5]]]");
}

/* Quadratic with all-float coefficients reducing to rational roots:
 * 0.5 x^2 - x - 1.5 == 0  <=>  x^2 - 2 x - 3 == 0  <=>  x ∈ {-1, 3}. */
static void test_approx_quadratic_rational_roots(void) {
    run_test("Solve[0.5 x^2 - x - 1.5 == 0, x]",
             "List[List[Rule[x, -1.0]], List[Rule[x, 3.0]]]");
}

/* Two-variable linear system with float coefficients.  Exercises the
 * linear-system specialist path through the common preprocessor. */
static void test_approx_linsys(void) {
    run_test("Solve[{1.5 x + y == 4.5, x - y == 0.5}, {x, y}]",
             "List[List[Rule[x, 2.0], Rule[y, 1.5]]]");
}

/* #176: an indexed unknown keeps its integer index.  The inexact
 * round trip numericalises the answer; it must do so while f[2] is still
 * its fresh placeholder symbol, or N turns it into f[2.0] on the rule LHS
 * and `f[2] /. sol` silently fails to match. */
static void test_approx_indexed_unknowns_kept(void) {
    run_test("Solve[1.5 f[2] == 3, f[2]]",
             "List[List[Rule[f[2], 2.0]]]");
    assert_eval_eq("{a[1], a[2]} /. Solve[{1.5 a[1] + a[2] == 3, "
                   "a[1] - a[2] == 1}, {a[1], a[2]}]", "{{1.6, 0.6}}", 0);
    assert_eval_eq("Solve[1.5 f[2]^2 == 3, f[2]][[All, 1, 1]]",
                   "{f[2], f[2]}", 0);
    /* a parametric answer keeps the free unknown on the RHS intact */
    assert_eval_eq("FreeQ[Quiet[Solve[{1.5 a[1] + a[2] == 3}, {a[1], a[2]}]], 1.0]",
                   "True", 0);
}

/* Exact integer input must pass straight through the preprocessor with
 * no numericalisation -- common_scan_inexact reports has_inexact ==
 * false, the post-process is skipped, the result stays exact-integer. */
static void test_approx_pure_exact_untouched(void) {
    run_test("Solve[x^2 - 4 == 0, x]",
             "List[List[Rule[x, -2]], List[Rule[x, 2]]]");
}

#ifdef USE_MPFR
/* Precision propagation: pure-MPFR input at 30 decimal digits flows
 * back out at the same 30-digit (≈ 100-bit) precision.  We assert via
 * `Precision[...]` rather than the FullForm of the binding, because
 * the printer collapses trailing zeros on clean-integer-valued MPFR
 * (e.g. `7.0`) so a string match would hide the precision. */
static void test_approx_mpfr_precision_propagation(void) {
    run_test("Precision[(Solve[N[1, 30] x == 7, x][[1]][[1]])[[2]]]",
             "30.0");
}

/* Mixed Real (53 bits) + MPFR (100 bits): the minimum precision wins,
 * so the output is machine precision -- the Real "infects" the answer
 * with its lower precision, matching standard Mathematica semantics. */
static void test_approx_mixed_real_mpfr_picks_min(void) {
    run_test("Precision[(Solve[(0.5 + N[Pi, 30]) x == 1, x][[1]][[1]])[[2]]]",
             "MachinePrecision");
}
#endif

/* {eqn} in one variable is eqn (the list form went to the system dispatch,
 * which has no transcendental solver); several variables keep the system
 * conventions.  An exponential kernel may carry a radical: u = E^(2 c) turns
 * the IVP constant fit below into a radical equation in u. */
static void test_one_element_list_and_radical_kernel(void) {
    assert_eval_eq("Solve[{Log[y] == 3}, y] === Solve[Log[y] == 3, y] === {{y -> E^3}}", "True", 0);
    assert_eval_eq("Solve[{Log[y] == 3}, {y}] === {{y -> E^3}}", "True", 0);
    assert_eval_eq("Head[Quiet[Solve[{x^2 + y == 1}, {x, y}]]]", "Solve", 0);
    assert_eval_eq("Module[{s = Quiet[Solve[-1 + 1/2 E^(-2 c) Sqrt[4 E^(4 c) - 4 E^(2 c) (-1 - E^(2 c))] == 1, c]]}, "
                   "Length[s] >= 1 && AllTrue[s, Chop[N[(-1 + 1/2 E^(-2 c) Sqrt[4 E^(4 c) - 4 E^(2 c) (-1 - E^(2 c))] - 1) "
                   "/. (# /. ConditionalExpression[v_, _] :> v /. C[_] -> 0), 30]] == 0 &]]", "True", 0);
}

/* A square under a unit or rational content over Q(params) is solved as a
 * square (v0.6571): -q^2 went to the quartic formula while q^2 did not, and
 * the residue method then summed at a wrong branch. */
static void test_square_under_content(void) {
    assert_eval_eq("Module[{s = Solve[Expand[-(1 + 2 a w + 3 w^2)^2] == 0, w]}, Length[s] == 4 && "
                   "LeafCount[s] < 150 && AllTrue[w /. s, Expand[1 + 2 a # + 3 #^2] === 0 &]]", "True", 0);
    assert_eval_eq("Length[Solve[Expand[-((b + I c) + 2 a w + (b - I c) w^2)^2/7] == 0, w]]", "4", 0);
    assert_eval_eq("AllTrue[w /. Solve[Expand[-((b + I c) + 2 a w + (b - I c) w^2)^2] == 0, w],"
                   " Expand[Simplify[(b + I c) + 2 a # + (b - I c) #^2]] === 0 &]", "True", 0);
    /* the integral that exposed it */
    assert_eval_eq("Chop[N[(Integrate[1/(a + b Cos[t] + c Sin[t])^2, {t, 0, 2 Pi}, "
                   "Assumptions -> a > Sqrt[b^2 + c^2], Method -> \"Residue\"] - 2 Pi a/(a^2 - b^2 - c^2)^(3/2)) /. "
                   "{a -> 3, b -> 1, c -> 1}]]", "0", 0);
}

/* Issue #161: a solver reads an equation between lists as the equations
 * between their elements -- {a, b} == {c, d} is a == c && b == d, recursively,
 * a non-list member broadcast, lists of unequal length False.  Expected values
 * are the reference kernel's answers. */
static void test_list_equations_thread(void) {
    /* A tautology can be explicit or come from threading a vector equality. */
    assert_eval_eq("Solve[{x^2 - y^2 == 1, x y == 2, True}, {x, y}] === "
                   "Solve[{x^2 - y^2 == 1, x y == 2}, {x, y}]", "True", 0);
    assert_eval_eq("Length[Solve[{x^2 - y^2 == 1, {0, x y - 2} == {0, 0}}, {x, y}]]", "4", 0);
    assert_eval_eq("Solve[{True, Log[y] == 3, True}, y]", "{{y -> E^3}}", 0);
    assert_eval_eq("Solve[{True, True}, x]", "{{}}", 0);
    assert_eval_eq("Solve[{x^2 == 1, False}, x]", "{}", 0);
    run_test("Solve[{x, y} == {2 t + 1, t - 3}, {x, y}]",
             "List[List[Rule[x, Plus[1, Times[2, t]]], Rule[y, Plus[-3, t]]]]");
    run_test("Solve[{x + y, x - y} == {3, 1}, {x, y}]", "List[List[Rule[x, 2], Rule[y, 1]]]");
    /* unequal lengths: never equal */
    run_test("Solve[{x, y} == {1, 2, 3}, {x, y}]", "List[]");
    run_test("Solve[{x, y} == {1, 2, 3} && z == 1, {x, y, z}]", "List[]");
    /* a scalar member is broadcast */
    run_test("Solve[{x, y} == 0, {x, y}]", "List[List[Rule[x, 0], Rule[y, 0]]]");
    run_test("Solve[{x, y} == a, {x, y}]", "List[List[Rule[x, a], Rule[y, a]]]");
    run_test("Solve[{{x, y}, {z, w}} == {1, 2}, {x, y, z, w}]",
             "List[List[Rule[x, 1], Rule[y, 1], Rule[z, 2], Rule[w, 2]]]");
    /* nested lists and matrices */
    run_test("Solve[{{x, y}, {z, w}} == {{1, 2}, {3, 4}}, {x, y, z, w}]",
             "List[List[Rule[x, 1], Rule[y, 2], Rule[z, 3], Rule[w, 4]]]");
    run_test("Solve[{x, {y, z}} == {1, {2, 3}}, {x, y, z}]",
             "List[List[Rule[x, 1], Rule[y, 2], Rule[z, 3]]]");
    /* inside a list of equations, And, Or; a three-member Equal */
    run_test("Solve[{{x, y} == {1, 2}, z == 3}, {x, y, z}]",
             "List[List[Rule[x, 1], Rule[y, 2], Rule[z, 3]]]");
    run_test("Solve[{x, y} == {1, 2} && z == 3, {x, y, z}]",
             "List[List[Rule[x, 1], Rule[y, 2], Rule[z, 3]]]");
    run_test("Solve[{x, y} == {1, 2} || {x, y} == {3, 4}, {x, y}]",
             "List[List[Rule[x, 1], Rule[y, 2]], List[Rule[x, 3], Rule[y, 4]]]");
    run_test("Solve[Equal[{x, y}, {1, 2}, {1, 2}], {x, y}]",
             "List[List[Rule[x, 1], Rule[y, 2]]]");
    /* with a domain */
    run_test("Solve[{x^2, y} == {1, 2}, {x, y}, Reals]",
             "List[List[Rule[x, -1], Rule[y, 2]], List[Rule[x, 1], Rule[y, 2]]]");
    run_test("Solve[{x, y} == {1, 2}, {x, y}, Integers]", "List[List[Rule[x, 1], Rule[y, 2]]]");
    run_test("Solve[{x, y} == {1, 2}, x]", "List[]");
    /* the other readers: Minimize, FindInstance, SolveAlways */
    run_test("Minimize[{x^2 + y^2, {x, y} == {1, 2}}, {x, y}]",
             "List[5, List[Rule[x, 1], Rule[y, 2]]]");
    run_test("FindInstance[{x, y} == {1, 2}, {x, y}]", "List[List[Rule[x, 1], Rule[y, 2]]]");
    run_test("SolveAlways[{a, b} == {x, 0}, x]", "List[]");
    /* Equal itself does not thread */
    run_test("{x, y} == {1, 2}", "Equal[List[x, y], List[1, 2]]");
    run_test("{1, 2} == {1, 2}", "True");
}

/* Principal-branch ranges of the inverses Solve peels: a right side outside
 * the range has no preimage (ProductLog[x] == -2: W_0[-2/E^2] != -2), the
 * ArcTan edges are Re == -Pi/2 with Im < 0 and Re == Pi/2 with Im > 0, and
 * the real range of ProductLog[-1, _] is (-Infinity, -1]. */
static void test_inverse_principal_ranges(void) {
    run_test("Solve[ProductLog[x] == -2, x]", "List[]");
    run_test("Solve[ProductLog[x] == I Pi/2, x]",
             "List[List[Rule[x, Times[Rational[-1, 2], Pi]]]]");
    run_test("Solve[ArcCosh[x] == -1, x]", "List[]");
    run_test("Solve[ArcSinh[x] == I Pi, x]", "List[]");
    run_test("Solve[ArcTan[x] == -Pi/2 + I, x]", "List[]");
    run_test("Solve[ArcTan[x] == -Pi/2 - I, x]",
             "List[List[Rule[x, Times[Complex[0, -1], Coth[1]]]]]");
    run_test("Solve[ArcTan[x] == a, x]",
             "List[List[Rule[x, ConditionalExpression[Tan[a], Or["
             "And[Equal[Re[a], Times[Rational[-1, 2], Pi]], Less[Im[a], 0]], "
             "Inequality[Times[Rational[-1, 2], Pi], Less, Re[a], Less, Times[Rational[1, 2], Pi]], "
             "And[Equal[Re[a], Times[Rational[1, 2], Pi]], Greater[Im[a], 0]]]]]]]");
    run_test("Solve[ProductLog[-1, x] == -1/2, x, Reals]", "List[]");
    run_test("Solve[ProductLog[-1, x] == -2, x, Reals]",
             "List[List[Rule[x, Times[-2, Power[E, -2]]]]]");
    /* The roots kept do satisfy the equation. */
    run_test("PossibleZeroQ[ProductLog[-Pi/2] - I Pi/2]", "True");
    run_test("PossibleZeroQ[ArcTan[-I Coth[1]] + Pi/2 + I]", "True");
}

/* A pole both sides share is not a solution, though lhs - rhs cancels it
 * (solve_canon_keep_poles); nor is a factor's root at another factor's pole. */
static void test_shared_poles_excluded(void) {
    run_test("Solve[x + 1/(x - 1) == 1 + 1/(x - 1), x]", "List[]");
    run_test("Solve[x^2 + 1/(x - 1) == 1 + 1/(x - 1), x]", "List[List[Rule[x, -1]]]");
    run_test("Solve[1/x + x == 1/x, x]", "List[]");
    run_test("Solve[1/x + x == 1/x, x, Reals]", "List[]");
    run_test("Solve[1/x + x == 1/x, x, Integers]", "List[]");
    run_test("Solve[a/x + x == a/x, x]", "List[]");
    run_test("Solve[{1/x + x == 1/x, y == 1}, {x, y}]", "List[]");
    run_test("Solve[1/x + x^2 == 1/x + x && y == x, {x, y}]", "List[List[Rule[x, 1], Rule[y, 1]]]");
    run_test("Solve[x^2 + Log[x - 1] == 1 + Log[x - 1], x]", "List[List[Rule[x, -1]]]");
    run_test("Solve[x^2 + 1/Sqrt[x] == x + 1/Sqrt[x], x]", "List[List[Rule[x, 1]]]");
    run_test("Solve[(x^2 - 1) (1 + 1/(x - 1)) == 0, x]", "List[List[Rule[x, -1]], List[Rule[x, 0]]]");
    /* a pole that is no root changes nothing */
    run_test("Solve[x + 1/(x - a) == 1/(x - a), x]", "List[List[Rule[x, 0]]]");
    run_test("Solve[x^2 + 1/(x - 2) == 1 + 1/(x - 2), x]", "List[List[Rule[x, -1]], List[Rule[x, 1]]]");
}

int main(void) {
    symtab_init();
    core_init();

    printf("Running solve tests...\n");
    TEST(test_linear);
    TEST(test_square_under_content);
    TEST(test_list_equations_thread);
    TEST(test_one_element_list_and_radical_kernel);
    TEST(test_quadratic_real);
    TEST(test_quadratic_complex_and_reals);
    TEST(test_quadratic_content_cancelled);
    TEST(test_inverse_function);
    TEST(test_inverse_function_definition);
    TEST(test_inverse_principal_ranges);
    TEST(test_inverse_trig_coincident_branches);
    TEST(test_multiplicity);
    TEST(test_pre_factored_cubic);
    TEST(test_binomial);
    TEST(test_root_of_unity_odd);
    TEST(test_binomial_positive_constant);
    TEST(test_biquadratic);
    TEST(test_cubic_root_default);
    TEST(test_quintic);
    TEST(test_mixed);
    TEST(test_trivial);
    TEST(test_hidden_zero_leading_coeff);
    TEST(test_hidden_zero_constant);
    TEST(test_polydecomp_canonical);
    TEST(test_trig_pre_pass_sin_plus_cos);
    TEST(test_trig_pre_pass_tan);
    TEST(test_trig_pre_pass_aborts_on_mixed);
    TEST(test_gcd_exponents_three_term);
    TEST(test_gcd_exponents_zero_term);
    TEST(test_gcd_exponents_reals);
    TEST(test_gcd_exponents_integers_empty);
    TEST(test_abs_zero_shortcut);
    TEST(test_non_polynomial);
    TEST(test_inverse_log);
    TEST(test_inverse_exp);
    TEST(test_transcendental_log_exp);
    TEST(test_trig_pair);
    TEST(test_inverse_power_const_base);
    TEST(test_inverse_sin);
    TEST(test_inverse_sin_concrete);
    TEST(test_inverse_tan);
    TEST(test_reals_family_collapse);
    TEST(test_inverse_isolation);
    TEST(test_inverse_log_composite);
    TEST(test_inverse_arcsin);
    TEST(test_inverse_sin_zero);
    TEST(test_inverse_disabled);
    TEST(test_multivariate_one_eq_one_pivot);
    TEST(test_cubic_radical);
    TEST(test_nquadratic_n3);
    TEST(test_rational_parametric);
    TEST(test_rational_one_sided);
    TEST(test_rational_cross_mult);
    TEST(test_rational_extraneous);
    TEST(test_rational_mixed_poly);
    TEST(test_rational_denominator_only);
    TEST(test_rational_quadratic_zero_const);
    TEST(test_rational_sum_of_fractions);
    TEST(test_reals_linear);
    TEST(test_reals_quadratic_discriminant);
    TEST(test_reals_binomial_even);
    TEST(test_reals_binomial_odd);
    TEST(test_reals_nquadratic);
    TEST(test_reals_factored_cubic);
    TEST(test_reals_parametric);
    TEST(test_reals_edge_cases);
    TEST(test_integers_linear);
    TEST(test_integers_quadratic);
    TEST(test_integers_binomial);
    TEST(test_integers_nquadratic);
    TEST(test_integers_factored_cubic);
    TEST(test_integers_irreducible_cubic);
    TEST(test_integers_multiplicity);
    TEST(test_integers_parametric);
    TEST(test_integers_rational);
    TEST(test_integers_edge_cases);
    TEST(test_integers_inverse_families);
    TEST(test_integers_one_var_systems);
    TEST(test_elimination_form);
    TEST(test_zero_product_symbolic_powers);
    TEST(test_zero_product_systems);
    TEST(test_special_function_inverses);
    TEST(test_affine_layer_peeling);
    TEST(test_scoped_compound_unknown);
    TEST(test_family_with_relations);
    TEST(test_canonical_form_groups);
    TEST(test_piecewise_heads);
    TEST(test_shared_poles_excluded);
    TEST(test_reals_parametric_offsets);
    TEST(test_rationals_domain);
    TEST(test_modulus_domain);
    TEST(test_verify_solutions);
    TEST(test_poly_in_kernel);
    TEST(test_unsupported_domains_unevaluated);

    /* Linear-system specialist tests. */
    TEST(test_linsys_two_eq_two_var_integers);
    TEST(test_linsys_symbolic_coefficients);
    TEST(test_linsys_underdetermined_emits_svars);
    TEST(test_linsys_overdetermined_inconsistent);
    TEST(test_linsys_overdetermined_consistent);
    TEST(test_linsys_list_form_input);
    TEST(test_linsys_three_var);
    TEST(test_linsys_rational_coefficients);
    TEST(test_linsys_reals_domain);
    TEST(test_linsys_integers_integer_solution);
    TEST(test_linsys_integers_rational_dropped);
    TEST(test_linsys_single_eq_and_one);
    TEST(test_linsys_zero_row_consistent);
    TEST(test_linsys_false_conjunct);
    TEST(test_linsys_list_true_false_entries);
    TEST(test_linsys_many_indexed_unknowns);
    TEST(test_linsys_nonlinear_declined);
    TEST(test_linsys_qualified_builtin);

    /* Approximate-number preprocessing (common.c). */
    TEST(test_approx_linear);
    TEST(test_approx_quadratic);
    TEST(test_approx_quadratic_rational_roots);
    TEST(test_approx_linsys);
    TEST(test_approx_indexed_unknowns_kept);
    TEST(test_approx_pure_exact_untouched);
#ifdef USE_MPFR
    TEST(test_approx_mpfr_precision_propagation);
    TEST(test_approx_mixed_real_mpfr_picks_min);
#endif

    printf("All solve tests passed!\n");
    return 0;
}
