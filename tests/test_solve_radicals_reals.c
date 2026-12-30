/* test_solve_radicals_reals.c
 *
 * Pinned-FullForm regression for Solve dropping EXTRANEOUS and NON-REAL
 * Root[] solutions.  Two fixes are exercised:
 *
 *   (A) src/solverad.c -- the radical-equation specialist now back-substitutes
 *       each Root[] candidate (N[] residual) instead of accepting it verbatim,
 *       so the branches of x^(1/lcm) that do not satisfy the original Sqrt /
 *       x^(p/q) are rejected in BOTH the Reals and the default Complexes domain.
 *
 *   (B) src/solve.c -- Solve's shared post-dispatch funnel drops any solution
 *       whose bound value is a provably non-real number when the domain is
 *       Reals / Integers / Rationals, covering irreducible polynomials and
 *       polynomial systems that emit complex Root[] objects/tuples.
 *
 * Regression origin: Solve[Sqrt[x] + 3 x^(1/3) == 5, x, Reals] returned three
 * Root[] objects (one real + two complex extraneous); Mathematica returns only
 * the single valid one.  Companion form-invariant coverage lives in the
 * "O-*" rows of tests/solve_corpus.m.
 */

#include <stdio.h>
#include <string.h>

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

/* The reported bug: the cleared resultant is the irreducible cubic
 * x^3 + 6 x^2 + 8625 x - 15625; only its real root (index 1) satisfies the
 * original equation.  Over Reals AND over the default domain, the two complex
 * roots must be gone. */
#define CUBIC_ROOT(k) \
    "Root[Function[Plus[-15625, Times[8625, Slot[1]], " \
    "Times[6, Power[Slot[1], 2]], Power[Slot[1], 3]]], " #k "]"

static void test_reported_cbrt_sqrt_reals(void) {
    run_test("Solve[Sqrt[x] + 3 x^(1/3) == 5, x, Reals]",
             "List[List[Rule[x, " CUBIC_ROOT(1) "]]]");
}

static void test_reported_cbrt_sqrt_default_domain(void) {
    /* Default (Complexes): the extraneous roots fail by NOT SATISFYING the
     * equation (residual O(1)), so Fix A alone must still trim to one. */
    run_test("Solve[Sqrt[x] + 3 x^(1/3) == 5, x]",
             "List[List[Rule[x, " CUBIC_ROOT(1) "]]]");
}

static void test_more_radical_cubics_reals(void) {
    run_test("Solve[Sqrt[x] + x^(1/3) == 3, x, Reals]",
             "List[List[Rule[x, Root[Function[Plus[-729, Times[297, Slot[1]], "
             "Times[-10, Power[Slot[1], 2]], Power[Slot[1], 3]]], 1]]]]");
    run_test("Solve[Sqrt[x] - x^(1/3) == 1, x, Reals]",
             "List[List[Rule[x, Root[Function[Plus[-1, Slot[1], "
             "Times[-10, Power[Slot[1], 2]], Power[Slot[1], 3]]], 1]]]]");
}

/* Irreducible polynomials over Reals: complex Root objects dropped (Fix B). */
static void test_poly_reals_single_real_root(void) {
    run_test("Solve[x^3 + 6 x^2 + 8625 x - 15625 == 0, x, Reals]",
             "List[List[Rule[x, " CUBIC_ROOT(1) "]]]");
    run_test("Solve[x^5 - x - 1 == 0, x, Reals]",
             "List[List[Rule[x, Root[Function[Plus[-1, Times[-1, Slot[1]], "
             "Power[Slot[1], 5]]], 1]]]]");
}

static void test_poly_reals_two_real_roots(void) {
    /* x^6 - x - 1 has exactly two real roots (indices 1 and 2). */
    run_test("Solve[x^6 - x - 1 == 0, x, Reals]",
             "List["
             "List[Rule[x, Root[Function[Plus[-1, Times[-1, Slot[1]], "
             "Power[Slot[1], 6]]], 1]]], "
             "List[Rule[x, Root[Function[Plus[-1, Times[-1, Slot[1]], "
             "Power[Slot[1], 6]]], 2]]]]");
}

/* No regression over the default (Complexes) domain: all roots retained. */
static void test_no_regression_complexes(void) {
    run_test("Solve[x^5 - x - 1 == 0, x]",
             "List["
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

/* Reality filter: real radical values survive, a parametric value survives
 * with its reality condition (Sqrt[a] is real exactly where a >= 0; it was
 * kept unconditionally), and a genuinely-empty real set stays empty. */
static void test_reals_filter_conservative(void) {
    run_test("Solve[x^2 - 2 == 0, x, Reals]",
             "List[List[Rule[x, Times[-1, Power[2, Rational[1, 2]]]]], "
             "List[Rule[x, Power[2, Rational[1, 2]]]]]");
    run_test("Solve[x^2 == a, x, Reals]",
             "List[List[Rule[x, ConditionalExpression[Times[-1, Power[a, Rational[1, 2]]], "
             "GreaterEqual[a, 0]]]], List[Rule[x, ConditionalExpression[Power[a, Rational[1, 2]], "
             "GreaterEqual[a, 0]]]]]");
    run_test("Solve[x^2 + 1 == 0, x, Reals]", "List[]");
}

/* The explicit-number radical path (already correct before the fix) stays
 * correct: extraneous concrete root dropped. */
static void test_explicit_radical_extraneous(void) {
    run_test("Solve[Sqrt[x] == x - 2, x, Reals]", "List[List[Rule[x, 4]]]");
}

/* ------------------------------------------------------------------ *
 *  Rational powers of a negative base, and the real root Surd         *
 * ------------------------------------------------------------------ *
 * x^(p/q) is the PRINCIPAL power in every domain, as in the reference:
 * (-1)^(1/3) == 1/2 + Sqrt[3] I/2, so x^(1/3) == -1 has no solution even
 * over the Reals, whatever the parity of q.  The real root is Surd[x, q]:
 * Surd[x, 3] == -1 has x == -1, and the variables a Surd argument mentions
 * are real.  Expected values are the reference's. */

/* The principal reading of x^(p/q), odd and even q, Reals and default. */
static void test_principal_power_negative_base(void) {
    run_test("{(-1)^(1/3) == -1, Surd[-1, 3] == -1, (-8)^(1/3) == -2, Surd[-8, 3] == -2}",
             "List[False, True, False, True]");
    run_test("Solve[x^(1/3) == -1, x]", "List[]");
    run_test("Solve[x^(1/3) == -1, x, Reals]", "List[]");
    run_test("Solve[x^(1/5) == -2, x, Reals]", "List[]");
    run_test("Solve[(x - 1)^(1/3) == -2, x, Reals]", "List[]");
    run_test("Solve[x^(3/5) == -8, x, Reals]", "List[]");
    run_test("Solve[x^(3/5) == 8, x, Reals]", "List[List[Rule[x, 32]]]");
    run_test("Solve[x^(-1/3) == -2, x, Reals]", "List[]");
    run_test("Solve[x^(2/3) == 4, x, Reals]", "List[List[Rule[x, 8]]]");
    run_test("Solve[x^(1/3) + x == 0, x, Reals]", "List[List[Rule[x, 0]]]");
    run_test("Solve[x^(1/3) == x, x, Reals]", "List[List[Rule[x, 0]], List[Rule[x, 1]]]");
    /* even denominators */
    run_test("Solve[x^(1/2) == -1, x, Reals]", "List[]");
    run_test("Solve[x^(1/4) == 2, x, Reals]", "List[List[Rule[x, 16]]]");
    run_test("Solve[x^(3/4) == 8, x, Reals]", "List[List[Rule[x, 16]]]");
    /* NSolve reads them the same way; Surd is its real root */
    run_test("NSolve[x^(1/3) == -1, x, Reals]", "List[]");
    run_test("NSolve[x^(3/5) == -8, x, Reals]", "List[]");
    run_test("NSolve[Surd[x, 3] == -1, x, Reals]", "List[List[Rule[x, -1.0]]]");
}

/* Solve with Surd: every domain, nested, inverted, several Surds. */
static void test_surd_solve(void) {
    run_test("Solve[Surd[x, 3] == -1, x]", "List[List[Rule[x, -1]]]");
    run_test("Solve[Surd[x, 3] == -1, x, Reals]", "List[List[Rule[x, -1]]]");
    run_test("Solve[Surd[x, 3] == -1, x, Complexes]", "List[List[Rule[x, -1]]]");
    run_test("Solve[Surd[x, 5] == -2, x]", "List[List[Rule[x, -32]]]");
    run_test("Solve[Surd[x - 1, 3] == -2, x, Reals]", "List[List[Rule[x, -7]]]");
    run_test("Solve[Surd[x, 3] == x, x]",
             "List[List[Rule[x, -1]], List[Rule[x, 0]], List[Rule[x, 1]]]");
    run_test("Solve[Surd[x^2, 3] == 4, x]", "List[List[Rule[x, -8]], List[Rule[x, 8]]]");
    /* x = 8 I gives Surd[-64, 3] == -4, but a Surd argument's variable is real */
    run_test("Solve[Surd[x^2, 3] == -4, x]", "List[]");
    run_test("Solve[Surd[x, 3] == I, x]", "List[]");
    run_test("Solve[Surd[x, 3] == Sqrt[2], x]",
             "List[List[Rule[x, Times[2, Power[2, Rational[1, 2]]]]]]");
    run_test("Solve[Surd[x, -3] == -2, x]", "List[List[Rule[x, Rational[-1, 8]]]]");
    run_test("Solve[Surd[Surd[x, 3] + 1, 3] == -1, x]", "List[List[Rule[x, -8]]]");
    run_test("Solve[Surd[x, 3] + Surd[x, 5] == -2, x, Reals]", "List[List[Rule[x, -1]]]");
    /* a variable outside every Surd keeps the Complexes */
    run_test("Solve[Surd[x, 3] == -1 && y^2 == -1, {x, y}]",
             "List[List[Rule[x, -1], Rule[y, Complex[0, -1]]], "
             "List[Rule[x, -1], Rule[y, Complex[0, 1]]]]");
    run_test("Solve[Surd[x, 3] == -2, x, Integers]", "List[List[Rule[x, -8]]]");
    run_test("Solve[Surd[x, 3] == 3/2, x, Integers]", "List[]");
}

/* Even degree: the non-negative root, defined for a non-negative radicand. */
static void test_surd_even_degree(void) {
    run_test("Solve[Surd[x, 2] == -1, x]", "List[]");
    run_test("Solve[Surd[x, 4] == 2, x, Reals]", "List[List[Rule[x, 16]]]");
    run_test("Solve[Surd[x, 4] == -2, x]", "List[]");
    run_test("Solve[Surd[x, 2] == a, x, Reals]",
             "List[List[Rule[x, ConditionalExpression[Power[a, 2], GreaterEqual[a, 0]]]]]");
}

/* Every answer satisfies its equation under the real-root reading; an
 * undecidable parameter leaves the call unevaluated, never a guess. */
static void test_surd_substitution(void) {
    run_test("And @@ ((Surd[x, 3] == x) /. Solve[Surd[x, 3] == x, x])", "True");
    run_test("And @@ ((Surd[x^2, 3] == 4) /. Solve[Surd[x^2, 3] == 4, x])", "True");
    run_test("And @@ ((Surd[x - 1, 3] == -2) /. Solve[Surd[x - 1, 3] == -2, x, Reals])", "True");
    run_test("And @@ ((Surd[x, 3] + Surd[x, 5] == -2) /. "
             "Solve[Surd[x, 3] + Surd[x, 5] == -2, x, Reals])", "True");
    run_test("With[{s = Solve[Surd[x, 3] + x == 1, x, Reals]}, "
             "{Length[s], Abs[N[(Surd[x, 3] + x - 1) /. s[[1]]]] < 10^-12}]",
             "List[1, True]");
    run_test("Solve[Surd[x, 3] == y, x]", "Solve[Equal[Surd[x, 3], y], x]");
}


/* ---- Parametric Solve over the Reals (defint review item W7, campaign F7) ----
 *
 * Over the Reals every parameter is real.  Solve kept non-real parametric
 * roots: Solve[(x - a)^2 + 1 == 0, x, Reals] gave a +- I and
 * Solve[x - I a == 0, x, Reals] gave I a, and Integrate read them as poles
 * in the interval (a false Integrate::idiv on 1/((x - a)^2 + 1)).  Each
 * corpus case {eqs, vars, opts, points} is checked at real parameter points
 * against NSolve on the specialised statement: the values whose condition
 * holds there must be real and must be exactly the real solutions.  Before
 * the fix 8 of the 50 cases passed. */
static const char* const RP_DEFS[] = {
    "rpTol = 10^-6",
    "rpGot[sol_, vars_, pt_] := Module[{out = {}, bad = None}, Do[Module[{v = N[(vars /. r) /. pt]}, Which[!FreeQ[v, Undefined], Null, VectorQ[v, NumericQ], If[Max[Abs[Im[v]]] > rpTol, bad = {\"nonreal\", v}, AppendTo[out, Re[v]]], True, bad = {\"undecided\", (vars /. r) /. pt}]], {r, sol}]; If[bad =!= None, bad, out]]",
    "rpDedup[l_] := DeleteDuplicates[SortBy[l, N], Max[Abs[#1 - #2]] < rpTol &]",
    "rpCheck[{eqs_, vars_, opts_, pts_}] := Module[{sol}, sol = TimeConstrained[Quiet[Solve[eqs, vars, Reals, Sequence @@ opts]], 60, \"TIMEOUT\"]; Which[sol === \"TIMEOUT\", \"TIMEOUT\", !ListQ[sol], \"UNEVAL\", True, Catch[Do[Module[{got = rpGot[sol, vars, pt], tru}, tru = Quiet[NSolve[eqs /. pt, vars, Reals]]; If[!ListQ[tru], Throw[\"BADTRUTH\"]]; tru = If[tru === {}, {}, N[vars /. tru]]; If[tru =!= {} && !MatrixQ[tru, NumericQ], Throw[\"BADTRUTH\"]]; If[!ListQ[got] || (got =!= {} && !MatrixQ[got]), Throw[{\"WRONG\", pt, got}]]; If[Length[rpDedup[got]] =!= Length[rpDedup[tru]] || (got =!= {} && Max[Abs[rpDedup[got] - rpDedup[tru]]] > rpTol), Throw[{\"WRONG\", pt, rpDedup[got], rpDedup[tru]}]]], {pt, pts}]; \"PASS\"]]]",
    "P1 = {{a -> -3}, {a -> -1/2}, {a -> 1/3}, {a -> 5/2}, {a -> 7}}",
    "P2 = {{a -> -3, b -> 2}, {a -> -1/2, b -> -5}, {a -> 1/3, b -> 1/7}, {a -> 5/2, b -> -3/2}, {a -> 7, b -> 9}}",
};

static const char* const RP_CASES[] = {
    "{(x - a)^2 + 1 == 0, {x}, {}, P1}",
    "{x - I a == 0, {x}, {}, P1}",
    "{x == I + a, {x}, {}, P1}",
    "{x^2 + a^2 + 1 == 0, {x}, {}, P1}",
    "{x^2 + x + a^2 + 1 == 0, {x}, {}, P1}",
    "{(x - a)^2 == -b^2 - 1, {x}, {}, P2}",
    "{x == Sqrt[-a^2 - 1], {x}, {}, P1}",
    "{x^2 - 2 a x + a^2 + b^2 == 0, {x}, {}, P2}",
    "{x^2 + Exp[a] == 0, {x}, {}, P1}",
    "{x^4 + a^2 x^2 + 1 == 0, {x}, {}, P1}",
    "{(x - a - I b)(x - a + I b) == 0, {x}, {}, P2}",
    "{x^2 + 1/a^2 == 0, {x}, {}, P1}",
    "{x^2 == a, {x}, {}, P1}",
    "{x^2 + a == 0, {x}, {}, P1}",
    "{x^2 + 2 x + a == 0, {x}, {}, P1}",
    "{x^2 - a x + 1 == 0, {x}, {}, P1}",
    "{x^2 + b x + a == 0, {x}, {}, P2}",
    "{a x^2 + 1 == 0, {x}, {}, P1}",
    "{x^2 == a b, {x}, {}, P2}",
    "{x^2 == a^2 - 1, {x}, {}, P1}",
    "{x^2 == 1 - a^2, {x}, {}, P1}",
    "{x^2 == (a - 1)/(a + 1), {x}, {}, P1}",
    "{x^4 == a, {x}, {}, P1}",
    "{x^6 == a, {x}, {}, P1}",
    "{x^4 - 5 a x^2 + 4 a^2 == 0, {x}, {}, P1}",
    "{x^3 + a x == 0, {x}, {}, P1}",
    "{x == Sqrt[a], {x}, {}, P1}",
    "{x == Sqrt[a - 2] + 1, {x}, {}, P1}",
    "{x == Log[a], {x}, {}, P1}",
    "{Exp[x] == a, {x}, {}, P1}",
    "{x^2 == Abs[a] + 1, {x}, {}, P1}",
    "{x^2 - 2 a x + 2 a^2 - 1 == 0, {x}, {}, P1}",
    "{x^2 == a^2, {x}, {}, P1}",
    "{x^3 == a, {x}, {}, P1}",
    "{x^5 == a + 1, {x}, {}, P1}",
    "{x^2 - 2 a x + a^2 - 1 == 0, {x}, {}, P1}",
    "{a x == 1, {x}, {}, P1}",
    "{x^3 - 3 x + a == 0, {x}, {}, P1}",
    "{x^3 + a x + 1 == 0, {x}, {}, P1}",
    "{x^3 - a x^2 + 1 == 0, {x}, {}, P1}",
    "{{x^2 + y^2 == a, x == y}, {x, y}, {}, P1}",
    "{{x + y == a, x y == 1}, {x, y}, {}, P1}",
    "{{x^2 == a, y == x + 1}, {x, y}, {}, P1}",
    "{x^2 == a && a > 1, {x}, {}, P1}",
    "{(x - a)^2 + 1 == 0 && a > 0, {x}, {}, P1}",
    "{x^2 + 2 x + a == 0 && a < 0, {x}, {}, P1}",
    "{x^2 == a, {x}, {Assumptions -> a > 1}, {{a -> 2}, {a -> 5/2}, {a -> 7}}}",
    "{x^2 + a == 0, {x}, {Assumptions -> a > 0}, {{a -> 1/3}, {a -> 5/2}, {a -> 7}}}",
    "{x^2 + a == 0, {x}, {Assumptions -> a < 0}, {{a -> -1/3}, {a -> -5/2}, {a -> -7}}}",
    "{x^2 - a x + 1 == 0, {x}, {Assumptions -> a > 3}, {{a -> 4}, {a -> 7}}}",
};

static void eval_discard(const char* src) {
    Expr* e = parse_expression(src);
    if (!e) { printf("FAIL: failed to parse: %s\n", src); ASSERT(0); return; }
    Expr* r = evaluate(e);
    expr_free(r);
    expr_free(e);
}

static void test_parametric_reals_corpus(void) {
    for (size_t i = 0; i < sizeof RP_DEFS / sizeof RP_DEFS[0]; i++) eval_discard(RP_DEFS[i]);
    for (size_t i = 0; i < sizeof RP_CASES / sizeof RP_CASES[0]; i++) {
        char buf[1024];
        snprintf(buf, sizeof buf, "rpCheck[%s]", RP_CASES[i]);
        run_test(buf, "\"PASS\"");
    }
}

/* Pinned forms: never real -> {}, real on a region -> the condition, a
 * condition the assumptions imply -> dropped, parameter-only conjuncts -> a
 * condition of every solution. */
static void test_parametric_reals_pinned(void) {
    run_test("Solve[(x - a)^2 + 1 == 0, x, Reals]", "List[]");
    run_test("Solve[x - I a == 0, x, Reals]", "List[]");
    run_test("Solve[x^2 + a^2 + 1 == 0, x, Reals]", "List[]");
    run_test("Solve[x^2 == a, x, Reals]",
             "List[List[Rule[x, ConditionalExpression[Times[-1, Power[a, Rational[1, 2]]], "
             "GreaterEqual[a, 0]]]], List[Rule[x, ConditionalExpression[Power[a, Rational[1, 2]], "
             "GreaterEqual[a, 0]]]]]");
    run_test("Solve[x^2 == a, x, Reals, Assumptions -> a > 1]",
             "List[List[Rule[x, Times[-1, Power[a, Rational[1, 2]]]]], "
             "List[Rule[x, Power[a, Rational[1, 2]]]]]");
    run_test("Assuming[a > 0, Solve[x^2 + a == 0, x, Reals]]", "List[]");
    run_test("Solve[x^2 == a && a > 1, x, Reals]",
             "List[List[Rule[x, ConditionalExpression[Times[-1, Power[a, Rational[1, 2]]], "
             "Greater[a, 1]]]], List[Rule[x, ConditionalExpression[Power[a, Rational[1, 2]], "
             "Greater[a, 1]]]]]");
    run_test("Solve[x^3 == a, x, Reals]", "List[List[Rule[x, Surd[a, 3]]]]");
    run_test("Solve[x^4 == a, x, Reals]",
             "List[List[Rule[x, ConditionalExpression[Times[-1, Power[a, Rational[1, 4]]], "
             "GreaterEqual[a, 0]]]], List[Rule[x, ConditionalExpression[Power[a, Rational[1, 4]], "
             "GreaterEqual[a, 0]]]]]");
    run_test("Solve[Log[x] == a, x, Reals]", "List[List[Rule[x, Power[E, a]]]]");
    run_test("Solve[x^2 == a^2, x, Reals]",
             "List[List[Rule[x, Times[-1, a]]], List[Rule[x, a]]]");
    /* Reduce agrees: a non-real constant is real part == imaginary part == 0 */
    run_test("Reduce[x - I a == 0, x, Reals]", "And[Equal[a, 0], Equal[x, 0]]");
    run_test("Reduce[(x - a - I b) (x - a + I b) == 0, x, Reals]",
             "And[Equal[b, 0], Equal[x, a]]");
    /* the integrals the review found claiming divergence */
    run_test("Integrate[1/((x - a)^2 + 1), {x, 0, 1}, Assumptions -> Element[a, Reals]]",
             "Plus[Times[-1, ArcTan[Plus[-1, a]]], ArcTan[a]]");
    run_test("Integrate[1/((x - a)^2 + 1), {x, 0, 1}, Assumptions -> a > 0]",
             "Plus[Times[-1, ArcTan[Plus[-1, a]]], ArcTan[a]]");
    run_test("With[{r = Integrate[1/(x - I a), {x, -1, 1}, Assumptions -> a > 0]}, "
             "Abs[N[(r - 2 I ArcTan[1/a]) /. a -> 3/2]] < 10^-12]", "True");
    /* a < 0: the antiderivative Log[a + I x] is cut at x = 0.  Newton-Leibniz
     * reads the cut node from each side under the assumptions (v0.7620), so
     * the jump 2 I Pi is kept -- never off by 2 I Pi -- and no message. */
    run_test("Check[Chop[N[(Integrate[1/(x - I a), {x, -1, 1}, Assumptions -> a < 0] /. a -> -1/2)"
             " - NIntegrate[1/(x + I/2), {x, -1, 1}]], 10^-10], msg]", "0");
    /* a real of unknown sign: the side cannot be read; declined quietly */
    run_test("Check[Head[Integrate[1/(x - I a), {x, -1, 1}, Assumptions -> Element[a, Reals]]], msg]",
             "Integrate");
}

int main(void) {
    symtab_init();
    core_init();
    printf("Running solve radicals/reals tests...\n");
    TEST(test_reported_cbrt_sqrt_reals);
    TEST(test_reported_cbrt_sqrt_default_domain);
    TEST(test_more_radical_cubics_reals);
    TEST(test_poly_reals_single_real_root);
    TEST(test_poly_reals_two_real_roots);
    TEST(test_no_regression_complexes);
    TEST(test_reals_filter_conservative);
    TEST(test_explicit_radical_extraneous);
    TEST(test_principal_power_negative_base);
    TEST(test_surd_solve);
    TEST(test_surd_even_degree);
    TEST(test_surd_substitution);
    TEST(test_parametric_reals_pinned);
    TEST(test_parametric_reals_corpus);
    printf("All solve radicals/reals tests passed!\n");
    return 0;
}
