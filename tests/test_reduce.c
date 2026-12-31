/*
 * test_reduce.c
 *
 * Unit + stress tests for `Reduce` (src/solve/reduce.c) and its internal
 * logical normal-form layer (src/solve/reduce_form.{h,c}, reduce_atom.c).
 *
 * Coverage spans the shipped phases 0-5:
 *   0  front-end (arg parsing, True/False short-circuit, bad-variable) + DNF layer
 *   1  complete univariate polynomial equations over Complexes
 *   2  univariate real sign diagram (equations + inequalities over Reals)
 *   3  linear real systems (Fourier-Motzkin)
 *   4  parametric linear systems over Complexes (case analysis)
 *   5  Integers / Rationals
 *
 * The subsystem's cardinal invariant is SOUNDNESS OVER COMPLETENESS: an
 * undecidable sign/ordering, an unsupported construct, or a domain/shape the
 * shipped engines do not cover must leave `Reduce` UNEVALUATED (return itself),
 * never emit a wrong formula.  Whole test groups below (test_*_decline,
 * test_decline_soundness) exist only to pin that invariant.
 *
 * Black-box results are compared against FullForm strings, each captured from
 * the built binary and cross-checked for soundness.  White-box tests drive the
 * DNF layer directly on RAW (parse-only, un-evaluated) input, since the
 * evaluator pre-decides most constant logical combinations before Reduce ever
 * sees them.
 *
 * Three earlier "sound but imperfect" behaviours are now fixed and pinned as
 * regressions: `Reduce[a x == 0, x]` solves (was a decline; test_equations),
 * fully-determined Reals equation systems back-substitute to x == 2 && y == -1
 * (was a 4-bound box; test_linear_systems), and parametric conditions print in
 * minimal solved form a != 1 / a == 1/2 (test_parametric_systems).
 */
#include <stdio.h>
#include <string.h>
#include <stdlib.h>
#include <stdbool.h>
#include <unistd.h>   /* dup, dup2, close, fileno: stderr capture in test_no_ifun_message */

#include "expr.h"
#include "parse.h"
#include "eval.h"
#include "symtab.h"
#include "core.h"
#include "print.h"
#include "reduce_form.h"
#include "test_utils.h"

/* ------------------------------------------------------------------ *
 *  Black-box: parse -> evaluate -> FullForm                           *
 * ------------------------------------------------------------------ */

static void run_test(const char* input, const char* expected) {
    Expr* e = parse_expression(input);
    if (!e) { printf("FAIL: parse: %s\n", input); ASSERT(0); return; }
    Expr* res = evaluate(e);
    char* got = expr_to_string_fullform(res);
    if (strcmp(got, expected) != 0) {
        printf("FAIL: %s\n  expected: %s\n  got:      %s\n", input, expected, got);
        free(got); expr_free(res); expr_free(e); ASSERT(0); return;
    }
    printf("PASS: %s -> %s\n", input, got);
    free(got); expr_free(res); expr_free(e);
}

/* Structural assertions for version-sensitive output (e.g. radical solutions,
 * whose exact FullForm is brittle): check a substring is present / absent. */
static void run_contains(const char* input, const char* needle) {
    Expr* e = parse_expression(input);
    if (!e) { printf("FAIL: parse: %s\n", input); ASSERT(0); return; }
    Expr* res = evaluate(e);
    char* got = expr_to_string_fullform(res);
    if (!strstr(got, needle)) {
        printf("FAIL: %s\n  expected to contain: %s\n  got: %s\n", input, needle, got);
        free(got); expr_free(res); expr_free(e); ASSERT(0); return;
    }
    printf("PASS(contains %s): %s\n", needle, input);
    free(got); expr_free(res); expr_free(e);
}

static void run_not_contains(const char* input, const char* needle) {
    Expr* e = parse_expression(input);
    if (!e) { printf("FAIL: parse: %s\n", input); ASSERT(0); return; }
    Expr* res = evaluate(e);
    char* got = expr_to_string_fullform(res);
    if (strstr(got, needle)) {
        printf("FAIL: %s\n  expected NOT to contain: %s\n  got: %s\n", input, needle, got);
        free(got); expr_free(res); expr_free(e); ASSERT(0); return;
    }
    printf("PASS(not-contains %s): %s\n", needle, input);
    free(got); expr_free(res); expr_free(e);
}

/* ------------------------------------------------------------------ *
 *  Phase 0 - constant / logical folding                              *
 * ------------------------------------------------------------------ */

/* Statements that fully decide collapse to True. */
static void test_decides_true(void) {
    run_test("Reduce[True, x]", "True");
    run_test("Reduce[1 < 2, x]", "True");
    run_test("Reduce[x == x, x]", "True");
    run_test("Reduce[2 <= 2, x]", "True");
    run_test("Reduce[Implies[True, 1 < 2], x]", "True");
    run_test("Reduce[! (3 < 2), x]", "True");
    /* Logical connectives over decidable operands. */
    run_test("Reduce[Xor[True, False], x]", "True");
    run_test("Reduce[Implies[1 < 2, 2 < 3], x]", "True");
    run_test("Reduce[!(3 < 2) && 1 < 2, x]", "True");
    run_test("Reduce[1 < 2 || 3 < 2, x]", "True");
    run_test("Reduce[(1 < 2 && 2 < 3) || 5 < 1, x]", "True");
}

/* Statements that fully decide collapse to False. */
static void test_decides_false(void) {
    run_test("Reduce[False, x]", "False");
    run_test("Reduce[3 < 2, x]", "False");
    run_test("Reduce[2 > 5, x]", "False");
    run_test("Reduce[1 < 2 && 3 < 2, x]", "False");
    run_test("Reduce[Xor[True, True], x]", "False");
    run_test("Reduce[x + 1 == x, x]", "False");
    run_test("Reduce[0 == 1, x]", "False");
}

/* ------------------------------------------------------------------ *
 *  Phase 1 - complete univariate equations over Complexes            *
 * ------------------------------------------------------------------ */

static void test_equations(void) {
    /* Parametric linear: the complete set keeps the degenerate a==0 branch. */
    run_test("Reduce[a x == b, x]",
             "Or[And[Unequal[a, 0], Equal[x, Times[Power[a, -1], b]]], "
             "And[Equal[a, 0], Equal[b, 0]]]");
    run_test("Reduce[a x + b == 0, x]",
             "Or[And[Unequal[a, 0], Equal[x, Times[-1, Power[a, -1], b]]], "
             "And[Equal[a, 0], Equal[b, 0]]]");
    /* a x == 0: the a == 0 branch's residual polynomial vanishes identically
     * (0 == 0, true for all x), so the degenerate branch is simply `a == 0`. */
    run_test("Reduce[a x == 0, x]",
             "Or[And[Unequal[a, 0], Equal[x, 0]], Equal[a, 0]]");
    /* Parametric right-hand side under a numeric-degree quadratic. */
    run_test("Reduce[x^2 == a, x]",
             "Or[Equal[x, Times[-1, Power[a, Rational[1, 2]]]], "
             "Equal[x, Power[a, Rational[1, 2]]]]");
    /* Numeric leading coefficient -> terminal, no case split. */
    run_test("Reduce[2 x == 6, x]", "Equal[x, 3]");
    run_test("Reduce[x/2 == 3, x]", "Equal[x, 6]");
    run_test("Reduce[x - 5 == 0, x]", "Equal[x, 5]");
    run_test("Reduce[x == 2, x]", "Equal[x, 2]");
    run_test("Reduce[x^2 == 4, x]", "Or[Equal[x, -2], Equal[x, 2]]");
    run_test("Reduce[x^2 == 4, x, Complexes]", "Or[Equal[x, -2], Equal[x, 2]]");
    /* A single-element variable list behaves like the bare variable. */
    run_test("Reduce[x^2 == 4, {x}]", "Or[Equal[x, -2], Equal[x, 2]]");
    run_test("Reduce[x^2 - 5 x + 6 == 0, x]", "Or[Equal[x, 2], Equal[x, 3]]");
    run_test("Reduce[(x - 1)(x - 2) == 0, x]", "Or[Equal[x, 1], Equal[x, 2]]");
    /* Default domain is Complexes: complex roots are kept. */
    run_test("Reduce[x^2 == -1, x]",
             "Or[Equal[x, Complex[0, -1]], Equal[x, Complex[0, 1]]]");
    run_test("Reduce[x^2 + 1 == 0, x]",
             "Or[Equal[x, Complex[0, -1]], Equal[x, Complex[0, 1]]]");
    /* Quadratic surd roots. */
    run_test("Reduce[x^2 - 2 == 0, x]",
             "Or[Equal[x, Times[-1, Power[2, Rational[1, 2]]]], "
             "Equal[x, Power[2, Rational[1, 2]]]]");
    /* Cubic: rational-power radical form. */
    run_test("Reduce[x^3 - 1 == 0, x]",
             "Or[Equal[x, 1], Equal[x, Times[-1, Power[-1, Rational[1, 3]]]], "
             "Equal[x, Power[-1, Rational[2, 3]]]]");
    /* Irreducible cubic: Root[] objects (real-first ascending index). */
    run_test("Reduce[x^3 - x - 1 == 0, x]",
             "Or[Equal[x, Root[Function[Plus[-1, Times[-1, Slot[1]], "
             "Power[Slot[1], 3]]], 1]], Equal[x, Root[Function[Plus[-1, "
             "Times[-1, Slot[1]], Power[Slot[1], 3]]], 2]], Equal[x, "
             "Root[Function[Plus[-1, Times[-1, Slot[1]], Power[Slot[1], 3]]], 3]]]");
    /* Roots of unity. */
    run_test("Reduce[x^4 == 1, x]",
             "Or[Equal[x, -1], Equal[x, 1], Equal[x, Complex[0, -1]], "
             "Equal[x, Complex[0, 1]]]");
    run_test("Reduce[x^5 == 1, x]",
             "Or[Equal[x, 1], Equal[x, Times[-1, Power[-1, Rational[1, 5]]]], "
             "Equal[x, Power[-1, Rational[2, 5]]], Equal[x, Times[-1, "
             "Power[-1, Rational[3, 5]]]], Equal[x, Power[-1, Rational[4, 5]]]]");
    /* The flagship 3-level split for a fully parametric quadratic. */
    run_test("Reduce[a x^2 + b x + c == 0, x]",
             "Or[And[Unequal[a, 0], Equal[x, Times[Rational[1, 2], Power[a, -1], "
             "Plus[Times[-1, b], Times[-1, Power[Plus[Power[b, 2], Times[-4, "
             "a, c]], Rational[1, 2]]]]]]], And[Unequal[a, 0], Equal[x, Times[Rational[1, "
             "2], Power[a, -1], Plus[Times[-1, b], Power[Plus[Power[b, 2], "
             "Times[-4, a, c]], Rational[1, 2]]]]]], And[Equal[a, 0], "
             "Unequal[b, 0], Equal[x, Times[-1, Power[b, -1], c]]], "
             "And[Equal[a, 0], Equal[b, 0], Equal[c, 0]]]");
}

/* A Boolean combination of univariate polynomial (in)equations over the
 * Complexes (reduce_cxbool.c): the gcd-free basis of the atoms' squarefree
 * parts, the formula evaluated on each basis element and at a generic point.
 * A generically false formula is a disjunction of x == r in canonical order;
 * a generically true one is the generic set minus the exceptional roots,
 * b_1 b_2 ... != 0.  These declined before. */
static void test_complex_boolean(void) {
    run_test("Reduce[x != 0 && x != 1, x]", "Unequal[Times[Plus[-1, x], x], 0]");
    run_test("Reduce[x != 0 || x == 0, x]", "True");
    run_test("Reduce[x != 0 && x == 0, x]", "False");
    run_test("Reduce[x^2 == 1 && x != 1, x]", "Equal[x, -1]");
    run_test("Reduce[!(x == 0 || x^2 == 4), x]", "Unequal[Times[x, Plus[-4, Power[x, 2]]], 0]");
    run_test("Reduce[Implies[x == 0, x == 1], x]", "Unequal[x, 0]");
    run_test("Reduce[Xor[x == 1, x^2 == 1], x]", "Equal[x, -1]");
    /* a root shared by two atoms splits the basis: x^2 - 1, x^3 - 1 */
    run_test("Reduce[x^2 - 1 != 0 && x^3 - 1 != 0, x]", "Unequal[Times[Plus[-1, x], Plus[1, x], Plus[1, x, Power[x, 2]]], 0]");
    /* the gcd runs over the coefficient field: x^2 + 1 and x - I */
    run_test("Reduce[x^2 + 1 != 0 && x != I, x]", "Unequal[Times[Plus[Complex[0, -1], x], Plus[Complex[0, 1], x]], 0]");
    run_test("Reduce[x^3 != x, x]", "Unequal[Times[x, Plus[-1, Power[x, 2]]], 0]");
    run_test("Reduce[x != 1/2 && x != -3, x]", "Unequal[Times[Plus[3, x], Plus[-1, Times[2, x]]], 0]");
    run_test("Reduce[x == 2 || x == I || x == -1 || x == 1/2, x]", "Or[Equal[x, -1], Equal[x, Complex[0, 1]], Equal[x, Rational[1, 2]], Equal[x, 2]]");
    run_test("Reduce[x^3 == 1 && x != 1, x]", "Or[Equal[x, Times[-1, Power[-1, Rational[1, 3]]]], Equal[x, Power[-1, Rational[2, 3]]]]");
    /* a transcendental coefficient: coprimality certified by a resultant */
    run_test("Reduce[x != 0 && x != E, x]", "Unequal[Times[x, Plus[Times[-1, E], x]], 0]");
    run_test("Reduce[{x != 0, x != 1}, x]", "Unequal[Times[Plus[-1, x], x], 0]");
    /* x-free conjuncts / disjuncts are a parameter condition (x != 0 &&
     * y == 2 was False) */
    run_test("Reduce[x != 0 && x != 1 && y == 2, x]", "And[Equal[y, 2], Unequal[Times[Plus[-1, x], x], 0]]");
    run_test("Reduce[x != 0 || y == 2, x]", "Or[Equal[y, 2], Unequal[x, 0]]");
    run_test("Reduce[{}]", "True");
}

static void test_solve_mixed_list(void) {
    run_test("Solve[{x+y==1,x-y==0,y!=0},{x,y}]",
             "List[List[Rule[x, Rational[1, 2]], Rule[y, Rational[1, 2]]]]");
    run_test("Solve[{x^2==4,x<0},x]", "List[List[Rule[x, -2]]]");
    run_test("Solve[{x<0,x^2==4},x]", "List[List[Rule[x, -2]]]");
    run_test("Solve[{x^2==4,x!=2},x]", "List[List[Rule[x, -2]]]");
    run_test("Solve[{x^2==4,x>3},x]", "List[]");
    run_test("Solve[{x^2==4},x]", "List[List[Rule[x, -2]], List[Rule[x, 2]]]");
    /* Neither an inconsistent list of inequalities nor a nested list is
     * an equation system with side conditions. */
    run_test("Head[Solve[{x<0,x>1},x]]", "Solve");
    run_test("Head[Solve[{{x^2==4,x<0}},x]]", "Solve");
}

/* A parameter atom (free of the variables) in a zero-dimensional conjunct is
 * a condition on the branch, not an equation to solve: handed to Solve it made
 * the system inconsistent, and Reduce answered False. */
static void test_zerodim_parameter_atoms(void) {
    run_test("Reduce[x^2 == 1 && z^2 == 4 && y == 2, {x, z}]", "Or[And[Equal[y, 2], Equal[x, -1], Equal[z, -2]], And[Equal[y, 2], Equal[x, -1], Equal[z, 2]], And[Equal[y, 2], Equal[x, 1], Equal[z, -2]], And[Equal[y, 2], Equal[x, 1], Equal[z, 2]]]");
    /* Solve's generic answer: a parameter disequation holds, an equation fails */
    run_test("Solve[x^2 == 1 && y != 2, x]", "List[List[Rule[x, -1]], List[Rule[x, 1]]]");
    run_test("Solve[x^2 == 1 && y == 2 && x != 1, x]", "List[]");
}

/* Phase-1 soundness boundary: Complexes routes only on a single equation atom;
 * anything else (!=, conjunction/disjunction of equations, transcendental,
 * the a x==0 asymmetry, no-variable form) must NOT invent an answer. */
static void test_equations_decline(void) {
    /* !=  in one variable over Complexes: the complement of the finitely many
     * points of the equation (audit Reduce#1). */
    run_test("Reduce[x != 0, x]", "Unequal[x, 0]");
    run_test("Reduce[x^2 != 4, x]", "Unequal[Plus[-4, Power[x, 2]], 0]");
    /* A nonlinear conjunction / disjunction of equations is a zero-dimensional
     * system: the linear engine declines and reduce_zerodim solves it exactly.
     * (x^2==4 && x^3==8 has the single common root 2; the Or unions its cases.) */
    run_test("Reduce[x^2 == 4 && x^3 == 8, x]", "Equal[x, 2]");
    run_test("Reduce[x^2 == 4 || x == 5, x]",
             "Or[Equal[x, -2], Equal[x, 2], Equal[x, 5]]");
    /* 1-arg form (M1): the variable is inferred, so this is Reduce[x^2==4, {x}]
     * over the default Complexes domain. */
    run_test("Reduce[x^2 == 4]", "Or[Equal[x, -2], Equal[x, 2]]");
    /* A single forward-trig equation is now solved (routed to Solve and rendered
     * as its complete periodic family), not echoed unevaluated. */
    run_contains("Reduce[Sin[x] == 0, x]", "Element[C[1], Integers]");
    run_not_contains("Reduce[Sin[x] == 0, x]", "Sin[x]");
}

/* ------------------------------------------------------------------ *
 *  M1 - domain-symbol detection + inferred variables                  *
 *  (Reduce[expr], Reduce[expr, dom]).  The explicit-var 3-arg form    *
 *  was always correct; these forms used to misparse the domain symbol *
 *  as a variable and so returned unevaluated/wrong.                   *
 * ------------------------------------------------------------------ */

/* Evaluate two inputs and assert they produce identical FullForm. */
static void run_same(const char* a, const char* b) {
    Expr* ea = parse_expression(a); Expr* eb = parse_expression(b);
    if (!ea || !eb) { printf("FAIL: parse: %s / %s\n", a, b); ASSERT(0); return; }
    Expr* ra = evaluate(ea); Expr* rb = evaluate(eb);
    char* ga = expr_to_string_fullform(ra); char* gb = expr_to_string_fullform(rb);
    if (strcmp(ga, gb) != 0) {
        printf("FAIL: %s  !==  %s\n  lhs: %s\n  rhs: %s\n", a, b, ga, gb);
        free(ga); free(gb); expr_free(ra); expr_free(rb); expr_free(ea); expr_free(eb);
        ASSERT(0); return;
    }
    printf("PASS(same): %s === %s -> %s\n", a, b, ga);
    free(ga); free(gb); expr_free(ra); expr_free(rb); expr_free(ea); expr_free(eb);
}

static void test_domain_and_inferred_vars(void) {
    /* 2-arg domain form: the domain symbol in the second slot is the domain,
     * the variables are inferred -- identical to the 3-arg explicit form. */
    run_test("Reduce[x^2 < 1, Reals]", "Inequality[-1, Less, x, Less, 1]");
    run_test("Reduce[x^2 < 1, Integers]", "Equal[x, 0]");
    run_test("Reduce[x^2 == 1, Complexes]", "Or[Equal[x, -1], Equal[x, 1]]");
    run_same("Reduce[x^2 < 1, Reals]", "Reduce[x^2 < 1, {x}, Reals]");
    run_same("Reduce[x^2 < 1, Integers]", "Reduce[x^2 < 1, {x}, Integers]");
    run_same("Reduce[x^2 == 1, Complexes]", "Reduce[x^2 == 1, {x}, Complexes]");

    /* 1-arg form: variables inferred, default domain (Complexes, or Reals when
     * an ordering inequality is present). */
    run_same("Reduce[x^2 < 1]", "Reduce[x^2 < 1, {x}]");
    run_same("Reduce[x^2 == 4]", "Reduce[x^2 == 4, {x}]");

    /* Inferred variables are sorted alphabetically, matching the explicit list. */
    run_same("Reduce[x^2 + y^2 > 4]", "Reduce[x^2 + y^2 > 4, {x, y}]");

    /* D2 (was the headline deficiency): a multivariate emptiness over Reals now
     * decides via the 2-arg domain form exactly as the 3-arg form does. */
    run_test("Reduce[x + y + z == 1 && x >= 0 && y >= 0 && z >= 0 && "
             "x^2 + y^2 + z^2 > 4, Reals]", "False");

    /* Constant statements still short-circuit (no inferable variable). */
    run_test("Reduce[1 > 0, Reals]", "True");
    run_test("Reduce[2 < 1]", "False");

    /* Regression: a non-domain symbol in the second slot is still a VARIABLE,
     * not a domain (unchanged behaviour). */
    run_same("Reduce[x^2 < 1, x]", "Reduce[x^2 < 1, {x}]");
    run_test("Reduce[x^2 < 1, foo]", "Reduce[Less[Power[x, 2], 1], foo]");
}

/* ------------------------------------------------------------------ *
 *  M2 - CAD is preemptible by TimeConstrained (D6)                    *
 *  A hard CAD over Reals used to ignore its TimeConstrained budget    *
 *  (the C loops never polled the abort flag).  Now it yields; the     *
 *  result must be SOUND: $Aborted, or the input left unevaluated --   *
 *  never a wrong answer.  If the polls regress, this test HANGS       *
 *  (caught by the suite timeout).                                     *
 * ------------------------------------------------------------------ */
static void test_timeconstrained_preempt(void) {
    /* A NON-empty high-degree region on the simplex: the SOS stage declines it
     * (it only proves emptiness), so the CAD runs and grinds -- TimeConstrained
     * must preempt it.  The test completing at all proves preemption works (a
     * regressed poll would hang until the suite timeout); and because the region
     * is non-empty, a `False` result would be UNSOUND, so we assert against it. */
    const char* in =
        "TimeConstrained[Reduce[x + y + z == 1 && x >= 0 && y >= 0 && z >= 0 && "
        "x^6 + y^6 + z^6 - x y z < 1/2, Reals], 1]";
    Expr* e = parse_expression(in);
    if (!e) { printf("FAIL: parse: %s\n", in); ASSERT(0); return; }
    Expr* res = evaluate(e);
    char* got = expr_to_string_fullform(res);
    bool ok = (strcmp(got, "False") != 0);   /* non-empty: False would be unsound */
    if (!ok) { printf("FAIL: %s\n  unsound False on a non-empty region\n", in); free(got); expr_free(res); expr_free(e); ASSERT(0); return; }
    printf("PASS: TimeConstrained preempts CAD -> %.24s...\n", got);
    free(got); expr_free(res); expr_free(e);
}

/* ------------------------------------------------------------------ *
 *  D5 - Positivstellensatz / SOS emptiness certificate                *
 *  Proves high-degree constrained regions empty (-> False) where the  *
 *  CAD hits its algebraic-degree wall, via an exact rational SOS       *
 *  certificate.  Needs LAPACK for the numeric guide.                  *
 * ------------------------------------------------------------------ */
static void test_sos_emptiness(void) {
#ifdef USE_LAPACK
    /* #34: x^6+y^6+z^6-xyz >= -8/243 on the simplex (equality at the centroid,
     * an interior zero -> exact SOS with facial reduction). */
    run_test("Reduce[x + y + z == 1 && x >= 0 && y >= 0 && z >= 0 && "
             "x^6 + y^6 + z^6 - x y z < -8/243, Reals]", "False");
    /* #40: xy+yz+zx >= 9xyz on the simplex (interior zero at the centroid). */
    run_test("Reduce[x + y + z == 1 && x > 0 && y > 0 && z > 0 && "
             "x y + x z + y z < 9 x y z, Reals]", "False");
    /* strictly-positive on the simplex: x^2+y^2+z^2 >= 1/3 > 1/4. */
    run_test("Reduce[x + y + z == 1 && x >= 0 && y >= 0 && z >= 0 && "
             "x^2 + y^2 + z^2 < 1/4, Reals]", "False");
    /* SOUNDNESS: a genuinely NON-empty region must NOT be reported False --
     * the certifier declines and the solution set stands. */
    run_not_contains("Reduce[x + y + z == 1 && x >= 0 && y >= 0 && z >= 0 && "
                     "x^2 + y^2 + z^2 > 1/2, Reals]", "False");
#endif
    (void)0;
}

/* ------------------------------------------------------------------ *
 *  Phase 2 - univariate real sign diagram                            *
 * ------------------------------------------------------------------ */

/* Breakpoint-ordering leaks.  The univariate sign diagram declines when the
 * exact oracle cannot order two roots (-Sqrt[a] vs Sqrt[a] for a parameter
 * a), and that decline used to drop every collected root without freeing it
 * (reduce_univar.c collect_breakpoints): x^2 == Pi leaked 6 blocks per call,
 * the composite Sin[x^2] region one set per family member.  The general sign
 * diagram's insertion sort (reduce_realdiag.c sort_dedup_bp) lost the key and
 * duplicated a neighbour on the same decline, and its unrooted-residual probe
 * leaked the machine-real sample at every probe point (x Sin[x] < 1 on a
 * bounded interval).  Each input must hold no memory across repeated
 * evaluation, answer or decline. */
static void test_breakpoint_decline_leak_free(void) {
    assert_eval_leak_free("Reduce[x^2 == Pi, x, Reals]");
    assert_eval_leak_free("Reduce[0 <= Pi k <= 5, k, Reals]");
    assert_eval_leak_free("Reduce[x^2 == a, x, Reals]");
    assert_eval_leak_free("Reduce[x^2 < Pi, x, Reals]");
    assert_eval_leak_free("Reduce[x^2 + a == 0, x, Reals]");
    assert_eval_leak_free("Reduce[x^2 > a, x, Reals]");          /* declines */
    assert_eval_leak_free("Reduce[x^3 - 2 x == 1, x, Reals]");
    assert_eval_leak_free("Reduce[Pi x + E == 0, x]");
    assert_eval_leak_free("Reduce[Sin[x^2] == 0 && 0 <= x <= 5, x, Reals]");
    /* The certified root isolation behind this one fills a bounded cache on
     * its second call (a one-time 168 bytes, none after), so warm it twice. */
    {
        Expr* w = parse_expression("Reduce[x Sin[x] < 1 && -5 < x < 5, x]");
        expr_free(evaluate(w));
        expr_free(w);
    }
    assert_eval_leak_free("Reduce[x Sin[x] < 1 && -5 < x < 5, x]");
    run_test("Reduce[x^2 == Pi, x, Reals]",
             "Or[Equal[x, Times[-1, Power[Pi, Rational[1, 2]]]], Equal[x, Power[Pi, Rational[1, 2]]]]");
    run_test("Reduce[0 <= Pi k <= 5, k, Reals]",
             "Inequality[0, LessEqual, k, LessEqual, Times[5, Power[Pi, -1]]]");
}

static void test_real_inequalities(void) {
    run_test("Reduce[x^2 > 1, x, Reals]",  "Or[Less[x, -1], Greater[x, 1]]");
    run_test("Reduce[x^2 >= 1, x, Reals]", "Or[LessEqual[x, -1], GreaterEqual[x, 1]]");
    run_test("Reduce[x^2 < 1, x, Reals]",  "Inequality[-1, Less, x, Less, 1]");
    run_test("Reduce[x^2 <= 1, x, Reals]", "Inequality[-1, LessEqual, x, LessEqual, 1]");
    /* Cofinite: complement of finitely many points. */
    run_test("Reduce[x^2 != 1, x, Reals]", "And[Unequal[x, -1], Unequal[x, 1]]");
    /* No real breakpoints / degenerate ranges -> the whole line decides. */
    run_test("Reduce[x^2 < 0, x, Reals]", "False");
    run_test("Reduce[x^2 >= 0, x, Reals]", "True");
    run_test("Reduce[x^2 <= 0, x, Reals]", "Equal[x, 0]");
    run_test("Reduce[x^2 + 1 > 0, x, Reals]", "True");
    run_test("Reduce[x^2 + 1 < 0, x, Reals]", "False");
    /* Odd multiplicity: a single sign change. */
    run_test("Reduce[x^3 > 0, x, Reals]", "Greater[x, 0]");
    /* Algebraic (radical) breakpoints, ordered and signed via the qqbar oracle. */
    run_test("Reduce[x^2 - 2 > 0, x, Reals]",
             "Or[Less[x, Times[-1, Power[2, Rational[1, 2]]]], "
             "Greater[x, Power[2, Rational[1, 2]]]]");
    run_test("Reduce[x^3 > 2, x, Reals]",
             "Greater[x, Power[2, Rational[1, 3]]]");
    run_test("Reduce[x^2 < 2, x, Reals]",
             "Inequality[Times[-1, Power[2, Rational[1, 2]]], Less, x, Less, "
             "Power[2, Rational[1, 2]]]");
    /* Multiple simple roots: alternating sign cells. */
    run_test("Reduce[(x - 1)(x - 2)(x - 3) > 0, x, Reals]",
             "Or[Inequality[1, Less, x, Less, 2], Greater[x, 3]]");
    run_test("Reduce[x^2 - 5 x + 6 > 0, x, Reals]",
             "Or[Less[x, 2], Greater[x, 3]]");
    /* Conjunctions of bounds. */
    run_test("Reduce[x > 0 && x < 1, x, Reals]", "Inequality[0, Less, x, Less, 1]");
    run_test("Reduce[x < 1 && x > 0, x, Reals]", "Inequality[0, Less, x, Less, 1]");
    run_test("Reduce[x^2 > 1 && x < 5, x, Reals]",
             "Or[Less[x, -1], Inequality[1, Less, x, Less, 5]]");
    run_test("Reduce[x >= 2 && x >= 5, x, Reals]", "GreaterEqual[x, 5]");
    run_test("Reduce[x^2 > 1 && x^2 < 9, x, Reals]",
             "Or[Inequality[-3, Less, x, Less, -1], Inequality[1, Less, x, Less, 3]]");
    run_test("Reduce[x^2 <= 1 && x >= 0, x, Reals]",
             "Inequality[0, LessEqual, x, LessEqual, 1]");
    run_test("Reduce[x >= 1 && x <= 3, x, Reals]",
             "Inequality[1, LessEqual, x, LessEqual, 3]");
    /* Disjunctions. */
    run_test("Reduce[x^2 > 1 || x < -5, x, Reals]",
             "Or[Less[x, -1], Greater[x, 1]]");
    run_test("Reduce[x^2 <= 1 || x >= 3, x, Reals]",
             "Or[Inequality[-1, LessEqual, x, LessEqual, 1], GreaterEqual[x, 3]]");
    run_test("Reduce[!(x^2 < 1), x, Reals]",
             "Or[LessEqual[x, -1], GreaterEqual[x, 1]]");
    /* Mixed equation + inequality over Reals (works, unlike Complexes). */
    run_test("Reduce[x^2 == 4 && x > 0, x, Reals]", "Equal[x, 2]");
    run_test("Reduce[x^2 == 4 || x == 5, x, Reals]",
             "Or[Equal[x, -2], Equal[x, 2], Equal[x, 5]]");
    /* !=  over Reals is a satisfiable condition, not a decline. */
    run_test("Reduce[x != 0, x, Reals]", "Unequal[x, 0]");
    /* Equations over Reals fall out of the same sign diagram. */
    run_test("Reduce[x^2 == 4, x, Reals]", "Or[Equal[x, -2], Equal[x, 2]]");
    run_test("Reduce[x^2 - 2 == 0, x, Reals]",
             "Or[Equal[x, Times[-1, Power[2, Rational[1, 2]]]], "
             "Equal[x, Power[2, Rational[1, 2]]]]");
}

/* ------------------------------------------------------------------ *
 *  Rational-function inequalities over the Reals: the sign diagram    *
 *  adds the poles (roots of the denominator) as breakpoints and signs *
 *  p/q as sign(p)*sign(q), so clearing the denominator never flips    *
 *  the sense.  Poles are excluded (p/q is undefined there).           *
 * ------------------------------------------------------------------ */

static void test_rational_inequalities(void) {
    /* Explicit-domain forms. */
    run_test("Reduce[1/x < 1, x, Reals]", "Or[Less[x, 0], Greater[x, 1]]");
    run_test("Reduce[7/x < 22, x, Reals]",
             "Or[Less[x, 0], Greater[x, Rational[7, 22]]]");
    /* p/q >= 0 excludes the pole: x > 0, not x >= 0. */
    run_test("Reduce[1/x >= 0, x, Reals]", "Greater[x, 0]");
    /* p/q != 0 still excludes the pole: 1/x != 0 is x != 0. */
    run_test("Reduce[1/x != 0, x, Reals]", "Unequal[x, 0]");
    /* p/q == 0 with a nonzero-constant numerator is unsatisfiable. */
    run_test("Reduce[1/x == 0, x, Reals]", "False");
    /* Two poles from a quadratic denominator. */
    run_test("Reduce[1/(x^2 - 1) < 0, x, Reals]",
             "Inequality[-1, Less, x, Less, 1]");
    /* Denominator with no real root: the pole set is empty. */
    run_test("Reduce[1/(x^2 + 1) < 0, x, Reals]", "False");
    run_test("Reduce[(x - 1)/(x - 2) > 0, x, Reals]",
             "Or[Less[x, 1], Greater[x, 2]]");
    /* The reported case: a chained rational inequality with no explicit
     * domain defaults to the Reals and is fully solved. */
    run_test("Reduce[-5 < 3 x + 7/x <= 22, x]",
             "Inequality[Rational[1, 3], LessEqual, x, LessEqual, 7]");
}

/* ------------------------------------------------------------------ *
 *  Phase 3 - multivariate linear systems over Reals (Fourier-Motzkin)*
 * ------------------------------------------------------------------ */

static void test_linear_systems(void) {
    /* The plan's flagship: a triangular description of the feasible region. */
    run_test("Reduce[x + y < 1 && x > 0 && y > 0, {x, y}, Reals]",
             "And[Inequality[0, Less, x, Less, 1], "
             "Inequality[0, Less, y, Less, Plus[1, Times[-1, x]]]]");
    /* Infeasible system -> False. */
    run_test("Reduce[x > 1 && x < 0 && y > 0, {x, y}, Reals]", "False");
    /* An equation is re-detected as `==` in the triangular output; a variable
     * pinned to a range stays symbolic (y == 1 - x, x not determined). */
    run_test("Reduce[x + y == 1 && x > 0, {x, y}, Reals]",
             "And[Greater[x, 0], Equal[y, Plus[1, Times[-1, x]]]]");
    /* A fully-determined equation system back-substitutes the pinned variable:
     * x == 2 propagates into y == 1 - x, giving y == -1 (not a 4-bound box). */
    run_test("Reduce[x + y == 1 && x - y == 3, {x, y}, Reals]",
             "And[Equal[x, 2], Equal[y, -1]]");
    /* Rational bound coefficients. */
    run_test("Reduce[2 x + 3 y <= 6 && x >= 0 && y >= 0, {x, y}, Reals]",
             "And[Inequality[0, LessEqual, x, LessEqual, 3], "
             "Inequality[0, LessEqual, y, LessEqual, Plus[2, Times[Rational[-2, 3], x]]]]");
    run_test("Reduce[2 x + 3 y <= 6 && x >= 0, {x, y}, Reals]",
             "And[GreaterEqual[x, 0], LessEqual[y, Plus[2, Times[Rational[-2, 3], x]]]]");
    /* A free variable is simply omitted. */
    run_test("Reduce[x > 0, {x, y}, Reals]", "Greater[x, 0]");
    /* Disjunction: each conjunct solved and OR-ed. */
    run_test("Reduce[x < 0 || x > 1, {x, y}, Reals]",
             "Or[Less[x, 0], Greater[x, 1]]");
}

/* ------------------------------------------------------------------ *
 *  Phase 4 - parametric linear systems over Complexes                *
 * ------------------------------------------------------------------ */

static void test_parametric_systems(void) {
    /* Numeric determined system. */
    run_test("Reduce[x + y == 3 && x - y == 1, {x, y}]",
             "And[Equal[y, 1], Equal[x, 2]]");
    /* Underdetermined: a variable stays free. */
    run_test("Reduce[x + y == 1, {x, y}]", "Equal[x, Plus[1, Times[-1, y]]]");
    /* Parametric square system: genericity condition + Cramer solution.  The
     * condition prints in minimal solved form `a != 1` (not `1 - a != 0`). */
    run_test("Reduce[a x + y == 1 && x + y == 0, {x, y}]",
             "And[Unequal[a, 1], Equal[x, Power[Plus[-1, a], -1]], "
             "Equal[y, Times[-1, Power[Plus[-1, a], -1]]]]");
    /* Overdetermined: a consistency condition on the parameter, minimal form
     * `a == 1/2` (not `-1 + 2 a == 0`). */
    run_test("Reduce[a x == 1 && x == 2, {x}]",
             "And[Equal[a, Rational[1, 2]], Equal[x, 2]]");
    run_test("Reduce[a x == 1 && x == 2, x]",
             "And[Equal[a, Rational[1, 2]], Equal[x, 2]]");
    /* Three variables. */
    run_test("Reduce[x + y + z == 6 && x - y == 0 && z == 2, {x, y, z}]",
             "And[Equal[z, 2], Equal[y, 2], Equal[x, 2]]");
}

/* Phase-4 boundary and beyond: a linear system is grafted by the linear engine;
 * a ZERO-DIMENSIONAL nonlinear system is solved exactly by reduce_zerodim; only
 * a genuinely POSITIVE-dimensional system (fewer independent equations than
 * variables) still declines. */
static void test_parametric_systems_decline(void) {
    /* Zero-dimensional: x+y==3, xy==1 -> the two roots (3 +- Sqrt[5])/2. */
    run_contains("Reduce[x y == 1 && x + y == 3, {x, y}]", "Power[5, Rational[1, 2]]");
    /* Zero-dimensional: x==0 then y^2==1 -> the two points (0, -+1). */
    run_test("Reduce[x^2 + y^2 == 1 && x == 0, {x, y}]",
             "Or[And[Equal[x, 0], Equal[y, -1]], And[Equal[x, 0], Equal[y, 1]]]");
    /* A single non-linear equation in two variables is positive-dimensional
     * (a curve): the trailing variable is solved for, the leading one is a
     * parameter (rfb_trailing_vars), as the reference writes it. */
    run_test("Reduce[x^2 + y^2 == 1, {x, y}] === (y == -Sqrt[1 - x^2] || y == Sqrt[1 - x^2])", "True");
}

/* ------------------------------------------------------------------ *
 *  Phase 5 - Integers / Rationals                                    *
 * ------------------------------------------------------------------ */

static void test_integer_domain(void) {
    /* Equation -> finite solution set. */
    run_test("Reduce[x^2 == 4, x, Integers]", "Or[Equal[x, -2], Equal[x, 2]]");
    run_test("Reduce[x^2 == 2, x, Integers]", "False");
    run_test("Reduce[2 x == 5, x, Integers]", "False");
    run_test("Reduce[2 x + 1 == 5, x, Integers]", "Equal[x, 2]");
    run_test("Reduce[2 x == 4, x, Integers]", "Equal[x, 2]");
    /* Bounded inequality -> integer enumeration (Solve declines, we fall back). */
    run_test("Reduce[0 <= x <= 5, x, Integers]",
             "Or[Equal[x, 0], Equal[x, 1], Equal[x, 2], Equal[x, 3], "
             "Equal[x, 4], Equal[x, 5]]");
    run_test("Reduce[x^2 <= 4, x, Integers]",
             "Or[Equal[x, -2], Equal[x, -1], Equal[x, 0], Equal[x, 1], Equal[x, 2]]");
    run_test("Reduce[x^2 < 5 && x > -3, x, Integers]",
             "Or[Equal[x, -2], Equal[x, -1], Equal[x, 0], Equal[x, 1], Equal[x, 2]]");
    run_test("Reduce[x >= 1 && x <= 3, x, Integers]",
             "Or[Equal[x, 1], Equal[x, 2], Equal[x, 3]]");
    run_test("Reduce[x^2 < 10 && x > 0, x, Integers]",
             "Or[Equal[x, 1], Equal[x, 2], Equal[x, 3]]");
    run_test("Reduce[1 <= x <= 3, x, Integers]",
             "Or[Equal[x, 1], Equal[x, 2], Equal[x, 3]]");
    /* Unbounded inequalities -> one-sided rays (a satisfied tail beyond the
     * extreme root emits x<=k / x>=k rather than declining). */
    run_test("Reduce[x > 0, x, Integers]", "GreaterEqual[x, 1]");
    run_test("Reduce[x < 5, x, Integers]", "LessEqual[x, 4]");
    run_test("Reduce[x^2 > 1, x, Integers]",
             "Or[LessEqual[x, -2], GreaterEqual[x, 2]]");
    /* Bounded system with an equation. */
    run_test("Reduce[x + y == 5 && x > 0 && y > 0, {x, y}, Integers]",
             "Or[And[Equal[x, 1], Equal[y, 4]], And[Equal[x, 2], Equal[y, 3]], "
             "And[Equal[x, 3], Equal[y, 2]], And[Equal[x, 4], Equal[y, 1]]]");
    /* Parametric linear Diophantine -> a C[k] family with an Element condition. */
    run_test("Reduce[x + y == 3, {x, y}, Integers]",
             "And[Element[C[1], Integers], Equal[x, C[1]], "
             "Equal[y, Plus[3, Times[-1, C[1]]]]]");
    run_test("Reduce[2 x + 3 y == 1, {x, y}, Integers]",
             "And[Element[C[1], Integers], Equal[x, Plus[-1, Times[3, C[1]]]], "
             "Equal[y, Plus[1, Times[-2, C[1]]]]]");
}

static void test_rational_domain(void) {
    run_test("Reduce[x^2 == 4, x, Rationals]", "Or[Equal[x, -2], Equal[x, 2]]");
    run_test("Reduce[x^2 == 2, x, Rationals]", "False");
}

/* ------------------------------------------------------------------ *
 *  Domain defaulting: an ordering inequality (< <= > >=) with no      *
 *  explicit domain is solved over the Reals, since ordering is        *
 *  undefined over the default Complexes (matches Mathematica).        *
 *  Equations and Unequal (!=) stay on the Complexes default.          *
 * ------------------------------------------------------------------ */

static void test_inequality_defaults_reals(void) {
    /* Bare univariate inequalities -> same result as the explicit ,Reals form. */
    run_test("Reduce[x > 0, x]", "Greater[x, 0]");
    run_test("Reduce[x^2 > 1, x]", "Or[Less[x, -1], Greater[x, 1]]");
    run_test("Reduce[-5 < 3 x + 7 <= 22, x]",
             "Inequality[-4, Less, x, LessEqual, 5]");
    /* Mixed equation + inequality: the inequality still triggers the Reals
     * default, so this solves rather than declining. */
    run_test("Reduce[x^2 == 4 && x > 0, x]", "Equal[x, 2]");
    /* Multivariate real system, no domain -> CAD/Fourier-Motzkin over Reals. */
    run_test("Reduce[x > 1 && x < 0 && y > 0, {x, y}]", "False");
    /* An equation alone keeps the Complexes default (no over-broadening). */
    run_test("Reduce[x^2 == 4, x]", "Or[Equal[x, -2], Equal[x, 2]]");
    /* Unequal (!=) is meaningful over Complexes, so it does NOT force Reals:
     * this stays on the Complexes path (the complement of x == 1). */
    run_test("Reduce[x != 1, x]", "Unequal[Plus[-1, x], 0]");
}

/* ------------------------------------------------------------------ *
 *  Soundness net: inputs the shipped engines do NOT cover must leave *
 *  Reduce unevaluated -- never a wrong (or guessed) formula.         *
 * ------------------------------------------------------------------ */

/* Element conditions naming every variable are the domain argument when the
 * two mean the same (solve_canon_element_domain); otherwise an inequality
 * compares real quantities, and a Complexes disjunction of points is filtered
 * by reality. */
static void test_element_domain(void) {
    run_same("Reduce[3 + 2 x > 5 && Element[x, Reals], x]", "Reduce[3 + 2 x > 5, x, Reals]");
    run_same("Reduce[x^3 - x >= 0 && Element[x, Reals], x]", "Reduce[x^3 - x >= 0, x, Reals]");
    run_same("Reduce[(1 + Erf[x])/2 < 3/4 && Element[x, Reals], x]",
             "Reduce[(1 + Erf[x])/2 < 3/4, x, Reals]");
    run_same("Reduce[x^2 - 5 x + 6 == 0 && Element[x, Reals], x]",
             "Reduce[x^2 - 5 x + 6 == 0, x, Reals]");
    run_same("Reduce[Log[x] < 1 && Element[x, Reals], x]", "Reduce[Log[x] < 1, x, Reals]");
    run_same("Reduce[Sqrt[x] > x - 2 && Element[x, Reals], x]",
             "Reduce[Sqrt[x] > x - 2, x, Reals]");
    run_test("Reduce[(Log[x] - 1)/2 == 1 && Element[x, Reals], x]", "Equal[x, Power[E, 3]]");
    run_test("Reduce[Sqrt[x + 5] == x - 1 && Element[x, Reals], x]", "Equal[x, 4]");
    run_test("Reduce[Log[x] < 1 && Element[x, Reals], x]", "Inequality[0, Less, x, Less, E]");
    /* Abs is real at complex arguments: no inequality shortcut (over the
     * Reals domain Sqrt[x] would have to be real, dropping x < -1). */
    run_test("Reduce[Abs[Sqrt[x]] > 1 && Element[x, Reals], x]",
             "Reduce[And[Greater[Power[Abs[x], Rational[1, 2]], 1], Element[x, Reals]], x]");
}

static void test_decline_soundness(void) {
    /* Unsupported / unknown domains. */
    run_test("Reduce[x^2 == 4, x, Booleans]",
             "Reduce[Equal[Power[x, 2], 4], x, Booleans]");
    run_test("Reduce[x^2 == 4, x, GaussianIntegers]",
             "Reduce[Equal[Power[x, 2], 4], x, GaussianIntegers]");
    /* An Element condition naming every variable is the domain argument
     * (solve_canon_element_domain). */
    run_test("Reduce[Element[x, Integers] && x^2 < 5, x]",
             "Or[Equal[x, -2], Equal[x, -1], Equal[x, 0], Equal[x, 1], Equal[x, 2]]");
    /* (Multivariate nonlinear over Reals and parametric-linear real systems are
     * now solved by the CAD engine -- see test_cad_real.) */
    /* Free parameter in a univariate real equation: the leading-coefficient
     * and discriminant case split (reduce_realparam.c).  a == 0 leaves
     * -1 == 0, so no branch; D = 4 a > 0 gives the two roots. */
    run_test("Reduce[a x^2 == 1, x, Reals]",
             "And[Greater[a, 0], Or[Equal[x, Times[-1, Power[a, Rational[-1, 2]]]], "
             "Equal[x, Power[a, Rational[-1, 2]]]]]");
    /* Invalid variable specification -> Reduce::ivar (stderr) + unevaluated. */
    run_test("Reduce[x == 1, 5]", "Reduce[Equal[x, 1], 5]");
    run_test("Reduce[x == 1, {}]", "Reduce[Equal[x, 1], List[]]");
}

/* ------------------------------------------------------------------ *
 *  White-box: drive the DNF layer on raw (un-evaluated) input         *
 * ------------------------------------------------------------------ */

/* Parse `input` WITHOUT evaluating, normalise to DNF over variable x, simplify,
 * emit, and compare the FullForm against `expected`. */
static void wb_test(const char* input, const char* expected) {
    Expr* e  = parse_expression(input);
    Expr* vx = parse_expression("x");   /* interned symbol x */
    ASSERT(e && vx);
    Expr* vars[1] = { vx };

    bool ok = true;
    RForm* f = reduce_form_from_expr(e, vars, 1, &ok);
    ASSERT(ok);
    rform_simplify(f, vars, 1);
    Expr* out = rform_to_expr(f, vars, 1);
    char* got = expr_to_string_fullform(out);
    if (strcmp(got, expected) != 0) {
        printf("WB FAIL: %s\n  expected: %s\n  got:      %s\n", input, expected, got);
        free(got); expr_free(out); rform_free(f); expr_free(e); expr_free(vx);
        ASSERT(0); return;
    }
    printf("WB PASS: %s -> %s\n", input, got);
    free(got); expr_free(out); rform_free(f); expr_free(e); expr_free(vx);
}

/* Constant atoms are decided; >/>= are canonicalised to </<=. */
static void test_wb_constant_atoms(void) {
    wb_test("3 < 2", "False");
    wb_test("5 > 2", "True");
    wb_test("2 <= 2", "True");
    wb_test("3 != 3", "False");
}

/* And/Or fold constants correctly around a symbolic atom. */
static void test_wb_logic_fold(void) {
    wb_test("3 < 2 || 5 > 2", "True");        /* False v True  = True  */
    wb_test("1 < 2 && 3 < 2", "False");       /* True  ^ False = False */
    /* A true constant conjunct drops, leaving the symbolic atom. */
    wb_test("5 > 2 && x^2 == 4", "Equal[Plus[-4, Power[x, 2]], 0]");
    /* A false constant conjunct kills the whole conjunction. */
    wb_test("3 < 2 && x^2 == 4", "False");
}

/* Assert that the DNF layer rejects an unsupported construct (ok == false),
 * the *ok=false path the front-end turns into an unevaluated Reduce[...]. */
static void wb_unsupported(const char* input) {
    Expr* e  = parse_expression(input);
    Expr* vx = parse_expression("x");
    ASSERT(e && vx);
    Expr* vars[1] = { vx };
    bool ok = true;
    RForm* f = reduce_form_from_expr(e, vars, 1, &ok);
    if (ok) {
        printf("WB FAIL: %s\n  expected: ok=false (unsupported)\n  got:      ok=true\n",
               input);
        if (f) rform_free(f); expr_free(e); expr_free(vx); ASSERT(0); return;
    }
    printf("WB PASS: %s -> ok=false (unsupported)\n", input);
    if (f) rform_free(f); expr_free(e); expr_free(vx);
}

/* A single symbolic atom canonicalises to `poly REL 0`.  >/>= are flipped to
 * </<= by swapping operands; equations clear a fully-cancelled denominator. */
static void test_wb_atom_emit(void) {
    wb_test("x^2 == 4", "Equal[Plus[-4, Power[x, 2]], 0]");
    wb_test("x != 1", "Unequal[Plus[-1, x], 0]");
    wb_test("x > 1", "Less[Plus[1, Times[-1, x]], 0]");
    wb_test("x >= 1", "LessEqual[Plus[1, Times[-1, x]], 0]");
    /* Swapped-sides equation. */
    wb_test("4 == x^2", "Equal[Plus[4, Times[-1, Power[x, 2]]], 0]");
    wb_test("2 - x == 0", "Equal[Plus[2, Times[-1, x]], 0]");
    wb_test("-x + 3 > 0", "Less[Plus[-3, x], 0]");
    /* Denominator clearing is sound for an equation: 1/x == 0 -> 1 == 0. */
    wb_test("1/x == 0", "False");
}

/* Higher-level logical connectives expand into the DNF of relational atoms:
 * Implies -> De Morgan, Xor -> distribution, chained Inequality splits, Not
 * pushes through And/Or/atoms. */
static void test_wb_logic_expand(void) {
    wb_test("Implies[x^2 == 1, x == 1]",
            "Or[Unequal[Plus[-1, Power[x, 2]], 0], Equal[Plus[-1, x], 0]]");
    wb_test("Xor[x == 1, x == 2]",
            "Or[And[Equal[Plus[-1, x], 0], Unequal[Plus[-2, x], 0]], "
            "And[Unequal[Plus[-1, x], 0], Equal[Plus[-2, x], 0]]]");
    /* A chained Inequality splits into a conjunction of two atoms. */
    wb_test("1 < x < 3",
            "And[Less[Plus[1, Times[-1, x]], 0], Less[Plus[-3, x], 0]]");
    /* Not of an equation atom. */
    wb_test("!(x^2 == 4)", "Unequal[Plus[-4, Power[x, 2]], 0]");
    /* De Morgan over a conjunction / disjunction. */
    wb_test("!(x == 1 && x == 2)",
            "Or[Unequal[Plus[-1, x], 0], Unequal[Plus[-2, x], 0]]");
    wb_test("!(x == 1 || x == 2)",
            "And[Unequal[Plus[-1, x], 0], Unequal[Plus[-2, x], 0]]");
}

/* Constructs the DNF layer does not support -> ok=false (Reduce stays
 * unevaluated).  Negating an Element predicate is one such case. */
static void test_wb_unsupported(void) {
    wb_unsupported("Not[Element[x, Integers]]");
}

/* ------------------------------------------------------------------ *
 *  Phase 6: multivariate nonlinear inequalities over the reals (CAD)  *
 * ------------------------------------------------------------------ */

/* The exact FullForm strings below are pinned from the built binary -- they are
 * a correct, complete description of each solution set (verified semantically by
 * the corpus sample-point oracle), NOT necessarily Mathematica's cosmetic form
 * (radicals stay in Solve's `(1/2) Sqrt[4 - 4 x^2]` shape).  The boundary-merge
 * pass fuses a closed region's limit sections into the adjacent sector, so a
 * non-strict region closes its x-range (`-1 <= x <= 1`) instead of listing the
 * boundary points separately. */
static void test_cad_real(void) {
    /* Unsatisfiable / universal statements collapse to False / True. */
    run_test("Reduce[x^2 + y^2 < 0, {x, y}, Reals]", "False");
    run_test("Reduce[x^2 + y^2 >= 0, {x, y}, Reals]", "True");

    /* Product of two lines: the two open quadrant-like sectors. */
    run_test("Reduce[x y > 0, {x, y}, Reals]",
             "Or[And[Less[x, 0], Less[y, 0]], And[Greater[x, 0], Greater[y, 0]]]");

    /* Closed unit disk: the boundary sections x == +/-1 merge into the sector,
     * closing the x-range to -1 <= x <= 1. */
    run_test("Reduce[x^2 + y^2 <= 1, {x, y}, Reals]",
             "And[Inequality[-1, LessEqual, x, LessEqual, 1], "
             "Inequality[Times[-1, Power[Plus[1, Times[-1, Power[x, 2]]], Rational[1, 2]]], "
             "LessEqual, y, LessEqual, "
             "Power[Plus[1, Times[-1, Power[x, 2]]], Rational[1, 2]]]]");

    /* Closed unit circle (the curve): the two symbolic arcs, x-range closed. */
    run_test("Reduce[x^2 + y^2 == 1, {x, y}, Reals]",
             "And[Inequality[-1, LessEqual, x, LessEqual, 1], "
             "Or[Equal[y, Times[-1, Power[Plus[1, Times[-1, Power[x, 2]]], Rational[1, 2]]]], "
             "Equal[y, Power[Plus[1, Times[-1, Power[x, 2]]], Rational[1, 2]]]]]");

    /* Open region (strict <): sections vanish, so the answer merges cleanly. */
    run_test("Reduce[x^2 - y^2 > 1, {x, y}, Reals]",
             "Or[And[Less[x, -1], "
             "Inequality[Times[-1, Power[Plus[-1, Power[x, 2]], Rational[1, 2]]], Less, y, Less, "
             "Power[Plus[-1, Power[x, 2]], Rational[1, 2]]]], "
             "And[Greater[x, 1], "
             "Inequality[Times[-1, Power[Plus[-1, Power[x, 2]], Rational[1, 2]]], Less, y, Less, "
             "Power[Plus[-1, Power[x, 2]], Rational[1, 2]]]]]");

    /* A pure-x conjunct prunes half the base cells (partial CAD); the closed
     * half-disk merges to 0 <= x <= 1. */
    run_test("Reduce[x^2 + y^2 <= 1 && x >= 0, {x, y}, Reals]",
             "And[Inequality[0, LessEqual, x, LessEqual, 1], "
             "Inequality[Times[-1, Power[Plus[1, Times[-1, Power[x, 2]]], Rational[1, 2]]], "
             "LessEqual, y, LessEqual, "
             "Power[Plus[1, Times[-1, Power[x, 2]]], Rational[1, 2]]]]");

    /* A parametric coefficient the linear (Fourier-Motzkin) engine cannot take,
     * but whose single base cell is sign-invariant, is solved by CAD. */
    run_test("Reduce[a x + y < 1, {x, y}, Reals]",
             "Less[y, Plus[1, Times[-1, a, x]]]");

    /* A nominally-2-var problem whose second variable is absent is really the
     * univariate sign diagram. */
    run_test("Reduce[x^2 > 1, {x, y}, Reals]",
             "Or[Less[x, -1], Greater[x, 1]]");

    /* Nonlinear multivariate equation over Complexes: the trailing variable
     * in terms of the leading ones. */
    run_test("Reduce[x y == 1, {x, y}] === (x != 0 && y == 1/x)", "True");
}

/* Phase 6d: n-variable (nu>=3) CAD over the Reals (recursive McCallum
 * projection + lift).  Output for STRICT inequalities is the clean nested form
 * (no boundary sections); CLOSED regions currently emit a correct, verbose Or of
 * cells (the n-D boundary merge that would close an outer range is deferred).
 * The semantic corpus (reduce_corpus.m) certifies the closed/verbose cases by
 * sample-point equivalence; here we pin the stable clean forms and the
 * True/False/decline invariants. */
static void test_cad_nvar(void) {
    /* Unsatisfiable / universal collapse. */
    run_test("Reduce[x^2 + y^2 + z^2 < 0, {x, y, z}, Reals]", "False");
    run_test("Reduce[x^2 + y^2 + z^2 >= 0, {x, y, z}, Reals]", "True");

    /* Strict unit ball: one clean nested conjunction, bounds symbolic in the
     * outer variables. */
    run_test("Reduce[x^2 + y^2 + z^2 < 1, {x, y, z}, Reals]",
             "And[Inequality[-1, Less, x, Less, 1], "
             "Inequality[Times[-1, Power[Plus[1, Times[-1, Power[x, 2]]], Rational[1, 2]]], "
             "Less, y, Less, "
             "Power[Plus[1, Times[-1, Power[x, 2]]], Rational[1, 2]]], "
             "Inequality[Times[-1, Power[Plus[1, Times[-1, Power[x, 2]], Times[-1, Power[y, 2]]], Rational[1, 2]]], "
             "Less, z, Less, "
             "Power[Plus[1, Times[-1, Power[x, 2]], Times[-1, Power[y, 2]]], Rational[1, 2]]]]");

    /* Closed unit ball: the n-D boundary merge (Stage B) closes each range to a
     * non-strict nested conjunction (-1 <= x <= 1 && ... && ...). */
    run_test("Reduce[x^2 + y^2 + z^2 <= 1, {x, y, z}, Reals]",
             "And[Inequality[-1, LessEqual, x, LessEqual, 1], "
             "Inequality[Times[-1, Power[Plus[1, Times[-1, Power[x, 2]]], Rational[1, 2]]], "
             "LessEqual, y, LessEqual, "
             "Power[Plus[1, Times[-1, Power[x, 2]]], Rational[1, 2]]], "
             "Inequality[Times[-1, Power[Plus[1, Times[-1, Power[x, 2]], Times[-1, Power[y, 2]]], Rational[1, 2]]], "
             "LessEqual, z, LessEqual, "
             "Power[Plus[1, Times[-1, Power[x, 2]], Times[-1, Power[y, 2]]], Rational[1, 2]]]]");

    /* Open axis-aligned box: three independent one-variable ranges. */
    run_test("Reduce[x^2 < 1 && y^2 < 1 && z^2 < 1, {x, y, z}, Reals]",
             "And[Inequality[-1, Less, x, Less, 1], Inequality[-1, Less, y, Less, 1], "
             "Inequality[-1, Less, z, Less, 1]]");

    /* Sign product of three lines: the positive octants, factored by the sign
     * of x (the merge groups each x-sector's y/z sub-decomposition). */
    run_test("Reduce[x y z > 0, {x, y, z}, Reals]",
             "Or[And[Less[x, 0], Or[And[Less[y, 0], Greater[z, 0]], And[Greater[y, 0], Less[z, 0]]]], "
             "And[Greater[x, 0], Or[And[Less[y, 0], Less[z, 0]], And[Greater[y, 0], Greater[z, 0]]]]]");

    /* Product of two planes: two open wedges. */
    run_test("Reduce[(x - y) (y - z) > 0, {x, y, z}, Reals]",
             "Or[And[Less[y, x], Less[z, y]], And[Greater[y, x], Greater[z, y]]]");

    /* Phase 6b: an irrational base breakpoint (+/-Sqrt[2]) is now isolated by the
     * algebraic-coefficient fibre engine -- the radius-Sqrt[2] closed ball solves
     * with the outer range closed to -Sqrt[2] <= x <= Sqrt[2] (form verbose but
     * exact; the sample-point oracle in reduce_corpus.m certifies equivalence). */
    run_contains("Reduce[x^2 + y^2 + z^2 <= 2, {x, y, z}, Reals]",
                 "Inequality[Times[-1, Power[2, Rational[1, 2]]], LessEqual, x, "
                 "LessEqual, Power[2, Rational[1, 2]]]");
}

/* ------------------------------------------------------------------ *
 *  Phase 6e: McCallum well-orientedness augmentation.  A fibre factor  *
 *  nullifies (vanishes identically in the fibre variable) on a         *
 *  positive-dimensional cell because a non-leading coefficient is not  *
 *  in the McCallum projection; the driver adds the offending factor's  *
 *  coefficients to the level below and rebuilds.  These used to        *
 *  decline (positive-dim nullification bail).  Equivalence of each     *
 *  emitted formula to its input is certified by the reduce corpus      *
 *  sample-oracle (6e-* rows); here we assert only that they no longer  *
 *  bail (the output is not a re-echoed Reduce[...]).                   *
 * ------------------------------------------------------------------ */
static void test_cad_well_oriented(void) {
    /* x^2 - y^2 z, as a poly in z, has leading coeff -y^2 (projected) but a
     * constant term x^2 that is NOT -- so x=0 was never a breakpoint. */
    run_not_contains("Reduce[x^2 - y^2 z == 0, {x, y, z}, Reals]", "Reduce");
    run_not_contains("Reduce[x^2 z - y^2 == 0, {x, y, z}, Reals]", "Reduce");
    run_not_contains("Reduce[x^2 z + y^2 z + x y == 0, {x, y, z}, Reals]", "Reduce");
    /* A harder 4-variable system whose nullification is not resolved within the
     * augmentation budget stays UNEVALUATED (sound decline, never guessed). */
    run_contains("Reduce[w x + y z == 0 && w z - x y == 0, {w, x, y, z}, Reals]",
                 "Reduce[");
}

/* ------------------------------------------------------------------ *
 *  Phase 6b: real-algebraic-coefficient fibre isolation.  A section   *
 *  at an IRRATIONAL non-innermost breakpoint pins an outer variable   *
 *  to an algebraic number, so the deeper fibre has algebraic-number   *
 *  coefficients; rru_algebraic_fiber_roots isolates it by iterated-   *
 *  resultant tower projection + exact qqbar filtering.  These used to  *
 *  decline (rational-fibre regime).                                   *
 * ------------------------------------------------------------------ */
static void test_cad_algebraic_fibre(void) {
    /* 2-var, irrational base section x = +/-Sqrt[2] (an equation pins x). */
    run_test("Reduce[x^2 == 2 && y < x, {x, y}, Reals]",
             "Or[And[Equal[x, Times[-1, Power[2, Rational[1, 2]]]], "
             "Less[y, Times[-1, Power[2, Rational[1, 2]]]]], "
             "And[Equal[x, Power[2, Rational[1, 2]]], Less[y, Power[2, Rational[1, 2]]]]]");

    /* 3-var sphere, positive octant: the y-sections at +/-Sqrt[1-x^2] are
     * irrational (single algebraic extension over the rational x-sample); the
     * z-fibre is pinned by the sphere equation. */
    run_test("Reduce[x^2 + y^2 + z^2 == 1 && x > 0 && y > 0 && z > 0, {x, y, z}, Reals]",
             "And[Inequality[0, Less, x, Less, 1], "
             "Inequality[0, Less, y, Less, "
             "Power[Plus[1, Times[-1, Power[x, 2]]], Rational[1, 2]]], "
             "Equal[z, Power[Plus[1, Times[-1, Power[x, 2]], Times[-1, Power[y, 2]]], Rational[1, 2]]]]");

    /* Non-quadratic irrational fibre: a cubic curve. */
    run_test("Reduce[x^3 + y^3 == 1 && x > 0 && y > 0, {x, y}, Reals]",
             "And[Inequality[0, Less, x, Less, 1], "
             "Equal[y, Power[Plus[1, Times[-1, Power[x, 3]]], Rational[1, 3]]]]");

    /* Hyperbola branch: two irrational fibre roots per x. */
    run_test("Reduce[x^2 - y^2 == 1 && x > 0, {x, y}, Reals]",
             "And[GreaterEqual[x, 1], "
             "Or[Equal[y, Times[-1, Power[Plus[-1, Power[x, 2]], Rational[1, 2]]]], "
             "Equal[y, Power[Plus[-1, Power[x, 2]], Rational[1, 2]]]]]");

    /* Soundness: a TRANSCENDENTAL breakpoint (Sqrt[Pi]) is not algebraic, so the
     * qqbar oracle cannot decide -- the engine declines rather than guess. */
    run_test("Reduce[x^2 + y^2 + z^2 == Pi && x > 0 && y > 0 && z > 0, {x, y, z}, Reals]",
             "Reduce[And[Equal[Plus[Power[x, 2], Power[y, 2], Power[z, 2]], Pi], "
             "Greater[x, 0], Greater[y, 0], Greater[z, 0]], List[x, y, z], Reals]");
}

/* ------------------------------------------------------------------ *
 *  Phase 9: elementary real functions (radicals, Abs, Log,           *
 *  inverse-trig, Floor/Mod) over the Reals via the general sign      *
 *  diagram + preprocessing.  Sample-verified in reduce_corpus.m;     *
 *  a few representative outputs are pinned here.                     *
 * ------------------------------------------------------------------ */

/* Over the Reals an ordering inequality holds only where both sides are real:
 * f > 0 means Im f == 0 && Re f > 0. The sign-diagram engines assume a real-
 * valued function -- they sampled E^(I x) at x = 0 and answered True for all
 * x (the truth is x == 2 Pi k). A complex-valued inequality is now split, or
 * left unevaluated, never handed to them. */
static void test_complex_valued_inequalities(void) {
    run_test("Head[Reduce[E^(I x) > 0, x, Reals]]", "Reduce");
    run_test("Head[Reduce[Cos[x] + I Sin[x] > 0, x, Reals]]", "Reduce");
    run_test("Reduce[I > 0, x, Reals]", "False");          /* Im part 1 != 0 */
    run_test("Reduce[x + I > 0, x, Reals]", "False");
    run_test("Reduce[I x > 0, x, Reals]", "False");        /* Im = x, Re = 0 */
    run_test("Reduce[x > 1, x, Reals]", "Greater[x, 1]");  /* real: untouched */
    run_test("Reduce[x^2 < 4, x, Reals]", "Inequality[-2, Less, x, Less, 2]");
}

static void test_real_functions(void) {
    /* Nested radicals: the equation is an identity on an interval. */
    run_test("Reduce[Sqrt[x + 3 - 4 Sqrt[x - 1]] + Sqrt[x + 8 - 6 Sqrt[x - 1]] == 1, x, Reals]",
             "Inequality[5, LessEqual, x, LessEqual, 10]");
    /* A squared polynomial factor contributes an isolated solution point. */
    run_test("Reduce[(2 x - 1)^2 (Sqrt[x + 4 - 4 Sqrt[x]] + Sqrt[x + 9 - 6 Sqrt[x]] - 1) == 0, x, Reals]",
             "Or[Equal[x, Rational[1, 2]], Inequality[4, LessEqual, x, LessEqual, 9]]");
    /* Nested Abs. */
    run_test("Reduce[Abs[Abs[x] - 2] + Abs[Abs[x] - 5] == 3, x, Reals]",
             "Or[Inequality[-5, LessEqual, x, LessEqual, -2], "
             "Inequality[2, LessEqual, x, LessEqual, 5]]");
    /* Abs numerator over a pole. */
    run_test("Reduce[(Abs[x + 3] + Abs[x - 3])/x == 2, x, Reals]", "GreaterEqual[x, 3]");
    /* Radical domain intersection. */
    run_test("Reduce[Sqrt[x^2 - 4] == Sqrt[x - 2] Sqrt[x + 2], x, Reals]", "GreaterEqual[x, 2]");
    /* Sqrt of a perfect square -> |.|. */
    run_test("Reduce[Sqrt[(x^2 - 4)^2] == 4 - x^2, x, Reals]",
             "Inequality[-2, LessEqual, x, LessEqual, 2]");
    /* Floor via defining inequalities. */
    run_test("Reduce[Floor[2 x - 1] == 3, x, Reals]",
             "Inequality[2, LessEqual, x, Less, Rational[5, 2]]");
    /* Mod -> Floor isolation (rational modulus). */
    run_test("Reduce[Mod[x, 4] == x, x, Reals]", "Inequality[0, LessEqual, x, Less, 4]");
    /* Mod with a transcendental modulus: transcendental breakpoints. */
    run_test("Reduce[Mod[x, 2 Pi] == x - 2 Pi, x, Reals]",
             "Inequality[Times[2, Pi], LessEqual, x, Less, Times[4, Pi]]");
    /* Inverse-trig identity, on its bounded domain. */
    run_test("Reduce[ArcSin[x] + ArcCos[x] == Pi/2, x, Reals]",
             "Inequality[-1, LessEqual, x, LessEqual, 1]");
    /* Log identity valid only on the real domain (x < 0). */
    run_test("Reduce[Log[x^2] == 2 Log[-x], x, Reals]", "Less[x, 0]");
    /* Abs inequality (previously declined). */
    run_test("Reduce[Abs[x] < 1, x, Reals]", "Inequality[-1, Less, x, Less, 1]");
    /* Simple radical equation / inequality (previously echoed unsolved). */
    run_test("Reduce[Sqrt[x - 1] == 2, x, Reals]", "Equal[x, 5]");
    run_test("Reduce[Sqrt[x - 1] < 5, x, Reals]", "Inequality[1, LessEqual, x, Less, 26]");

    /* Per-conjunct domain gate: a radical/Log domain from one Abs sign-branch must
     * not exclude the mutually-exclusive other branch.  Both were WRONG before the
     * fix (x==0, and False, respectively). */
    run_test("Reduce[Sqrt[Abs[x]] < 1, x, Reals]", "Inequality[-1, Less, x, Less, 1]");
    run_test("Reduce[Log[Abs[x]] < 0, x, Reals]",
             "Or[Inequality[-1, Less, x, Less, 0], Inequality[0, Less, x, Less, 1]]");

    /* Soundness: an out-of-domain point where the identity holds in C must be
     * EXCLUDED (ArcSin[2]+ArcCos[2]==Pi/2 is True in C but x=2 is not real). */
    run_test("Reduce[ArcSin[x] + ArcCos[x] == Pi/2 && x > 3/2, x, Reals]", "False");
    /* Soundness: a free parameter declines rather than guessing. */
    run_test("Reduce[Sqrt[x] == a, x, Reals]",
             "Reduce[Equal[Power[x, Rational[1, 2]], a], x, Reals]");
}

/* ------------------------------------------------------------------ *
 *  Piecewise functions (Sign/UnitStep/Ramp/Clip/Piecewise/Boole/     *
 *  HeavisideTheta/IntegerPart) case-split into polynomial branches;   *
 *  a polynomial-in-Floor with an unbounded integer set emits rays.    *
 * ------------------------------------------------------------------ */

static void test_piecewise_functions(void) {
    run_test("Reduce[Sign[x - 1] < 0, x, Reals]", "Less[x, 1]");
    run_test("Reduce[IntegerPart[x] == 2, x, Reals]",
             "Inequality[2, LessEqual, x, Less, 3]");
    run_test("Reduce[Clip[x, {-2, 2}] < 1, x, Reals]", "Less[x, 1]");
    run_test("Reduce[Boole[x > 0] + Boole[x > 1] == 2, x, Reals]", "Greater[x, 1]");
    /* HeavisideTheta is verified here (not in the sampling corpus): its numeric
     * value stays symbolic, so back-sampling has no judgeable grid points. */
    run_test("Reduce[HeavisideTheta[x - 2] == 1, x, Reals]", "Greater[x, 2]");
    /* Unbounded polynomial-in-Floor -> one-sided rays via the integer sub-solve. */
    run_test("Reduce[Floor[x]^2 > 5, x, Reals]",
             "Or[Less[x, -2], GreaterEqual[x, 3]]");
}

/* ------------------------------------------------------------------ *
 *  Phase 7: quantifier elimination (Exists / ForAll / Resolve)        *
 * ------------------------------------------------------------------ */

/* Case A -- fully-quantified sentences decide to True / False (a real-closed-
 * field decision procedure), reusing the whole engine over the bound vars. */
static void test_quantifiers_decision(void) {
    run_test("Resolve[Exists[x, x^2 == 4], Reals]", "True");
    run_test("Resolve[Exists[x, x^2 == -1], Reals]", "False");
    run_test("Resolve[ForAll[x, x^2 >= 0], Reals]", "True");
    run_test("Resolve[ForAll[x, x^2 > 0], Reals]", "False");
    /* Multivariate bound block, no free variables. */
    run_test("Resolve[Exists[{x, y}, x^2 + y^2 < 1], Reals]", "True");
    run_test("Resolve[ForAll[{x, y}, x^2 + y^2 >= 0], Reals]", "True");
    /* The body reduces to False -> Exists is False (short-circuit). */
    run_test("Resolve[Exists[x, x + 1 == x], Reals]", "False");
    /* A bound value that folds (HoldAll keeps x symbolic, not the constants). */
    run_test("Resolve[Exists[y, 1 + 1 < y], Reals]", "True");
}

/* Case B -- one free variable: parametric QE via CAD, emitted as a 1-D formula.
 * (The exact FullForm is pinned from the built binary and certified sound.) */
static void test_quantifiers_parametric(void) {
    run_test("Reduce[Exists[y, x^2 + y^2 < 1], {x}, Reals]",
             "Inequality[-1, Less, x, Less, 1]");
    run_test("Reduce[ForAll[y, x^2 + y^2 >= 1], {x}, Reals]",
             "Or[LessEqual[x, -1], GreaterEqual[x, 1]]");
    run_test("Resolve[Exists[x, x^2 == a], Reals]", "GreaterEqual[a, 0]");
    /* Cofinite ForAll: true for all x except the single excluded point. */
    run_test("Reduce[ForAll[y, x^2*(1 + y^2) > 0], {x}, Reals]", "Unequal[x, 0]");
    run_test("Reduce[ForAll[y, y^2 + x^2 > 0], {x}, Reals]", "Unequal[x, 0]");
    /* Free variable absent from the body -> a plain decision. */
    run_test("Reduce[Exists[y, y^2 == 2], {x}, Reals]", "True");
    /* Bound variable absent from the body -> the condition on the free one. */
    run_test("Reduce[Exists[y, x != 0], {x}, Reals]", "Unequal[x, 0]");
    /* nbound == 0: Exists[{}, g] == g -- the quantifier is stripped. */
    run_test("Reduce[Exists[{}, x > 0], {x}, Reals]", "Greater[x, 0]");
    /* A listed variable absent from the body is unconstrained (not a decline):
     * the complete description is the condition on the variable that appears. */
    run_test("Reduce[Exists[y, x^2 + y^2 < 1], {x, z}, Reals]",
             "Inequality[-1, Less, x, Less, 1]");

    /* Real-function (selector) elimination on the PARAMETRIC path.  The
     * fully-quantified decision path re-enters Reduce[] and gets the Abs/Min/Max/
     * Piecewise/radical case-splitting for free; the parametric path drives the
     * CAD directly, so it must run the same reduce_piecewise_preprocess pass or a
     * body carrying an Abs is fed raw to the CAD and declined.  These would all be
     * left UNEVALUATED without that pass.  (Abs in the guard, then in the
     * conclusion.) */
    run_test("Reduce[ForAll[x, Abs[x] < d, x^2 < 9], {d}, Reals]", "LessEqual[d, 3]");
    run_test("Reduce[ForAll[x, x^2 < 1, Abs[x] < e], {e}, Reals]", "GreaterEqual[e, 1]");

    /* Form-agnostic guard for the two-Abs body (the eps-delta inner ForAll shape):
     * the emitted (d,e)-parametric formula, evaluated at a point, must agree with
     * the engine's own decision of the same bounded ForAll there -- checked on
     * both sides of the boundary.  Certifies the answer regardless of spelling and
     * proves the parametric and decision paths now agree on Abs bodies. */
    run_test("(Reduce[ForAll[x, Abs[x-2] < d, Abs[3 x - 6] < e], {d, e}, Reals] "
             "/. {d -> 1, e -> 3}) === Resolve[ForAll[x, Abs[x-2] < 1, Abs[3 x - 6] < 3], Reals]",
             "True");   /* on the boundary e == 3 d: holds */
    run_test("(Reduce[ForAll[x, Abs[x-2] < d, Abs[3 x - 6] < e], {d, e}, Reals] "
             "/. {d -> 1, e -> 2}) === Resolve[ForAll[x, Abs[x-2] < 1, Abs[3 x - 6] < 2], Reals]",
             "True");   /* below it e < 3 d: fails, both agree False */
}

/* Case C -- >= 2 free variables, and alternating quantifier prefixes: the QE
 * engine builds the CAD with the free vars outermost (canonical order) and emits
 * the merged verdict over the free-variable subspace; an alternating prefix is
 * eliminated inner-block-first by recursive composition.  FullForm is pinned from
 * the built binary and independently certified by the reduce corpus (qe-* rows). */
static void test_quantifiers_multivar(void) {
    /* The headline: existence of a real root of x^2 + b x + c is the discriminant
     * condition b^2 - 4 c >= 0, emitted here as c <= b^2/4. */
    run_test("Resolve[Exists[x, x^2 + b*x + c == 0], Reals]",
             "LessEqual[c, Times[Rational[1, 4], Power[b, 2]]]");
    /* Two free variables under ForAll: min over y of x^2 + y^2 is x^2. */
    run_test("Reduce[ForAll[y, x^2 + y^2 >= z], {x, z}, Reals]",
             "LessEqual[z, Power[x, 2]]");
    /* Alternating ForAll . Exists: for every x there is a y with x + y == 0. */
    run_test("Resolve[ForAll[x, Exists[y, x + y == 0]], Reals]", "True");
    /* Alternating Exists . ForAll with a free-free-of-decision body. */
    run_test("Resolve[Exists[y, ForAll[x, x^2 + y >= 0]], Reals]", "True");
    /* A single-block ForAll leaving one free parameter. */
    run_test("Resolve[ForAll[x, x^2 + a >= 0], Reals]", "GreaterEqual[a, 0]");

    /* Form-agnostic equivalence guard: the emitted parametric formula, evaluated
     * at a (b,c) point, must agree with the engine's own decision of the inner
     * existence there -- checked on both sides of the discriminant boundary and
     * exactly on it.  This certifies the answer regardless of its spelling. */
    run_test("(Resolve[Exists[x, x^2 + b*x + c == 0], Reals] /. {b -> 3, c -> 1}) "
             "=== (Reduce[x^2 + 3 x + 1 == 0, x, Reals] =!= False)", "True");  /* disc>0 */
    run_test("(Resolve[Exists[x, x^2 + b*x + c == 0], Reals] /. {b -> 0, c -> 1}) "
             "=== (Reduce[x^2 + 1 == 0, x, Reals] =!= False)", "True");        /* disc<0 */
    run_test("(Resolve[Exists[x, x^2 + b*x + c == 0], Reals] /. {b -> 2, c -> 1}) "
             "=== (Reduce[x^2 + 2 x + 1 == 0, x, Reals] =!= False)", "True");  /* disc==0 */
    run_test("(Resolve[Exists[x, x^2 + b*x + c == 0], Reals] /. {b -> 2, c -> 2}) "
             "=== (Reduce[x^2 + 2 x + 2 == 0, x, Reals] =!= False)", "True");  /* disc<0 */
}

/* Soundness net: cases the engine does not cover must stay UNEVALUATED. */
static void test_quantifiers_decline(void) {
    /* A free leading coefficient (3 free vars, the a==0 degenerate branch mixes a
     * degree drop with an irrational boundary) is declined, not mis-answered. */
    run_contains("Resolve[Exists[x, a*x^2 + b*x + c == 0], Reals]",
                 "Resolve[Exists[x,");
    /* A transcendental body has no polynomial CAD -- decline. */
    run_contains("Resolve[Exists[x, Sin[x] == a], Reals]",
                 "Resolve[Exists[x,");
    /* Explicit non-Reals domain with a quantifier. */
    run_contains("Reduce[Exists[y, x^2 + y^2 < 1], {x}, Complexes]",
                 "Reduce[Exists[y,");
    /* Resolve on a non-quantified statement returns it (Resolve#2: there is
     * no quantifier to eliminate). */
    run_contains("Resolve[x^2 > 0, Reals]", "Greater[Power[x, 2], 0]");
    /* Bare Exists / ForAll are inert (stay symbolic). */
    run_contains("Exists[x, x > 0]", "Exists[x,");
    run_contains("ForAll[x, x^2 >= 0]", "ForAll[x,");
}

/* Bounded ALTERNATING prefixes -- a 3-argument (restricted) quantifier whose body
 * is a different-kind quantifier.  The restriction is carried as a side-condition
 * on its own block and applied to that block's matrix, so the alternation still
 * composes (before this the 3-arg fold buried the inner quantifier and forced a
 * decline).  This is exactly the shape of an epsilon-delta limit. */
static void test_quantifiers_bounded_alternation(void) {
    /* The minimal witness: for every eps>0 there is a del>0 below it. */
    run_test("Resolve[ForAll[eps, eps > 0, Exists[del, del > 0, del < eps]], Reals]", "True");
    /* Restriction on the inner block only, and on both blocks. */
    run_test("Resolve[ForAll[eps, Exists[del, del > 0, del < eps]], Reals]", "False");
    /* A bounded chain of the SAME kind beyond the first quantifier (the second
     * restriction used to be lost when the first 3-arg fold ended the peel). */
    run_test("Resolve[ForAll[a, a > 0, ForAll[b, b > 0, a + b > 0]], Reals]", "True");
    run_test("Resolve[Exists[a, a > 0, Exists[b, b > 0, a + b < 1]], Reals]", "True");
}

/* Epsilon-delta limit sentences decided end to end: the composition of parametric
 * real-function elimination (Abs in guard + conclusion) with the bounded
 * alternating prefix `ForAll[eps>0, Exists[del>0, ForAll[x, guard, concl]]]`.  A
 * correct limit proves True; a wrong target is refuted False -- so this certifies
 * soundness in both directions, not just that something is returned.
 *
 * The `0 < |x-a| < del` guard is written both as an explicit `&&` of two bounds
 * AND in the natural CHAINED form `0 < Abs[x-a] < del`.  The chained spelling
 * needs no extra machinery: on the decision path qe_decide tests the NEGATION, so
 * the chained Inequality appears positively; on the parametric path the Abs is
 * case-split by reduce_piecewise_preprocess first, leaving a polynomial chained
 * Inequality (even under Not) that reduce_form already handles. */
static void test_epsilon_delta(void) {
    /* lim_{x->2} (3x - 1) = 5  (True), and the wrong target 6 (False). */
    run_test("Resolve[ForAll[eps, eps > 0, Exists[del, del > 0, "
             "ForAll[x, 0 < Abs[x-2] && Abs[x-2] < del, Abs[(3 x - 1) - 5] < eps]]], Reals]", "True");
    run_test("Resolve[ForAll[eps, eps > 0, Exists[del, del > 0, "
             "ForAll[x, 0 < Abs[x-2] && Abs[x-2] < del, Abs[(3 x - 1) - 6] < eps]]], Reals]", "False");
    /* Same two, in the natural CHAINED guard spelling. */
    run_test("Resolve[ForAll[eps, eps > 0, Exists[del, del > 0, "
             "ForAll[x, 0 < Abs[x-2] < del, Abs[(3 x - 1) - 5] < eps]]], Reals]", "True");
    run_test("Resolve[ForAll[eps, eps > 0, Exists[del, del > 0, "
             "ForAll[x, 0 < Abs[x-2] < del, Abs[(3 x - 1) - 6] < eps]]], Reals]", "False");
    /* lim_{x->0} x^2 = 0  (True). */
    run_test("Resolve[ForAll[eps, eps > 0, Exists[del, del > 0, "
             "ForAll[x, 0 < Abs[x] && Abs[x] < del, Abs[x^2] < eps]]], Reals]", "True");
    /* lim_{x->3} x^2 = 9  (True), and the wrong target 8 (False) -- chained guard. */
    run_test("Resolve[ForAll[eps, eps > 0, Exists[del, del > 0, "
             "ForAll[x, 0 < Abs[x-3] < del, Abs[x^2 - 9] < eps]]], Reals]", "True");
    run_test("Resolve[ForAll[eps, eps > 0, Exists[del, del > 0, "
             "ForAll[x, 0 < Abs[x-3] < del, Abs[x^2 - 8] < eps]]], Reals]", "False");
    /* Soundness net: a transcendental limit has no polynomial CAD -- must DECLINE
     * (stay unevaluated), never be guessed. */
    run_contains("Resolve[ForAll[eps, eps > 0, Exists[del, del > 0, "
                 "ForAll[x, 0 < Abs[x] && Abs[x] < del, Abs[Sin[x]/x - 1] < eps]]], Reals]",
                 "Resolve[ForAll[eps,");
}

/* Rational-denominator clearing in the multivariate Reals path (v0.289).  A chained
 * quantifier elimination emits a RATIONAL atom (m <= 1/del) at an intermediate level;
 * before this pass every multivariate engine declined any atom with a non-constant
 * denominator (nonconst_denom), which lost every infinite limit at a point and every
 * finite limit at infinity.  Preprocessing 6 (reduce_realfn.c) clears p/q REL 0 to
 * the sign-exact polynomial form; split_abs_denominators keeps Abs-of-fraction sound
 * at the pole.  This pins the end-to-end limit proofs AND the base-engine atoms, in
 * BOTH directions (a wrong limit must refute, never guess). */
static void test_rational_denominator_clearing(void) {
    /* docs/notes/RESOLVE_IMPROVEMENTS.md §2: parameter x variable product, both neighbourhoods. */
    run_test("Resolve[ForAll[m, m > 0, Exists[del, del > 0, "
             "ForAll[x, 0 < x < del, m x < 1]]], Reals]", "True");
    run_test("Resolve[ForAll[eps, eps > 0, Exists[n, n > 0, "
             "ForAll[x, x > n, eps x > 1]]], Reals]", "True");
    /* lim_{x->oo} 1/x = 0  (True); wrong target 5 must refute (False) -- the Abs
     * argument is itself the pole-bearing fraction, exercising split_abs_denominators. */
    run_test("Resolve[ForAll[eps, eps > 0, Exists[nn, nn > 0, "
             "ForAll[x, x > nn, Abs[1/x] < eps]]], Reals]", "True");
    run_test("Resolve[ForAll[eps, eps > 0, Exists[nn, nn > 0, "
             "ForAll[x, x > nn, Abs[1/x - 5] < eps]]], Reals]", "False");
    /* lim_{x->0} 1/x^2 = oo  (True): fraction in the conclusion, pole excluded by guard. */
    run_test("Resolve[ForAll[M, M > 0, Exists[del, del > 0, "
             "ForAll[x, 0 < Abs[x] < del, 1/x^2 > M]]], Reals]", "True");
    /* lim_{x->0} 1/(x+2) = 1/2  (True) with a fraction conclusion; wrong target 1 False. */
    run_test("Resolve[ForAll[eps, eps > 0, Exists[del, del > 0, "
             "ForAll[x, 0 < Abs[x] < del, Abs[1/(x+2) - 1/2] < eps]]], Reals]", "True");
    run_test("Resolve[ForAll[eps, eps > 0, Exists[del, del > 0, "
             "ForAll[x, 0 < Abs[x] < del, Abs[1/(x+2) - 1] < eps]]], Reals]", "False");
    /* Base engine: multivariate rational atoms now decide instead of declining. */
    run_test("Resolve[Exists[x, x > 0 && m == 1/x], Reals]", "Greater[m, 0]");
    run_test("Reduce[x/y <= 0, {x, y}, Reals]",
             "Or[And[Less[x, 0], Greater[y, 0]], And[Greater[x, 0], Less[y, 0]], "
             "And[Equal[x, 0], Or[Less[y, 0], Greater[y, 0]]]]");
    run_test("Reduce[(x - 1)/(x + 1) > 0 && y == y, {x, y}, Reals]",
             "Or[Less[x, -1], Greater[x, 1]]");
}

/* Chained Inequality (`a < f < b`) carrying an Abs under a quantifier restriction:
 * decided on every path (decision/parametric x ForAll/Exists).  Guards the
 * interaction that used to decline before the parametric Abs pass (v0.206) and the
 * negation-based decision (v0.207) -- neither adds Inequality-specific code, so
 * this pins that the general machinery keeps covering the chained spelling. */
static void test_chained_inequality_abs(void) {
    run_test("Resolve[ForAll[x, 0 < Abs[x] < 1, x^2 < 4], Reals]", "True");
    run_test("Resolve[ForAll[x, 0 < Abs[x] < 1, x^2 < 1/4], Reals]", "False");
    run_test("Resolve[Exists[x, 0 < Abs[x] < 1, x^2 < 1/4], Reals]", "True");
    run_test("Resolve[Exists[x, 0 < Abs[x] < 1, x^2 > 4], Reals]", "False");
    run_test("Resolve[ForAll[x, -1 < Abs[x-1] <= 2, (x-1)^2 <= 4], Reals]", "True");
}

/* ------------------------------------------------------------------ *
 *  Phase 8: LogicalExpand (+ the NotElement head)                     *
 *                                                                     *
 * LogicalExpand distributes to disjunctive normal form over OPAQUE    *
 * Boolean atoms with idempotence/complementation/absorption           *
 * contractions, collapsing to True/False when the statement decides.  *
 * FullForm strings are pinned from the built binary; the True/False   *
 * collapses are certified by the fact that a DNF is unsatisfiable iff  *
 * it distributes to zero clauses.                                     *
 * ------------------------------------------------------------------ */
static void test_logical_expand(void) {
    /* De Morgan + distribution. */
    run_test("LogicalExpand[p && !(q || r)]", "And[p, Not[q], Not[r]]");
    run_test("LogicalExpand[!(a || b)]", "And[Not[a], Not[b]]");
    run_test("LogicalExpand[!(a && b)]", "Or[Not[a], Not[b]]");
    run_test("LogicalExpand[a && (b || c)]", "Or[And[a, b], And[a, c]]");
    run_test("LogicalExpand[(a || b) && !(c || d || e)]",
             "Or[And[a, Not[c], Not[d], Not[e]], And[b, Not[c], Not[d], Not[e]]]");

    /* Tautology / contradiction collapse. */
    run_test("LogicalExpand[a || !a]", "True");
    run_test("LogicalExpand[a && !a]", "False");
    run_test("LogicalExpand[(a || b) && !a && !b]", "False");
    run_test("LogicalExpand[Implies[a && b, a]]", "True");
    /* Multi-variable tautology proved by the Not[phi]-empty test. */
    run_test("LogicalExpand[Implies[(p || !r) && s, Implies[r && s, p && q || p]]]",
             "True");

    /* Xor expands to its odd-parity minterms. */
    run_test("LogicalExpand[Xor[p, q, r]]",
             "Or[And[p, q, r], And[p, Not[q], Not[r]], "
             "And[q, Not[p], Not[r]], And[r, Not[p], Not[q]]]");

    /* Absorption over relational atoms (treated as opaque Booleans). */
    run_test("LogicalExpand[x == a && y == b || x == a || y == b]",
             "Or[Equal[x, a], Equal[y, b]]");

    /* Negation folds into the complementary relation head (no stray Not). */
    run_test("LogicalExpand[!(x == a)]", "Unequal[x, a]");
    run_test("LogicalExpand[!(x < 1)]", "GreaterEqual[x, 1]");

    /* Element over Alternatives distributes; its negation uses NotElement. */
    run_test("LogicalExpand[Element[x | y, Reals]]",
             "And[Element[x, Reals], Element[y, Reals]]");
    run_test("LogicalExpand[!Element[x | y | z, Reals]]",
             "Or[NotElement[x, Reals], NotElement[y, Reals], NotElement[z, Reals]]");

    /* A bare atom expands to itself (strips the wrapper, never declines). */
    run_test("LogicalExpand[x == a]", "Equal[x, a]");
    run_test("LogicalExpand[5]", "5");
    run_test("LogicalExpand[a && a]", "a");

    /* NotElement decides when membership decides, else stays symbolic. */
    run_test("NotElement[3, Reals]", "False");
    run_test("NotElement[I, Reals]", "True");
    run_contains("NotElement[x, Reals]", "NotElement[x, Reals]");
}

/* ------------------------------------------------------------------ *
 *  Options: Backsubstitution, Cubics, GeneratedParameters, Method,    *
 *  Modulus, Quartics, WorkingPrecision                                *
 * ------------------------------------------------------------------ */

/* Options[Reduce] reports the seven Mathematica-compatible options. */
static void test_options_registered(void) {
    run_test("Options[Reduce]",
        "List[Rule[Backsubstitution, False], Rule[Cubics, False], "
        "Rule[GeneratedParameters, C], Rule[Method, Automatic], "
        "Rule[Modulus, 0], Rule[Quartics, False], "
        "Rule[WorkingPrecision, Infinity]]");
}

/* Cubics: default emits Root[] for an irreducible cubic; -> True gives radicals. */
static void test_option_cubics(void) {
    run_contains("Reduce[x^3 + x + 1 == 0, x]", "Root");
    run_not_contains("Reduce[x^3 + x + 1 == 0, x, Cubics -> True]", "Root");
    run_contains("Reduce[x^3 + x + 1 == 0, x, Cubics -> True]", "Or[Equal[x");
}

/* Quartics: default emits Root[] for an irreducible quartic; -> True gives radicals. */
static void test_option_quartics(void) {
    run_contains("Reduce[x^4 - x - 1 == 0, x]", "Root");
    run_not_contains("Reduce[x^4 - x - 1 == 0, x, Quartics -> True]", "Root");
}

/* Modulus: residue enumeration over Z/pZ; 0 is characteristic 0; a
 * non-modular / symbolic modulus declines (unevaluated). */
static void test_option_modulus(void) {
    run_test("Reduce[x^2 == 2, x, Modulus -> 7]", "Or[Equal[x, 3], Equal[x, 4]]");
    run_test("Reduce[x^2 == 2, x, Modulus -> 5]", "False");
    run_test("Reduce[3 x == 1, x, Modulus -> 7]", "Equal[x, 5]");
    run_test("Reduce[x^2 + x + 1 == 0, x, Modulus -> 7]",
             "Or[Equal[x, 2], Equal[x, 4]]");
    run_test("Reduce[x^2 == 4, x, Modulus -> 0]", "Or[Equal[x, -2], Equal[x, 2]]");
    run_test("Reduce[Sin[x] == 0, x, Modulus -> 7]",
             "Reduce[Equal[Sin[x], 0], x, Rule[Modulus, 7]]");
    run_test("Reduce[x^2 == 2, x, Modulus -> p]",
             "Reduce[Equal[Power[x, 2], 2], x, Rule[Modulus, p]]");
}

/* GeneratedParameters: renames the generated free-parameter head (default C). */
static void test_option_generatedparameters(void) {
    run_test("Reduce[x + y == 3, {x, y}, Integers]",
             "And[Element[C[1], Integers], Equal[x, C[1]], "
             "Equal[y, Plus[3, Times[-1, C[1]]]]]");
    run_test("Reduce[x + y == 3, {x, y}, Integers, GeneratedParameters -> k]",
             "And[Element[k[1], Integers], Equal[x, k[1]], "
             "Equal[y, Plus[3, Times[-1, k[1]]]]]");
    run_test("Reduce[x + y == 3, {x, y}, Integers, GeneratedParameters -> m]",
             "And[Element[m[1], Integers], Equal[x, m[1]], "
             "Equal[y, Plus[3, Times[-1, m[1]]]]]");
}

/* Backsubstitution: accepted + honored.  The current linear engine emits the
 * fully-solved (grafted) form, which is the default (-> False) and also what
 * -> True requests, so both agree and neither echoes unevaluated. */
static void test_option_backsubstitution(void) {
    const char* solved =
        "And[Unequal[a, 1], Equal[x, Power[Plus[-1, a], -1]], "
        "Equal[y, Times[-1, Power[Plus[-1, a], -1]]]]";
    run_test("Reduce[a x + y == 1 && x + y == 0, {x, y}]", solved);
    run_test("Reduce[a x + y == 1 && x + y == 0, {x, y}, Backsubstitution -> True]", solved);
    run_test("Reduce[a x + y == 1 && x + y == 0, {x, y}, Backsubstitution -> False]", solved);
}

/* WorkingPrecision: does not change an exact symbolic answer -- Infinity
 * (default) and a finite value both give the exact result. */
static void test_option_workingprecision(void) {
    run_test("Reduce[x^2 > 1, x, WorkingPrecision -> 30]",
             "Or[Less[x, -1], Greater[x, 1]]");
    run_test("Reduce[x^2 > 1, x, WorkingPrecision -> Infinity]",
             "Or[Less[x, -1], Greater[x, 1]]");
}

/* Method: Automatic is accepted and inert (Automatic is the only method). */
static void test_option_method(void) {
    run_test("Reduce[x^2 == 4, x, Method -> Automatic]",
             "Or[Equal[x, -2], Equal[x, 2]]");
}

/* Peeling: options work with and without an explicit domain and in multiples;
 * an unknown trailing option leaves Reduce unevaluated (Reduce::optx). */
static void test_option_peeling(void) {
    run_test("Reduce[x^2 == 4, x, Cubics -> False]", "Or[Equal[x, -2], Equal[x, 2]]");
    run_test("Reduce[x^2 == 4, x, Reals, Quartics -> False]",
             "Or[Equal[x, -2], Equal[x, 2]]");
    run_test("Reduce[x^2 == 4, x, Method -> Automatic, Cubics -> False]",
             "Or[Equal[x, -2], Equal[x, 2]]");
    run_test("Reduce[x^2 == 4, x, Bogus -> 1]",
             "Reduce[Equal[Power[x, 2], 4], x, Rule[Bogus, 1]]");
}

/* ------------------------------------------------------------------ *
 *  FindInstance (Phase 8 companion)                                   *
 *                                                                     *
 *  Every returned instance is verified against the input by the       *
 *  builtin itself, so these pin the deterministic witness chosen for  *
 *  each shape.  {} is returned ONLY when the set is provably empty;    *
 *  a shape it can neither witness nor refute stays unevaluated.        *
 * ------------------------------------------------------------------ */
static void test_find_instance(void) {
    /* Complexes (default): univariate equation -> one root */
    run_test("FindInstance[x^2 == 2, x]",
             "List[List[Rule[x, Times[-1, Power[2, Rational[1, 2]]]]]]");
    run_test("FindInstance[x^3 - 2 x + 1 == 0, x]", "List[List[Rule[x, 1]]]");
    /* Complexes system with free variables: any instance on the surface */
    run_test("With[{r = FindInstance[x^2 - y z == 1, {x, y, z}]}, "
             "Length[r] == 1 && (x^2 - y z /. r[[1]]) == 1]", "True");

    /* Reals: inequality sign diagram, disk interior, linear system */
    run_test("FindInstance[x^5 - 2 x + 1 < 0, x, Reals]", "List[List[Rule[x, -3]]]");
    run_test("FindInstance[x^2 + y^2 <= 1, {x, y}, Reals]",
             "List[List[Rule[x, 0], Rule[y, 0]]]");
    run_test("FindInstance[2 x + 3 y - 5 z == 1 && 3 x - 4 y + 7 z == 3, {x, y, z}, Reals]",
             "List[List[Rule[x, 0], Rule[y, 22], Rule[z, 13]]]");
    run_test("FindInstance[x^2 >= 0, x, Reals]", "List[List[Rule[x, 0]]]");   /* tautology */

    /* Integers / Rationals */
    run_test("FindInstance[x^2 == 4, x, Integers]", "List[List[Rule[x, -2]]]");
    run_test("FindInstance[x^2 < 10 && x > 0, x, Integers, 3]",
             "List[List[Rule[x, 1]], List[Rule[x, 2]], List[Rule[x, 3]]]");
    run_test("FindInstance[x^2 - 3 y^2 == 1 && 10 < x < 100, {x, y}, Integers]",
             "List[List[Rule[x, 26], Rule[y, -15]]]");
    run_test("FindInstance[3 x == 2, x, Rationals]", "List[List[Rule[x, Rational[2, 3]]]]");

    /* Booleans: SAT via DNF; the assignment satisfies the formula */
    run_test("FindInstance[Xor[a, b, c, d] && (a || b) && ! (c || d), {a, b, c, d}, Booleans]",
             "List[List[Rule[a, True], Rule[b, False], Rule[c, False], Rule[d, False]]]");

    /* Modulus option routes over Z/pZ */
    run_test("FindInstance[x^3 - 2 x + 1 == 0, x, Modulus -> 5]", "List[List[Rule[x, 1]]]");

    /* {} ONLY when provably empty: unsatisfiable system, no rational sqrt, n=0 */
    run_test("FindInstance[x^2 + y^3 == 3 && x + 2 y >= 4 && x y == 5, {x, y}, Reals]", "List[]");
    run_test("FindInstance[x^2 == 2, x, Rationals]", "List[]");
    run_test("FindInstance[x^2 == 2, x, 0]", "List[]");

    /* Structured sampling: branch-cut disequations Reduce/Solve decline. */
    run_test("FindInstance[Sqrt[z^2] != z, z, Complexes]", "List[List[Rule[z, -1]]]");
    run_test("FindInstance[Log[x y] != Log[x] + Log[y], {x, y}, Complexes]",
             "List[List[Rule[x, -1], Rule[y, -1]]]");
    /* Rational equation with an excluded pole: Reduce yields the roots; the exact
     * zero-test verifier confirms frac==0 and root!=1 at the complex radical. */
    /* Either complex cube root of unity is an instance: (-1 +- I Sqrt[3])/2. */
    run_contains("FindInstance[(x^3 - 1)/(x - 1) == 0 && x != 1, x, Complexes]", "Power[3, Rational[1, 2]]");
    /* Sum-of-squares bounds the integer box; the bilinear equation is then checked. */
    run_contains("FindInstance[a b + b c + c d + d e == 0 && a^2 + b^2 + c^2 + d^2 + e^2 == 5, "
                 "{a, b, c, d, e}, Integers]", "Rule[a");
    /* 1-variable real transcendental root far out: Tan[x]==x above 10^6. */
    run_contains("FindInstance[Tan[x] == x && x > 10^6, x, Reals]", "1.000001928");
    /* Inexact-input feasibility (damped oscillation), two distinct points + a>0. */
    run_contains("FindInstance[E^(-a x) Cos[b x] == 0.1 && E^(-a y) Cos[b y] == 0.1 "
                 "&& x != y && a > 0, {a, b, x, y}, Reals]", "Rule[a");

    /* x != 0 over the default Complexes: Reduce gives x != 0 itself, and the
     * clause witness is the first verified point off the excluded value. */
    run_test("FindInstance[x != 0, x]", "List[List[Rule[x, 1]]]");

    /* Solve-one-variable sampler: solve x^2 + y z == 1 for x, sample y, z --
     * y=-5, z=1 gives x=-Sqrt[6], with -Sqrt[6]-10 <= 4 and 5 Sqrt[6] > 7 both
     * holding.  (Previously a decline; now a verified witness.) */
    run_contains("FindInstance[x^2 + y z == 1 && x + 2 y <= 3 z + 1 && x y z > 7, {x, y, z}, Reals]",
                 "Rule[x");
    /* unknown option -> unevaluated */
    run_contains("FindInstance[x^2 == 2, x, Foo -> 1]", "FindInstance");
    /* bad variable spec -> unevaluated */
    run_contains("FindInstance[x^2 == 2, 3]", "FindInstance");

    /* Parametric Diophantine family: the generated parameter C[1] is instantiated
     * to the fundamental Pell solution (grid hits C[1] == 1). */
    run_test("FindInstance[x^2 - 61 y^2 == 1 && x > 0 && y > 0, {x, y}, Integers]",
             "List[List[Rule[x, 1766319049], Rule[y, 226153980]]]");

    /* Periodic transcendental instance over the Reals: Solve gives x == 1/(k Pi);
     * the parameter is solved against the window (k == 15916 -> 31831 = 2 k - 1). */
    run_test("FindInstance[Sin[1/x] == 0 && 0 < x < 10^-5, x, Reals]",
             "List[List[Rule[x, Times[Rational[1, 31831], Power[Pi, -1]]]]]");

    /* Bounded integer search: a reachable sum of cubes (3^3+4^3+5^3 == 6^3). */
    run_test("FindInstance[a^3 + b^3 + c^3 == d^3 && a > 0 && b > 0 && c > 0 && d > 0, {a, b, c, d}, Integers]",
             "List[List[Rule[a, 5], Rule[b, 4], Rule[c, 3], Rule[d, 6]]]");

    /* Indexed variables c[i] are accepted; finite box gives multiple witnesses. */
    run_test("FindInstance[c[1] + 2 c[2] == 3 && 0 <= c[1] <= 1 && 0 <= c[2] <= 1, {c[1], c[2]}, Integers]",
             "List[List[Rule[c[1], 1], Rule[c[2], 1]]]");
    run_test("FindInstance[c[1]^2 + c[2]^2 == 25 && c[1] > 0 && c[2] > 0, {c[1], c[2]}, Integers, 2]",
             "List[List[Rule[c[1], 3], Rule[c[2], 4]], List[Rule[c[1], 4], Rule[c[2], 3]]]");

    /* Finite-domain emptiness: 0/1 knapsack whose target (500) exceeds the sum of
     * all 15 primes (328) -> provably {} via the linear reach-range check. */
    run_test("FindInstance[Total[Array[c, 15]*Prime[Range[15]]] == 500 "
             "&& And @@ Thread[0 <= Array[c, 15] <= 1], Array[c, 15], Integers]", "List[]");

    /* Best-effort search declines out-of-reach systems (a^4+b^4+c^4==d^4, smallest
     * solution ~ 4*10^5) and transcendental emptiness (no real Exp==PolyGamma). */
    run_contains("FindInstance[a^4 + b^4 + c^4 == d^4 && a > 0 && b > 0 && c > 0 && d > 0, {a, b, c, d}, Integers]",
                 "FindInstance");
    run_contains("FindInstance[Exp[x] == PolyGamma[0, x] && x > 0, x, Reals]", "FindInstance");

    /* Booleans: Equivalent is now expanded by the DNF engine (was left opaque). */
    run_test("FindInstance[Xor[p, q] && Implies[q, r] && Not[Equivalent[p, r]], {p, q, r}, Booleans]",
             "List[List[Rule[p, True], Rule[q, False], Rule[r, False]]]");

    /* Numerical witness for a transcendental+inexact Real system Reduce declares
     * False unsoundly; assert the returned instance actually satisfies it. */
    run_test("(0 < x < 0.001 && Sin[1/x] > 0.999) /. "
             "First[FindInstance[0 < x < 0.001 && Sin[1/x] > 0.999, x, Reals]]", "True");

    /* Groebner emptiness: 2x2 nilpotent M^2==0 forces det==0, so det!=0 is empty. */
    run_test("FindInstance[a^2 + b c == 0 && a b + b d == 0 && a c + c d == 0 "
             "&& b c + d^2 == 0 && a d - b c != 0, {a, b, c, d}, Reals]", "List[]");

    /* Guards (must stay correct): Fermat n>=5 empty (FLT), and p*q with a prime
     * target empty -- both sound {} from Reduce, not the new mechanisms. */
    run_test("FindInstance[a^5 + b^5 == c^5 && a > 0 && b > 0 && c > 0, {a, b, c}, Integers]", "List[]");
    run_test("FindInstance[p q == 4172535013 && p > 1 && q > 1, {p, q}, Integers]", "List[]");
}

/* ------------------------------------------------------------------ *
 *  CylindricalDecomposition (Phase 8 companion)                       *
 *                                                                     *
 *  A Reals-only front-end that forces the Reals domain and delegates  *
 *  to Reduce, whose CAD / Fourier-Motzkin / sign-diagram engine emits *
 *  the merged cylindrical formula.  These pin the cylindrical output  *
 *  and the sound declines (unsupported positional, invalid vars, the  *
 *  positive-dimensional irrational-fibre case).                        *
 * ------------------------------------------------------------------ */
static void test_cylindrical_decomposition(void) {
    /* Univariate inequality -> sign diagram; forced Reals for an equation. */
    run_test("CylindricalDecomposition[x^2 > 1, {x}]", "Or[Less[x, -1], Greater[x, 1]]");
    run_test("CylindricalDecomposition[x^2 == 4, {x}]", "Or[Equal[x, -2], Equal[x, 2]]");
    /* A bare symbol (not a List) is a valid variable form. */
    run_test("CylindricalDecomposition[x^2 > 1, x]", "Or[Less[x, -1], Greater[x, 1]]");
    /* A List statement is its conjunction (inherited from Reduce). */
    run_test("CylindricalDecomposition[{x > 0, x < 2}, {x}]", "Inequality[0, Less, x, Less, 2]");

    /* Two-variable CAD: hyperbola branches and the closed unit disk (merged,
     * radical bound checked structurally). */
    run_test("CylindricalDecomposition[x y > 1, {x, y}]",
             "Or[And[Less[x, 0], Less[y, Power[x, -1]]], "
             "And[Greater[x, 0], Greater[y, Power[x, -1]]]]");
    run_contains("CylindricalDecomposition[x^2 + y^2 <= 1, {x, y}]",
                 "Inequality[-1, LessEqual, x, LessEqual, 1]");

    /* Phase 6b flows through to CD: the 3-var sphere octant (irrational y-sections)
     * now decomposes instead of declining. */
    run_contains("CylindricalDecomposition[x^2 + y^2 + z^2 == 1 && x > 0 && y > 0 && z > 0, {x, y, z}]",
                 "Equal[z, Power[Plus[1, Times[-1, Power[x, 2]], Times[-1, Power[y, 2]]], Rational[1, 2]]]");

    /* Decides True / False. */
    run_test("CylindricalDecomposition[True, {x}]", "True");
    run_test("CylindricalDecomposition[x^2 == -1, {x}]", "False");       /* no real root */
    run_test("CylindricalDecomposition[x^2 + y^2 < 0, {x, y}]", "False");

    /* An explicit (redundant) Reals domain is accepted. */
    run_test("CylindricalDecomposition[x^2 > 1, {x}, Reals]", "Or[Less[x, -1], Greater[x, 1]]");

    /* Sound declines -> stay unevaluated (FullForm echoes the head):
     *  - a system with a TRANSCENDENTAL (non-algebraic) fibre boundary Sqrt[Pi],
     *    which the qqbar oracle cannot decide (6b handles algebraic fibres only);
     *  - an unsupported positional (a non-Reals domain);
     *  - an invalid variable. */
    run_test("CylindricalDecomposition[x^2 + y^2 + z^2 == Pi && x > 0 && y > 0 && z > 0, {x, y, z}]",
             "CylindricalDecomposition[And[Equal[Plus[Power[x, 2], Power[y, 2], Power[z, 2]], Pi], "
             "Greater[x, 0], Greater[y, 0], Greater[z, 0]], List[x, y, z]]");
    run_test("CylindricalDecomposition[x^2 > 1, {x}, Integers]",
             "CylindricalDecomposition[Greater[Power[x, 2], 1], List[x], Integers]");
    run_test("CylindricalDecomposition[x^2 > 1, 3.5]",
             "CylindricalDecomposition[Greater[Power[x, 2], 1], 3.5]");
}

/* General log/exp transcendental equations over the default (Complexes)
 * domain.  A single invertible Log/Exp equation is routed back through Solve
 * (reduce_eq_transcendental) and its rule-list rendered as an Or of
 * `cond && var == value` conjuncts.  Log fuses (simp_log_fuse_all in
 * solveinv), Exp gathers / substitutes u = Exp[t]. */
static void test_transcendental_log_exp(void) {
    /* Linear log, from first principles (reduce_logsum.c).  The principal
     * strip -Pi < Im[C[1]] <= Pi expected here before was wrong: the fused
     * Log[2 t/(x + t)] is not Log[2 t] - Log[x + t], whose imaginary part is
     * Arg[2 t] - Arg[x + t]; at C[1] = 3 I and x = I (2 - E^(3 I))/2 the root
     * gives a residual of -2 Pi I.  The root holds exactly where the residual
     * at it vanishes, and only for x != 0, E^C[1] != 2.  On E^C[1] == 2 the
     * fused equation degenerates: x == 0 is forced, and then
     * Log[2 t] - Log[t] == Log[2] for every t != 0 (Arg[2 t] == Arg[t]), so
     * the set is every t != 0 when C[1] == Log[2].  Both were lost.  Checked
     * against the equation at 48 (x, C[1]) points, at the root and off it. */
    run_test("Reduce[Log[2 t] - Log[x + t] == C[1], t]",
             "Or[And[Unequal[t, 0], Equal[x, 0], Equal[C[1], Log[2]]], "
             "And[Unequal[x, 0], Unequal[Plus[-2, Power[E, C[1]]], 0], "
             "Equal[0, Plus[Times[-1, C[1]], "
                  "Times[-1, Log[Times[-2, Power[Plus[-2, Power[E, C[1]]], -1], x]]], "
                  "Log[Times[-2, Power[E, C[1]], Power[Plus[-2, Power[E, C[1]]], -1], x]]]], "
             "Equal[t, Times[-1, Power[E, C[1]], Power[Plus[-2, Power[E, C[1]]], -1], x]]]]");
    /* a quadratic after exponentiating, no degenerate case */
    run_test("Reduce[Log[t] - Log[t + 1] == a, t]",
             "And[Unequal[Plus[-1, Power[E, a]], 0], "
             "Equal[0, Plus[Times[-1, a], Times[-1, Log[Times[-1, Power[Plus[-1, Power[E, a]], -1]]]], "
                  "Log[Times[-1, Power[E, a], Power[Plus[-1, Power[E, a]], -1]]]]], "
             "Equal[t, Times[-1, Power[E, a], Power[Plus[-1, Power[E, a]], -1]]]]");

    /* Polynomial in Exp[t]: two 2 Pi I C[1] periodic families. */
    run_test("Reduce[Exp[2 t] - 3 Exp[t] + 2 == 0, t]",
             "Or[And[Element[C[1], Integers], "
                    "Equal[t, Times[Complex[0, 2], Pi, C[1]]]], "
                "And[Element[C[1], Integers], "
                    "Equal[t, Plus[Times[Complex[0, 2], Pi, C[1]], Log[2]]]]]");

    /* A single forward-trig equation is solved (its complete periodic family),
     * not echoed. */
    run_contains("Reduce[Sin[x] == 0, x]", "Element[C[1], Integers]");

    /* An ordinary polynomial equation keeps its full leading-coefficient case
     * split (not misrouted to the transcendental solver). */
    run_test("Reduce[a x^2 + b x + c == 0, x]",
             "Or[And[Unequal[a, 0], Equal[x, Times[Rational[1, 2], Power[a, -1], "
                 "Plus[Times[-1, b], Times[-1, Power[Plus[Power[b, 2], Times[-4, "
                 "a, c]], Rational[1, "
                 "2]]]]]]], And[Unequal[a, 0], Equal[x, Times[Rational[1, 2], "
                 "Power[a, -1], Plus[Times[-1, b], Power[Plus[Power[b, 2], Times[-4, "
                 "a, c]], Rational[1, 2]]]]]], "
                 "And[Equal[a, 0], Unequal[b, 0], Equal[x, Times[-1, Power[b, -1], c]]], "
                 "And[Equal[a, 0], Equal[b, 0], Equal[c, 0]]]");
}

/* Two-argument trig/hyperbolic pairs (solvetrigpair.c) and SINGLE forward
 * circular-trig equations both route through Reduce to Solve and render as
 * periodic families; the prior Reals-domain bugs (unsound True/False, and a
 * real-period/complex-offset family kept when it should be dropped) are fixed by
 * the periodic-family collapse. */
static void test_trig_pair(void) {
    /* Spurious-pole trap -> False; parity identity -> True; contradiction. */
    run_test("Reduce[Sec[x + y] - Tan[x + y] == 0, y]", "False");
    run_test("Reduce[Coth[x + y] - Tanh[x + y] == 0, y]", "False");
    run_test("Reduce[Tan[x + y] + Tan[-x - y] == 0, y]", "True");
    run_test("Reduce[Cosh[x + y] - Cosh[-x - y] == 0, y]", "True");

    /* A solved pair renders as an Or of Element[C[k],Integers] && y == ...  */
    run_contains("Reduce[Tan[x + y] - Tan[x - 2 y] == 0, y]", "Element[C[1], Integers]");
    run_contains("Reduce[Sinh[a x + b y] - Sinh[c x + d y] == 0, y]", "Element[C[1], Integers]");

    /* A SINGLE forward circular-trig equation f[A(x)]==c is solved over every
     * domain: the Complexes polynomial engine used to echo `poly == 0` and the
     * Reals sign diagram was unsound.  It now routes to Solve and renders the
     * complete periodic family. */
    run_contains("Reduce[Sin[x] == 1/2, x]", "Element[C[1], Integers]");
    run_not_contains("Reduce[Sin[x] == 1/2, x]", "Sin[x]");
    run_contains("Reduce[Cos[x] == 1/2, x]", "Element[C[1], Integers]");
    run_contains("Reduce[Tan[x] == 1, x]", "Element[C[1], Integers]");
    run_contains("Reduce[Sec[x] == 2, x]", "Element[C[1], Integers]");
    run_contains("Reduce[Cos[2 x] == 0, x]", "Element[C[1], Integers]");
    /* Explicit Complexes and default agree; Reals keeps the real periodic
     * family (offset and period both real). */
    run_contains("Reduce[Sin[x] == 1/2, x, Complexes]", "Element[C[1], Integers]");
    run_contains("Reduce[Sin[x] == 1/2, x, Reals]", "Element[C[1], Integers]");

    /* Reals soundness: a real-valued equation with NO real solution is False,
     * not the (complex) ArcSin[2] family.  Previously the sign diagram wrongly
     * returned False for Sin==1/2 and True for Sin==0; both are now correct. */
    run_test("Reduce[Sin[x] == 2, x, Reals]", "False");
    run_test("Reduce[Cos[x] == 3, x, Reals]", "False");
    /* Over the Complexes the same equation keeps its full (complex) family. */
    run_contains("Reduce[Sin[x] == 2, x, Complexes]", "ArcSin[2]");

    /* Reals-domain fixes: periodic families collapse to their real members. */
    run_test("Reduce[Exp[y] == 3, y, Reals]", "Equal[y, Log[3]]");
    run_test("Reduce[Sinh[y] == 0, y, Reals]", "Equal[y, 0]");
    /* A real-period trig pair keeps its full periodic family over Reals. */
    run_contains("Reduce[Sin[x + y] - Sin[x - 2 y] == 0, y, Reals]",
                 "Element[C[1], Integers]");
}

/* A periodic (circular-trig / hyperbolic) equation conjoined with inequalities
 * that bound the variable selects the finitely many family members inside the
 * region (reduce_trigregion.c).  Before this the sign diagram returned a WRONG
 * `False`; the enumerate-then-exactly-verify method makes each answer sound. */
static void test_periodic_conj_region(void) {
    /* The reported case: two members of the 2 Pi C[1] family land in (0, 2 Pi). */
    run_test("Reduce[Sin[x] == 1/2 && 0 < x < 2 Pi, x]",
             "Or[Equal[x, Times[Rational[1, 6], Pi]], "
                "Equal[x, Times[Rational[5, 6], Pi]]]");
    run_contains("Reduce[Cos[x] == 1/2 && 0 < x < 2 Pi, x]",
                 "Times[Rational[1, 3], Pi]");
    run_contains("Reduce[Tan[x] == 1 && 0 < x < 2 Pi, x]",
                 "Times[Rational[1, 4], Pi]");

    /* A CLOSED interval keeps the boundary members (0, Pi, 2 Pi) -- the exact
     * re-check honours `<=`, and the +/-1 slack on the integer range reaches
     * them. */
    run_test("Reduce[Sin[x] == 0 && 0 <= x <= 2 Pi, x]",
             "Or[Equal[x, 0], Equal[x, Pi], Equal[x, Times[2, Pi]]]");

    /* No family member in the window -> False (not a wrong non-empty set). */
    run_test("Reduce[Sin[x] == 2 && 0 < x < 2 Pi, x]", "False");
    run_test("Reduce[Cos[x] == 3 && 0 < x < 2 Pi, x]", "False");

    /* Hyperbolic: an imaginary period contributes only its single real member,
     * kept iff it lies in the region. */
    run_test("Reduce[Sinh[x] == 2 && 0 < x < 10, x]", "Equal[x, ArcSinh[2]]");
    run_test("Reduce[Sinh[x] == 2 && x < 0, x]", "False");

    /* A wider window enumerates all four members, numerically sorted. */
    run_test("Reduce[Sin[x] == 1/2 && -2 Pi < x < 2 Pi, x]",
             "Or[Equal[x, Times[Rational[-11, 6], Pi]], "
                "Equal[x, Times[Rational[-7, 6], Pi]], "
                "Equal[x, Times[Rational[1, 6], Pi]], "
                "Equal[x, Times[Rational[5, 6], Pi]]]");

    /* An UNBOUNDED feasible region is left unevaluated (sound decline): the
     * engine returns NULL and the sign diagram -- which would answer a wrong
     * `False` -- is deliberately NOT run for this shape. */
    run_contains("Reduce[Sin[x] == 1/2 && x > 0, x]", "Reduce[");
    run_not_contains("Reduce[Sin[x] == 1/2 && x > 0, x]", "False");
}

/* A periodic equation of a NON-LINEAR argument, f[A(x)] == c, over a bounded
 * region (reduce_trigregion.c, tr_periodic_region_composite).  Solve's
 * x-families are non-linear in the parameter (x -> Sqrt[Pi + 2 Pi C[1]] with
 * C[1] >= 0); the linear enumerator took them for isolated values, failed the
 * re-check of each and answered a WRONG `False`.  It now works in u = A(x).
 *
 * Every answer is checked two ways that do not use Reduce:
 *   - w4Check substitutes each root into the equation at 60 digits and into
 *     the region, and checks the roots are distinct;
 *   - the expected root COUNT comes from the monotone inverse: on the region
 *     A is monotone, so each level u = a + p k inside A's image contributes
 *     exactly one root -- e.g. Sin[x^2] == 0 on [0, 5] has the levels k Pi in
 *     [0, 25], Floor[25/Pi] + 1 = 8 of them.
 * The exact forms are the reference's. */
static void test_periodic_composite_region(void) {
    run_test("w4Roots[r_] := Which[r === False, {}, Head[r] === Or, Last /@ (List @@ r), "
             "Head[r] === Equal, {Last[r]}, True, $Failed]", "Null");
    run_test("w4Check[r_, f_, reg_, n_] := With[{s = w4Roots[r]}, ListQ[s] && "
             "Length[s] == n && Length[Union[N[s, 30]]] == n && "
             "And @@ (Abs[N[f[#], 60]] < 10^-50 & /@ s) && "
             "And @@ (TrueQ[reg[#]] & /@ s)]", "Null");

    /* The reported case: 8 roots Sqrt[k Pi], k = 0..7. */
    run_test("Reduce[Sin[x^2] == 0 && 0 <= x <= 5, x, Reals] === "
             "(x == 0 || x == Sqrt[Pi] || x == 2*Sqrt[Pi] || x == Sqrt[2*Pi] || "
             "x == Sqrt[3*Pi] || x == Sqrt[5*Pi] || x == Sqrt[6*Pi] || x == Sqrt[7*Pi])",
             "True");
    run_test("w4Check[Reduce[Sin[x^2] == 0 && 0 <= x <= 5, x, Reals], "
             "Sin[#^2] &, 0 <= # <= 5 &, Floor[25/Pi] + 1]", "True");
    /* Strict bounds drop the boundary root x == 0. */
    run_test("w4Check[Reduce[Sin[x^2] == 0 && 0 < x < 5, x, Reals], "
             "Sin[#^2] &, 0 < # < 5 &, Floor[25/Pi]]", "True");
    /* A root ON a closed bound is kept, on an open bound dropped. */
    run_test("Reduce[Sin[x^2] == 0 && 0 < x <= Sqrt[Pi], x, Reals]",
             "Equal[x, Power[Pi, Rational[1, 2]]]");
    run_test("Reduce[Sin[x^2] == 0 && 0 < x < Sqrt[Pi], x, Reals]", "False");

    /* Sin[x^k]. */
    run_test("Reduce[Sin[x^3] == 0 && 0 <= x <= 2, x, Reals] === "
             "(x == 0 || x == Pi^(1/3) || x == (2*Pi)^(1/3))", "True");
    run_test("w4Check[Reduce[Sin[x^3] == 0 && 0 <= x <= 2, x, Reals], "
             "Sin[#^3] &, 0 <= # <= 2 &, Floor[8/Pi] + 1]", "True");
    run_test("w4Check[Reduce[Sin[x^5] == 0 && 0 <= x <= 3, x, Reals], "
             "Sin[#^5] &, 0 <= # <= 3 &, Floor[243/Pi] + 1]", "True");

    /* Cos[x^2 + 1]: levels Pi/2 + k Pi in [1, 10]. */
    run_test("Reduce[Cos[x^2 + 1] == 0 && 0 <= x <= 3, x, Reals] === "
             "(x == Sqrt[(-2 + Pi)/2] || x == Sqrt[(-2 + 3*Pi)/2] || "
             "x == Sqrt[(-2 + 5*Pi)/2])", "True");
    run_test("w4Check[Reduce[Cos[x^2 + 1] == 0 && 0 <= x <= 3, x, Reals], "
             "Cos[#^2 + 1] &, 0 <= # <= 3 &, "
             "Floor[(10 - Pi/2)/Pi] - Ceiling[(1 - Pi/2)/Pi] + 1]", "True");

    /* Sin[Sqrt[x]] and Tan[x^2]. */
    run_test("Reduce[Sin[Sqrt[x]] == 0 && 0 <= x <= 50, x, Reals] === "
             "(x == 0 || x == Pi^2 || x == 4*Pi^2)", "True");
    run_test("w4Check[Reduce[Sin[Sqrt[x]] == 0 && 0 <= x <= 50, x, Reals], "
             "Sin[Sqrt[#]] &, 0 <= # <= 50 &, Floor[Sqrt[50]/Pi] + 1]", "True");
    run_test("Reduce[Tan[x^2] == 0 && 0 <= x <= 3, x, Reals] === "
             "(x == 0 || x == Sqrt[Pi] || x == Sqrt[2*Pi])", "True");
    run_test("Reduce[Tan[x^2] == 1 && 0 <= x <= 2, x, Reals] === "
             "(x == Sqrt[Pi]/2 || x == Sqrt[5*Pi]/2)", "True");

    /* A non-zero level: Sin[x^2] == 1/2, two families Pi/6, 5 Pi/6 + 2 k Pi. */
    run_test("Reduce[Sin[x^2] == 1/2 && 0 <= x <= 3, x, Reals] === "
             "(x == Sqrt[Pi/6] || x == Sqrt[(5*Pi)/6] || x == Sqrt[(13*Pi)/6] || "
             "x == Sqrt[(17*Pi)/6])", "True");
    run_test("w4Check[Reduce[Sin[x^2] == 1/2 && 0 <= x <= 3, x, Reals], "
             "Sin[#^2] - 1/2 &, 0 <= # <= 3 &, "
             "(Floor[(9 - Pi/6)/(2 Pi)] + 1) + (Floor[(9 - 5 Pi/6)/(2 Pi)] + 1)]", "True");

    /* A negative interval: the decreasing branch x = -Sqrt[u], levels k Pi
     * in [1, 9]. */
    run_test("Reduce[Sin[x^2] == 0 && -3 <= x <= -1, x, Reals] === "
             "(x == -Sqrt[Pi] || x == -Sqrt[2*Pi])", "True");
    run_test("w4Check[Reduce[Sin[x^2] == 0 && -3 <= x <= -1, x, Reals], "
             "Sin[#^2] &, -3 <= # <= -1 &, Floor[9/Pi] - Ceiling[1/Pi] + 1]", "True");
    /* An interval straddling 0: both branches, x == 0 once. */
    run_test("Reduce[Sin[x^2] == 0 && -3 <= x <= 3, x, Reals] === "
             "(x == 0 || x == -Sqrt[Pi] || x == Sqrt[Pi] || x == -Sqrt[2*Pi] || "
             "x == Sqrt[2*Pi])", "True");

    /* An excluded point. */
    run_test("w4Check[Reduce[Sin[x^2] == 0 && 0 <= x <= 5 && x != Sqrt[Pi], x, Reals], "
             "Sin[#^2] &, 0 <= # <= 5 && # != Sqrt[Pi] &, Floor[25/Pi]]", "True");
    /* An unbounded region whose image is bounded (1/x on x >= 1/7). */
    run_test("Reduce[Sin[1/x] == 0 && x >= 1/7, x, Reals] === "
             "(x == 1/(2*Pi) || x == Pi^(-1))", "True");
    /* Hyperbolic: only the real level ArcSinh[2]. */
    run_test("Reduce[Sinh[x^2] == 2 && -2 <= x <= 2, x, Reals] === "
             "(x == -Sqrt[ArcSinh[2]] || x == Sqrt[ArcSinh[2]])", "True");

    /* NEGATIVE cases: no root -> False (u in [1.21, 2.89] misses Pi). */
    run_test("Reduce[Sin[x^2] == 0 && 11/10 <= x <= 17/10, x, Reals]", "False");
    run_test("Reduce[Sin[x^2] == 2 && 0 <= x <= 5, x, Reals]", "False");
    run_test("Reduce[Sin[x^2] == 0 && 3 < x < 2, x, Reals]", "False");
    /* ... and declines: infinitely many roots (unbounded image) are left
     * unevaluated, never a wrong False. */
    run_contains("Reduce[Sin[x^2] == 0 && x >= 0, x, Reals]", "Reduce[");
    run_contains("Reduce[Sin[1/x] == 0 && -1 <= x <= 1, x, Reals]", "Reduce[");

    /* Solve agrees with Reduce. */
    run_test("Sort[x /. Solve[Sin[x^2] == 0 && 0 <= x <= 5, x, Reals]] === "
             "Sort[w4Roots[Reduce[Sin[x^2] == 0 && 0 <= x <= 5, x, Reals]]]", "True");
    run_test("Length[Solve[Sin[x^2] == 0 && 0 <= x <= 5, x, Reals]]", "8");
    run_test("Sort[x /. Solve[Cos[x^2 + 1] == 0 && 0 <= x <= 3, x, Reals]] === "
             "Sort[w4Roots[Reduce[Cos[x^2 + 1] == 0 && 0 <= x <= 3, x, Reals]]]", "True");
    run_test("Solve[Sin[x^2] == 0 && 11/10 <= x <= 17/10, x, Reals]", "List[]");
    run_test("Solve[Sin[x] == 0 && 0 <= x <= 10, x, Reals] === "
             "{{x -> 0}, {x -> Pi}, {x -> 2*Pi}, {x -> 3*Pi}}", "True");

    /* The linear path: canonical order (x == 0 first) and a common
     * denominator for a shifted family, as in the reference. */
    run_test("Reduce[Sin[x] == 0 && -10 <= x <= 10, x, Reals] === "
             "(x == 0 || x == -3*Pi || x == -2*Pi || x == -Pi || x == Pi || "
             "x == 2*Pi || x == 3*Pi)", "True");
    run_test("Reduce[Sin[2 x + 1] == 0 && 0 <= x <= 5, x, Reals] === "
             "(x == (-1 + Pi)/2 || x == (-1 + 2*Pi)/2 || x == (-1 + 3*Pi)/2)", "True");
    run_test("Reduce[Cos[3 x - 2] == 1/2 && 0 <= x <= 2, x, Reals] === "
             "(x == (6 - Pi)/9 || x == (6 + Pi)/9)", "True");
    run_test("Reduce[Sin[x] == 0 && 0 <= x <= 10 && x != Pi, x, Reals] === "
             "(x == 0 || x == 2*Pi || x == 3*Pi)", "True");
}

/* A trig/hyperbolic INEQUALITY conjoined with bounding inequalities is
 * sign-decomposed over the bounded window (reduce_trig_ineq_region): the zeros
 * of the trig atoms cut it into sign-constant cells, each cell is tested at a
 * sample point, and the true cells merge into a union of intervals.  Before
 * this the sign diagram returned a wrong `False`. */
static void test_trig_ineq_region(void) {
    /* The reported case: Sin[x] > 1/2 holds on the open middle third. */
    run_test("Reduce[Sin[x] > 1/2 && 0 < x < 2 Pi, x]",
             "Inequality[Times[Rational[1, 6], Pi], Less, x, "
                        "Less, Times[Rational[5, 6], Pi]]");
    /* `>=` keeps the endpoints (exact boundary re-check). */
    run_test("Reduce[Sin[x] >= 1/2 && 0 < x < 2 Pi, x]",
             "Inequality[Times[Rational[1, 6], Pi], LessEqual, x, "
                        "LessEqual, Times[Rational[5, 6], Pi]]");
    /* Complement -> a UNION of two intervals reaching the region boundary. */
    run_test("Reduce[Sin[x] < 1/2 && 0 < x < 2 Pi, x]",
             "Or[Inequality[0, Less, x, Less, Times[Rational[1, 6], Pi]], "
                "Inequality[Times[Rational[5, 6], Pi], Less, x, Less, Times[2, Pi]]]");
    run_test("Reduce[Cos[x] > 0 && 0 < x < 2 Pi, x]",
             "Or[Inequality[0, Less, x, Less, Times[Rational[1, 2], Pi]], "
                "Inequality[Times[Rational[3, 2], Pi], Less, x, Less, Times[2, Pi]]]");
    /* `!=` excludes the two zeros -> three intervals. */
    run_contains("Reduce[Sin[x] != 1/2 && 0 < x < 2 Pi, x]",
                 "Times[Rational[5, 6], Pi]");

    /* Range-trivial cases: never / always true over the window. */
    run_test("Reduce[Sin[x] > 2 && 0 < x < 2 Pi, x]", "False");
    run_test("Reduce[Sin[x] > -2 && 0 < x < 2 Pi, x]",
             "Inequality[0, Less, x, Less, Times[2, Pi]]");

    /* Pole-bearing head (Tan) is declined -> left unevaluated (sound), not the
     * sign diagram's wrong answer. */
    run_contains("Reduce[Tan[x] > 1 && 0 < x < 2 Pi, x]", "Reduce[");
    /* A partially-bounded (still unbounded) region is left unevaluated. */
    run_contains("Reduce[Sin[x] > 1/2 && x > 0, x]", "Reduce[");
}

/* Regression: a solution family whose offset is real only for SOME values of a
 * real parameter (ArcSin[a], Log[a], ArcCos[a]) was dropped as "not provably
 * real" by the Reals family collapse, so these all returned a wrong False.  The
 * offset's exact reality condition now guards the family instead. */
static void test_reals_parametric_families(void) {
    run_test("Reduce[Sin[x] == a, x, Reals]",
             "Or[And[Inequality[-1, LessEqual, a, LessEqual, 1], Element[C[1], Integers], "
                 "Equal[x, Plus[Pi, Times[-1, ArcSin[a]], Times[2, Pi, C[1]]]]], "
                "And[Inequality[-1, LessEqual, a, LessEqual, 1], Element[C[1], Integers], "
                 "Equal[x, Plus[ArcSin[a], Times[2, Pi, C[1]]]]]]");
    run_test("Reduce[Exp[x] == a, x, Reals]", "And[Greater[a, 0], Equal[x, Log[a]]]");
    run_test("Reduce[Cosh[x] == a, x, Reals]",
             "Or[And[GreaterEqual[a, 1], Equal[x, Times[-1, ArcCosh[a]]]], "
                "And[GreaterEqual[a, 1], Equal[x, ArcCosh[a]]]]");
    /* Unconditionally real / provably non-real offsets are unchanged. */
    run_test("Reduce[Sinh[x] == a, x, Reals]", "Equal[x, ArcSinh[a]]");
    run_test("Reduce[Log[x] == a, x, Reals]", "Equal[x, Power[E, a]]");
    run_test("Reduce[Sin[x] == 2, x, Reals]", "False");
    /* Bounded region with a parametric family: members conditioned on `a`. */
    run_test("Reduce[Cos[x] == a && 0 < x < Pi, x, Reals]",
             "And[Inequality[-1, Less, a, Less, 1], Equal[x, ArcCos[a]]]");
    run_test("Reduce[Cos[x] == a && 0 < x < Pi && a > 0, x, Reals]",
             "And[Inequality[0, Less, a, Less, 1], Equal[x, ArcCos[a]]]");
    /* A chained relation head (evaluated LessEqual[-1, a, 1]) is understood. */
    run_test("Reduce[LessEqual[-1, a, 1], a, Reals]",
             "Inequality[-1, LessEqual, a, LessEqual, 1]");
}

/* Regression: the general sign diagram silently skipped breakpoints it could
 * not find (Solve left Sin[x] == x/2 unevaluated; Sin[x] == 0 is an infinite
 * family), leaving ONE cell decided at x = 0 -- a wrong False for each of
 * these.  Unknown roots now decline (unevaluated); an imaginary-period
 * exponential family contributes its one real member. */
static void test_reals_unknown_roots_decline(void) {
    /* Infinitely many roots (periodic) or no provable bound: still declines. */
    run_contains("Reduce[Sin[x] > 0, x, Reals]", "Reduce[");
    run_contains("Reduce[x Sin[x] < 1, x, Reals]", "Reduce[");
    run_contains("Reduce[Sqrt[x] > Cos[x], x, Reals]", "Reduce[");
    run_contains("Reduce[Cos[x] <= 0, x, Reals]", "Reduce[");
    run_test("Reduce[Exp[x] > 2, x, Reals]", "Greater[x, Log[2]]");
    /* Refine decides through Reduce: the wrong False made these True/False. */
    run_test("Refine[Cos[x] > 0]", "Greater[Cos[x], 0]");
    run_test("Refine[Sin[x] > 0]", "Greater[Sin[x], 0]");
    run_test("Refine[Sin[x] > 0, 0 < x < 4]", "Greater[Sin[x], 0]");
    run_test("Refine[Cos[x] > 0, x > 0]", "Greater[Cos[x], 0]");
}

/* Certified real-root isolation for exp-trig-polynomial residuals Solve cannot
 * root (root_trans.c).  On a provably bounded region the roots are isolated
 * with arb interval arithmetic and emitted as exact rationals (x == 0) or as
 * transcendental Root[{f, x0}] objects, as Mathematica does.  Reference roots
 * from mpmath.findroot at 30 digits:
 *   x - 2 Sin[x]: 1.89549426703398094714403573809
 *   x - Cos[x]:   0.739085133215160641655312087674
 *   3x - E^x:     0.619061286735945..., 1.51213455165784247389673967807
 *   x Sin[x] - 1: 1.11415714087193..., 2.7726047082659912339535697215 */
static void test_reals_transcendental_root_isolation(void) {
    /* The headline case: x < -r || 0 < x < r with r the root of x - 2 Sin[x]. */
    run_test("Reduce[Sin[x] > x/2, x, Reals]",
             "Or[Less[x, Root[List[Function[Plus[Times[-2, Sin[Slot[1]]], Slot[1]]], -1.89549]]], "
             "Inequality[0, Less, x, Less, Root[List[Function[Plus[Times[-2, Sin[Slot[1]]], Slot[1]]], 1.89549]]]]");
    run_test("Reduce[Sin[x] >= x/2, x, Reals]",
             "Or[LessEqual[x, Root[List[Function[Plus[Times[-2, Sin[Slot[1]]], Slot[1]]], -1.89549]]], "
             "Inequality[0, LessEqual, x, LessEqual, Root[List[Function[Plus[Times[-2, Sin[Slot[1]]], Slot[1]]], 1.89549]]]]");
    run_test("Abs[N[Reduce[Sin[x] > x/2, x, Reals][[2, 5]], 25] - 1.895494267033980947144036`25] < 10^-22",
             "True");
    run_test("Reduce[Cos[x] == x, x, Reals]",
             "Equal[x, Root[List[Function[Plus[Times[-1, Cos[Slot[1]]], Slot[1]]], 0.739085]]]");
    run_test("Abs[N[Reduce[Cos[x] == x, x, Reals][[2]], 30] - "
             "0.739085133215160641655312087674`30] < 10^-27", "True");
    /* Exp: right tail certified by the monotone-derivative chain. */
    /* The Lambert breakpoints are exact (Solve inverts E^x == 3 x by W). */
    run_contains("Reduce[Exp[x] > 3 x, x, Reals]", "Less[x, Times[-1, ProductLog[Rational[-1, 3]]]]");
    run_contains("Reduce[Exp[x] > 3 x, x, Reals]", "ProductLog[-1, Rational[-1, 3]]");
    run_contains("Reduce[x^2 > Cos[x], x, Reals]", "0.824132");
    /* Bounded by the region constraint instead of a dominance bound; the two
     * unbounded end cells are decided without the residual (Kleene). */
    run_contains("Reduce[x Sin[x] < 1 && -5 < x < 5, x, Reals]", "Inequality[-5, Less, x");
    run_contains("Reduce[x Sin[x] < 1 && -5 < x < 5, x, Reals]", "2.7726");
    /* Exact rational roots, including multiple ones (multiplicity certified
     * by the first nonvanishing derivative). */
    run_test("Reduce[x + Sin[x] > 0, x, Reals]", "Greater[x, 0]");
    run_test("Reduce[Sin[x] > x, x, Reals]", "Less[x, 0]");
    run_test("Reduce[Sin[x] == x, x, Reals]", "Equal[x, 0]");
    run_test("Reduce[Sin[x] > x - x^3/6, x, Reals]", "Greater[x, 0]");
    run_test("Reduce[Cos[x] >= 1 - x^2/2, x, Reals]", "True");
    /* Truth agrees with the input at every sample point (independent check). */
    run_test("With[{r = Reduce[Sin[x] > x/2, x, Reals]}, "
             "And @@ Table[TrueQ[Sin[p] > p/2] === TrueQ[r /. x -> p], {p, -6.3, 6.3, 0.0137}]]",
             "True");
    run_test("With[{r = Reduce[Exp[x] > 3 x, x, Reals]}, "
             "And @@ Table[TrueQ[Exp[p] > 3 p] === TrueQ[r /. x -> p], {p, -3, 4, 0.0113}]]",
             "True");
    run_test("With[{r = Reduce[x Sin[x] < 1 && -5 < x < 5, x, Reals]}, "
             "And @@ Table[TrueQ[p Sin[p] < 1 && -5 < p < 5] === TrueQ[r /. x -> p], {p, -7, 7, 0.0131}]]",
             "True");
}

/* Root[{f, x0}] objects: numeric, refinable, comparable, validated. */
/* Reduce input normalisation: Not folds into binary relations (Refine sends
 * A && !P), Re/Im/Conjugate of real variables are ComplexExpanded over Reals,
 * and a residual that vanishes on a whole interval is decided cell by cell
 * instead of burning the isolation budget. */
static void test_reduce_input_normalisation(void) {
    run_test("Reduce[-Pi/2 < x < Pi/2 && !(Cos[x] > 0), {x}, Reals]", "False");
    run_test("Refine[Cos[x] > 0, -Pi/2 < x < Pi/2]", "True");
    run_test("Reduce[-Pi/2 < x < Pi/2 && Not[-Pi < Im[2 I x] && Im[2 I x] <= Pi], {x}, Reals]",
             "False");
    run_test("Reduce[0 < x < 1/2 && ArcCos[1 - 2 x^2] != 2 ArcSin[x], x, Reals]", "False");
    run_test("Simplify[ArcCos[1 - 2 x^2] - 2 ArcSin[x], 0 < x < 1/2]", "0");
    run_test("Simplify[Sqrt[Exp[2 I x]] - Exp[I x], -Pi/2 < x < Pi/2]", "0");
    run_test("Head[Reduce[Sin[x] > 0, x, Reals]]", "Reduce");
}

/* A Root printed at six digits (or typed by hand) still certifies: the
 * window widens while interval Newton keeps the root unique, and the body is
 * canonicalised so a re-read Root is SameQ to the original. */
/* A same-operator chain parses to the variadic head (1 < x < 4 is
 * Less[1, x, 4]); the solvers read it as the Inequality it abbreviates. */
static void test_variadic_chain_constraints(void) {
    run_test("Reduce[1 < x < 4, x, Integers]", "Or[Equal[x, 2], Equal[x, 3]]");
    run_test("Reduce[0 < x < 1 && x^2 > 1/4, x]", "Inequality[Rational[1, 2], Less, x, Less, 1]");
    run_test("Solve[2^x + 3^y == 5 && 0 <= x <= 10 && 0 <= y <= 10, {x, y}, Integers]",
             "List[List[Rule[x, 2], Rule[y, 0]], List[Rule[x, 1], Rule[y, 1]]]");
    run_test("FindInstance[1 < x < 3, x, Integers]", "List[List[Rule[x, 2]]]");
    run_test("Maximize[{x (1 - x), 0 <= x <= 1}, x]",
             "List[Rational[1, 4], List[Rule[x, Rational[1, 2]]]]");
}

static void test_transcendental_root_readback(void) {
    run_test("Abs[N[Root[{#1 - 2 Sin[#1] &, 1.89549}], 20] - 1.8954942670339809471`20] < 10^-18",
             "True");
    run_test("Abs[N[Root[{#1 - 2 Sin[#1] &, 1.9}], 20] - 1.8954942670339809471`20] < 10^-18",
             "True");
    run_test("Check[Root[{#1 - 2 Sin[#1] &, 1.5}], caught]", "caught");
    /* Compared as printed text: a Reduce interval Inequality[a, Less, x, Less, b]
     * prints as a < x < b, which reads back as the variadic Less[a, x, b]. */
    run_test("With[{r = Reduce[Sin[x] > x/2, x, Reals]}, "
             "ToString[ToExpression[ToString[r, InputForm]], InputForm] === ToString[r, InputForm]]",
             "True");
}

static void test_transcendental_root_object(void) {
    run_test("NumericQ[Root[{-Sin[#1] + #1/2 &, 1.8954942670339809}]]", "True");
    run_test("Root[{-Sin[#1] + #1/2 &, 1.8954942670339809}] > 1", "True");
    run_test("Abs[N[Root[{-Sin[#1] + #1/2 &, 1.8954942670339809}], 30] - "
             "1.89549426703398094714403573809`30] < 10^-27", "True");
    /* x0 is canonicalised to the nearest machine number of the root ... */
    run_test("Root[{Cos[#1] - #1 &, 0.739085133}][[1, 2]] == 0.7390851332151607", "True");
    /* ... and an x0 that is not at a root is Root::invrt (Check sees it). */
    run_test("Check[Root[{Cos[#1] - #1 &, 0.7}], caught]", "caught");
    run_test("Quiet[Root[{Cos[#1] - #1 &, 0.7}]]",
             "Root[List[Function[Plus[Cos[Slot[1]], Times[-1, Slot[1]]]], 0.7]]");
}

/* Evaluate `input`, capturing the real stderr fd into a temp file, and report
 * whether the `Solve::ifun` advisory was emitted.  Restores stderr before
 * returning so a later assertion failure still prints.  Uses POSIX dup/dup2
 * (test binaries build with the compiler default dialect, not -std=c99). */
static bool emits_solve_ifun(const char* input) {
    fflush(stderr);
    int   saved = dup(fileno(stderr));
    FILE* cap   = tmpfile();
    ASSERT(saved >= 0 && cap != NULL);
    dup2(fileno(cap), fileno(stderr));

    Expr* e   = parse_expression(input);
    Expr* res = evaluate(e);
    expr_free(res);
    expr_free(e);

    fflush(stderr);
    dup2(saved, fileno(stderr));   /* restore the original stderr */
    close(saved);

    rewind(cap);
    char   buf[8192];
    size_t n = fread(buf, 1, sizeof(buf) - 1, cap);
    buf[n] = '\0';
    fclose(cap);
    return strstr(buf, "Solve::ifun") != NULL;
}

/* Regression (reported 2026-09-03): Reduce is by definition the
 * complete-solution path, so an internal Solve invoked by Reduce must NOT emit
 * "Solve::ifun ... use Reduce for complete solution information" -- advice that
 * is self-contradictory when the caller already is Reduce.  The guard is
 * message-specific and scoped to Reduce: a bare Solve over the same kernel must
 * still emit it, and genuine Solve diagnostics (svars/nsdim/...) are untouched. */
static void test_no_ifun_message(void) {
    /* The reported case, and the general inverse-function trig/exp surface. */
    ASSERT(!emits_solve_ifun("Reduce[Sin[x + y] - Sin[x - 2 y] == 0, y]"));
    ASSERT(!emits_solve_ifun("Reduce[Sin[x] == 1/2, x]"));
    ASSERT(!emits_solve_ifun("Reduce[Cos[x] == 1/2, x]"));
    ASSERT(!emits_solve_ifun("Reduce[Exp[t] == 3, t]"));

    ASSERT(!emits_solve_ifun("Reduce[x Exp[x] == 1, x]"));

    /* Scoping: a bare Solve that takes a principal branch STILL emits the
     * advisory, and the scope is popped so a Solve *after* a Reduce is
     * unaffected. */
    ASSERT(emits_solve_ifun("Solve[x Exp[x] == 1, x]"));
    ASSERT(emits_solve_ifun("Solve[x^p == y, x]"));
    /* A complete C[k] family is no inverse-function answer: no advisory, as
     * the reference (#179). */
    ASSERT(!emits_solve_ifun("Solve[Sin[x] == 1/2, x]"));
    ASSERT(!emits_solve_ifun("Solve[Cos[x] == 1/2, x]"));
    ASSERT(!emits_solve_ifun("Solve[Exp[3 x] == 2, x]"));
    ASSERT(!emits_solve_ifun("Solve[E^(0.3 x) == 5.5, x]"));
    ASSERT(!emits_solve_ifun("Solve[2.5 Sin[y] + 0.4 Cos[2. x] == 0.4, y]"));
    printf("PASS: Reduce suppresses Solve::ifun; bare Solve retains it\n");
}

/* Issue #161: a solver reads an equation between lists as the equations
 * between their elements -- {a, b} == {c, d} is a == c && b == d, recursively,
 * a non-list member broadcast, lists of unequal length False.  Expected values
 * are the reference kernel's answers. */
static void test_list_equations_thread(void) {
    /* The reference orders this conjunction x == 1 && y == 2; Reduce over the
     * Complexes orders a solved linear system last variable first (also for
     * the plain x == 1 && y == 2), so the members are compared as a set. */
    run_test("Sort[List @@ Reduce[{x, y} == {1, 2}, {x, y}]]", "List[Equal[x, 1], Equal[y, 2]]");
    run_test("Sort[List @@ Reduce[{x, y} == 0, {x, y}]]", "List[Equal[x, 0], Equal[y, 0]]");
    run_test("Sort[List @@ Reduce[{x, y} == {1, 2} == {z, w}, {x, y, z, w}]]",
             "List[Equal[w, 2], Equal[x, 1], Equal[y, 2], Equal[z, 1]]");
    run_test("Reduce[{x, y} == {1, 2}, {x, y}, Reals]", "And[Equal[x, 1], Equal[y, 2]]");
    run_test("Reduce[{x, y} == {1, 2}, {x, y}, Integers]", "And[Equal[x, 1], Equal[y, 2]]");
    run_test("Reduce[{x, y} == {1, 2, 3}, {x, y}]", "False");
    run_test("Reduce[{{x, y}, {z, w}} == {{1, 2}, {3}}, {x, y, z, w}]", "False");
    run_test("Reduce[{x, y} == {1, 2} || x == 3, {x, y}]",
             "Or[And[Equal[y, 2], Equal[x, 1]], Equal[x, 3]]");
    run_test("Reduce[{x, y} == {1, 2} || {x, y} == {3, 4}, {x, y}]",
             "Or[And[Equal[y, 2], Equal[x, 1]], And[Equal[y, 4], Equal[x, 3]]]");
    /* Unequal between lists of unequal length always holds */
    run_test("Reduce[{x, y} != {1, 2, 3}, {x, y}]", "True");
    /* a threaded Unequal is the Or of the elementwise Unequals */
    run_same("Reduce[{x, y} != {1, 2}, {x, y}, Reals]", "Reduce[x != 1 || y != 2, {x, y}, Reals]");
    run_same("Reduce[{x, y} != 0, {x, y}, Reals]", "Reduce[x != 0 || y != 0, {x, y}, Reals]");
}

/* Issue #157: with no domain, only the quantities appearing algebraically in
 * an inequality are real.  Reference values (in comments where Mathilda's
 * form differs but is equivalent):
 *   Reduce[3^(x + 2) > 3^x]  -> Element[3^x, Reals] && 3^(2 + x) > 3^x
 *   Reduce[x^2 > -1]         -> Element[x, Reals]
 *   Reduce[Exp[x] > 0]       -> E^x > 0
 *   Reduce[E^x + 1 > E^x]    -> Element[E^x, Reals]
 *   Reduce[Abs[x] > 1]       -> Abs[x] > 1;  Reduce[Sin[x] > 2] -> Sin[x] > 2
 *   Reduce[Floor[x] > 1]     -> Floor[x] > 1; Reduce[Max[x, 1] > 2] unchanged
 *   Reduce[x^2 + y^2 > -1]   -> Element[x | y, Reals]
 *   Reduce[x^2 == -1 && y > 0] -> y > 0 && (x == -I || x == I)
 *   Resolve[ForAll[x, 3^(x + 2) > 3^x]] stays unevaluated. */
static void test_cx_default_domain_ineq(void) {
    run_test("Reduce[3^(x + 2) > 3^x] === (3^x < 3^(2 + x))", "True");
    run_test("Reduce[3^(x + 2) > 3^x, x, Reals]", "True");
    run_test("Reduce[x^2 > -1]", "Element[x, Reals]");
    run_test("Reduce[x^2 > -1, x]", "Element[x, Reals]");
    run_test("Reduce[x^2 >= 0]", "Element[x, Reals]");
    run_test("Reduce[x^2 > 1] === (x < -1 || x > 1)", "True");
    run_test("Reduce[Exp[x] > 0]", "Greater[Power[E, x], 0]");
    run_test("Reduce[Exp[x] > 0, x, Reals]", "True");
    run_test("Reduce[Exp[x] + 1 > Exp[x]]", "Element[Power[E, x], Reals]");
    run_test("Reduce[2^x > 0]", "Greater[Power[2, x], 0]");
    run_test("Reduce[Abs[x] > 1]", "Greater[Abs[x], 1]");
    run_test("Reduce[Sin[x] > 2]", "Greater[Sin[x], 2]");
    run_test("Reduce[Floor[x] > 1]", "Greater[Floor[x], 1]");
    run_test("Reduce[Sqrt[x] > 1]", "Greater[x, 1]");
    run_test("Reduce[x^2 + y^2 > -1]", "And[Element[x, Reals], Element[y, Reals]]");
    run_test("Reduce[x^2 == -1 && y > 0] === ((x == -I || x == I) && y > 0)", "True");
    run_test("Reduce[x > 0 || Exp[y] > 1] === (x > 0 || E^y > 1)", "True");
    run_test("Reduce[x Exp[x] > 1]", "Greater[x, ProductLog[1]]");
    run_test("Head[Resolve[ForAll[x, 3^(x + 2) > 3^x]]]", "Resolve");
    run_test("Resolve[ForAll[x, x^2 + 1 > 0]]", "True");
}

/* Complex variables constrained through Re/Im/Abs/Arg/Conjugate, or through
 * a non-algebraic term of an inequality next to an equation, stay complex
 * (reduce_cxmixed.c).  Three strategies: equations first (with families in
 * C[k], their periodic residues, real variables and variables the equations
 * leave free), realification x = a + I b, and a single ranged quantity. */
static void test_cx_relations_on_real_functions(void) {
    /* equations first: finite values and families */
    run_test("Reduce[Exp[x] == 1 && -10 < Im[x] < 10, x] === (x == -2 I Pi || x == 0 || x == 2 I Pi)", "True");
    run_test("Reduce[Exp[x] == 1 && Abs[x] < 10, x] === (x == -2 I Pi || x == 0 || x == 2 I Pi)", "True");
    run_test("Reduce[x^2 == -1 && Im[x] > 0, x]", "Equal[x, Complex[0, 1]]");
    run_test("Reduce[x^2 == -4 && Abs[x] < 3, x] === (x == -2 I || x == 2 I)", "True");
    run_test("Reduce[x^4 == 1 && Arg[x] > 0, x] === (x == -1 || x == I)", "True");
    run_test("Reduce[Exp[x] == 1 && Im[x] > 0, x] === (Element[C[1], Integers] && C[1] >= 1 && x == 2 I Pi C[1])", "True");
    run_test("Reduce[Exp[x] == 2 && Abs[Im[x]] < 4, x]", "Equal[x, Log[2]]");
    run_test("Reduce[x^2 == -1 && y^2 == -4 && Im[x] > 0 && Im[y] < 0, {x, y}] === (x == I && y == -2 I)", "True");
    run_test("Reduce[x^2 == -1 && Im[x] < y && y < 0, {x, y}]", "And[Equal[x, Complex[0, -1]], Inequality[-1, Less, y, Less, 0]]");
    run_test("Reduce[Exp[x] == 1 && Im[x] != 0 && Abs[x] < 10, x] === (x == -2 I Pi || x == 2 I Pi)", "True");
    run_test("Reduce[Exp[x] == 1 && Im[x] >= 0 && Re[x] == 0, x] === (Element[C[1], Integers] && C[1] >= 0 && x == 2 I Pi C[1])", "True");
    run_test("Reduce[Exp[x] == 1 && Re[x] == 0, x] === (Element[C[1], Integers] && x == 2 I Pi C[1])", "True");
    run_test("Reduce[{Exp[x] == 1, Im[x] > 0, Im[x] < 7}, x]", "Equal[x, Times[Complex[0, 2], Pi]]");
    run_test("Reduce[Exp[x] == 1 && Im[x] > a, x] === (Element[C[1], Integers] && C[1] > a/(2 Pi) && x == 2 I Pi C[1])", "True");
    run_test("Reduce[Exp[x] == 1 && -10 < Im[x] < 10, x, Complexes] === (x == -2 I Pi || x == 0 || x == 2 I Pi)", "True");
    /* families with real variables, free and coupled */
    run_test("Reduce[Exp[x] == 1 && Im[x] > 0 && y > 0, {x, y}] === "
             "(Element[C[1], Integers] && C[1] >= 1 && y > 0 && x == 2 I Pi C[1])", "True");
    run_test("Reduce[Exp[x] == 1 && Im[x] < y && y < 7, {x, y}]",
             "And[Element[C[1], Integers], LessEqual[C[1], 1], Inequality[Times[2, Pi, C[1]], Less, y, Less, 7], "
             "Equal[x, Times[Complex[0, 2], Pi, C[1]]]]");
    /* a relation asserting a non-real-valued term real: periodic residues */
    run_test("Reduce[Exp[x] == 1 && Exp[x/2] > 0, x] === (Element[C[1], Integers] && x == 4 I Pi C[1])", "True");
    run_test("Reduce[Exp[x] == 1 && Exp[x/2] > 0 && Abs[x] < 20, x] === (x == -4 I Pi || x == 0 || x == 4 I Pi)", "True");
    run_test("Reduce[Exp[x] == 1 && Exp[x/3] != 1 && Abs[x] < 13, x] === "
             "(x == -4 I Pi || x == -2 I Pi || x == 2 I Pi || x == 4 I Pi)", "True");
    /* two families, coupled through their imaginary parts */
    run_test("Reduce[Exp[x] == 1 && Exp[y] == 1 && Im[x] + Im[y] == 0 && Abs[x] < 7 && Abs[y] < 7, {x, y}] === "
             "(x == -2 I Pi && y == 2 I Pi || x == 0 && y == 0 || x == 2 I Pi && y == -2 I Pi)", "True");
    /* variables the equations leave free */
    run_test("Reduce[x == y + 1 && Im[x] > 0, {x, y}] === (x == 1 + y && Im[y] > 0)", "True");
    run_test("Reduce[x^2 == y && Im[x] > 0, {x, y}] === (y == x^2 && Im[x] > 0)", "True");
    /* Boolean structure */
    run_test("Reduce[Exp[x] == 1 || Im[x] > 0, x] === (Element[C[1], Integers] && x == 2 I Pi C[1] || Im[x] > 0)", "True");
    run_test("Reduce[(Exp[x] == 1 && Im[x] > 0) || (x^2 == -1 && Im[x] < 0), x] === "
             "(Element[C[1], Integers] && C[1] >= 1 && x == 2 I Pi C[1] || x == -I)", "True");
    /* realification: dependent quantities */
    run_test("Reduce[Abs[x] < 1 && Re[x] > 2, x]", "False");
    run_test("Reduce[Abs[x - 1] < 1 && Abs[x + 1] < 1, x]", "False");
    run_test("Reduce[Abs[x] == 1 && Re[x] == 0, x] === (x == -I || x == I)", "True");
    run_test("Reduce[x Conjugate[x] == 1 && Im[x] == 0, x] === (x == -1 || x == 1)", "True");
    run_test("Reduce[Re[x] == 0 && Im[x] > 0, x] === (Re[x] == 0 && Im[x] > 0)", "True");
    /* a single ranged quantity */
    run_test("Reduce[Abs[x] == -1, x]", "False");
    run_test("Reduce[Arg[x] > 4, x]", "False");
    run_test("Reduce[Abs[x] == 1, x]", "Equal[Abs[x], 1]");
    run_test("Reduce[Re[x] == 1, x]", "Equal[Re[x], 1]");
    /* integers of a real interval with irrational endpoints */
    run_test("Reduce[Pi k > 1, k, Integers]", "GreaterEqual[k, 1]");
    run_test("Reduce[k < Sqrt[2] || k > 2 Pi, k, Integers] === (k <= 1 || k >= 7)", "True");
    run_test("Reduce[2 Pi Abs[a] < 7 && 2 Pi Abs[b] < 7 && 2 Pi a + 2 Pi b == 0, {a, b}, Integers] === "
             "(a == -1 && b == 1 || a == 0 && b == 0 || a == 1 && b == -1)", "True");
    /* Fourier-Motzkin over exact real constants */
    run_test("Reduce[Pi k < y && y < 7, {k, y}, Reals]",
             "And[Less[k, Times[7, Power[Pi, -1]]], Inequality[Times[k, Pi], Less, y, Less, 7]]");
    /* equation blocks sharing no variable */
    run_test("Reduce[Exp[x] == 1 && Exp[y] == 1, {x, y}] === "
             "(Element[C[1], Integers] && Element[C[2], Integers] && x == 2 I Pi C[1] && y == 2 I Pi C[2])", "True");
}

/* The real root Surd[g, n] through an auxiliary unknown under Exists; the
 * principal power x^(1/3) of a negative x stays non-real over the Reals.
 * Expected values are the reference's. */
static void test_surd_real_root(void) {
    run_test("Reduce[Surd[x, 3] == -1, x]", "Equal[x, -1]");
    run_test("Reduce[Surd[x, 3] < -1, x, Reals]", "Less[x, -1]");
    run_test("Reduce[Surd[x, 2] < 2, x, Reals]", "Inequality[0, LessEqual, x, Less, 4]");
    run_test("Reduce[Surd[x^2, 3] == -4, x]", "False");
    run_test("Reduce[Surd[x, 3] == x, x]", "Or[Equal[x, -1], Equal[x, 0], Equal[x, 1]]");
    run_test("Reduce[x^(1/3) == -1, x, Reals]", "False");
    run_test("Reduce[x^(2/3) == 4, x, Reals]", "Equal[x, 8]");
}

/* ------------------------------------------------------------------ *
 *  Principal-branch inverses over the default (Complexes) domain.     *
 *                                                                     *
 *  A single equation built from holomorphic heads (Log, radicals,     *
 *  inverse trig/hyperbolic, ProductLog) used to be force-routed to the *
 *  real sign diagram, which cannot see a non-real solution:           *
 *  Reduce[Log[x] == I Pi, x] was False (Log[-1] == I Pi).  It now     *
 *  stays on the Complexes path and is inverted by Solve, which keeps  *
 *  a root only when the right side lies in the inverse's range.       *
 * ------------------------------------------------------------------ */

/* Every root x == v in the Reduce answer satisfies resid(v) == 0, and there
 * is at least one. */
static void run_roots_satisfy(const char* reduce_call, const char* resid) {
    char buf[1024];
    snprintf(buf, sizeof buf,
             "With[{vs = Cases[{%s}, Equal[x, v_] :> v, Infinity]}, "
             "Length[vs] > 0 && And @@ (PossibleZeroQ[(%s) /. x -> #] & /@ vs)]",
             reduce_call, resid);
    run_test(buf, "True");
}

static void test_principal_branch_ranges(void) {
    /* Log: x == E^c iff -Pi < Im[c] <= Pi (both boundaries). */
    run_test("Reduce[Log[x] == I Pi, x]", "Equal[x, -1]");
    run_roots_satisfy("Reduce[Log[x] == I Pi, x]", "Log[x] - I Pi");
    run_test("Reduce[Log[x] == -I Pi, x]", "False");
    run_test("PossibleZeroQ[Log[E^(-I Pi)] + I Pi]", "False");   /* the candidate fails */
    run_test("Reduce[Log[x] == 2 + I Pi/2, x]", "Equal[x, Times[Complex[0, 1], Power[E, 2]]]");
    run_roots_satisfy("Reduce[Log[x] == 2 + I Pi/2, x]", "Log[x] - 2 - I Pi/2");
    run_test("Reduce[Log[x] == I Pi + 1, x]", "Equal[x, Times[-1, E]]");
    run_roots_satisfy("Reduce[Log[x] == I Pi + 1, x]", "Log[x] - 1 - I Pi");
    run_test("Reduce[Log[x] == 1 - I Pi, x]", "False");
    run_test("Reduce[Log[x] == a, x]",
             "And[Inequality[Times[-1, Pi], Less, Im[a], LessEqual, Pi], Equal[x, Power[E, a]]]");
    run_test("Reduce[Log[x] == I Pi, x, Complexes]", "Equal[x, -1]");
    run_test("Reduce[Log[x] == I Pi, x, Reals]", "False");
    run_test("Reduce[Log[x]^2 == -1, x]",
             "Or[Equal[x, Power[E, Complex[0, -1]]], Equal[x, Power[E, Complex[0, 1]]]]");
    run_roots_satisfy("Reduce[Log[x]^2 == -1, x]", "Log[x]^2 + 1");
    run_test("Reduce[Log[x^2] == I Pi, x]", "Or[Equal[x, Complex[0, -1]], Equal[x, Complex[0, 1]]]");
    run_roots_satisfy("Reduce[Log[x^2] == I Pi, x]", "Log[x^2] - I Pi");
    run_test("Reduce[Log[x^2] == -I Pi, x]", "False");

    /* ArcSin / ArcCos: the vertical strip with half of each edge. */
    run_test("Reduce[ArcSin[x] == Pi/2 + I, x]", "False");
    run_test("Reduce[ArcSin[x] == -Pi/2 + I, x]", "Equal[x, Times[-1, Cosh[1]]]");
    run_roots_satisfy("Reduce[ArcSin[x] == -Pi/2 + I, x]", "ArcSin[x] + Pi/2 - I");
    run_test("Reduce[ArcSin[x] == 2, x]", "False");
    run_test("Reduce[ArcCos[x] == I, x]", "Equal[x, Cosh[1]]");
    run_roots_satisfy("Reduce[ArcCos[x] == I, x]", "ArcCos[x] - I");
    run_test("Reduce[ArcCos[x] == -I, x]", "False");
    run_test("Reduce[ArcCos[x] == Pi, x]", "Equal[x, -1]");

    /* ArcTan: the edges are Re == -Pi/2 with Im < 0 and Re == Pi/2 with
     * Im > 0 (ArcTan[2 I] = Pi/2 + I Log[3]/2); they were swapped. */
    run_test("Reduce[ArcTan[x] == Pi/2, x]", "False");
    run_test("Reduce[ArcTan[x] == 1, x]", "Equal[x, Tan[1]]");
    run_test("Reduce[ArcTan[x] == -Pi/2 + I, x]", "False");
    run_test("Reduce[ArcTan[x] == -Pi/2 - I, x]", "Equal[x, Times[Complex[0, -1], Coth[1]]]");
    run_roots_satisfy("Reduce[ArcTan[x] == -Pi/2 - I, x]", "ArcTan[x] + Pi/2 + I");
    run_test("Reduce[ArcTan[x] == a, x]",
             "And[Or[And[Equal[Re[a], Times[Rational[-1, 2], Pi]], Less[Im[a], 0]], "
             "Inequality[Times[Rational[-1, 2], Pi], Less, Re[a], Less, Times[Rational[1, 2], Pi]], "
             "And[Equal[Re[a], Times[Rational[1, 2], Pi]], Greater[Im[a], 0]]], Equal[x, Tan[a]]]");

    /* Principal radicals: Sqrt reaches Re > 0 and the upper imaginary axis. */
    run_test("Reduce[Sqrt[x] == I, x]", "Equal[x, -1]");
    run_roots_satisfy("Reduce[Sqrt[x] == I, x]", "Sqrt[x] - I");
    run_test("Reduce[Sqrt[x] == -I, x]", "False");
    run_test("Reduce[Sqrt[x] == 1 + I, x]", "Equal[x, Complex[0, 2]]");
    run_test("Reduce[Sqrt[x] == -1, x]", "False");
    /* A parametric root Solve cannot verify carries its residual check. */
    run_test("Reduce[Sqrt[x] == a, x]",
             "And[Equal[0, Plus[Times[-1, a], Power[Power[a, 2], Rational[1, 2]]]], Equal[x, Power[a, 2]]]");
    run_test("Reduce[x^(1/3) == E^(I Pi/3), x]", "Equal[x, -1]");
    run_test("Reduce[x^(1/3) == E^(-I Pi/3), x]", "False");
    run_test("Reduce[x^(1/3) == -1, x]", "False");

    /* ProductLog: W_k[w E^w] == w decides the range of branch k. */
    run_test("Reduce[ProductLog[x] == -1, x]", "Equal[x, Times[-1, Power[E, -1]]]");
    run_test("Reduce[ProductLog[x] == -2, x]", "False");
    run_test("Reduce[ProductLog[x] == I Pi/2, x]", "Equal[x, Times[Rational[-1, 2], Pi]]");
    run_roots_satisfy("Reduce[ProductLog[x] == I Pi/2, x]", "ProductLog[x] - I Pi/2");
    run_test("Reduce[ProductLog[x] == -I Pi/2, x]", "False");
    run_test("Reduce[ProductLog[x] == -1 + I, x]", "False");
    run_test("Reduce[ProductLog[-1, x] == -2, x]", "Equal[x, Times[-2, Power[E, -2]]]");
    run_roots_satisfy("Reduce[ProductLog[-1, x] == -2, x]", "ProductLog[-1, x] + 2");

    /* Inverse hyperbolics: a value off the principal range has no preimage. */
    run_test("Reduce[ArcCosh[x] == -1, x]", "False");
    run_test("Reduce[ArcSinh[x] == I Pi, x]", "False");
    run_test("Reduce[ArcCosh[x] == I Pi, x]", "Equal[x, -1]");
    run_roots_satisfy("Reduce[ArcCosh[x] == I Pi, x]", "ArcCosh[x] - I Pi");

    /* A branch-point probe (W_0 at -1/(2 Sqrt[E])) leaks no N::meprec. */
    run_test("Check[Reduce[ProductLog[x] == -1/2, x], \"msg\"]",
             "Equal[x, Times[Rational[-1, 2], Power[E, Rational[-1, 2]]]]");
}

/* As Solve: a pole both sides share stays excluded. */
static void test_shared_poles_excluded(void) {
    run_test("Reduce[1/x + x == 1/x, x]", "False");
    run_test("Reduce[x^2 + 1/(x - 1) == 1 + 1/(x - 1), x]", "Equal[x, -1]");
    run_test("Reduce[x^2 + 1/(x - 1) == 1 + 1/(x - 1), x, Reals]", "Equal[x, -1]");
    run_test("Reduce[x^2 + 1/(x - 2) == 1 + 1/(x - 2), x]", "Or[Equal[x, -1], Equal[x, 1]]");
}

int main(void) {
    symtab_init();
    core_init();

    TEST(test_cx_default_domain_ineq);
    TEST(test_cx_relations_on_real_functions);
    TEST(test_shared_poles_excluded);

    TEST(test_decides_true);
    TEST(test_decides_false);
    TEST(test_equations);
    TEST(test_equations_decline);
    TEST(test_complex_boolean);
    TEST(test_solve_mixed_list);
    TEST(test_zerodim_parameter_atoms);
    TEST(test_domain_and_inferred_vars);
    TEST(test_timeconstrained_preempt);
    TEST(test_sos_emptiness);
    TEST(test_transcendental_log_exp);
    TEST(test_principal_branch_ranges);
    TEST(test_trig_pair);
    TEST(test_periodic_conj_region);
    TEST(test_periodic_composite_region);
    TEST(test_trig_ineq_region);
    TEST(test_reals_parametric_families);
    TEST(test_reals_unknown_roots_decline);
    TEST(test_reals_transcendental_root_isolation);
    TEST(test_transcendental_root_object);
    TEST(test_reduce_input_normalisation);
    TEST(test_transcendental_root_readback);
    TEST(test_variadic_chain_constraints);
    TEST(test_no_ifun_message);
    TEST(test_list_equations_thread);
    TEST(test_real_inequalities);
    TEST(test_breakpoint_decline_leak_free);
    TEST(test_rational_inequalities);
    TEST(test_linear_systems);
    TEST(test_parametric_systems);
    TEST(test_parametric_systems_decline);
    TEST(test_integer_domain);
    TEST(test_rational_domain);
    TEST(test_inequality_defaults_reals);
    TEST(test_decline_soundness);
    TEST(test_element_domain);
    TEST(test_complex_valued_inequalities);
    TEST(test_real_functions);
    TEST(test_piecewise_functions);
    TEST(test_cad_real);
    TEST(test_cad_nvar);
    TEST(test_cad_well_oriented);
    TEST(test_cad_algebraic_fibre);
    TEST(test_quantifiers_decision);
    TEST(test_quantifiers_parametric);
    TEST(test_quantifiers_multivar);
    TEST(test_quantifiers_decline);
    TEST(test_quantifiers_bounded_alternation);
    TEST(test_epsilon_delta);
    TEST(test_rational_denominator_clearing);
    TEST(test_chained_inequality_abs);
    TEST(test_logical_expand);
    TEST(test_find_instance);
    TEST(test_cylindrical_decomposition);
    TEST(test_wb_constant_atoms);
    TEST(test_wb_logic_fold);
    TEST(test_wb_atom_emit);
    TEST(test_wb_logic_expand);
    TEST(test_wb_unsupported);

    TEST(test_options_registered);
    TEST(test_option_cubics);
    TEST(test_option_quartics);
    TEST(test_option_modulus);
    TEST(test_option_generatedparameters);
    TEST(test_option_backsubstitution);
    TEST(test_option_workingprecision);
    TEST(test_option_method);
    TEST(test_option_peeling);
    TEST(test_surd_real_root);

    printf("All reduce tests passed!\n");
    return 0;
}
