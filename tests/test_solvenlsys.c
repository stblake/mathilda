/*
 * test_solvenlsys.c
 *
 * Unit tests for the nonlinear polynomial-system specialist
 * `Solve`SolveNonlinearSystem` (src/solvenlsys.c), reached through the
 * public `Solve` router for non-affine systems of polynomial equations.
 *
 * Outputs are compared against FullForm strings, so the canonical
 * solution representation (List[List[Rule[var, val], ...], ...]) is
 * asserted exactly.  Solution order matches the lex-Gröbner triangular
 * back-substitution; when the order changes intentionally, update the
 * strings.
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

/* Symmetric 2x2: x y == 1, x + y == 3  ->  golden-ratio conjugate pair. */
static void test_symmetric_pair(void) {
    run_test("Solve[x y == 1 && x + y == 3, {x, y}]",
        "List["
          "List[Rule[x, Times[Rational[1, 2], Plus[3, Times[-1, Power[5, Rational[1, 2]]]]]], "
               "Rule[y, Times[Rational[1, 2], Plus[3, Power[5, Rational[1, 2]]]]]], "
          "List[Rule[x, Times[Rational[1, 2], Plus[3, Power[5, Rational[1, 2]]]]], "
               "Rule[y, Times[Rational[1, 2], Plus[3, Times[-1, Power[5, Rational[1, 2]]]]]]]]");
}

/* Circle meets the diagonal:  x^2 + y^2 == 1, x == y  ->  +-1/Sqrt[2]. */
static void test_circle_diagonal(void) {
    run_test("Solve[x^2 + y^2 == 1 && x == y, {x, y}]",
        "List["
          "List[Rule[x, Times[-1, Power[2, Rational[-1, 2]]]], "
               "Rule[y, Times[-1, Power[2, Rational[-1, 2]]]]], "
          "List[Rule[x, Power[2, Rational[-1, 2]]], "
               "Rule[y, Power[2, Rational[-1, 2]]]]]");
}

/* Inconsistent system  ->  {}. */
static void test_inconsistent(void) {
    run_test("Solve[x^2 + y^2 == 1 && x^2 + y^2 == 2, {x, y}]",
             "List[]");
}

/* Complex solutions over the default domain (Complexes). */
static void test_complex_default(void) {
    /* x = y = -+ I/Sqrt[2], both components in the one canonical radical
     * form Complex[0, -+1] 2^(-1/2) (radcanon.c), as in the reference.
     * Before v0.6697 y came out rationalised, Complex[0, -+1/2] 2^(1/2). */
    run_test("Solve[x^2 + y^2 == -1 && x == y, {x, y}]",
        "List["
          "List[Rule[x, Times[Complex[0, -1], Power[2, Rational[-1, 2]]]], "
               "Rule[y, Times[Complex[0, -1], Power[2, Rational[-1, 2]]]]], "
          "List[Rule[x, Times[Complex[0, 1], Power[2, Rational[-1, 2]]]], "
               "Rule[y, Times[Complex[0, 1], Power[2, Rational[-1, 2]]]]]]");
}

/* Reals domain prunes the complex branch to {}. */
static void test_reals_drop(void) {
    run_test("Solve[x^2 + y^2 == -1 && x == y, {x, y}, Reals]",
             "List[]");
}

/* Integers domain:  x y == 6, x + y == 5  ->  {3,2} and {2,3}. */
static void test_integers(void) {
    run_test("Solve[x y == 6 && x + y == 5, {x, y}, Integers]",
             "List[List[Rule[x, 2], Rule[y, 3]], "
                  "List[Rule[x, 3], Rule[y, 2]]]");
}

/* Mixed: quadratic in x, linear in y. */
static void test_quadratic_and_linear(void) {
    run_test("Solve[x^2 == 4 && y == x + 1, {x, y}]",
             "List[List[Rule[x, -2], Rule[y, -1]], "
                  "List[Rule[x, 2], Rule[y, 3]]]");
}

/* Circle and hyperbola: four real intersection points. */
static void test_circle_hyperbola(void) {
    run_test("Solve[x^2 + y^2 == 25 && x^2 - y^2 == 7, {x, y}]",
             "List[List[Rule[x, -4], Rule[y, -3]], "
                  "List[Rule[x, -4], Rule[y, 3]], "
                  "List[Rule[x, 4], Rule[y, -3]], "
                  "List[Rule[x, 4], Rule[y, 3]]]");
}

/* Three variables (elementary symmetric): permutations of {1,2,3}. */
static void test_three_var_symmetric(void) {
    run_test("Solve[x + y + z == 6 && x y z == 6 && x^2 + y^2 + z^2 == 14, {x, y, z}]",
             "List[List[Rule[x, 1], Rule[y, 2], Rule[z, 3]], List[Rule[x, 1], Rule[y, 3], Rule[z, 2]], List[Rule[x, 2], Rule[y, 1], Rule[z, 3]], List[Rule[x, 2], Rule[y, 3], Rule[z, 1]], List[Rule[x, 3], Rule[y, 1], Rule[z, 2]], List[Rule[x, 3], Rule[y, 2], Rule[z, 1]]]");
}

/* List-form (not And) of equations is accepted too. */
static void test_list_form(void) {
    run_test("Solve[{x^2 + y^2 == 1, x - y == 0}, {x, y}]",
        "List["
          "List[Rule[x, Times[-1, Power[2, Rational[-1, 2]]]], "
               "Rule[y, Times[-1, Power[2, Rational[-1, 2]]]]], "
          "List[Rule[x, Power[2, Rational[-1, 2]]], "
               "Rule[y, Power[2, Rational[-1, 2]]]]]");
}

/* Positive-dimensional ideal from a multi-equation SYSTEM (infinitely
 * many solutions): left unevaluated (head stays Solve), Solve::nsdim
 * emitted.  A conjunction never takes the single-equation-multivariable
 * fallback (which handles a lone equation like x^2 - y^2 == 0, solving
 * it for one variable as {{x -> -Sqrt[y^2]}, {x -> Sqrt[y^2]}}). */
static void test_positive_dimensional(void) {
    run_test("Solve[x^2 - y^2 == 0 && x - y == 0, {x, y}]",
             "Solve[And[Equal[Plus[Power[x, 2], Times[-1, Power[y, 2]]], 0], "
                       "Equal[Plus[x, Times[-1, y]], 0]], "
                   "List[x, y]]");
}

/* Single equation in several variables: solved for the earliest-listed
 * variable it is polynomial in, treating the rest as parameters -- an
 * explicit rule (Solve's job), not a Reduce-style case split. */
static void test_single_eq_multivar(void) {
    /* x y == 1  ->  x -> 1/y. */
    run_test("Solve[x y == 1, {x, y}]",
             "List[List[Rule[x, Power[y, -1]]]]");
    /* Sin[x] + y == 0: x is not polynomial, so solve for the next
     * variable y  ->  y -> -Sin[x]. */
    run_test("Solve[Sin[x] + y == 0, {x, y}]",
             "List[List[Rule[y, Times[-1, Sin[x]]]]]");
}

/* Non-polynomial system (transcendental head): left unevaluated. */
static void test_non_polynomial(void) {
    run_test("Solve[Sin[x] + y == 0 && x + y == 1, {x, y}]",
             "Solve[And[Equal[Plus[y, Sin[x]], 0], Equal[Plus[x, y], 1]], List[x, y]]");
}

/* Regression (v0.6954): a system with a variable inside a transcendental or
 * radical kernel.  The parametric Gröbner path took Log[k2] for one more
 * coefficient-field indeterminate, so a - Log[k2] was a nonzero constant, the
 * basis collapsed to {1} and Solve returned {} -- a claim of no solutions for
 * systems each of whose equations solves alone.  solvenlsys now declines
 * non-polynomial input and Solve eliminates one variable at a time, keeping
 * the single-equation answer forms (ConditionalExpression included). */
static void test_transcendental_system_by_elimination(void) {
    /* The characteristic curves DSolve inverts for its constants. */
    run_test("Solve[{Y1 == x k1, Y2 == Log[x + k2]}, {k1, k2}]",
        "List[List[Rule[k1, Times[Power[x, -1], Y1]], "
        "Rule[k2, ConditionalExpression[Plus[Power[E, Y2], Times[-1, x]], "
        "Inequality[Times[-1, Pi], Less, Im[Y2], LessEqual, Pi]]]]]");
    run_test("Solve[{a == Log[k2], b == k1}, {k1, k2}]",
        "List[List[Rule[k1, b], Rule[k2, ConditionalExpression[Power[E, a], "
        "Inequality[Times[-1, Pi], Less, Im[a], LessEqual, Pi]]]]]");
    run_test("Quiet[Solve[{Y1 == x k1, Y2 == Exp[x + k2]}, {k1, k2}]]",
        "List[List[Rule[k1, Times[Power[x, -1], Y1]], "
        "Rule[k2, ConditionalExpression[Plus[Times[-1, x], "
        "Times[Complex[0, 2], Pi, C[1]], Log[Y2]], Element[C[1], Integers]]]]]");
    /* Triangular: the substituted root carries the earlier variable. */
    run_test("Solve[{y == x + k1, Log[k2 + y] == a}, {y, k2}]",
        "List[List[Rule[y, Plus[k1, x]], Rule[k2, ConditionalExpression["
        "Plus[Power[E, a], Times[-1, k1], Times[-1, x]], "
        "Inequality[Times[-1, Pi], Less, Im[a], LessEqual, Pi]]]]]");
    /* Three equations; a polynomial remainder goes back through the dispatcher. */
    run_test("Solve[{a == Log[k2], b == k1, k3 == k2 + k1}, {k1, k2, k3}]",
        "List[List[Rule[k1, b], Rule[k2, ConditionalExpression[Power[E, a], "
        "Inequality[Times[-1, Pi], Less, Im[a], LessEqual, Pi]]], "
        "Rule[k3, Plus[b, Power[E, a]]]]]");
    run_test("Solve[{k1 == 1, Log[k2] == k1}, {k1, k2}, Reals]",
        "List[List[Rule[k1, 1], Rule[k2, E]]]");
    run_test("Solve[{Sqrt[k1] == 2, k2 == k1}, {k1, k2}]",
        "List[List[Rule[k1, 4], Rule[k2, 4]]]");
    /* {} only on proof: an equation with no root, or a numeric contradiction. */
    run_test("Solve[{Sqrt[k1] == -2, k2 == k1}, {k1, k2}]", "List[]");
    run_test("Solve[{Exp[k1] == 0, k2 == 1}, {k1, k2}]", "List[]");
    run_test("Solve[{k1 == 1, Log[k2] == 2, k2 == 3}, {k1, k2}]", "List[]");
    run_test("Solve[{k1 == 1, k1 == 2}, {k1}]", "List[]");
    run_test("Solve[{Exp[k] == 0}, {k}]", "List[]");
    /* A parameter condition (Log[a] == b) is not a contradiction: unevaluated. */
    run_test("Solve[{k1 == a, Log[k1] == b}, {k1}]",
        "Solve[List[Equal[k1, a], Equal[Log[k1], b]], List[k1]]");
}

/* Regression: a purely linear system must keep taking the linear path
 * and produce the unique solution unchanged. */
/* Unexpanded / product forms: solvenlsys must Expand each equation before
 * GBPoly conversion (gb_from_expr's single-term parser cannot ingest
 * Power[Plus,k] / Times[Plus,...]).  Two circles meeting on their radical
 * axis: x = 1/2, y = +-Sqrt[3]/2. */
static void test_unexpanded_two_circles(void) {
    run_test("Solve[{x^2 + y^2 == 1, (x - 1)^2 + y^2 == 1}, {x, y}]",
        "List["
          "List[Rule[x, Rational[1, 2]], "
               "Rule[y, Times[Rational[-1, 2], Power[3, Rational[1, 2]]]]], "
          "List[Rule[x, Rational[1, 2]], "
               "Rule[y, Times[Rational[1, 2], Power[3, Rational[1, 2]]]]]]");
}

/* Product of sums == 0 combined with a linear constraint: the x+y=0 branch
 * contradicts x+y=2, leaving the single solution {1,1}. */
static void test_unexpanded_product(void) {
    run_test("Solve[{(x + y) (x - y) == 0, x + y == 2}, {x, y}]",
        "List[List[Rule[x, 1], Rule[y, 1]]]");
}

/* Parametric system: free symbols (here `a`) that are not solve variables are
 * coefficients in Q(params).  Routed through the RationalFunctions-coefficient
 * Gröbner engine and solved symbolically: x^2 == a, x + y == 0 -> x = +-Sqrt[a],
 * y = -/+Sqrt[a]. */
static void test_parametric_system(void) {
    run_test("Solve[{x^2 == a, x + y == 0}, {x, y}]",
        "List[List[Rule[x, Times[-1, Power[a, Rational[1, 2]]]], Rule[y, Power[a, Rational[1, 2]]]], List[Rule[x, Power[a, Rational[1, 2]]], Rule[y, Times[-1, Power[a, Rational[1, 2]]]]]]");
}

static void test_linear_regression(void) {
    run_test("Solve[x + y == 3 && x - y == 1, {x, y}]",
             "List[List[Rule[x, 2], Rule[y, 1]]]");
    run_test("Solve[{2 x + y == 5, x - y == 1}, {x, y}]",
             "List[List[Rule[x, 2], Rule[y, 1]]]");
}

/* A quadratic over Q(params) is factored before the formula.  On
 * a^2 b^3 (1 + 3c + 2c^2) the formula gave (-3a^2b^3 -+ Sqrt[a^4 b^6])/(4a^2b^3),
 * each -1 or -1/2 only by the branch of the square root, and the
 * triangular search then took n2 = 0 on both branches: the norm system
 * below (from ParallelMixedTower's NormSearchAll) came back {}. */
static void test_parametric_square_discriminant(void) {
    run_test("Solve[a^2 b^3 (1 + 3 c + 2 c^2) == 0, c]",
             "List[List[Rule[c, -1]], List[Rule[c, Rational[-1, 2]]]]");
    run_test("Solve[a + (2 a + b) c + 2 b c^2 == 0, c]",
             "List[List[Rule[c, Rational[-1, 2]]], List[Rule[c, Times[-1, a, Power[b, -1]]]]]");
    run_test("Solve[{n0^2 == b^2 (1 + c), 2 n0 n1 == 0, n1^2 + 2 n0 n2 == 2 a b c, "
             "2 n1 n2 == 0, n2^2 == a^2 (1 + c)}, {n0, n1, n2, c}]",
             "List[List[Rule[n0, 0], Rule[n1, Times[Rational[-1, 2], Power[Times[-8, a, b], Rational[1, 2]]]], Rule[n2, 0], Rule[c, -1]], "
             "List[Rule[n0, 0], Rule[n1, Times[Rational[1, 2], Power[Times[-8, a, b], Rational[1, 2]]]], Rule[n2, 0], Rule[c, -1]], "
             "List[Rule[n0, Times[Rational[-1, 4], Power[a, -1], Power[Times[8, Power[a, 2]], Rational[1, 2]], b]], Rule[n1, 0], "
             "Rule[n2, Times[Rational[1, 4], Power[Times[8, Power[a, 2]], Rational[1, 2]]]], Rule[c, Rational[-1, 2]]], "
             "List[Rule[n0, Times[Rational[1, 4], Power[a, -1], Power[Times[8, Power[a, 2]], Rational[1, 2]], b]], Rule[n1, 0], "
             "Rule[n2, Times[Rational[-1, 4], Power[Times[8, Power[a, 2]], Rational[1, 2]]]], Rule[c, Rational[-1, 2]]]]");
    /* irreducible over Q(a, b, c): the formula, unchanged */
    run_test("Solve[a x^2 + b x + c == 0, x]",
             "List[List[Rule[x, Times[Rational[1, 2], Power[a, -1], Plus[Times[-1, b], Times[-1, Power[Plus[Power[b, 2], Times[-4, a, c]], Rational[1, 2]]]]]]], "
             "List[Rule[x, Times[Rational[1, 2], Power[a, -1], Plus[Times[-1, b], Power[Plus[Power[b, 2], Times[-4, a, c]], Rational[1, 2]]]]]]]");
}

/* FullForm of the evaluated `input` (owned). */
static char* eval_fullform(const char* input) {
    Expr* e = parse_expression(input);
    ASSERT(e != NULL);
    Expr* res = evaluate(e);
    char* str = expr_to_string_fullform(res);
    expr_free(res);
    expr_free(e);
    return str;
}

/* Two spellings of one system must give the same answer, and a solved one. */
static void run_same(const char* a, const char* b) {
    char* sa = eval_fullform(a);
    char* sb = eval_fullform(b);
    if (strcmp(sa, sb) != 0 || strncmp(sa, "List[List[", 10) != 0) {
        printf("FAIL: order dependence\n  %s -> %s\n  %s -> %s\n", a, sa, b, sb);
        free(sa); free(sb);
        ASSERT(0);
        return;
    }
    printf("PASS: %s == %s -> %s\n", a, b, sa);
    free(sa); free(sb);
}

/* Every branch of Solve[eqs, vars] satisfies eqs: the residuals, with the
 * parameters `params` and C[1] -> 1 substituted, vanish to 25 digits. */
static void run_residual(const char* eqs, const char* vars, const char* params) {
    char buf[1024];
    snprintf(buf, sizeof buf,
        "Module[{s = Quiet[Solve[%s, %s]]}, Head[s] === List && Length[s] > 0 && "
        "And @@ Table[Max[Abs[N[((%s /. Equal -> Subtract) /. Normal[br] "
        "/. C[1] -> 1) /. %s, 40]]] < 10^-25, {br, s}]]",
        eqs, vars, eqs, params);
    run_test(buf, "True");
}

/* Issue #254: the elimination pivot is chosen by how hard each (equation,
 * variable) pair is to invert -- an affine occurrence before one inside a
 * transcendental kernel -- with canonical tie-breaking, and a pivot whose
 * remainder no solver inverts hands over to the next.  The answer no longer
 * depends on the order the equations or the variables are written in. */
static void test_elimination_pivot_order_independent(void) {
    const char* w = "List[List[Rule[x, Plus[-1, z, Times[-1, ProductLog[Power[E, Plus[-1, z]]]]]], "
                    "Rule[y, Plus[z, Times[-1, ProductLog[Power[E, Plus[-1, z]]]]]]]]";
    /* The issue's two inputs. */
    run_test("Quiet[Solve[{y == x + 1, z == E^x + y}, {x, y}]]", w);
    run_test("Quiet[Solve[{z == E^x + y, y == x + 1}, {x, y}]]", w);
    /* Reversed variable list, both equation orders. */
    run_same("Quiet[Solve[{y == x + 1, z == E^x + y}, {y, x}]]",
             "Quiet[Solve[{z == E^x + y, y == x + 1}, {y, x}]]");
    run_residual("{z == E^x + y, y == x + 1}", "{y, x}", "{z -> 37/10}");
    /* The reporter's eliminated form, as a system. */
    run_same("Quiet[Solve[{u == E^(-x) + y, y == x + v}, {x, y}]]",
             "Quiet[Solve[{y == x + v, u == E^(-x) + y}, {x, y}]]");
    run_residual("{u == E^(-x) + y, y == x + v}", "{x, y}", "{u -> 7/10, v -> 1/3}");

    /* Three-variable chains: linear in y, Log / Exp / Sin of x. */
    run_same("Quiet[Solve[{w == y + 2 x, y == z + 1, a == Log[x] + z}, {x, y, z}]]",
             "Quiet[Solve[{a == Log[x] + z, y == z + 1, w == y + 2 x}, {x, y, z}]]");
    run_residual("{a == Log[x] + z, y == z + 1, w == y + 2 x}", "{z, x, y}",
                 "{a -> 23/10, w -> 13/10}");
    run_same("Quiet[Solve[{y == 2 x + 1, z == y - x, a == Sin[x] + z - x}, {x, y, z}]]",
             "Quiet[Solve[{a == Sin[x] + z - x, z == y - x, y == 2 x + 1}, {x, y, z}]]");
    run_residual("{a == Sin[x] + z - x, z == y - x, y == 2 x + 1}", "{z, x, y}",
                 "{a -> 23/10}");

    /* Two linear equations and a transcendental one. */
    run_same("Quiet[Solve[{x + y + z == a, x - y == 1, z == E^x}, {x, y, z}]]",
             "Quiet[Solve[{z == E^x, x - y == 1, x + y + z == a}, {x, y, z}]]");
    run_residual("{z == E^x, x - y == 1, x + y + z == a}", "{z, y, x}", "{a -> 23/10}");
    run_same("Quiet[Solve[{x + 2 y == a, 3 x - y == w, z == Log[x + y]}, {x, y, z}]]",
             "Quiet[Solve[{z == Log[x + y], 3 x - y == w, x + 2 y == a}, {x, y, z}]]");
    run_residual("{z == Log[x + y], 3 x - y == w, x + 2 y == a}", "{y, z, x}",
                 "{a -> 23/10, w -> 13/10}");

    /* Negative cases.  An affine pivot with a numeric coefficient is exact,
     * so an empty remainder proves there is no solution, in either order. */
    run_test("Quiet[Solve[{y == x + 1, E^x == y - x - 1}, {x, y}]]", "List[]");
    run_test("Quiet[Solve[{E^x == y - x - 1, y == x + 1}, {y, x}]]", "List[]");
    /* A parametric coefficient a, but the affine pivot in x is exact. */
    run_test("Quiet[Solve[{a y == x + 1, E^x == a y - x - 1}, {x, y}]]", "List[]");
    /* A variable no equation determines still declines, in either order. */
    run_test("Quiet[Solve[{a == E^x + z, y == z + 1}, {x, y, z}]]",
             "Solve[List[Equal[a, Plus[Power[E, x], z]], Equal[y, Plus[1, z]]], List[x, y, z]]");
    run_test("Quiet[Solve[{y == z + 1, a == E^x + z}, {z, y, x}]]",
             "Solve[List[Equal[y, Plus[1, z]], Equal[a, Plus[Power[E, x], z]]], List[z, y, x]]");
    /* A remainder no solver inverts (x - Sin[x] == 1) declines every pivot. */
    run_test("Solve[x + y == 1 && Sin[x] + y == 0, {x, y}]",
             "Solve[And[Equal[Plus[x, y], 1], Equal[Plus[y, Sin[x]], 0]], List[x, y]]");
}

int main(void) {
    symtab_init();
    core_init();

    test_symmetric_pair();
    test_circle_diagonal();
    test_inconsistent();
    test_complex_default();
    test_reals_drop();
    test_integers();
    test_quadratic_and_linear();
    test_circle_hyperbola();
    test_three_var_symmetric();
    test_list_form();
    test_positive_dimensional();
    test_single_eq_multivar();
    test_non_polynomial();
    test_transcendental_system_by_elimination();
    test_elimination_pivot_order_independent();
    test_unexpanded_two_circles();
    test_unexpanded_product();
    test_parametric_square_discriminant();
    test_parametric_system();
    test_linear_regression();

    printf("\nAll solvenlsys tests passed.\n");
    symtab_clear();
    return 0;
}
