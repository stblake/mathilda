/* test_det_expand_simplify_eqs.c
 *
 * Det of a symbolic matrix is the expanded polynomial (FeynCalc's
 * EpsContract squares an Eps through Det with no Expand after it, 3 tests),
 * and Simplify uses the equations among its assumptions.  Expected values
 * computed by the reference kernel.
 */

#include "test_utils.h"
#include "core.h"
#include "expr.h"
#include "eval.h"
#include "parse.h"
#include "symtab.h"

#include <stdio.h>

static void test_det_expanded(void) {
    assert_eval_eq("Det[{{a, b, c}, {d, e, f}, {g, h, i}}]",
                   "-c e g + b f g + c d h - a f h - b d i + a e i", 0);
    assert_eval_eq("Det[{{a + b, c}, {d, e}}]", "-c d + a e + b e", 0);
    assert_eval_eq("Det[{{D, 1, 1}, {1, D, 1}, {1, 1, D}}]", "2 - 3 D + D^3", 0);
    assert_eval_eq("Det[{{x + 1, x}, {x, x - 1}}]", "-1", 0);
}

/* Polynomial entries go through FLINT (linalg_det_mpoly): the same expanded,
 * canonically ordered polynomial as Expand of the cofactor expansion, which
 * is what the Signature sum checks below. */
static void test_det_mpoly_path(void) {
    /* the reference kernel's value */
    assert_eval_eq("Det[{{a, b, 0, 0, 0}, {c, d, e, 0, 0}, {0, f, g, h, 0}, {0, 0, i, j, k}, {0, 0, 0, l, m}}]",
                   "a e f k l + b c g k l - a d g k l + b c h i m - a d h i m - a e f j m - b c g j m + a d g j m", 0);
    assert_eval_eq("Det[{{1, 2, 3, 4, x}, {2, 3, 4, x, 1}, {3, 4, x, 1, 2}, {4, x, 1, 2, 3}, {x, 1, 2, 3, 4}}]",
                   "1250 - 1125 x + 375 x^2 - 50 x^3 + x^5", 0);
    const char* sig = "sig[m_] := Expand[Sum[Signature[p] Product[m[[r, p[[r]]]], {r, Length[m]}],"
                      " {p, Permutations[Range[Length[m]]]}]]";
    assert_eval_eq(sig, "Null", 0);
    assert_eval_eq("With[{m = Table[a[r, c], {r, 6}, {c, 6}]}, Det[m] === sig[m]]", "True", 0);
    assert_eval_eq("With[{m = Table[x^(r c) + r - c, {r, 5}, {c, 5}]}, Det[m] === sig[m]]", "True", 0);
    assert_eval_eq("With[{m = {{Sqrt[y], x, 1}, {x, Sqrt[y], 2}, {1, y, Sqrt[y]}}}, Det[m] === sig[m]]", "True", 0);
    assert_eval_eq("With[{m = {{1/x, x, 1}, {x^2, 1/x, y}, {1/y, 1, x}}}, Det[m] === sig[m]]", "True", 0);
    assert_eval_eq("With[{m = {{Sin[x], Cos[x], 1}, {-Cos[x], Sin[x], x}, {Sin[x]^2, 2, Cos[x]}}}, Det[m] === sig[m]]", "True", 0);
    assert_eval_eq("With[{m = Table[Subscript[b, r, c] + r, {r, 4}, {c, 4}]}, Det[m] === sig[m]]", "True", 0);
    /* rules on the atoms still apply: the answer is evaluated, not stamped */
    assert_eval_eq("dvf[1] = 5", "5", 0);
    assert_eval_eq("Det[{{dvf[1], dvf[2]}, {dvf[3], dvf[1]}}]", "25 - dvf[2] dvf[3]", 0);
    assert_eval_eq("upg /: upg[p_] upg[q_] := upgg[p, q]", "Null", 0);
    assert_eval_eq("Det[{{upg[1], 1}, {1, upg[2]}}]", "-1 + upgg[1, 2]", 0);
    assert_eval_eq("Det[{{a, b}, {2 a, 2 b}}]", "0", 0);
    assert_eval_eq("Length[Det[Table[a[r, c], {r, 8}, {c, 8}]]]", "40320", 0);
}

static void test_simplify_with_equations(void) {
    assert_eval_eq("Simplify[x[1] + x[2], x[1] + x[2] == 1]", "1", 0);
    assert_eval_eq("Simplify[a + b, a + b == c]", "c", 0);
    assert_eval_eq("Simplify[x^2 + y, x == y]", "y (1 + y)", 0);
    assert_eval_eq("Simplify[a x + a y, x + y == 1]", "a", 0);
    assert_eval_eq("Simplify[x y + y z, x + z == 2]", "2 y", 0);
    assert_eval_eq("Simplify[x[1] (a x[1] + b x[2]), x[1] + x[2] == 1]",
                   "x[1] (a x[1] + b x[2])", 0);
}

/* A number factor is simplified with the factors it can distribute over
 * (v0.6140): the multiplicative splitter used to lift 1/3 out of
 * (a + 3 b)/(3 b) and answer (3 + a/b)/3.  FeynCalc's FCFactorOut. */
static void test_simplify_number_factor(void) {
    assert_eval_eq("{Simplify[(a + 3 b)/(3 b)], Simplify[(a + 2 b)/(2 b)], Simplify[(a + b)/(2 b)], "
                   "Simplify[(a + 3 b)/b], Simplify[(4 (-1 + z^2))/(z (1 + z^2))]}",
                   "{1 + a/(3 b), 1 + a/(2 b), (a + b)/(2 b), 3 + a/b, (4 (-1 + z^2))/(z + z^3)}", 0);
}

int main(void) {
    symtab_init();
    core_init();
    TEST(test_det_expanded);
    TEST(test_det_mpoly_path);
    TEST(test_simplify_with_equations);
    TEST(test_simplify_number_factor);
    printf("All Det / equational Simplify tests passed.\n");
    return 0;
}
