/* Tests for UnitBox.
 *
 * Cover: interior points, the closed boundary at +-1/2 (both the exact
 * rational and the equivalent Real forms), points outside the box,
 * +-Infinity, an exact symbolic real (Pi) resolved by the same numerical
 * certification UnitStep/Ramp use, symbolic pass-through, the complex
 * (non-real) rejection path and the zero-imaginary-part workaround,
 * Listable threading over a List, argument-count errors, the (Listable,
 * NumericFunction, Orderless, Protected) attributes matching Mathematica --
 * and a memory-hygiene loop.
 *
 * The headline cases mirror the UnitBox docstring (see
 * docs/spec/builtins/elementary-functions.md and
 * docs/spec/changelog/2026-08-17.md).
 */

#include "core.h"
#include "eval.h"
#include "expr.h"
#include "parse.h"
#include "print.h"
#include "symtab.h"
#include "test_utils.h"
#include "test_nd_surfaces.h"

#include <gmp.h>
#include <stdbool.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* ------------------------------------------------------------------------
 *  Interior points
 * ---------------------------------------------------------------------- */

static void test_unitbox_interior(void) {
    assert_eval_eq("UnitBox[0]", "1", 0);
    assert_eval_eq("UnitBox[0.3]", "1", 0);
    assert_eval_eq("UnitBox[-0.3]", "1", 0);
    assert_eval_eq("UnitBox[1/4]", "1", 0);
    assert_eval_eq("UnitBox[-1/4]", "1", 0);
}

/* ------------------------------------------------------------------------
 *  Closed boundary at +-1/2
 * ---------------------------------------------------------------------- */

static void test_unitbox_boundary_rational(void) {
    assert_eval_eq("UnitBox[1/2]", "1", 0);
    assert_eval_eq("UnitBox[-1/2]", "1", 0);
}

static void test_unitbox_boundary_real(void) {
    assert_eval_eq("UnitBox[0.5]", "1", 0);
    assert_eval_eq("UnitBox[-0.5]", "1", 0);
}

/* ------------------------------------------------------------------------
 *  Outside the box
 * ---------------------------------------------------------------------- */

static void test_unitbox_outside(void) {
    assert_eval_eq("UnitBox[0.6]", "0", 0);
    assert_eval_eq("UnitBox[-0.6]", "0", 0);
    assert_eval_eq("UnitBox[3]", "0", 0);
    assert_eval_eq("UnitBox[-3]", "0", 0);
}

/* ------------------------------------------------------------------------
 *  Infinity
 * ---------------------------------------------------------------------- */

static void test_unitbox_infinity(void) {
    assert_eval_eq("UnitBox[Infinity]", "0", 0);
    assert_eval_eq("UnitBox[-Infinity]", "0", 0);
}

/* ------------------------------------------------------------------------
 *  Exact symbolic real: certified via the UnitStep/Ramp mechanism
 * ---------------------------------------------------------------------- */

static void test_unitbox_symbolic_exact_real(void) {
    /* Pi ~ 3.14159 is well outside the box; certifiable at low precision. */
    assert_eval_eq("UnitBox[Pi]", "0", 0);
}

/* ------------------------------------------------------------------------
 *  Symbolic pass-through
 * ---------------------------------------------------------------------- */

static void test_unitbox_symbolic_passthrough(void) {
    assert_eval_eq("UnitBox[x]", "UnitBox[x]", 0);
}

/* ------------------------------------------------------------------------
 *  Complex rejection and the zero-imaginary-part workaround
 * ---------------------------------------------------------------------- */

static void test_unitbox_rejects_complex(void) {
    assert_eval_eq("UnitBox[1 + I]", "UnitBox[1 + I]", 0);
}

static void test_unitbox_complex_zero_imag(void) {
    /* A Complex whose imaginary part is exactly zero resolves via its real
     * part -- same as UnitStep/Ramp. */
    assert_eval_eq("UnitBox[0.3 + 0 I]", "1", 0);
}

/* ------------------------------------------------------------------------
 *  Listable threading
 * ---------------------------------------------------------------------- */

static void test_unitbox_threads_over_list(void) {
    assert_eval_eq("UnitBox[{-1, -0.5, 0, 0.5, 1}]", "{0, 1, 1, 1, 0}", 0);
}

/* ------------------------------------------------------------------------
 *  NDArray / packed-array fast path (narrowing ND kernel)
 * ---------------------------------------------------------------------- */

static void test_unitbox_ndarray(void) {
    /* A visible NDArray threads through the narrowing kernel -- it was left
     * UNEVALUATED before UnitBox had one, unlike its siblings UnitStep/Ramp.
     * The result is an exact-integer array whatever the input dtype. */
    assert_eval_eq("UnitBox[NDArray[{-1., 0., 1.}]]", "NDArray[{0, 1, 0}]", 0);
    assert_eval_eq("UnitBox[NDArray[{-1, 0, 1}, DataType -> \"int64\"]]",
                   "NDArray[{0, 1, 0}]", 0);
}

static void test_unitbox_packed_exact(void) {
    /* Over a packed Real range the answer is a uniform integer array (no mixed
     * heads), and the packed and plain-List surfaces agree element for element. */
    assert_eval_eq("Total[UnitBox[Range[-100., 100.]]]", "1", 0);
    assert_eval_eq("UnitBox[Range[-2., 2.]] === UnitBox[{-2., -1., 0., 1., 2.}]",
                   "True", 0);
}

/* ------------------------------------------------------------------------
 *  Compile[] lowering (scalar, integer, and rank-1 array), and the exact
 *  Integer 0/1 result type that matches the interpreter.
 * ---------------------------------------------------------------------- */

static void test_unitbox_compile(void) {
    assert_eval_eq("Compile[{{x, _Real}}, UnitBox[x]][0.3]", "1", 0);
    assert_eval_eq("Compile[{{x, _Real}}, UnitBox[x]][0.7]", "0", 0);
    assert_eval_eq("Compile[{{x, _Real}}, UnitBox[x]][0.5]", "1", 0);   /* closed */
    assert_eval_eq("Compile[{{n, _Integer}}, UnitBox[n]][0]", "1", 0);
    assert_eval_eq("Compile[{{n, _Integer}}, UnitBox[n]][1]", "0", 0);
    assert_eval_eq("Compile[{{v, _Real, 1}}, UnitBox[v]][{-1., 0., 1.}]",
                   "{0, 1, 0}", 0);
}

/* ------------------------------------------------------------------------
 *  Argument-count errors
 * ---------------------------------------------------------------------- */

static void test_unitbox_no_args_unevaluated(void) {
    assert_eval_eq("UnitBox[]", "UnitBox[]", 0);
}

/* UnitBox[x1, ..., xn] is the product of the one-argument boxes: a zero factor
 * decides it, every factor must be known otherwise. */
static void test_unitbox_too_many_args_unevaluated(void) {
    assert_eval_eq("{UnitBox[1, 2], UnitBox[0, 1/2], UnitBox[0.2, -0.5], UnitBox[0.2, 0.7], UnitBox[0, 0, 1/3]}",
                   "{0, 1, 1, 0, 1}", 0);
    assert_eval_eq("{UnitBox[x, 2], UnitBox[x, 0], UnitBox[x, y]}", "{0, UnitBox[0, x], UnitBox[x, y]}", 0);
}

/* ------------------------------------------------------------------------
 *  Attributes
 * ---------------------------------------------------------------------- */

static void test_unitbox_attributes(void) {
    Expr* parsed = parse_expression("Attributes[UnitBox]");
    Expr* evaluated = evaluate(parsed);
    char* str = expr_to_string(evaluated);
    ASSERT_MSG(strstr(str, "Listable") != NULL,
               "expected Listable in attributes, got: %s", str);
    ASSERT_MSG(strstr(str, "NumericFunction") != NULL,
               "expected NumericFunction in attributes, got: %s", str);
    ASSERT_MSG(strstr(str, "Protected") != NULL,
               "expected Protected in attributes, got: %s", str);
    ASSERT_MSG(strstr(str, "Orderless") != NULL,
               "expected Orderless in attributes (matches Mathematica), got: %s", str);
    free(str);
    expr_free(parsed);
    expr_free(evaluated);
}

/* ------------------------------------------------------------------------
 *  Memory hygiene
 * ---------------------------------------------------------------------- */

static void test_unitbox_memory_loop(void) {
    /* Exercise every shape exercised above repeatedly so valgrind has many
     * chances to catch a leak in any path, including the two-evaluate()
     * construction inside builtin_unitbox. */
    const char* cases[] = {
        "UnitBox[0]",
        "UnitBox[0.3]",
        "UnitBox[1/2]",
        "UnitBox[-1/2]",
        "UnitBox[0.6]",
        "UnitBox[-3]",
        "UnitBox[Infinity]",
        "UnitBox[-Infinity]",
        "UnitBox[Pi]",
        "UnitBox[x]",
        "UnitBox[1 + I]",
        "UnitBox[0.3 + 0 I]",
        "UnitBox[{-1, -0.5, 0, 0.5, 1}]",
        "UnitBox[]",
        "UnitBox[1, 2]",
        NULL
    };
    for (int rep = 0; rep < 20; rep++) {
        for (int i = 0; cases[i]; i++) {
            Expr* p = parse_expression(cases[i]);
            ASSERT(p != NULL);
            Expr* v = evaluate(p);
            expr_free(p);
            expr_free(v);
        }
    }
    /* ... and now checked: the evaluator's allocation ledger is flat across
     * repeated evaluations (UnitBox / HeavisidePi each evaluated fresh Plus /
     * Times nodes with evaluate(), which does not free its argument). */
    for (int i = 0; cases[i]; i++) assert_eval_leak_free(cases[i]);
    const char* more[] = {
        "HeavisidePi[1/4]", "HeavisidePi[3/4]", "HeavisidePi[x]", "HeavisidePi[1/4, 1/3]",
        "UnitTriangle[1/3]", "UnitTriangle[Pi]", "HeavisideLambda[2/5]", NULL
    };
    for (int i = 0; more[i]; i++) assert_eval_leak_free(more[i]);
}

/* ------------------------------------------------------------------------
 *  Main
 * ---------------------------------------------------------------------- */

/* ------------------------------------------------------------------------
 *  The triangle and the open box: UnitTriangle / HeavisideLambda /
 *  HeavisidePi are numeric functions, on every surface.
 * ---------------------------------------------------------------------- */

static void test_triangle_and_open_box(void) {
    assert_eval_eq("{UnitTriangle[0], UnitTriangle[1/2], UnitTriangle[0.25], UnitTriangle[2.], UnitTriangle[-3]}",
                   "{1, 1/2, 0.75, 0.0, 0}", 0);
    assert_eval_eq("UnitTriangle[Pi/4]", "1 - 1/4 Pi", 0);
    assert_eval_eq("UnitTriangle[1/2, 1/3]", "1/3", 0);
    assert_eval_eq("UnitTriangle[x]", "UnitTriangle[x]", 0);
    assert_eval_eq("UnitTriangle[1 + I]", "UnitTriangle[1 + I]", 0);
    assert_eval_eq("HeavisideLambda[1/3]", "2/3", 0);
    assert_eval_eq("{HeavisidePi[0], HeavisidePi[0.3], HeavisidePi[-0.7], HeavisidePi[Pi/7], HeavisidePi[1/4, 2]}",
                   "{1, 1, 0, 1, 0}", 0);
    /* the jump points have no value */
    assert_eval_eq("{HeavisidePi[1/2], HeavisidePi[0.5]}", "{HeavisidePi[1/2], HeavisidePi[0.5]}", 0);
    assert_eval_eq("{NumericQ[UnitTriangle[Pi]], NumericQ[HeavisidePi[E]], N[UnitTriangle[1/E]]}",
                   "{True, True, 0.632121}", 0);
    assert_eval_eq("Attributes[HeavisidePi]", "{Listable, NumericFunction, Orderless, Protected}", 0);
    /* List == packed == NDArray == Compile */
    assert_eval_eq("UnitTriangle[{-1.5, -0.5, 0., 0.5}]", "{0.0, 0.5, 1.0, 0.5}", 0);
    assert_eval_eq("UnitTriangle[Range[-2., 2., 0.5]] === UnitTriangle[{-2., -1.5, -1., -0.5, 0., 0.5, 1., 1.5, 2.}]",
                   "True", 0);
    assert_eval_eq("UnitTriangle[NDArray[{-1.5, 0.25}]]", "NDArray[{0.0, 0.75}]", 0);
    assert_eval_eq("HeavisidePi[NDArray[{-0.7, 0.2}]]", "NDArray[{0, 1}]", 0);
    assert_eval_eq("HeavisidePi[{-0.7, 0.2, 0.5}]", "{0, 1, HeavisidePi[0.5]}", 0);
    assert_eval_eq("Compile[{{x, _Real}}, UnitTriangle[x]][0.25]", "0.75", 0);
    assert_eval_eq("Compile[{{v, _Real, 1}}, UnitTriangle[v]][{-1.5, 0.25}]", "{0.0, 0.75}", 0);
    assert_eval_eq("Compile[{{x, _Real}}, HeavisidePi[x]][0.25]", "1", 0);
    assert_eval_eq("Compile[{{x, _Real}}, HeavisidePi[x]][0.5]", "HeavisidePi[0.5]", 0);
    assert_eval_eq("First[CompileDiagnostics[{{x, _Real}}, HeavisidePi[x] + UnitTriangle[x]]]",
                   "\"Compiled\" -> True", 0);
}

/* ---- the two-argument products and HeavisideTheta on every surface ---- */
/* H[x, y] = H[x] H[y] through one helper per head (piecewise.c): the binary
 * kernels, the scalar fold and Compile[] (KERN2_RI / KERN2_II for the
 * narrowing heads).  HeavisideTheta has no value at 0 on any surface. */
static void test_two_arg_surfaces(void) {
    test_load_init_m();          /* HeavisideTheta's rules: src/internal/distributions.m */
    nd_surfaces_install();
    const char* xs = "{0.3, -1.7, 0.25, -0.75, 0., 2.5, -0.1, -0.}";
    assert_nd_surfaces("HeavisideTheta[#] &", xs);
    assert_nd_surfaces("HeavisideTheta[#, 0.2] &", xs);
    assert_nd_surfaces("HeavisideTheta[#, -0.2] &", xs);
    assert_nd_surfaces("HeavisideTheta[#, #] &", xs);
    assert_nd_surfaces("UnitTriangle[#, 0.3] &", xs);
    assert_nd_surfaces("UnitTriangle[#, 2.] &", xs);
    assert_nd_surfaces("HeavisideLambda[#, 0.3] &", xs);
    assert_nd_surfaces("HeavisidePi[#, 0.3] &", xs);
    assert_nd_surfaces("HeavisidePi[#, #] &", xs);
    assert_nd_surfaces("HeavisidePi[#, 0.5] &", "{0.3, 0.7, 2.}");
    assert_nd_surfaces("UnitBox[#, 0.3] &", xs);
    assert_nd_surfaces("UnitBox[#, #] &", "{0.3, -0.5, 0.5, 0.7, -2.}");
    assert_eval_eq("{HeavisideTheta[0.], HeavisideTheta[-0.], HeavisideTheta[0]}",
                   "{HeavisideTheta[0.0], HeavisideTheta[0.0], HeavisideTheta[0]}", 0);
    assert_eval_eq("{HeavisideTheta[0., -0.3], HeavisideTheta[0., 0.3], HeavisideTheta[0, 0]}",
                   "{0, HeavisideTheta[0.0], HeavisideTheta[0, 0]}", 0);
    assert_eval_eq("HeavisideTheta[ToPackedArray[{0.3, 0., -0.5}]]", "{1, HeavisideTheta[0.0], 0}", 0);
    assert_eval_eq("HeavisideTheta[NDArray[{1, 0, -2}, DataType -> \"int64\"]]", "{1, HeavisideTheta[0], 0}", 0);
    assert_eval_eq("Compile[{{v, _Real, 1}}, HeavisideTheta[v]][{0.3, 0., -1.}]", "{1, HeavisideTheta[0.0], 0}", 0);
    assert_eval_eq("Compile[{{x, _Real}}, HeavisideTheta[x]][0.]", "HeavisideTheta[0.0]", 0);
    assert_eval_eq("Compile[{{x, _Real}, {y, _Real}}, HeavisideTheta[x, y]][0., 0.5]", "HeavisideTheta[0.0]", 0);
    assert_eval_eq("Compile[{{x, _Real}, {y, _Real}}, HeavisideTheta[x, y]][0., -0.5]", "0", 0);
    /* a packed List / visible NDArray reaches the .m rules unthreaded; they
     * no longer answer it with the scalar 0 */
    assert_eval_eq("HeavisideTheta[ToPackedArray[{0.3, 0.5}], -0.2]", "{0, 0}", 0);
    assert_eval_eq("HeavisideTheta[NDArray[{0.3, -0.5}], 0.2]", "NDArray[{1, 0}]", 0);
    assert_eval_eq("HeavisideTheta[x, -0.3]", "0", 0);
    /* a machine call is a product of machine values: UnitTriangle[0.3, 1]
     * is 0.7 * 0. (it was the exact 0 of the zero factor, which no buffer
     * could reproduce) */
    assert_eval_eq("UnitTriangle[0.3, 1]", "0.0", 0);
    assert_eval_eq("UnitTriangle[ToPackedArray[{0.3, 2.}], 1/3] === {UnitTriangle[0.3, 1/3], UnitTriangle[2., 1/3]}",
                   "True", 0);
    assert_eval_eq("{HeavisidePi[0.5, 2.], HeavisidePi[0.5, 0.2]}", "{0, HeavisidePi[0.2, 0.5]}", 0);
    assert_eval_eq("UnitTriangle[1/2, 1/3]", "1/3", 0);
    assert_eval_eq("UnitTriangle[x, 2]", "0", 0);
    assert_eval_eq("Compile[{{x, _Integer}, {y, _Integer}}, HeavisideTheta[x, y]][3, -2]", "0", 0);
    assert_eval_eq("Compile[{{x, _Integer}, {y, _Integer}}, HeavisideTheta[x, y]][3, 0]", "HeavisideTheta[0]", 0);
    assert_eval_eq("Compile[{{x, _Real}}, HeavisidePi[x, 0.5]][0.2]", "HeavisidePi[0.2, 0.5]", 0);
}

/* KroneckerDelta lowers at scalar shapes (pairwise Equal, same tolerance as the
 * interpreter); it is not Listable, so an array argument does not lower. */
static void test_kroneckerdelta_compile(void) {
    assert_eval_eq("Lookup[CompileDiagnostics[{{x, _Real}, {y, _Real}}, KroneckerDelta[x, y]], \"Compiled\"]", "True", 0);
    assert_eval_eq("Lookup[CompileDiagnostics[{{v, _Real, 1}}, KroneckerDelta[v, 0.]], \"Compiled\"]", "False", 0);
    assert_eval_eq("Module[{xs = {0.3, 0., -0., 1., 1.0000000000000002, 2.5}, c2, c1, c3},"
                   " c1 = Compile[{{x, _Real}}, KroneckerDelta[x]];"
                   " c2 = Compile[{{x, _Real}, {y, _Real}}, KroneckerDelta[x, y]];"
                   " c3 = Compile[{{x, _Real}, {k, _Integer}}, KroneckerDelta[x, k, 1]];"
                   " {Table[c1[x], {x, xs}] === Table[KroneckerDelta[x], {x, xs}],"
                   "  Table[c2[x, y], {x, xs}, {y, xs}] === Table[KroneckerDelta[x, y], {x, xs}, {y, xs}],"
                   "  Table[c3[x, k], {x, xs}, {k, 0, 2}] === Table[KroneckerDelta[x, k, 1], {x, xs}, {k, 0, 2}]}]",
                   "{True, True, True}", 0);
}

int main(void) {
    symtab_init();
    core_init();

    TEST(test_unitbox_interior);
    TEST(test_triangle_and_open_box);

    TEST(test_unitbox_boundary_rational);
    TEST(test_unitbox_boundary_real);

    TEST(test_unitbox_outside);

    TEST(test_unitbox_infinity);

    TEST(test_unitbox_symbolic_exact_real);
    TEST(test_unitbox_symbolic_passthrough);

    TEST(test_unitbox_rejects_complex);
    TEST(test_unitbox_complex_zero_imag);

    TEST(test_unitbox_threads_over_list);
    TEST(test_unitbox_ndarray);
    TEST(test_unitbox_packed_exact);
    TEST(test_unitbox_compile);

    TEST(test_unitbox_no_args_unevaluated);
    TEST(test_unitbox_too_many_args_unevaluated);

    TEST(test_unitbox_attributes);

    TEST(test_unitbox_memory_loop);

    printf("All UnitBox tests passed.\n");
    /* last: they load src/internal/init.m */
    TEST(test_two_arg_surfaces);
    TEST(test_kroneckerdelta_compile);
    return 0;
}
