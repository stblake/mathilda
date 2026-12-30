/*
 * test_numloop.c -- the automatic numeric loop fast-path (src/numloop.c).
 *
 * Two things are checked:
 *   1. DIFFERENTIAL: for every fast-pathed loop shape, the compiled double
 *      result AGREES with the interpreter's (fast path forced off via
 *      numloop_set_enabled) to floating-point rounding. It is not bit-identical:
 *      the interpreter's Orderless Plus/Times sort operands by their runtime
 *      values before folding, so the operation order (and thus the last ULP) is
 *      data-dependent and cannot be reproduced by a static compile. Both are
 *      valid IEEE evaluations; we require a tight relative agreement so any real
 *      structural bug (wrong op/constant -> macroscopic error) is caught.
 *   2. FALLBACK: exact / symbolic loops that must NOT be fast-pathed still
 *      produce their exact/symbolic result unchanged.
 */
#include "eval.h"
#include "parse.h"
#include "expr.h"
#include "symtab.h"
#include "core.h"
#include "print.h"
#include "numloop.h"
#include "test_utils.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

/* Evaluate `input` to a machine Real and return the raw double bits. Fails the
 * test if the result is not an EXPR_REAL. */
static double eval_real(const char* input) {
    Expr* e = parse_expression(input);
    Expr* r = evaluate(e);
    ASSERT_MSG(r && r->type == EXPR_REAL,
               "expected Real result for %s (got head %d)", input,
               r ? (int)r->type : -1);
    double v = r->data.real;
    expr_free(e);
    expr_free(r);
    return v;
}

/* Assert the fast path and the interpreter agree to floating-point rounding.
 * A genuine compile bug (wrong op, wrong constant, missing term) produces a
 * macroscopic error; ULP-level operand-order differences do not. */
static void diff(const char* input) {
    numloop_set_enabled(true);
    double fast = eval_real(input);
    numloop_set_enabled(false);
    double interp = eval_real(input);
    numloop_set_enabled(true);
    double scale = fabs(interp) > 1.0 ? fabs(interp) : 1.0;
    double rel = fabs(fast - interp) / scale;
    ASSERT_MSG(rel < 1e-9,
               "fast/interp mismatch for %s: fast=%.17g interp=%.17g rel=%.3g",
               input, fast, interp, rel);
}

/* Assert the fast path and interpreter agree element-wise for a float64 NDArray
 * result (small-array fused fast-path vs the interpreter's vectorized kernels). */
static void diff_array(const char* input) {
    numloop_set_enabled(true);
    Expr* e1 = parse_expression(input); Expr* r1 = evaluate(e1);
    numloop_set_enabled(false);
    Expr* e2 = parse_expression(input); Expr* r2 = evaluate(e2);
    numloop_set_enabled(true);
    ASSERT_MSG(r1 && r1->type == EXPR_NDARRAY && r2 && r2->type == EXPR_NDARRAY &&
               r1->data.ndarray.dtype == NDT_FLOAT64 &&
               r2->data.ndarray.dtype == NDT_FLOAT64,
               "%s: expected float64 NDArray results", input);
    size_t n1 = 1, n2 = 1;
    for (int i = 0; i < r1->data.ndarray.rank; i++) n1 *= (size_t)r1->data.ndarray.dims[i];
    for (int i = 0; i < r2->data.ndarray.rank; i++) n2 *= (size_t)r2->data.ndarray.dims[i];
    ASSERT_MSG(n1 == n2, "%s: shape mismatch %zu vs %zu", input, n1, n2);
    const double* d1 = (const double*)r1->data.ndarray.data;
    const double* d2 = (const double*)r2->data.ndarray.data;
    for (size_t k = 0; k < n1; k++) {
        double scale = fabs(d2[k]) > 1.0 ? fabs(d2[k]) : 1.0;
        ASSERT_MSG(fabs(d1[k] - d2[k]) / scale < 1e-9,
                   "%s: element %zu fast=%.17g interp=%.17g", input, k, d1[k], d2[k]);
    }
    expr_free(e1); expr_free(r1); expr_free(e2); expr_free(r2);
}

/* Assert an expression evaluates to `expected` (FullForm) with the fast path
 * enabled -- used for fallback (exact/symbolic) cases. */
static void expect_full(const char* input, const char* expected) {
    numloop_set_enabled(true);
    Expr* e = parse_expression(input);
    Expr* r = evaluate(e);
    char* s = expr_to_string_fullform(r);
    ASSERT_MSG(strcmp(s, expected) == 0,
               "%s: expected %s, got %s", input, expected, s);
    free(s);
    expr_free(e);
    expr_free(r);
}

/* ---------------- Differential: Nest ---------------- */
static void test_diff_nest_logistic(void) {
    diff("Nest[3.5 # (1 - #)&, 1./Pi, 1000]");
}
static void test_diff_nest_cos(void) {
    diff("Nest[Cos, 1.0, 200]");
}
static void test_diff_nest_real_seed_pow(void) {
    /* integer-exponent Power via Power[#,2] */
    diff("Nest[0.5 #^2 + 0.5&, 0.3, 500]");
}
static void test_diff_nest_div(void) {
    /* #/2 parses to Times[Slot[1], Power[2,-1]] */
    diff("Nest[#/2 + 0.1&, 1.0, 300]");
}
static void test_diff_nest_transcendental(void) {
    diff("Nest[Exp[-#] + 0.1&, 0.5, 100]");
}
static void test_diff_nest_body_real_forces(void) {
    /* exact integer seed, but Real literal in body -> inexact result */
    diff("Nest[3.5 # (1 - #)&, 1/3, 400]");
}
static void test_diff_nest_sqrt(void) {
    diff("Nest[Sqrt[# + 1.0]&, 2.0, 60]");
}

/* ---------------- Differential: Do count form ---------------- */
static void test_diff_do_logistic(void) {
    diff("Module[{x = 1/Pi}, Do[x = 3.5 x (1 - x), {5000}]; x]");
}
static void test_diff_do_real_seed(void) {
    diff("Module[{x = 0.5}, Do[x = x^2 + 0.1, {100}]; x]");
}
static void test_diff_do_trig(void) {
    diff("Module[{x = 0.2}, Do[x = Sin[x] + 0.3, {500}]; x]");
}

/* ---------------- Differential: compound (multi-statement) bodies ---------------- */
static void test_diff_do_compound(void) {
    /* three statements, a temporary global y, sequential within an iteration */
    diff("Module[{x = 1/Pi}, Do[x = 3.5 x (1 - x); y = 4 x; x = y/4., {5000}]; x]");
}
static void test_diff_do_compound_multivar(void) {
    /* two persistent state variables updated with a temp */
    diff("Module[{a = 0., b = 1.}, Do[t = a + b; a = b; b = t, {40}]; a + b]");
}
static void test_diff_do_range_sumsq(void) {
    /* integer range form with a real accumulator */
    diff("Module[{s = 0.}, Do[s = s + i^2, {i, 1, 500}]; s]");
}
static void test_diff_for_compound(void) {
    diff("Module[{x = 1/Pi}, For[i = 0, i < 5000, i++, x = 3.5 x (1 - x); y = 4 x; x = y/4.]; x]");
}
static void test_diff_while_compound(void) {
    diff("Module[{s = 0.}, While[s < 100000., s = s + 1.; s = s*1.0000001]; s]");
}

/* ---------------- Differential: For ---------------- */
static void test_diff_for_logistic(void) {
    diff("Module[{x = 1/Pi}, For[i = 0, i < 5000, i++, x = 3.5 x (1 - x)]; x]");
}
static void test_diff_for_uses_counter(void) {
    /* rhs references the counter i as well as accumulator x */
    diff("Module[{x = 0.0}, For[i = 1, i <= 100, i++, x = x + 1.0/i]; x]");
}

/* ---------------- Differential: While ---------------- */
static void test_diff_while(void) {
    diff("Module[{s = 1.0}, While[s < 1000000, s = s 1.5 + 1.0]; s]");
}

/* ---------------- Differential: Fold ---------------- */
static void test_diff_fold_sumsq(void) {
    diff("Fold[#1 + #2^2 &, 0., Range[400]]");
}
static void test_diff_fold_logistic(void) {
    diff("Fold[3.5 #1 (1 - #1) + 0 #2 &, 0.2, Range[600]]");
}
static void test_diff_fold_real_elems(void) {
    /* exact seed, but Real list elements force inexactness */
    diff("Fold[#1 + #2 &, 0, Range[100.]]");
}

/* ---------------- Differential: FixedPoint ---------------- */
static void test_diff_fixedpoint_cos(void) {
    diff("FixedPoint[Cos, 1.0]");
}
static void test_diff_fixedpoint_sqrt(void) {
    /* Newton iteration for sqrt(2) */
    diff("FixedPoint[(# + 2/#)/2 &, 1.0]");
}

/* ---------------- Differential: NestWhile ---------------- */
static void test_diff_nestwhile_halve(void) {
    diff("NestWhile[#/2 &, 1000000., # > 1 &]");
}
static void test_diff_nestwhile_double(void) {
    diff("NestWhile[# 2. &, 1., # < 1000000 &]");
}
static void test_diff_nest_cos_head(void) {
    /* bare function head (not a Function[...]) is accelerated too */
    diff("Nest[Cos, 1.0, 500]");
}

/* ---------------- Differential: NDArray (fused element-wise) ---------------- */
static void test_diff_nest_array_logistic(void) {
    diff_array("Nest[3.5 # (1 - #)&, NDArray[{0.1, 0.3, 0.5, 0.7, 0.9}], 300]");
}
static void test_diff_nest_array_cos(void) {
    diff_array("Nest[Cos, NDArray[{0., 1., 2., 3.}], 50]");
}
static void test_diff_nest_array_2d(void) {
    diff_array("Nest[# + 0.5&, NDArray[{{0.1, 0.2}, {0.3, 0.4}}], 10]");
}
static void test_diff_do_array_logistic(void) {
    diff_array("Module[{a = NDArray[{0.1, 0.3, 0.5, 0.7}]}, Do[a = 3.5 a (1 - a), {300}]; a]");
}
static void test_diff_do_array_compound(void) {
    diff_array("Module[{a = NDArray[{0.1, 0.3, 0.5, 0.7}]}, "
               "Do[a = 3.5 a (1 - a); b = a + 1.; a = b - 1., {200}]; a]");
}

/* ---------------- Differential: in-place Part-assignment loops ---------------- */
static void test_diff_do_part_fill(void) {
    diff_array("Module[{v = NDArray[Table[0., {40}]]}, Do[v[[i]] = N[i]^2, {i, 1, 40}]; v]");
}
static void test_diff_do_part_reads(void) {
    /* rhs reads other elements (Fibonacci) */
    diff_array("Module[{v = NDArray[Table[0., {20}]]}, v[[1]] = 1.; v[[2]] = 1.; "
               "Do[v[[i]] = v[[i-1]] + v[[i-2]], {i, 3, 20}]; v]");
}
static void test_diff_for_part(void) {
    diff_array("Module[{v = NDArray[Table[0., {30}]]}, "
               "For[i = 1, i <= 30, i++, v[[i]] = Sin[N[i]]]; v]");
}
static void test_diff_do_part_2d(void) {
    diff_array("Module[{m = NDArray[Table[0., {5}, {5}]]}, "
               "Do[m[[i, j]] = N[i]*10 + N[j], {i, 1, 5}, {j, 1, 5}]; m]");
}
static void test_diff_do_part_2d_reads(void) {
    /* multi-index reads of other elements, mutated in place */
    diff_array("Module[{m = NDArray[Table[1., {4}, {4}]]}, "
               "Do[m[[i, j]] = m[[i, j]] + m[[j, i]], {i, 1, 4}, {j, 1, 4}]; m]");
}

/* ---------------- Map[f, list] (fast-path + fallback) ---------------- */
static void test_map_fast(void) {
    expect_full("Map[2. #&, {1., 2., 3.}]", "List[2.0, 4.0, 6.0]");
}
static void test_map_body_real(void) {
    /* exact integer elements, but a Real literal forces an inexact result */
    expect_full("Map[# + 0.5&, {1, 2, 3}]", "List[1.5, 2.5, 3.5]");
}
static void test_map_bare_head(void) {
    expect_full("Map[Sqrt, {4., 9., 16.}]", "List[2.0, 3.0, 4.0]");
}
static void test_map_fallback_exact(void) {
    expect_full("Map[#^2&, {1, 2, 3}]", "List[1, 4, 9]");
}
static void test_map_fallback_symbolic(void) {
    expect_full("Map[f, {1, 2, 3}]", "List[f[1], f[2], f[3]]");
}
static void test_map_fallback_free_symbol(void) {
    expect_full("Map[# + a&, {1., 2.}]", "List[Plus[1.0, a], Plus[2.0, a]]");
}

/* ---------------- Fallback: must NOT fast-path ---------------- */
static void test_fallback_nest_exact_int(void) {
    /* exact integer arithmetic stays exact */
    expect_full("Nest[#^2&, 2, 4]", "65536");
}
static void test_fallback_nest_symbolic(void) {
    /* Sin of an exact integer stays symbolic */
    expect_full("Nest[Sin, 2, 3]", "Sin[Sin[Sin[2]]]");
}
static void test_fallback_do_exact_int(void) {
    expect_full("Module[{x = 2}, Do[x = x + 1, {5}]; x]", "7");
}
static void test_fallback_nest_symbolic_body(void) {
    /* free symbol in body -> not numeric-closed */
    expect_full("Nest[# + a&, 0, 3]", "Times[3, a]");
}
static void test_fallback_nest_zero_times(void) {
    /* n = 0 returns the seed unchanged (still inexact here) */
    expect_full("Nest[3.5 # (1 - #)&, 0.25, 0]", "0.25");
}
static void test_fallback_fold_exact(void) {
    /* exact integer Fold stays exact */
    expect_full("Fold[#1 + #2 &, 0, {1, 2, 3, 4}]", "10");
}
static void test_fallback_nestwhile_predicate(void) {
    /* IntegerQ is not a numeric comparison -> falls back, stays exact */
    expect_full("NestWhile[#/2 &, 1024, IntegerQ]", "Rational[1, 2]");
}
static void test_fallback_nestwhile_exact_int(void) {
    /* exact integer seed + integer arithmetic -> falls back, stays exact */
    expect_full("NestWhile[# - 1 &, 10, # > 0 &]", "0");
}
static void test_fallback_fixedpoint_exact(void) {
    /* exact integer FixedPoint that terminates via the interpreter */
    expect_full("FixedPoint[Floor[#/2] &, 100]", "0");
}
static void test_fallback_do_compound_symbolic(void) {
    /* a free symbol in a compound body -> not numeric-closed, stays symbolic */
    expect_full("Module[{x = 1.0}, Do[x = x + a; x = x*2, {2}]; x]",
                "Times[2, Plus[a, Times[2, Plus[1.0, a]]]]");
}
static void test_fallback_do_compound_nonset(void) {
    /* a non-assignment statement (Print) in the body -> interpreter */
    expect_full("Module[{x = 0}, Do[x = x + 1; x, {3}]; x]", "3");
}

/* ---------------- Compound assignments (+=, -=, *=, ++, --) ----------------
 * numloop reads AddTo/SubtractFrom/TimesBy/Increment/Decrement as the Set they
 * perform.  Until v0.7622 only Set compiled, so Do[s += f, ...] -- the
 * idiomatic spelling -- ran ~65x slower than Do[s = s + f, ...].  Two checks:
 * the fast path is actually taken (numloop_do_count answers), and the result is
 * identical, value AND head, to the interpreter's. */
static void same(const char* input) {
    numloop_set_enabled(true);
    Expr* e1 = parse_expression(input); Expr* r1 = evaluate(e1);
    numloop_set_enabled(false);
    Expr* e2 = parse_expression(input); Expr* r2 = evaluate(e2);
    numloop_set_enabled(true);
    char* s1 = expr_to_string_fullform(r1);
    char* s2 = expr_to_string_fullform(r2);
    ASSERT_MSG(strcmp(s1, s2) == 0, "%s: fast %s vs interp %s", input, s1, s2);
    free(s1); free(s2);
    expr_free(e1); expr_free(r1); expr_free(e2); expr_free(r2);
}
static void takes_fast_path(const char* setup, const char* body, int64_t n) {
    Expr* se = parse_expression(setup); expr_free(evaluate(se)); expr_free(se);
    Expr* b = parse_expression(body);
    Expr* r = numloop_do_count(b, n);
    ASSERT_MSG(r != NULL, "numloop declined %s", body);
    if (r) expr_free(r);
    expr_free(b);
}
static void test_compound_assign_fast_path(void) {
    takes_fast_path("s = 0.", "s += Sin[0.001]", 10);
    takes_fast_path("s = 5.", "s -= 0.5", 10);
    takes_fast_path("s = 1.", "s *= 1.0001", 10);
    takes_fast_path("k = 0", "k++", 10);
    takes_fast_path("k = 0", "++k; k--; k += 2", 10);
    takes_fast_path("s = 0.; t = 1.", "t *= 1.5; s += t", 10);
}
static void test_compound_assign_same_as_interp(void) {
    same("Module[{s = 0.}, Do[s += Sin[i 0.001], {i, 1000}]; s]");
    same("Module[{s = 0.}, Do[s += Sin[i 0.001], {i, 1000}]; s] === "
         "Module[{s = 0.}, Do[s = s + Sin[i 0.001], {i, 1000}]; s]");
    same("Module[{k = 0}, Do[k += 3, {10}]; k]");               /* stays Integer */
    same("Module[{k = 0}, Do[k++, {10}]; k]");
    same("Module[{k = 10}, Do[--k, {3}]; k]");
    same("Module[{k = 1}, Do[k *= 2, {70}]; k]");                /* bigint promotion */
    same("Module[{x = 5.}, Do[x -= 0.5, {4}]; x]");
    same("Module[{x = 2}, Do[x /= 2, {3}]; x]");                 /* DivideBy: interpreter */
    same("Module[{i = 0}, While[i < 5, i += 1]; i]");
    same("Module[{z = 0.}, For[j = 1, j <= 100, j++, z += 1./j]; z]");
    same("Module[{x = 1/3}, Do[x += 1, {3}]; x]");               /* exact rational seed */
}

/* ---------------- Writeback keeps the source's presentation ----------------
 * The Part-assignment loop and the array block wrote their buffer back as a
 * VISIBLE NDArray[...] whatever the variable held, so a packed List became an
 * NDArray after the loop: b === {...} was False (v0.7624). */
static void test_writeback_keeps_presentation(void) {
    expect_full("Module[{b = Table[0., {5}]}, Do[b[[i]] = i 0.5, {i, 5}]; "
                "{Head[b], Developer`PackedArrayQ[b], b === {0.5, 1., 1.5, 2., 2.5}}]",
                "List[List, True, True]");
    expect_full("Module[{x = N[Range[5]]/10}, Do[x = 3.5 x (1 - x), {3}]; "
                "{Head[x], Developer`PackedArrayQ[x]}]", "List[List, True]");
    expect_full("Module[{b = NDArray[{0., 0., 0.}]}, Do[b[[i]] = i 0.5, {i, 3}]; Head[b]]", "NDArray");
    expect_full("Module[{x = NDArray[N[Range[5]]/10]}, Do[x = 3.5 x (1 - x), {3}]; Head[x]]", "NDArray");
    same("Module[{b = Table[0., {5}]}, Do[b[[i]] = i 0.5, {i, 5}]; b]");
    same("Module[{x = N[Range[5]]/10}, Do[x = 3.5 x (1 - x), {3}]; x]");
}

/* ---------------- Read-only global arrays (v0.7628) ----------------
 * A packed List / NDArray held in a global and read by index, Part[v, i..],
 * is a read-only array of the block: the loop reads its buffer directly
 * instead of falling to the interpreter (~1200 ns/iteration before). */
static void test_ro_global_array_reads(void) {
    takes_fast_path("vro = N[Range[1000]]/7; s = 0.", "s = s + vro[[3]]^2", 10);
    same("vro = N[Range[1000]]/7; Module[{s = 0.}, Do[s = s + vro[[i]] vro[[i]], {i, 1000}]; s]");
    same("vro = N[Range[1000]]/7; Module[{s = 0}, Do[s += vro[[i]], {i, 1000}]; s]");
    same("mro = N[Table[i + j/3, {i, 20}, {j, 30}]]; Module[{s = 0.}, Do[s = s + mro[[i, j]], {i, 20}, {j, 30}]; s]");
    same("wro = {1, 2, 3}; Module[{k = 0}, Do[k = k + wro[[i]], {i, 3}]; k]");   /* int: interpreter */
    same("wro = {1., 2., 3.}; Module[{k = 0.}, Quiet[Do[k = k + wro[[i]], {i, 4}]]; k]");   /* out of range */
    same("wro = {1., 2., 3.}; Module[{k = 0.}, Do[k = k + wro[[-i]], {i, 3}]; k]");        /* negative */
    same("uro = NDArray[{1., 2.}]; Module[{k = 0.}, Do[k = k + uro[[i]], {i, 2}]; k]");
}

/* ---------------- No speculative evaluation of user code ---------------- */
/*
 * compile_walk() const-folds any variable-free subexpression, and const_fold()
 * *evaluates* what it is handed. Handing it a user-defined call therefore ran
 * that call an extra time, which is observable two ways: side effects fire once
 * too often, and the probe pays the call's full cost only to discard a
 * non-numeric result. const_foldable() now restricts folding to a syntactic
 * numeric grammar, so a body carrying a user head bails to the interpreter.
 */
static void test_no_speculative_side_effect(void) {
    /* `f` is called exactly `n` times, not n+1. Regression: this reported 6. */
    expect_full("Module[{c = 0, y}, f[] := (c = c + 1; 1.5); "
                "Do[y = f[], {5}]; c]", "5");
}

static void test_no_speculative_side_effect_range(void) {
    /* Same for the {i, imin, imax} form, whose RHS is likewise variable-free
     * (the loop counter does not appear in it). */
    expect_full("Module[{c = 0, y}, g[] := (c = c + 1; 2.5); "
                "Do[y = g[], {i, 1, 4}]; c]", "4");
}

static void test_no_speculative_numericalize(void) {
    /* const_fold() numericalizes BEFORE evaluating, so a speculative fold of a
     * user call rewrote exact integer arguments to machine reals. Here that
     * would turn Table's bound and Part's subscripts into 21., neither of which
     * resolves -- silently correct (the interpreter re-runs it) but ~4x slower.
     * Pin the shape: the fold must not happen, so the count stays at 1. */
    expect_full("Module[{c = 0, grid, y}, "
                "grid = Table[1. i j, {i, 1, 4}, {j, 1, 4}]; "
                "h[u_, n_] := (c = c + 1; Table[u[[i, j]] + 1., {i, 1, n}, {j, 1, n}]); "
                "Do[y = h[grid, 4], {1}]; c]", "1");
}

static void test_no_fold_of_delayed_ownvalue(void) {
    /* A SetDelayed OwnValue is re-run on every read, so it must not be frozen
     * into the compiled program as a loop constant. Regression: the second
     * form folded `xx` once and reported 1 instead of 5. */
    expect_full("Module[{c = 0, y}, xx := (c = c + 1; 1.5); "
                "Do[y = xx, {5}]; c]", "5");
    expect_full("Module[{c = 0, y}, zz := (c = c + 1; 1.5); "
                "Do[y = zz + 1., {5}]; c]", "5");
}

static void test_const_fold_still_folds_numerics(void) {
    /* The folding this gate protects must survive: Pi, Sqrt[2] and Rational
     * are still collapsed to a single machine constant, so these stay on the
     * fast path and agree with the interpreter. */
    diff("Module[{s = 0.}, Do[s = s + Pi i, {i, 1, 500}]; s]");
    diff("Module[{s = 0.}, Do[s = s + Sqrt[2] i + 1/3, {i, 1, 500}]; s]");
    diff("Module[{x = 0.5}, Do[x = Cos[x] + Pi/4, {200}]; x]");
}

/* E^x in a mapped pure function is Exp[x], bit for bit (it lowered as
 * pow(N[E], x): 3.7e-14 off at x = 700; adversarial round 2 #6). */
static void test_map_e_power_is_exp(void) {
    Expr* e = parse_expression("xs = {10.3, 100.7, 300.3, 700.1, 709.7}; "
        "{Map[E^# &, xs] === Exp[xs], Map[Function[v, E^v], xs] === Exp[xs], "
        "Map[E^(2 #) &, xs/2] === Exp[xs], Map[E^# + 1. &, xs] === Exp[xs] + 1.}");
    Expr* r = evaluate(e);
    char* s = expr_to_string(r);
    ASSERT_STR_EQ(s, "{True, True, True, True}");
    free(s); expr_free(r); expr_free(e);
}

/* ================= The list-producing heads =================
 *
 * NestList / FoldList / NestWhileList / FixedPointList / Scan / Accumulate.
 * These differ from their scalar twins in EXPOSING every intermediate value
 * rather than only the last, which is what makes the exactness boundary below
 * observable at all.
 */

/* Differential over a whole result tree: same shape and same element types, with
 * Reals compared to floating-point rounding (the interpreter's Orderless
 * Plus/Times can fold operands in a data-dependent order, so the last ULP is not
 * reproducible by a static compile -- see `diff` above). Comparing the TYPES
 * strictly is the point: the bugs this guards against replace an exact Integer
 * with a Real of the same value, which no numeric tolerance would catch. */
static void diff_tree(const Expr* a, const Expr* b, const char* input) {
    ASSERT_MSG(a && b && a->type == b->type,
               "%s: type mismatch (%d vs %d)", input,
               a ? (int)a->type : -1, b ? (int)b->type : -1);
    if (a->type == EXPR_REAL) {
        double scale = fabs(b->data.real) > 1.0 ? fabs(b->data.real) : 1.0;
        ASSERT_MSG(fabs(a->data.real - b->data.real) / scale < 1e-9,
                   "%s: fast=%.17g interp=%.17g", input, a->data.real, b->data.real);
        return;
    }
    if (a->type == EXPR_FUNCTION) {
        ASSERT_MSG(a->data.function.arg_count == b->data.function.arg_count,
                   "%s: length %zu vs %zu", input,
                   a->data.function.arg_count, b->data.function.arg_count);
        diff_tree(a->data.function.head, b->data.function.head, input);
        for (size_t i = 0; i < a->data.function.arg_count; i++)
            diff_tree(a->data.function.args[i], b->data.function.args[i], input);
        return;
    }
    char* sa = expr_to_string_fullform((Expr*)a);
    char* sb = expr_to_string_fullform((Expr*)b);
    ASSERT_MSG(strcmp(sa, sb) == 0, "%s: %s vs %s", input, sa, sb);
    free(sa); free(sb);
}

static void diff_list(const char* input) {
    numloop_set_enabled(true);
    Expr* e1 = parse_expression(input); Expr* r1 = evaluate(e1);
    numloop_set_enabled(false);
    Expr* e2 = parse_expression(input); Expr* r2 = evaluate(e2);
    numloop_set_enabled(true);
    diff_tree(r1, r2, input);
    expr_free(e1); expr_free(r1); expr_free(e2); expr_free(r2);
}

static void test_diff_nestlist_logistic(void) {
    diff_list("NestList[3.5 # (1 - #)&, 0.31, 400]");
    diff_list("NestList[Cos, 1.0, 60]");
    diff_list("NestList[Sqrt[# + 1.0]&, 2.0, 40]");
    diff_list("NestList[#^2&, 1.5, 0]");       /* n = 0 -> just the seed */
}
static void test_diff_foldlist(void) {
    diff_list("FoldList[#1 + #2&, 0., Table[N[i]/50, {i, 1, 50}]]");
    diff_list("FoldList[#1 + Sin[#2]&, 0., Table[N[i], {i, 1, 40}]]");
    diff_list("FoldList[#1 #2&, 1., {1.5, 2.5, 0.5, 3.5}]");
    /* Exact elements, Real-literal body: every computed iterate is Real, so the
     * compiled run is licensed (the SIAM D10 random recurrence shape). */
    diff_list("FoldList[2. + #2/#1&, 1., {1, -1, -1, 1, 1, -1, 1, -1, -1}]");
    diff_list("FoldList[3. + 2 #2/#1&, 1., {1, 0, -1, 1, 0, -1}]");
    diff_list("FoldList[#1 + 0.5 #2^2&, 1., Range[300]]");
    diff_list("SeedRandom[7]; FoldList[2.5 + #2/#1&, 1., RandomInteger[{-1, 1}, 5000]]");
    diff("Fold[3. + #2/#1&, 1, {1, -1, 1, 1, -1}]");    /* exact seed, scalar */
    expect_full("FoldList[#2 + 0. #1&, 1., {1, 2}]", "List[1.0, 1.0, 2.0]");
}
static void test_diff_nestwhilelist(void) {
    diff_list("NestWhileList[# + 1.&, 0., # < 50.&]");
    diff_list("NestWhileList[#/2.&, 1024., # > 1.&]");
    diff_list("NestWhileList[2. #&, 1., # < 1000.&]");
}
static void test_diff_fixedpointlist(void) {
    diff_list("FixedPointList[Cos, 1.0]");
    diff_list("FixedPointList[Sqrt[# + 1.]&, 2.0]");
}
static void test_diff_accumulate(void) {
    diff_list("Accumulate[Table[N[i]/7, {i, 1, 200}]]");
    diff_list("Accumulate[{-1.5, 2.25, 0., 8.125}]");
}
static void test_scan_returns_null(void) {
    /* Scan answers Null and, for a numeric body, has no side effect to show for
     * itself -- the fast path must still agree on that, and must not disturb the
     * list it walked. */
    expect_full("Scan[Sin[#] + 1.&, {1., 2., 3.}]", "Null");
    expect_full("Module[{l = {1., 2., 3.}}, Scan[2. #&, l]; l]",
                "List[1.0, 2.0, 3.0]");
}
static void test_scan_side_effects_still_run(void) {
    /* A body with a side effect is not numeric-closed, so it must NOT be
     * fast-pathed away -- every element still gets visited. A global counter,
     * not a Module-local one: a Function body does not close over a Module's
     * renamed local here, so the Module spelling would be measuring that
     * (pre-existing) scoping behaviour rather than this fast path. */
    expect_full("scanctr = 0; Scan[(scanctr = scanctr + 1)&, {1., 2., 3., 4.}]; scanctr",
                "4");
    expect_full("scanctr2 = 0; Scan[(scanctr2 = scanctr2 + 1; #)&, {1., 2., 3.}]; scanctr2",
                "3");
    /* Print is outside the compilable subset, so Scan[Print, ...] is untouched. */
    expect_full("Scan[Print, {1., 2.}]", "Null");
}

/* ---------------- The exactness boundary ----------------
 *
 * A Real literal in the body makes every COMPUTED value inexact, but a value the
 * head passes through UNEVALUATED keeps the exact type it came in with. Each
 * case below returned a Real where the interpreter answers exact before the
 * pass-through rule was stated in numloop.h; the first five were live on the
 * shipped scalar paths, not just the *List ones added alongside them.
 */
static void test_exact_passthrough_scalar(void) {
    expect_full("Nest[# + 0.&, 1, 0]", "1");            /* n = 0: seed, untouched */
    expect_full("NestWhile[# + 0.&, 1, # < 0&]", "1");  /* test fails immediately */
    expect_full("Map[#&, {1., 2, 3}]", "List[1.0, 2, 3]");
    expect_full("Fold[#2&, 1., {1, 2, 3}]", "3");       /* body returns the element */
    expect_full("Fold[#1&, 1, {1., 2.}]", "1");         /* body returns the seed */
}
static void test_exact_passthrough_list(void) {
    expect_full("NestList[# + 0.&, 1, 3]", "List[1, 1.0, 1.0, 1.0]");
    expect_full("FoldList[#2&, 1., {1, 2, 3}]", "List[1.0, 1, 2, 3]");
    expect_full("FoldList[#1 + #2&, 0, {1, 2., 3}]", "List[0, 1, 3.0, 6.0]");
    /* The exact seed also changes the LENGTH here: SameQ separates 1 from 1.,
     * so the interpreter takes one extra step. */
    expect_full("FixedPointList[# + 0.&, 1]", "List[1, 1.0, 1.0]");
    expect_full("Accumulate[{1, 2., 3}]", "List[1, 3.0, 6.0]");
}
static void test_list_fallback_exact_and_symbolic(void) {
    expect_full("NestList[#^2&, 2, 3]", "List[2, 4, 16, 256]");
    expect_full("FoldList[#1 + #2&, 0, {1, 2, 3}]", "List[0, 1, 3, 6]");
    expect_full("Accumulate[{1, 2, 3}]", "List[1, 3, 6]");
    expect_full("NestWhileList[# + 1&, 0, # < 3&]", "List[0, 1, 2, 3]");
    /* A symbolic element leaves the whole call to the interpreter. */
    expect_full("FoldList[#1 + #2&, 0., {1., 2., x}]",
                "List[0.0, 1.0, 3.0, Plus[3.0, x]]");
    expect_full("Accumulate[{1., 2., x}]", "List[1.0, 3.0, Plus[3.0, x]]");
}
static void test_list_nonfinite_falls_back(void) {
    /* A non-finite intermediate abandons the compiled run, so what the caller
     * sees is whatever the interpreter produces -- these assert that outcome,
     * which is the whole content of the bail contract. A libm inf.0 never
     * escapes a Mathilda result: a numeric head promotes an overflow to an
     * extended-exponent real (#^2 via Power: 10.^200 -> 10^400 -> 10^800), and
     * since the numeric-tower review (C2) Plus/Times past the double range do
     * the same, at machine precision (never inf.0, no longer Overflow[]). Both
     * paths still land on the same answer -- the compiled run bails, the
     * interpreter answers. The extended-exponent reals keep 53 bits
     * (precision 15.95...): squaring rounds them just below 10^400 and 10^800
     * (10^400 - 3.08*10^383), which shows the 15 digits above that precision,
     * rounded up to 1.00000000000000. */
    expect_full("NestList[#^2&, 10.^200, 2]",
                "List[1.0*^200, 1.0*^400, 1.0*^800]");
    expect_full("Accumulate[{1.*^308, 1.*^308}]", "List[1.0*^308, 2.0*^308]");
    expect_full("FoldList[#1 + #2&, 0., {1.*^308, 1.*^308}]",
                "List[0.0, 1.0*^308, 2.0*^308]");
}

/* The int64 exact-loop fast path (src/numloop.c): a counter loop with an integer
 * accumulator and no inexact leaf now runs in overflow-checked int64 rather than
 * bailing to the interpreter. The result is an exact Integer, and on overflow or
 * a non-integer-closed step the whole run bails so the answer is still the
 * interpreter's exact one (bignum / Rational). */
static void test_int64_exact_loops(void) {
    /* Large exact sum -- the fast path, and an Integer (not a Real) result. */
    expect_full("Module[{s = 0}, Do[s = s + i, {i, 1, 100000}]; s]", "5000050000");
    expect_full("Module[{s = 0}, Do[s = s - i, {i, 1, 100}]; s]", "-5050");
    /* i^2 in the body compiles to POWI and stays integer. */
    expect_full("Module[{s = 0}, Do[s = s + i^2, {i, 1, 100}]; s]", "338350");
    /* A product that overflows int64 -> bail -> the interpreter's exact bignum
     * (25! > 2^63). This is the parity crux: never a wrapped int64. */
    expect_full("Module[{p = 1}, Do[p = p*i, {i, 1, 25}]; p]",
                "15511210043330985984000000");
    /* Additive overflow just past INT64_MAX -> bail -> exact bignum. */
    expect_full("Module[{s = 9223372036854775800}, Do[s = s + i, {i, 1, 10}]; s]",
                "9223372036854775855");
    /* A rational step is not integer-closed -> bail -> exact Rational. */
    expect_full("Module[{s = 0}, Do[s = s + i/2, {i, 1, 10}]; s]", "Rational[55, 2]");
    /* For with an integer accumulator and counter. */
    expect_full("Module[{s = 0, i = 0}, For[i = 1, i <= 100, i++, s = s + i]; s]",
                "5050");
    /* A bare-count Do reading a free symbol stays symbolic (declines the path). */
    expect_full("Module[{s = 0}, Do[s = s + a, {5}]; s]", "Times[5, a]");
}


/* ---------------- Fold over rows / vector accumulator / exact ----------------
 * The fast path and the interpreter must agree EXACTLY (FullForm), including
 * which calls decline. */
static void same_full(const char* input) {
    numloop_set_enabled(true);
    Expr* e1 = parse_expression(input); Expr* r1 = evaluate(e1);
    char* s1 = expr_to_string_fullform(r1);
    numloop_set_enabled(false);
    Expr* e2 = parse_expression(input); Expr* r2 = evaluate(e2);
    char* s2 = expr_to_string_fullform(r2);
    numloop_set_enabled(true);
    ASSERT_MSG(strcmp(s1, s2) == 0, "%s: fast %s vs interp %s", input, s1, s2);
    free(s1); free(s2);
    expr_free(e1); expr_free(r1); expr_free(e2); expr_free(r2);
}

static void test_fold_rows_and_vectors(void) {
    const char* r = "{{3, 1}, {3, -1}, {1, 2}, {4, 0}, {2, -3}}";
    char buf[512];
    const char* bodies[] = {
        "FoldList[#2[[1]] + #2[[2]]/#1 &, 1., %s]",          /* exact rows, Real acc */
        "Fold[#2[[-1]] + #1 #2[[1]] &, 0.5, %s]",
        "FoldList[Function[{a, b}, b[[1]] - Sin[a] b[[2]]], 1., %s]",
        "FoldList[#1 + #2 &, 1., %s]",                        /* whole row: decline */
        "FoldList[#1 + #2[[3]] &, 1., %s]",                   /* out of range */
        "FoldList[#2[[1]] &, 1., %s]",                        /* exact passthrough */
        "Fold[{#1[[2]], #2[[1]] #1[[2]] + #2[[2]] #1[[1]]} &, {1, 1}, %s]",
        "FoldList[{#1[[2]], #2[[1]] #1[[2]] + #2[[2]] #1[[1]]} &, {1, 1}, %s]",
        "FoldList[{#1[[2]], #2[[1]] #1[[2]] + #2[[2]] #1[[1]]} &, {1., 1.}, %s]",
        "FoldList[{#2[[1]], #1[[1]]} &, {1., 2.}, %s]",       /* exact component: decline */
        "FoldList[{#1[[2]], #1[[1]] + #2[[1]]} &, {1, 2.}, %s]", /* mixed seed */
        "Fold[#1^0 + #2[[1]] &, 0, %s]",                      /* 0^0 */
        "Fold[#1/2 + #2[[1]] &, 0, %s]",                      /* rational body */
    };
    for (size_t i = 0; i < sizeof bodies / sizeof bodies[0]; i++) {
        snprintf(buf, sizeof buf, bodies[i], r);
        same_full(buf);
    }
    same_full("Fold[#1 + #2^2 &, 0, Range[-50, 50]]");
    same_full("FoldList[#1 #2 + 1 &, 1, Range[-6, 6]]");
    same_full("Fold[{#1[[1]] + #2, #1[[2]] #2} &, {0, 1}, Range[1, 30]]");
    /* exact growth past int64: GMP, still the interpreter's value */
    same_full("Last[Fold[{#1[[2]], 3 #1[[2]] + #1[[1]]} &, {1, 1}, Range[400]]]");
    /* an inner pure function applied in the body is beta-reduced */
    same_full("Fold[{#1[[2]], (5/2 #1[[2]] + #2 #1[[1]] &)[#1, #2]} &, {1, 1}, "
              "{1, -1, -1, 1, 1, 1, -1, 1}]");
    same_full("Fold[{#1[[2]], Function[{u, v}, u[[2]] v - u[[1]]][#1, #2]} &, {1, 1}, "
              "{1, -1, -1, 1, 1}]");
    same_full("FoldList[(#1 + ## &)[#1, #2] &, 1., Range[5]]");        /* ##: decline */
    same_full("FoldList[(#1 + #3 &)[#1, #2] &, 1., Range[3]]");        /* #3: decline */
    /* rationals: exact mpq, a zero denominator declines (message, as interpreted) */
    same_full("Fold[#1/3 + #2 &, 1/2, Range[30]]");
    same_full("FoldList[{#1[[2]], #1[[1]]/(#1[[2]] + #2)} &, {1, 2}, {1, 1, -3, 2}]");
    same_full("Fold[#1^-2 + #2 &, 1, {1, 2}]");
    same_full("Quiet[Fold[1/(#1 - 1) + #2 &, 2, {0, 0, 1}]]");
    /* a packed row buffer gives a packed history */
    expect_full("PackedArrayQ[FoldList[#2[[1]] + #2[[2]]/#1 &, 1., "
                "RandomChoice[{1, 1} -> {{3, 1}, {3, -1}}, 10^4]]]", "True");
    expect_full("PackedArrayQ[FoldList[{#1[[2]], 0.5 #1[[1]] + #2} &, {1., 1.}, "
                "RandomReal[1, 10^4]]]", "True");
}

/* An infinity or NaN made inside a step and then absorbed (Exp[-1/x] at 0.
 * is Exp[-inf] = 0.; 0.^0 was 1.) gave a finite answer where the interpreter
 * answers Indeterminate.  The IEEE divide-by-zero / invalid flags now decline
 * the run before its writeback, so the interpreter answers -- value AND
 * message (Check takes its branch). */
static void test_nonfinite_intermediate_declines(void) {
    same_full("Quiet[Map[Exp[-1/#] &, {0., 1., -1., 2.}]]");
    same_full("Quiet[Map[ArcTan[1/#] &, {0., 1., 2., 3.}]]");
    same_full("Quiet[Map[#^0 &, {0., 1., 2., 3.}]]");
    same_full("Quiet[Nest[#^0 &, 0., 1]]");
    same_full("Quiet[FoldList[#1 + #2^0 &, 0., {0., 1., 2., 3.}]]");
    same_full("Quiet[NestList[Tanh[1/#] &, 0., 2]]");
    same_full("Module[{s = 0.}, Quiet[Do[s += Exp[-1/(i - 1.)], {i, 3}]]; s]");
    same_full("Module[{s = 0., i}, Quiet[For[i = 0, i < 3, i++, s += Erf[1/(i + 0.)]]]; s]");
    assert_eval_eq("Map[Exp[-1/#] &, {0., 1., 2., 3.}] // Quiet // First", "Indeterminate", 0);
    assert_eval_eq("Check[Map[#^0 &, {0., 1., 2., 3.}], \"msg\"]", "\"msg\"", 0);
    /* the ordinary case still takes the fast path */
    takes_fast_path("s = 0.", "s += Exp[-1/2.]", 10);
}

int main(void) {
    symtab_init();
    core_init();

    /* Differential (bit-identical fast vs interpreted) */
    TEST(test_fold_rows_and_vectors);
    TEST(test_nonfinite_intermediate_declines);
    TEST(test_diff_nest_logistic);
    TEST(test_diff_nest_cos);
    TEST(test_diff_nest_real_seed_pow);
    TEST(test_diff_nest_div);
    TEST(test_diff_nest_transcendental);
    TEST(test_diff_nest_body_real_forces);
    TEST(test_diff_nest_sqrt);
    TEST(test_diff_do_logistic);
    TEST(test_diff_do_real_seed);
    TEST(test_diff_do_trig);
    TEST(test_diff_for_logistic);
    TEST(test_diff_for_uses_counter);
    TEST(test_diff_while);
    TEST(test_diff_do_compound);
    TEST(test_diff_do_compound_multivar);
    TEST(test_diff_do_range_sumsq);
    TEST(test_diff_for_compound);
    TEST(test_diff_while_compound);
    TEST(test_diff_fold_sumsq);
    TEST(test_diff_fold_logistic);
    TEST(test_diff_fold_real_elems);
    TEST(test_diff_fixedpoint_cos);
    TEST(test_diff_fixedpoint_sqrt);
    TEST(test_diff_nestwhile_halve);
    TEST(test_diff_nestwhile_double);
    TEST(test_diff_nest_cos_head);
    TEST(test_diff_nest_array_logistic);
    TEST(test_diff_nest_array_cos);
    TEST(test_diff_nest_array_2d);
    TEST(test_diff_do_array_logistic);
    TEST(test_diff_do_array_compound);
    TEST(test_diff_do_part_fill);
    TEST(test_diff_do_part_reads);
    TEST(test_diff_for_part);
    TEST(test_diff_do_part_2d);
    TEST(test_diff_do_part_2d_reads);
    TEST(test_map_fast);
    TEST(test_map_body_real);
    TEST(test_map_bare_head);
    TEST(test_map_fallback_exact);
    TEST(test_map_fallback_symbolic);
    TEST(test_map_fallback_free_symbol);

    /* Fallback (exact / symbolic must be untouched) */
    TEST(test_fallback_nest_exact_int);
    TEST(test_fallback_nest_symbolic);
    TEST(test_fallback_do_exact_int);
    TEST(test_fallback_nest_symbolic_body);
    TEST(test_fallback_nest_zero_times);
    TEST(test_fallback_fold_exact);
    TEST(test_fallback_nestwhile_predicate);
    TEST(test_fallback_nestwhile_exact_int);
    TEST(test_fallback_fixedpoint_exact);
    TEST(test_fallback_do_compound_symbolic);
    TEST(test_fallback_do_compound_nonset);
    TEST(test_compound_assign_fast_path);
    TEST(test_compound_assign_same_as_interp);
    TEST(test_writeback_keeps_presentation);
    TEST(test_ro_global_array_reads);
    TEST(test_int64_exact_loops);

    /* The list-producing heads */
    TEST(test_diff_nestlist_logistic);
    TEST(test_diff_foldlist);
    TEST(test_diff_nestwhilelist);
    TEST(test_diff_fixedpointlist);
    TEST(test_diff_accumulate);
    TEST(test_scan_returns_null);
    TEST(test_scan_side_effects_still_run);

    /* The exactness boundary: a passed-through value keeps its exact type */
    TEST(test_exact_passthrough_scalar);
    TEST(test_exact_passthrough_list);
    TEST(test_list_fallback_exact_and_symbolic);
    TEST(test_list_nonfinite_falls_back);

    /* No speculative evaluation of user code in the fast-path builder */
    TEST(test_no_speculative_side_effect);
    TEST(test_no_speculative_side_effect_range);
    TEST(test_no_speculative_numericalize);
    TEST(test_no_fold_of_delayed_ownvalue);
    TEST(test_const_fold_still_folds_numerics);
    TEST(test_map_e_power_is_exp);

    printf("All numloop tests passed!\n");
    return 0;
}
