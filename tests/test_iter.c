#include "iter.h"
#include "expr.h"
#include "eval.h"
#include "parse.h"
#include "print.h"
#include "test_utils.h"
#include "symtab.h"
#include "core.h"
#include <stdio.h>
#include <string.h>

void test_do() {
    assert_eval_eq("Do[x, 3]", "Null", 0);
    assert_eval_eq("Do[x, {i, 2}]", "Null", 0);

    // Testing variable substitution
    assert_eval_eq("x = 0; Do[x = x + i, {i, 5}]; x", "15", 0);

    // Testing multiple loops
    assert_eval_eq("x = 0; Do[x = x + i * j, {i, 3}, {j, 2}]; x", "18", 0);

    // Testing Control Flow (Break)
    assert_eval_eq("x = 0; Do[If[i == 3, Break[]]; x = x + i, {i, 5}]; x", "3", 0);

    // Testing Control Flow (Continue)
    assert_eval_eq("x = 0; Do[If[i == 3, Continue[]]; x = x + i, {i, 5}]; x", "12", 0);

    // Testing Control Flow (Return)
    assert_eval_eq("Do[If[i == 3, Return[i * 10]], {i, 5}]", "30", 0);

    // Testing infinite loop bounded by Break
    assert_eval_eq("x = 0; i = 1; Do[If[i > 5, Break[]]; x = x + i; i = i + 1, Infinity]; x", "15", 0);
}

void test_for() {
    assert_eval_eq("For[i=0, i<4, i=i+1, x]", "Null", 0);
    assert_eval_eq("x = 0; For[i=0, i<4, i=i+1, x = x + i]; x", "6", 0);
    assert_eval_eq("t=1; For[k=1, k<=5, k=k+1, t=t*k; If[k<2, Continue[]]; t=t+2]; t", "292", 0);
    assert_eval_eq("For[i=1, i<1000, i=i+1, If[i>10, Break[]]]; i", "11", 0);
    assert_eval_eq("For[a < b, 1, 0]", "Null", 0);
}

/* ===================================================================== */
/*  Break / Continue                                                     */
/* ===================================================================== */

/* Break[] exits the nearest enclosing Do/For/While; the loop then yields
 * Null. Continue[] skips the remainder of the body and moves to the next
 * iteration. These cases mirror the Wolfram Language reference transcripts. */
void test_break_in_all_loops() {
    // Do: sum 1+2 then Break when i>2  -> 3
    assert_eval_eq("s=0; Do[If[i>2,Break[]]; s=s+i, {i,10}]; s", "3", 0);
    // For: exit as soon as i>2  -> i left at 3
    assert_eval_eq("For[i=1,i<=10,i++,If[i>2,Break[]]]; i", "3", 0);
    // While: exit as soon as i>2  -> i left at 3
    assert_eval_eq("i=1; While[i<=10, If[i>2,Break[]]; i++]; i", "3", 0);
}

void test_continue_in_all_loops() {
    // Skip even i, sum the odds 1..10  -> 25 in each loop kind.
    assert_eval_eq("r=0; Do[If[EvenQ[i],Continue[]]; r+=i, {i,10}]; r", "25", 0);
    assert_eval_eq("r=0; For[i=1,i<=10,i++, If[EvenQ[i],Continue[]]; r+=i]; r", "25", 0);
    assert_eval_eq("r=0; i=0; While[i<10, i++; If[EvenQ[i],Continue[]]; r+=i]; r", "25", 0);
}

// Continue must still advance a Do arithmetic-progression counter (guards the
// iter.c range-advance branch) -- sum odds in {i,1,6,2} skipping 3 -> 1+5 = 6.
void test_continue_advances_do_range_counter() {
    assert_eval_eq("r=0; Do[If[i==3,Continue[]]; r+=i, {i,1,6,2}]; r", "6", 0);
}

// A loop exited via Break yields Null.
void test_break_loop_returns_null() {
    assert_eval_eq("Do[Break[], {i,5}]", "Null", 0);
    assert_eval_eq("Clear[i]; i=0; While[True, Break[]]", "Null", 0);
}

// Break escapes only the innermost loop, not the enclosing one.
void test_break_is_local_to_innermost_loop() {
    // Inner Do increments s once (j==2 breaks after one add) per outer i.
    assert_eval_eq("s=0; Do[Do[If[j==2,Break[]]; s=s+1, {j,5}], {i,3}]; s", "3", 0);
}

// Break[]/Continue[] with no enclosing loop: emit <head>::nofwd (stderr) and
// return Hold[...] so the marker is rendered inert.
void test_break_continue_out_of_loop() {
    assert_eval_eq("Break[]", "Hold[Break[]]", 0);
    assert_eval_eq("Continue[]", "Hold[Continue[]]", 0);
    // Reached at the end of a CompoundExpression, still uncaught at top level.
    assert_eval_eq("1; Break[]", "Hold[Break[]]", 0);
}

// Wrong arity: Break/Continue take no arguments; the call stays unevaluated
// (an argx message is emitted to stderr).
void test_break_continue_arity() {
    assert_eval_eq("Break[1]", "Break[1]", 0);
    assert_eval_eq("Continue[1, 2]", "Continue[1, 2]", 0);
}

// Both are Protected builtins and cannot be redefined.
void test_break_continue_protected() {
    assert_eval_eq("MemberQ[Attributes[Break], Protected]", "True", 0);
    assert_eval_eq("MemberQ[Attributes[Continue], Protected]", "True", 0);
}

// Docstrings are attached and describe the loop behaviour.
void test_break_continue_docstrings() {
    struct Expr* eb = parse_expression("Information[\"Break\"]");
    struct Expr* rb = evaluate(eb);
    ASSERT(rb != NULL && rb->type == EXPR_STRING);
    ASSERT(strstr(rb->data.string, "Break") != NULL);
    ASSERT(strstr(rb->data.string, "loop") != NULL);
    expr_free(eb);
    expr_free(rb);

    struct Expr* ec = parse_expression("Information[\"Continue\"]");
    struct Expr* rc = evaluate(ec);
    ASSERT(rc != NULL && rc->type == EXPR_STRING);
    ASSERT(strstr(rc->data.string, "Continue") != NULL);
    ASSERT(strstr(rc->data.string, "loop") != NULL);
    expr_free(ec);
    expr_free(rc);
}

/* ===================================================================== */
/*  While                                                                */
/* ===================================================================== */

// While with False test -- body must never execute.
void test_while_false_test_never_executes_body() {
    assert_eval_eq("Clear[x]; x = 0; While[False, x = x + 1]; x", "0", 0);
}

// Basic counted loop: accumulate sum of 1..3.
void test_while_basic_accumulate() {
    assert_eval_eq("Clear[n, s]; n = 1; s = 0; While[n < 4, s = s + n; n = n + 1]; {n, s}",
                   "{4, 6}", 0);
}

// Loop that exits because test immediately fails.
void test_while_test_fails_first_iteration() {
    assert_eval_eq("Clear[n]; n = 10; While[n < 4, n = n + 1]; n", "10", 0);
}

// While[test] -- body implicitly Null; test has a side effect. Manually
// step a counter from within the test using CompoundExpression to emulate
// `While[++n < 4]`.
void test_while_null_body() {
    assert_eval_eq("Clear[n]; n = 1; While[n = n + 1; n < 4]; n", "4", 0);
}

// GCD via While -- canonical Euclid's-algorithm example from the spec.
void test_while_gcd_via_euclid() {
    assert_eval_eq("Clear[a, b, t]; a = 27; b = 6; While[b != 0, t = b; b = Mod[a, b]; a = t]; a",
                   "3", 0);
}

// Break[] must exit While and leave the enclosing counter at the right value.
void test_while_break() {
    assert_eval_eq("Clear[n]; n = 1; While[True, If[n > 10, Break[]]; n = n + 1]; n",
                   "11", 0);
}

// Continue[] must skip the rest of the body and re-enter the test loop.
// Accumulate 1..10 but skip even numbers: expect 1+3+5+7+9 = 25.
void test_while_continue() {
    assert_eval_eq(
        "Clear[n, s]; n = 0; s = 0;"
        " While[n < 10,"
        "   n = n + 1;"
        "   If[Mod[n, 2] == 0, Continue[]];"
        "   s = s + n];"
        " s", "25", 0);
}

// Return[val] inside the body stops the While, which passes Return[val] up to
// the enclosing definition (the reference: at the top level it stays
// Return[25]; inside f[] := ... the function yields 25). Return[val, While]
// makes the While itself yield val.
void test_while_return_value() {
    assert_eval_eq("Clear[n]; n = 0; While[True, n = n + 1; If[n == 5, Return[n * n]]]",
                   "Return[25]", 0);
    assert_eval_eq("Clear[wrv]; wrv[] := Module[{n = 0}, While[True, n = n + 1; If[n == 5, Return[n * n]]]; 0]; wrv[]",
                   "25", 0);
    assert_eval_eq("Clear[n]; n = 0; While[True, n = n + 1; If[n == 5, Return[n * n, While]]]",
                   "25", 0);
}

// While returning Null when no Return fires.
void test_while_returns_null() {
    assert_eval_eq("Clear[n]; n = 0; While[n < 3, n = n + 1]",
                   "Null", 0);
}

// Nested While loops: compute the sum of the products i*j for
// 1 <= i < 3 and 1 <= j < 3  --> 1+2+2+4 = 9.
void test_while_nested() {
    assert_eval_eq(
        "Clear[i, j, s]; i = 1; s = 0;"
        " While[i < 3,"
        "   j = 1;"
        "   While[j < 3,"
        "     s = s + i * j;"
        "     j = j + 1];"
        "   i = i + 1];"
        " s", "9", 0);
}

// Break must only escape the innermost While, not the outer loop.
void test_while_break_is_local_to_inner_loop() {
    assert_eval_eq(
        "Clear[i, j, count]; i = 0; count = 0;"
        " While[i < 3,"
        "   i = i + 1;"
        "   j = 0;"
        "   While[True, j = j + 1; If[j >= 2, Break[]]];"
        "   count = count + j];"
        " {i, count}", "{3, 6}", 0);
}

// A False body-result (not Break) does NOT exit the loop --
// the loop only exits when TEST is not True.
void test_while_body_returning_false_does_not_exit() {
    assert_eval_eq("Clear[n]; n = 0; While[n < 5, n = n + 1; False]; n", "5", 0);
}

// While should not accept 0 or more than 2 arguments -- it must remain
// unevaluated (original head preserved) in those cases.
void test_while_wrong_argc_stays_unevaluated() {
    assert_eval_eq("Head[While[]]", "While", 0);
    assert_eval_eq("Head[While[True, 1, 2]]", "While", 0);
}

// Arguments are held: a symbolic test that doesn't evaluate to True simply
// stops the loop -- it must not be evaluated eagerly before the loop starts.
void test_while_holdall_symbolic_test() {
    // `cond` is an unbound symbol so `cond` doesn't become True; loop exits.
    assert_eval_eq("Clear[cond, x]; x = 0; While[cond, x = x + 1]; x", "0", 0);
}

// Test changes state that eventually terminates the loop.
void test_while_test_becomes_false() {
    assert_eval_eq("Clear[n]; n = 0; While[n < 100, n = n + 7]; n", "105", 0);
}

// A Return in an inner While leaves BOTH loops and the enclosing function
// (the reference gives `stopped`); before v0.6695 it left only the inner While
// and the function went on. Return[v, While] leaves only the inner While.
void test_while_return_escapes_innermost_loop() {
    assert_eval_eq(
        "Clear[wre]; wre[] := Module[{i = 0, j, outer = 0},"
        " While[i < 3,"
        "   j = 0;"
        "   While[True, j = j + 1; If[j == 2, Return[stopped]]];"
        "   outer = outer + 1;"
        "   i = i + 1];"
        " {i, outer}]; wre[]", "stopped", 0);
    assert_eval_eq(
        "Clear[i, j, outer]; i = 0; outer = 0;"
        " While[i < 3,"
        "   j = 0;"
        "   While[True, j = j + 1; If[j == 2, Return[stopped, While]]];"
        "   outer = outer + 1;"
        "   i = i + 1];"
        " {i, outer}", "{3, 3}", 0);
}

// Docstring is attached and mentions the key behaviour.
void test_while_has_docstring() {
    struct Expr* e = parse_expression("Information[\"While\"]");
    struct Expr* r = evaluate(e);
    ASSERT(r != NULL);
    ASSERT(r->type == EXPR_STRING);
    ASSERT(strstr(r->data.string, "While[test, body]") != NULL);
    ASSERT(strstr(r->data.string, "Break") != NULL);
    ASSERT(strstr(r->data.string, "Continue") != NULL);
    expr_free(e);
    expr_free(r);
}

/* =====================================================================
 *  Iterator termination near the int64 boundary and past the old caps
 *  (regression suite for GitHub issue #52).
 *
 *  The loops used to terminate on a double comparison (`val <= max_val`);
 *  near 2^63 consecutive int64 values collapse to the same double, so Do
 *  never stopped, Sum/Product ran to their term cap, and Table ran to a
 *  1000000 cap and silently truncated. The fix compares the exact running
 *  value against the exact bound (iter_range_continue), raises Table's cap
 *  to match Sum/Product (100000000, decline instead of truncate), and makes
 *  the auto-compiled loops (numloop_do_range) increment overflow-safe.
 * ===================================================================== */

/* Table's exact-rational kernel (an integer iterator, a body of Plus / Times /
 * Power / Abs / Min / Max / Factorial over integer and Rational literals, and
 * calls of pure functions found by a literal lookup) must give exactly the
 * interpreter's answer. Identity[...] puts the same body outside the kernel's
 * subset, so each pair compares kernel to interpreter: values, element heads,
 * packing, the GMP tier (int64 overflow: 2^-i 3^-j, i! j!), and the
 * per-element fallbacks (1/0, 0^0, non-integer powers). */
void test_table_exact_kernel() {
    static const char* bodies[] = {
        "1/((i + j - 1) (i + j - 2)/2 + j)", "2^-i 3^-j", "1/(i! j!)", "1/(i + j - 1)!",
        "1/((i + j - 1) 2^(i + j))", "Min[i, j]/Max[i, j]", "1/(1 + Abs[i - j])^2",
        "(i - 3)^(j - 4)", "7^(i j)", "(i - j)/(i + j - 10)", "3/7 i - j/11",
        "Abs[i - 5/2]", "i^(1/2) + j", "(j - 2)^(i - 3)", "kc i + j/kc",
        /* inlined pure functions: OwnValue, literal DownValue, slot form,
         * and a pattern DownValue (not a pure lookup: interpreted) */
        "kfa[i, j]", "kfb[2][i, j]", "kfb[2][j, kfa[i, 2]]", "kfc[1][i, j]",
    };
    char buf[512];
    assert_eval_eq("kc = 5/3", "5/3", 0);
    assert_eval_eq("kfa = Function[{a, b}, a/b - 1]; kfb[2] = (#1 - #2)^2 &; "
                   "kfc[n_] := Function[{a, b}, n a + b]; 0", "0", 0);
    for (size_t k = 0; k < sizeof(bodies) / sizeof(bodies[0]); k++) {
        snprintf(buf, sizeof buf,
                 "Quiet[{Table[%s, {i, 25}, {j, 30}] === Table[Identity[%s], {i, 25}, {j, 30}], "
                 "Table[N[%s], {i, 25}, {j, 30}] === Table[Identity[N[%s]], {i, 25}, {j, 30}]}]",
                 bodies[k], bodies[k], bodies[k], bodies[k]);
        assert_eval_eq(buf, "{True, True}", 0);
    }
    assert_eval_eq("Clear[kc, kfa, kfb, kfc]", "Null", 0);
    /* A machine result is packed, like the interpreter's; an exact one keeps
     * its Rational elements; a declined element keeps its own value. */
    assert_eval_eq("Developer`PackedArrayQ[Table[N[1/(i + j)], {i, 30}, {j, 30}]]", "True", 0);
    assert_eval_eq("Quiet[Table[1/(i - 3), {i, 1, 5}]]", "{-1/2, -1, ComplexInfinity, 1, 1/2}", 0);
    assert_eval_eq("Quiet[Table[N[1/(i - 3), MachinePrecision], {i, 1, 5}]]",
                   "{-0.5, -1.0, ComplexInfinity, 1.0, 0.5}", 0);
    assert_eval_eq("Table[2^i, {i, 62, 64}]",
                   "{4611686018427387904, 9223372036854775808, 18446744073709551616}", 0);
    assert_eval_eq("Table[i/2, {i, 10, 1, -3}]", "{5, 7/2, 2, 1/2}", 0);
    assert_eval_eq("Table[Abs[i], {i, -9223372036854775808, -9223372036854775807}]",
                   "{9223372036854775808, 9223372036854775807}", 0);
    /* N at a non-machine precision is not the kernel's: still arbitrary precision */
    assert_eval_eq("Precision[Table[N[1/i, 30], {i, 3}][[2]]] == 30", "True", 0);
}

/* Under N the kernel also takes Sin / Cos / Tan / Sinh / Cosh of an exact
 * integer, as a deferred coefficient * machine value (SIAM holdout hc3.10,
 * Table[N[Cos[i j]/(i + j)], ...]).  Bit for bit the interpreter's, over
 * negative / zero / large arguments, the per-element declines (two inexact
 * operands, a transcendental of a non-integer, Power / Abs of one), and the
 * elements N itself raises to MPFR (a lossy surviving leaf: -12/7, 2^60 + 1). */
void test_table_exact_kernel_transcendental() {
    static const char* bodies[] = {
        "Cos[i j]/(i + j)", "Cos[i j]/(i + j + 100)", "Sin[i] + j", "2 (Sin[i - j] + 1/3)",
        "-Cos[i]/7", "(i + 1/2) Tan[j] - 3", "Sinh[i]/(1 + j^2) + i/7", "Cosh[i - j] i",
        "Sin[i] Cos[j]", "Sin[i] + Cos[j]", "Sin[i]^2", "Sin[i/2]", "Sin[Cos[i]]",
        "Abs[Sin[i]]", "Max[i, j] Sin[i j] + Min[i, j]", "3 (2 Sin[i]) / 5",
        "Sin[i j] - Sin[j i]", "Sinh[100 i]", "1/(Sin[i] + 2)", "-(1 + Sin[i j])",
        "Sinh[i] 13/(1 + j^2) + i 9/7", "(2^60 + 1) Sin[i] + j", "Sin[i] (i + 22/7)",
        "Cosh[i]/(3 + j) - 100/7", "Cos[i] 2^70 + 1/3", "Sin[10^15 i + j]",
    };
    char buf[512];
    for (size_t k = 0; k < sizeof(bodies) / sizeof(bodies[0]); k++) {
        snprintf(buf, sizeof buf,
                 "Quiet[Table[N[%s], {i, -12, 30}, {j, -7, 25}] === "
                 "Table[Identity[N[%s]], {i, -12, 30}, {j, -7, 25}]]",
                 bodies[k], bodies[k]);
        assert_eval_eq(buf, "True", 0);
    }
    assert_eval_eq("Developer`PackedArrayQ[Table[N[Cos[i j]/(i + j)], {i, 30}, {j, 30}]]", "True", 0);
    /* exact (no N): the transcendental stays symbolic, as before */
    assert_eval_eq("Table[Cos[i]/2, {i, 0, 1}]", "{1/2, 1/2 Cos[1]}", 0);
}

/* Table / Sum / Do terminate correctly when the bounds sit at the very top of
 * the int64 range — the exact case in issue #52. */
void test_iter_int64_boundary_ascending() {
    assert_eval_eq("Length[Table[i, {i, 9223372036854775805, 9223372036854775807}]]", "3", 0);
    assert_eval_eq("Table[i, {i, 9223372036854775805, 9223372036854775807}]",
                   "{9223372036854775805, 9223372036854775806, 9223372036854775807}", 0);
    /* step > 1 landing exactly on the bound */
    assert_eval_eq("Table[i, {i, 9223372036854775803, 9223372036854775807, 2}]",
                   "{9223372036854775803, 9223372036854775805, 9223372036854775807}", 0);
    /* Sum/Do over the same top-of-range span */
    assert_eval_eq("Sum[i, {i, 9223372036854775805, 9223372036854775807}]",
                   "27670116110564327418", 0);
    assert_eval_eq("Sum[1, {i, 9223372036854775805, 9223372036854775807}]", "3", 0);
    assert_eval_eq("Product[1, {i, 9223372036854775805, 9223372036854775807}]", "1", 0);
}

/* Descending near the top, and ascending off the very bottom (INT64_MIN). */
void test_iter_int64_boundary_descending_and_min() {
    assert_eval_eq("Table[i, {i, 9223372036854775807, 9223372036854775805, -1}]",
                   "{9223372036854775807, 9223372036854775806, 9223372036854775805}", 0);
    assert_eval_eq("Table[i, {i, -9223372036854775808, -9223372036854775806}]",
                   "{-9223372036854775808, -9223372036854775807, -9223372036854775806}", 0);
    assert_eval_eq("Length[Table[i, {i, -9223372036854775808, -9223372036854775806}]]", "3", 0);
}

/* The auto-compiled Do path (numloop_do_range) must also terminate at the
 * boundary rather than overflow int64 into a ~2^63-iteration wrap. Bodies that
 * assign a machine-numeric accumulator take that path. */
void test_iter_autocompiled_boundary() {
    /* integer accumulator */
    assert_eval_eq("Module[{s=0}, Do[s=s+1, {i, 9223372036854775805, 9223372036854775807}]; s]",
                   "3", 0);
    /* the summed values promote out of int64 exactly */
    assert_eval_eq("Module[{s=0}, Do[s=s+i, {i, 9223372036854775805, 9223372036854775807}]; s]",
                   "27670116110564327418", 0);
    /* real accumulator (the double-block loop) */
    assert_eval_eq("Module[{s=0.0}, Do[s=s+1.0, {i, 9223372036854775805, 9223372036854775807}]; s]",
                   "3.0", 0);
    /* in-place Part-assignment loop (partloop) */
    assert_eval_eq("a=ConstantArray[0,3]; Do[a[[i-9223372036854775804]]=i, "
                   "{i, 9223372036854775805, 9223372036854775807}]; a",
                   "{9223372036854775805, 9223372036854775806, 9223372036854775807}", 0);
}

/* Table must not truncate a legitimate range longer than the old 1000000 cap.
 * `Table[i, {i, 1, 2000000}]` used to come back with 1000001 elements. */
void test_table_no_million_truncation() {
    assert_eval_eq("Length[Table[i, {i, 1, 2000000}]]", "2000000", 0);
    assert_eval_eq("Last[Table[i, {i, 1, 1500000}]]", "1500000", 0);
    assert_eval_eq("Table[i, {i, 999999, 1000002}]", "{999999, 1000000, 1000001, 1000002}", 0);
    /* Do never truncated but must stay correct at that size */
    assert_eval_eq("Module[{s=0}, Do[s=s+1, {i, 1, 2000000}]; s]", "2000000", 0);
    assert_eval_eq("Sum[1, {i, 1, 2000000}]", "2000000", 0);
}

/* A range whose exact element count exceeds the backstop (100000000) returns
 * Table[...] unevaluated — and does so at once (O(1) length check), not after
 * allocating a hundred million elements. */
void test_table_overcap_declines() {
    assert_eval_eq("Head[Table[i, {i, 1, 200000000}]]", "Table", 0);
    /* exactly at a workable size below the cap still evaluates to a list */
    assert_eval_eq("Head[Table[i, {i, 1, 5}]]", "List", 0);
}

/* The exact/inexact semantics of the running value are unchanged by the fix:
 * mixed Integer/Rational stays exact, Real steps stay Real, descending works. */
void test_iter_exactness_preserved() {
    assert_eval_eq("Table[i, {i, 0, 1, 1/3}]", "{0, 1/3, 2/3, 1}", 0);
    assert_eval_eq("Table[i, {i, 0.0, 1.0, 0.25}]", "{0.0, 0.25, 0.5, 0.75, 1.0}", 0);
    assert_eval_eq("Table[i, {i, 5, 1, -1}]", "{5, 4, 3, 2, 1}", 0);
    assert_eval_eq("Table[i, {i, 1, 2, 0.5}]", "{1.0, 1.5, 2.0}", 0);
    assert_eval_eq("Sum[1/i, {i, 1, 5}]", "137/60", 0);
    assert_eval_eq("Sum[i, {i, 0, 1, 1/4}]", "5/2", 0);
    assert_eval_eq("Product[i, {i, 1, 6}]", "720", 0);
    /* The exact running value promotes to BigInt on the last advance (807 + 1)
     * while the bound is still int64, exercising the helper's GMP compare and
     * stopping at the bound rather than continuing into the BigInt. */
    assert_eval_eq("Table[i, {i, 9223372036854775806, 9223372036854775807}]",
                   "{9223372036854775806, 9223372036854775807}", 0);
}

/* With/Module/Block must substitute a bound name into a length-1 Table iteration
 * COUNT {n} — it is a count, not a binding. Only {i, ...} binds i as an iterator
 * variable. Regression: With[{n=3}, Table[x, {n}]] used to stay unevaluated. */
void test_scoping_count_iterator() {
    assert_eval_eq("With[{n = 3}, Table[7, {n}]]", "{7, 7, 7}", 0);
    assert_eval_eq("Module[{n = 4}, Table[0, {n}]]", "{0, 0, 0, 0}", 0);
    assert_eval_eq("Block[{n = 2}, Table[5, {n}]]", "{5, 5}", 0);
    /* the count expression is substituted, then evaluated */
    assert_eval_eq("With[{n = 2}, Length[Table[0, {2 n}]]]", "4", 0);
    /* Table is not lexical: With substitutes into its iterator spec too, as in
     * the reference (Table::itraw, left unevaluated) */
    assert_eval_eq("Quiet[With[{i = 99}, Table[i, {i, 3}]]]", "Table[99, {99, 3}]", 0);
    /* the range bound {j, n} still gets the With value */
    assert_eval_eq("With[{n = 3}, Table[j, {j, n}]]", "{1, 2, 3}", 0);
    /* nested counts */
    assert_eval_eq("With[{n = 2}, Table[Table[0, {n}], {n}]]", "{{0, 0}, {0, 0}}", 0);
}

/* Regression: A11 -- pattern substitution must be capture-avoiding. When a rule
 * RHS holds a scoping construct and the substituted value carries a free symbol
 * whose name is one of the construct's bound locals, the local is alpha-renamed
 * so the free symbol is not swallowed. g[e+1] gave 3 (want 2 + e). Also the
 * mirror case: a local shadowing a pattern variable must not receive it. */
void test_scoping_capture_avoid() {
    assert_eval_eq("g[v_] := Module[{e = 1}, v + e]; g[e + 1]", "2 + e", 0);
    assert_eval_eq("gw[v_] := With[{e = 1}, v + e]; gw[e + 1]", "2 + e", 0);
    /* Table scopes dynamically: the argument's e IS the iterator (reference) */
    assert_eval_eq("gt[v_] := Table[v + e, {e, 1, 2}]; gt[e]", "{2, 4}", 0);
    assert_eval_eq("gf[v_] := Function[e, v + e][1]; gf[e]", "1 + e", 0);
    /* Block is dynamic: inside it the argument's e is 1 too, so (e + 1) + e is 3. */
    assert_eval_eq("gb[v_] := Block[{e = 1}, v + e]; gb[e + 1]", "3", 0);
    /* nested inner shadow: inner e (=2) wins; injected v = e stays free */
    assert_eval_eq("gn[v_] := Module[{e = 1}, Module[{e = 2}, v + e]]; gn[e]", "2 + e", 0);
    /* mirror case: local shadows the pattern variable of the same name */
    assert_eval_eq("sh[e_] := Module[{e = 1}, e + 1]; sh[99]", "2", 0);
    /* no name clash: unaffected */
    assert_eval_eq("gc[v_] := Module[{q = 1}, v + q]; gc[e + 1]", "2 + e", 0);
}

/* Regression: issue #347 -- a local that is itself a pattern variable bound to
 * a symbol is substituted, not renamed: the rename detached the body from the
 * parameter (mk[y^2, y] gave Function[x$1, y^2]).  A non-pattern local still
 * gets the capture-avoiding rename, and a value that cannot be a local still
 * shadows. */
void test_scoping_pattern_variable_local() {
    /* The free symbols carry a 347 suffix: earlier tests give globals such as
     * x and t values. */
    assert_eval_eq("mk347[f_, x_] := Function[x, f]; mk347[y347^2, y347]", "Function[y347, y347^2]", 0);
    assert_eval_eq("mk347[y347^2, y347][3]", "9", 0);
    assert_eval_eq("mk347[Sin[t347] + c347, t347][Pi/2]", "1 + c347", 0);
    assert_eval_eq("mk347[x347 + y347, y347][10]", "10 + x347", 0);
    assert_eval_eq("mh347[f_, x_] := Function[x, f]; SetAttributes[mh347, HoldAll]; mh347[y347^2, y347][3]", "9", 0);
    assert_eval_eq("m2347[f_, x_, y_] := Function[{x, y}, f]; m2347[a347 - b347, a347, b347][5, 3]", "2", 0);
    assert_eval_eq("mv347[f_, v__] := Function[{v}, f]; mv347[a347 - b347, a347, b347][5, 3]", "2", 0);
    assert_eval_eq("(hold347[z347^2, z347] /. hold347[h_, v_] :> Function[v, h])[3]", "9", 0);
    assert_eval_eq("mm347[f_, x_] := Module[{x = 2}, f]; mm347[w347^2, w347]", "4", 0);
    assert_eval_eq("mw347[f_, x_] := With[{x = 3}, f]; mw347[w347 + 1, w347]", "4", 0);
    /* capture avoidance for a genuine local is unchanged */
    assert_eval_eq("fc347[x_] := Function[y347, x + y347]; fc347[y347][1]", "1 + y347", 0);
    assert_eval_eq("cp347[x_, v_] := Function[{x, k347}, v]; cp347[y347, y347 + k347][1, 2]", "1 + k347", 0);
}

/* Regression: A1 -- Do/Table/Sum/Product must iterate a PACKED (EXPR_NDARRAY)
 * list, not just an EXPR_FUNCTION List. A packed list reaches a HoldAll iterator
 * through a symbol or an unevaluated producer (Range/Select/Prime of >= 4
 * machine integers), bypassing the eval-time transparency gate; before the fix
 * the packed bound was misrouted as a numeric range, so Do/Table came back
 * unevaluated and Sum silently threaded a range over the buffer. */
void test_iter_packed_list() {
    /* PACK_MIN_ELEMENTS is 4, so use >= 4-element producers. */
    assert_eval_eq("ps = Select[Range[3, 12], PrimeQ]; Table[p, {p, ps}]",
                   "{3, 5, 7, 11}", 0);
    assert_eval_eq("Table[p, {p, Select[Range[3, 12], PrimeQ]}]",
                   "{3, 5, 7, 11}", 0);
    assert_eval_eq("Table[p, {p, Prime[Range[2, 5]]}]", "{3, 5, 7, 11}", 0);
    /* Sum was the silent-wrong case: threaded to {6, 15, 28, 66} before. */
    assert_eval_eq("qs = Select[Range[3, 12], PrimeQ]; Sum[q, {q, qs}]", "26", 0);
    assert_eval_eq("rs = Select[Range[3, 12], PrimeQ]; Product[r, {r, rs}]",
                   "1155", 0);
    /* Do runs, binding the iterator to each element (accumulate a total). */
    assert_eval_eq("t = 0; ds = Range[4, 8]; Do[t = t + d, {d, ds}]; t", "30", 0);
    /* Multiple iterators, inner one packed. */
    assert_eval_eq("t = 0; es = Range[1, 4]; Do[t = t + i*j, {i, 1, 2}, {j, es}]; t",
                   "30", 0);
    /* Packed list bound locally by With (held), reaching Do via the local. */
    assert_eval_eq("With[{u = Range[4, 7]}, Sum[v, {v, u}]]", "22", 0);
    /* A visible NDArray iterates element-wise too. */
    assert_eval_eq("Table[e, {e, NDArray[{10, 20, 30}, DataType -> \"int64\"]}]",
                   "{10, 20, 30}", 0);
    /* Small (< 4) lists never packed and always worked -- keep them green. */
    assert_eval_eq("Table[p, {p, Range[3, 5]}]", "{3, 4, 5}", 0);
    assert_eval_eq("Table[p, {p, {3, 5, 7}}]", "{3, 5, 7}", 0);
    /* A non-packing producer (Divisors returns a plain List) still iterates. */
    assert_eval_eq("Table[d, {d, Divisors[175]}]", "{1, 5, 7, 25, 35, 175}", 0);
}

/* A numeric but non-explicit bound (Pi, 2 Pi, Pi/2) iterates the lattice
 * imin + k di up to the bound, as Mathematica does; these all stayed
 * unevaluated, and Do/Sum/Product spun forever on a symbolic running value. */
static void test_iter_symbolic_numeric_bounds(void) {
    assert_eval_eq("Table[x, {x, 0.0, 2 Pi, 1.0}]", "{0.0, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0}", 0);
    assert_eval_eq("Table[x, {x, 0, Pi, 0.5}]", "{0.0, 0.5, 1.0, 1.5, 2.0, 2.5, 3.0}", 0);
    assert_eval_eq("Table[x, {x, 0, Pi}]", "{0, 1, 2, 3}", 0);
    assert_eval_eq("Table[x, {x, Pi}]", "{1, 2, 3}", 0);
    assert_eval_eq("Table[x, {x, 0, 2 Pi, Pi/2}]", "{0, 1/2 Pi, Pi, 3/2 Pi, 2 Pi}", 0);
    assert_eval_eq("Table[x, {x, Pi, 2 Pi}]", "{Pi, 1 + Pi, 2 + Pi, 3 + Pi}", 0);
    assert_eval_eq("Table[x, {x, Pi, 5}]", "{Pi, 1 + Pi}", 0);
    assert_eval_eq("Table[x, {x, 0, -Pi}]", "{}", 0);
    assert_eval_eq("Table[x, {x, 0, Log[8]/Log[2]}]", "{0, 1, 2, 3}", 0);
    /* A long symbolic range keeps its last point (no accumulated drift). */
    assert_eval_eq("Length[Table[x, {x, 0, 100 Pi, Pi}]]", "101", 0);
    assert_eval_eq("Length[Table[x, {x, 0.0, 1000 Pi, Pi}]]", "1001", 0);
    /* A free symbol is still not a bound. */
    assert_eval_eq("Table[x, {x, 1, freeBoundSym}]", "Table[x, List[x, 1, freeBoundSym]]", 1);

    assert_eval_eq("Range[0, Pi]", "{0, 1, 2, 3}", 0);
    assert_eval_eq("Range[Pi]", "{1, 2, 3}", 0);
    assert_eval_eq("Range[0, 2 Pi, 1.0]", "{0.0, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0}", 0);
    assert_eval_eq("Range[0, 2 Pi, Pi/2]", "{0, 1/2 Pi, Pi, 3/2 Pi, 2 Pi}", 0);
    assert_eval_eq("Range[Pi, 5]", "{Pi, 1 + Pi}", 0);
    assert_eval_eq("Length[Range[0, 100 Pi, Pi]]", "101", 0);
    assert_eval_eq("Range[10^20, 10^20 + 2]",
                   "{100000000000000000000, 100000000000000000001, 100000000000000000002}", 0);

    assert_eval_eq("Module[{s = 0}, Do[s += x, {x, 0, 2 Pi, Pi/2}]; s]", "5 Pi", 0);
    assert_eval_eq("Module[{s = 0}, Do[s += 1, {x, 0.0, 2 Pi, 0.1}]; s]", "63", 0);
    assert_eval_eq("Module[{s = 0}, Do[s += 1, {x, Pi, 10}]; s]", "7", 0);

    /* Sum's closed form must see the normalised bound: F(Pi + 1) - F(1) would
     * be Pi (1 + Pi)/2, where the sum over {1, 2, 3} is 6. */
    assert_eval_eq("Sum[i, {i, 1, Pi}]", "6", 0);
    assert_eval_eq("Sum[i, {i, Pi, 2 Pi}]", "6 + 4 Pi", 0);
    assert_eval_eq("Sum[i^2, {i, 0, 2 Pi, 1/2}]", "325/2", 0);
    assert_eval_eq("Sum[If[EvenQ[i], i, 0], {i, 1, 3 Pi}]", "20", 0);
    assert_eval_eq("Product[i, {i, 1, Pi}]", "6", 0);
    assert_eval_eq("Product[i, {i, 1, E}]", "2", 0);
}

/* review_2 section 8: only the bound inexact -- the iterator still starts at
 * the exact imin and steps by the exact di, so the values stay exact. */
static void test_inexact_bound_exact_lattice(void) {
    assert_eval_eq("Table[i, {i, 1, 3.5}]", "{1, 2, 3}", 0);
    assert_eval_eq("Table[i, {i, 1, 3.5, 1/2}]", "{1, 3/2, 2, 5/2, 3, 7/2}", 0);
    assert_eval_eq("Table[i, {i, 10, 1.5, -3}]", "{10, 7, 4}", 0);
    assert_eval_eq("Table[i, {i, 1, 0.5}]", "{}", 0);
    assert_eval_eq("Sum[i, {i, 1, 3.5}]", "6", 0);
    assert_eval_eq("Product[i, {i, 1, 4.9}]", "24", 0);
    assert_eval_eq("r = {}; Do[AppendTo[r, i], {i, 1, 2.5}]; r", "{1, 2}", 0);
    /* Range is not an iterator: any inexact argument makes it inexact */
    assert_eval_eq("Range[5.]", "{1.0, 2.0, 3.0, 4.0, 5.0}", 0);
    assert_eval_eq("Range[1, 3.5]", "{1.0, 2.0, 3.0}", 0);
    /* an inexact start or step still iterates in machine reals */
    assert_eval_eq("Table[i, {i, 1., 3}]", "{1.0, 2.0, 3.0}", 0);
    assert_eval_eq("Table[i, {i, 0, 1, 0.5}]", "{0.0, 0.5, 1.0}", 0);
}

/* A machine-real range whose step is below the ulp of its bounds: the count's
 * slack is capped at half a step (it grew past 200000 whole elements at
 * 1.*^19), and Do / Sum / Product run by count instead of an accumulated
 * `val += di` that stopped advancing and never ended. */
static void test_real_range_near_ulp(void) {
    assert_eval_eq("Length[Table[x, {x, 1.*^19, 1.*^19, 1.}]]", "1", 0);
    assert_eval_eq("Length[Range[1.*^16, 1.*^16 + 4., 1.]]", "5", 0);
    assert_eval_eq("Length[Table[x, {x, 1.*^17, 1.*^17, 1.}]]", "1", 0);
    assert_eval_eq("TimeConstrained[Module[{k = 0}, Do[k++, {x, 1.*^19, 1.*^19, 1.}]; k], 10]", "1", 0);
    assert_eval_eq("TimeConstrained[Module[{k = 0}, Do[k++, {x, 1.*^16, 1.*^16 + 4., 1.}]; k], 10]", "5", 0);
    assert_eval_eq("TimeConstrained[Sum[1, {x, 1.*^19, 1.*^19, 1.}], 10]", "1", 0);
    assert_eval_eq("TimeConstrained[Product[2, {x, 1.*^19, 1.*^19, 1.}], 10]", "2", 0);
    /* ordinary decimal ranges keep their last element */
    assert_eval_eq("Length[Range[0., 100., 0.01]]", "10001", 0);
    assert_eval_eq("Module[{k = 0}, Do[k++, {x, 0., 1., 0.1}]; k]", "11", 0);
    assert_eval_eq("Sum[x, {x, 0., 1., 0.1}] == Total[Table[x, {x, 0., 1., 0.1}]]", "True", 0);
}

/* An in-flight Throw / Abort ends Table's loop at once, on every path (the
 * n-times, list and range loops, the exact kernel's and the compiled paths'
 * interpreted elements): the elements after it are never evaluated.  Before,
 * Catch[Table[(If[k == 5, Throw[k]]; Print[k]), {k, 8}]] printed 6, 7 and 8. */
static void test_table_stops_at_unwind(void) {
    assert_eval_eq("Reap[Catch[Table[If[k == 3, Throw[-k], Sow[k]; k], {k, 6}]]]", "{-3, {{1, 2}}}", 0);
    assert_eval_eq("Reap[CheckAbort[Table[If[k == 3, Abort[], Sow[k]; k], {k, 6}], ab]]", "{ab, {{1, 2}}}", 0);
    assert_eval_eq("Reap[Catch[Table[If[k == 3., Throw[-k], Sow[k]; k], {k, 1., 6.}]]] === {-3., {{1., 2.}}}", "True", 0);
    assert_eval_eq("Reap[Catch[Table[If[k == 3, Throw[-k], Sow[k]; k], {k, {1, 2, 3, 4}}]]]", "{-3, {{1, 2}}}", 0);
    assert_eval_eq("tsu = 0; Catch[Table[If[tsu++ == 2, Throw[x], 1], {4}]]; tsu", "3", 0);
    /* the exact kernel's interpreted element */
    assert_eval_eq("Reap[Catch[Table[If[k == 40, Throw[-k], Sow[k]; k^2], {k, 100}]]][[1]]", "-40", 0);
}

int main() {
    symtab_init();
    core_init();

    TEST(test_do);
    TEST(test_real_range_near_ulp);
    TEST(test_for);
    TEST(test_inexact_bound_exact_lattice);

    TEST(test_break_in_all_loops);
    TEST(test_continue_in_all_loops);
    TEST(test_continue_advances_do_range_counter);
    TEST(test_break_loop_returns_null);
    TEST(test_break_is_local_to_innermost_loop);
    TEST(test_break_continue_out_of_loop);
    TEST(test_break_continue_arity);
    TEST(test_break_continue_protected);
    TEST(test_break_continue_docstrings);

    TEST(test_while_false_test_never_executes_body);
    TEST(test_while_basic_accumulate);
    TEST(test_while_test_fails_first_iteration);
    TEST(test_while_null_body);
    TEST(test_while_gcd_via_euclid);
    TEST(test_while_break);
    TEST(test_while_continue);
    TEST(test_while_return_value);
    TEST(test_while_returns_null);
    TEST(test_while_nested);
    TEST(test_while_break_is_local_to_inner_loop);
    TEST(test_while_body_returning_false_does_not_exit);
    TEST(test_while_wrong_argc_stays_unevaluated);
    TEST(test_while_holdall_symbolic_test);
    TEST(test_while_test_becomes_false);
    TEST(test_while_return_escapes_innermost_loop);
    TEST(test_while_has_docstring);
    TEST(test_iter_symbolic_numeric_bounds);

    /* Issue #52: int64-boundary termination + past-the-old-cap ranges. */
    TEST(test_iter_int64_boundary_ascending);
    TEST(test_iter_int64_boundary_descending_and_min);
    TEST(test_iter_autocompiled_boundary);
    TEST(test_table_no_million_truncation);
    TEST(test_table_overcap_declines);
    TEST(test_iter_exactness_preserved);
    TEST(test_scoping_count_iterator);
    TEST(test_scoping_capture_avoid);
    TEST(test_scoping_pattern_variable_local);
    TEST(test_iter_packed_list);
    TEST(test_table_exact_kernel);
    TEST(test_table_exact_kernel_transcendental);
    TEST(test_table_stops_at_unwind);

    printf("All iter tests passed!\n");
    symtab_clear();
    return 0;
}
