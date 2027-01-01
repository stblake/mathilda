/* Tests for auto-compilation of the numeric builtins (Plot/Plot3D now;
 * NIntegrate/FindRoot/Table as they are wired). These drive the real builtins
 * end-to-end and check that the compiled fast path agrees with the interpreter
 * to machine precision, that uncompilable bodies fall back cleanly, and that the
 * non-real-exclusion / fallback semantics are preserved. */

#include "mtime.h"
#include "test_utils.h"
#include "symtab.h"
#include "core.h"
#include "expr.h"
#include "parse.h"
#include "compile/autocompile.h"
#include "compile/compile.h"
#include "sym_intern.h"
#include "eval.h"
#include <string.h>
#include <complex.h>
#include <stdlib.h>

/* A reference body that is guaranteed to run in the interpreter while computing
 * exactly the same numbers: `uncid[t_] := t` is an identity whose DownValue the
 * compiler cannot lower, so wrapping a body forces the slow path with no
 * perturbation at all.
 *
 * Prefer this over "wrap it in a head with no machine kernel".  That reference
 * expires the day the head gets a kernel, silently turning a compiled-vs-
 * interpreted check into a compiled-vs-compiled one — which is exactly what
 * happened here to `Zeta`. */
#define AC_UNCID "uncid[t_] := t; "

/* Every sampled Plot point lies on the true curve (compiled path == interpreter). */
void test_plot_parity(void) {
    assert_eval_eq(
        "With[{p = Cases[Plot[Sin[x] + Cos[2 x], {x, -3, 3}], Line[q_] :> q, Infinity][[1]]}, "
        "Max[Table[Abs[(Sin[p[[k,1]]] + Cos[2 p[[k,1]]]) - p[[k,2]]], {k, 1, Length[p]}]] < 10^-9]",
        "True", 0);
    /* a rational + exp body */
    assert_eval_eq(
        "With[{p = Cases[Plot[Exp[-x^2] (1 + x)/(2 + x^2), {x, -2, 2}], Line[q_] :> q, Infinity][[1]]}, "
        "Max[Table[Abs[Exp[-p[[k,1]]^2] (1 + p[[k,1]])/(2 + p[[k,1]]^2) - p[[k,2]]], {k, 1, Length[p]}]] < 10^-9]",
        "True", 0);
}

/* Body outside the compilable subset (Zeta has no machine kernel) still plots. */
void test_plot_fallback(void) {
    assert_eval_eq("Head[Plot[Zeta[x], {x, 2, 5}]]", "Graphics", 0);
    assert_eval_eq("Head[Plot[Sin[x], {x, 0, Pi}]]", "Graphics", 0);
}

/* Where the body goes complex (Sqrt of a negative), the point is excluded —
 * exactly as the interpreter path does. */
void test_plot_complex_excluded(void) {
    assert_eval_eq(
        "With[{p = Cases[Plot[Sqrt[x], {x, -1, 1}], Line[q_] :> q, Infinity][[1]]}, "
        "Min[Table[p[[k,1]], {k, 1, Length[p]}]] >= 0]",
        "True", 0);
}

/* Plot3D: every polygon vertex lies on the surface. */
void test_plot3d_parity(void) {
    assert_eval_eq(
        "With[{p = Flatten[Cases[Plot3D[Sin[x] Cos[y], {x, 0, 2}, {y, 0, 2}], Polygon[q_] :> q, Infinity], 1]}, "
        "Max[Table[Abs[Sin[p[[k,1]]] Cos[p[[k,2]]] - p[[k,3]]], {k, 1, Length[p]}]] < 10^-9]",
        "True", 0);
    assert_eval_eq("Head[Plot3D[Zeta[x + y], {x, 2, 3}, {y, 2, 3}]]", "Graphics3D", 0);
}

/* Table: exact/symbolic iterators are UNTOUCHED; only inexact (machine-real)
 * iterators take the compiled path. */
void test_table_exact_untouched(void) {
    assert_eval_eq("Table[i^2, {i, 1, 5}]", "{1, 4, 9, 16, 25}", 0);          /* exact Integers */
    assert_eval_eq("Table[2^i, {i, 62, 64}]",
                   "{4611686018427387904, 9223372036854775808, 18446744073709551616}", 0); /* BigInt, no int64 overflow */
    assert_eval_eq("Table[Sin[i], {i, 1, 3}]", "{Sin[1], Sin[2], Sin[3]}", 0); /* symbolic */
    assert_eval_eq("Table[1/i, {i, 1, 4}]", "{1, 1/2, 1/3, 1/4}", 0);          /* exact Rationals */
}

/* Real iterator: compiled result matches the interpreter to machine precision. */
void test_table_real_parity(void) {
    assert_eval_eq(
        "Max[Table[Abs[Table[Sin[x] + x^2, {x, 0., 10., 0.1}][[k]] - (Sin[(k-1) 0.1] + ((k-1) 0.1)^2)], "
        "{k, 1, 101}]] < 10^-11",
        "True", 0);
    assert_eval_eq("Table[x^2, {x, 1., 4., 1.}]", "{1.0, 4.0, 9.0, 16.0}", 0);
}

/* The compiled element must keep its own type: a body whose value is an Integer
 * (If branches, Round, ...) must not come back as a Real. */
void test_table_result_type_preserved(void) {
    assert_eval_eq("Table[If[x > 2.5, 1, 2], {x, 1., 4.}]", "{2, 2, 1, 1}", 0);
    assert_eval_eq("Table[Round[x], {x, 1.2, 4.2}]", "{1, 2, 3, 4}", 0);
    assert_eval_eq("Table[x^2, {x, 1., 3.}]", "{1.0, 4.0, 9.0}", 0);   /* Reals stay Real */
}

/* A nested Table binds the outer iterator through the symbol table, so the inner
 * body sees it as a free symbol.  COMPILE_FOLD_GLOBALS resolves it to the value
 * it currently holds; without that the whole inner body is uncompilable. */
void test_table_nested_folds_outer_var(void) {
    assert_eval_eq("Table[x + 10 y, {y, 1., 3.}, {x, 1., 2.}]",
                   "{{11.0, 12.0}, {21.0, 22.0}, {31.0, 32.0}}", 0);
    /* Folding must re-run per call, never cache a stale value. */
    assert_eval_eq("g0 = 3.; {Table[g0 x, {x, 1., 2.}], g0 = 10.; Table[g0 x, {x, 1., 2.}]}",
                   "{{3.0, 6.0}, {10.0, 20.0}}", 0);
    /* A body that MUTATES a global is not compilable, so the accumulation below
     * runs in the interpreter and stays correct. */
    assert_eval_eq("g1 = 0.; {Table[(g1 = g1 + 1.; g1), {x, 1., 4.}], g1}",
                   "{{1.0, 2.0, 3.0, 4.0}, 4.0}", 0);
}

/* Calling a CompiledFunction from a compiled body inlines the callee instead of
 * paying an evaluator round-trip.  Each case is checked against an interpreted
 * twin (a DownValue never compiles), so a capture bug shows up as a mismatch. */
void test_table_inlines_compiled_callee(void) {
    assert_eval_eq("cf1 = Compile[{{a, _Real}}, a^2 + 1]; ci1[a_] := a^2 + 1; "
                   "Table[cf1[x], {x, 1., 5.}] === Table[ci1[x], {x, 1., 5.}]", "True", 0);
    /* callee body reads a global */
    assert_eval_eq("cq = 7.; cf2 = Compile[{{a, _Real}}, a + cq]; ci2[a_] := a + cq; "
                   "Table[cf2[x], {x, 1., 3.}] === Table[ci2[x], {x, 1., 3.}]", "True", 0);
    /* callee PARAMETER shares the caller's iterator name — must not capture */
    assert_eval_eq("cf3 = Compile[{{x, _Real}}, x*2]; ci3[x_] := x*2; "
                   "Table[cf3[x + 1], {x, 1., 3.}] === Table[ci3[x + 1], {x, 1., 3.}]", "True", 0);
    /* callee GLOBAL shares the caller's iterator name — must resolve to neither
     * silently: whatever it does, both paths must agree */
    assert_eval_eq("cw = 100.; cf4 = Compile[{{a, _Real}}, a + cw]; ci4[a_] := a + cw; "
                   "Table[cf4[x], {x, 1., 3.}] === Table[ci4[x], {x, 1., 3.}]", "True", 0);
    /* two parameters, and a nested inline (callee calls another callee) */
    assert_eval_eq("cf5 = Compile[{{a, _Real}, {b, _Real}}, a - b]; ci5[a_, b_] := a - b; "
                   "Table[cf5[x, 2 x], {x, 1., 3.}] === Table[ci5[x, 2 x], {x, 1., 3.}]", "True", 0);
    assert_eval_eq("cf6 = Compile[{{a, _Real}}, a + 1]; cf7 = Compile[{{a, _Real}}, cf6[a]*3]; "
                   "ci7[a_] := (a + 1)*3; "
                   "Table[cf7[x], {x, 1., 3.}] === Table[ci7[x], {x, 1., 3.}]", "True", 0);
    /* an Integer-typed parameter keeps its declared type through the inline */
    assert_eval_eq("cf8 = Compile[{{a, _Integer}}, a*a]; Table[cf8[Round[x]], {x, 1., 3.}]",
                   "{1, 4, 9}", 0);
    /* Wrong arity must bail to a stuck expression — never silently produce a
     * number from the wrong parameter binding. */
    assert_eval_eq("cf9 = Compile[{{a, _Real}, {b, _Real}}, a + b]; "
                   "NumberQ[Table[cf9[x], {x, 1., 2.}][[1]]]", "False", 0);
}

/* ---- Multi-statement loop bodies through the auto-compiled Table path. -------
 * A one-liner only exercises loop scaffolding.  This body carries four locals of
 * three types (Complex u/du, Real acc, Integer cnt), five statements per
 * iteration, and a two-armed If that mutates state in BOTH arms, run over a
 * nested Table (so the outer iterator is folded as a constant).  Written three
 * ways — Do / While / For — which must agree bitwise with each other and match
 * an interpreted twin; `mlRef` is a DownValue, which never compiles, so any
 * miscompilation shows up as a mismatch rather than passing silently.
 * The grid straddles the imaginary axis, so both If arms fire (checked). */
#define ML_STEP  "du = (2 u + 1/u^2)/3 - u; u = u + du; acc = acc + Abs[du]; " \
                 "If[Re[u] > 0, cnt = cnt + 1, cnt = cnt - 1]"
#define ML_DECL  "u = x + I y, du = 0. + 0. I, acc = 0., cnt = 0"
#define ML_TAIL  "acc + cnt + Re[u]"
#define ML_GRID  ", {y, 0.4, 1.2, 0.2}, {x, -1.2, 1.2, 0.3}]"
#define ML_REF   "mlRef[z_, n_] := Module[{u = z, du = 0. + 0. I, acc = 0., cnt = 0, k = 0}, " \
                 "While[k < n, du = (2 u + 1/u^2)/3 - u; u = u + du; acc = acc + Abs[du]; " \
                 "If[Re[u] > 0, cnt = cnt + 1, cnt = cnt - 1]; k = k + 1]; acc + cnt + Re[u]]; "

void test_table_multiline_loop_body(void) {
    /* Do / While / For spellings of the same iteration are the same computation */
    assert_eval_eq(
        "tD = Table[Module[{" ML_DECL "}, Do[" ML_STEP ", {8}]; " ML_TAIL "]" ML_GRID "; "
        "tW = Table[Module[{" ML_DECL ", k = 0}, While[k < 8, " ML_STEP "; k = k + 1]; " ML_TAIL "]" ML_GRID "; "
        "tF = Table[Module[{" ML_DECL ", k = 0}, For[k = 0, k < 8, k = k + 1, " ML_STEP "]; " ML_TAIL "]" ML_GRID "; "
        "{tD === tW, tD === tF}", "{True, True}", 0);
    /* ...and they match the interpreter */
    assert_eval_eq(ML_REF
        "Max[Abs[Flatten[tD - Table[mlRef[x + I y, 8]" ML_GRID "]]] < 10^-10", "True", 0);
    /* both arms of the in-loop If actually fire on this grid */
    assert_eval_eq("Union[Sign[Flatten[tD]]]", "{-1, 1}", 0);
    /* a zero-trip loop must still produce the interpreter's value */
    assert_eval_eq(
        "Table[Module[{" ML_DECL ", k = 0}, While[k < 0, " ML_STEP "; k = k + 1]; " ML_TAIL "]" ML_GRID
        " === Table[mlRef[x + I y, 0]" ML_GRID, "True", 0);
}

/* The same multi-statement body reached through an INLINED CompiledFunction
 * callee: the loop, its locals and its branch all have to survive being lowered
 * with only the callee's parameters in scope. */
void test_table_inlines_multiline_callee(void) {
    assert_eval_eq(ML_REF
        "mlC = Compile[{{z, _Complex}, {n, _Integer}}, "
        "Module[{u = z, du = 0. + 0. I, acc = 0., cnt = 0, k = 0}, "
        "While[k < n, du = (2 u + 1/u^2)/3 - u; u = u + du; acc = acc + Abs[du]; "
        "If[Re[u] > 0, cnt = cnt + 1, cnt = cnt - 1]; k = k + 1]; acc + cnt + Re[u]]]; "
        "Max[Abs[Flatten[Table[mlC[x + I y, 8]" ML_GRID " - Table[mlRef[x + I y, 8]" ML_GRID "]]] < 10^-10",
        "True", 0);
    /* Do and For callees inline the same way */
    assert_eval_eq(
        "mlCD = Compile[{{z, _Complex}, {n, _Integer}}, "
        "Module[{u = z, du = 0. + 0. I, acc = 0., cnt = 0}, "
        "Do[du = (2 u + 1/u^2)/3 - u; u = u + du; acc = acc + Abs[du]; "
        "If[Re[u] > 0, cnt = cnt + 1, cnt = cnt - 1], {n}]; acc + cnt + Re[u]]]; "
        "mlCF = Compile[{{z, _Complex}, {n, _Integer}}, "
        "Module[{u = z, du = 0. + 0. I, acc = 0., cnt = 0, k = 0}, "
        "For[k = 0, k < n, k = k + 1, du = (2 u + 1/u^2)/3 - u; u = u + du; acc = acc + Abs[du]; "
        "If[Re[u] > 0, cnt = cnt + 1, cnt = cnt - 1]]; acc + cnt + Re[u]]]; "
        "{Table[mlCD[x + I y, 8]" ML_GRID " === tD, Table[mlCF[x + I y, 8]" ML_GRID " === tD}",
        "{True, True}", 0);
}

/* ANTI-VACUITY GUARD.  Every parity check above would also pass if NOTHING
 * compiled and all paths ran in the interpreter — agreement with the interpreter
 * is trivially true when you ARE the interpreter.  So assert directly, through
 * the very API `Table` uses, that each multi-statement loop body really does
 * compile as a function of the (real) iterator, with the outer iterator `y`
 * bound as a global for the fold.  If a future edit drops a loop form out of the
 * compilable subset, this fails while the parity tests stay green. */
void test_multiline_bodies_really_compile(void) {
    const char* forms[3] = {
        "Module[{" ML_DECL "}, Do[" ML_STEP ", {8}]; " ML_TAIL "]",
        "Module[{" ML_DECL ", k = 0}, While[k < 8, " ML_STEP "; k = k + 1]; " ML_TAIL "]",
        "Module[{" ML_DECL ", k = 0}, For[k = 0, k < 8, k = k + 1, " ML_STEP "]; " ML_TAIL "]",
    };
    const char* names[3] = { "Do", "While", "For" };
    expr_free(evaluate(parse_expression("y = 0.7")));    /* the folded outer iterator */
    Expr* xs = parse_expression("x");
    for (int i = 0; i < 3; i++) {
        Expr* b = parse_expression(forms[i]);            /* raw: evaluating rewrites the loop */
        AutoCompiled* ac = autocompile_new(b, (const Expr* const*)&xs, 1);
        if (!ac) fprintf(stderr, "FAIL: multi-line %s body did not compile\n", names[i]);
        assert(ac != NULL);
        autocompiled_free(ac);
        expr_free(b);
    }
    expr_free(xs);
    expr_free(evaluate(parse_expression("Clear[y]")));
}

#undef ML_STEP
#undef ML_DECL
#undef ML_TAIL
#undef ML_GRID
#undef ML_REF

/* Real iterator where the body goes complex → per-element interpreter fallback. */
void test_table_real_complex_fallback(void) {
    /* Sqrt[-1.] must still come back complex (I), not NaN. */
    assert_eval_eq("Chop[Table[Sqrt[x], {x, -1., 1., 1.}] - {I, 0., 1.}] == {0, 0, 0}", "True", 0);
}

/* list-LHS Set through the very API Table uses.  A destructuring rank-1 RHS
 * AUTO-COMPILES; a scalar RHS does not thread ({a, b} = c is Set::shape in the
 * interpreter, binding nothing), so it must decline (NULL) and fall back to the
 * interpreter, which reports it. */
void test_list_thread_autocompiles(void) {
    Expr* xs = parse_expression("x");
    struct { const char* body; int compiles; } cases[] = {
        { "Module[{a = 0., b = 0.}, {a, b} = x; a + b]",                  0 },
        { "Module[{a = 0., b = 0., c = 0.}, {a, {b, c}} = x; a + b + c]", 0 },
        { "Module[{a = 0., b = 0.}, {a, b} = {x, 2 x}; a + b]",           1 }, /* destructure */
    };
    for (size_t i = 0; i < sizeof cases / sizeof cases[0]; i++) {
        Expr* b = parse_expression(cases[i].body);
        AutoCompiled* ac = autocompile_new(b, (const Expr* const*)&xs, 1);
        if (cases[i].compiles && !ac)
            fprintf(stderr, "FAIL: list-thread body did not auto-compile: %s\n", cases[i].body);
        if (!cases[i].compiles && ac)
            fprintf(stderr, "FAIL: body must decline auto-compile: %s\n", cases[i].body);
        assert((cases[i].compiles != 0) == (ac != NULL));
        if (ac) autocompiled_free(ac);
        expr_free(b);
    }
    expr_free(xs);
}

/* End-to-end: list assignment inside a Table body (real iterator).  The
 * destructuring form auto-compiles; a scalar right side is Set::shape (nothing
 * bound, the locals keep 0.) and runs in the interpreter -- the reference gives
 * {0., 0., 0., 0.}. */
void test_list_thread_table_parity(void) {
    assert_eval_eq(
        "Table[Module[{a = 0., b = 0.}, {a, b} = {x, 2 x}; a + b], {x, 1., 4.}] == {3., 6., 9., 12.}",
        "True", 0);
    assert_eval_eq(
        "Quiet[Table[Module[{a = 0., b = 0.}, {a, b} = x; a + b], {x, 1., 4.}]] == {0., 0., 0., 0.}",
        "True", 0);
    assert_eval_eq(
        "Quiet[Table[Module[{a = 0., b = 0., c = 0.}, {a, {b, c}} = x; a + b + c], {x, 1., 3.}]] == {0., 0., 0.}",
        "True", 0);
}

/* NIntegrate: finite / half-line / whole-line agree with the interpreter; the
 * oscillatory sub-method (which re-bodies a copied context) stays correct; a
 * body that goes complex falls back per-sample; uncompilable bodies still work. */
void test_nintegrate_parity(void) {
    assert_eval_eq("Abs[NIntegrate[Sin[x]^2, {x, 0, Pi}] - Pi/2] < 10^-8", "True", 0);
    assert_eval_eq("Abs[NIntegrate[Exp[-x], {x, 0, Infinity}] - 1] < 10^-8", "True", 0);
    assert_eval_eq("Abs[NIntegrate[Exp[-x^2], {x, -Infinity, Infinity}] - Sqrt[Pi]] < 10^-7", "True", 0);
}

void test_nintegrate_oscillatory(void) {
    /* Regression: the amplitude/phase decomposition copies the sampler context
     * and swaps the body — the compiled program must not carry over. */
    assert_eval_eq("Abs[NIntegrate[Cos[100000 x], {x, 0, 1}] - Sin[100000]/100000] < 10^-9", "True", 0);
}

void test_nintegrate_complex_fallback(void) {
    /* Sqrt[x-1] is imaginary on [0,1], real on [1,2]; the compiled real program
     * returns NaN on the imaginary part and the interpreter supplies it. */
    assert_eval_eq("Chop[NIntegrate[Sqrt[x - 1], {x, 0, 2}] - (2/3 + 2 I/3)] == 0", "True", 0);
}

/* Multi-dimensional NIntegrate (cubature / Monte-Carlo, ni_mc_sample). */
void test_nintegrate_multidim(void) {
    assert_eval_eq("Abs[NIntegrate[x y, {x, 0, 1}, {y, 0, 1}] - 1/4] < 10^-8", "True", 0);
    assert_eval_eq("Abs[NIntegrate[x y z, {x, 0, 1}, {y, 0, 1}, {z, 0, 1}] - 1/8] < 10^-7", "True", 0);
    assert_eval_eq("Abs[NIntegrate[Exp[-(x^2 + y^2)], {x, -2, 2}, {y, -2, 2}] "
                   "- (NIntegrate[Exp[-x^2], {x, -2, 2}])^2] < 10^-6", "True", 0);
    /* Monte-Carlo (low default accuracy) */
    assert_eval_eq("Abs[NIntegrate[x^2 + y^2, {x, 0, 1}, {y, 0, 1}, Method -> \"MonteCarlo\"] - 2/3] < 10^-2", "True", 0);
    /* complex-going integrand → per-point interpreter fallback (nonzero imaginary part) */
    assert_eval_eq("Im[Chop[NIntegrate[Sqrt[x + y - 1], {x, 0, 1}, {y, 0, 1}]]] > 0", "True", 0);
}

/* A Rational with a bignum numerator or denominator is a constant like any
 * other: it lowers to the nearest double (the value N[] gives), so a body built
 * by substituting an exact radius into a polynomial compiles.  It used to be
 * refused, sending every sample of a Cauchy contour integral to the
 * interpreter.  Expected doubles: Python float(Fraction(3^40, 7^30)), which is
 * correctly rounded. */
void test_bignum_rational_literal_compiles(void) {
    assert_eval_eq("Lookup[CompileDiagnostics[{{t, _Real}}, 3^40/7^30 + t], \"Compiled\"]", "True", 0);
    assert_eval_eq("Compile[{{t, _Real}}, 3^40/7^30 t][1.] === 5.393975734097906*^-7", "True", 0);
    assert_eval_eq("Compile[{{t, _Real}}, -8953382542587164451099/10^22 + 0 t][1.] "
                   "=== -0.8953382542587165", "True", 0);
    /* a bignum integer rounds to nearest too (mpz_get_d truncates) */
    assert_eval_eq("SetPrecision[Compile[{{t, _Real}}, (2^70 + 2^17 + 1) t][1.], Infinity] === 2^70 + 2^18", "True", 0);
    assert_eval_eq("Lookup[CompileDiagnostics[{{t, _Real}}, "
                   "Evaluate[E^(-1000 I t)/((1 - (99/100 E^(I t))^11) (1 - 99/100 E^(I t)))]], \"Compiled\"]",
                   "True", 0);
    /* [x^1000] 1/((1-x)(1-x^2)(1-x^3)(1-x^5)(1-x^7)(1-x^11)) = 3876087157 (coin
     * change recurrence), as a contour integral on |x| = 99/100, to 5 digits */
    assert_eval_eq("With[{f = 1/((1 - x) (1 - x^2) (1 - x^3) (1 - x^5) (1 - x^7) (1 - x^11))}, "
                   "Round[Re[NIntegrate[Evaluate[(f /. x -> 99/100 E^(I t)) E^(-1000 I t)], "
                   "{t, 0, 2 Pi}]]/(2 Pi (99/100)^1000)/10^5]]", "38761", 0);
}

void test_nintegrate_uncompilable(void) {
    /* Zeta has no machine kernel → the integrand stays on the interpreter path;
     * cross-check the machine result against the arbitrary-precision one. */
    assert_eval_eq("Abs[NIntegrate[Zeta[x]/x^3, {x, 2, 4}] "
                   "- NIntegrate[Zeta[x]/x^3, {x, 2, 4}, WorkingPrecision -> 30]] < 10^-6", "True", 0);
}

/* FindRoot: the compiled machine-real path converges to the same root as the
 * interpreter (checked by residual and by parity against an uncompilable
 * perturbation). Complex/MPFR/inert-derivative paths keep working. */
void test_findroot_parity(void) {
    /* residual f(root) ~ 0 for Newton / secant / bracket */
    assert_eval_eq("With[{r = x /. FindRoot[Cos[x] - x, {x, 0.5}]}, Abs[Cos[r] - r] < 10^-8]", "True", 0);
    assert_eval_eq("With[{r = x /. FindRoot[x^3 - x - 2, {x, 1, 2}]}, Abs[r^3 - r - 2] < 10^-8]", "True", 0);
    assert_eval_eq("With[{r = x /. FindRoot[x^2 - 2, {x, 1.5, 0, 3}]}, Abs[r^2 - 2] < 10^-8]", "True", 0);
    /* Compiled result equals the interpreter result.  The reference wraps the
     * body in an identity DownValue the compiler cannot lower — NOT in an
     * "uncompilable head", which is what this used to do with `Zeta` until
     * Zeta got a machine kernel and quietly turned the check into
     * compiled-vs-compiled.  A reference built out of a coverage gap expires
     * when the gap is closed; one built out of a user rule does not. */
    assert_eval_eq(AC_UNCID "Abs[(x /. FindRoot[Cos[x] - x, {x, 0.5}]) "
                   "- (x /. FindRoot[uncid[Cos[x] - x], {x, 0.5}])] < 10^-11", "True", 0);
}

void test_findroot_complex_and_inert(void) {
    assert_eval_eq("Chop[(x /. FindRoot[x^2 + 1, {x, I}]) - I] == 0", "True", 0);       /* complex root */
    assert_eval_eq("With[{r = x /. FindRoot[Zeta[x] - 2, {x, 1.5}]}, Abs[Zeta[r] - 2] < 10^-8]", "True", 0); /* inert deriv → FD */
}

/* FindRoot systems: each component f_i and Jacobian entry is compiled as a
 * function of all variables; the linear-solve Newton is otherwise unchanged. */
void test_findroot_system(void) {
    assert_eval_eq("{x, y} /. FindRoot[{x + y == 3, x - y == 1}, {{x, 0}, {y, 0}}]", "{2.0, 1.0}", 0);
    assert_eval_eq("With[{s = {x, y} /. FindRoot[{x^2 + y^2 == 4, x - y == 0}, {{x, 1}, {y, 1}}]}, "
                   "Max[Abs[s - {Sqrt[2], Sqrt[2]}]] < 10^-8]", "True", 0);
    assert_eval_eq("With[{s = {x, y, z} /. FindRoot[{x + y + z == 6, x^2 - y == 2, z - x == 1}, "
                   "{{x, 1}, {y, 1}, {z, 1}}]}, "
                   "Max[Abs[{s[[1]]+s[[2]]+s[[3]]-6, s[[1]]^2-s[[2]]-2, s[[3]]-s[[1]]-1}]] < 10^-8]", "True", 0);
    /* one component uncompilable (LogGamma) but with an evaluable derivative →
     * that component and its Jacobian row use the interpreter, the rest compile. */
    assert_eval_eq("With[{s = {x, y} /. FindRoot[{LogGamma[x] - y == 0, x - 3 == 0}, {{x, 2.5}, {y, 0}}]}, "
                   "Abs[s[[2]] - LogGamma[3]] < 10^-7]", "True", 0);
}

/* ------------------------------------------------------------------ *
 *  The grid / field / term samplers                                    *
 *                                                                      *
 *  Each of these compares a plot against the SAME plot with its body    *
 *  wrapped in `uncid[t_] := t` — an identity whose DownValue the        *
 *  compiler cannot lower, so the reference runs entirely in the         *
 *  interpreter while computing bit-for-bit the same numbers.  That is    *
 *  what makes the comparison exact rather than approximate, and it       *
 *  cannot go vacuous the way an "uncompilable head" reference does the   *
 *  day that head gets a kernel (which is exactly what happened to        *
 *  `Zeta` below).                                                       *
 *                                                                      *
 *  `Cases[g, _Real, Infinity]` pulls out every machine number in the    *
 *  Graphics in order — coordinates AND colours — so one comparison       *
 *  covers the whole output, and the Length check catches a structural    *
 *  divergence (an adaptive sampler subdividing differently) that a       *
 *  value comparison alone would miss.                                    *
 * ------------------------------------------------------------------ */

/* Every machine number in the two Graphics agrees, and there are the same
 * number of them. */
static void assert_plot_parity(const char* compiled, const char* interpreted,
                               const char* tol) {
    char buf[2048];
    snprintf(buf, sizeof buf,
             AC_UNCID
             "With[{a = Cases[%s, _Real, Infinity], b = Cases[%s, _Real, Infinity]}, "
             "Length[a] == Length[b] && Length[a] > 0 && Max[Abs[a - b]] < %s]",
             compiled, interpreted, tol);
    assert_eval_eq(buf, "True", 0);
}

void test_contourplot_parity(void) {
    assert_plot_parity(
        "ContourPlot[Sin[x] Cos[y] + x^2/10, {x, -2, 2}, {y, -2, 2}, PlotPoints -> 30]",
        "ContourPlot[uncid[Sin[x] Cos[y] + x^2/10], {x, -2, 2}, {y, -2, 2}, PlotPoints -> 30]",
        "10^-12");
    /* Equation form takes a different grid path (one grid per equation). */
    assert_plot_parity(
        "ContourPlot[x^2 + y^2 == 2, {x, -2, 2}, {y, -2, 2}, PlotPoints -> 20]",
        "ContourPlot[uncid[x^2 + y^2] == 2, {x, -2, 2}, {y, -2, 2}, PlotPoints -> 20]",
        "10^-12");
    assert_eval_eq("Head[ContourPlot[uncid[x + y], {x, 0, 1}, {y, 0, 1}, PlotPoints -> 5]]",
                   "Graphics", 0);
}

void test_densityplot_parity(void) {
    assert_plot_parity(
        "DensityPlot[Sin[x] Cos[y] + Exp[-x^2 - y^2], {x, -2, 2}, {y, -2, 2}, PlotPoints -> 20]",
        "DensityPlot[uncid[Sin[x] Cos[y] + Exp[-x^2 - y^2]], {x, -2, 2}, {y, -2, 2}, PlotPoints -> 20]",
        "10^-12");
}

/* ComplexPlot is the only sampler whose variable ranges over the PLANE, so it
 * compiles with a complex argument (autocompile_new_z).  Parity is to one ulp
 * rather than exact: C99 complex division and the interpreter's Complex[]
 * arithmetic round differently, both correctly. */
void test_complexplot_parity(void) {
    assert_plot_parity(
        "ComplexPlot[(z^2 - 1)/(z^2 + 2), {z, -2 - 2 I, 2 + 2 I}, PlotPoints -> 20]",
        "ComplexPlot[uncid[(z^2 - 1)/(z^2 + 2)], {z, -2 - 2 I, 2 + 2 I}, PlotPoints -> 20]",
        "10^-9");
    assert_plot_parity(
        "ComplexPlot[Sin[z] Exp[z], {z, -2 - 2 I, 2 + 2 I}, PlotPoints -> 20]",
        "ComplexPlot[uncid[Sin[z] Exp[z]], {z, -2 - 2 I, 2 + 2 I}, PlotPoints -> 20]",
        "10^-9");
    /* A head with a real kernel but no complex one must fall back, not bail
     * the plot: Zeta[z] compiles for _Real and does not for _Complex. */
    assert_eval_eq("Head[ComplexPlot[Zeta[z], {z, 2 - I, 3 + I}, PlotPoints -> 5]]",
                   "Graphics", 0);
}

/* A parametric body is a pair, so each coordinate compiles as its own program.
 * The 1-iterator form also drives the ADAPTIVE sampler, whose subdivision
 * depends on the sampled values — so equal output lengths here is itself a
 * check that the compiled values steered the sampler identically. */
void test_parametricplot_parity(void) {
    assert_plot_parity(
        "ParametricPlot[{Sin[3 t] Cos[t], Sin[3 t] Sin[t]}, {t, 0, 2 Pi}]",
        "ParametricPlot[uncid[{Sin[3 t] Cos[t], Sin[3 t] Sin[t]}], {t, 0, 2 Pi}]",
        "10^-12");
    /* 2-iterator (region) form. */
    assert_plot_parity(
        "ParametricPlot[{u Cos[v], u Sin[v]}, {u, 0, 1}, {v, 0, 2 Pi}, PlotPoints -> 12]",
        "ParametricPlot[uncid[{u Cos[v], u Sin[v]}], {u, 0, 1}, {v, 0, 2 Pi}, PlotPoints -> 12]",
        "10^-12");
    /* PolarPlot desugars to ParametricPlot, so it inherits the fast path. */
    assert_plot_parity(
        "PolarPlot[1 + Cos[3 t]/2, {t, 0, 2 Pi}]",
        "PolarPlot[uncid[1 + Cos[3 t]/2], {t, 0, 2 Pi}]",
        "10^-12");
}

void test_parametricplot3d_parity(void) {
    assert_plot_parity(
        "ParametricPlot3D[{Cos[t], Sin[t], t/5}, {t, 0, 10}]",
        "ParametricPlot3D[uncid[{Cos[t], Sin[t], t/5}], {t, 0, 10}]",
        "10^-12");
    assert_plot_parity(
        "ParametricPlot3D[{Cos[u] Sin[v], Sin[u] Sin[v], Cos[v]}, {u, 0, 2 Pi}, {v, 0, Pi}, "
        "PlotPoints -> 12]",
        "ParametricPlot3D[uncid[{Cos[u] Sin[v], Sin[u] Sin[v], Cos[v]}], {u, 0, 2 Pi}, "
        "{v, 0, Pi}, PlotPoints -> 12]",
        "10^-12");
}

void test_vectorplot_parity(void) {
    assert_plot_parity(
        "VectorPlot[{-y Exp[-x^2], x Sin[y]}, {x, -2, 2}, {y, -2, 2}, VectorPoints -> 10]",
        "VectorPlot[{uncid[-y Exp[-x^2]], uncid[x Sin[y]]}, {x, -2, 2}, {y, -2, 2}, "
        "VectorPoints -> 10]",
        "10^-12");
    /* One component uncompilable ⇒ both stay interpreted, and it still plots. */
    assert_eval_eq("Head[VectorPlot[{-y, uncid[x]}, {x, -1, 1}, {y, -1, 1}, VectorPoints -> 4]]",
                   "Graphics", 0);
}

/* Streamline integration takes several field samples per RK step, so this is
 * the hottest sampler of the group — and the most sensitive to a divergence,
 * since a difference in one sample steers the whole streamline. */
void test_streamplot_parity(void) {
    assert_plot_parity(
        "StreamPlot[{-y Exp[-x^2], x Sin[y]}, {x, -2, 2}, {y, -2, 2}]",
        "StreamPlot[{uncid[-y Exp[-x^2]], uncid[x Sin[y]]}, {x, -2, 2}, {y, -2, 2}]",
        "10^-12");
}

/* NSum draws every term through one chokepoint, so Direct / Wynn / Levin /
 * Euler-Maclaurin / CVZ / the far-tail ladder all take the compiled path — and
 * so does the EM correction's CONTINUOUS sampling of the same summand, which is
 * where most of an EM sum's work goes.  NProduct is Exp[NSum[Log f]] and
 * inherits it. */
void test_nsum_parity(void) {
    assert_eval_eq(AC_UNCID "Abs[NSum[Sin[n]/n^3, {n, 1, Infinity}] "
                   "- NSum[uncid[Sin[n]/n^3], {n, 1, Infinity}]] < 10^-12", "True", 0);
    assert_eval_eq(AC_UNCID "Abs[NSum[1/(n^2 + 1), {n, 1, Infinity}] "
                   "- NSum[uncid[1/(n^2 + 1)], {n, 1, Infinity}]] < 10^-12", "True", 0);
    assert_eval_eq(AC_UNCID "Abs[NSum[(-1)^n/n, {n, 1, Infinity}] "
                   "- NSum[uncid[(-1)^n/n], {n, 1, Infinity}]] < 10^-12", "True", 0);
    /* known closed forms */
    assert_eval_eq("Abs[NSum[1/n^2, {n, 1, Infinity}] - Pi^2/6] < 10^-8", "True", 0);
    assert_eval_eq("Abs[NSum[Exp[-n], {n, 0, Infinity}] - 1/(1 - Exp[-1])] < 10^-8", "True", 0);
    /* A complex-valued summand takes the boxed compiled path (complex result
     * type), and must still agree with the interpreter. */
    assert_eval_eq(AC_UNCID "Abs[NSum[I^n/n^2, {n, 1, Infinity}] "
                   "- NSum[uncid[I^n/n^2], {n, 1, Infinity}]] < 10^-10", "True", 0);
    assert_eval_eq(AC_UNCID "Abs[NProduct[1 + 1/n^2, {n, 1, Infinity}] "
                   "- NProduct[uncid[1 + 1/n^2], {n, 1, Infinity}]] < 10^-10", "True", 0);
}

/* The MPFR path must never take the compiled route: a double cannot carry the
 * terms of a 30-digit sum. */
void test_nsum_mpfr_untouched(void) {
    assert_eval_eq("Abs[NSum[1/n^2, {n, 1, Infinity}, WorkingPrecision -> 30] - Pi^2/6] < 10^-25",
                   "True", 0);
}

/* ANTI-VACUITY GUARD for the group above: assert through the very API these
 * builtins use that the bodies really do compile.  Every parity test would pass
 * trivially if nothing compiled at all. */
void test_sampler_bodies_really_compile(void) {
    struct { const char* body; const char* v1; const char* v2; } cases[] = {
        { "Sin[x] Cos[y] + x^2/10",       "x", "y"    },   /* Contour / Density */
        { "-y Exp[-x^2]",                 "x", "y"    },   /* Vector / Stream   */
        { "Sin[3 t] Cos[t]",              "t", NULL   },   /* Parametric        */
        { "Cos[u] Sin[v]",                "u", "v"    },   /* ParametricPlot3D  */
        { "Sin[n]/n^3",                   "n", NULL   },   /* NSum summand      */
    };
    for (size_t i = 0; i < sizeof cases / sizeof cases[0]; i++) {
        Expr* b  = parse_expression(cases[i].body);
        Expr* v1 = parse_expression(cases[i].v1);
        Expr* v2 = cases[i].v2 ? parse_expression(cases[i].v2) : NULL;
        const Expr* vs[2] = { v1, v2 };
        AutoCompiled* ac = autocompile_new(b, vs, v2 ? 2 : 1);
        if (!ac) fprintf(stderr, "FAIL: sampler body `%s` did not compile\n", cases[i].body);
        assert(ac != NULL);
        autocompiled_free(ac);
        expr_free(b); expr_free(v1); expr_free(v2);
    }
    /* ComplexPlot needs the COMPLEX-argument constructor, and its subset is
     * genuinely smaller — assert both halves of that. */
    Expr* zb = parse_expression("(z^2 - 1)/(z^2 + 2)");
    Expr* zv = parse_expression("z");
    const Expr* zs[1] = { zv };
    AutoCompiled* zc = autocompile_new_z(zb, zs, 1);
    if (!zc) fprintf(stderr, "FAIL: ComplexPlot body did not compile at complex argument\n");
    assert(zc != NULL);
    autocompiled_free(zc);
    expr_free(zb);

    /* The complex subset really is smaller: Zeta has a real machine kernel and
     * no complex one, so the same body compiles one way and not the other.  If
     * this ever stops holding, a complex Zeta kernel landed and
     * NUMERIC_FUNCTION_MISSING.md needs updating — which is the point. */
    Expr* rb = parse_expression("Zeta[z]");
    AutoCompiled* rr = autocompile_new(rb, zs, 1);
    assert(rr != NULL);
    autocompiled_free(rr);
    AutoCompiled* zz = autocompile_new_z(rb, zs, 1);
    if (zz) fprintf(stderr, "NOTE: Zeta gained a complex kernel; "
                            "update NUMERIC_FUNCTION_MISSING.md\n");
    autocompiled_free(zz);
    expr_free(rb); expr_free(zv);
}

/* ---- finite Sum[] / Product[] auto-compilation ------------------------- */

/* Strategy A: an integer-iterator finite sum with an inexact body compiles the
 * WHOLE Sum to one machine loop.  Parity is checked against the interpreter via
 * the uncid[] wrapper (a DownValue the compiler cannot lower), and the total is
 * a machine Real. */
void test_sum_integer_parity(void) {
    assert_eval_eq(AC_UNCID
        "Abs[Sum[Sin[i^2]*1.0, {i, 1, 20000}] - Sum[uncid[Sin[i^2]*1.0], {i, 1, 20000}]] < 10^-9",
        "True", 0);
    assert_eval_eq("Head[Sum[Sin[i^2]*1.0, {i, 1, 2000}]]", "Real", 0);
    /* non-unit integer step */
    assert_eval_eq(AC_UNCID
        "Abs[Sum[Cos[i]*1.0, {i, 1, 999, 2}] - Sum[uncid[Cos[i]*1.0], {i, 1, 999, 2}]] < 10^-9",
        "True", 0);
}

/* Strategy B: a real-bounded / real-step iterator compiles the body and folds in
 * C, visiting exactly the interpreter's index points. */
void test_sum_real_iterator_parity(void) {
    assert_eval_eq(AC_UNCID
        "Abs[Sum[Sin[i]*1.0, {i, 0., 50., 0.1}] - Sum[uncid[Sin[i]*1.0], {i, 0., 50., 0.1}]] < 10^-9",
        "True", 0);
    assert_eval_eq("Head[Sum[Sin[i]*1.0, {i, 0., 50., 0.1}]]", "Real", 0);
}

/* A complex-valued machine body sums to a machine Complex, matching the
 * interpreter. */
void test_sum_complex_parity(void) {
    assert_eval_eq(AC_UNCID
        "Abs[Sum[Exp[I i*1.0], {i, 1, 5000}] - Sum[uncid[Exp[I i*1.0]], {i, 1, 5000}]] < 10^-9",
        "True", 0);
    assert_eval_eq("Head[Sum[Exp[I i*1.0], {i, 1, 100}]]", "Complex", 0);
}

/* Exactness gate: the compiled path must NEVER divert an exact sum/product to a
 * machine number.  A rational body stays Rational, an integer body stays Integer
 * (bignum), a real-iterator body that evaluates to an Integer stays Integer, and
 * an empty range folds to the exact identity. */
void test_sum_product_exactness(void) {
    assert_eval_eq("Head[Sum[1/(i^2 + i + 1), {i, 1, 300}]]", "Rational", 0);
    assert_eval_eq("Head[Sum[i^2, {i, 1, 50}]]", "Integer", 0);
    assert_eval_eq("Sum[Round[i], {i, 1., 10.}]", "55", 0);          /* real iter, exact result */
    assert_eval_eq("Product[i, {i, 1, 20}]", "2432902008176640000", 0);  /* 20! bignum */
    assert_eval_eq("Sum[Sin[i]*1.0, {i, 5, 1}]", "0", 0);           /* empty sum -> exact 0 */
    assert_eval_eq("Product[Cos[i]*1.0, {i, 5, 1}]", "1", 0);       /* empty product -> exact 1 */
}

/* Product mirrors Sum: whole-Product lowering (A) and body-loop (B), real and
 * complex, all parity-checked against the interpreter. */
void test_product_parity(void) {
    assert_eval_eq(AC_UNCID
        "Abs[Product[Cos[i]*1.0, {i, 1, 500}] - Product[uncid[Cos[i]*1.0], {i, 1, 500}]] < 10^-9",
        "True", 0);
    assert_eval_eq(AC_UNCID
        "Abs[Product[1. + Sin[i]/10, {i, 0., 20., 0.5}] - Product[uncid[1. + Sin[i]/10], {i, 0., 20., 0.5}]] < 10^-9",
        "True", 0);
}

/* $AutoCompilation off: the answer is unchanged (the interpreter computes the
 * same machine total), confirming the fast path is a pure optimisation. */
void test_sum_autocompile_switch(void) {
    autocompile_set_enabled(false);
    assert_eval_eq("Head[Sum[Sin[i^2]*1.0, {i, 1, 200}]]", "Real", 0);
    autocompile_set_enabled(true);
    assert_eval_eq("Head[Sum[Sin[i^2]*1.0, {i, 1, 200}]]", "Real", 0);
}

/* Table over an exact machine-Integer iterator compiles its body with the
 * iterator typed Integer under the JIT's exactness rules (v0.7626).  Two checks:
 * which bodies compile (exactness refusals included), and that every answer --
 * values, element heads, packing -- is the interpreter's. */
static void ac_int_same(const char* input) {
    autocompile_set_enabled(true);
    Expr* e1 = parse_expression(input); Expr* r1 = evaluate(e1);
    autocompile_set_enabled(false);
    Expr* e2 = parse_expression(input); Expr* r2 = evaluate(e2);
    autocompile_set_enabled(true);
    char* s1 = expr_to_string_fullform(r1);
    char* s2 = expr_to_string_fullform(r2);
    ASSERT_MSG(strcmp(s1, s2) == 0, "%s: compiled %.200s vs interpreted %.200s", input, s1, s2);
    free(s1); free(s2);
    expr_free(e1); expr_free(r1); expr_free(e2); expr_free(r2);
}
static bool int_body_compiles(const char* body) {
    Expr* b = parse_expression(body);
    Expr* v = parse_expression("i");
    const Expr* vars[1] = { v };
    AutoCompiled* ac = autocompile_new_int(b, vars, 1);
    bool ok = ac != NULL;
    autocompiled_free(ac);
    expr_free(b); expr_free(v);
    return ok;
}
void test_table_integer_iterator(void) {
    ASSERT_MSG(int_body_compiles("Sin[i 1.*^-6]^2"), "Sin[i 1.*^-6]^2 should compile");
    ASSERT_MSG(int_body_compiles("i^2 + 0.5"), "i^2 + 0.5 should compile");
    ASSERT_MSG(!int_body_compiles("Sin[i]"), "Sin[i] is symbolic in the interpreter");
    ASSERT_MSG(!int_body_compiles("i/2"), "i/2 is a Rational in the interpreter");
    ASSERT_MSG(!int_body_compiles("If[EvenQ[i], 1, 2.]"), "mixed branch types");
    const char* cases[] = {
        "Table[Sin[i 1.*^-6]^2, {i, 1000}]",
        "Table[Cos[i 0.01], {i, 500, -500, -3}]",
        "Table[i^2 + 0.5, {i, 40}]", "Table[Sin[i], {i, 33}]", "Table[i/2, {i, 40}]",
        "Table[If[EvenQ[i], 1, 2.], {i, 40}]", "Table[If[EvenQ[i], 1, 2], {i, 40}]",
        "Table[Sqrt[i - 50.], {i, 40, 80}]", "Table[Log[i - 10.], {i, 1, 40}]",
        "Quiet[Table[1./(i - 40), {i, 35, 80}]]", "Table[Exp[-i 1.], {i, 700, 760}]",
        "Table[2^i, {i, 60, 100}]", "Table[i^20 1., {i, 1, 50}]", "Table[Floor[i 0.3], {i, 40}]",
        "Table[Mod[i, 7] 0.5, {i, 40}]", "Table[f[i], {i, 40}]", "Table[{i, 1.}, {i, 40}]",
        "Table[i + 1. I, {i, 40}]", "Table[EvenQ[i], {i, 40}]", "Table[10.^(-i), {i, 300, 340}]",
        "Table[i 0.5, {i, 2^62, 2^62 + 40}]",
        "{Developer`PackedArrayQ[Table[i 0.5, {i, 100}]], Head /@ Table[i 0.5, {i, 40}]}",
    };
    for (size_t k = 0; k < sizeof cases / sizeof *cases; k++) ac_int_same(cases[k]);
}

/* Whole-array rebinding (u = F[u] on an array local) compiles, so a top-level
 * loop that steps a global packed array runs through the loop write-back and a
 * user function with such a loop through the DownValue JIT: the answers, their
 * element types and their presentation (packed List, visible NDArray) must be
 * the interpreter's exactly.  A type-changing step (Integer -> Rational) stays
 * interpreted and agrees by construction. */
void test_array_rebinding_loops(void) {
    const char* cases[] = {
        "rbU = N[Range[300]/300]; Do[rbU = rbU + 0.01 (rbU^2 - rbU), {100}];"
        " {rbU, PackedArrayQ[rbU], Head[rbU]}",
        "rbH = N[Sin[Range[64]/10]]; Do[rbH = rbH + 0.2 (Join[rbH[[2 ;;]], rbH[[;; 1]]] - 2 rbH"
        " + Join[rbH[[-1 ;;]], rbH[[;; -2]]]), {40}]; {rbH, PackedArrayQ[rbH]}",
        "rbA = N[Range[50]]; rbB = 2. rbA; Do[rbT = rbA; rbA = rbB; rbB = rbT + 1., {31}];"
        " {rbA, rbB, rbT, PackedArrayQ[rbA], PackedArrayQ[rbB]}",
        "rbI = Range[50]; Do[rbI = 2 rbI - 1, {20}]; {rbI, PackedArrayQ[rbI]}",
        "rbQ = Range[50]; Do[rbQ = rbQ/2, {20}]; rbQ",
        "rbN = NDArray[N[Range[40]]]; Do[rbN = rbN + 0.5, {30}]; {rbN, Head[rbN]}",
        "rbStep[w_, n_] := Module[{u = w}, Do[u = u + 0.01 (u^2 - u), {n}]; u];"
        " rbW = N[Range[400]/400]; {rbStep[rbW, 50], rbStep[rbW, 60], PackedArrayQ[rbStep[rbW, 20]], rbW}",
    };
    for (size_t k = 0; k < sizeof cases / sizeof *cases; k++) ac_int_same(cases[k]);
}

/* $AutoCompilation / MATHILDA_NO_AUTOCOMPILE gate EVERY automatic compile: the
 * compile_expr / compile_expr_ex entry points (FindMinimum, NMinimize, FindFit,
 * NDSolve, FEM) refuse while it is off, a user Compile[] (compile_expr_prec)
 * still compiles, and the answers are unchanged (v0.7634). */
void test_autocompile_switch_covers_direct_callers(void) {
    Expr* b = parse_expression("x^2 + 1.");
    const char* nm[1] = { intern_symbol("x") };
    CompileType ty[1] = { CT_REAL };
    autocompile_set_enabled(false);
    CompiledProgram* p1 = compile_expr(b, nm, ty, 1);
    CompiledProgram* p2 = compile_expr_prec(b, nm, ty, 1, 0u, 0);
    ASSERT_MSG(p1 == NULL, "compile_expr must refuse while automatic compilation is off");
    ASSERT_MSG(p2 != NULL, "compile_expr_prec (a user Compile[]) is not gated");
    assert_eval_eq("Compile[{x}, x^2 + 1.][2.]", "5.0", 0);
    assert_eval_eq("Round[x /. Last[FindMinimum[(x - 1)^2 + Sin[3 x], {x, 0.5}]], 10.^-5]", "1.46559", 0);
    autocompile_set_enabled(true);
    CompiledProgram* p3 = compile_expr(b, nm, ty, 1);
    ASSERT_MSG(p3 != NULL, "compile_expr compiles again once switched back on");
    assert_eval_eq("Round[x /. Last[FindMinimum[(x - 1)^2 + Sin[3 x], {x, 0.5}]], 10.^-5]", "1.46559", 0);
    if (p2) compiled_free(p2);
    if (p3) compiled_free(p3);
    expr_free(b);
}

/* Inside Compile[], Sum/Product already lower to a native accumulation loop
 * (compile_emit_ctrl.c) — confirm the compiled function agrees with the
 * interpreter. */
void test_sum_inside_compile(void) {
    assert_eval_eq(AC_UNCID
        "Abs[Compile[{{n, _Integer}}, Sum[Sin[i]*1.0, {i, 1, n}]][1000] "
        "- Sum[uncid[Sin[i]*1.0], {i, 1, 1000}]] < 10^-9",
        "True", 0);
    assert_eval_eq(AC_UNCID
        "Abs[Compile[{{n, _Integer}}, Product[1. + 1./i, {i, 1, n}]][50] "
        "- Product[uncid[1. + 1./i], {i, 1, 50}]] < 10^-9",
        "True", 0);
}

/* A row whose compiled body is an ARRAY ({x, x}) is answered by the
 * interpreter; the compiled array it declined was leaked (node, dims, buffer)
 * every row -- 90 blocks for 30 rows. */
void test_table_array_row_no_leak(void) {
    assert_eval_eq("Table[{x, x}, {x, 0., 1., 0.5}]", "{{0.0, 0.0}, {0.5, 0.5}, {1.0, 1.0}}", 0);
    assert_eval_leak_free("Table[{x, x^2}, {x, 0., 1., 0.1}]");
    assert_eval_leak_free("Table[{Sin[x], {x, 2 x}}, {x, 0., 2., 0.25}]");
}

/* Auto-compiled Table / Product answer as the interpreter does when an
 * intermediate goes non-finite (x^0 at 0., Exp[-1/x] at 0.), and an
 * all-machine Product multiplies in index order on both surfaces (the
 * interpreter's binary splitting rounded differently:
 * Product[1. + 1/i, {i, 40}] was 40.99999999999999 vs 41.000000000000014). */
static void test_nonfinite_and_product_order_parity(void) {
    ac_int_same("Quiet[Table[x^0, {x, 0., 3.}]]");
    ac_int_same("Quiet[Table[Exp[-1/x], {x, 0., 2.}]]");
    ac_int_same("Quiet[Table[Exp[-1./i], {i, 0, 40}]]");
    ac_int_same("Product[1. + 1/i, {i, 1, 40}]");
    ac_int_same("Product[1. + 1/i^2, {i, 1, 500}]");
    ac_int_same("Product[1. + I/i, {i, 1, 60}]");
    assert_eval_eq("Quiet[Table[x^0, {x, 0., 1.}]] === {Indeterminate, 1.}", "True", 0);
    /* Numeric-routine integrands: a sample computed through a NaN declines at
     * the VM entry and is evaluated by the interpreter (Im of a complex value
     * was 0., so these integrals were 0.). */
    ac_int_same("Quiet[NIntegrate[Im[Sqrt[x]], {x, -2, -1}]]");
    ac_int_same("Quiet[NIntegrate[Im[Log[x]], {x, -2, -1}]]");
    ac_int_same("Quiet[NIntegrate[Re[I Sqrt[x]], {x, -2, -1}]]");
    ac_int_same("Quiet[NSum[Im[Log[-k]], {k, 1, 3}]]");
    ac_int_same("Quiet[x /. FindRoot[Im[Log[x]] - 1 + x, {x, -1.}]]");
    ac_int_same("Quiet[Module[{s = NDSolve[{y'[t] == Im[Sqrt[-1 - t]], y[0] == 0}, y, {t, 0, 1}]}, "
                "Round[10^6 (y[1] /. First[s])]]]");
    assert_eval_eq("Round[10^6 NIntegrate[Im[Sqrt[x]], {x, -2, -1}]]", "1218951", 0);
    /* A real-iterator Table keeps the interpreter's exact elements: branches of
     * different types, a mixed Max/Min, Chop, Clip, Im of a Real refuse to
     * compile (they gave {0., 0., ...} for {0, 0, ...}). */
    ac_int_same("Table[If[x < 0.5, 0, x], {x, 0., 1., 0.25}]");
    ac_int_same("Table[Max[x, 0], {x, -2., 0., 1.}]");
    ac_int_same("Table[If[x > 0, x, 0], {x, -1., 1.}]");
    ac_int_same("Table[Chop[x 10^-11], {x, -1., 1.}]");
    ac_int_same("Table[Im[x], {x, -1., 1.}]");
    ac_int_same("Table[Clip[x], {x, -2., 2.}]");
    ac_int_same("Table[Which[x < 0.5, 0, True, x^2], {x, 0., 1., 0.125}]");
    ac_int_same("Outer[Max[#1, #2] &, {-1., 0., 1., 2.}, {0, 1, 2, 3, 4}]");
    /* a Real-only body still compiles and agrees */
    ac_int_same("Table[If[x < 0.5, 0., x], {x, 0., 1., 0.25}]");
}

/* A global packed array read by the body is a hidden array argument of the
 * program (autocompile.c, ac_global_array): Table/Sum over pv[[i]] compiled
 * nothing before (2500 ns an element, 43 with Compile[]).  The answers are
 * the interpreter's bit for bit, the global cannot be written through, and a
 * name the body binds is never taken for the global. */
static void test_global_array_reads(void) {
    Expr* e = parse_expression("SeedRandom[11]; acGpv = RandomReal[1, 200]; acGiv = RandomInteger[9, 200]; "
                               "acGm = RandomReal[1, {20, 20}];");
    expr_free(evaluate(e)); expr_free(e);
    ASSERT_MSG(int_body_compiles("acGpv[[i]]^2"), "a global array read did not compile");
    ASSERT_MSG(int_body_compiles("acGiv[[i]] + 0.5"), "a global int64 array read did not compile");
    ASSERT_MSG(int_body_compiles("acGm[[i, 3]] + acGm[[2, i]]"), "a global matrix read did not compile");
    ac_int_same("Table[acGpv[[i]]^2, {i, 200}]");
    ac_int_same("Table[acGiv[[i]] + 0.5, {i, 200}]");
    ac_int_same("Table[acGiv[[i]]^2, {i, 200}]");
    ac_int_same("Sum[acGpv[[i]]^2, {i, 200}]");
    ac_int_same("Sum[acGpv[[i]], {i, 1, 200, 3}]");
    ac_int_same("Product[1 + acGpv[[i]]/100, {i, 50}]");
    ac_int_same("Table[acGpv[[i]] acGpv[[i + 1]], {i, 199}]");
    ac_int_same("Table[Total[acGm[[i]]], {i, 20}]");
    ac_int_same("Table[acGm[[i, j]], {i, 3}, {j, 3}]");
    ac_int_same("Table[acGpv[[i]], {i, 0.5 + 1, 5.5}]");
    ac_int_same("Module[{w = acGpv}, Table[w[[i]] + 1, {i, 10}]]");
    /* out of range: the interpreter's message and answer */
    ac_int_same("Quiet[Table[acGpv[[i]], {i, 198, 202}]]");
    /* a bound name shadows the global */
    ac_int_same("Table[With[{acGpv = 3.}, acGpv i], {i, 3}]");
    ac_int_same("Table[Module[{acGpv = {1., 2.}}, acGpv[[1]] i], {i, 3}]");
    /* the body cannot write the global */
    ac_int_same("Module[{r = Table[acGpv[[1]] = i; acGpv[[1]], {i, 3}]}, {r, acGpv[[1]]}]");
    e = parse_expression("Clear[acGpv, acGiv, acGm]");
    expr_free(evaluate(e)); expr_free(e);
}

/* A call of a user definition or pure function is inlined in automatic
 * compilation (compile.c, inline_user_call): Table[f[x], ...] with
 * f[x_] := ... ran in the interpreter (1100-1950 ns an element), and a
 * ?NumericQ-guarded integrand gained nothing.  Only what the interpreter would
 * apply is inlined -- one rule, blanks the arguments certainly match -- and
 * everything else keeps the interpreter's answer. */
static void test_user_function_inlining(void) {
    Expr* e = parse_expression(
        "Clear[acF, acSq, acFq, acFr, acG, acH, acTwo, acRec, acCap, acList, acAttr]; "
        "acF[x_] := Sin[x]^2 + x; acSq[x_] := x^2; acFq[x_?NumericQ] := Exp[-x^2] Cos[x]; "
        "acFr[x_Real] := 2 x; acG = Function[x, x^2 + 1.]; acH[x_] := Module[{t = x}, t^2 + 1.]; "
        "acTwo[0] = 5.; acTwo[x_] := x + 1.; acRec[x_] := If[x < 1, x, acRec[x/2]]; "
        "acCap[x_] := Module[{t = 2.}, t x]; acList[x_] := {x, 2 x}; "
        "SetAttributes[acAttr, Listable]; acAttr[x_] := x + 1.;");
    expr_free(evaluate(e)); expr_free(e);
    ASSERT_MSG(int_body_compiles("acF[1. i]"), "a user definition was not inlined");
    ASSERT_MSG(int_body_compiles("acSq[i] + 0.5"), "acSq[i] was not inlined");
    ASSERT_MSG(int_body_compiles("acFq[0.1 i]"), "a ?NumericQ definition was not inlined");
    ASSERT_MSG(int_body_compiles("acG[0.1 i]"), "a Function-valued symbol was not inlined");
    ASSERT_MSG(int_body_compiles("(Sin[#]^2 + # &)[0.1 i]"), "a pure function head was not inlined");
    ASSERT_MSG(int_body_compiles("acH[0.1 i]"), "a Module body was not inlined");
    ASSERT_MSG(!int_body_compiles("acTwo[0.1 i]"), "two rules must not be inlined");
    ASSERT_MSG(!int_body_compiles("acFr[i]"), "x_Real must not take an Integer");
    ASSERT_MSG(!int_body_compiles("acAttr[0.1 i]"), "Listable must not be inlined");
    ac_int_same("Table[acF[x], {x, 0., 1., 0.125}]");
    ac_int_same("Table[acSq[i], {i, 10}]");
    ac_int_same("Table[acSq[i] + 0.5, {i, 40}]");
    ac_int_same("Table[acFr[x], {x, 0., 1., 0.5}]");
    ac_int_same("Table[acFr[i], {i, 3}]");
    ac_int_same("Table[acG[x], {x, 0., 1., 0.25}]");
    ac_int_same("Table[(Sin[#]^2 + # &)[x], {x, 0., 1., 0.25}]");
    ac_int_same("Table[acH[t], {t, 0., 1., 0.5}]");
    ac_int_same("Table[acTwo[x], {x, 0., 1., 0.5}]");
    ac_int_same("Table[acRec[x], {x, 0., 4., 1.}]");
    ac_int_same("Table[acCap[t], {t, 0., 1., 0.5}]");
    ac_int_same("Table[acList[x], {x, 0., 1., 0.5}]");
    ac_int_same("Sum[acF[1. i], {i, 100}]");
    ac_int_same("NIntegrate[acFq[x], {x, 0, 3}]");
    ac_int_same("Map[acF, Developer`ToPackedArray[Range[0., 2., 0.25]]]");
    ac_int_same("Map[If[# > 1, #, 0.] &, Developer`ToPackedArray[Range[0., 2., 0.25]]]");
    ac_int_same("Quiet[Map[acFr, Developer`ToPackedArray[Range[0., 2., 0.25]]]]");
    ac_int_same("Quiet[Map[If[# > 1, #, 0] &, Developer`ToPackedArray[Range[0., 2., 0.25]]]]");
    /* the definition's free symbols are the global ones, not a caller's
     * Module/With local of the same name (the compiler scopes by name) */
    e = parse_expression("acA = 1.; acFa[x_] := x + acA; acGa = Function[x, x + acA];");
    expr_free(evaluate(e)); expr_free(e);
    ac_int_same("Table[Module[{acA = 5.}, acFa[x]], {x, 0., 1., 0.25}]");
    ac_int_same("Table[With[{acA = 5.}, acFa[x]], {x, 0., 1., 0.25}]");
    ac_int_same("Table[Block[{acA = 5.}, acFa[x]], {x, 0., 1., 0.25}]");
    ac_int_same("Table[Module[{acA = 5.}, acGa[x]], {x, 0., 1., 0.25}]");
    e = parse_expression("Clear[acA, acFa, acGa]");
    expr_free(evaluate(e)); expr_free(e);
    e = parse_expression("Clear[acF, acSq, acFq, acFr, acG, acH, acTwo, acRec, acCap, acList, acAttr]");
    expr_free(evaluate(e)); expr_free(e);
}

/* Integer-iterator Table with an exact quotient the interpreter rounds at
 * once (compile.c, exq_permit): Table[Sin[1. i/n], {i, n}] was refused by the
 * exactness check (~6000 ns an element).  N[a/b], x + a/b, x a/b, (a/b)^x
 * compile as a guarded real division -- bit for bit the interpreter's -- and
 * a quotient combined with another exact operand still refuses. */
static void test_exact_quotient_rounded_at_once(void) {
    ASSERT_MSG(int_body_compiles("Sin[1. i/7]"), "1. i/7 should compile");
    ASSERT_MSG(int_body_compiles("Sin[N[i/7]]"), "N[i/7] should compile");
    ASSERT_MSG(int_body_compiles("i/3 + 1/7."), "i/3 + 1/7. should compile");
    ASSERT_MSG(int_body_compiles("(i/7)^0.5"), "(i/7)^0.5 should compile");
    ASSERT_MSG(!int_body_compiles("i/3 + 1/2 + 0.1"), "two exact operands must refuse");
    ASSERT_MSG(!int_body_compiles("Sin[i/7]"), "Sin[i/7] is exact in the interpreter");
    ASSERT_MSG(!int_body_compiles("i/7"), "i/7 is a Rational");
    ac_int_same("Table[1. i/1000003, {i, 1, 300000, 7}]");
    ac_int_same("Table[Sin[N[i/997]], {i, 1, 2000}]");
    ac_int_same("Table[i/3 + 1/7., {i, -500, 500}]");
    ac_int_same("Table[0.37 + i/11, {i, 1, 3000}]");
    ac_int_same("Table[(i/7)^0.5, {i, 1, 400}]");
    ac_int_same("Table[i/3 + 1/2 + 0.1, {i, 1, 40}]");
    ac_int_same("Table[1. (2^62 + i)/(i + 1), {i, 1, 40}]");
    ac_int_same("Table[1. (2^53 - 20 + i)/3, {i, 1, 40}]");
    ac_int_same("Quiet[Table[1. i/(i - 2), {i, 1, 40}]]");
    ac_int_same("With[{m = 1000}, Table[Sin[1. i/m], {i, 1, m}]]");
}

/* A top-level Do/For/While that numloop cannot lower is compiled whole, the
 * globals it assigns written back only after a clean run (autocompile.c,
 * ac_run_loop_writeback): If/Mod/Min/Gamma bodies ran at 2900-6750 ns an
 * iteration.  Every answer -- values, heads, globals afterwards -- is the
 * interpreter's; a run that declines leaves the globals untouched. */
static void test_loop_writeback(void) {
    long before = autocompile_closed_stmt_runs();
    ac_int_same("(acLs = 0.; Do[If[Mod[i, 3] == 0, acLs += Sin[i 0.001], acLs -= 0.5], {i, 1000}]; acLs)");
    ASSERT_MSG(autocompile_closed_stmt_runs() > before, "the If loop did not run compiled");
    ac_int_same("(acLs = 0.; Do[acLs += Gamma[1. + Mod[i, 5]], {i, 200}]; acLs)");
    ac_int_same("(acLs = 0; Do[acLs += Mod[i^2, 7], {i, 500}]; {acLs, Head[acLs]})");
    ac_int_same("(acLs = 0.; Do[acLs = Min[acLs + 0.1, 5.], {i, 300}]; acLs)");
    ac_int_same("(acLs = 0.; acLk = 0; For[acLk = 1, acLk <= 1000, acLk++, If[EvenQ[acLk], acLs += 1./acLk]]; "
                "{acLs, acLk, Head[acLk]})");
    ac_int_same("(acLs = 0.; acLm = 0; While[acLm < 1000, acLm++; acLs += If[acLm > 5, 1., 2.]]; {acLs, acLm})");
    ac_int_same("(Clear[acLj]; acLs = 0.; For[acLj = 1, acLj <= 100, acLj++, acLs += Mod[acLj, 3] 0.5]; {acLs, acLj})");
    /* declines: the interpreter's exact answers */
    ac_int_same("(acLp = 1; Do[acLp *= 3, {i, 100}]; acLp)");                  /* bignum */
    ac_int_same("(acLq = 0; Do[acLq += 1/i, {i, 20}]; acLq)");                 /* Rational */
    ac_int_same("(acLz = 0; Do[acLz += Sin[1. i], {i, 50}]; {acLz, Head[acLz]})");  /* type change */
    ac_int_same("(acLs = 0; For[acLk = 5, acLk < 3, acLk++, acLs += 0.5]; {acLs, Head[acLs], acLk})");
    ac_int_same("(acLs = 0.; Do[If[i > 50, Break[]]; acLs += 1.5, {i, 100}]; acLs)");
    ac_int_same("(acLs = 0.; Do[acLs += acUndefinedF[i], {i, 100}]; acLs)");
    ac_int_same("(acLs = 0.; Do[acLs += Sqrt[i - 50.], {i, 100}]; acLs)");     /* complex mid-way */
    /* Part-assigned global arrays: a copy is written back, packed as before */
    ac_int_same("(acLa = ConstantArray[0., {30, 30}]; Do[acLa[[i, j]] = i + 0.5 j, {i, 30}, {j, 30}]; "
                "{acLa, Developer`PackedArrayQ[acLa]})");
    ac_int_same("(acLv = ConstantArray[0., 500]; Do[acLv[[i]] += Sin[i 0.001], {i, 500}]; "
                "{acLv, Developer`PackedArrayQ[acLv]})");
    ac_int_same("(acLv = Range[40]; Do[acLv[[i]] = acLv[[i]]^2 + Mod[i, 3], {i, 40}]; {acLv, Head[acLv[[1]]]})");
    ac_int_same("(SeedRandom[5]; acLm = RandomReal[1, {40, 40}]; acLs = 0.; Do[acLs += acLm[[i, j]], {i, 40}, {j, 40}]; acLs)");
    ac_int_same("(acLv = Range[20.]; acLw = acLv; Do[acLv[[i]] = acLv[[i]] + 1., {i, 20}]; {acLv, acLw})");  /* alias */
    ac_int_same("(acLv = Range[20.]; acLs = 0; Do[acLv[[i]] = 2. i; acLs += i, {i, 20}]; {acLv, acLs, Head[acLs]})");
    ac_int_same("(acLv = Range[20.]; Do[acLtmp = acLv[[i]]; acLv[[i]] = acLv[[21 - i]]; acLv[[21 - i]] = acLtmp, {i, 10}]; "
                "{acLv, acLtmp})");
    ac_int_same("(acLv = Range[20.]; Quiet[Do[acLv[[i]] = 1., {i, 25}]]; acLv)");   /* out of range */
    ac_int_same("(acLv = Range[20.]; Do[acLv[[i]] = 1, {i, 20}]; acLv)");            /* Integer into Real */
    {
        Expr* e = parse_expression("Clear[acLs, acLk, acLm, acLj, acLp, acLq, acLz, acLa, acLv, acLw, acLtmp]");
        expr_free(evaluate(e)); expr_free(e);
    }
}

/* Entry points that never compiled, now evaluated as their Table / Do
 * definition or through the Compile engine (autocompile.c, funcprog.c,
 * patterns.c): Array, MapThread, MapIndexed, Map at {2}, @@@, Scan, Count with
 * a test, NestWhile and vector-state Nest.  Each answer is the interpreter's. */
static void test_entry_points_compile(void) {
    Expr* e = parse_expression("SeedRandom[9]; acEv = RandomReal[1, 200]; acEu = RandomReal[1, 200]; "
                               "acEm = RandomReal[1, {20, 20}]; acEm2 = RandomReal[1, {100, 2}];");
    expr_free(evaluate(e)); expr_free(e);
    ac_int_same("Array[Sin[0.01 #]^2 &, 200]");
    ac_int_same("Array[#1 + 0.5 #2 &, {20, 30}]");
    ac_int_same("Array[#1 #2 &, {5, 6}]");
    ac_int_same("Array[f, 20]");
    ac_int_same("MapThread[#1 #2 + Sin[#1] &, {acEv, acEu}]");
    ac_int_same("MapThread[f, {acEv, acEu}][[1]]");
    ac_int_same("MapIndexed[#1 #2[[1]] &, acEv]");
    ac_int_same("Map[Sin[#]^2 &, acEm, {2}]");
    ac_int_same("(#1 + 2 #2 &) @@@ acEm2");
    /* Apply is packed-aware: @@@ reads the buffer; every other form
     * materialises it in the builtin as the gate did */
    ac_int_same("Plus @@ acEv");
    ac_int_same("f @@ acEv[[;;5]]");
    ac_int_same("Apply[f, acEm2[[;;3]], {2}]");
    ac_int_same("Plus @@@ acEm2");
    ac_int_same("(#1 #2 &) @@@ Developer`ToPackedArray[Table[{i, i + 1}, {i, 20}]]");
    ac_int_same("f @@@ acEm2[[;;3]]");
    ac_int_same("(acEs = 0.; Scan[(acEs += #^2) &, acEv]; acEs)");
    ac_int_same("Count[acEv, _?(# > .5 &)]");
    ac_int_same("Count[Developer`ToPackedArray[{1., 2., 3., 2.}], 2.]");
    ac_int_same("Count[Developer`ToPackedArray[{1., 2., 3., 2.}], x_ /; x > 1]");
    ac_int_same("NestWhile[If[# > 1.*^-3, #/1.01, #] &, 10., # > 1.*^-3 &]");
    ac_int_same("NestWhile[#/2 &, 100, # > 1 &]");
    ac_int_same("Nest[{#[[2]], #[[1]] + 0.5 #[[2]] Sin[#[[1]]]} &, {0.1, 0.2}, 200]");
    ac_int_same("Nest[{#[[1]] + #[[2]], #[[1]] - 0.5 #[[2]], 0.3 #[[3]]} &, {1., 2., 3.}, 50]");
    ac_int_same("Nest[If[# > 0.5, #/2.001, #] &, 10., 100]");
    e = parse_expression("Clear[acEv, acEu, acEm, acEm2, acEs]");
    expr_free(evaluate(e)); expr_free(e);
}

/* Adversarial round 3 (2026-12-31, docs/design/compile_review_2026-12.md):
 * each case was a compiled answer that differed from the interpreter's. */
static void ac_run(const char* input) {
    Expr* e = parse_expression(input);
    expr_free(evaluate(e)); expr_free(e);
}
static void test_round3_findings(void) {
    /* compound Part assignment on an int64 buffer ran the REAL opcodes on the
     * integer bit patterns (v[[i]] -= 5 gave -9223372036854775804) */
    ac_int_same("(acRv = Range[100]; Do[acRv[[i]] -= 5, {i, 100}]; {acRv, Developer`PackedArrayQ[acRv]})");
    ac_int_same("(acRv = Range[100]; Do[acRv[[i]] /= 2, {i, 100}]; {acRv, Developer`PackedArrayQ[acRv]})");
    ac_int_same("(acRv = Range[100]; Do[acRv[[i]] += -acRv[[101 - i]], {i, 100}]; acRv)");
    ac_int_same("(acRv = Range[100] + 2^60; Do[acRv[[i]] += 1, {i, 100}]; acRv)");
    ac_int_same("(acRv = Range[100] + 2^62; Do[acRv[[i]] += 2^62, {i, 100}]; acRv)");   /* overflow */
    ac_int_same("(acRv = Range[100]; Do[acRv[[i]] *= 3, {i, 100}]; {acRv, Developer`PackedArrayQ[acRv]})");
    ac_int_same("Compile[{{u, _Integer, 1}}, Module[{w = u}, Do[w[[i]] -= 5, {i, Length[w]}]; w]][Range[5]]");
    /* a Do/Table/Sum body assigning its own iterator: the interpreter keeps
     * its own count (the compiled loop rewound the counter and never ended) */
    ac_int_same("(acRs = 0; TimeConstrained[Do[If[i > 3, acRs += i; i = 0], {i, 100}], 5]; acRs)");
    ac_int_same("(acRs = 0.; Do[acRs += Sin[1. i]; i = i + 1, {i, 1000}]; acRs)");
    ac_int_same("Table[i = i + 1; i, {i, 20}]");
    ac_int_same("Sum[i++; 1. i, {i, 100}]");
    ac_int_same("Compile[{{n, _Integer}}, Module[{s = 0}, Do[If[i > 3, s += i; i = 0], {i, n}]; s]][100]");
    /* an uninitialised Module/Block local is the bare symbol, never 0. */
    ac_int_same("Table[Module[{x}, x + i], {i, 1000}][[1]] /. x_Symbol /; StringMatchQ[SymbolName[x], \"x$*\"] -> acRx");
    ac_int_same("Table[Block[{acRy}, acRy + i], {i, 1000}][[1]]");
    ac_int_same("Table[Block[{acRy}, If[acRy > 0, 1., 2.]], {i, 1000}][[1]]");
    ac_int_same("Table[Module[{x}, x = 2. i; x + 1], {i, 50}]");
    /* exact 0^0 is Indeterminate (numloop's int64 path answered 1) */
    ac_int_same("Quiet[(acRs = 0; Do[acRs += 0^i, {i, 0, 99}]; acRs)]");
    ac_int_same("Quiet[(acRs = 0; Do[acRs += i^0, {i, 0, 99}]; acRs)]");
    ac_int_same("Quiet[Compile[{{n, _Integer}}, Module[{t = 0}, Do[t += 0^i, {i, 0, n}]; t]][5]]");
    /* a Real over an exact b is x * N[1/b], not the division x/b. */
    ac_int_same("Table[x/3, {x, 1.37, 3000., 1.37}]");
    ac_int_same("Table[Round[x/3], {x, 1.37, 3000., 1.37}]");
    ac_int_same("Table[x/Pi, {x, 1.37, 300., 1.37}]");
    ac_int_same("(acRn = 3; Table[x/acRn, {x, 1.37, 300., 1.37}])");
    ac_int_same("Table[(1. i)/(i + 1), {i, 1000}]");
    ac_int_same("(acRp = N[Range[1000]]; Product[acRp[[i]]/500, {i, 1000}])");
    ac_int_same("Table[x/y, {x, 1., 3., 0.5}, {y, 0.5, 3., 0.5}]");    /* Real divisor: one division */
    /* user rules on built-ins are honoured by every automatic path */
    ac_int_same("(Unprotect[Sin]; Sin[x_Real] := 0.; acRr = {Total[Table[Sin[x], {x, 0., 10., 0.01}]], "
                "(acRs = 0.; Do[acRs += Sin[1. i]; If[i < 0, acRs = 0.], {i, 1000}]; acRs), "
                "Sum[Sin[1. i], {i, 1000}], Total[Map[Sin, N[Range[100]]]]}; "
                "Sin[x_Real] =.; Protect[Sin]; acRr)");
    ac_int_same("(Unprotect[Times]; Times[3, 3] = 1000; acRr = {Fold[#1 + #2*#2 &, 0, Range[1000]], "
                "Array[#*# &, 5]}; Times[3, 3] =.; Protect[Times]; acRr)");
    /* ... also when a user function the loop calls is what names the built-in */
    ac_int_same("(Clear[acRf, acRg]; acRf[x_] := Sin[x] + 1.; acRg[x_] := 2. acRf[x]; Unprotect[Sin]; Sin[x_Real] := 0.; "
                "acRr = {Total[Map[acRg, N[Range[100]]]], Total[Map[acRg[#] &, N[Range[100]]]], "
                "(acRs = 0.; Do[acRs += acRg[1. i], {i, 1000}]; acRs), Fold[#1 + acRg[#2] &, 0., N[Range[100]]], "
                "Nest[acRg, 0.5, 50], Total[Table[acRg[x], {x, 0., 10., 0.01}]], "
                "(acRs = 0.; acRn = 1; While[acRn < 500, acRs += acRg[1. acRn]; acRn++]; acRs)}; "
                "Sin[x_Real] =.; Protect[Sin]; Clear[acRf, acRg]; acRr)");
    /* an exact constant branch or Max/Min operand stays exact */
    ac_int_same("Table[Max[x, 1/2], {x, -1., 1., 0.001}][[;; 3]]");
    ac_int_same("Table[If[x > 0, x, 1/2], {x, -1., 1., 0.001}][[;; 3]]");
    ac_int_same("Table[Min[x, 1/3], {x, -1., 1., 0.001}][[-3 ;;]]");
    ac_int_same("Table[Max[x, Pi], {x, -1., 1., 0.001}][[;; 3]]");
    ac_int_same("Table[Which[x < 0, 1/2, True, x], {x, -1., 1., 0.001}][[;; 3]]");
    ac_int_same("(Clear[acRm]; acRm[x_] := Max[x, 1/2]; {acRm[0.1], acRm[0.2], acRm[0.3]})");
    /* Scan does not catch Break[] (its Do rewrite did) */
    ac_int_same("(acRs = 0.; Scan[(acRs += #; If[# > 500, Break[]]) &, N[Range[1000]]]; acRs)");
    /* compiled Map / @@@ results packed as the interpreter's */
    ac_int_same("(acRu = N[Range[1000]] - 500.5; Developer`PackedArrayQ /@ {Map[Floor[#] &, acRu], Map[Round, acRu]})");
    ac_int_same("(acRq = N[Partition[Range[2000], 2]]; Developer`PackedArrayQ /@ "
                "{(#1 - #2 &) @@@ acRq, Apply[#1 - #2 &, acRq, {1}], Apply[#1 - #2 &, acRq, 1]})");
    /* an exact value Part-written into a machine-real array is stored as it is */
    ac_int_same("(acRv = ConstantArray[0.5, 2000]; Do[acRv[[i]] = i*i, {i, 1, 2000}]; "
                "{acRv[[;; 3]], Count[acRv, _Integer], Developer`PackedArrayQ[acRv]})");
    ac_int_same("(acRv = ConstantArray[0.5, 2000]; Do[acRv[[i]] = 2. acRv[[i]] + i, {i, 1, 2000}]; "
                "{acRv[[;; 3]], Developer`PackedArrayQ[acRv]})");
    ac_run("Clear[acRv, acRs, acRx, acRy, acRn, acRp, acRr, acRm, acRu, acRq]");
}

/* Break[] / Continue[] lower in Compile (a frame per Do / While / For, the
 * jumps patched at the loop's step and exit), so loops using them compile
 * automatically instead of running interpreted (~100-150x).  Loop control
 * under any other head (Table, Scan, an inlined Function, a real or list
 * iterator, a multi-iterator Do) is refused, and answers as before. */
static void test_loop_control_compiles(void) {
    long before = autocompile_closed_stmt_runs();
    ac_int_same("(acBx = 0; Do[If[i == 3, Continue[]]; acBx = acBx + i, {i, 100000}]; acBx)");
    ASSERT_MSG(autocompile_closed_stmt_runs() > before, "the Continue loop did not run compiled");
    ac_int_same("(acBs = 0; Do[Do[If[j == 2, Break[]]; acBs = acBs + 1, {j, 5}], {i, 1000}]; acBs)");
    ac_int_same("(acBs = 0.; Do[If[i > 500, Break[]]; acBs += Sin[1. i], {i, 1000}]; acBs)");
    ac_int_same("(acBk = 0; acBs = 0.; While[True, acBk++; If[acBk > 1000, Break[]]; "
                "If[Mod[acBk, 3] == 0, Continue[]]; acBs += 1./acBk]; {acBk, acBs})");
    ac_int_same("(acBs = 0.; For[acBj = 1, acBj <= 1000, acBj++, If[EvenQ[acBj], Continue[]]; "
                "If[acBj > 900, Break[]]; acBs += acBj]; {acBs, acBj})");
    ac_int_same("(acBs = 0; Do[If[i + j > 7, Break[]]; acBs += i j, {i, 10}, {j, 10}]; acBs)");   /* multi-iterator */
    ac_int_same("(acBs = 0.; Do[Scan[(If[# > 3., Break[]]; acBs += #) &, {1., 2., 3., 4., 5.}], {i, 50}]; acBs)");
    ac_int_same("(acBs = 0.; Do[Table[If[j > 2, Break[]]; j, {j, 5}]; acBs += 1., {i, 30}]; acBs)");
    ac_int_same("(acBs = 0.; Do[If[x > 0.5, Break[]]; acBs += x, {x, 0., 1., 0.01}]; acBs)");      /* real iterator */
    ac_int_same("(acBs = 0; Do[If[i > 50, Break[], acBs += i], {i, 100}]; acBs)");                  /* If[c, Break[], x] */
    /* user Compile: compiled, and equal to the interpreted body */
    Expr* e = parse_expression(
        "acBc = Compile[{{n, _Integer}}, Module[{s = 0, i = 0}, While[True, i++; If[i > n, Break[]]; "
        "If[OddQ[i], Continue[]]; s += i]; s]]; "
        "acBd = Compile[{{n, _Integer}}, Module[{s = 0}, Do[If[i == 5, Continue[]]; If[i > 8, Break[]]; s += i, "
        "{i, 2, n, 2}]; s]]; "
        "{Table[acBc[n] == Sum[If[EvenQ[k], k, 0], {k, n}], {n, 0, 30}], acBd[100], acBd[3], "
        "CompileDiagnostics[{{n, _Integer}}, Module[{x = 0}, Do[If[i == 3, Continue[]]; x = x + i, {i, n}]; x]][[1]]}");
    Expr* r = evaluate(e);
    char* s2 = expr_to_string_fullform(r);
    ASSERT_MSG(strstr(s2, "False") == NULL && strstr(s2, ", 20, 2, ") != NULL
               && strstr(s2, "Rule[\"Compiled\", True]") != NULL, "loop control in Compile: %.300s", s2);
    free(s2); expr_free(r); expr_free(e);
    ac_run("Clear[acBx, acBs, acBk, acBj, acBc, acBd]");
}

/* An Integer-valued Table body over an exact iterator runs compiled into a
 * packed int64 buffer ahead of the exact-rational kernel (~15x on Mod[i^3, 7]);
 * an element that overflows int64 is the interpreter's BigInt, a Rational body
 * stays with the exact kernel. */
static void test_integer_table_bodies_compiled(void) {
    ac_int_same("(acIr = Table[i^2 + 3 i, {i, 1000}]; {acIr[[-3 ;;]], Developer`PackedArrayQ[acIr]})");
    ac_int_same("Total[Table[Mod[i^3, 7], {i, 1000}]]");
    ac_int_same("Table[Min[i, 500], {i, 1, 1000, 7}]");
    ac_int_same("Table[i^3, {i, 2097150, 2097160}]");                 /* crosses 2^63 */
    ac_int_same("(acIr = Table[2^62 + i, {i, -40, 40}]; {acIr[[-1]], Developer`PackedArrayQ[acIr]})");
    ac_int_same("Table[3037000499 + i^2, {i, 0, 100}]");
    ac_int_same("Table[i/2, {i, 100}]");
    ac_int_same("Table[If[EvenQ[i], i, -i], {i, 100, 1, -1}]");
    ac_run("Clear[acIr]");
}

/* A machine Complex global assigned in a top-level loop is loop state the
 * write-back path carries (it took Integer, Real and arrays only): a
 * Mandelbrot-style While ran ~500x slower interpreted.  Values are the
 * interpreter's bit for bit; a Real that becomes Complex is a type change and
 * stays interpreted; an exact Complex stays exact. */
static void test_complex_loop_state(void) {
    long before = autocompile_closed_stmt_runs();
    ac_int_same("(acCz = 0.1 + 0.2 I; acCk = 0; While[Abs[acCz] < 2. && acCk < 5000, "
                "acCz = acCz^2 + (-0.7 + 0.2 I); acCk++]; {acCk, acCz})");
    ASSERT_MSG(autocompile_closed_stmt_runs() > before, "the complex While did not run compiled");
    ac_int_same("(acCc = -0.1 + 0.1 I; acCz = 0.3 + 0.1 I; Do[acCz = acCz^2 + acCc, {i, 1000}]; acCz)");
    ac_int_same("(acCz = 0.1 + 0.2 I; acCw = 0.5 + 0.1 I; Do[acCz = acCz acCw + 1/(acCz + 2.) - 0.3 I; "
                "acCw = acCw*0.999999 + 0.000001 I, {i, 1000}]; {acCz, acCw})");
    ac_int_same("(acCz = 1. + 1. I; acCs = 0.; Do[acCz = acCz (0.5 + 0.5 I); acCs += Abs[acCz], {i, 200}]; "
                "{acCz, acCs})");
    ac_int_same("(acCz = 0.3 + 0.2 I; Do[acCz = Sqrt[acCz] + Exp[acCz] I - Log[acCz + 3.], {i, 300}]; acCz)");
    ac_int_same("(acCz = 0.5; Do[acCz = acCz + (0.1 + 0.1 I), {i, 100}]; acCz)");      /* Real -> Complex */
    ac_int_same("(acCz = 1 + 2 I; Do[acCz = acCz^2, {i, 20}]; acCz)");                    /* exact */
    ac_run("Clear[acCz, acCk, acCc, acCw, acCs]");
}

/* A rectangular multi-iterator Table compiles its body once over all the
 * iterators into one packed buffer (the nested rewrite compiled the inner
 * level per row); any declined element hands the whole call back. */
static void test_multi_iterator_table_compiled(void) {
    ac_int_same("(acMr = Table[If[Mod[z*5 + y*3 + x*7, 23] == 0, 0., 1.], {z, 20}, {y, 20}, {x, 20}]; "
                "{Total[acMr, 3], Developer`PackedArrayQ[acMr], Dimensions[acMr]})");
    ac_int_same("(acMr = Table[i^2 + j k, {i, 10}, {j, 0, 9}, {k, 5, 1, -1}]; {acMr, Developer`PackedArrayQ[acMr]})");
    ac_int_same("(acMr = Table[Sin[0.01 i] Cos[0.02 j], {i, 40}, {j, 40}]; {acMr, Developer`PackedArrayQ[acMr]})");
    ac_int_same("Table[Sqrt[i - 5.], {i, 10}, {j, 5}]");                    /* complex mid-way */
    ac_int_same("(acMn = 20; Table[i/j, {i, acMn}, {j, acMn}])");           /* Rational */
    ac_int_same("Table[If[i == j, 1, 0.], {i, 30}, {j, 30}]");              /* mixed heads */
    ac_int_same("(i = 7; acMr = Table[i + j, {i, 10}, {j, 10}]; {acMr, i})");   /* global i untouched */
    ac_int_same("Table[i + j, {i, 10}, {j, i}]");                           /* not rectangular */
    /* exact bodies stay exact (found by the full unit tier: iter_tests and
     * mp_linalg_tests): a nested quotient's compile type is Real, a Rational
     * global folded to a Real */
    ac_int_same("Table[i/j/(i + j - 1), {i, 10}, {j, 10}]");
    ac_int_same("(acMk = 5/3; Table[acMk i + j/acMk, {i, 25}, {j, 30}])");
    ac_int_same("Table[i/j/(i + j - 1), {i, 40}]");
    ac_int_same("Table[1. i/(j + 1), {i, 30}, {j, 30}]");                  /* inexact: compiles */
    ac_run("Clear[acMr, acMn, acMk, i]");
}

/* A literal zero Table body in Compile is A_NEW's zeroed buffer itself (no
 * store loop). */
/* An integer quotient beside a Real-TYPED but exact operand stays a Rational:
 * (i/j)/k is Times[i/j, 1/k], and 1/k was read as an inexact co-factor. */
static void test_exact_nested_quotient(void) {
    assert_eval_eq("Table[i/j/(i + j - 1), {i, 10}, {j, 10}] === "
                   "Outer[Function[{a, b}, a/(b (a + b - 1))], Range[10], Range[10]]", "True", 0);
    assert_eval_eq("Union[Head /@ Flatten[Table[2/i/j, {i, 3, 12}, {j, 5, 14}]]]", "{Rational}", 0);
    assert_eval_eq("enq[i_, j_] := i/j/(i + j - 1); Do[enq[2, 3], {2000}]; enq[2, 3]", "1/6", 0);
    assert_eval_eq("Union[Head /@ Flatten[Table[0.5 i/j, {i, 10}, {j, 10}]]]", "{Real}", 0);
}

static void test_compiled_zero_table(void) {
    Expr* e = parse_expression(
        "{Compile[{{n, _Integer}}, Module[{v = Table[0., {n}]}, Do[v[[i]] = i 0.5, {i, n}]; v]][6] === 0.5 Range[6], "
        "Compile[{{n, _Integer}}, Table[0, {i, n}, {j, 3}]][2] === {{0, 0, 0}, {0, 0, 0}}, "
        "Compile[{{n, _Integer}}, Table[0., {n}]][3] === {0., 0., 0.}}");
    Expr* r = evaluate(e);
    char* s2 = expr_to_string_fullform(r);
    ASSERT_MSG(strcmp(s2, "List[True, True, True]") == 0, "compiled zero Table: %s", s2);
    free(s2); expr_free(r); expr_free(e);
}

/* Issue #348: a body with a Real result built over array temporaries -- a Dot
 * of two vectors, written out or a user v[t] inlined to a List -- answered
 * NOTHING through the unboxed real entry point, which refuses any program that
 * is not all-Real (array registers).  Plot took every point to the
 * interpreter (and drew an empty curve before it had that fallback).  The
 * program must answer each point itself, bit-for-bit the interpreter's value. */
static void test_real_result_over_array_temps(void) {
    expr_free(evaluate(parse_expression("Clear[acV, acW]; acV[t_] = {Sin[t], 2 Cos[t]}; acW[t_] = {t, t^2, Exp[-t]};")));
    const char* bodies[] = {
        "{Sin[t], 2 Cos[t]} . {Sin[t], 2 Cos[t]}", "acV[t] . acV[t]", "Sqrt[acV[t] . acV[t]]",
        "{t, t^2} . {t, t^2}", "acW[t] . acW[t] + 1", "Total[{Sin[t], 2 Cos[t]}^2]",
    };
    Expr* ts = parse_expression("t");
    for (size_t i = 0; i < sizeof bodies / sizeof *bodies; i++) {
        Expr* b = parse_expression(bodies[i]);
        AutoCompiled* ac = autocompile_new(b, (const Expr* const*)&ts, 1);
        ASSERT_MSG(ac != NULL, "%s did not compile", bodies[i]);
        for (int k = 0; k <= 8; k++) {
            double x = 0.25 * k, y = 0, yc = 0;
            double _Complex z = 0;
            ASSERT_MSG(autocompiled_eval_real(ac, &x, &y), "%s declined at %g", bodies[i], x);
            ASSERT_MSG(autocompiled_eval_complex(ac, &x, &z) && cimag(z) == 0, "%s (complex entry) declined at %g", bodies[i], x);
            ASSERT_MSG(autocompiled_eval_real_sample(ac, &x, &yc) && yc == y, "%s (sample entry) at %g", bodies[i], x);
            Expr* bx = autocompiled_eval_boxed(ac, &x);
            ASSERT_MSG(bx && bx->type == EXPR_REAL && bx->data.real == y, "%s (boxed entry) at %g", bodies[i], x);
            expr_free(bx);
            /* the interpreter's value, bit for bit */
            char buf[256];
            snprintf(buf, sizeof buf, "Block[{t = N[%.17g]}, %s]", x, bodies[i]);
            Expr* r = evaluate(parse_expression(buf));
            ASSERT_MSG(r->type == EXPR_REAL && r->data.real == y && creal(z) == y,
                       "%s at %g: compiled %.17g, interpreter differs", bodies[i], x, y);
            expr_free(r);
        }
        autocompiled_free(ac);
        expr_free(b);
    }
    expr_free(ts);
    /* end to end: the curve is drawn, every point on it */
    assert_eval_eq("With[{p = Cases[Plot[acV[t] . acV[t], {t, 0, 2}], Line[q_] :> q, Infinity]}, "
                   "Length[p] == 1 && Length[p[[1]]] > 20 && "
                   "Max[Abs[(Sin[#[[1]]]^2 + 4 Cos[#[[1]]]^2) - #[[2]]] & /@ p[[1]]] < 10^-12]", "True", 0);
    assert_eval_eq("With[{p = Cases[Plot[Sqrt[acW[t] . acW[t]], {t, 0, 2}], Line[q_] :> q, Infinity]}, "
                   "Length[p] == 1 && Min[p[[1, All, 1]]] == 0. && Max[p[[1, All, 1]]] == 2.]", "True", 0);
    expr_free(evaluate(parse_expression("Clear[acV, acW]")));
}

/* While / For are rotated (B2b): the bottom test branches back with OP_JNZ,
 * one jump an iteration; answers unchanged, including zero-trip loops and
 * Break/Continue (Continue reaches the bottom test / For's step). */
static void test_rotated_while(void) {
    Expr* e = parse_expression(
        "acWc = Compile[{{cr, _Real}, {ci, _Real}}, Module[{zr = 0., zi = 0., k = 0, t = 0.}, "
        "While[zr zr + zi zi < 4. && k < 1000, t = zr zr - zi zi + cr; zi = 2. zr zi + ci; zr = t; k++]; k]]; "
        "acWz = Compile[{{n, _Integer}}, Module[{k = 0}, While[k < n, k++]; k]]; "
        "acWf = Compile[{{n, _Integer}}, Module[{s = 0}, For[j = 1, j <= n, j++, If[OddQ[j], Continue[]]; s += j]; s]]; "
        "{acWc[-0.5, 0.1], acWc[0.5, 0.5], acWz[0], acWz[5], acWf[0], acWf[10]}");
    Expr* r = evaluate(e);
    char* s2 = expr_to_string_fullform(r);
    ASSERT_MSG(strcmp(s2, "List[1000, 5, 0, 5, 0, 30]") == 0, "rotated While/For: %s", s2);
    free(s2); expr_free(r); expr_free(e);
    ac_run("Clear[acWc, acWz, acWf, j]");
}

/* A numloop loop stopped by a deadline leaves its variables part-way and ends
 * with the abort, as the interpreter (it bailed with nothing written, and the
 * interpreter's re-run aborted at once: s stayed 0). */
static void test_round3_interrupted_loops_keep_progress(void) {
    Expr* e = parse_expression("acTs = 0; acTr = TimeConstrained[Do[acTs += 1, {i, 10^11}], 0.3, TO]; "
                               "acTj = 0; acTk = 0.; TimeConstrained[For[acTj = 1, acTj < 10^11, acTj++, acTk += 0.5], 0.3]; "
                               "{acTr, acTs > 0, acTj > 1, acTk > 0}");
    Expr* r = evaluate(e);
    char* s = expr_to_string_fullform(r);
    ASSERT_MSG(strcmp(s, "List[TO, True, True, True]") == 0, "interrupted numloop loops: %s", s);
    free(s); expr_free(r); expr_free(e);
    ac_run("Clear[acTs, acTr, acTj, acTk]");
}

/* Asking whether a loop's body names a ruled built-in costs the body, not the
 * call graph under it: v0.7674 followed every definition six levels deep before
 * each Do/While/Map, 26 s of a 30 s Trager integral.  Six layers of functions,
 * each naming the next one 20 times, are 20^5 paths; 400 loops over the top one
 * took about half a minute.  (The If keeps the call itself from running.) */
static void test_ruled_builtin_check_is_linear(void) {
    ac_run("Unprotect[Sin]; Sin[acQq] = 0; Clear[acL0, acL1, acL2, acL3, acL4, acL5, acL6];"
           "acL6[x_] := x; Do[With[{f = Symbol[\"acL\" <> ToString[k]], g = Symbol[\"acL\" <> ToString[k + 1]]},"
           " With[{b = Table[g[j], {j, 20}]}, f[x_] := b]], {k, 0, 5}]");
    double t0 = mth_mono_seconds();
    ac_run("Do[Do[If[k < 0, acL0[k]], {k, 2}], {400}]");
    double t = mth_mono_seconds() - t0;
    ac_run("Sin[acQq] =.; Protect[Sin]; Clear[acL0, acL1, acL2, acL3, acL4, acL5, acL6]");
    ASSERT_MSG(t < 5.0, "400 trivial loops took %.1f s: the rule check walks the call graph", t);
}

int main(void) {
    symtab_init();
    core_init();

    TEST(test_ruled_builtin_check_is_linear);
    TEST(test_plot_parity);
    TEST(test_plot_fallback);
    TEST(test_plot_complex_excluded);
    TEST(test_real_result_over_array_temps);
    TEST(test_plot3d_parity);
    TEST(test_table_exact_untouched);
    TEST(test_global_array_reads);
    TEST(test_user_function_inlining);
    TEST(test_exact_quotient_rounded_at_once);
    TEST(test_loop_writeback);
    TEST(test_entry_points_compile);
    TEST(test_nonfinite_and_product_order_parity);
    TEST(test_table_real_parity);
    TEST(test_table_result_type_preserved);
    TEST(test_table_nested_folds_outer_var);
    TEST(test_table_inlines_compiled_callee);
    TEST(test_multiline_bodies_really_compile);   /* precondition: they DO compile */
    TEST(test_table_multiline_loop_body);
    TEST(test_table_inlines_multiline_callee);
    TEST(test_table_real_complex_fallback);
    TEST(test_list_thread_autocompiles);          /* precondition: threading DOES compile */
    TEST(test_list_thread_table_parity);
    TEST(test_nintegrate_parity);
    TEST(test_nintegrate_multidim);
    TEST(test_nintegrate_oscillatory);
    TEST(test_nintegrate_complex_fallback);
    TEST(test_nintegrate_uncompilable);
    TEST(test_bignum_rational_literal_compiles);
    TEST(test_findroot_parity);
    TEST(test_findroot_complex_and_inert);
    TEST(test_findroot_system);
    TEST(test_sampler_bodies_really_compile);   /* precondition: they DO compile */
    TEST(test_contourplot_parity);
    TEST(test_densityplot_parity);
    TEST(test_complexplot_parity);
    TEST(test_parametricplot_parity);
    TEST(test_parametricplot3d_parity);
    TEST(test_vectorplot_parity);
    TEST(test_streamplot_parity);
    TEST(test_nsum_parity);
    TEST(test_nsum_mpfr_untouched);

    TEST(test_sum_integer_parity);
    TEST(test_sum_real_iterator_parity);
    TEST(test_sum_complex_parity);
    TEST(test_sum_product_exactness);
    TEST(test_product_parity);
    TEST(test_sum_autocompile_switch);
    TEST(test_sum_inside_compile);
    TEST(test_table_array_row_no_leak);
    TEST(test_table_integer_iterator);
    TEST(test_autocompile_switch_covers_direct_callers);
    TEST(test_round3_findings);
    TEST(test_round3_interrupted_loops_keep_progress);
    TEST(test_loop_control_compiles);
    TEST(test_integer_table_bodies_compiled);
    TEST(test_complex_loop_state);
    TEST(test_multi_iterator_table_compiled);
    TEST(test_exact_nested_quotient);
    TEST(test_compiled_zero_table);
    TEST(test_rotated_while);
    TEST(test_array_rebinding_loops);

    printf("All auto-compile tests passed!\n");
    return 0;
}
