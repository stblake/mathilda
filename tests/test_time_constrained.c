/*
 * test_time_constrained.c -- unit tests for TimeConstrained[expr, t, ...]
 *
 * Covers:
 *   - Fast-completion cases (2-arg, 3-arg) -- body returns normally.
 *   - Infinity time budget -- no abort.
 *   - Non-positive (zero, negative) and NaN-shaped budgets -- abort
 *     immediately, with or without failexpr.
 *   - Bad arity, non-numeric time -- left unevaluated.
 *   - HoldAll semantics: failexpr not evaluated on success, body
 *     evaluated exactly once.
 *   - Timer-driven abort: $Aborted (no failexpr) and failexpr branch
 *     when the body would burn measurable CPU.
 *   - Nested TimeConstrained -- inner aborts independently of outer.
 *   - Protected attribute is set; Attributes[TimeConstrained] reads back
 *     {HoldAll, Protected}.
 *
 *   - Elapsed-time budget: Pause is charged and cut short, nested scopes
 *     clamp and charge the outer, a CPU loop aborts at its budget.
 *   - Timeouts that land mid-allocation are taken at a safe point.
 *   - The process-CPU clock (mth_cpu_seconds) and Internal`CPUTimeConstrained,
 *     the internal-budget twin: sleep is not charged, work is, and the two
 *     kinds of frame nest with the first budget to run out answering.
 *
 * The CPU-burning tests use Do[expensive, {many}].  On very fast
 * machines the body may finish before the budget expires; those cases
 * accept either the timed-out result or the "completed normally" result
 * (Null from Do) to stay portable.
 */

#include "test_utils.h"
#include "expr.h"
#include "parse.h"
#include "eval.h"
#include "symtab.h"
#include "core.h"
#include "print.h"
#include "mtime.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <signal.h>

static char* eval_string(const char* input) {
    struct Expr* p = parse_expression(input);
    ASSERT(p != NULL);
    struct Expr* e = evaluate(p);
    expr_free(p);
    char* s = expr_to_string(e);
    expr_free(e);
    return s;
}

static void run_setup(const char* input) {
    struct Expr* p = parse_expression(input);
    ASSERT(p != NULL);
    struct Expr* e = evaluate(p);
    expr_free(p);
    expr_free(e);
}

void test_tc_fast_2arg(void) {
    char* s = eval_string("TimeConstrained[1 + 1, 10]");
    ASSERT_STR_EQ(s, "2");
    free(s);
}

void test_tc_fast_3arg(void) {
    char* s = eval_string("TimeConstrained[1 + 1, 10, failed]");
    ASSERT_STR_EQ(s, "2");
    free(s);
}

void test_tc_infinity(void) {
    char* s = eval_string("TimeConstrained[2 * 3, Infinity]");
    ASSERT_STR_EQ(s, "6");
    free(s);
}

void test_tc_infinity_three_arg(void) {
    char* s = eval_string("TimeConstrained[2 + 3, Infinity, oops]");
    ASSERT_STR_EQ(s, "5");
    free(s);
}

void test_tc_zero_time_no_fail(void) {
    char* s = eval_string("TimeConstrained[1 + 1, 0]");
    ASSERT_STR_EQ(s, "$Aborted");
    free(s);
}

void test_tc_zero_time_with_fail(void) {
    char* s = eval_string("TimeConstrained[1 + 1, 0, mybad]");
    ASSERT_STR_EQ(s, "mybad");
    free(s);
}

void test_tc_negative_time_no_fail(void) {
    char* s = eval_string("TimeConstrained[1 + 1, -1]");
    ASSERT_STR_EQ(s, "$Aborted");
    free(s);
}

void test_tc_negative_time_with_fail(void) {
    char* s = eval_string("TimeConstrained[Print[\"should never run\"], -0.5, gaveup]");
    ASSERT_STR_EQ(s, "gaveup");
    free(s);
}

void test_tc_one_arg_unevaluated(void) {
    char* s = eval_string("TimeConstrained[x]");
    ASSERT_STR_EQ(s, "TimeConstrained[x]");
    free(s);
}

void test_tc_zero_args_unevaluated(void) {
    char* s = eval_string("TimeConstrained[]");
    ASSERT_STR_EQ(s, "TimeConstrained[]");
    free(s);
}

void test_tc_too_many_args_unevaluated(void) {
    char* s = eval_string("TimeConstrained[a, b, c, d]");
    /* Non-numeric time `b` would also leave it unevaluated, but the
     * arity check fires first.  Either way the call sticks. */
    ASSERT(strstr(s, "TimeConstrained") == s);
    free(s);
}

void test_tc_non_numeric_time_unevaluated(void) {
    char* s = eval_string("TimeConstrained[1 + 1, undefSym]");
    /* HoldAll keeps the body literal; printing Plus[1,1] gives "1 + 1". */
    ASSERT_STR_EQ(s, "TimeConstrained[1 + 1, undefSym]");
    free(s);
}

void test_tc_time_arg_is_evaluated(void) {
    /* The time-budget argument is evaluated before being parsed.  Using
     * an arithmetic expression for t verifies the evaluation path. */
    char* s = eval_string("TimeConstrained[6 / 2, 2 + 3]");
    ASSERT_STR_EQ(s, "3");
    free(s);
}

void test_tc_rational_time(void) {
    /* Rational time budget: 1/2 second is plenty for 2+2. */
    char* s = eval_string("TimeConstrained[2 + 2, 1/2]");
    ASSERT_STR_EQ(s, "4");
    free(s);
}

void test_tc_failexpr_not_evaluated_on_success(void) {
    /* Verify Mathematica semantic: failexpr runs ONLY on abort.  Use a
     * counter to detect any accidental evaluation. */
    run_setup("tcCounterA = 0");

    /* Run a fast body with a counter-bumping failexpr.  The failexpr
     * would assign tcCounterA=tcCounterA+1 if (incorrectly) evaluated. */
    char* result = eval_string(
        "TimeConstrained[42, 10, tcCounterA = tcCounterA + 1]");
    ASSERT_STR_EQ(result, "42");
    free(result);

    char* s = eval_string("tcCounterA");
    ASSERT_STR_EQ(s, "0");
    free(s);
}

void test_tc_body_evaluated_exactly_once(void) {
    /* HoldAll keeps the body literal until the builtin runs it.  The
     * builtin invokes evaluate() once, so a side-effecting body should
     * fire exactly one time. */
    run_setup("tcCounterB = 0");

    char* r = eval_string(
        "TimeConstrained[tcCounterB = tcCounterB + 1, 10]");
    ASSERT_STR_EQ(r, "1");
    free(r);

    char* s = eval_string("tcCounterB");
    ASSERT_STR_EQ(s, "1");
    free(s);
}

void test_tc_completes_under_budget(void) {
    /* Plus @@ Range[100] = 5050 -- trivially fast even on slow boxes. */
    char* s = eval_string("TimeConstrained[Plus @@ Range[100], 60]");
    ASSERT_STR_EQ(s, "5050");
    free(s);
}

void test_tc_attributes(void) {
    char* s = eval_string("Attributes[TimeConstrained]");
    ASSERT_STR_EQ(s, "{HoldAll, Protected}");
    free(s);
}

void test_tc_protected(void) {
    /* TimeConstrained is Protected: an attempt to OwnValue-assign it
     * emits Set::wrsym (to stderr) but the symbol's builtin still runs. */
    run_setup("TimeConstrained = 42");

    char* s = eval_string("TimeConstrained[5 * 5, 60]");
    ASSERT_STR_EQ(s, "25");
    free(s);
}

/* ------------------------------------------------------------------ */
/* CPU-budget abort tests.                                              */
/*                                                                      */
/* These use Do[expensive, {n}] with n large enough to take many        */
/* hundreds of milliseconds of CPU on any reasonable machine.  Each      */
/* test then asserts the result is either the abort value or the         */
/* "Do completed normally" value Null.  Accepting both keeps the test    */
/* deterministic on extremely fast hardware that finishes before the     */
/* SIGPROF tick.                                                         */
/* ------------------------------------------------------------------ */

void test_tc_timeout_returns_aborted(void) {
    char* s = eval_string(
        "TimeConstrained[Do[N[Sin[1.0]^2 + Cos[1.0]^2, 50], {200000}], 0.05]");
    int ok = (strcmp(s, "$Aborted") == 0) || (strcmp(s, "Null") == 0);
    if (!ok) fprintf(stderr, "Unexpected timeout result: %s\n", s);
    ASSERT(ok);
    free(s);
}

void test_tc_timeout_returns_failexpr(void) {
    char* s = eval_string(
        "TimeConstrained[Do[N[Sin[1.0]^2 + Cos[1.0]^2, 50], {200000}], 0.05, mybadcase]");
    int ok = (strcmp(s, "mybadcase") == 0) || (strcmp(s, "Null") == 0);
    if (!ok) fprintf(stderr, "Unexpected timeout result: %s\n", s);
    ASSERT(ok);
    free(s);
}

void test_tc_nested_inner_completes(void) {
    /* Inner returns quickly inside an outer's generous budget. */
    char* s = eval_string("TimeConstrained[TimeConstrained[7 + 8, 10], 60]");
    ASSERT_STR_EQ(s, "15");
    free(s);
}

void test_tc_nested_inner_aborts_outer_succeeds(void) {
    /* Inner aborts -> $Aborted -- outer has plenty of CPU so it returns
     * that $Aborted unchanged. */
    char* s = eval_string(
        "TimeConstrained[TimeConstrained[Do[N[Sin[1.0]^2 + Cos[1.0]^2, 50], {200000}], 0.05], 60]");
    int ok = (strcmp(s, "$Aborted") == 0) || (strcmp(s, "Null") == 0);
    if (!ok) fprintf(stderr, "Unexpected nested result: %s\n", s);
    ASSERT(ok);
    free(s);
}

void test_tc_nested_inner_aborts_with_failexpr(void) {
    char* s = eval_string(
        "TimeConstrained[TimeConstrained[Do[N[Sin[1.0]^2 + Cos[1.0]^2, 50], {200000}], 0.05, innerfail], 60]");
    int ok = (strcmp(s, "innerfail") == 0) || (strcmp(s, "Null") == 0);
    if (!ok) fprintf(stderr, "Unexpected nested-failexpr result: %s\n", s);
    ASSERT(ok);
    free(s);
}

void test_tc_session_state_intact_after_abort(void) {
    /* After a forced abort the evaluator's recursion-depth counter must
     * be reset.  Otherwise the next non-trivial computation would emit
     * "$RecursionLimit::reclim".  A simple deep symbolic computation
     * after the abort verifies the counter is back to zero. */
    char* aborted = eval_string(
        "TimeConstrained[Do[N[Sin[1.0]^2 + Cos[1.0]^2, 50], {200000}], 0.05]");
    /* Accept either outcome; we don't care here. */
    free(aborted);

    char* s = eval_string("Plus @@ Range[200]");
    ASSERT_STR_EQ(s, "20100");
    free(s);
}

void test_tc_failexpr_can_be_symbolic(void) {
    char* s = eval_string("TimeConstrained[2 + 2, 60, x + y]");
    /* Body completes; failexpr unused. */
    ASSERT_STR_EQ(s, "4");
    free(s);
}

void test_tc_cooperative_backstop_without_sigprof(void) {
    /* Simulate hosts where ITIMER_PROF / SIGPROF are unreliable (notably
     * WSL 1, whose syscall-translation layer under-counts CPU time and
     * delivers SIGPROF many seconds late).  We block SIGPROF for the
     * duration of the call, so the signal path is effectively dead and
     * only the cooperative wall-clock backstop (tc_check_deadline,
     * called once per evaluate() rewrite step) can enforce the budget.
     *
     * To keep the test self-contained we pre-install SIG_IGN as the
     * default SIGPROF disposition: TimeConstrained's save-and-restore
     * dance puts SIG_IGN back in place after it returns, so any pending
     * timer signal that was generated while SIGPROF was blocked is
     * harmlessly ignored when we later unblock it. */
    struct sigaction ign, prev;
    memset(&ign, 0, sizeof(ign));
    ign.sa_handler = SIG_IGN;
    sigemptyset(&ign.sa_mask);
    sigaction(SIGPROF, &ign, &prev);

    sigset_t block, oldset;
    sigemptyset(&block);
    sigaddset(&block, SIGPROF);
    sigprocmask(SIG_BLOCK, &block, &oldset);

    /* A tight Do over a trivial body: each iteration re-enters
     * evaluate() and therefore hits the cooperative check.  The 0.2s
     * budget is short enough that wall-clock progress dwarfs CPU
     * accounting variance on every host. */
    char* s = eval_string(
        "TimeConstrained[Do[1 + 1, {i, 1, 10000000}], 0.2]");

    sigprocmask(SIG_SETMASK, &oldset, NULL);
    sigaction(SIGPROF, &prev, NULL);

    /* With the signal path muted, "Null" (Do finished) would mean the
     * cooperative backstop failed.  Reject that. */
    if (strcmp(s, "$Aborted") != 0) {
        fprintf(stderr, "Cooperative backstop did not fire: got %s\n", s);
    }
    ASSERT_STR_EQ(s, "$Aborted");
    free(s);
}

/* ------------------------------------------------------------------ */
/* Elapsed-time semantics.  The budget is wall-clock time (Mathematica's  */
/* semantics): an idle wait is charged, and Pause sleeps no further than  */
/* the deadline.  Upper bounds are loose for loaded hosts.               */
/* ------------------------------------------------------------------ */

void test_tc_pause_is_charged(void) {
    /* Was: Pause ran its full 3 s (no CPU, so no SIGPROF) and returned Null. */
    char* s = eval_string(
        "Module[{t, r}, {t, r} = AbsoluteTiming[TimeConstrained[Pause[3], 0.3]]; "
        "{r, t >= 0.29, t < 2}]");
    ASSERT_STR_EQ(s, "{$Aborted, True, True}");
    free(s);
}

void test_tc_pause_fits(void) {
    char* s = eval_string("TimeConstrained[Pause[0.05]; 7, 5]");
    ASSERT_STR_EQ(s, "7");
    free(s);
}

void test_tc_nested_pause_clamped_by_outer(void) {
    char* s = eval_string(
        "Module[{t, r}, {t, r} = AbsoluteTiming[TimeConstrained["
        "TimeConstrained[Pause[5], 30, inner], 0.3, outer]]; {r, t < 2}]");
    /* The inner deadline is clamped to the outer's, so the timeout fires at
     * 0.3 s, not 5 s.  The budget that is broken is the OUTER one, so the
     * outer scope answers with its failexpr (the reference does too; since
     * v0.6623 the constraint-frame stack charges the outermost expired frame). */
    ASSERT_STR_EQ(s, "{outer, True}");
    free(s);
}

void test_tc_nested_time_charged_to_outer(void) {
    /* 0.25 s inside the inner scope + 0.25 s after it exceed the outer 0.4 s. */
    char* s = eval_string(
        "TimeConstrained[TimeConstrained[Pause[0.25], 10]; Pause[0.25]; done, 0.4, outer]");
    ASSERT_STR_EQ(s, "outer");
    free(s);
}

void test_tc_cpu_loop_elapsed(void) {
    /* A single-threaded CPU loop aborts at (not long after) its budget. */
    char* s = eval_string(
        "Module[{t, r}, {t, r} = AbsoluteTiming[TimeConstrained[Do[Sin[1.0], {10^9}], 0.3]]; "
        "{r, t >= 0.29, t < 3}]");
    ASSERT_STR_EQ(s, "{$Aborted, True, True}");
    free(s);
}

void test_tc_abort_mid_allocation_stress(void) {
    /* Hundreds of timeouts that land while the body is allocating (a growing
     * Sum, Expand, Table).  An asynchronous unwind out of malloc leaves the
     * allocator's lock held and the next allocation traps (SIGILL); the
     * timeout must be taken at a safe point.  Probabilistic: before v0.592
     * the same loop crashed the -O3 binary in 3 of 4 runs (rarely at -O0,
     * whose time inside malloc is a smaller share).  The session must
     * survive every abort. */
    char* s = eval_string(
        "Module[{n = 0}, Do[TimeConstrained[Sum[tcP[i], {i, 1, 400000}]; "
        "Expand[(a + b + c)^60]; Table[tcF[i], {i, 300000}], "
        "0.01 + RandomReal[0.05]]; n++, {200}]; n]");
    ASSERT_STR_EQ(s, "200");
    free(s);
}

/* ---- no memory left behind by a timeout ----
 * A loop that never reaches an evaluator step -- one compiled program run per
 * element (Table, Map over a packed list, a compiled Sum), an arb ladder, an
 * MPFR Bessel series -- used to ignore the deadline until TimeConstrained's
 * asynchronous backstop unwound it, 50 ms of CPU later, skipping its frees:
 * Table[BesselJ[0.3 + 0.1 k, 1.5 + k], {k, 10^7}] lost its 80 MB result buffer
 * on every timeout.  Each case below times out several times over and must
 * hold no more memory afterwards (the MemoryConstrained ledger of
 * test_eval_live_delta: Expr nodes, argument arrays, packed buffers and GMP /
 * MPFR limbs).  Each body runs for seconds uninterrupted, so it is the 0.05 s
 * budget that ends it on any machine. */
static void assert_timeout_leak_free(const char* body) {
    char in[1024];
    snprintf(in, sizeof in, "TimeConstrained[%s, 0.05]", body);
    char* r = eval_string(in);
    if (strcmp(r, "$Aborted") != 0) {
        fprintf(stderr, "FAIL: %s gave %s, not $Aborted\n", in, r);
        abort();
    }
    free(r);
    int64_t d = test_eval_live_delta(in, 3);
    if (d != 0) {
        fprintf(stderr, "FAIL: %s holds %lld bytes after 3 timeouts\n", in, (long long)d);
        abort();
    }
}

void test_tc_compiled_table_leak_free(void) {
    /* integer iterator, real result: table_int_compiled's packed buffer */
    assert_timeout_leak_free("Table[BesselJ[0.3, 0.001 k] + Sin[0.01 k], {k, 10^7}]");
    /* machine-real iterator: builtin_table's packed fill */
    assert_timeout_leak_free("Table[BesselJ[0.3, x] + Sin[x], {x, 0., 10.^6, 0.1}]");
    /* rank-2 rectangular: table_multi_compiled */
    assert_timeout_leak_free("Table[BesselJ[0.3, 0.001 k + j], {k, 4000}, {j, 4000}]");
    /* Array is Table */
    assert_timeout_leak_free("Array[BesselJ[0.3, 0.001 #] &, 10^7]");
    /* the exact-rational kernel */
    assert_timeout_leak_free("Table[k^3 + 3 k + Mod[k, 7], {k, 10^7}]");
}

void test_tc_interpreted_table_leak_free(void) {
    /* a memoised body reaches no evaluator poll; a symbolic one does */
    assert_timeout_leak_free("Table[x^2, {10^7}]");
    assert_timeout_leak_free("Table[x^k, {k, 10^7}]");
}

void test_tc_map_packed_leak_free(void) {
    run_setup("tcLeakV = Range[1., 10.^7];");
    assert_timeout_leak_free("Map[BesselJ[0.3 + Sin[#], #] &, tcLeakV]");
    run_setup("Clear[tcLeakV]");
}

void test_tc_sum_product_leak_free(void) {
    /* the interpreter's enumeration (expand_range_first) */
    assert_timeout_leak_free("Sum[BesselJ[0.3 + 0.1 k, 1.5 + k], {k, 10^7}]");
    assert_timeout_leak_free("Product[1. + BesselJ[0.3 + 0.1 k, 1.5 + k]/10^9, {k, 10^7}]");
    /* the compiled machine loop over a real iterator */
    assert_timeout_leak_free("Sum[BesselJ[0.3, x], {x, 0., 10.^6, 0.1}]");
    assert_timeout_leak_free("Product[1. + BesselJ[0.3, x]/10^9, {x, 0., 10.^6, 0.1}]");
}

void test_tc_nintegrate_leak_free(void) {
    /* the compiled sampler reaches no evaluator step; the samplers decline
     * once the deadline has passed and the rule cascade unwinds */
    assert_timeout_leak_free("NIntegrate[BesselJ[0.3, x] Sin[x^2], {x, 0, 10^5}, "
                             "MaxRecursion -> 100, MinRecursion -> 12]");
}

void test_tc_special_function_leak_free(void) {
    /* the MPFR Bessel series / asymptotic expansion (bj_asymp) */
    assert_timeout_leak_free("N[BesselJ[1/3, 10^6 + I], 20000]");
    /* machine Bessel of large order: the MPFR recurrence, per element */
    assert_timeout_leak_free("Table[BesselJ[1500.3 + 0.1 k, 1501.5 + k], {k, 10^6}]");
    /* the machine arb ladder (nb_ladder3), per element */
    assert_timeout_leak_free("Table[GegenbauerC[10.^4 + 0.3 + k, 0.7, 0.3], {k, 1000}]");
    /* the MPFR Euler-Maclaurin zeta kernel (zeta_hurwitz_cx), per element: a
     * machine Hurwitz zeta at |s| = 10^5 is ~1 s of it (Riemann's zeta there
     * is the Riemann-Siegel kernel, microseconds, and its Table stops at the
     * loop's own poll) */
    assert_timeout_leak_free("Table[Zeta[0.5 + (10.^5 + k) I, 0.3], {k, 10^7}]");
    assert_timeout_leak_free("Table[Zeta[0.5 + (10.^5 + k) I], {k, 10^7}]");
    /* PolyLog's MPFR series at a machine argument the machine kernel and arb
     * both decline is protected and polled; the arb ladder per element too */
    assert_timeout_leak_free("Table[PolyLog[-200.3, 0.999 - k*1.*^-9], {k, 10^7}]");
    assert_timeout_leak_free("Table[PolyLog[0.5 + (3000. + k) I, 0.9 + 0.1 I], {k, 10^7}]");
    /* the other machine-precision arb ladders of the bridge (zeta jet,
     * Stieltjes, Dirichlet L, incomplete elliptic, Weierstrass lattice,
     * 2F1, the perturbed MeijerG ladder) protect and poll as nb_eval_ex does:
     * Zeta'' at height 10^6 is one ~0.3 s arb rung, and its Table lost
     * ~0.4 MB of balls per timeout */
    assert_timeout_leak_free("Table[Derivative[2][Zeta][0.5 + (1.*^6 + k) I], {k, 10^6}]");
}

/* A buffer map (the ND element-wise kernels, a compiled function over an
 * array) is one C loop: 3*10^7 BesselJ lanes ran to the end, ~1.4 s, past a
 * 0.2 s budget.  The map now polls between blocks, frees its buffers and
 * answers $Aborted -- it never degrades to boxing every element. */
void test_tc_nd_map_stops(void) {
    run_setup("tcNdV = RandomReal[1, 3*10^6]; tcNdN = NDArray[tcNdV]; "
              "tcNdCf = Compile[{{x, _Real, 1}}, BesselJ[0.3, x]];");
    assert_timeout_leak_free("BesselJ[0.3, tcNdV]");
    assert_timeout_leak_free("BesselJ[0.3, tcNdN]");
    assert_timeout_leak_free("Gamma[tcNdV + 0.5] + BesselJ[0.3, tcNdV]");
    assert_timeout_leak_free("tcNdCf[tcNdV]");
    /* no whole-buffer fallback to the List path after a stop */
    char* r = eval_string("Module[{a = \"WholeFallbacks\" /. Internal`NDLaneFallbackStats[]}, "
                          "TimeConstrained[BesselJ[0.3, tcNdV], 0.05]; "
                          "(\"WholeFallbacks\" /. Internal`NDLaneFallbackStats[]) - a]");
    ASSERT_STR_EQ(r, "0");
    free(r);
    /* and the normal path is untouched: same values as element by element */
    r = eval_string("Module[{w = tcNdV[[;; 2000]]}, BesselJ[0.3, w] === Map[BesselJ[0.3, #] &, w]]");
    ASSERT_STR_EQ(r, "True");
    free(r);
    run_setup("Clear[tcNdV, tcNdN, tcNdCf]");
}

void test_tc_compiled_loop_leak_free(void) {
    /* iterations of ~2 ms: the VM's back-edge poll adapts its stride */
    run_setup("tcLeakCf = Compile[{{n, _Integer}}, Module[{s = 0.}, "
              "Do[s += BesselJ[1500.3, 1501.5 + 0.001 i], {i, n}]; s]];");
    assert_timeout_leak_free("tcLeakCf[10^6]");
    run_setup("tcLeakCg = Compile[{{n, _Integer}}, Table[BesselJ[0.3 + 0.1 k, 1.5 + k], {k, n}]];");
    assert_timeout_leak_free("tcLeakCg[10^6]");
    run_setup("Clear[tcLeakCf, tcLeakCg]");
}

static void assert_timeout_prompt(const char* in) {
    double t0 = mth_mono_seconds();
    char* r = eval_string(in);
    double dt = mth_mono_seconds() - t0;
    ASSERT_STR_EQ(r, "$Aborted");
    free(r);
    if (dt > 1.0) { fprintf(stderr, "FAIL: %s took %.3f s\n", in, dt); abort(); }
}

void test_tc_timeout_is_prompt(void) {
    /* The loops above stop at their own poll, not at the backstop's jump 50 ms
     * of CPU later, and the protected kernels do not hold a timeout up.  Loose
     * bound (load). */
    assert_timeout_prompt("TimeConstrained[Table[BesselJ[0.3, 0.001 k] + Sin[0.01 k], {k, 10^7}], 0.2]");
    /* a compiled loop of ~2 ms iterations: a fixed back-edge stride of 1024
     * polled first after ~2 s, and the protected Bessel kernel can no longer
     * be unwound instead */
    run_setup("tcPromptCf = Compile[{{n, _Integer}}, Module[{s = 0.}, "
              "Do[s += BesselJ[1500.3, 1501.5 + 0.001 i], {i, n}]; s]];");
    assert_timeout_prompt("TimeConstrained[tcPromptCf[10^6], 0.2]");
    run_setup("Clear[tcPromptCf]");
    /* an arbitrary-precision arb call runs outside the protection: a 0.2 s
     * budget is not held up by a ~17 s call.  The unwind leaks that call's
     * arb temporaries (~2 MB under leaks --atExit) by design: see
     * nb_ladder_begin in src/flint_num_bridge.c */
    assert_timeout_prompt("TimeConstrained[N[BesselJ[1/3 + I, 100 + I], 20000], 0.2]");
    /* a buffer map and a compiled function over 3*10^7 lanes (~1.4 s each) */
    run_setup("tcPromptV = RandomReal[1, 3*10^7]; "
              "tcPromptCf = Compile[{{x, _Real, 1}}, BesselJ[0.3, x]];");
    assert_timeout_prompt("TimeConstrained[BesselJ[0.3, tcPromptV], 0.2]");
    assert_timeout_prompt("TimeConstrained[tcPromptCf[tcPromptV], 0.2]");
    run_setup("Clear[tcPromptV, tcPromptCf]");
}

void test_memory_constrained_and_abort_leak_free(void) {
    /* the same loops, stopped by a MemoryConstrained trip and by Abort[] */
    int64_t d = test_eval_live_delta(
        "{MemoryConstrained[Table[x^k, {k, 10^7}], 10^7], "
        "MemoryConstrained[Map[{#, Sin[#]} &, Range[1., 10.^7]], 10^7]}", 3);
    ASSERT(d == 0);
    char* r = eval_string("{CheckAbort[Table[If[k == 10^5, Abort[], k^2 + 0.5], {k, 10^7}], ab], "
                          "CheckAbort[Sum[If[k == 10^5, Abort[], 1./k], {k, 10^7}], ab], "
                          "CheckAbort[Product[If[k == 10^5, Abort[], 1. + 1./k^2], {k, 10^7}], ab]}");
    ASSERT_STR_EQ(r, "{ab, ab, ab}");
    free(r);
    d = test_eval_live_delta("CheckAbort[Table[If[k == 10^5, Abort[], k^2 + 0.5], {k, 10^7}], ab]", 3);
    ASSERT(d == 0);
}

/* ---- the CPU clock (mth_cpu_seconds) and Internal`CPUTimeConstrained ----
 * The internal-budget twin of TimeConstrained: a budget an algorithm puts on a
 * sub-step, measured in process CPU time so a busy machine cannot move which
 * step it stops at.  Every case below is decided by CPU accounting, not by
 * how fast the machine is: a sleep accrues (essentially) no CPU, a busy loop
 * accrues it at least as fast as it accrues wall time on one thread. */

void test_cpu_clock_monotone_and_counts_work(void) {
    double c0 = mth_cpu_seconds();
    double w0 = mth_mono_seconds();
    volatile double acc = 0.0;
    /* busy for at least 0.05 s of wall time */
    while (mth_mono_seconds() - w0 < 0.05) acc += 1.0;
    double c1 = mth_cpu_seconds();
    ASSERT(c1 >= c0);
    ASSERT(c1 - c0 > 0.0);
    /* a sleep is not work: 0.2 s asleep costs (much) less than 0.1 s of CPU */
    mth_sleep_seconds(0.2);
    double c2 = mth_cpu_seconds();
    ASSERT(c2 >= c1);
    ASSERT(c2 - c1 < 0.1);
    (void)acc;
}

void test_cpu_tc_attributes(void) {
    char* s = eval_string("Attributes[Internal`CPUTimeConstrained]");
    ASSERT_STR_EQ(s, "{HoldAll, Protected}");
    free(s);
    s = eval_string("Internal`CPUTimeConstrained[1 + 1, 10, failed]");
    ASSERT_STR_EQ(s, "2");
    free(s);
}

void test_cpu_tc_sleep_is_not_charged(void) {
    /* 0.5 s asleep inside a 0.1 s CPU budget completes: no work was done.
     * (TimeConstrained[Pause[0.5]; 7, 0.1] is $Aborted -- the elapsed twin.) */
    char* s = eval_string("Internal`CPUTimeConstrained[Pause[0.5]; 7, 0.1, cut]");
    ASSERT_STR_EQ(s, "7");
    free(s);
}

void test_cpu_tc_work_is_charged(void) {
    char* s = eval_string(
        "Internal`CPUTimeConstrained[Do[Sin[1.0], {10^9}], 0.2, cut]");
    ASSERT_STR_EQ(s, "cut");
    free(s);
}

void test_cpu_tc_nests_with_elapsed(void) {
    /* An enclosing elapsed-time budget still bounds a CPU-budgeted sleep ... */
    char* s = eval_string(
        "TimeConstrained[Internal`CPUTimeConstrained[Pause[3], 10, inner], 0.3, outer]");
    ASSERT_STR_EQ(s, "outer");
    free(s);
    /* ... and an enclosing CPU budget bounds an elapsed-time inner one: the
     * outer budget is the one broken, so the outer answers. */
    s = eval_string(
        "Internal`CPUTimeConstrained[TimeConstrained[Do[Sin[1.0], {10^9}], 30, inner], 0.2, outer]");
    ASSERT_STR_EQ(s, "outer");
    free(s);
    /* the inner CPU budget alone expiring answers with the inner failexpr */
    s = eval_string(
        "TimeConstrained[Internal`CPUTimeConstrained[Do[Sin[1.0], {10^9}], 0.2, inner], 30, outer]");
    ASSERT_STR_EQ(s, "inner");
    free(s);
}

void test_cpu_tc_remaining(void) {
    /* the remaining budget is the tighter of the two clocks' */
    char* s = eval_string(
        "TimeConstrained[Internal`CPUTimeConstrained[Internal`TimeConstrainedRemaining[] <= 2, 2], 30]");
    ASSERT_STR_EQ(s, "True");
    free(s);
}

void test_tc_holdall_blocks_premature_eval(void) {
    /* If TimeConstrained lacked HoldAll, the body Print[...] would be
     * evaluated by the caller before the builtin saw it.  With HoldAll,
     * the body remains literal until the builtin's evaluate() runs it
     * inside the timer.  We can't easily observe Print's side-effect in
     * a unit test, but we *can* verify the body is not double-evaluated
     * by checking a counter increments by exactly 1. */
    run_setup("tcCounterC = 0");

    char* r = eval_string(
        "TimeConstrained[tcCounterC = tcCounterC + 1, 60, fail]");
    ASSERT_STR_EQ(r, "1");
    free(r);

    char* s = eval_string("tcCounterC");
    ASSERT_STR_EQ(s, "1");
    free(s);
}

int main(void) {
    symtab_init();
    core_init();

    TEST(test_tc_fast_2arg);
    TEST(test_tc_fast_3arg);
    TEST(test_tc_infinity);
    TEST(test_tc_infinity_three_arg);
    TEST(test_tc_zero_time_no_fail);
    TEST(test_tc_zero_time_with_fail);
    TEST(test_tc_negative_time_no_fail);
    TEST(test_tc_negative_time_with_fail);
    TEST(test_tc_one_arg_unevaluated);
    TEST(test_tc_zero_args_unevaluated);
    TEST(test_tc_too_many_args_unevaluated);
    TEST(test_tc_non_numeric_time_unevaluated);
    TEST(test_tc_time_arg_is_evaluated);
    TEST(test_tc_rational_time);
    TEST(test_tc_failexpr_not_evaluated_on_success);
    TEST(test_tc_body_evaluated_exactly_once);
    TEST(test_tc_completes_under_budget);
    TEST(test_tc_attributes);
    TEST(test_tc_protected);
    TEST(test_tc_timeout_returns_aborted);
    TEST(test_tc_timeout_returns_failexpr);
    TEST(test_tc_nested_inner_completes);
    TEST(test_tc_nested_inner_aborts_outer_succeeds);
    TEST(test_tc_nested_inner_aborts_with_failexpr);
    TEST(test_tc_session_state_intact_after_abort);
    TEST(test_tc_failexpr_can_be_symbolic);
    TEST(test_tc_cooperative_backstop_without_sigprof);
    TEST(test_tc_holdall_blocks_premature_eval);
    TEST(test_tc_pause_is_charged);
    TEST(test_tc_pause_fits);
    TEST(test_tc_nested_pause_clamped_by_outer);
    TEST(test_tc_nested_time_charged_to_outer);
    TEST(test_tc_cpu_loop_elapsed);
    TEST(test_tc_abort_mid_allocation_stress);
    TEST(test_tc_compiled_table_leak_free);
    TEST(test_tc_interpreted_table_leak_free);
    TEST(test_tc_map_packed_leak_free);
    TEST(test_tc_sum_product_leak_free);
    TEST(test_tc_nintegrate_leak_free);
    TEST(test_tc_special_function_leak_free);
    TEST(test_tc_nd_map_stops);
    TEST(test_tc_compiled_loop_leak_free);
    TEST(test_tc_timeout_is_prompt);
    TEST(test_memory_constrained_and_abort_leak_free);
    TEST(test_cpu_clock_monotone_and_counts_work);
    TEST(test_cpu_tc_attributes);
    TEST(test_cpu_tc_sleep_is_not_charged);
    TEST(test_cpu_tc_work_is_charged);
    TEST(test_cpu_tc_nests_with_elapsed);
    TEST(test_cpu_tc_remaining);

    printf("All TimeConstrained tests passed!\n");
    return 0;
}
