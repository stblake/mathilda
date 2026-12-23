/* test_recursion_limit_recovery.c -- what is evaluated after a $RecursionLimit
 * overflow, in the same top-level statement, evaluates normally.
 *
 * At the limit the overflowing call is returned in Hold[] and the frames of
 * the recursion unwind in a degraded mode (each stops after one more step and
 * fires no rule), so the siblings of a branching recursion are not explored
 * again.  That mode used to last until the top-level statement ended: after
 * Quiet[gg[1]] (gg[x_] := 1 + gg[x]), ReleaseHold[Hold[Sin[1.]]] stayed
 * Sin[1.], a FindRoot released from Hold was never called, and in a Do every
 * later iteration was affected.  The mode now ends when the recursion's root
 * frame returns, and the recursion's own heads stay switched off for the rest
 * of the statement instead (eval.c, "the recursion limit's unwind").
 *
 * Expected values: those the same expressions have in a statement with no
 * overflow.  (The reference, wolframscript 14.0, abandons the whole statement
 * at the limit -- TerminatedEvaluation["RecursionLimit"] -- so it has no
 * value for "after the overflow"; these are the values its earlier releases,
 * which went on evaluating, gave.) */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "expr.h"
#include "parse.h"
#include "eval.h"
#include "symtab.h"
#include "core.h"
#include "print.h"
#include "test_utils.h"

static int g_fail = 0, g_pass = 0;

static char* ev(const char* input) {
    char buf[4096];
    snprintf(buf, sizeof buf, "ToString[%s, InputForm]", input);
    struct Expr* p = parse_expression(buf);
    if (!p) { fprintf(stderr, "FAIL: does not parse: %s\n", input); exit(1); }
    struct Expr* r = evaluate(p);
    expr_free(p);
    char* s;
    if (r && r->type == EXPR_STRING) {
        size_t n = strlen(r->data.string);
        s = malloc(n + 1);
        memcpy(s, r->data.string, n + 1);
    } else {
        s = expr_to_string(r);
    }
    expr_free(r);
    return s;
}

static void run(const char* input) {
    struct Expr* p = parse_expression(input);
    if (!p) { fprintf(stderr, "FAIL: does not parse: %s\n", input); exit(1); }
    expr_free(evaluate(p));
    expr_free(p);
}

static void check(const char* input, const char* expected) {
    char* got = ev(input);
    if (strcmp(got, expected) != 0) {
        fprintf(stderr, "FAIL: %s\n  expected %s\n  got      %s\n", input, expected, got);
        g_fail++;
    } else {
        printf("PASS: %s -> %s\n", input, got);
        g_pass++;
    }
    free(got);
}

#define S1 "0.8414709848078965"

static void test_release_after_overflow(void) {
    run("gg[x_] := 1 + gg[x]; h = Hold[Sin[1.]]");
    /* The adversarial report's reproducer (adv3 finding 4). */
    check("(Quiet[gg[1]]; {ReleaseHold[h], h[[1]], ReleaseHold[h] + 0, Sin[1.]})",
          "{" S1 ", " S1 ", " S1 ", " S1 "}");
    check("(Quiet[gg[1]]; ReleaseHold[Hold[FindRoot[Cos[x] == x, {x, 1}]]])",
          "{x -> 0.7390851332151607}");
    /* A sibling argument, a user definition and an If branch after it. */
    check("{(Quiet[gg[1]]; 0), ReleaseHold[h]}", "{0, " S1 "}");
    run("sq[x_] := x^2");
    check("(Quiet[gg[1]]; sq[3])", "9");
    check("If[(Quiet[gg[1]]; True), ReleaseHold[h], 0]", S1);
    /* Every iteration of a loop, not only the first. */
    check("Reap[Do[(Quiet[gg[1]]; Sow[ReleaseHold[h]]), {3}]][[2, 1]]",
          "{" S1 ", " S1 ", " S1 "}");
    check("Table[(Quiet[gg[1]]; ReleaseHold[h] + i), {i, 2}]",
          "{1.8414709848078965, 2.8414709848078967}");
}

static void test_overflow_still_reported(void) {
    /* The overflow itself is unchanged: its message, Check's fallback, the
     * held call at the limit. */
    check("Check[gg[1], fallback]", "fallback");
    check("FreeQ[Quiet[gg[1]], Hold[gg[1]]]", "False");
    /* A new statement starts afresh: the limit is hit, and reported, again. */
    check("Check[gg[1], again]", "again");
    /* Within the statement the head that recursed stays switched off, so
     * nothing can go round the recursion a second time. */
    check("(Quiet[gg[1]]; gg[2])", "gg[2]");
    check("(Quiet[gg[1]]; Check[gg[1]; 1, caught])", "1");
    /* ... unless a Check contained the overflow: its fallback, and what
     * follows, run with every rule on. */
    check("(Check[gg[1], 0]; sq[4])", "16");
}

static void test_branching_recursion_stays_cheap(void) {
    /* The degraded unwind exists for these: each sibling would otherwise be
     * explored down to the limit again, and so would every unfired call left
     * in the partial result when it is evaluated later in the statement. */
    run("fb[n_] := fb[n - 1] + fb[n - 2]");
    check("TimeConstrained[(r = Quiet[fb[1]]; {Head[r], Head[r + 0], Head[Expand[r]]}), 60, timedout]",
          "{Plus, Plus, Plus}");
    run("mg[0] = 0; mg[1] = 1; mg[n_] := mg[n] = mg[n - 1] + mg[n - 2]");
    check("TimeConstrained[(Quiet[mg[700]]; ReleaseHold[h]), 60, timedout]", S1);
    /* Mutual recursion through two heads. */
    run("ma[x_] := 1 + mb[x]; mb[x_] := 1 + ma[x]");
    check("TimeConstrained[(Quiet[ma[1]]; ReleaseHold[h]), 60, timedout]", S1);
}

int main(void) {
    symtab_init();
    core_init();
    test_load_init_m();
    test_mute_messages();
    test_release_after_overflow();
    test_overflow_still_reported();
    test_branching_recursion_stays_cheap();
    if (g_fail) {
        fprintf(stderr, "recursion limit recovery: %d of %d checks FAILED\n", g_fail, g_fail + g_pass);
        return 1;
    }
    printf("All %d recursion-limit recovery checks passed.\n", g_pass);
    return 0;
}
