/* test_eval_timestamps.c -- M3 phase-3 (eval timestamps) tests.
 *
 * Phase-3 invariants:
 *   - A freshly-constructed Expr has last_evaluated_at == 0 and the
 *     global eval_clock starts at 1, so first-time evaluation never
 *     hits the cache.
 *   - After evaluate() reaches fixed point, the result's
 *     last_evaluated_at equals eval_clock_get(); a subsequent
 *     evaluate(result) returns immediately (semantic equality, no
 *     re-walk) as long as the clock is unchanged.
 *   - Symbol-table mutations bump the clock and invalidate every
 *     cached evaluation: Set, SetDelayed, Clear, SetAttributes,
 *     ClearAttributes.
 *   - Pure builtin calls (no symtab change) leave the clock alone.
 *   - The timestamp is benign metadata: expr_eq / expr_hash ignore it.
 */

#include "core.h"
#include "message.h"
#include "expr.h"
#include "symtab.h"
#include "eval.h"
#include "parse.h"
#include "print.h"
#include "test_utils.h"
#include <stdbool.h>
#include <stdio.h>
#include <string.h>
#include <stdlib.h>

/* Re-declare here because test_utils.h does not pull in eval.h. */
extern uint64_t eval_clock_get(void);

/* ------------------------------------------------------------------ */
/* 1. Clock starts non-zero and is monotonically increasing.          */
/* ------------------------------------------------------------------ */

static void test_clock_starts_nonzero_and_monotonic(void) {
    uint64_t c0 = eval_clock_get();
    ASSERT(c0 >= 1);

    /* A pure evaluation should NOT advance the clock. */
    Expr* e = parse_expression("1+2");
    Expr* r = evaluate(e);
    expr_free(e);
    expr_free(r);
    ASSERT(eval_clock_get() == c0);

    /* A Set must advance the clock. */
    Expr* a = parse_expression("zclkA = 5");
    Expr* ar = evaluate(a);
    expr_free(a); expr_free(ar);
    uint64_t c1 = eval_clock_get();
    ASSERT(c1 > c0);

    /* Another Set must advance again. */
    Expr* b = parse_expression("zclkB = 7");
    Expr* br = evaluate(b);
    expr_free(b); expr_free(br);
    ASSERT(eval_clock_get() > c1);

    /* Clean up. */
    Expr* clr = parse_expression("Clear[zclkA, zclkB]");
    expr_free(evaluate(clr));
    expr_free(clr);
}

/* ------------------------------------------------------------------ */
/* 2. Fresh expression has last_evaluated_at == 0.                     */
/* ------------------------------------------------------------------ */

static void test_fresh_expr_has_zero_timestamp(void) {
    Expr* a = expr_new_integer(42);
    ASSERT(a->last_evaluated_at == 0);
    expr_free(a);

    Expr* s = expr_new_symbol("ZZZ");
    ASSERT(s->last_evaluated_at == 0);
    expr_free(s);

    Expr* args[2] = { expr_new_integer(2), expr_new_integer(3) };
    Expr* f = expr_new_function(expr_new_symbol("Plus"), args, 2);
    ASSERT(f->last_evaluated_at == 0);
    expr_free(f);

    Expr* p = parse_expression("Sin[Pi/4] + Cos[x]");
    ASSERT(p->last_evaluated_at == 0);
    expr_free(p);
}

/* ------------------------------------------------------------------ */
/* 3. Result of evaluate() is stamped with current clock.              */
/* ------------------------------------------------------------------ */

static void test_evaluate_stamps_result(void) {
    Expr* p = parse_expression("Sin[Pi/4]");
    Expr* r = evaluate(p);
    expr_free(p);

    uint64_t clk = eval_clock_get();
    ASSERT(eval_node_stamp(r) == clk);   /* the field also carries the GROUND/INERT flags */

    expr_free(r);
}

/* ------------------------------------------------------------------ */
/* 4. Re-evaluation of an already-stamped FUNCTION early-exits.        */
/*    Verified semantically: the result is structurally identical.    */
/* ------------------------------------------------------------------ */

static void test_reevaluate_same_clock_is_identity(void) {
    Expr* p = parse_expression("D[Sin[x]^2 + Cos[x]^2, x]");
    Expr* r1 = evaluate(p);
    expr_free(p);

    /* r1 is a FUNCTION (or possibly an atom if simplification reduced
     * to 0). Whatever it is, evaluating it again under the same clock
     * must yield a structurally-identical value. */
    uint64_t clk_before = eval_clock_get();
    Expr* r2 = evaluate(r1);
    uint64_t clk_after = eval_clock_get();

    ASSERT(clk_after == clk_before);   /* no symtab mutation */
    ASSERT(expr_eq(r1, r2));
    /* If r1 was a FUNCTION, the early-exit must have fired -- in which
     * case r2 is the SAME node as r1 (refcount-shared). Atoms also
     * share identity through expr_copy, so r2 == r1 should hold. */
    ASSERT(r1 == r2);

    expr_free(r1);
    expr_free(r2);
}

/* ------------------------------------------------------------------ */
/* 5. Set bumps the clock and invalidates the cache.                   */
/* ------------------------------------------------------------------ */

static void test_set_invalidates(void) {
    /* Make sure the symbol starts unbound. */
    Expr* clr0 = parse_expression("Clear[zclkX]");
    expr_free(evaluate(clr0));
    expr_free(clr0);

    /* Evaluate f[zclkX] once with zclkX symbolic. */
    Expr* p1 = parse_expression("Hold[zclkX + 1]");
    Expr* r1 = evaluate(p1);
    expr_free(p1);
    char* s1 = expr_to_string(r1);
    /* Without a value, this should remain Hold[zclkX + 1]. */
    ASSERT(strstr(s1, "zclkX") != NULL);
    free(s1);

    uint64_t clk_pre = eval_clock_get();

    /* Now assign a value -- this must bump the clock. */
    Expr* set_p = parse_expression("zclkX = 99");
    expr_free(evaluate(set_p));
    expr_free(set_p);

    ASSERT(eval_clock_get() > clk_pre);

    /* If we re-evaluate r1 (which still has the OLD timestamp), the
     * cache must NOT fire (because the clock has bumped), and the
     * new evaluation under the new symbol-table state must reflect
     * the assignment. We use ReleaseHold to force the held subexpr
     * to evaluate, picking up zclkX = 99. */
    Expr* p2 = parse_expression("ReleaseHold[Hold[zclkX + 1]]");
    Expr* r2 = evaluate(p2);
    expr_free(p2);
    char* s2 = expr_to_string(r2);
    ASSERT(strcmp(s2, "100") == 0);
    free(s2);

    expr_free(r1);
    expr_free(r2);

    Expr* clr = parse_expression("Clear[zclkX]");
    expr_free(evaluate(clr));
    expr_free(clr);
}

/* ------------------------------------------------------------------ */
/* 6. Cached evaluation reflects the up-to-date symtab after Set.      */
/* ------------------------------------------------------------------ */

static void test_set_then_eval_returns_new_value(void) {
    Expr* clr0 = parse_expression("Clear[zclkY]");
    expr_free(evaluate(clr0));
    expr_free(clr0);

    /* First lookup: zclkY is unbound, symbol stays as itself. */
    Expr* p1 = parse_expression("zclkY");
    Expr* r1 = evaluate(p1);
    char* s1 = expr_to_string(r1);
    ASSERT(strcmp(s1, "zclkY") == 0);
    free(s1);
    expr_free(r1);
    expr_free(p1);

    /* Bind it. */
    Expr* sp = parse_expression("zclkY = 13");
    expr_free(evaluate(sp));
    expr_free(sp);

    /* Re-lookup must produce 13, not stale "zclkY". */
    Expr* p2 = parse_expression("zclkY");
    Expr* r2 = evaluate(p2);
    char* s2 = expr_to_string(r2);
    ASSERT(strcmp(s2, "13") == 0);
    free(s2);
    expr_free(r2);
    expr_free(p2);

    /* Also, evaluating something that USES zclkY -- if cached -- must
     * produce 14, not the old un-bound result. */
    Expr* p3 = parse_expression("zclkY + 1");
    Expr* r3 = evaluate(p3);
    char* s3 = expr_to_string(r3);
    ASSERT(strcmp(s3, "14") == 0);
    free(s3);
    expr_free(r3);
    expr_free(p3);

    Expr* clr = parse_expression("Clear[zclkY]");
    expr_free(evaluate(clr));
    expr_free(clr);
}

/* ------------------------------------------------------------------ */
/* 7. SetDelayed bumps the clock.                                      */
/* ------------------------------------------------------------------ */

static void test_setdelayed_invalidates(void) {
    Expr* clr0 = parse_expression("Clear[zclkF]");
    expr_free(evaluate(clr0));
    expr_free(clr0);

    uint64_t c0 = eval_clock_get();
    Expr* sd = parse_expression("zclkF[x_] := x^2");
    expr_free(evaluate(sd));
    expr_free(sd);
    ASSERT(eval_clock_get() > c0);

    /* Definition must take effect for fresh callers. */
    Expr* call = parse_expression("zclkF[7]");
    Expr* res = evaluate(call);
    char* s = expr_to_string(res);
    ASSERT(strcmp(s, "49") == 0);
    free(s); expr_free(res); expr_free(call);

    Expr* clr = parse_expression("Clear[zclkF]");
    expr_free(evaluate(clr));
    expr_free(clr);
}

/* ------------------------------------------------------------------ */
/* 8. Clear bumps the clock.                                           */
/* ------------------------------------------------------------------ */

static void test_clear_invalidates(void) {
    Expr* def = parse_expression("zclkG = 100");
    expr_free(evaluate(def));
    expr_free(def);

    /* Cache zclkG -> 100 by evaluating once. */
    Expr* call = parse_expression("zclkG");
    Expr* r = evaluate(call);
    expr_free(r); expr_free(call);

    uint64_t c0 = eval_clock_get();
    Expr* clr = parse_expression("Clear[zclkG]");
    expr_free(evaluate(clr));
    expr_free(clr);
    ASSERT(eval_clock_get() > c0);

    /* After Clear, zclkG must evaluate back to itself. */
    Expr* call2 = parse_expression("zclkG");
    Expr* r2 = evaluate(call2);
    char* s2 = expr_to_string(r2);
    ASSERT(strcmp(s2, "zclkG") == 0);
    free(s2); expr_free(r2); expr_free(call2);
}

/* ------------------------------------------------------------------ */
/* 9. SetAttributes / ClearAttributes bump the clock.                  */
/* ------------------------------------------------------------------ */

static void test_setattributes_invalidates(void) {
    Expr* clr0 = parse_expression("Clear[zclkH]");
    expr_free(evaluate(clr0));
    expr_free(clr0);

    /* Adding a brand-new attribute bit -- must bump. */
    uint64_t c0 = eval_clock_get();
    Expr* sa = parse_expression("SetAttributes[zclkH, Orderless]");
    expr_free(evaluate(sa));
    expr_free(sa);
    ASSERT(eval_clock_get() > c0);

    /* Removing it -- must bump again. */
    uint64_t c1 = eval_clock_get();
    Expr* ca = parse_expression("ClearAttributes[zclkH, Orderless]");
    expr_free(evaluate(ca));
    expr_free(ca);
    ASSERT(eval_clock_get() > c1);

    /* Adding the SAME bit a second time -- already-set, bump suppressed. */
    Expr* sa1 = parse_expression("SetAttributes[zclkH, Flat]");
    expr_free(evaluate(sa1));
    expr_free(sa1);
    uint64_t c2 = eval_clock_get();
    Expr* sa2 = parse_expression("SetAttributes[zclkH, Flat]");
    expr_free(evaluate(sa2));
    expr_free(sa2);
    ASSERT(eval_clock_get() == c2);   /* no real change, no bump */
}

/* ------------------------------------------------------------------ */
/* 10. Pure builtin calls do NOT bump the clock.                       */
/* ------------------------------------------------------------------ */

static void test_pure_builtin_does_not_bump(void) {
    uint64_t c0 = eval_clock_get();

    Expr* exprs[] = {
        parse_expression("Sin[Pi/4]"),
        parse_expression("Factor[x^4 - 1]"),
        parse_expression("Expand[(x+y+z)^3]"),
        parse_expression("Length[{1,2,3,4,5}]"),
        parse_expression("Map[Sin, {1,2,3}]"),
        parse_expression("D[Cos[x^2], x]"),
        parse_expression("Apart[1/((x-1)*(x-2))]"),
        parse_expression("PolynomialGCD[x^2-1, x^2-2*x+1]"),
        NULL
    };
    for (int i = 0; exprs[i]; i++) {
        Expr* r = evaluate(exprs[i]);
        expr_free(exprs[i]);
        expr_free(r);
    }

    ASSERT(eval_clock_get() == c0);
}

/* ------------------------------------------------------------------ */
/* 11. Cache hit returns SAME pointer (refcount-shared).               */
/* ------------------------------------------------------------------ */

static void test_cache_hit_returns_same_pointer(void) {
    Expr* p = parse_expression("Plus[a, b, c]");
    Expr* r1 = evaluate(p);
    expr_free(p);

    /* r1 is a FUNCTION with a stamped timestamp. evaluate(r1) under
     * the same clock should return r1 (inc-ref'd) without doing any
     * tree-walking work. */
    ASSERT(r1->type == EXPR_FUNCTION);
    unsigned rc_before = r1->refcount;
    Expr* r2 = evaluate(r1);
    ASSERT(r2 == r1);
    ASSERT(r1->refcount == rc_before + 1);

    expr_free(r2);
    expr_free(r1);
}

/* ------------------------------------------------------------------ */
/* 12. Repeated heavy evaluation is bit-stable across iterations.     */
/*                                                                    */
/* Cached subtrees flow through pattern matching and rule replacement;*/
/* this test runs heavyweight kernels many times and asserts the      */
/* printed output is identical to iteration 1's output. Any aliasing  */
/* or stale-cache bug would show up as drift between iterations.      */
/* Uses ASSERT_MSG so failures actually abort the test under          */
/* Release / -DNDEBUG.                                                */
/* ------------------------------------------------------------------ */

static void run_eval_and_capture(const char* src, char* out, size_t out_size) {
    Expr* p = parse_expression(src);
    Expr* r = evaluate(p);
    expr_free(p);
    char* s = expr_to_string(r);
    snprintf(out, out_size, "%s", s);
    free(s);
    expr_free(r);
}

static void test_repeated_heavy_eval(void) {
    const char* kernels[] = {
        "Expand[(x+y+z)^4]",
        "D[Sin[x]^2 + Cos[x]^2, x]",
        "Factor[x^4 - 1]",
        "Together[1/x + 1/y]",
        "PolynomialGCD[x^3 - 1, x^2 - 1]",
        "Apart[1/((x-1)*(x-2))]",
        NULL
    };

    char baseline[6][1024];
    for (int k = 0; kernels[k]; k++) {
        run_eval_and_capture(kernels[k], baseline[k], sizeof(baseline[k]));
    }

    /* Verify every subsequent iteration matches the baseline byte-for-byte. */
    for (int i = 0; i < 50; i++) {
        for (int k = 0; kernels[k]; k++) {
            char buf[1024];
            run_eval_and_capture(kernels[k], buf, sizeof(buf));
            ASSERT_MSG(strcmp(buf, baseline[k]) == 0,
                "iter=%d kernel=%s drifted:\n  baseline: %s\n  got:      %s",
                i, kernels[k], baseline[k], buf);
        }
    }
}

/* ------------------------------------------------------------------ */
/* 13. expr_eq ignores timestamps.                                     */
/* ------------------------------------------------------------------ */

static void test_expr_eq_ignores_timestamp(void) {
    Expr* a = expr_new_integer(7);
    Expr* b = expr_new_integer(7);
    a->last_evaluated_at = 1234;
    b->last_evaluated_at = 9999;
    ASSERT(expr_eq(a, b));
    expr_free(a); expr_free(b);

    Expr* args1[1] = { expr_new_integer(3) };
    Expr* args2[1] = { expr_new_integer(3) };
    Expr* f1 = expr_new_function(expr_new_symbol("Sin"), args1, 1);
    Expr* f2 = expr_new_function(expr_new_symbol("Sin"), args2, 1);
    f1->last_evaluated_at = 100;
    f2->last_evaluated_at = 200;
    ASSERT(expr_eq(f1, f2));
    expr_free(f1); expr_free(f2);
}

/* ------------------------------------------------------------------ */
/* 14. Cache is correctly bypassed across an interleaved Set.          */
/* ------------------------------------------------------------------ */

static void test_interleaved_set_invalidates_subexpressions(void) {
    Expr* clr0 = parse_expression("Clear[zclkV]");
    expr_free(evaluate(clr0));
    expr_free(clr0);

    /* Round 1: zclkV unbound. */
    Expr* p1 = parse_expression("zclkV * 2 + 1");
    Expr* r1 = evaluate(p1);
    char* s1 = expr_to_string(r1);
    ASSERT(strstr(s1, "zclkV") != NULL);
    free(s1); expr_free(r1); expr_free(p1);

    /* Bind. */
    Expr* sp = parse_expression("zclkV = 4");
    expr_free(evaluate(sp));
    expr_free(sp);

    /* Round 2: must produce 9. */
    Expr* p2 = parse_expression("zclkV * 2 + 1");
    Expr* r2 = evaluate(p2);
    char* s2 = expr_to_string(r2);
    ASSERT(strcmp(s2, "9") == 0);
    free(s2); expr_free(r2); expr_free(p2);

    /* Re-bind to a different value. */
    Expr* sp2 = parse_expression("zclkV = 10");
    expr_free(evaluate(sp2));
    expr_free(sp2);

    Expr* p3 = parse_expression("zclkV * 2 + 1");
    Expr* r3 = evaluate(p3);
    char* s3 = expr_to_string(r3);
    ASSERT(strcmp(s3, "21") == 0);
    free(s3); expr_free(r3); expr_free(p3);

    Expr* clr = parse_expression("Clear[zclkV]");
    expr_free(evaluate(clr));
    expr_free(clr);
}

/* ------------------------------------------------------------------ */
/* 15. Cached subexpressions used inside a fresh tree still evaluate. */
/*                                                                    */
/* We build a fresh outer call whose argument is a previously-        */
/* evaluated (and timestamped) expression. The outer call has         */
/* timestamp 0, so the early-exit does NOT fire at the outer level;   */
/* the recursive evaluation of the cached child should hit the cache  */
/* AND still produce a correct end-to-end result.                     */
/* ------------------------------------------------------------------ */

static void test_cached_subexpr_in_fresh_outer(void) {
    /* Pre-evaluate Sin[Pi/4] -> Sqrt[2]/2; r is timestamped. */
    Expr* p_inner = parse_expression("Sin[Pi/4]");
    Expr* r_inner = evaluate(p_inner);
    expr_free(p_inner);
    ASSERT(eval_node_stamp(r_inner) == eval_clock_get());

    /* Now build Plus[r_inner, r_inner] manually. The new function
     * node has timestamp 0 (fresh), but its children are stamped. */
    Expr* args[2] = { expr_copy(r_inner), expr_copy(r_inner) };
    Expr* outer = expr_new_function(expr_new_symbol("Plus"), args, 2);
    ASSERT(outer->last_evaluated_at == 0);

    Expr* r_outer = evaluate(outer);
    expr_free(outer);

    /* Sqrt[2]/2 + Sqrt[2]/2 == Sqrt[2]. */
    char* s = expr_to_string(r_outer);
    ASSERT(strcmp(s, "Sqrt[2]") == 0);
    free(s);

    expr_free(r_inner);
    expr_free(r_outer);
}

/* ------------------------------------------------------------------ */
/* 16. Large random walk: assignments and evaluations in random order.*/
/*                                                                    */
/* This is the strongest correctness test -- it exercises the cache   */
/* across many bumps and verifies that every evaluation returns       */
/* exactly what the symbol-table state at that moment dictates.       */
/* ------------------------------------------------------------------ */

static uint32_t xorshift32_state = 0xC0DECAFEu;
static uint32_t xorshift32(void) {
    uint32_t x = xorshift32_state;
    x ^= x << 13;
    x ^= x >> 17;
    x ^= x << 5;
    xorshift32_state = x;
    return x;
}

static void test_random_assign_evaluate_walk(void) {
    /* Three slots tracked in shadow state. */
    int64_t shadow[3] = {0, 0, 0};
    bool bound[3] = {false, false, false};
    const char* names[3] = {"zclkR0", "zclkR1", "zclkR2"};

    /* Reset all slots. */
    for (int i = 0; i < 3; i++) {
        char buf[64];
        snprintf(buf, sizeof(buf), "Clear[%s]", names[i]);
        Expr* c = parse_expression(buf);
        expr_free(evaluate(c));
        expr_free(c);
    }

    for (int iter = 0; iter < 200; iter++) {
        uint32_t op = xorshift32() % 5;
        int slot = (int)(xorshift32() % 3);

        if (op == 0) {
            /* Assign a value. */
            int64_t v = (int64_t)((xorshift32() % 200) - 100);
            char buf[64];
            snprintf(buf, sizeof(buf), "%s = %lld", names[slot], (long long)v);
            Expr* p = parse_expression(buf);
            expr_free(evaluate(p));
            expr_free(p);
            shadow[slot] = v;
            bound[slot] = true;
        } else if (op == 1) {
            /* Clear. */
            char buf[64];
            snprintf(buf, sizeof(buf), "Clear[%s]", names[slot]);
            Expr* p = parse_expression(buf);
            expr_free(evaluate(p));
            expr_free(p);
            bound[slot] = false;
        } else {
            /* Read and verify. */
            Expr* p = parse_expression(names[slot]);
            Expr* r = evaluate(p);
            expr_free(p);
            char* s = expr_to_string(r);
            if (bound[slot]) {
                char want[32];
                snprintf(want, sizeof(want), "%lld", (long long)shadow[slot]);
                ASSERT_MSG(strcmp(s, want) == 0,
                    "iter=%d slot=%s: expected %s, got %s", iter, names[slot], want, s);
            } else {
                ASSERT_MSG(strcmp(s, names[slot]) == 0,
                    "iter=%d slot=%s: expected unbound, got %s", iter, names[slot], s);
            }
            free(s);
            expr_free(r);
        }
    }

    /* Cleanup. */
    for (int i = 0; i < 3; i++) {
        char buf[64];
        snprintf(buf, sizeof(buf), "Clear[%s]", names[i]);
        Expr* c = parse_expression(buf);
        expr_free(evaluate(c));
        expr_free(c);
    }
}

/* ================================================================== */
/* GROUND fixed-point flag: loop-invariant literal data survives the   */
/* eval-clock churn that Do/Table/Fold cause when rebinding iterators. */
/* ================================================================== */

/* 16. A fixed point built from the six pure structural constructors over
 *     literal leaves carries the GROUND flag; one with a value-computing head
 *     (Plus/Sin) or a symbolic leaf does not. */
static void test_ground_flag_on_constructors(void) {
    const char* ground_srcs[] = {
        "{1, 2, 3}",                 /* List of ints           */
        "<|\"a\" -> 1, \"b\" -> 2|>",/* Association            */
        "3/4",                        /* Rational               */
        "2 + 3 I",                    /* Complex                */
        "{1, {2, 3}, <|\"k\" -> 4|>}", /* nested constructors   */
#ifdef USE_MPFR
        /* arbitrary-precision leaves are atoms too: a stored MPFR matrix
         * must not be re-walked on every read */
        "N[{{1, 2}, {3, 4}}, 40]",
        "N[{1, Pi, 2 + I}, 30]",
        "{0, N[Sqrt[2], 50]}",
#endif
    };
    for (size_t i = 0; i < sizeof(ground_srcs)/sizeof(ground_srcs[0]); i++) {
        Expr* p = parse_expression(ground_srcs[i]);
        Expr* r = evaluate(p);
        expr_free(p);
        ASSERT_MSG(r->type == EXPR_FUNCTION, "expected a FUNCTION result");
        ASSERT_MSG(eval_node_is_ground(r), "constructor result must be GROUND");
        /* stamp (flag masked) equals the live clock right after evaluation */
        ASSERT(eval_node_stamp(r) == eval_clock_get());
        expr_free(r);
    }

    /* Non-ground: a symbolic Plus, and a List with a bare-symbol leaf. */
    const char* nonground_srcs[] = { "Sin[q] + Cos[q]", "{1, q, 3}" };
    for (size_t i = 0; i < sizeof(nonground_srcs)/sizeof(nonground_srcs[0]); i++) {
        Expr* p = parse_expression(nonground_srcs[i]);
        Expr* r = evaluate(p);
        expr_free(p);
        if (r->type == EXPR_FUNCTION)
            ASSERT_MSG(!eval_node_is_ground(r), "symbolic result must NOT be GROUND");
        expr_free(r);
    }
}

/* 17. A GROUND node survives a SOFT clock bump (binding an unrelated symbol):
 *     re-evaluating it takes the ground short-circuit, NOT the exact-clock one,
 *     which we prove by the stamp staying at its OLD value (< the live clock). */
static void test_ground_survives_soft_clock_bump(void) {
    Expr* p = parse_expression("{10, 20, 30}");
    Expr* g = evaluate(p);
    expr_free(p);
    ASSERT(eval_node_is_ground(g));
    uint64_t stamp = eval_node_stamp(g);
    ASSERT(stamp == eval_clock_get());
    uint64_t epoch = eval_rule_epoch_get();

    /* Bind an unrelated NON-Protected symbol: bumps the eval clock (soft) but
     * must leave the rule epoch untouched (this is what iterator churn does). */
    Expr* set = parse_expression("zzgnd = 5");
    expr_free(evaluate(set));
    expr_free(set);
    ASSERT_MSG(eval_clock_get() > stamp, "Set must bump the eval clock");
    ASSERT_MSG(eval_rule_epoch_get() == epoch, "OwnValue binding must NOT bump the rule epoch");

    /* Re-evaluate the SAME node. Exact-clock can't fire (stamp < clock); the
     * ground path must -- so the node is returned unchanged and NOT re-stamped. */
    Expr* g2 = evaluate(g);
    ASSERT(expr_eq(g, g2));
    ASSERT_MSG(eval_node_is_ground(g2), "still GROUND after re-eval");
    ASSERT_MSG(eval_node_stamp(g2) == stamp,
               "ground short-circuit must not re-stamp (stamp stayed at old value)");
    ASSERT_MSG(eval_node_stamp(g2) < eval_clock_get(),
               "and the old stamp is strictly behind the churned clock");

    expr_free(g);
    expr_free(g2);
}

/* 18. A rule-epoch bump (here an attribute change on an unrelated symbol)
 *     DOES invalidate a GROUND node: re-evaluating it goes through the full
 *     fixed-point loop and re-stamps to the live clock. */
static void test_ground_invalidated_by_rule_epoch(void) {
    Expr* p = parse_expression("{7, 8, 9}");
    Expr* g = evaluate(p);
    expr_free(p);
    ASSERT(eval_node_is_ground(g));
    uint64_t stamp = eval_node_stamp(g);

    /* SetAttributes advances the rule epoch (attribute changes can alter how a
     * head evaluates, so they must invalidate GROUND nodes conservatively). */
    Expr* sa = parse_expression("SetAttributes[grnd18, Orderless]");
    expr_free(evaluate(sa));
    expr_free(sa);
    ASSERT_MSG(eval_rule_epoch_get() > stamp, "SetAttributes must bump the rule epoch");

    /* Re-evaluate: ground path can't fire (stamp < rule epoch); it re-canonises
     * and re-stamps to the live clock. Value is unchanged and still ground. */
    Expr* g2 = evaluate(g);
    ASSERT(expr_eq(g, g2));
    ASSERT_MSG(eval_node_stamp(g2) == eval_clock_get(),
               "invalidated ground node must be re-stamped to the live clock");
    ASSERT(eval_node_is_ground(g2));

    expr_free(g);
    expr_free(g2);
}

/* 19. The correctness backstop: a symbolic-valued association bound by
 *     SetDelayed still reflects a later change to the symbol it references --
 *     the ground freeze must never serve a stale value. */
static void test_symbolic_valued_assoc_updates_after_set(void) {
    /* eval_and_free (eval.h) evaluates AND frees the parsed input -- evaluate()
     * only borrows its argument, so a bare evaluate(parse_expression(...)) leaks. */
    expr_free(eval_and_free(parse_expression("Clear[zz19]")));
    expr_free(eval_and_free(parse_expression("zz19 = 10")));
    expr_free(eval_and_free(parse_expression("ga19 := <|\"x\" -> zz19 + 1|>")));

    Expr* r1 = eval_and_free(parse_expression("Lookup[ga19, \"x\"]"));
    char* s1 = expr_to_string(r1);
    ASSERT_STR_EQ(s1, "11");
    free(s1); expr_free(r1);

    expr_free(eval_and_free(parse_expression("zz19 = 20")));

    Expr* r2 = eval_and_free(parse_expression("Lookup[ga19, \"x\"]"));
    char* s2 = expr_to_string(r2);
    ASSERT_MSG(strcmp(s2, "21") == 0, "delayed symbolic-valued association went stale");
    free(s2); expr_free(r2);
}

/* ------------------------------------------------------------------ */

/* The value of x = rhs is evaluated once: a declining call on the right is not
 * re-asked after the assignment (its messages printed twice), unless the right
 * side mentions a symbol of the left, which the assignment may have changed. */
static void eval_str_is(const char* in, const char* want) {
    Expr* p = parse_expression(in);
    Expr* r = evaluate(p);
    char* s = expr_to_string(r);
    if (strcmp(s, want) != 0) fprintf(stderr, "FAIL: %s\n  Expected: %s\n  Actual:   %s\n", in, want, s);
    ASSERT(strcmp(s, want) == 0);
    free(s); expr_free(r); expr_free(p);
}

static void test_set_value_evaluated_once(void) {
    eval_str_is("zcnt = 0; zg[_] /; (zcnt++; False) := 0; zv = zg[1]; zcnt", "1");
    eval_str_is("zcnt = 0; zw = {zg[2], zw0}; zcnt", "1");
    /* mentions the assigned symbol: evaluated again with the new value */
    eval_str_is("Clear[zq]; zq = 5; zq = zq + 1", "6");
    eval_str_is("Clear[zq]; zq = {zq0, 1}; zq0 = 3; zq", "{3, 1}");
    eval_str_is("Clear[zcnt, zg, zv, zw, zq, zq0]", "Null");
}

/* A declining call reports its message once: neither a confirming step, nor
 * the value of an assignment, nor a materialised packed argument re-asks it. */
static void msgs_fired_is(const char* in, unsigned long want) {
    unsigned long before = mth_msg_fired_count();
    Expr* p = parse_expression(in);
    Expr* r = evaluate(p);
    unsigned long got = mth_msg_fired_count() - before;
    if (got != want) fprintf(stderr, "FAIL: %s fired %lu messages, expected %lu\n", in, got, want);
    ASSERT(got == want);
    expr_free(r); expr_free(p);
}

static void test_declining_call_reports_once(void) {
    msgs_fired_is("Quiet[zm = {{1, 2}}; Det[zm]]", 1);
    msgs_fired_is("Quiet[zd = Det[zm]]", 1);
    msgs_fired_is("Quiet[za = Range[6]; Dot[za, {1, 2}]]", 1);
    msgs_fired_is("Quiet[zr = Dot[za, {1, 2}]]", 1);
    /* an int64 buffer handed to a head not cleared for one: the pre-gate
     * materialises it, and the declining head is still asked once */
    msgs_fired_is("Quiet[zi = Range[100]; Det[zi]]", 1);
    msgs_fired_is("Quiet[Inverse[zi]]", 1);
    msgs_fired_is("Quiet[BandpassFilter[UnitVector[7, 4], {0.6, 1.5}, 5, {1, 1, 1}, Padding -> 0]]", 1);
    eval_str_is("Developer`PackedArrayQ[zi]", "True");
    eval_str_is("Clear[zm, zd, za, zr, zi]", "Null");
}

/* INERT fixed points: a symbolic fixed point survives the binding of symbols
 * it does not mention (an iterator, a Module local, a stored result), and is
 * re-evaluated after anything it relied on changes -- a value or rule for a
 * symbol it contains, a rule for Plus/Times/Power, an UpValue, an attribute,
 * Block.  Expected forms checked against the reference. */
static void test_inert_survives_unrelated_binding(void) {
    eval_str_is("Clear[ie, ia, ib, ic, ik]; ie = Expand[(ia + ib + ic f[1])^4]; Length[ie]", "15");
    Expr* sym = parse_expression("ie");
    Expr* v1 = evaluate(sym);
    eval_str_is("ik = 1; ik = 2; Sum[ik, {ik, 3}]", "6");
    Expr* v2 = evaluate(sym);
    ASSERT(v1 == v2);                 /* reused, not re-canonicalised */
    eval_str_is("ia = 0; ie", "ib^4 + 4 ib^3 ic f[1] + 6 ib^2 ic^2 f[1]^2 + 4 ib ic^3 f[1]^3 + ic^4 f[1]^4");
    expr_free(v1); expr_free(v2); expr_free(sym);
    eval_str_is("Clear[ie, ia, ib, ic, ik]", "Null");
}

static void test_inert_invalidated_by_what_it_relies_on(void) {
    eval_str_is("e1 = a + x f[x]; Do[e1, {3}]; x = 3; e1", "a + 3 f[3]");
    eval_str_is("e2 = f[y] + 1; e2; f[z_] := z^2; e2", "1 + y^2");
    eval_str_is("e3 = g[1] + h; e3; g[1] = 7; e3", "7 + h");
    eval_str_is("e4 = g2[1] h; e4; Unprotect[Times]; Times[g2[1], h] := 99; Protect[Times]; e4", "99");
    eval_str_is("Unprotect[Times]; Clear[Times]; Protect[Times]; t5 = k^2 + 1; Table[t5, {k, 3}]", "{2, 5, 10}");
    eval_str_is("Sum[t5, {k, 3}]", "17");
    eval_str_is("x7 = 5; Block[{x7}, x7 + y]", "5 + y");
    eval_str_is("f7[a_] := a^2; Block[{f7}, f7[3]]", "9");
    eval_str_is("e7 = p[u, 1] + 2; e7; u /: p[u, 1] := 9; e7", "11");
    eval_str_is("e8 = q[b, a]; e8; SetAttributes[q, Orderless]; e8", "q[a, b]");
    eval_str_is("e9 = w[1] + w[2]; e9; w[n_] := n; e9", "3");
    eval_str_is("e11 = Module[{loc}, loc = c1 + c2; loc]; c1 = 10; e11", "10 + c2");
    eval_str_is("res[1] = m1 + m2; Do[res[1], {2}]; m2 = -m1; res[1]", "0");
    eval_str_is("e13 = z1^2 z2; e13; Unprotect[Power]; Power[z1, 2] := zz; Protect[Power]; e13", "z2 zz");
    eval_str_is("Unprotect[Power]; Clear[Power]; Protect[Power]; e14 = {r1 + r2, r1}; e14; r1 = 4; e14", "{4 + r2, 4}");
    eval_str_is("Clear[e1, e2, e3, e4, t5, x, x7, f, f7, g, g2, h, e7, u, p, e8, q, e9, w, e11, c1, c2, res, m1, m2, e13, z1, z2, zz, e14, r1, r2]", "Null");
}

/* Dependency-recorded fixed points (eval.c): a call on a head WITH rules,
 * none of which fired, is certified -- stamped INERT and entered in the head's
 * no-fire memo -- resting on what its failed dispatch read.  Each scenario
 * settles the call, churns the clock with unrelated bindings (the Do
 * iterator), changes one dependency, and checks the call is re-decided. */
static void test_dep_certified_call_invalidated_by_its_dependencies(void) {
    /* Frame-scoped bindings (eval.c): a Block entered inside the frame is
     * self-contained -- its locals' bindings neither taint the certificate
     * nor become dependencies -- but what flows in from outside still does. */
    eval_str_is("gA = 1; fA[x_] /; Block[{t}, t = gA; t > 5] := yes; eA = {fA[1]}; Do[eA, {2}]; "
                "gA = 10; eA", "{yes}");
    eval_str_is("xB = 5; fB[a_] /; Block[{xB = a}, xB > 3] := yes; eB = {fB[1], fB[4]}; "
                "Do[eB, {2}]; {eB, xB}", "{{fB[1], yes}, 5}");
    /* a frame nested INSIDE the Block writes the Block's local: it sees that
     * write, so it is re-run each time */
    eval_str_is("kC[y_] /; Block[{cC = 0}, innerC[y]; cC == 1] := fired; "
                "innerC[z_] /; (cC = cC + 1; False) := 0; {kC[1], kC[1], kC[1]}",
                "{fired, fired, fired}");
    /* the Block's initial value reads the global it shadows */
    eval_str_is("sD = 1; mD[x_] /; Block[{sD = sD + x}, sD > 10] := big; eD = {mD[3]}; "
                "Do[eD, {2}]; sD = 9; eD", "{big}");
    eval_str_is("kG[x_] /; Block[{wG}, wG[1] = x; wG[1] === q] := hit; eG = {kG[1], kG[q]}; "
                "Do[eG, {2}]; eG", "{kG[1], hit}");
    /* a write to a global next to the Block local still taints */
    eval_str_is("cntH = 0; kH[x_] /; Block[{tH}, tH = x; cntH = cntH + 1; False] := 0; "
                "kH[1]; kH[1]; kH[1]; cntH", "3");
    /* held arguments do not enter an INERT verdict, and are not frozen by it */
    eval_str_is("f5[b_] := c5; rE = (a :> f5[b]); eE = {rE}; Do[eE, {2}]; f5[b_] := d5; "
                "{eE, a /. eE}", "{{a :> f5[b]}, d5}");
    eval_str_is("v6 = 1; h6 = Hold[v6]; eF = {h6}; Do[eF, {2}]; v6 = 2; ReleaseHold[eF]", "{2}");
    /* a global a rule condition reads */
    eval_str_is("fl1 = True; k1[x_] := 0 /; !TrueQ[fl1]; e1 = {k1[2]}; Do[e1, {i, 3}]; fl1 = False; e1",
                "{0}");
    /* a user function a condition calls, given a new rule */
    eval_str_is("g2[x_] := 0 /; TrueQ[dt2[x]]; e2 = {g2[a]}; Do[e2, {i, 3}]; dt2[a] = True; e2", "{0}");
    /* the same call rebuilt fresh: the no-fire memo must not outlive it */
    eval_str_is("g3[x_] := 0 /; TrueQ[dt3[x]]; Do[g3[a], {i, 3}]; dt3[a] = True; g3[a]", "0");
    /* a new rule on the head itself */
    eval_str_is("h4[x_, 1] := 0; e4 = {h4[a, b]}; Do[e4, {i, 3}]; h4[a, b] = 5; e4", "{5}");
    /* Block on a condition's global, and its restore */
    eval_str_is("fl5 = True; k5[x_] := 0 /; !TrueQ[fl5]; e5 = {k5[2]}; Do[e5, {i, 2}]; "
                "{Block[{fl5 = False}, e5], e5}", "{{0}, {k5[2]}}");
    /* an option a condition reads (OptionValue is not pure: never certified) */
    eval_str_is("Options[o6] = {opt6 -> False}; k6[x_] := 0 /; OptionValue[o6, opt6]; e6 = {k6[1]}; "
                "Do[e6, {i, 2}]; SetOptions[o6, opt6 -> True]; e6", "{0}");
    /* an UpValue given later to an argument */
    eval_str_is("k8[x_, 1] := 0; e8 = {k8[u8]}; Do[e8, {i, 2}]; u8 /: k8[u8] := 7; e8", "{7}");
    /* an attribute change on the head */
    eval_str_is("k9[1, x_] := x; e9 = {k9[a, 1]}; Do[e9, {i, 2}]; SetAttributes[k9, Orderless]; e9", "{a}");
    /* a condition with a side effect is re-run every time (never memoised) */
    eval_str_is("cnt10 = 0; k10[x_] := 0 /; (cnt10++; False); k10[1]; k10[1]; k10[1]; cnt10", "3");
    /* a condition binding Module locals (reclaimed mid-frame) */
    eval_str_is("k11[x_] := 0 /; Module[{t}, t = x; t === q11]; Table[k11[i], {i, 3}]",
                "{k11[1], k11[2], k11[3]}");
    /* a global read by a rule that FIRES inside the condition */
    eval_str_is("dt13[x_] := TrueQ[gl13]; k13[x_] := 0 /; dt13[x]; e13 = {k13[1]}; Do[e13, {i, 2}]; "
                "gl13 = True; e13", "{0}");
    /* a global an enclosing frame read first and a nested certificate relies
     * on: the nested certificate must commit it although the enclosing frame,
     * whose rule fires, does not */
    eval_str_is("in14[x_] := 0 /; TrueQ[gl14]; out14[x_] := (gl14; in14[x]) /; True; "
                "e14 = {out14[1]}; Do[e14, {i, 2}]; gl14 = True; e14", "{0}");
    /* a Default the matcher reads from C */
    eval_str_is("f15[x_, y_.] := {x, y}; e15 = {f15[a]}; Do[e15, {i, 2}]; Default[f15] = 3; e15",
                "{{a, 3}}");
    /* a comparison against a global */
    eval_str_is("lim17 = 5; k17[x_] := 0 /; x > lim17; e17 = {k17[3]}; Do[e17, {i, 2}]; lim17 = 1; e17",
                "{0}");
    /* a condition emitting a message is never reused: Check sees it each time */
    eval_str_is("k16[x_] := 0 /; (1/0; False); {Check[k16[1], c1], Check[k16[1], c2]}", "{c1, c2}");
    /* a Block dummy given a value inside: its restore is a change */
    eval_str_is("e18 = {q18 + dd18}; {Block[{dd18}, dd18 = 2; e18], e18}", "{{2 + q18}, {dd18 + q18}}");
    /* a Block dummy given none: nothing to invalidate, nothing stale */
    eval_str_is("e19 = {q19 dd19}; Do[Block[{dd19}, e19 /. dd19 -> 1], {3}]; e19", "{dd19 q19}");
    eval_str_is("Clear[lim17, k17, e17, k16, e18, q18, dd18, e19, q19, dd19]", "Null");
    eval_str_is("Clear[fl1, k1, e1, g2, dt2, e2, g3, dt3, h4, e4, fl5, k5, e5, o6, k6, e6, k8, u8, e8, "
                "k9, e9, cnt10, k10, k11, dt13, gl13, k13, e13, in14, gl14, out14, e14, f15, e15]", "Null");
}

/* A circular or hyperbolic residue is a fixed point resting only on its
 * argument: it survives an unrelated binding (a Table iterator) and is
 * invalidated by a binding of a symbol it contains or a rule for its head. */
static void test_inert_trig_heads(void) {
    eval_str_is("Clear[te, tx, tk]; te = Cos[6/5] Sin[tx]^2 + Tanh[tx]; Length[te]", "2");
    Expr* sym = parse_expression("te");
    Expr* v1 = evaluate(sym);
    eval_str_is("tk = 1; tk = 2; Sum[tk, {tk, 3}]", "6");
    Expr* v2 = evaluate(sym);
    ASSERT(v1 == v2);                 /* reused, not re-evaluated */
    expr_free(v1); expr_free(v2); expr_free(sym);
    /* Sin[Pi/2] = 1, Cos[Pi/2] = 0 */
    eval_str_is("ts = Sin[ty] + Cos[ty]; ts; ty = Pi/2; ts", "1");
    eval_str_is("tt = Tan[tz] + 1; tt; Unprotect[Tan]; Tan[tz] = 5; Protect[Tan]; tt", "6");
    eval_str_is("Unprotect[Tan]; Clear[Tan]; Protect[Tan]; Tan[tz]", "Tan[tz]");
    eval_str_is("Table[-Cos[6/5] Sin[6/5]^k, {k, 3}]",
                "{-Cos[6/5] Sin[6/5], -Cos[6/5] Sin[6/5]^2, -Cos[6/5] Sin[6/5]^3}");
    eval_str_is("Clear[te, tx, tk, ts, ty, tt, tz]", "Null");
}

/* Module locals reclaimed inside one long dispatch frame.  Each reclaimed local
 * leaves the dependency log; eval_dep_forget used to scan the WHOLE log for it,
 * and the log lives as long as the outermost frame, so a rule condition (or a
 * DSolve cascade) reclaiming n locals cost O(n^2): t(80000)/t(40000) was 3.6,
 * and dsolve_tests' t_m26 ran past its 400 s alarm on CI.  It now follows the
 * local's own chain of entries: linear, a doubling ratio near 2.  The best of
 * three runs per size keeps the ratio stable under load. */
static double dep_reclaim_time(int n, int tag) {
    char buf[160];
    double best = 1e30;
    for (int r = 0; r < 3; r++) {
        snprintf(buf, sizeof buf, "First[AbsoluteTiming[bigR[%d, %d]]]", n, 10 * tag + r);
        Expr* e = parse_expression(buf);
        Expr* v = evaluate(e);
        double t = v && v->type == EXPR_REAL ? v->data.real : 1e30;
        if (t < best) best = t;
        expr_free(v); expr_free(e);
    }
    return best;
}
static void test_dep_log_reclaim_linear(void) {
    eval_str_is("bigR[n_, x_] /; (Do[Module[{m}, m = k; m + 1], {k, n}]; False) := 0; "
                "bigR[3, 0]", "bigR[3, 0]");
    double t1 = dep_reclaim_time(40000, 1), t2 = dep_reclaim_time(80000, 2);
    bool linear = t2 < 3.0 * t1;
    if (!linear) {
        /* once more, one doubling up: a quadratic log is near 4 at every
         * doubling, a cache level or a busy runner is above 3 at one
         * (0.083 -> 0.263 s on CI, 2026-12-31) */
        double t3 = dep_reclaim_time(160000, 3);
        fprintf(stderr, "  reclaim scaling: t(40000) = %g s, t(80000) = %g s, t(160000) = %g s\n", t1, t2, t3);
        linear = t3 < 3.0 * t2;
    }
    ASSERT(linear);
    eval_str_is("Clear[bigR]", "Null");
}

int main(void) {
    symtab_init();
    core_init();

    TEST(test_clock_starts_nonzero_and_monotonic);
    TEST(test_fresh_expr_has_zero_timestamp);
    TEST(test_evaluate_stamps_result);
    TEST(test_reevaluate_same_clock_is_identity);
    TEST(test_set_invalidates);
    TEST(test_set_then_eval_returns_new_value);
    TEST(test_setdelayed_invalidates);
    TEST(test_clear_invalidates);
    TEST(test_setattributes_invalidates);
    TEST(test_pure_builtin_does_not_bump);
    TEST(test_cache_hit_returns_same_pointer);
    TEST(test_repeated_heavy_eval);
    TEST(test_expr_eq_ignores_timestamp);
    TEST(test_interleaved_set_invalidates_subexpressions);
    TEST(test_cached_subexpr_in_fresh_outer);
    TEST(test_random_assign_evaluate_walk);
    TEST(test_ground_flag_on_constructors);
    TEST(test_ground_survives_soft_clock_bump);
    TEST(test_ground_invalidated_by_rule_epoch);
    TEST(test_symbolic_valued_assoc_updates_after_set);
    TEST(test_set_value_evaluated_once);
    TEST(test_declining_call_reports_once);
    TEST(test_inert_survives_unrelated_binding);
    TEST(test_inert_invalidated_by_what_it_relies_on);
    TEST(test_inert_trig_heads);
    TEST(test_dep_certified_call_invalidated_by_its_dependencies);
    TEST(test_dep_log_reclaim_linear);

    printf("All eval-timestamp tests passed!\n");
    return 0;
}
