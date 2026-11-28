/* test_cherry_dilog.c — dilogarithm integration (Cherry degree-2 Sigma-decomp).
 *
 * R(x) Log[w] -> Log-Log products + PolyLog[2, g] (cherry_dilog.c).  Because a
 * plain Simplify diff-back cannot reduce the log-branch relations, correctness is
 * checked by an exact PowerExpand diff-back AND a numeric interior-point diff-back.
 */

#include "eval.h"
#include "parse.h"
#include "expr.h"
#include "symtab.h"
#include "core.h"
#include "print.h"
#include "test_utils.h"
#include <stdio.h>
#include <string.h>
#include <stdlib.h>
#include <stdbool.h>

static bool eval_is(const char* s, const char* expected) {
    Expr* e = parse_expression(s);
    Expr* r = evaluate(e);
    char* got = expr_to_string_fullform(r);
    bool ok = strcmp(got, expected) == 0;
    if (!ok) printf("  [%s] -> %s (expected %s)\n", s, got, expected);
    free(got); expr_free(r); expr_free(e);
    return ok;
}

/* Integrate[f] closes to a PolyLog form; PowerExpand + numeric diff-back verified. */
static void assert_dilog(const char* f) {
    char buf[1400];
    snprintf(buf, sizeof(buf),
        "With[{r = Integrate[%s, x]}, Head[r] =!= Integrate && !FreeQ[r, PolyLog]]", f);
    ASSERT_MSG(eval_is(buf, "True"), "%s: expected a PolyLog form", f);
    /* Normalize logs of scaled linear args (Log[1+x/2] = Log[1/2]+Log[2+x]) before
     * PowerExpand so a transcendental-root-spacing answer diff-backs to 0 exactly —
     * the same certificate the engine's emission gate uses. */
    snprintf(buf, sizeof(buf),
        "Simplify[PowerExpand[(D[Integrate[%s, x], x] - (%s)) /. Log[a_] :> Log[Factor[a]]]]",
        f, f);
    ASSERT_MSG(eval_is(buf, "0"), "%s: PowerExpand diff-back nonzero", f);
    snprintf(buf, sizeof(buf),
        "Abs[N[(D[Integrate[%s, x], x] - (%s)) /. x -> 13/10]] < 1/10^6", f, f);
    ASSERT_MSG(eval_is(buf, "True"), "%s: numeric diff-back nonzero", f);
}

/* The antiderivative is one over C, not only on the positive axis:
 * PossibleZeroQ (complex sampling) of D[F] - f, and a numeric diff-back off the
 * real line and just above the negative axis, where Log[x^2] != 2 Log[x] and
 * Log[1/x] != -Log[x].  Both the cascade's answer and the engine's own (direct
 * surface Integrate`Cherry`Dilog, which must close). */
static void assert_analytic(const char* f) {
    char buf[1400];
    const char* heads[2] = { "Integrate", "Integrate`Cherry`Dilog" };
    for (int h = 0; h < 2; h++) {
        snprintf(buf, sizeof(buf),
            "With[{r = %s[%s, x]}, Head[r] =!= %s && PossibleZeroQ[D[r, x] - (%s)]]",
            heads[h], f, heads[h], f);
        ASSERT_MSG(eval_is(buf, "True"), "%s: %s answer not analytic (PossibleZeroQ)", f, heads[h]);
        snprintf(buf, sizeof(buf),
            "With[{r = %s[%s, x]}, Max[Abs[N[(D[r, x] - (%s)) /. "
            "{{x -> -3/2 + 4 I}, {x -> -2 - 7 I}, {x -> -5/2 + I/10}, {x -> 1/3 - 2 I}}]]] < 1/10^6]",
            heads[h], f, f);
        ASSERT_MSG(eval_is(buf, "True"), "%s: %s diff-back nonzero off the real line", f, heads[h]);
    }
}

static void test_dilog(void) {
    /* generalisation of rt_try_dilog to the Log-Log + PolyLog[2] form. */
    assert_dilog("Log[x]/(1+x)");     /* = Log[x]Log[1+x] + PolyLog[2,-x] */
    assert_dilog("Log[x]/(1-x)");     /* = PolyLog[2, 1-x]                */
    assert_dilog("Log[x]/(x^2-1)");   /* factored denominator            */
    assert_dilog("Log[2 x + 1]/(x+1)");
    /* exact flagship form */
    ASSERT_MSG(eval_is(
        "Simplify[Integrate[Log[x]/(1+x), x] - (Log[x] Log[1+x] + PolyLog[2, -x])]", "0"),
        "Log[x]/(1+x) exact form");
    /* rt_try_dilog fast-path forms still fire */
    assert_dilog("Log[1+x]/x");       /* -PolyLog[2,-x] */
    assert_dilog("Log[1-x]/x");
    /* transcendental-constant root spacing (spacing != 1): a FORWARD dilog whose
     * derivative leaves a Log of a POSITIVE constant contributes a real Log-Log
     * term (Log[2] Log[x]).  Cherry's transcendental-root-spacing case. */
    assert_dilog("Log[2+x]/x");       /* = Log[2] Log[x] - PolyLog[2, -x/2] */
    assert_dilog("Log[2 x + 3]/(x-1)");
    /* exact closed form (numeric: Log[1/2] vs -Log[2] confounds symbolic Simplify). */
    ASSERT_MSG(eval_is(
        "Abs[N[(Integrate[Log[2+x]/x, x] - (Log[2] Log[x] - PolyLog[2, -x/2])) /. x -> 13/10]]"
        " < 1/10^6", "True"), "Log[2+x]/x exact form");
}

/* Decline-safety: a product of x-dependent logs (degree > 1 in the log tower,
 * a genuine higher-weight polylog) is a later increment; it declines cleanly. */
static void test_dilog_declines(void) {
    ASSERT_MSG(eval_is("Head[Integrate`RischTranscendental[Log[x] Log[1+x]/x, x]]"
                       " === Integrate`RischTranscendental", "True"),
        "Log[x]Log[1+x]/x should decline");
}

/* The log-linearity test borrows its argument (rt_degree): the Numerator of
 * the Together it was handed for a non-polynomial F was never freed, 6 blocks
 * per Integrate[Sqrt[x + Log[x]], x]. */
static void test_dilog_degree_test_frees(void) {
    assert_eval_leak_free("Integrate[Sqrt[x + Log[x]], x]");
    assert_eval_leak_free("Integrate[1/(x + Log[x]), x]");
    assert_eval_leak_free("Integrate[Log[x]/(1 + x Log[x]), x]");
}

/* Exact log kernels (risch_logkernel.h).  The engine used to match after
 * PowerExpand (Log[x^2] -> 2 Log[x]), found 2 Log[x] Log[1 + x] +
 * 2 PolyLog[2, -x] for Log[x^2]/(1 + x) -- wrong for x < 0 -- and its
 * PossibleZeroQ gate declined it, so the integral stayed unevaluated with an
 * Integrate::nonelem message.  Every distinct log is now its own kernel and the
 * by-parts level supplies Log[w] Log[x - r]. */
static void test_dilog_analytic(void) {
    ASSERT_MSG(eval_is("Integrate[Log[x^2]/(1 + x), x] === "
                       "Log[x^2] Log[1 + x] + 2 PolyLog[2, -x]", "True"),
        "Log[x^2]/(1+x): the analytic form");
    ASSERT_MSG(eval_is("Check[Integrate[Log[x^2]/(1 + x), x], $Failed] =!= $Failed", "True"),
        "Log[x^2]/(1+x): no message (it closes)");
    assert_analytic("Log[x^2]/(1 + x)");
    assert_analytic("Log[x^3]/(1 - x)");
    assert_analytic("Log[x^2]/(-1 + x^2)");
    assert_analytic("Log[1/x]/(1 + x)");
    assert_analytic("Log[(1 + x)/x]/(1 + x)");
    assert_analytic("Log[-x]/(1 + x)");
    /* the classical forms keep their shape and are analytic too */
    assert_analytic("Log[x]/(1 + x)");
    assert_analytic("Log[x]/(1 - x)");
    assert_analytic("Log[2 + x]/x");
    assert_analytic("Log[1 + 2 x]/(1 + x)");
    ASSERT_MSG(eval_is("Integrate`Cherry`Dilog[Log[x]/(1 - x), x] === PolyLog[2, 1 - x]", "True"),
        "Log[x]/(1-x) direct form unchanged");
    ASSERT_MSG(eval_is("Integrate`Cherry`Dilog[Log[x]/(1 + x), x] === "
                       "Log[x] Log[1 + x] + PolyLog[2, -x]", "True"),
        "Log[x]/(1+x) direct form unchanged");
    /* the engine's probes are quiet */
    ASSERT_MSG(eval_is("Check[Integrate`Cherry`Dilog[Log[x^2]/(-1 + x^2), x]; \"ok\", \"msg\"]",
                       "\"ok\""), "Dilog direct surface is quiet");
}

int main(void) {
    core_init();
    TEST(test_dilog);
    TEST(test_dilog_analytic);
    TEST(test_dilog_declines);
    TEST(test_dilog_degree_test_frees);
    printf("All Cherry dilogarithm tests passed.\n");
    return 0;
}
