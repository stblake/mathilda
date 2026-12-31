/* integrate_derivdivides.c
 *
 * Integration by substitution -- the "derivative-divides" method.  See
 * integrate_derivdivides.h for the high-level description.
 *
 * ---------------------------------------------------------------------
 * Algorithm
 * ---------------------------------------------------------------------
 * Candidate kernels u(x) are every distinct subexpression of f that depends
 * on x, except x itself and f itself (this reproduces
 * `Cases[Union[Level[f, {0, Infinity}]], e_ /; !FreeQ[e, x]]` from the user's
 * worked transcript, but is collected directly in C so we never round-trip
 * through the parser).  For each kernel u(x):
 *
 *   Direct quotient strategy
 *   ------------------------
 *     du = D[u(x), x];   if du == 0 skip
 *     q  = Cancel[Together[f / du]]
 *     qu = q /. u(x) -> u            (u a fresh symbol)
 *     if FreeQ[qu, x]:
 *         G  = Integrate[qu, u]      (recurse into the full integrator)
 *         if G closes (no leftover Integrate):
 *             r = G /. u -> u(x)
 *             if PossibleZeroQ[D[r, x] - f]:  return r
 *
 *   Eliminate / Solve strategy (explicit method only)
 *   -------------------------------------------------
 *     rel  = Eliminate[{Dt[y] == f Dt[x], u == u(x), Dt[u == u(x)]},
 *                      {x, Dt[x]}]
 *     sol  = Solve[rel, Dt[y]]
 *     gs   = Cancel[ PowerExpand[ Factor //@ (Dt[y] /. sol) ] / Dt[u] ]
 *     for each branch g in gs (gs is a List, one entry per Solve branch):
 *         if FreeQ[g, x] && FreeQ[g, Dt[x]] && FreeQ[g, Dt[u]]:
 *             G = Integrate[g, u];  if G closes:
 *                 r = G /. u -> u(x)
 *                 if PossibleZeroQ[D[r, x] - f]:  return r
 *
 * The PossibleZeroQ[D[r, x] - f] gate is unconditional and is what selects
 * the correct inverse-function branch among Solve's +- solutions and the
 * branch assumptions PowerExpand bakes in.  PossibleZeroQ's numeric sampling
 * settles these branches decisively; we deliberately avoid a follow-up
 * Simplify confirm, which on entangled radical-trig integrands (e.g.
 * Sqrt[Tan[x]]) cost ~1.1s of trigrat normalization for no behavioural gain.
 *
 * Memory: builtins take ownership of `res`; helpers below own every Expr they
 * construct and free intermediates explicitly.  `eval_take` consumes its
 * argument.  We never expr_free(res).
 */

/* clock_gettime / CLOCK_MONOTONIC (the TimeConstraint deadline clock) are POSIX,
 * not C99.  glibc hides them under -std=c99 unless a feature-test macro is
 * defined BEFORE the first include; below it, it has no effect (SPEC.md §10). */
#ifndef _POSIX_C_SOURCE
#define _POSIX_C_SOURCE 200809L
#endif

#include "integrate_derivdivides.h"
#include "core.h"   /* tc_register_unwind_counter */

#include "mtime.h"   /* mth_mono_seconds */
#include "expr.h"
#include "eval.h"
#include "symtab.h"
#include "attr.h"
#include "common.h"
#include "internal.h"
#include "sym_intern.h"
#include "sym_names.h"
#include "poly/eliminate.h"
#include "arithmetic.h"          /* arith_warnings_mute_push/pop */
#include "integrate_jeffrey.h"   /* integrate_jeffrey_backsub_correction */

#include <stdbool.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

/* ---------------------------------------------------------------------- */
/* Small builders / evaluation helpers (mirrors integrate_unknown.c)      */
/* ---------------------------------------------------------------------- */

static Expr* mk_int(int64_t v) { return expr_new_integer(v); }

static Expr* mk_fn1(const char* name, Expr* a) {
    Expr* args[1] = { a };
    return expr_new_function(expr_new_symbol(name), args, 1);
}

static Expr* mk_fn2(const char* name, Expr* a, Expr* b) {
    Expr* args[2] = { a, b };
    return expr_new_function(expr_new_symbol(name), args, 2);
}

/* Evaluate `call` to a fixed point, freeing `call`. */
static Expr* eval_take(Expr* call) {
    Expr* r = evaluate(call);
    expr_free(call);
    return r;
}

static bool is_lit_zero(const Expr* e) {
    return e && e->type == EXPR_INTEGER && e->data.integer == 0;
}

/* True if `f` contains no subexpression structurally equal to `x`
 * (the structural meaning of FreeQ[f, x]). */
static bool expr_free_of(const Expr* f, const Expr* x) {
    if (expr_eq((Expr*)f, (Expr*)x)) return false;
    if (f->type == EXPR_FUNCTION) {
        if (!expr_free_of(f->data.function.head, x)) return false;
        for (size_t i = 0; i < f->data.function.arg_count; i++) {
            if (!expr_free_of(f->data.function.args[i], x)) return false;
        }
    }
    return true;
}

/* True if `e` contains any unevaluated Integrate[...] call (the integral did
 * not close).  Also catches a leftover Integrate`DerivativeDivides[...]. */
static bool contains_unintegrated(const Expr* e) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    if (head_is(e, SYM_Integrate)) return true;
    if (contains_unintegrated(e->data.function.head)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++) {
        if (contains_unintegrated(e->data.function.args[i])) return true;
    }
    return false;
}

/* True if `f` contains a Power[b, e] whose base `b` involves x and whose
 * exponent `e` is not a concrete number -- a symbolic-exponent monomial such
 * as x^k, x^(k-1) or x^(a+b).
 *
 * DerivativeDivides forms the quotient f / u'(x) and normalises it with
 * Together/Cancel.  When x carries a symbolic exponent, that normalisation
 * feeds PolynomialGCD a pseudo-remainder sequence over the symbolic powers as
 * independent generators, which blows up (unbounded time) -- and such a
 * monomial is never a productive u-substitution kernel here anyway.  Bailing
 * early keeps the cascade responsive; the integral falls through to the
 * methods that own these forms (rational / Euler-Beta reductions, tables). */
static bool has_symbolic_power_of(const Expr* f, const Expr* x) {
    if (!f || f->type != EXPR_FUNCTION) return false;
    if (head_is((Expr*)f, SYM_Power) && f->data.function.arg_count == 2) {
        const Expr* b = f->data.function.args[0];
        const Expr* e = f->data.function.args[1];
        if (!expr_free_of(b, x) && !expr_is_numeric_like(e)) return true;
    }
    if (!expr_free_of(f->data.function.head, x)) return true;
    for (size_t i = 0; i < f->data.function.arg_count; i++)
        if (has_symbolic_power_of(f->data.function.args[i], x)) return true;
    return false;
}

/* D[expr, x]; borrows, returns owned (evaluated). */
static Expr* deriv_dx(const Expr* expr, const Expr* x) {
    return eval_take(mk_fn2("D", expr_copy((Expr*)expr), expr_copy((Expr*)x)));
}

/* Cancel[Together[e]], consuming `e`.  Canonicalises a rational expression so
 * a quotient collapses (e.g. f/u' with a shared factor). */
static Expr* cancel_together(Expr* e) {
    if (!e) return NULL;
    Expr* t = eval_take(internal_together((Expr*[]){ e }, 1));
    if (!t) return NULL;
    return eval_take(internal_cancel((Expr*[]){ t }, 1));
}

/* ReplaceAll[expr, from -> to]; consumes `expr`; returns owned (evaluated). */
static Expr* replace_one(Expr* expr, const Expr* from, const Expr* to) {
    Expr* rule = mk_fn2("Rule", expr_copy((Expr*)from), expr_copy((Expr*)to));
    Expr* call = internal_replace_all((Expr*[]){ expr, rule }, 2);
    return eval_take(call);
}

/* ReplaceRepeated[expr, from -> to]; consumes `expr`.  For a `to` free of
 * `from` (a fresh symbol) it terminates after one extra pass. */
static Expr* replace_all_repeated(Expr* expr, const Expr* from, const Expr* to) {
    Expr* rule = mk_fn2("Rule", expr_copy((Expr*)from), expr_copy((Expr*)to));
    Expr* call = internal_replace_repeated((Expr*[]){ expr, rule }, 2);
    return eval_take(call);
}

/* The differentiation-verification gate: true iff D[r, x] - f is zero.
 *
 * Acceptance rests solely on PossibleZeroQ[D[r, x] - f] === True.  PossibleZeroQ
 * uses numeric sampling, which settles these candidates (including the entangled
 * radical-trig forms) decisively.  We deliberately do NOT follow up with a
 * rigorous Simplify confirm: that confirm cost ~1.1s on
 * Integrate[Sqrt[Tan[x]], x] (a heavy trigrat normalization of the
 * back-substituted difference) for no behavioural gain over the sampler.
 * Borrows r and f. */
static bool differentiates_back(const Expr* r, const Expr* f, const Expr* x) {
    Expr* dr = deriv_dx(r, x);
    if (!dr) return false;
    Expr* diff = mk_fn2("Plus", dr,
                        mk_fn2("Times", mk_int(-1), expr_copy((Expr*)f)));

    Expr* pz = eval_take(mk_fn1("PossibleZeroQ", diff));
    bool zero = pz && pz->type == EXPR_SYMBOL && pz->data.symbol.name == SYM_True;
    if (pz) expr_free(pz);
    return zero;
}

/* Recurse into the full integrator: Integrate[g, u].  Returns the closed
 * antiderivative, or NULL if it does not close.  Borrows g and u. */
static Expr* dd_eval_bounded(Expr* call);
static Expr* integrate_in(const Expr* g, const Expr* u) {
    /* bounded by what is left of the deadline (the per-candidate one in the
     * cascade): the sub-integral re-enters the whole cascade, whose other
     * stages do not consult dd_deadline */
    Expr* r = dd_eval_bounded(mk_fn2("Integrate", expr_copy((Expr*)g),
                                     expr_copy((Expr*)u)));
    if (!r) return NULL;
    if (contains_unintegrated(r)) { expr_free(r); return NULL; }
    return r;
}

/* ---------------------------------------------------------------------- */
/* Candidate-kernel collection                                            */
/* ---------------------------------------------------------------------- */

typedef struct { Expr** items; size_t n, cap; } ExprVec;

static void vec_init(ExprVec* v) { v->items = NULL; v->n = 0; v->cap = 0; }
static void vec_free(ExprVec* v) {
    for (size_t i = 0; i < v->n; i++) expr_free(v->items[i]);
    free(v->items); vec_init(v);
}
static void vec_add_unique(ExprVec* v, const Expr* e) {
    for (size_t i = 0; i < v->n; i++) if (expr_eq(v->items[i], (Expr*)e)) return;
    if (v->n == v->cap) {
        v->cap = v->cap ? v->cap * 2 : 8;
        v->items = realloc(v->items, v->cap * sizeof(Expr*));
    }
    v->items[v->n++] = expr_copy((Expr*)e);
}

/* Number of nodes in e -- used to order kernels (simpler kernels first). */
static size_t leaf_count(const Expr* e) {
    if (!e) return 0;
    size_t n = 1;
    if (e->type == EXPR_FUNCTION) {
        n += leaf_count(e->data.function.head);
        for (size_t i = 0; i < e->data.function.arg_count; i++)
            n += leaf_count(e->data.function.args[i]);
    }
    return n;
}

/* n when e is x^n with n an integer (|n| >= 2), else 0. */
static int64_t dd_integer_power_of(const Expr* e, const Expr* x) {
    if (!e || e->type != EXPR_FUNCTION || !head_is((Expr*)e, SYM_Power)
        || e->data.function.arg_count != 2) return 0;
    if (!expr_eq(e->data.function.args[0], (Expr*)x)) return 0;
    const Expr* k = e->data.function.args[1];
    if (k->type != EXPR_INTEGER) return 0;
    return (k->data.integer >= 2 || k->data.integer <= -2) ? k->data.integer : 0;
}

/* Collect every distinct subexpression of `e` that depends on x, excluding
 * x itself and the whole integrand `f`. */
static void collect_kernels(const Expr* e, const Expr* x, const Expr* f,
                            ExprVec* out) {
    if (!e || expr_free_of(e, x)) return;          /* must depend on x */
    /* A Function is a bound body, not a value of x: Root[#^3 - # - x &, 1]
     * offered #1^3 - #1 - x as a kernel, and u for it built Root[u &, 1], a
     * polynomial with no root variable (its derivative divides by zero).  The
     * Root, the RootSum around it, are kernels; their Function arguments and
     * everything inside them are not. */
    if (e->type == EXPR_FUNCTION && e->data.function.head->type == EXPR_SYMBOL &&
        e->data.function.head->data.symbol.name == SYM_Function) return;
    /* A list, a relation or a logical combination is structure, not a value:
     * substituting u for one (a Piecewise clause {v, cond}, a condition
     * Abs[x] < 1/2) only builds malformed calls (Piecewise[u]) whose
     * diagnostics then leak.  Their subexpressions are still kernels. */
    bool structural = false;
    if (e->type == EXPR_FUNCTION && e->data.function.head->type == EXPR_SYMBOL) {
        const char* h = e->data.function.head->data.symbol.name;
        structural = h == SYM_List || h == SYM_Less || h == SYM_Greater ||
                     h == SYM_LessEqual || h == SYM_GreaterEqual || h == SYM_Equal ||
                     h == SYM_Unequal || h == SYM_And || h == SYM_Or || h == SYM_Not ||
                     h == SYM_Inequality;
    }
    /* x^n with |n| composite also offers its root kernels x^d, d | n: the
     * substitution u = x^d reads x^n as u^(n/d) EXACTLY (see
     * dd_subst_power_kernel), where the kernel x^n itself leaves radicals of u
     * that come back as radicals of powers of x.  Integrate[x/Sqrt[1 - x^4], x]
     * is the u = x^2 substitution (ArcSin[x^2]/2); over u = x^4 it came back as
     * ArcSin[Sqrt[x^4]]/2, which is ArcSin[x^2]/2 only where Re[x^2] >= 0.
     * Added before x^n (largest d first), so the order of equally sized kernels
     * tries them first. */
    {
        int64_t n = dd_integer_power_of(e, x);
        int64_t an = n < 0 ? -n : n;
        for (int64_t d = an / 2; d >= 2 && an <= 64; d--)
            if (an % d == 0) {
                Expr* k = mk_fn2("Power", expr_copy((Expr*)x), mk_int(d));
                if (!expr_eq(k, (Expr*)f)) vec_add_unique(out, k);
                expr_free(k);
            }
    }
    if (!structural && !expr_eq((Expr*)e, (Expr*)x) && !expr_eq((Expr*)e, (Expr*)f)) {
        vec_add_unique(out, e);
    }
    if (e->type == EXPR_FUNCTION) {
        collect_kernels(e->data.function.head, x, f, out);
        for (size_t i = 0; i < e->data.function.arg_count; i++)
            collect_kernels(e->data.function.args[i], x, f, out);
    }
}

/* Sort kernels by ascending leaf count (stable insertion sort -- the vector
 * is small).  Simpler kernels tend to give cleaner reduced integrands; the
 * differentiation gate guarantees correctness regardless of order. */
static void sort_kernels(ExprVec* v) {
    for (size_t i = 1; i < v->n; i++) {
        Expr* key = v->items[i];
        size_t kc = leaf_count(key);
        size_t j = i;
        while (j > 0 && leaf_count(v->items[j - 1]) > kc) {
            v->items[j] = v->items[j - 1];
            j--;
        }
        v->items[j] = key;
    }
}

/* ---------------------------------------------------------------------- */
/* Recursion guard (the reduced integral re-enters Integrate)             */
/* ---------------------------------------------------------------------- */

/* Every substitution trial reduces Integrate[f, x] to Integrate[g, u] and
 * recurses through the whole integrator via integrate_in().  Derivative-divides
 * (the cheap direct-quotient strategy) stays available on those sub-integrals;
 * we do NOT switch it off when nested.  Two guards keep the recursion finite
 * and cheap:
 *
 * 1. Integrand memo (loop guard).  Overlapping substitution branches routinely
 *    regenerate integrands seen earlier in the descent: Integrate[x Sin[x^2], x]
 *    spawns Integrate[Sin[u]/2, u], whose Eliminate/Solve branches reduce to a
 *    handful of radical forms that fold back into one another.  Without
 *    memoisation that fans out into an exponential tree -- an effective hang --
 *    even though the number of *distinct* integrands is tiny.  We therefore
 *    memoise every integrand attempted in the current top-level descent.  Each
 *    level mints a fresh substitution variable, so the recurrence is invisible
 *    to plain structural equality; we canonicalise by renaming the integration
 *    variable to a fixed sentinel before comparing.  A canonical integrand seen
 *    before short-circuits to NULL (its integrability does not depend on the
 *    path that reached it, so re-attempting it can only loop or repeat work).
 *    The memo is owned by the outermost dd_core frame and freed when it
 *    returns, so independent top-level integrals never share state.
 *
 * 2. Eliminate/Solve only at the outermost call (see dd_core).  The memo makes
 *    the recursion terminate, but the Eliminate + Solve + Factor + PowerExpand
 *    branch-search costs ~0.1-1s per node, so even a memo-bounded chain of a
 *    dozen radical nodes is a multi-second near-hang.  That heavyweight search
 *    only earns its keep on the *original* integrand (e.g. u = Sqrt[Tan[x]],
 *    whose reduction is rational and is finished by the rational stage without
 *    re-entering dd); reduced sub-integrals are better finished by the cheaper
 *    cascade stages.  Restricting it to the outermost frame takes the
 *    formerly-hanging cases to a few milliseconds while leaving every closed
 *    radical substitution intact.
 *
 * dd_depth remains as a hard backstop ceiling. */
#define DD_MAX_DEPTH 8
static int dd_depth = 0;

/* ------------------------------------------------------------------------
 * TimeConstraint deadline (seconds), set per top-level Integrate by the
 * cascade; HUGE_VAL means unbounded, which is what the explicit
 * `Method -> "DerivativeDivides"` surface gets.
 *
 * WHY THIS STAGE AND NOT ANOTHER. Measured from inside the cascade
 * (MATHILDA_INTEGRATE_PROFILE=1) over the integrands Integrate fails to close,
 * this stage is essentially the entire cost: on
 * `Sqrt[Sin[x]]/(Sin[x]^2 + 1)` it is 25.05 s of a 25.06 s cascade -- 100.0% --
 * while the ten stages ahead of it together cost 0.003 s. So the cascade is
 * NOT mis-ordered (the cheap exact methods are already first and are free);
 * one stage is unbounded.
 *
 * THE COST HAS TWO SOURCES, and the cascade pays both. try_derivdivides sends a
 * pseudo-elliptic integrand down the direct-only path but everything else to
 * integrate_derivdivides_full, so Pass 2's Eliminate/Solve search does run here
 * for most integrands. And Pass 1 is not cheap either: try_direct_kernel ->
 * integrate_in -> Integrate[qu, u] re-enters the WHOLE cascade once per candidate
 * kernel (the cascade switch runs at every depth), so a kernel list of n buys n
 * full descents, each able to fan out again. The per-candidate and per-stage
 * CPU budgets below bound the cascade's share of both; this deadline (armed from
 * Integrate's TimeConstraint by integrate_arm_budget in integrate.c) bounds both
 * on every surface that sets one, which is why it is absolute -- set once at the outermost entry, so every nested
 * re-entry inherits the same cutoff. A per-call budget would be multiplied by
 * the fan-out, i.e. by the very thing being bounded.
 * ---------------------------------------------------------------------- */
static double dd_deadline = HUGE_VAL;

/* Per-candidate budget (seconds) of the AUTOMATIC cascade; 0 = none (the
 * explicit Method -> "DerivativeDivides" surface).  The outermost frame gives
 * each candidate kernel its own deadline, min(dd_deadline, now + budget), which
 * every nested frame and sub-integral inherits: a kernel whose substitution does
 * not close almost at once is not the substitution this stage exists for, and
 * the decision procedures later in the cascade (Trager, Bronstein, ...) must not
 * wait behind it (stress run 2026-11-12: 89.7 s of a 90 s cascade spent here
 * on integrands Bronstein closes in 0.05 s). */
#define DD_CASCADE_CANDIDATE_SECONDS 0.5
static double dd_candidate_budget = 0.0;

/* ... and a TOTAL for the stage, CPU seconds over all candidates of the
 * outermost cascade frame.  Per candidate alone, many kernels times two passes
 * times the (then) load-scaled backstop added up: 85 s on 259 tan-elem-32, a large
 * trig integrand RischTranscendental closes in 4.7 s, before the cascade
 * reached it.  CPU time, so the cutoff does not move with the machine's load. */
#define DD_CASCADE_TOTAL_SECONDS 3.0
static double dd_stage_cpu_deadline = HUGE_VAL;

/* Every budget of this stage is CPU time of this process (mth_cpu_seconds),
 * not elapsed time: the TimeConstraint deadline (dd_deadline), the per-candidate
 * one and the stage total.  Measured in elapsed time they made the ANSWER depend
 * on what else the machine was running: Integrate[2/(2 + a + E^(2 x))^(1/3), x]
 * closes here in 0.16 s with a 114-leaf form, but on a loaded machine (or a slow
 * CI runner) the candidate crossed its wall-clock budget, was abandoned, and
 * Trager answered with a 253-leaf RootSum (integrate_cascade_trager_bronstein_
 * tests:166, flaky on CI).  Other processes do not consume this one's CPU time,
 * so every cutoff is a property of the integrand.  A sub-evaluation is bounded
 * by Internal`CPUTimeConstrained on the same clock (dd_eval_bounded), so no
 * elapsed-time piece -- a load-scaled nested budget or a wall backstop -- is
 * needed any more. */
static double dd_cpu_seconds(void) { return mth_cpu_seconds(); }

static bool   dd_expired(void);

/* CPU seconds left in the budget, for bounding a single sub-evaluation; 0 when
 * unbounded (so callers pass no constraint wrapper at all). */
static double dd_remaining(void) {
    if (dd_deadline >= HUGE_VAL) return 0.0;
    double left = dd_deadline - dd_cpu_seconds();
    return left > 0.0 ? left : 0.001;      /* expired: ask for the minimum */
}

/* Evaluate `call` under what is left of the budget.  REQUIRED for the Eliminate/
 * Solve relation: it is ONE evaluation that can run for tens of seconds without
 * re-entering the cascade, so no between-stages check can bound it -- measured,
 * `TimeConstraint -> 3` let an integrand run 40 s because a single Eliminate call
 * consumed 37 of them. Consumes `call`; returns NULL when the budget is spent. */
static Expr* dd_eval_bounded(Expr* call) {
    double left = dd_remaining();
    if (left <= 0.0) return eval_take(call);          /* unbounded */
    Expr* guarded = expr_new_function(
        expr_new_symbol(SYM_CPUTimeConstrained),
        (Expr*[]){ call, expr_new_real(left), expr_new_symbol(SYM_DollarAborted) }, 3);
    Expr* out = eval_take(guarded);                   /* consumes guarded */
    if (out && out->type == EXPR_SYMBOL
        && out->data.symbol.name == SYM_DollarAborted) {
        expr_free(out);
        return NULL;
    }
    return out;
}

/* Armed by integrate_arm_budget (integrate.c) once per user-level integral --
 * it dedupes the evaluator's fixed-point re-entries, which would otherwise
 * multiply the budget by the number of passes (measured, `TimeConstraint -> 3`
 * let a case run 30 s over ten passes).  The epoch of the arming top-level
 * evaluation is recorded so a deadline from an earlier evaluation is dropped
 * (dd_drop_stale_deadline). */
static uint64_t dd_budget_epoch = 0;
static bool     dd_budget_epoch_set = false;
static double   dd_armed_deadline = HUGE_VAL;   /* the TimeConstraint's own cutoff */

void integrate_derivdivides_set_budget(double seconds) {
    uint64_t ep = eval_toplevel_id();
    dd_budget_epoch = ep;
    dd_budget_epoch_set = true;
    dd_armed_deadline = (seconds > 0.0 && seconds < HUGE_VAL)
                            ? dd_cpu_seconds() + seconds : HUGE_VAL;
    dd_deadline = dd_armed_deadline;
}

/* A deadline armed for an EARLIER top-level evaluation is stale: an explicit
 * Method -> "DerivativeDivides" without TimeConstraint arms nothing, and must not
 * inherit the previous Automatic call's (long expired) cutoff.  Called by the
 * outermost frame of every descent. */
static void dd_drop_stale_deadline(void) {
    /* Re-derived, not just dropped: a timeout that unwound a candidate left
     * dd_deadline at that candidate's (narrower) cutoff. */
    dd_deadline = (!dd_budget_epoch_set || dd_budget_epoch != eval_toplevel_id())
                      ? HUGE_VAL : dd_armed_deadline;
}

static bool dd_expired(void) {
    return dd_deadline < HUGE_VAL && dd_cpu_seconds() >= dd_deadline;
}

/* Canonical integrands already attempted in the current top-level descent.
 * Valid while dd_depth > 0; freed by the outermost frame on exit. */
static ExprVec dd_seen = { NULL, 0, 0 };

/* Canonical key for (f, x): f with the integration variable renamed to a
 * fixed sentinel, so integrands that differ only in their (gensym'd) variable
 * name compare equal.  Returns an owned Expr the caller must free. */
static Expr* dd_canon_key(const Expr* f, const Expr* x) {
    Expr* sentinel = expr_new_symbol("Integrate`DerivativeDivides`$var");
    Expr* key = replace_one(expr_copy((Expr*)f), x, sentinel); /* consumes copy */
    expr_free(sentinel);
    return key;
}

/* True iff `key` was already attempted in this descent. */
static bool dd_seen_contains(const Expr* key) {
    if (!key) return false;
    for (size_t i = 0; i < dd_seen.n; i++)
        if (expr_eq(dd_seen.items[i], (Expr*)key)) return true;
    return false;
}

/* Fresh-symbol counter so nested substitutions never collide.  The names are
 * needed only for the length of one top-level descent (every answer is
 * substituted back to x before it leaves), so the outermost frame resets the
 * counter on exit and the next descent reuses u$0, y$0, ...  A counter that ran
 * for the whole session interned two new symbols per kernel tried, and the
 * symbol table grew without bound (~2 KB per Integrate[x E^x, x]). */
static unsigned long dd_sym_counter = 0;

static void fresh_uy(Expr** u, Expr** y) {
    char nu[80], ny[80];
    snprintf(nu, sizeof(nu), "Integrate`DerivativeDivides`u$%lu", dd_sym_counter);
    snprintf(ny, sizeof(ny), "Integrate`DerivativeDivides`y$%lu", dd_sym_counter);
    dd_sym_counter++;
    *u = expr_new_symbol(nu);
    *y = expr_new_symbol(ny);
}

/* ---------------------------------------------------------------------- */
/* Strategy 1: direct quotient                                            */
/* ---------------------------------------------------------------------- */

/* If `w` is a pure unit root of the integration variable, w = x^(1/n)
 * (n >= 2), return n; else 0.  For such a kernel the substitution u = x^(1/n)
 * inverts cleanly as x = u^n, which lets the direct-quotient strategy replace
 * the residual x that a bare w -> u leaves behind (e.g. Sqrt[x + Sqrt[x]] with
 * kernel Sqrt[x] gives 2 u Sqrt[u + x]; closing x -> u^2 yields the clean
 * 2 u Sqrt[u + u^2], keeping the antiderivative in the integrand's own radical
 * Sqrt[x + Sqrt[x]] rather than introducing x^(1/4) generators). */
static int64_t kernel_root_degree(const Expr* w, const Expr* x) {
    if (!w || w->type != EXPR_FUNCTION) return 0;
    if (!head_is((Expr*)w, SYM_Power) || w->data.function.arg_count != 2) return 0;
    if (!expr_eq(w->data.function.args[0], (Expr*)x)) return 0;
    const Expr* e = w->data.function.args[1];
    if (e->type == EXPR_FUNCTION && head_is((Expr*)e, SYM_Rational)
        && e->data.function.arg_count == 2) {
        const Expr* a = e->data.function.args[0];
        const Expr* b = e->data.function.args[1];
        if (a->type == EXPR_INTEGER && b->type == EXPR_INTEGER
            && a->data.integer == 1 && b->data.integer >= 2)
            return b->data.integer;
    }
    return 0;
}

/* If `a` is linear in x, a = c x + d with c != 0 and c, d free of x, set *c and
 * *d (owned) and return true.  Borrows a and x. */
static bool dd_linear_in(const Expr* a, const Expr* x, Expr** c, Expr** d) {
    Expr* cc = deriv_dx(a, x);
    if (!cc || is_lit_zero(cc) || !expr_free_of(cc, x)) { if (cc) expr_free(cc); return false; }
    Expr* dd = eval_take(mk_fn1("Expand", mk_fn2("Plus", expr_copy((Expr*)a),
                      mk_fn2("Times", mk_int(-1), mk_fn2("Times", expr_copy(cc), expr_copy((Expr*)x))))));
    if (!dd || !expr_free_of(dd, x)) { expr_free(cc); if (dd) expr_free(dd); return false; }
    *c = cc; *d = dd;
    return true;
}

/* The inverse x = w^-1(u) of an exponential kernel w = E^(c x + d):
 * x = (Log[u] - d)/c.  Returns NULL for any other kernel.
 *
 * The direct quotient replaces w by u structurally, so it leaves x behind in
 * every other power of the same exponential: with w = E^x the quotient of
 * E^x Log[E^(2 x) - E^x - 1] is Log[E^(2 x) - u - 1], and the method declined an
 * integrand that is h(u) u' by construction.  Substituting x = Log[u] afterwards
 * turns E^(2 x) into u^2 (E^(k Log[u]) evaluates to u^k).
 *
 * Exponential kernels only.  Inverting a linear kernel c x + d as well was
 * tried and is harmful: it is a mere shift, which the later stages do anyway,
 * and it rewrote Log[-u] - Log[u] over w = 1 + u into Log[1 - w] - Log[-1 + w],
 * which evaluates to the constant I Pi -- true on one half-line only, and
 * PossibleZeroQ's samples did not see the other.  Log kernels (x = E^u) would
 * trade an algebraic integrand for an exponential one, which is no reduction.
 * Borrows w, x and u. */
/* > 0 while an explicit DerivativeDivides request (Method -> "DerivativeDivides",
 * a pinned Substitution, or Integrate`DerivativeDivides) is running, including
 * the Integrate calls nested inside it.  The exponential inverse is used only
 * then: in the Automatic cascade it closes integrands that the later stages
 * already close with a smaller answer (2/(2 + a + E^(2 x))^(1/3): 253 leaves
 * instead of 114).  A counter, restored across a TimeConstrained unwind. */
static int dd_explicit_depth = 0;

static Expr* kernel_inverse(const Expr* w, const Expr* x, const Expr* u) {
    Expr *c = NULL, *d = NULL;
    if (dd_explicit_depth <= 0) return NULL;
    if (!w || w->type != EXPR_FUNCTION) return NULL;
    if (!(head_is((Expr*)w, SYM_Power) && w->data.function.arg_count == 2
          && w->data.function.args[0]->type == EXPR_SYMBOL
          && w->data.function.args[0]->data.symbol.name == SYM_E))
        return NULL;
    if (!dd_linear_in(w->data.function.args[1], x, &c, &d)) return NULL;
    /* (Log[u] - d)/c */
    return eval_take(mk_fn2("Times",
                            mk_fn2("Plus", mk_fn1("Log", expr_copy((Expr*)u)),
                                   mk_fn2("Times", mk_int(-1), d)),
                            mk_fn2("Power", c, mk_int(-1))));
}

/* Does `e` mention the symbol `u`?  A plain structural test -- expr_free_of()
 * in this file is the derivative-based one, which is far more than needed here
 * and would evaluate D[] on every node of the walk. */
static bool dd_contains_sym(const Expr* e, const Expr* u) {
    if (!e || !u || u->type != EXPR_SYMBOL) return false;
    if (e->type == EXPR_SYMBOL) return e->data.symbol.name == u->data.symbol.name;
    if (e->type != EXPR_FUNCTION) return false;
    if (dd_contains_sym(e->data.function.head, u)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (dd_contains_sym(e->data.function.args[i], u)) return true;
    return false;
}

/* Does `e` contain Log[u] as a subexpression?  Structural. */
static bool dd_contains_log_of(const Expr* e, const Expr* u) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    if (head_is((Expr*)e, SYM_Log) && e->data.function.arg_count == 1
        && e->data.function.args[0]->type == EXPR_SYMBOL
        && e->data.function.args[0]->data.symbol.name == u->data.symbol.name)
        return true;
    if (dd_contains_log_of(e->data.function.head, u)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (dd_contains_log_of(e->data.function.args[i], u)) return true;
    return false;
}

/* Does `e` contain E^(c u + d), an exponential linear in u?  An integrand
 * written in u can only get one from the inverse x = E^u of a Log kernel:
 * E^(Log[x]) itself evaluates to x. */
static bool dd_contains_exp_linear_in(const Expr* e, const Expr* u) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    if (head_is((Expr*)e, SYM_Power) && e->data.function.arg_count == 2
        && e->data.function.args[0]->type == EXPR_SYMBOL
        && e->data.function.args[0]->data.symbol.name == SYM_E
        && dd_contains_sym(e->data.function.args[1], u)) {
        Expr *c = NULL, *d = NULL;
        if (dd_linear_in(e->data.function.args[1], u, &c, &d)) {
            expr_free(c); expr_free(d);
            return true;
        }
    }
    if (dd_contains_exp_linear_in(e->data.function.head, u)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (dd_contains_exp_linear_in(e->data.function.args[i], u)) return true;
    return false;
}

/* Is w = E^(c x + d) (kind 1) or Log[c x + d] (kind 2)?  0 otherwise. */
static int dd_invertible_kernel_kind(const Expr* w, const Expr* x) {
    Expr *c = NULL, *d = NULL;
    const Expr* arg;
    int kind;
    if (!w || w->type != EXPR_FUNCTION) return 0;
    if (head_is((Expr*)w, SYM_Power) && w->data.function.arg_count == 2
        && w->data.function.args[0]->type == EXPR_SYMBOL
        && w->data.function.args[0]->data.symbol.name == SYM_E) {
        arg = w->data.function.args[1]; kind = 1;
    } else if (head_is((Expr*)w, SYM_Log) && w->data.function.arg_count == 1) {
        arg = w->data.function.args[0]; kind = 2;
    } else return 0;
    if (!dd_linear_in(arg, x, &c, &d)) return 0;
    expr_free(c); expr_free(d);
    return kind;
}

/* For a power kernel w = x^d, replace every x^n with d | n by u^(n/d) -- an
 * identity, (x^d)^(n/d) = x^n for integer n/d -- rebuilding (nodes are
 * shared, never written through).  A bare x or an x^n with d not dividing n
 * is left, so the caller's free-of-x test still rejects a kernel that does
 * not eliminate x.  Consumes e; returns the owned, unevaluated result. */
static Expr* dd_subst_power_kernel(Expr* e, const Expr* x, int64_t d, const Expr* u) {
    if (!e || e->type != EXPR_FUNCTION) return e;
    int64_t n = dd_integer_power_of(e, x);
    if (n != 0 && n % d == 0) {
        expr_free(e);
        return mk_fn2("Power", expr_copy((Expr*)u), mk_int(n / d));
    }
    size_t na = e->data.function.arg_count;
    Expr** args = malloc((na ? na : 1) * sizeof(Expr*));
    bool any = false;
    for (size_t i = 0; i < na; i++) {
        Expr* a = e->data.function.args[i];
        args[i] = dd_subst_power_kernel(expr_copy(a), x, d, u);
        if (args[i] != a) any = true;
    }
    if (!any) {
        for (size_t i = 0; i < na; i++) expr_free(args[i]);
        free(args);
        return e;
    }
    Expr* out = expr_new_function(expr_copy(e->data.function.head), args, na);
    free(args);
    expr_free(e);
    return out;
}

/* A substitution kernel u = Tan[l] / Cot[l] (l linear in x) wraps the real
 * line round at every pole of the kernel, so the back-substituted G(u(x)) jumps
 * there even where the integrand is smooth: Integrate[h(Tan[x]) Sec[x]^2, x]
 * gave ArcTan[Sqrt[2] Tan[x]]/Sqrt[2]-type answers with a jump at every
 * Pi/2 + k Pi.  The Jeffrey-Rich correction Weierstrass applies to its own
 * Tan[x/2] (integrate_jeffrey_backsub_correction) repairs any such kernel.
 * Returns the owned correction term, or NULL (no Tan/Cot kernel, no jump, or
 * a jump that cannot be computed -- a genuine singularity). */
static Expr* dd_backsub_correction(Expr* G, Expr* u, const Expr* w, const Expr* x) {
    if (!head_is((Expr*)w, SYM_Tan) && !head_is((Expr*)w, SYM_Cot)) return NULL;
    Expr* corr = integrate_jeffrey_backsub_correction(G, u, (Expr*)w, (Expr*)x);
    if (corr && corr->type == EXPR_INTEGER && corr->data.integer == 0) {
        expr_free(corr);
        return NULL;
    }
    return corr;
}

/* r + corr (corr consumed; NULL means none).  The correction is added AFTER
 * the differentiate-back check: Floor' vanishes almost everywhere, but its
 * symbolic derivative is a Piecewise that only obscures the check. */
static Expr* dd_add_correction(Expr* r, Expr* corr) {
    if (!corr) return r;
    return eval_take(mk_fn2("Plus", r, corr));
}

/* Try kernel `w` via  q = Cancel[Together[f / D[w, x]]]; q /. w -> u.
 * Returns a verified antiderivative or NULL.  Borrows everything. */
static Expr* try_direct_kernel(const Expr* f, const Expr* x, const Expr* w) {
    Expr* du = deriv_dx(w, x);
    if (!du || is_lit_zero(du)) { if (du) expr_free(du); return NULL; }

    /* q = Cancel[Together[f * du^-1]] */
    Expr* quot = mk_fn2("Times", expr_copy((Expr*)f),
                        mk_fn2("Power", du, mk_int(-1)));   /* consumes du */
    Expr* q = cancel_together(quot);
    if (!q) return NULL;

    Expr* u; Expr* y; fresh_uy(&u, &y);
    Expr* qu = replace_one(q, w, u);                        /* consumes q */

    /* Cancel[Together[...]] can absorb a sum kernel into a larger sum, so w is
     * no longer a subexpression of q and w -> u leaves x behind: with
     * w = 1 + (1 + x) Log[x]^2, f/w' is 1/(1 + (1 + x) Log[x]^2 + w^(2/3)).
     * Substituting before the quotient is formed keeps w whole:
     * (f /. w -> u)/(w' /. w -> u) cancels to 1/(u + u^(2/3)).  It was a
     * constant factor that kept the kernel visible (3 w + 3 w^(2/3) is a
     * product), so the same integrand closed with a factor 1/3 and not without
     * it.  Differentiate-back still gates the result. */
    if (qu && !expr_free_of(qu, x) && head_is((Expr*)w, SYM_Plus)) {
        /* ReplaceRepeated, not ReplaceAll: a sub-sum match at one level stops
         * ReplaceAll descending into that level's other terms, which can hold
         * w whole (inside w^(2/3), x^2 w) */
        Expr* fu  = replace_all_repeated(expr_copy((Expr*)f), w, u);
        Expr* du2 = deriv_dx(w, x);
        Expr* duu = du2 ? replace_all_repeated(du2, w, u) : NULL;   /* consumes du2 */
        Expr* q2  = (fu && duu)
                  ? cancel_together(mk_fn2("Times", fu, mk_fn2("Power", duu, mk_int(-1))))
                  : NULL;                                    /* consumes fu, duu */
        if (!(fu && duu)) { if (fu) expr_free(fu); if (duu) expr_free(duu); }
        if (q2 && expr_free_of(q2, x)) { expr_free(qu); qu = q2; }
        else if (q2) expr_free(q2);
    }


    /* A power kernel w = x^d: the quotient mentions x^n, d | n, not w itself
     * (x/Sqrt[1 - x^4] over w = x^2 leaves 1/(2 Sqrt[1 - x^4])). */
    if (qu && !expr_free_of(qu, x)) {
        int64_t d = dd_integer_power_of(w, x);
        if (d >= 2) {
            Expr* s2 = dd_subst_power_kernel(expr_copy(qu), x, d, u);
            Expr* q2 = s2 ? cancel_together(s2) : NULL;
            if (q2 && expr_free_of(q2, x)) { expr_free(qu); qu = q2; }
            else if (q2) expr_free(q2);
        }
    }

    /* A bare w -> u can leave the variable behind when w is a root of x (the
     * radicand still mentions x, e.g. Sqrt[x + Sqrt[x]] -> 2 u Sqrt[u + x]).
     * For a unit root w = x^(1/n) the inverse x = u^n closes the substitution
     * without introducing foreign radical generators; differentiate-back still
     * gates correctness. */
    if (qu && !expr_free_of(qu, x)) {
        int64_t n = kernel_root_degree(w, x);
        if (n >= 2) {
            Expr* upow = mk_fn2("Power", expr_copy(u), mk_int(n));
            qu = replace_one(qu, x, upow);                  /* consumes qu */
            expr_free(upow);
            /* PowerExpand collapses the (u^n)^(p/n) powers the x -> u^n
             * substitution creates (e.g. from x^(5/2) -> (u^2)^(5/2)) down to
             * u^p, under u = x^(1/n) >= 0 (the integration-positivity
             * convention).  It leaves genuine radicals of polynomials in u --
             * Sqrt[u^2 + u] etc. -- untouched, so the reduced integrand stays a
             * clean function of the integrand's own radical.  differentiate-back
             * against the original f re-verifies, so a branch-crossing expansion
             * is rejected rather than trusted. */
            if (qu) qu = eval_take(mk_fn1("PowerExpand", qu));
        } else {
            Expr* inv = kernel_inverse(w, x, u);
            if (inv) {
                qu = replace_one(qu, x, inv);               /* consumes qu */
                expr_free(inv);
                if (qu) qu = cancel_together(qu);
                /* The inverse must ELIMINATE x, not rename it: E^(2 x) -> u^2
                 * is a reduction, but a bare x left over becomes Log[u], and
                 * x -> Log[u] is then a change of variable that applies to every
                 * exponential integrand and simplifies none of them (it turned
                 * (1 + 5 x^2 + E^x (...))/Sqrt[E^x + x], which no kernel divides,
                 * into a "derivative-divides" close by the whole cascade on
                 * Log[u]^2 ... Sqrt[u + Log[u]]).  So a Log[u] in the reduced
                 * integrand declines the kernel. */
                if (qu && dd_contains_log_of(qu, u)) { expr_free(qu); qu = NULL; }
            }
        }
    }

    Expr* result = NULL;
    if (qu && expr_free_of(qu, x)) {
        Expr* G = integrate_in(qu, u);
        if (G) {
            Expr* corr = dd_backsub_correction(G, u, w, x);
            Expr* r = replace_one(G, u, w);                 /* consumes G */
            if (r && differentiates_back(r, f, x)) {
                result = dd_add_correction(r, corr);
                corr = NULL;
            } else if (r) {
                expr_free(r);
            }
            if (corr) expr_free(corr);
        }
    }
    if (qu) expr_free(qu);
    expr_free(u); expr_free(y);
    return result;
}


/* ---------------------------------------------------------------------- */
/* Strategy 2: Eliminate / Solve with branch selection                    */
/* ---------------------------------------------------------------------- */

/* --- Gate: the degree of the reduced integrand over Q(u) -------------------
 *
 * When f and w are ALGEBRAIC in x (built from x and constants by Plus, Times
 * and powers with rational exponents) they live in the function field
 * K = Q(x)(r_1, ..., r_k) of the radicals r_i = b_i^(1/q_i), of degree
 * [K : Q(x)] <= D = prod q_i over Q(x).  The Eliminate relation computed below
 * is the minimal polynomial of the reduced integrand g = f/w' over Q(u), u = w,
 * and its degree in Dt[y] is
 *     n = [Q(u, g) : Q(u)].
 * A substitution with n > D trades an integrand of algebraic degree <= D for
 * one of degree n over the new variable: it makes the integral harder, never
 * easier, so it is not a derivative-divides substitution.  The ones this
 * strategy exists for have n = 1 or 2 (u = Sqrt[x] and Sqrt[1 + Sqrt[x]]:
 * n = 1; u = x^4 over x^3 Sqrt[1 + x^2] Sqrt[1 - x^2]: n = 2 <= D = 4).
 *
 * Every point of the auxiliary-radical variety over u = u0 satisfies P(g, u0)
 * = 0 for the minimal relation P in Q[G, u] (P has rational coefficients, so
 * it holds on every conjugate component too).
 *
 * Measuring n is cheap even when the relation is not.  On a fibre u = u0 the
 * system {G == g, u0 == w} is zero-dimensional, and its eliminant in G has one
 * root per distinct value of g over the points of the curve where w = u0 --
 * n of them for a generic u0, at most n for any u0 (fibres only merge at a
 * branch point and lose the points at a pole of g).  A fixed rational u0
 * therefore never over-counts, so the gate can only decline a kernel whose n
 * really exceeds D; a non-radical eliminant is reduced to its squarefree part
 * first.
 *
 * Measured on x^4/(1 - x Sqrt[x^2 + 1] Sqrt[1 - x^2 - Sqrt[x^2 + 1]]) (D = 4):
 * the fibre probes of all eleven kernels take 1-30 ms and give n = 4, 8, 12,
 * 16.  The full relations of the n = 12, 16 kernels (x^4, x Sqrt[..] Sqrt[..],
 * 1 - x Sqrt[..] Sqrt[..]) each ran for minutes and >1 GB inside Eliminate;
 * the n = 8 kernels (x^2, 1 + x^2, 1 - x^2 - Sqrt[1 + x^2]) finished their
 * Eliminate in <1.5 s and then spent 13-16 s each in Solve + Cancel on
 * nested-radical branches of degree-23 polynomials, none of them usable.
 * Transcendental f or w (no curve, an infinite fibre) are not gated and keep
 * the deadline as their only bound. */

/* Reads a numeric exponent as p/q (q > 0); false for anything else. */
static bool dd_rational_exponent(const Expr* e, int64_t* p, int64_t* q) {
    if (e->type == EXPR_INTEGER) { *p = e->data.integer; *q = 1; return true; }
    if (head_is((Expr*)e, SYM_Rational) && e->data.function.arg_count == 2
        && e->data.function.args[0]->type == EXPR_INTEGER
        && e->data.function.args[1]->type == EXPR_INTEGER
        && e->data.function.args[1]->data.integer > 0) {
        *p = e->data.function.args[0]->data.integer;
        *q = e->data.function.args[1]->data.integer;
        return true;
    }
    return false;
}

/* Distinct radical bases of x, each with the lcm of its root indices. */
typedef struct { const Expr** base; int64_t* q; size_t n, cap; } DDRadicals;

static int64_t dd_gcd64(int64_t a, int64_t b) {
    while (b) { int64_t t = a % b; a = b; b = t; }
    return a;
}

/* Records the radicals of e in R.  False when e is not algebraic in x (a
 * transcendental head on an x-term, a symbolic or inexact exponent). */
static bool dd_collect_radicals(const Expr* e, const Expr* x, DDRadicals* R) {
    if (expr_free_of(e, x) || expr_eq((Expr*)e, (Expr*)x)) return true;
    if (e->type != EXPR_FUNCTION) return false;
    if (head_is((Expr*)e, SYM_Plus) || head_is((Expr*)e, SYM_Times)) {
        for (size_t i = 0; i < e->data.function.arg_count; i++)
            if (!dd_collect_radicals(e->data.function.args[i], x, R)) return false;
        return true;
    }
    if (!head_is((Expr*)e, SYM_Power) || e->data.function.arg_count != 2) return false;
    const Expr* b = e->data.function.args[0];
    int64_t p, q;
    if (!dd_rational_exponent(e->data.function.args[1], &p, &q)) return false;
    if (!dd_collect_radicals(b, x, R)) return false;
    if (q == 1) return true;
    for (size_t i = 0; i < R->n; i++)
        if (expr_eq((Expr*)R->base[i], (Expr*)b)) {
            int64_t g = dd_gcd64(R->q[i], q);
            if (R->q[i] / g <= INT64_C(1) << 20) R->q[i] = R->q[i] / g * q;
            return true;
        }
    if (R->n == R->cap) {
        R->cap = R->cap ? 2 * R->cap : 4;
        R->base = realloc(R->base, R->cap * sizeof(*R->base));
        R->q    = realloc(R->q, R->cap * sizeof(*R->q));
    }
    R->base[R->n] = b;                 /* borrowed */
    R->q[R->n++]  = q;
    return true;
}

/* Fibre point of the probe (any rational works; see above). */
#define DD_FIBRE_U0_NUM 17
#define DD_FIBRE_U0_DEN 11

/* True iff f, w are algebraic in x and the reduced integrand f/w' has degree
 * n > D over Q(w) (see above).  Borrows everything; false whenever the probe
 * is inconclusive, so the full strategy then runs as before. */
static bool dd_substitution_raises_degree(const Expr* f, const Expr* x,
                                          const Expr* w) {
    DDRadicals R = { NULL, NULL, 0, 0 };
    bool algebraic = dd_collect_radicals(f, x, &R) && dd_collect_radicals(w, x, &R);
    double D = 1.0;
    for (size_t i = 0; algebraic && i < R.n; i++) D *= (double)R.q[i];
    free(R.base); free(R.q);
    if (!algebraic) return false;

    Expr* dw = deriv_dx(w, x);
    if (!dw || is_lit_zero(dw)) { if (dw) expr_free(dw); return false; }
    Expr* g = cancel_together(mk_fn2("Times", expr_copy((Expr*)f),
                                     mk_fn2("Power", dw, mk_int(-1))));
    if (!g) return false;

    Expr* G = expr_new_symbol("Integrate`DerivativeDivides`G$fibre");
    Expr* u0 = mk_fn2("Rational", mk_int(DD_FIBRE_U0_NUM), mk_int(DD_FIBRE_U0_DEN));
    Expr* eqns = expr_new_function(expr_new_symbol(SYM_List), (Expr*[]){
        mk_fn2("Equal", expr_copy(G), g),
        mk_fn2("Equal", u0, expr_copy((Expr*)w)) }, 2);
    Expr* vars = expr_new_function(expr_new_symbol(SYM_List),
                                   (Expr*[]){ expr_copy((Expr*)x) }, 1);
    int saved_quiet = eliminate_suppress_messages;
    eliminate_suppress_messages = 1;
    Expr* rel = dd_eval_bounded(mk_fn2("Eliminate", eqns, vars));
    eliminate_suppress_messages = saved_quiet;

    bool raises = false;
    if (rel && head_is(rel, SYM_Equal) && rel->data.function.arg_count == 2) {
        /* degree in G of the squarefree part of p = lhs - rhs:
         * Exponent[p, G] - Exponent[PolynomialGCD[p, D[p, G]], G] */
        Expr* p = mk_fn2("Plus", expr_copy(rel->data.function.args[0]),
                         mk_fn2("Times", mk_int(-1),
                                expr_copy(rel->data.function.args[1])));
        Expr* call = mk_fn2("Plus",
            mk_fn2(SYM_Exponent, expr_copy(p), expr_copy(G)),
            mk_fn2("Times", mk_int(-1),
                mk_fn2(SYM_Exponent,
                    mk_fn2(SYM_PolynomialGCD, expr_copy(p),
                           mk_fn2("D", expr_copy(p), expr_copy(G))),
                    expr_copy(G))));
        expr_free(p);
        Expr* n = dd_eval_bounded(call);
        if (n && n->type == EXPR_INTEGER && (double)n->data.integer > D)
            raises = true;
        if (n) expr_free(n);
    }
    if (rel) expr_free(rel);
    expr_free(G);
    return raises;
}

/* Try kernel `w` via the differential Eliminate/Solve relation.  Iterates the
 * Solve branches and returns the first that differentiates back to f, or NULL.
 * Borrows everything.  May emit Eliminate ::ifun / ::alg diagnostics. */
static Expr* try_eliminate_kernel(const Expr* f, const Expr* x, const Expr* w) {
    /* Decline before the relation is computed: it is the expensive step, and
     * a substitution of higher algebraic degree is never usable. */
    if (dd_substitution_raises_degree(f, x, w)) return NULL;
    Expr* u; Expr* y; fresh_uy(&u, &y);
    Expr* dtx = mk_fn1("Dt", expr_copy((Expr*)x));
    Expr* dtu = mk_fn1("Dt", expr_copy(u));
    Expr* dty = mk_fn1("Dt", expr_copy(y));

    /* eqns = { Dt[y] == f Dt[x], u == w, Dt[u == w] } */
    Expr* eq1 = mk_fn2("Equal", expr_copy(dty),
                       mk_fn2("Times", expr_copy((Expr*)f), expr_copy(dtx)));
    Expr* eq2 = mk_fn2("Equal", expr_copy(u), expr_copy((Expr*)w));
    Expr* eq3 = mk_fn1("Dt", mk_fn2("Equal", expr_copy(u), expr_copy((Expr*)w)));
    Expr* eqns = expr_new_function(expr_new_symbol(SYM_List),
                                   (Expr*[]){ eq1, eq2, eq3 }, 3);
    /* vars = { x, Dt[x] } */
    Expr* vars = expr_new_function(expr_new_symbol(SYM_List),
                                   (Expr*[]){ expr_copy((Expr*)x), expr_copy(dtx) }, 2);

    /* Eliminate runs as a private sub-step here; mute its advisory ::ifun /
     * ::alg / ::nlin diagnostics so the user never sees branch caveats for an
     * elimination they did not request. */
    int saved_quiet = eliminate_suppress_messages;
    eliminate_suppress_messages = 1;
    /* Bounded: a single Eliminate on a radical relation can run for tens of
     * seconds without re-entering the cascade, so this is the one place a
     * between-stages deadline check cannot reach. */
    Expr* rel = dd_eval_bounded(mk_fn2("Eliminate", eqns, vars)); /* consumes eqns, vars */
    eliminate_suppress_messages = saved_quiet;

    Expr* result = NULL;
    /* Eliminate must have produced an equation, not bailed back unevaluated. */
    if (rel && head_is(rel, SYM_Equal)) {
        Expr* sol = dd_eval_bounded(mk_fn2("Solve", expr_copy(rel), expr_copy(dty)));
        if (sol) {
            /* gs = Cancel[ PowerExpand[ Factor //@ (Dt[y] /. sol) ] / Dt[u] ] */
            Expr* dvals = eval_take(internal_replace_all(
                (Expr*[]){ expr_copy(dty), expr_copy(sol) }, 2));
            Expr* fac = dvals ? eval_take(mk_fn2("MapAll",
                                expr_new_symbol(SYM_Factor), dvals)) : NULL;
            Expr* pe  = fac ? eval_take(mk_fn1("PowerExpand", fac)) : NULL;
            Expr* gs  = pe ? cancel_together(mk_fn2("Times", pe,
                                mk_fn2("Power", expr_copy(dtu), mk_int(-1)))) : NULL;

            if (gs) {
                /* gs is a List (one entry per branch) or a single expr. */
                size_t nb = (head_is(gs, SYM_List)) ? gs->data.function.arg_count : 1;
                int winv = dd_invertible_kernel_kind(w, x);
                for (size_t b = 0; b < nb && !result; b++) {
                    Expr* g = head_is(gs, SYM_List)
                            ? gs->data.function.args[b] : gs;
                    if (!expr_free_of(g, x))   continue;
                    if (!expr_free_of(g, dtx)) continue;
                    if (!expr_free_of(g, dtu)) continue;
                    /* A branch that is the kernel's inverse in disguise -- x =
                     * Log[u] for w = E^(c x + d), x = E^u for w = Log[c x + d] --
                     * renames x rather than eliminating it (see the guard in
                     * try_direct_kernel): Sqrt[x + Log[x]] over u = Log[x] is
                     * Sqrt[E^u + u] E^u, no simpler than the integrand. */
                    if (winv == 1 && dd_contains_log_of(g, u)) continue;
                    if (winv == 2 && dd_contains_exp_linear_in(g, u)) continue;
                    if (dd_expired()) break;
                    Expr* G = integrate_in(g, u);
                    if (!G) continue;
                    Expr* corr = dd_backsub_correction(G, u, w, x);
                    Expr* r = replace_one(G, u, w);          /* consumes G */
                    if (r && differentiates_back(r, f, x)) {
                        result = dd_add_correction(r, corr);
                        corr = NULL;
                    } else if (r) expr_free(r);
                    if (corr) expr_free(corr);
                }
                expr_free(gs);
            }
        }
        if (sol) expr_free(sol);
    }
    if (rel) expr_free(rel);
    expr_free(dtx); expr_free(dtu); expr_free(dty);
    expr_free(u); expr_free(y);
    return result;
}

/* ---------------------------------------------------------------------- */
/* Core driver                                                            */
/* ---------------------------------------------------------------------- */

/* `use_eliminate` selects whether the (diagnostic-emitting, more thorough)
 * Eliminate/Solve strategy is attempted in addition to the direct one.
 *
 * `forced_kernel`, when non-NULL, pins the substitution: instead of collecting
 * and trialing every x-dependent subexpression, only that single kernel u(x) is
 * attempted.  Used by the explicit
 * `Method -> {"DerivativeDivides", "Substitution" -> u}` option. */
static Expr* dd_core(Expr* f, Expr* x, bool use_eliminate,
                     const Expr* forced_kernel) {
    if (x->type != EXPR_SYMBOL) return NULL;
    if (expr_free_of(f, x))      return NULL;   /* nothing to integrate in x */
    if (dd_depth >= DD_MAX_DEPTH) return NULL;
    if (dd_depth == 0) dd_drop_stale_deadline();
    if (dd_expired())            return NULL;   /* TimeConstraint spent */
    /* Symbolic-exponent monomials (x^k, x^(k-1), ...) send the Together/Cancel
     * quotient normalisation into a PolynomialGCD pseudo-remainder blow-up and
     * are never a productive substitution kernel -- decline them up front. */
    if (has_symbolic_power_of(f, x)) return NULL;

    bool outermost = (dd_depth == 0);

    /* Loop guard: short-circuit any integrand (modulo the integration
     * variable) we have already attempted in this descent.  Breaks circular
     * substitution chains and collapses overlapping subproblems so the
     * recursion cannot fan out exponentially. */
    Expr* key = dd_canon_key(f, x);
    if (dd_seen_contains(key)) { expr_free(key); return NULL; }
    vec_add_unique(&dd_seen, key);              /* copies key into the memo */
    expr_free(key);

    ExprVec kernels; vec_init(&kernels);
    Expr* result = NULL;
    if (forced_kernel) {
        /* A user-pinned substitution must depend on x; otherwise it cannot
         * reduce the integral and the integral stays unevaluated (strict, no
         * fallback to the automatic kernel search). */
        if (expr_free_of(forced_kernel, x)) { vec_free(&kernels); goto done; }
        vec_add_unique(&kernels, forced_kernel);
    } else {
        collect_kernels(f, x, f, &kernels);
        /* The whole integrand is no kernel (f/f' is rarely simpler) -- except
         * E^(c x + d), whose quotient is the constant 1/c: c E^x closes on its
         * own subexpression E^x, and E^x alone must close too. */
        if (dd_invertible_kernel_kind(f, x) == 1) vec_add_unique(&kernels, f);
    }
    if (kernels.n == 0) { vec_free(&kernels); goto done; }
    sort_kernels(&kernels);

    dd_depth++;
    /* trial substitutions: a Power::infy raised at a pole of one is not about
     * the user's integrand */
    arith_warnings_mute_push();

    /* In the cascade the outermost frame bounds every candidate separately
     * (dd_candidate_budget); the overall deadline is restored after each. */
    double outer_deadline = dd_deadline;
    bool per_candidate = outermost && dd_candidate_budget > 0.0;
#define DD_CANDIDATE_BEGIN() do { if (per_candidate) { \
        double cd = dd_cpu_seconds() + dd_candidate_budget; \
        dd_deadline = cd < outer_deadline ? cd : outer_deadline; } } while (0)
#define DD_CANDIDATE_END() do { if (per_candidate) dd_deadline = outer_deadline; } while (0)

    /* Pass 1: the cheap, quiet, branch-correct direct quotient. */
    for (size_t i = 0; i < kernels.n && !result; i++) {
        if (outer_deadline < HUGE_VAL && dd_cpu_seconds() >= outer_deadline) break;
        if (per_candidate && dd_cpu_seconds() >= dd_stage_cpu_deadline) break;
        DD_CANDIDATE_BEGIN();
        result = try_direct_kernel(f, x, kernels.items[i]);
        DD_CANDIDATE_END();
    }

    /* Pass 2: the thorough Eliminate/Solve search.  Heavyweight (~0.1-1s per
     * kernel), so it runs only on the outermost integrand; reduced sub-integrals
     * are finished by the direct strategy above and the rest of the cascade.
     * See the recursion-guard note above for why. */
    if (!result && use_eliminate && outermost)
        for (size_t i = 0; i < kernels.n && !result; i++) {
            if (outer_deadline < HUGE_VAL && dd_cpu_seconds() >= outer_deadline) break;
            if (per_candidate && dd_cpu_seconds() >= dd_stage_cpu_deadline) break;
            DD_CANDIDATE_BEGIN();
            result = try_eliminate_kernel(f, x, kernels.items[i]);
            DD_CANDIDATE_END();
        }
#undef DD_CANDIDATE_BEGIN
#undef DD_CANDIDATE_END

    arith_warnings_mute_pop();
    dd_depth--;
    vec_free(&kernels);

done:
    /* The outermost frame owns the memo for the whole descent; reset it so the
     * next independent top-level integral starts clean. */
    if (outermost) { vec_free(&dd_seen); dd_sym_counter = 0; }
    return result;
}

/* ---------------------------------------------------------------------- */
/* Public entry points                                                    */
/* ---------------------------------------------------------------------- */

Expr* integrate_derivdivides_try(Expr* f, Expr* x) {
    /* Automatic cascade: direct strategy only (fast, no diagnostics). */
    return dd_core(f, x, false, NULL);
}

Expr* integrate_derivdivides_full(Expr* f, Expr* x) {
    /* Explicit Method -> "DerivativeDivides": direct strategy, then the
     * thorough Eliminate/Solve branch-search, no per-candidate budget (reset in
     * case a timeout unwound a cascade call before it restored it). */
    if (dd_depth == 0) { dd_candidate_budget = 0.0; dd_stage_cpu_deadline = HUGE_VAL; }
    dd_explicit_depth++;
    Expr* r = dd_core(f, x, true, NULL);
    dd_explicit_depth--;
    return r;
}

/* The Automatic cascade's entry points: the same strategies, every candidate
 * kernel bounded by DD_CASCADE_CANDIDATE_SECONDS (see dd_candidate_budget).
 * A nested cascade pass (dd_depth > 0) keeps the deadline it inherited. */
static Expr* dd_cascade(Expr* f, Expr* x, bool use_eliminate) {
    if (dd_depth > 0) return dd_core(f, x, use_eliminate, NULL);
    double saved = dd_candidate_budget;
    dd_candidate_budget = DD_CASCADE_CANDIDATE_SECONDS;
    dd_stage_cpu_deadline = dd_cpu_seconds() + DD_CASCADE_TOTAL_SECONDS;
    Expr* r = dd_core(f, x, use_eliminate, NULL);
    dd_stage_cpu_deadline = HUGE_VAL;
    dd_candidate_budget = saved;
    return r;
}

Expr* integrate_derivdivides_try_cascade(Expr* f, Expr* x) { return dd_cascade(f, x, false); }
Expr* integrate_derivdivides_full_cascade(Expr* f, Expr* x) { return dd_cascade(f, x, true); }

Expr* integrate_derivdivides_with_sub(Expr* f, Expr* x, Expr* sub) {
    /* Explicit Method -> {"DerivativeDivides", "Substitution" -> sub}: trial
     * only the user-pinned kernel `sub`, running both the direct and the
     * thorough Eliminate/Solve strategies. */
    dd_explicit_depth++;
    Expr* r = dd_core(f, x, true, sub);
    dd_explicit_depth--;
    return r;
}

Expr* builtin_integrate_derivdivides(Expr* res) {
    if (res->type != EXPR_FUNCTION) return NULL;
    if (res->data.function.arg_count != 2) return NULL;
    Expr* f = res->data.function.args[0];
    Expr* x = res->data.function.args[1];
    /* Explicit method: direct strategy, then the thorough Eliminate search. */
    dd_explicit_depth++;
    Expr* r = dd_core(f, x, true, NULL);
    dd_explicit_depth--;
    return r;
}

void integrate_derivdivides_init(void) {
    /* restored across a TimeConstrained unwind (see core.h) */
    tc_register_unwind_counter(&dd_depth);
    tc_register_unwind_counter(&dd_explicit_depth);
    /* raised around this stage's private Eliminate calls; a timeout jump out
     * of one must not leave Eliminate's messages muted for the session */
    tc_register_unwind_counter(&eliminate_suppress_messages);
    symtab_add_builtin("Integrate`DerivativeDivides", builtin_integrate_derivdivides);
    symtab_get_def("Integrate`DerivativeDivides")->attributes |=
        ATTR_PROTECTED;
    symtab_set_docstring("Integrate`DerivativeDivides",
        "Integrate`DerivativeDivides[f, x] integrates by substitution: it finds a\n"
        "kernel u(x) whose derivative divides f, reduces to Integrate[h[u], u],\n"
        "back-substitutes u -> u(x), and verifies the result by differentiation.\n"
        "Tries a direct quotient first, then an Eliminate/Solve search that can\n"
        "select the correct branch for radical substitutions. Strict: returns\n"
        "unevaluated when no substitution closes the integral.");
}
