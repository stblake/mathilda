/* integrate.c
 *
 * `Integrate[f, x]` System` dispatcher.  Cascades through three
 * stages and supports an explicit `Method -> "..."` option:
 *
 *   1. Integrate`BronsteinRational      — polynomial / rational integrands
 *   2. Integrate`RischTranscendental    — recursive transcendental Risch
 *   3. Integrate`CRCTable               — CRC integral table (lazy-loaded)
 *   4. Integrate`ParallelMixedTower     — parallel Risch-Norman over a mixed
 *                                         radical tower (last resort; .m)
 *
 * Method values: "Automatic" (default, full cascade), "BronsteinRational",
 * "RischTranscendental", "CRCTable", "ParallelMixedTower", "GeneralisedGoursat",
 * "GeneralisedGunther", "LaurentPolynomialReduction", ... (each a strict
 * passthrough, no fallback; method_from_string has the full list).  RischNorman / RischNormanBlake were removed in v0.163 --
 * ParallelMixedTower subsumes both.
 *
 * The CRC table is large and most sessions never need it, so its
 * .m file is Get-loaded on first invocation of try_crctable() rather
 * than at startup.  See LAZY_LOAD_CRC below.
 */

/* clock_gettime / CLOCK_MONOTONIC (used by ip_mono_seconds, the cascade
 * profiler's clock) are POSIX, not C99.  glibc hides them under -std=c99 unless
 * a feature-test macro is defined BEFORE the first include; placed below the
 * first #include it has no effect at all (see SPEC.md §10). */
#ifndef _POSIX_C_SOURCE
#define _POSIX_C_SOURCE 200809L
#endif

#include "integrate.h"
#include "linkedlist.h"
#include "mtime.h"   /* mth_mono_seconds (the profiler), mth_cpu_seconds (budgets) */
#include "core.h"    /* tc_register_unwind_counter */
#include "integrate_interp.h"
#include "integrate_unknown.h"
#include "integrate_derivdivides.h"
#include "integrate_linrad.h"
#include "integrate_elliptic.h"
#include "integrate_quadrad.h"
#include "integrate_linratiorad.h"
#include "integrate_chebychev.h"
#include "integrate_fresnel.h"
#include "integrate_gaussian.h"
#include "integrate_gammapower.h"
#include "integrate_logbyparts.h"
#include "integrate_jeffrey.h"
#include "integrate_linarg.h"
#include "integrate_newton_leibniz.h"
#include "integrate_symmetry.h"
#include "integrate_glasser.h"
#include "integrate_piecewise.h"
#include "integrate_beta.h"
#include "integrate_line.h"
#include "integrate_residue.h"
#include "integrate_dirac.h"
#include "integrate_diffunderint.h"
#include "integrate_ramanujan.h"
#include "integrate_logsubst.h"
#include "integrate_intrep.h"
#include "integrate_converge.h"
#include "integrate_series.h"
#include "integrate_king.h"
#include "integrate_sample.h"    /* integrate_has_undefined_function */
#include "integrate_feynparam.h"
#include "intrat.h"
#include "integrate_risch_transcendental.h"
#include "risch_canonical.h"
#include "risch_structure.h"
#include "risch_hypertangent.h"
#include "risch_coupled.h"
#include "risch_hermite.h"
#include "risch_util.h"
#include "intsimp.h"
#include "common.h"
#include "expr.h"
#include "eval.h"
#include "parse.h"
#include "symtab.h"
#include "attr.h"
#include "context.h"   /* context_home: symbolic parameters in the cascade gates */
#include "internal.h"
#include "loadmodule.h"
#include "sym_intern.h"
#include "sym_names.h"
#include "message.h"   /* mth_msg_suppress_push/pop: quiet ParallelMixedTower's internal probes */
#include "zero_test.h"   /* zero_test_decide: answer verification */
#include "modular.h"     /* mth_scratch_symbol: kernel stand-ins of the rewrite check */
#include "rationalize.h" /* internal_contains_inexact */
#include "print.h"     /* expr_to_string: naming the integrand in the Integrate::nonelem diagnostic */
#include "series.h"
#include "functionexpand.h" /* fe_reduce_definite_result: MeijerG / PolyLog closed forms */

#include <stdbool.h>
#include <stdio.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>    /* clock_gettime / clock: the cascade profiler's clock */

/* True iff `e` is the symbol `True`.  The PolynomialQ / rationalQ
 * predicates we call below return either True or False. */
static bool is_true_symbol(const Expr* e) {
    return e && e->type == EXPR_SYMBOL && e->data.symbol.name == SYM_True;
}

/* True iff `f` contains `x` as a subexpression (structural FreeQ negation). */
static bool depends_on_var(const Expr* f, const Expr* x) {
    if (expr_eq((Expr*)f, (Expr*)x)) return true;
    if (f->type == EXPR_FUNCTION) {
        if (depends_on_var(f->data.function.head, x)) return true;
        for (size_t i = 0; i < f->data.function.arg_count; i++)
            if (depends_on_var(f->data.function.args[i], x)) return true;
    }
    return false;
}

/* Constant-factor split for the indefinite cascade: Integrate[c f, x] =
 * c Integrate[f, x] for c free of x.  When `f` is a product with at least one
 * x-free factor that is not a plain rational number (a symbol, a radical, Pi,
 * (-1)^(3/4), ...) and at least one x-dependent factor, sets *c_out to the
 * product of the x-free factors and *g_out to the product of the rest (both
 * owned, evaluated) and returns true.
 *
 * Every stage of the cascade is entitled to a constant multiple, but several
 * pay for one: DerivativeDivides searches a substitution over the constant's
 * atoms (Integrate[a Sin[x], x] cost 0.24 s against 5 ms for Sin[x]), and the
 * Risch tower carries a symbolic-parameter radical through every polynomial
 * gcd of its coefficient field.  A rational number is left in place: it costs
 * nothing anywhere and splitting it would only change the layout of the answer
 * (3 (Sin[x] - x Cos[x]) for 3 Sin[x] - 3 x Cos[x]). */
/* A Plus anywhere inside e. */
static bool int_contains_plus(const Expr* e) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    if (head_is((Expr*)e, SYM_Plus)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (int_contains_plus(e->data.function.args[i])) return true;
    return false;
}

static bool integrate_split_constant(const Expr* f, const Expr* x,
                                     Expr** c_out, Expr** g_out) {
    *c_out = *g_out = NULL;
    if (!head_is((Expr*)f, SYM_Times)) return false;
    size_t n = f->data.function.arg_count;
    size_t nc = 0, ng = 0;
    bool nonrational = false;
    for (size_t i = 0; i < n; i++) {
        const Expr* a = f->data.function.args[i];
        if (depends_on_var(a, x)) { ng++; continue; }
        /* Only a MONOMIAL constant (no Plus inside: a, Sqrt[2], (-1)^(3/4), Pi^2)
         * is split off.  A constant carrying a sum, such as the unnormalised
         * 1/(2 + (-16 + 3 I Sqrt[2])/4 + (12 - 4 I Sqrt[2])/8) (which is -2) of a
         * separable integrand, used to collapse under the cascade's own
         * normalisation of the whole integrand.  Pulled out, it survived raw into
         * the antiderivative, and the implicit answer it fed could no longer be
         * solved for the function (§2.1.2-981, SolvableForY's induced ODE). */
        if (int_contains_plus(a)) { ng++; continue; }
        nc++;
        if (!(a->type == EXPR_INTEGER || a->type == EXPR_BIGINT
              || head_is((Expr*)a, SYM_Rational)))
            nonrational = true;
    }
    if (nc == 0 || ng == 0 || !nonrational) return false;
    Expr** cs = malloc(nc * sizeof(Expr*));
    Expr** gs = malloc(ng * sizeof(Expr*));
    size_t ic = 0, ig = 0;
    for (size_t i = 0; i < n; i++) {
        Expr* a = f->data.function.args[i];
        if (depends_on_var(a, x) || int_contains_plus(a)) gs[ig++] = expr_copy(a);
        else                                                 cs[ic++] = expr_copy(a);
    }
    *c_out = eval_and_free(expr_new_function(expr_new_symbol(SYM_Times), cs, nc));
    *g_out = eval_and_free(expr_new_function(expr_new_symbol(SYM_Times), gs, ng));
    free(cs); free(gs);
    return true;
}

/* ---- Kernel cancellation: integrate over the integrand's own field ----
 *
 * The transcendental kernels of f (its maximal x-dependent subterms that are
 * not built by +, * or an integer power: Erf[x], E^u, Log[u], Sqrt[u], ...)
 * define the differential field every tower-based stage works in.  When a
 * kernel occurs only in a factor that cancels (a sum K and a constant multiple
 * c K of it, one in the numerator and one in the denominator), f actually
 * lies in a SMALLER field -- and the larger one can be far harder.  Issue #172:
 *   1.5/(E^(y^2/2) (1.88 Erf[r y] - 1.88 Erf[r (y - 1.5)]))
 *        * (0.3 Erf[r y] - 0.3 Erf[r (y - 1.5)]),   r = 0.7071067811865476
 * is (45/188) E^(-y^2/2).  Rationalised, r^2 = 1491038293021225/2982076586042449
 * is not 1/2, so the Erf derivatives E^(-r^2 y^2) and E^(-y^2/2) are distinct
 * commensurate exponentials and the Risch tower wrote them as powers
 * t^2982076586042449, t^2982076586042450 of one generator: every polynomial
 * algorithm over that tower is dense in the degree, and the integrand crashed
 * CoefficientList.  Over its own field, {E^(-y^2/2)}, it is an Erf.
 *
 * Cancel is the reduction (it treats each kernel as an independent atom, as the
 * towers do), and it is adopted only when it strictly shrinks the kernel set,
 * so an integrand already over its own field is passed through untouched. */
static Expr* apply1_eval(const char* head, const Expr* arg);

static bool kernel_set_add(Expr*** ks, size_t* n, size_t* cap, Expr* k) {
    for (size_t i = 0; i < *n; i++) if (expr_eq((*ks)[i], k)) return true;
    if (*n == *cap) {
        *cap = *cap ? 2 * *cap : 8;
        *ks = realloc(*ks, *cap * sizeof(Expr*));
    }
    (*ks)[(*n)++] = k;                                   /* borrowed */
    return true;
}

/* Collect the kernels of e (borrowed pointers into e).  `in_den` reports
 * whether some kernel sits under a negative integer power. */
static void kernel_collect(Expr* e, const Expr* x, Expr*** ks, size_t* n,
                           size_t* cap, bool den, bool* in_den) {
    if (!depends_on_var(e, x) || expr_eq(e, (Expr*)x)) return;
    if (head_is(e, SYM_Plus) || head_is(e, SYM_Times)) {
        for (size_t i = 0; i < e->data.function.arg_count; i++)
            kernel_collect(e->data.function.args[i], x, ks, n, cap, den, in_den);
        return;
    }
    if (head_is(e, SYM_Power) && e->data.function.arg_count == 2) {
        Expr* k = e->data.function.args[1];
        if (k->type == EXPR_INTEGER) {
            kernel_collect(e->data.function.args[0], x, ks, n, cap,
                           den || k->data.integer < 0, in_den);
            return;
        }
    }
    if (den) *in_den = true;
    kernel_set_add(ks, n, cap, e);
}

/* e with each kernel ks[i] replaced, structurally and unevaluated, by the
 * symbol vs[i] -- the same walk as kernel_collect, so every kernel it collected
 * is met. */
static Expr* kernel_subst(const Expr* e, const Expr* x, Expr** ks, Expr** vs, size_t n) {
    if (!depends_on_var((Expr*)e, x) || expr_eq((Expr*)e, (Expr*)x)) return expr_copy((Expr*)e);
    bool arith = head_is((Expr*)e, SYM_Plus) || head_is((Expr*)e, SYM_Times)
        || (head_is((Expr*)e, SYM_Power) && e->data.function.arg_count == 2
            && e->data.function.args[1]->type == EXPR_INTEGER);
    if (arith) {
        size_t m = e->data.function.arg_count;
        Expr** a = malloc(m * sizeof(Expr*));
        for (size_t i = 0; i < m; i++)
            a[i] = (head_is((Expr*)e, SYM_Power) && i == 1)
                 ? expr_copy(e->data.function.args[i])
                 : kernel_subst(e->data.function.args[i], x, ks, vs, n);
        Expr* r = expr_new_function(expr_copy(e->data.function.head), a, m);
        free(a);
        return r;
    }
    for (size_t i = 0; i < n; i++)
        if (expr_eq((Expr*)e, ks[i])) return expr_copy(vs[i]);
    return expr_copy((Expr*)e);
}

/* The integrand over its own field (owned), or NULL when f already is. */
static Expr* integrate_cancel_kernels(const Expr* f, const Expr* x) {
    if (!head_is((Expr*)f, SYM_Times)) return NULL;
    Expr** ks = NULL; size_t nk = 0, ck = 0;
    bool in_den = false;
    kernel_collect((Expr*)f, x, &ks, &nk, &ck, false, &in_den);
    if (!in_den || nk == 0) { free(ks); return NULL; }
    /* Each kernel an independent symbol: f is then a rational function of
     * x and those symbols, and Together reduces it to lowest terms exactly. */
    Expr** vs = malloc(nk * sizeof(Expr*));
    for (size_t i = 0; i < nk; i++) {
        char nm[64];
        snprintf(nm, sizeof(nm), "Integrate`Private`kc$%zu", i);
        vs[i] = expr_new_symbol(nm);
    }
    Expr* fs = kernel_subst(f, x, ks, vs, nk);
    Expr* g = apply1_eval("Together", fs);
    expr_free(fs);
    Expr* out = NULL;
    bool dropped = false;
    for (size_t i = 0; g && i < nk && !dropped; i++)
        if (!depends_on_var(g, vs[i])) dropped = true;
    if (dropped) {
        /* Back to the kernels, evaluated.  Re-collect: evaluation may merge
         * what remains (E^a E^b -> E^(a + b)) into a kernel f did not have, and
         * then the field has not shrunk. */
        Expr** rl = malloc(nk * sizeof(Expr*));
        for (size_t i = 0; i < nk; i++)
            rl[i] = expr_new_function(expr_new_symbol(SYM_Rule),
                        (Expr*[]){ expr_copy(vs[i]), expr_copy(ks[i]) }, 2);
        Expr* rules = expr_new_function(expr_new_symbol(SYM_List), rl, nk);
        free(rl);
        Expr* h = eval_and_free(expr_new_function(expr_new_symbol(SYM_ReplaceAll),
                                                  (Expr*[]){ g, rules }, 2));
        g = NULL;
        Expr** kh = NULL; size_t nh = 0, chh = 0;
        bool dummy = false;
        kernel_collect(h, x, &kh, &nh, &chh, false, &dummy);
        bool subset = nh < nk;
        for (size_t i = 0; i < nh && subset; i++) {
            bool found = false;
            for (size_t j = 0; j < nk && !found; j++) found = expr_eq(kh[i], ks[j]);
            subset = found;
        }
        free(kh);
        if (subset) out = h; else expr_free(h);
    }
    if (g) expr_free(g);
    for (size_t i = 0; i < nk; i++) expr_free(vs[i]);
    free(vs);
    free(ks);
    return out;
}

/* c * r for the split constant c (borrowed) and an antiderivative r (owned).
 * Distributed over a top-level sum, the layout the cascade produced before the
 * split (c Sin[x] - c x Cos[x], not c (Sin[x] - x Cos[x])). */
static Expr* integrate_apply_constant(const Expr* c, Expr* r) {
    Expr* out;
    if (head_is(r, SYM_Plus)) {
        size_t n = r->data.function.arg_count;
        Expr** ts = malloc(n * sizeof(Expr*));
        for (size_t i = 0; i < n; i++)
            ts[i] = expr_new_function(expr_new_symbol(SYM_Times),
                (Expr*[]){ expr_copy((Expr*)c), expr_copy(r->data.function.args[i]) }, 2);
        out = eval_and_free(expr_new_function(expr_new_symbol(SYM_Plus), ts, n));
        free(ts);
    } else {
        out = eval_and_free(expr_new_function(expr_new_symbol(SYM_Times),
            (Expr*[]){ expr_copy((Expr*)c), expr_copy(r) }, 2));
    }
    expr_free(r);
    return out;
}

/* True iff `f` contains a Power[b, e] whose base involves `x` and whose
 * exponent is not a concrete number -- a symbolic-exponent power such as x^k,
 * x^(k-1) or (1-x)^l.  Such an integrand is provably not a rational function of
 * x, yet feeding it to the Together / PolynomialGCD rationality probe (or the
 * derivative-divides quotient normalisation) drives a pseudo-remainder-sequence
 * blow-up over the symbolic powers as independent generators.  Callers use it
 * to decline those Together-backed paths structurally, up front. */
static bool has_symbolic_power_in(const Expr* f, const Expr* x) {
    if (!f || f->type != EXPR_FUNCTION) return false;
    if (head_is((Expr*)f, SYM_Power) && f->data.function.arg_count == 2) {
        const Expr* b = f->data.function.args[0];
        const Expr* e = f->data.function.args[1];
        if (depends_on_var(b, x) && !expr_is_numeric_like(e)) return true;
    }
    if (has_symbolic_power_in(f->data.function.head, x)) return true;
    for (size_t i = 0; i < f->data.function.arg_count; i++)
        if (has_symbolic_power_in(f->data.function.args[i], x)) return true;
    return false;
}

/* Test whether `f` is a polynomial in `x`.  Calls the existing
 * PolynomialQ builtin so we get the same definition the rest of
 * Mathilda uses. */
static bool is_polynomial_in(Expr* f, Expr* x) {
    Expr* args[2] = { expr_copy(f), expr_copy(x) };
    Expr* call = internal_polynomialq(args, 2);
    Expr* val  = evaluate(call);
    expr_free(call);
    bool ok = is_true_symbol(val);
    expr_free(val);
    return ok;
}

/* Structurally a rational expression in x: every x-dependent subterm is a
 * Plus, a Times or an integer Power.  Anything else of x (a transcendental
 * head, a radical, an x-dependent exponent, an unknown function) is an atom to
 * Together, so the numerator is then never a polynomial in x and the test
 * below is false anyway; deciding it here skips the Together, which on a
 * large transcendental integrand ground for the whole budget (259
 * tan-elem-26: 60 s in stage 02 before any other stage ran). */
static bool rat_structural_in(const Expr* e, const Expr* x) {
    if (!e || e->type != EXPR_FUNCTION) return true;
    if (!depends_on_var((Expr*)e, (Expr*)x)) return true;
    if (head_is((Expr*)e, SYM_Plus) || head_is((Expr*)e, SYM_Times)) {
        for (size_t i = 0; i < e->data.function.arg_count; i++)
            if (!rat_structural_in(e->data.function.args[i], x)) return false;
        return true;
    }
    if (head_is((Expr*)e, SYM_Power) && e->data.function.arg_count == 2) {
        const Expr* p = e->data.function.args[1];
        return (p->type == EXPR_INTEGER || p->type == EXPR_BIGINT) && rat_structural_in(e->data.function.args[0], x);
    }
    return false;
}

/* Test whether `f` is a rational function in `x`: Together[f] must
 * have a non-trivial denominator that is itself polynomial in `x`,
 * with a polynomial numerator. */
static bool is_rational_in(Expr* f, Expr* x) {
    if (!rat_structural_in(f, x)) return false;
    Expr* together = internal_together((Expr*[]){expr_copy(f)}, 1);
    Expr* combined = evaluate(together);
    expr_free(together);
    if (!combined) return false;

    Expr* num = internal_numerator((Expr*[]){expr_copy(combined)}, 1);
    Expr* den = internal_denominator((Expr*[]){expr_copy(combined)}, 1);
    expr_free(combined);
    Expr* num_v = evaluate(num);
    Expr* den_v = evaluate(den);
    expr_free(num); expr_free(den);

    bool ok = false;
    if (num_v && den_v) {
        bool num_is_poly = is_polynomial_in(num_v, x);
        bool den_is_poly = is_polynomial_in(den_v, x);
        bool den_is_unit = (den_v->type == EXPR_INTEGER && den_v->data.integer == 1);
        ok = num_is_poly && den_is_poly && !den_is_unit;
    }
    if (num_v) expr_free(num_v);
    if (den_v) expr_free(den_v);
    return ok;
}

/* True iff `result` is the unevaluated call `head_name[...]`. */
static bool result_is_unresolved(const Expr* result, const char* head_name) {
    return head_is(result, intern_symbol(head_name));
}

/* True iff any subexpression of `e` is an unevaluated call `head_name[...]`.
 * Needed for the CRC pipeline: the inner table rules can fire partially
 * (e.g. extracting a `-1` via `IntegrateTable[a_ f_, x_] := a IntegrateTable[f, x]`)
 * and leave a stray `IntegrateTable[...]` nested inside a Times / Plus.
 * The top-level head_is check would miss those, so we walk the tree. */
static bool result_contains_head(const Expr* e, const char* head_name) {
    if (!e) return false;
    if (head_is(e, intern_symbol(head_name))) return true;
    if (e->type != EXPR_FUNCTION) return false;
    if (result_contains_head(e->data.function.head, head_name)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++) {
        if (result_contains_head(e->data.function.args[i], head_name)) return true;
    }
    return false;
}

/* Helper: build and evaluate `head_name[f, x]`, freeing the call
 * expression.  Returns whatever evaluate() produces. */
static Expr* call_stage(const char* head_name, Expr* f, Expr* x) {
    Expr* call = expr_new_function(
        expr_new_symbol(head_name),
        (Expr*[]){ expr_copy(f), expr_copy(x) }, 2);
    Expr* result = evaluate(call);
    expr_free(call);
    return result;
}

static void   integrate_arm_budget(double seconds, const Expr* f, const Expr* x);
static double cascade_budget(const char* name, double dflt);

/* NOTE -- a stage-boundary `TimeConstrained[Integrate`DerivativeDivides[f,x], t]`
 * wrapper was built here and REMOVED. It did make TimeConstraint a hard bound
 * (3 s measured 3.00 s, 1 s measured 1.00 s), but it changed the stage's RESULT:
 * `Sqrt[Sin[x]]/(Sin[x]^2 + 1)`, which integrate_derivdivides.c closes in
 * 0.066 s, became a 3 s DECLINE under the
 * wrapper. Something about reaching the stage through its registered head inside
 * TimeConstrained -- the fail-memo keying, or the argument-evaluation order --
 * loses the close, so the wrapper cost an answer to buy a bound. Not reinstated
 * without understanding that.  The stage is bounded instead by its own
 * per-candidate and per-stage CPU budgets and by the TimeConstraint deadline,
 * which integrate_arm_budget hands it (integrate_derivdivides_set_budget). */

/* Stage 0: undefined-function integrator (Roach 1992, §1.7).  Handles
 * integrands rational in unknown functions u[x] and their derivatives,
 * e.g. Integrate[x f'[x] + f[x], x] -> x f[x].  Cheaply gated: returns
 * NULL immediately unless the integrand contains an undefined-function
 * derivative, so ordinary integrands skip it. */
static Expr* try_undefined(Expr* f, Expr* x) {
    return integrate_unknown_try(f, x);
}

/* Stage 1: rational-function integrator.  Returns the antiderivative on
 * success, NULL when the integrand is non-rational or pmint gives up. */
static Expr* try_rational(Expr* f, Expr* x) {
    /* A symbolic-exponent power of x (x^k, (1-x)^l, ...) is never rational in
     * x; decline structurally so the Together-based rationality probe below is
     * never handed an integrand that sends PolynomialGCD into a blow-up. */
    if (has_symbolic_power_in(f, x)) return NULL;
    if (!is_polynomial_in(f, x) && !is_rational_in(f, x)) return NULL;
    Expr* result = call_stage("Integrate`BronsteinRational", f, x);
    if (!result) return NULL;
    if (result_is_unresolved(result, "Integrate`BronsteinRational")) {
        expr_free(result);
        return NULL;
    }
    return result;
}

/* True for a pseudo-elliptic F/R^p integrand (Sqrt/odd-root of a degree>=3
 * polynomial) -- Goursat's domain.  Defined with the linearity helpers below;
 * forward-declared here for the derivative-divides gate. */
static bool has_pseudoelliptic_radical(const Expr* e, const Expr* x);

/* Stage 1b: derivative-divides substitution.  Recognises integrands of the
 * shape c h(u(x)) u'(x) and reduces to Integrate[h[u], u].  Runs the fast,
 * branch-correct direct-quotient strategy first and then the more thorough
 * Eliminate/Solve branch-search (which closes radical substitutions such as
 * u = Sqrt[Tan[x]]); the latter's Eliminate diagnostics are muted while the
 * integrator drives it (see integrate_derivdivides.c).
 *
 * A pseudo-elliptic F/R^p integrand (R a degree>=3 polynomial) is Goursat's
 * domain, not derivative-divides': the Eliminate/Solve branch-search grinds
 * for seconds on such a radicand (e.g. (t-1)/((t+2) Sqrt[t^3-1])) and closes
 * nothing.  For those, run the cheap direct-quotient strategy only
 * (integrate_derivdivides_try) -- it still catches the genuine folds like
 * t^2/(t^3-1)^(1/3) via Pass 1 -- and leave the intact integrand for the
 * Goursat stage.  Non-pseudo-elliptic integrands keep the full search.
 *
 * The same holds when the curve is elliptic although no single radicand is a
 * cubic (has_elliptic_sqrt_kernel): on Sqrt[z/((z - 1)(z - 2))] the search
 * tried the shift kernels z - 1, z - 2, 1/(z - 1), 1/(z - 2), each of which
 * only re-expresses the same elliptic integrand in u (Sqrt[2 + u]/(Sqrt[u]
 * Sqrt[1 + u]), ...), and spent 1.1-2.4 s per Solve branch in a full cascade
 * descent on it: 13-16 s, unbounded by TimeConstraint, before the integral
 * reached the elliptic stage that closes it in 3 s. */
static bool has_elliptic_sqrt_kernel(const Expr* f, const Expr* x);
/* The additive terms c Floor[g] of a sum, merged when their arguments differ
 * by an integer: c1 Floor[g + n] + c2 Floor[g] = (c1 + c2) Floor[g] + c1 n, the
 * constant dropped (r is an antiderivative).  A term whose merged coefficient
 * is zero disappears.  Consumes r; returns owned. */
static Expr* merge_floor_terms(Expr* r) {
    if (!head_is(r, SYM_Plus)) return r;
    size_t n = r->data.function.arg_count;
    Expr** coef = calloc(n, sizeof(Expr*));     /* coefficient, or NULL: not a Floor term */
    Expr** farg = calloc(n, sizeof(Expr*));     /* Expand[g] */
    Expr** fl   = calloc(n, sizeof(Expr*));     /* the Floor[g] factor (borrowed) */
    for (size_t i = 0; i < n; i++) {
        Expr* t = r->data.function.args[i];
        Expr* f1 = NULL; size_t nfl = 0;
        if (head_is(t, SYM_Floor)) { f1 = t; nfl = 1; }
        else if (head_is(t, SYM_Times)) {
            for (size_t k = 0; k < t->data.function.arg_count; k++)
                if (head_is(t->data.function.args[k], SYM_Floor)) { f1 = t->data.function.args[k]; nfl++; }
        }
        if (nfl != 1 || f1->data.function.arg_count != 1) continue;
        fl[i] = f1;
        coef[i] = eval_and_free(expr_new_function(expr_new_symbol(SYM_Times), (Expr*[]){
                      expr_copy(t), expr_new_function(expr_new_symbol(SYM_Power),
                          (Expr*[]){ expr_copy(f1), expr_new_integer(-1) }, 2) }, 2));
        farg[i] = eval_and_free(expr_new_function(expr_new_symbol(SYM_Expand),
                      (Expr*[]){ expr_copy(f1->data.function.args[0]) }, 1));
    }
    bool changed = false;
    for (size_t i = 0; i < n; i++) {
        if (!coef[i]) continue;
        for (size_t j = i + 1; j < n; j++) {
            if (!coef[j]) continue;
            Expr* d = eval_and_free(expr_new_function(expr_new_symbol(SYM_Expand), (Expr*[]){
                          expr_new_function(expr_new_symbol(SYM_Plus), (Expr*[]){
                          expr_copy(farg[j]), expr_new_function(expr_new_symbol(SYM_Times),
                              (Expr*[]){ expr_new_integer(-1), expr_copy(farg[i]) }, 2) }, 2) }, 1));
            bool integer = d && (d->type == EXPR_INTEGER || d->type == EXPR_BIGINT);
            if (d) expr_free(d);
            if (!integer) continue;
            /* Floor[g_j] = Floor[g_i] + integer: fold term j into term i */
            coef[i] = eval_and_free(expr_new_function(expr_new_symbol(SYM_Plus),
                          (Expr*[]){ coef[i], coef[j] }, 2));
            coef[j] = NULL;
            expr_free(farg[j]); farg[j] = NULL;
            changed = true;
        }
    }
    Expr* out = r;
    if (changed) {
        Expr** terms = malloc(n * sizeof(Expr*));
        size_t m = 0;
        for (size_t i = 0; i < n; i++) {
            Expr* t = r->data.function.args[i];
            if (fl[i] && !coef[i]) continue;                       /* folded away */
            if (fl[i]) {
                if (!(coef[i]->type == EXPR_INTEGER && coef[i]->data.integer == 0))
                    terms[m++] = expr_new_function(expr_new_symbol(SYM_Times),
                                     (Expr*[]){ expr_copy(coef[i]), expr_copy(fl[i]) }, 2);
            } else {
                terms[m++] = expr_copy(t);
            }
        }
        out = eval_and_free(expr_new_function(expr_new_symbol(SYM_Plus), terms, m));
        free(terms);
        expr_free(r);
    }
    for (size_t i = 0; i < n; i++) { if (coef[i]) expr_free(coef[i]); if (farg[i]) expr_free(farg[i]); }
    free(coef); free(farg); free(fl);
    return out;
}

/* ArcTan[Tan[u]] -> u and its five relatives in a back-substituted answer
 * (u = Tanh[x]: Int Tanh[x]^2 = ArcTanh[u] - u came back as ArcTanh[Tanh[x]] -
 * Tanh[x]).  Each composition has derivative u' identically, so the rewrite
 * changes the antiderivative by a locally constant amount only; it removes the
 * sawtooth ArcTan[Tan[x]] (a jump at every Pi/2 + k Pi, wrong for Newton-Leibniz)
 * and lets a by-parts residual V g'/g stay in the ladder's class (Campaign D7).
 *
 * The circular pair differ from the identity by a step: ArcTan[Tan[w]] =
 * ArcCot[Cot[w]] = w - Pi Floor[w/Pi + 1/2] (up to the points of the jump).
 * Dropping the step is right for an answer that carries the sawtooth as a
 * spurious jump.  An answer carrying Floor terms has been made continuous
 * already (a Jeffrey-Rich correction from Weierstrass or a Tan substitution,
 * the sub-integral of a u = 2 x substitution: -ArcTan[Tan[x]] + ... +
 * (-Pi + 3 Pi/(2 Sqrt[2])) Floor[(2 x - Pi)/(2 Pi)] for Cos[2 x]/(3 - Cos[2 x])),
 * and there the step is part of a balance: dropping it put a jump of Pi back at
 * every Pi/2 + k Pi.  So such an answer gets the exact rewrite, whose Floor then
 * merges with the correction's (-x + 3 ArcTan[Sqrt[2] Tan[x]]/(2 Sqrt[2]) +
 * 3 Pi/(2 Sqrt[2]) Floor[...]).  The hyperbolic pairs are exact on the real
 * line either way. */
static Expr* dd_unwind_inverse_compositions(Expr* r) {
    static const char* const pairs[][2] = {
        { "ArcTan", "Tan" }, { "ArcTanh", "Tanh" }, { "ArcCot", "Cot" },
        { "ArcCoth", "Coth" }, { "ArcTanh", "Coth" }, { "ArcCoth", "Tanh" } };
    bool any = false;
    for (size_t k = 0; k < sizeof(pairs) / sizeof(pairs[0]) && !any; k++)
        if (result_contains_head(r, pairs[k][0])) any = true;
    if (!any) return r;
    bool rectified = result_contains_head(r, SYM_Floor);
    /* a private pattern name: a string-built rule's u_ would see a user's u */
    Expr* rules = parse_expression(rectified
        ? "{ArcTan[Tan[Integrate`DDu_]] :> Integrate`DDu - Pi Floor[Integrate`DDu/Pi + 1/2], "
          "ArcCot[Cot[Integrate`DDu_]] :> Integrate`DDu - Pi Floor[Integrate`DDu/Pi + 1/2], "
          "ArcTanh[Tanh[Integrate`DDu_]] :> Integrate`DDu, ArcCoth[Coth[Integrate`DDu_]] :> Integrate`DDu, "
          "ArcTanh[Coth[Integrate`DDu_]] :> Integrate`DDu, ArcCoth[Tanh[Integrate`DDu_]] :> Integrate`DDu}"
        : "{ArcTan[Tan[Integrate`DDu_]] :> Integrate`DDu, ArcTanh[Tanh[Integrate`DDu_]] :> Integrate`DDu, "
          "ArcCot[Cot[Integrate`DDu_]] :> Integrate`DDu, ArcCoth[Coth[Integrate`DDu_]] :> Integrate`DDu, "
          "ArcTanh[Coth[Integrate`DDu_]] :> Integrate`DDu, ArcCoth[Tanh[Integrate`DDu_]] :> Integrate`DDu}");
    if (!rules) return r;
    Expr* call = expr_new_function(expr_new_symbol(SYM_ReplaceAll), (Expr*[]){ expr_copy(r), rules }, 2);
    Expr* out = evaluate(call);
    expr_free(call);
    if (!out) return r;
    if (rectified && !expr_eq(out, r)) {
        /* the step's Floor joins the correction's; distribute first, so a
         * Floor inside c (a + Floor[..]) is a term of its own */
        out = merge_floor_terms(eval_and_free(expr_new_function(expr_new_symbol(SYM_Expand),
                  (Expr*[]){ out }, 1)));
    }
    expr_free(r);
    return out;
}

/* x occurs in e. */
static bool saw_has(const Expr* e, const Expr* x) {
    if (expr_eq((Expr*)e, (Expr*)x)) return true;
    if (e->type != EXPR_FUNCTION) return false;
    if (saw_has(e->data.function.head, x)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (saw_has(e->data.function.args[i], x)) return true;
    return false;
}
/* e mentions I or a Complex number. */
static bool saw_has_i(const Expr* e) {
    if (e->type == EXPR_SYMBOL) return e->data.symbol.name == SYM_I;
    if (e->type != EXPR_FUNCTION) return false;
    if (head_is(e, SYM_Complex)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (saw_has_i(e->data.function.args[i])) return true;
    return false;
}

/* c Inv[Fwd[u]], u = a x + b real-linear, Inv[Fwd] one of the circular
 * compositions ArcSin[Sin], ArcCsc[Csc] (a triangle wave of mean 0),
 * ArcCos[Cos], ArcSec[Sec] (a triangle wave of mean Pi/2) and ArcTan[Tan],
 * ArcCot[Cot] (a sawtooth): the antiderivative that is CONTINUOUS on the real
 * line.  With T = ArcSin[Sin[u]] and s = Sign[Cos[u]],
 *     Int T du = s T^2/2 + Pi^2 (1 - s)/8,
 * locally s T^2/2 (d/du = s^2 T = T), and the constant Pi^2 (1 - s)/8 makes
 * the pieces meet where Cos[u] = 0 and T = +-Pi/2 (also at those points, where
 * s = 0).  ArcCos[Cos[u]] = Pi/2 + ArcSin[Sin[u - Pi/2]] is that shifted, plus
 * Pi u/2; the sawtooth's square is continuous across its jumps, so
 * Int ArcTan[Tan[u]] du = ArcTan[Tan[u]]^2/2.  The cascade's answer for
 * ArcSin[Sin[x]] was right only between the jumps and off by Pi^2/4 across
 * each (Integrate[ArcSin[Sin[x]], x] went from Pi^2/8 to -Pi^2/8 at Pi/2).
 * NULL for anything else. */
static Expr* try_invtrig_sawtooth(Expr* f, Expr* x) {
    if (!f || f->type != EXPR_FUNCTION) return NULL;
    Expr* g = NULL;
    if (head_is(f, SYM_Times)) {
        for (size_t i = 0; i < f->data.function.arg_count; i++)
            if (saw_has(f->data.function.args[i], x)) {
                if (g) return NULL;
                g = f->data.function.args[i];
            }
    } else g = f;
    if (!g || g->type != EXPR_FUNCTION || g->data.function.arg_count != 1 ||
        g->data.function.head->type != EXPR_SYMBOL) return NULL;
    Expr* in = g->data.function.args[0];
    if (in->type != EXPR_FUNCTION || in->data.function.arg_count != 1 ||
        in->data.function.head->type != EXPR_SYMBOL) return NULL;
    const char* ho = g->data.function.head->data.symbol.name;
    const char* hi = in->data.function.head->data.symbol.name;
    int kind = 0;                               /* 1 sin, 2 cos, 3 tan */
    if ((ho == SYM_ArcSin && hi == SYM_Sin) || (ho == SYM_ArcCsc && hi == SYM_Csc)) kind = 1;
    else if ((ho == SYM_ArcCos && hi == SYM_Cos) || (ho == SYM_ArcSec && hi == SYM_Sec)) kind = 2;
    else if ((ho == SYM_ArcTan && hi == SYM_Tan) || (ho == SYM_ArcCot && hi == SYM_Cot)) kind = 3;
    if (!kind) return NULL;
    Expr* u = in->data.function.args[0];
    if (saw_has_i(u)) return NULL;
    Expr* a = eval_and_free(expr_new_function(expr_new_symbol("D"),
                  (Expr*[]){ expr_copy(u), expr_copy(x) }, 2));
    bool lin = a && !saw_has(a, x) && !(a->type == EXPR_INTEGER && a->data.integer == 0);
    if (!lin) { if (a) expr_free(a); return NULL; }
    const char* tmpl =
        kind == 1 ? "(Sign[Cos[Integrate`SawU]] ArcSin[Sin[Integrate`SawU]]^2/2 + "
                    "Pi^2 (1 - Sign[Cos[Integrate`SawU]])/8)/Integrate`SawA"
      : kind == 2 ? "(Pi Integrate`SawU/2 + Sign[Sin[Integrate`SawU]] ArcSin[Cos[Integrate`SawU]]^2/2 + "
                    "Pi^2 (1 - Sign[Sin[Integrate`SawU]])/8)/Integrate`SawA"
      :             "Integrate`SawG^2/(2 Integrate`SawA)";
    Expr* t = parse_expression(tmpl);
    if (!t) { expr_free(a); return NULL; }
    Expr* rules = expr_new_function(expr_new_symbol(SYM_List), (Expr*[]){
        expr_new_function(expr_new_symbol(SYM_Rule), (Expr*[]){ expr_new_symbol("Integrate`SawU"), expr_copy(u) }, 2),
        expr_new_function(expr_new_symbol(SYM_Rule), (Expr*[]){ expr_new_symbol("Integrate`SawA"), a }, 2),
        expr_new_function(expr_new_symbol(SYM_Rule), (Expr*[]){ expr_new_symbol("Integrate`SawG"), expr_copy(g) }, 2) }, 3);
    Expr* G = eval_and_free(expr_new_function(expr_new_symbol("ReplaceAll"), (Expr*[]){ t, rules }, 2));
    if (!G) return NULL;
    /* f / g is the constant factor */
    Expr* c = eval_and_free(expr_new_function(expr_new_symbol(SYM_Times), (Expr*[]){ expr_copy(f),
                  expr_new_function(expr_new_symbol(SYM_Power), (Expr*[]){ expr_copy(g), expr_new_integer(-1) }, 2) }, 2));
    return eval_and_free(expr_new_function(expr_new_symbol(SYM_Times), (Expr*[]){ c, G }, 2));
}

/* Does f hold Abs / Sign / Max / Min of an x-dependent argument? */
static bool irs_has_step_head(const Expr* f, const Expr* x) {
    if (!f || f->type != EXPR_FUNCTION) return false;
    if ((head_is(f, SYM_Abs) || head_is(f, SYM_Sign) || head_is(f, SYM_Max) ||
         head_is(f, SYM_Min)) && saw_has(f, x)) return true;
    for (size_t i = 0; i < f->data.function.arg_count; i++)
        if (irs_has_step_head(f->data.function.args[i], x)) return true;
    return false;
}

static bool option_lhs_is(Expr* opt, const char* sym);
static int g_irs_depth = 0;   /* re-entry guard (registered unwind counter) */

/* Integrate[f, x, opts...] with f holding a step head and x provably real
 * under the Assumptions option and $Assumptions. */
static bool integrate_real_step_rewrite_due(const Expr* res, const Expr* f, const Expr* x) {
    if (g_irs_depth > 0 || x->type != EXPR_SYMBOL || !irs_has_step_head(f, x)) return false;
    Expr* as = expr_new_symbol("$Assumptions");
    for (size_t t = 2; t < res->data.function.arg_count; t++) {
        Expr* opt = res->data.function.args[t];
        if (option_lhs_is(opt, SYM_Assumptions))
            as = expr_new_function(expr_new_symbol(SYM_And),
                     (Expr*[]){ as, expr_copy(opt->data.function.args[1]) }, 2);
    }
    Expr* q = eval_and_free(expr_new_function(expr_new_symbol("Refine"), (Expr*[]){
        expr_new_function(expr_new_symbol("Element"), (Expr*[]){ expr_copy((Expr*)x),
                          expr_new_symbol("Reals") }, 2), as }, 2));
    bool real = q && q->type == EXPR_SYMBOL && q->data.symbol.name == SYM_True;
    if (q) expr_free(q);
    return real;
}

/* f with the step heads written with UnitStep, integrated; NULL unless the
 * integral closes free of the step heads' unevaluated Integrate. */
static Expr* integrate_real_step_rewrite(Expr* f, Expr* x) {
    Expr* rules = parse_expression(
        "{Abs[Integrate`IRSu_] :> Integrate`IRSu (2 UnitStep[Integrate`IRSu] - 1), "
        "Sign[Integrate`IRSu_] :> 2 UnitStep[Integrate`IRSu] - 1, "
        "Max[Integrate`IRSa_, Integrate`IRSb_] :> Integrate`IRSa + "
        "(Integrate`IRSb - Integrate`IRSa) UnitStep[Integrate`IRSb - Integrate`IRSa], "
        "Min[Integrate`IRSa_, Integrate`IRSb_] :> Integrate`IRSa + "
        "(Integrate`IRSb - Integrate`IRSa) UnitStep[Integrate`IRSa - Integrate`IRSb]}");
    if (!rules) return NULL;
    Expr* g = eval_and_free(expr_new_function(expr_new_symbol(SYM_Expand), (Expr*[]){
        expr_new_function(expr_new_symbol("ReplaceAll"), (Expr*[]){ expr_copy(f), rules }, 2) }, 1));
    if (!g || irs_has_step_head(g, x)) { if (g) expr_free(g); return NULL; }
    g_irs_depth++;
    Expr* r = eval_and_free(expr_new_function(expr_new_symbol(SYM_Integrate),
                                              (Expr*[]){ g, expr_copy(x) }, 2));
    g_irs_depth--;
    if (!r || result_contains_head(r, SYM_Integrate)) { if (r) expr_free(r); return NULL; }
    return r;
}

static Expr* try_derivdivides(Expr* f, Expr* x) {
    Expr* r;
    if (has_pseudoelliptic_radical(f, x) || has_elliptic_sqrt_kernel(f, x))
        r = integrate_derivdivides_try_cascade(f, x);
    else
        r = integrate_derivdivides_full_cascade(f, x);
    return r ? dd_unwind_inverse_compositions(r) : NULL;
}

/* Stage 1c: linear-radical substitution.  Recognises a rational function of x
 * and radicals (a x + b)^(m/n) of one shared linear argument, rationalises via
 * u = (a x + b)^(1/n), integrates the rational result, and back-substitutes.
 * No differentiate-back check: the substitution is an exact bijection (see
 * integrate_linrad.h). */
static Expr* try_linrad(Expr* f, Expr* x) {
    return integrate_linrad_try(f, x);
}

/* Stage 1d: quadratic-radical (Euler) substitution.  Recognises a rational
 * function of x and square roots (a x^2 + b x + c)^(m/2) of one shared quadratic
 * argument, applies a single real-valued Euler substitution, integrates the
 * rational result, and back-substitutes. */
static Expr* try_quadrad(Expr* f, Expr* x) {
    return integrate_quadrad_try(f, x);
}

/* Stage 1e: linear-ratio-radical (Möbius) substitution.  Recognises a rational
 * function of x and radicals ((a x + b)/(c x + d))^(m/n) of one shared
 * linear-fractional argument, rationalises via u = ((a x + b)/(c x + d))^(1/n),
 * integrates the rational result, and back-substitutes. */
static Expr* try_linratiorad(Expr* f, Expr* x) {
    return integrate_linratiorad_try(f, x);
}

/* Stage 1e2: Chebychev binomial differential.  Recognises an integrand
 * x^p (a x^r + b)^q with p, q, r rational and a, b free of x, and -- when one
 * of q, (p+1)/r, q+(p+1)/r is an integer (Chebychev's theorem) -- applies the
 * matching rationalising substitution (x = u^N, u^s = a x^r + b, or
 * u = x^r then t^s = (a u + b)/u), integrates the rational result, and
 * back-substitutes.  Recognition is a single structural scan, so it is cheap
 * enough to run ahead of the Eliminate/Solve search in derivative-divides.
 * Non-elementary binomials return NULL, so the cascade falls through to the
 * later methods (which may one day carry special-function representations). */
static Expr* try_chebychev(Expr* f, Expr* x) {
    return integrate_chebychev_try(f, x);
}

/* Stage 1f: continuous Weierstrass substitution (Jeffrey & Rich 1994).
 * Recognises a rational function of the trig kernels Sin/Cos/Tan/Cot/Sec/Csc[x]
 * (or the hyperbolic kernels) carrying a kernel in a denominator, substitutes
 * u = Tan[x/2] (Tanh[x/2] for hyperbolic), integrates the resulting rational
 * function of u, back-substitutes, and -- for the trig case -- adds the
 * K Floor[(x - b)/p] secular term that removes the spurious discontinuities at
 * the poles of Tan[x/2].  Runs ahead of Risch-Norman so genuine rational-trig
 * integrands get the real, continuous antiderivative rather than pmint's
 * complex-logarithm form. */
/* c Sec[x]^n / c Csc[x]^n, n >= 3 an integer, c free of x: the reduction formula
 *     Integrate[Sec^n] = Sec^(n-2) Tan/(n-1) + (n-2)/(n-1) Integrate[Sec^(n-2)]
 *     Integrate[Csc^n] = -Csc^(n-2) Cot/(n-1) + (n-2)/(n-1) Integrate[Csc^(n-2)]
 * recursing down to Integrate[Sec] / Integrate[Sec^2] (and Csc), which close.
 * These were the one trig-power family the automatic cascade could not do: a POSITIVE
 * power of a reciprocal kernel carries no explicit negative exponent, so the
 * Weierstrass gate (kernel in a denominator) passed it on and DerivativeDivides spun
 * past any budget -- Integrate[Sec[x]^4, x] hung, and with it the Bernoulli
 * y' == (Tan[x] + Sec[x] y^3) y of §2.2.48-4702.  Every Tan/Cot power and mixed
 * Sec^m Tan^k product already closed instantly and is not matched here. */
static Expr* try_reciprocal_trig_power(Expr* f, Expr* x) {
    if (x->type != EXPR_SYMBOL) return NULL;
    Expr* coeff = expr_new_integer(1);
    const Expr* kp = NULL;                       /* the single Power[Sec|Csc[x], n] */
    size_t nf = head_is(f, SYM_Times) ? f->data.function.arg_count : 1;
    for (size_t i = 0; i < nf; i++) {
        Expr* fi = head_is(f, SYM_Times) ? f->data.function.args[i] : f;
        if (!depends_on_var(fi, x)) {
            coeff = eval_and_free(expr_new_function(expr_new_symbol(SYM_Times),
                        (Expr*[]){ coeff, expr_copy(fi) }, 2));
        } else if (!kp) kp = fi;
        else { expr_free(coeff); return NULL; }
    }
    if (!kp || !head_is((Expr*)kp, SYM_Power) || kp->data.function.arg_count != 2) {
        expr_free(coeff); return NULL;
    }
    const Expr* k = kp->data.function.args[0];
    const Expr* ne = kp->data.function.args[1];
    if (ne->type != EXPR_INTEGER || ne->data.integer < 3 || k->type != EXPR_FUNCTION
        || k->data.function.arg_count != 1 || !expr_eq(k->data.function.args[0], x)
        || k->data.function.head->type != EXPR_SYMBOL) { expr_free(coeff); return NULL; }
    const char* kh = k->data.function.head->data.symbol.name;
    if (kh != SYM_Sec && kh != SYM_Csc) { expr_free(coeff); return NULL; }
    int64_t n = ne->data.integer;
    bool sec = (kh == SYM_Sec);
    /* Sec^(n-2) Tan / (n-1)   or   -Csc^(n-2) Cot / (n-1) */
    Expr* kpow = expr_new_function(expr_new_symbol(SYM_Power),
                     (Expr*[]){ expr_copy((Expr*)k), expr_new_integer(n - 2) }, 2);
    Expr* partner = expr_new_function(expr_new_symbol(sec ? SYM_Tan : SYM_Cot),
                        (Expr*[]){ expr_copy(x) }, 1);
    Expr* lead = expr_new_function(expr_new_symbol(SYM_Times), (Expr*[]){
                     expr_new_function(expr_new_symbol(SYM_Rational),
                         (Expr*[]){ expr_new_integer(sec ? 1 : -1), expr_new_integer(n - 1) }, 2),
                     kpow, partner }, 3);
    /* (n-2)/(n-1) Integrate[K^(n-2), x] -- must close (it bottoms out at n = 1, 2) */
    Expr* sub = eval_and_free(expr_new_function(expr_new_symbol(SYM_Integrate), (Expr*[]){
                    expr_new_function(expr_new_symbol(SYM_Power),
                        (Expr*[]){ expr_copy((Expr*)k), expr_new_integer(n - 2) }, 2),
                    expr_copy(x) }, 2));
    if (!sub || result_contains_head(sub, SYM_Integrate)) {
        if (sub) expr_free(sub);
        expr_free(lead); expr_free(coeff); return NULL;
    }
    Expr* rest = expr_new_function(expr_new_symbol(SYM_Times), (Expr*[]){
                     expr_new_function(expr_new_symbol(SYM_Rational),
                         (Expr*[]){ expr_new_integer(n - 2), expr_new_integer(n - 1) }, 2),
                     sub }, 2);
    return eval_and_free(expr_new_function(expr_new_symbol(SYM_Times), (Expr*[]){
               coeff, expr_new_function(expr_new_symbol(SYM_Plus), (Expr*[]){ lead, rest }, 2) }, 2));
}

static Expr* try_weierstrass(Expr* f, Expr* x) {
    Expr* r = try_reciprocal_trig_power(f, x);
    if (r) return r;
    return integrate_jeffrey_try(f, x);
}

/* Stage 1f-: linear-argument substitution, run just before Weierstrass.  A
 * rational trig/hyperbolic integrand whose kernels all share one non-trivial
 * linear argument a*x+b is reduced to the bare-argument integral via u = a*x+b,
 * which the recursive cascade (Weierstrass itself, cleanly) then closes:
 * Integrate[Sec[3x]^2, x] = Tan[3x]/3 rather than the degree-12 Tan[x/2] mess the
 * always-x/2 Weierstrass substitution would produce.  Declines on everything
 * else, so bare-argument and polynomial-trig integrands are untouched. */
static Expr* try_linarg(Expr* f, Expr* x) {
    return integrate_linarg_try(f, x);
}

/* Does the integrand contain a circular-trig kernel anywhere? */
static bool integrand_has_trig(const Expr* e) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    const Expr* h = e->data.function.head;
    if (h->type == EXPR_SYMBOL) {
        const char* n = h->data.symbol.name;
        if (n == SYM_Sin || n == SYM_Cos || n == SYM_Tan ||
            n == SYM_Cot || n == SYM_Sec || n == SYM_Csc) return true;
    }
    if (integrand_has_trig(h)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (integrand_has_trig(e->data.function.args[i])) return true;
    return false;
}

/* Every circular-trig kernel in `e` has an argument that depends on the
 * integration variable `x` (i.e. `e` is a trig expression in x, not one carrying
 * a foreign trig kernel such as Sec[y] treated as a parameter).  This keeps the
 * Expand[TrigReduce[·]] linearization off multi-variable trig blobs, whose
 * Expand blows up (the Lie first-integral integrands). */
static bool trig_all_in_x(const Expr* e, const Expr* x) {
    if (!e || e->type != EXPR_FUNCTION) return true;
    const Expr* h = e->data.function.head;
    if (h->type == EXPR_SYMBOL && e->data.function.arg_count == 1) {
        const char* n = h->data.symbol.name;
        if ((n == SYM_Sin || n == SYM_Cos || n == SYM_Tan ||
             n == SYM_Cot || n == SYM_Sec || n == SYM_Csc) &&
            !depends_on_var(e->data.function.args[0], x))
            return false;
    }
    if (!trig_all_in_x(h, x)) return false;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (!trig_all_in_x(e->data.function.args[i], x)) return false;
    return true;
}

/* Node count, capped: returns >= limit as soon as the budget is exceeded so a
 * large integrand is rejected cheaply. */
static long node_count_capped(const Expr* e, long limit) {
    if (!e || limit <= 0) return 0;
    long c = 1;
    if (e->type == EXPR_FUNCTION) {
        c += node_count_capped(e->data.function.head, limit - c);
        for (size_t i = 0; i < e->data.function.arg_count && c < limit; i++)
            c += node_count_capped(e->data.function.args[i], limit - c);
    }
    return c;
}

/* Build head[arg] and evaluate it (borrowing arg; the caller keeps ownership). */
static Expr* apply1_eval(const char* head, const Expr* arg) {
    Expr* call = expr_new_function(expr_new_symbol(head),
                                   (Expr*[]){ expr_copy((Expr*)arg) }, 1);
    Expr* r = evaluate(call);
    expr_free(call);
    return r;
}

/* Stage 1f0: linearity.  Split a Plus integrand and integrate term-by-term,
 * committing ONLY if every term closes to an elementary antiderivative (no
 * residual Integrate[...]); otherwise decline so the whole-integrand cascade
 * (Weierstrass, Risch, ...) still runs and can capture a sum whose pieces are
 * individually non-elementary.  Placed after the rational integrator (so
 * rational sums keep their combined partial-fraction form) and before
 * Weierstrass, which otherwise routes a trig polynomial such as
 * Sin[2 x] + Sin[3 x] through the tan-half-angle substitution and produces a
 * divergent rational form — or loops (the y' + Tan[x] y == q integrating-factor
 * hang, and the constant-coefficient forcing integrals).
 *
 * A trig integrand that is NOT already a Plus (a product/power such as
 * Cos[x]^2 or Cos[x](3 Sin[x] + K)) is first linearised by Expand[TrigReduce[·]]
 * into a sum of Sin[k x]/Cos[k x] monomials, which the same term-by-term split
 * then integrates cleanly.  Recursion handles nested terms; TrigReduce strictly
 * lowers trig degree, so the descent terminates. */
/* True when `f` is a product carrying a sum as a direct factor — the shape
 * `c (g + h)` that linearity can distribute into `c g + c h`. */
static bool times_has_plus_factor(const Expr* f) {
    if (!head_is((Expr*)f, SYM_Times)) return false;
    for (size_t i = 0; i < f->data.function.arg_count; i++)
        if (head_is(f->data.function.args[i], SYM_Plus)) return true;
    return false;
}

/* Exponent[poly, x] as a long, or -1 when it is not a non-negative machine
 * integer (poly not polynomial in x, or Exponent left unevaluated).  Borrows
 * both arguments; the caller keeps ownership. */
static long poly_degree_in(const Expr* poly, const Expr* x) {
    Expr* call = expr_new_function(expr_new_symbol(SYM_Exponent),
                                   (Expr*[]){ expr_copy((Expr*)poly),
                                              expr_copy((Expr*)x) }, 2);
    Expr* r = evaluate(call);
    expr_free(call);
    long d = -1;
    if (r && r->type == EXPR_INTEGER && r->data.integer >= 0)
        d = (long)r->data.integer;
    if (r) expr_free(r);
    return d;
}

/* True if `e` contains a radical Power[base, r], r a non-integer rational
 * (head Rational), whose base is a polynomial of degree >= 3 in x -- the
 * pseudo-elliptic F(x)/R(x)^p shape (Goursat's domain, p in
 * {1/2,1/3,2/3,1/4,3/4}).  Distributing such an integrand over a Plus shreds
 * the shared radical into pieces that are individually non-elementary
 * (elliptic), each of which then grinds through the whole-integrand cascade
 * -- ParallelMixedTower especially -- before linearity's all-terms-close
 * guard rejects the split.  Radicals of a degree<=2 radicand (Sqrt[quadratic]
 * -> ArcSin/ArcTanh/Log) yield elementary pieces and split cleanly, so they
 * are deliberately NOT flagged.
 *
 * Only OUTERMOST radicals are examined, and only a flat one (its base free of
 * radicals in x) can be flagged: the base of a nested radical is not searched.
 * A nested radical is not Goursat's F/R^p shape (R a polynomial), and its
 * inner radicand is not the curve the integrand lives on: in
 * (x^3 + Sqrt[x^6 - 1])^(1/3) the sextic Sqrt[x^6 - 1] is only the conic
 * y^2 = X^2 - 1 in X = x^3, and the integrand is a rational function of the
 * Euler parameter -- elementary, closed by ParallelMixedTower's unnesting.
 * Searching the whole expression sent twelve such integrands of the DDI
 * corpus Goursat-only (PMT skipped, left unevaluated). */
static bool has_x_radical(const Expr* e, const Expr* x) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    if (head_is((Expr*)e, SYM_Power) && e->data.function.arg_count == 2
        && head_is(e->data.function.args[1], SYM_Rational)
        && depends_on_var(e->data.function.args[0], (Expr*)x))
        return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (has_x_radical(e->data.function.args[i], x)) return true;
    return false;
}

static bool has_pseudoelliptic_radical(const Expr* e, const Expr* x) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    if (head_is((Expr*)e, SYM_Power) && e->data.function.arg_count == 2
        && head_is(e->data.function.args[1], SYM_Rational))
        /* a radical: flagged on its own radicand, never searched inside it */
        return !has_x_radical(e->data.function.args[0], x)
            && poly_degree_in(e->data.function.args[0], x) >= 3;
    if (has_pseudoelliptic_radical(e->data.function.head, x)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (has_pseudoelliptic_radical(e->data.function.args[i], x)) return true;
    return false;
}

/* Some Power[b, k/2] with b depending on x (structural pre-check). */
static bool has_sqrt_radical_in(const Expr* e, const Expr* x) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    if (head_is((Expr*)e, SYM_Power) && e->data.function.arg_count == 2) {
        const Expr* ex = e->data.function.args[1];
        if (head_is((Expr*)ex, SYM_Rational) && ex->data.function.arg_count == 2 &&
            ex->data.function.args[1]->type == EXPR_INTEGER &&
            ex->data.function.args[1]->data.integer == 2 &&
            depends_on_var(e->data.function.args[0], (Expr*)x))
            return true;
    }
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (has_sqrt_radical_in(e->data.function.args[i], x)) return true;
    return false;
}

/* True when the square-root radicals of `f` together define a curve of genus
 * >= 1: the product of the numerators and denominators of every radicand b of
 * a Power[b, k/2] is a polynomial whose odd-multiplicity part has degree >= 3.
 * This is the elliptic shape has_pseudoelliptic_radical misses because no
 * single radicand is a cubic: Sqrt[z/((z - 1)(z - 2))] (kernel z(z-1)(z-2)),
 * or the three linear radicals Sqrt[2 + u]/(Sqrt[u] Sqrt[1 + u]) that a shift
 * substitution turns it into.  Square roots only: a cube root of a quadratic is
 * left alone, as it is by the polynomial gate. */
static bool has_elliptic_sqrt_kernel(const Expr* f, const Expr* x) {
    if (!has_sqrt_radical_in(f, x)) return false;
    static Expr* tmpl = NULL;
    if (!tmpl) tmpl = parse_expression(
        "Module[{Integrate`EK`rs, Integrate`EK`k},"
        " Integrate`EK`rs = DeleteDuplicates[Cases[#1, Power[Integrate`EK`b_ /; !FreeQ[Integrate`EK`b, #2],"
        "   Integrate`EK`e_Rational /; Denominator[Integrate`EK`e] == 2] :> Together[Integrate`EK`b], {0, Infinity}]];"
        " Integrate`EK`k = Times @@ Map[Function[Integrate`EK`r, Numerator[Integrate`EK`r] Denominator[Integrate`EK`r]],"
        "   Integrate`EK`rs];"
        " Integrate`EK`rs =!= {} && PolynomialQ[Integrate`EK`k, #2] &&"
        " Exponent[Times @@ Cases[FactorSquareFreeList[Integrate`EK`k],"
        "   {Integrate`EK`p_, Integrate`EK`m_?OddQ} :> Integrate`EK`p], #2] >= 3]");
    if (!tmpl) return false;
    Expr* fn = expr_new_function(expr_new_symbol(SYM_Function),
                                 (Expr*[]){ expr_copy(tmpl) }, 1);
    Expr* call = expr_new_function(fn, (Expr*[]){ expr_copy((Expr*)f), expr_copy((Expr*)x) }, 2);
    Expr* r = evaluate(call);
    expr_free(call);
    bool yes = r && r->type == EXPR_SYMBOL && r->data.symbol.name == SYM_True;
    if (r) expr_free(r);
    return yes;
}

/* A circular-trig kernel sits in a DENOMINATOR of `e`: a Sec/Csc/Cot/Tan kernel
 * (each an implicit reciprocal of Cos/Sin), or a Sin/Cos kernel raised to a
 * negative numeric power.  That is exactly the rational-trig domain the
 * Weierstrass (Jeffrey-Rich) stage closes directly and fast, and TrigReduce
 * CANNOT clear a trig denominator -- so the Expand[TrigReduce] linearity branch
 * below must not pre-expand such an integrand: its term-by-term recursion
 * re-enters the same rational-trig form and spins (the cold Integrate[Sec[x]
 * Tan[x]^2, x] / `y' + Tan[x] y == q` 12 s hang, closed in 0.03 s by Weierstrass
 * once linearity declines).  Only ever consulted when trig_all_in_x already
 * holds, so every kernel here is a kernel in x. */
static bool trig_in_denominator(const Expr* e) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    const Expr* h = e->data.function.head;
    if (h->type == EXPR_SYMBOL && e->data.function.arg_count == 1) {
        const char* n = h->data.symbol.name;
        if (n == SYM_Sec || n == SYM_Csc || n == SYM_Cot || n == SYM_Tan) return true;
    }
    if (h->type == EXPR_SYMBOL && h->data.symbol.name == SYM_Power
        && e->data.function.arg_count == 2) {
        const Expr* base = e->data.function.args[0];
        const Expr* ex   = e->data.function.args[1];
        if (base->type == EXPR_FUNCTION && base->data.function.head->type == EXPR_SYMBOL) {
            const char* bn = base->data.function.head->data.symbol.name;
            if ((bn == SYM_Sin || bn == SYM_Cos)
                && ((ex->type == EXPR_INTEGER && ex->data.integer < 0)
                    || (ex->type == EXPR_REAL && ex->data.real < 0.0))) return true;
        }
    }
    if (trig_in_denominator(h)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (trig_in_denominator(e->data.function.args[i])) return true;
    return false;
}

/* `e` is a RATIONAL FUNCTION of circular-trig kernels of the integration variable
 * and numeric constants -- built only from numbers, the constants Pi/E/EulerGamma/…,
 * the trig kernels Sin/Cos/Tan/Cot/Sec/Csc[·], and the operators +, *, and integer
 * powers.  This is exactly the Jeffrey–Rich (Weierstrass) domain.  A trig kernel is
 * a leaf here: its argument's x-dependence is the caller's `trig_all_in_x`
 * business, so we do NOT recurse into it (that keeps Sin[2x], Cos[x/2] rational).
 * The point is to EXCLUDE the integrands that merely CONTAIN a trig kernel inside a
 * larger structure the Weierstrass stage cannot take but Linearity can -- an Exp /
 * Log / bare-parameter / bare-x body such as an integrating-factor expression
 * `Y^2 E^(Log[1 + 2 Y Tan[x]] + …)` (§2.2.35-3461): its `Power[Y, 2]` base is a
 * bare non-constant symbol, so this returns false and the integrand stays with
 * Linearity, which closes it (Weierstrass does not).  A bare `x` likewise fails
 * (e.g. `x Sin[x]` is not a rational-trig integrand). */
static bool is_rational_trig_in_x(const Expr* e) {
    if (!e) return false;
    if (e->type == EXPR_INTEGER || e->type == EXPR_REAL || e->type == EXPR_BIGINT) return true;
    if (e->type == EXPR_SYMBOL) {
        const char* n = e->data.symbol.name;         /* numeric constants only */
        return n == SYM_Pi || n == SYM_E || n == SYM_EulerGamma
            || n == SYM_GoldenRatio || n == SYM_Catalan || n == SYM_Degree || n == SYM_I;
    }
    if (e->type != EXPR_FUNCTION) return false;
    const Expr* h = e->data.function.head;
    if (h->type != EXPR_SYMBOL) return false;
    const char* n = h->data.symbol.name;
    if (e->data.function.arg_count == 1
        && (n == SYM_Sin || n == SYM_Cos || n == SYM_Tan ||
            n == SYM_Cot || n == SYM_Sec || n == SYM_Csc)) return true;   /* trig leaf */
    if (n == SYM_Rational) return true;                                   /* numeric coeff */
    if (n == SYM_Plus || n == SYM_Times) {
        for (size_t i = 0; i < e->data.function.arg_count; i++)
            if (!is_rational_trig_in_x(e->data.function.args[i])) return false;
        return true;
    }
    if (n == SYM_Power && e->data.function.arg_count == 2) {
        const Expr* b  = e->data.function.args[0];
        const Expr* ex = e->data.function.args[1];
        return ex->type == EXPR_INTEGER && is_rational_trig_in_x(b);      /* integer power of a rational-trig */
    }
    return false;
}

static bool lin_special_added(const Expr* r, const Expr* f);
static Expr* lin_whole_decision(Expr* f, Expr* x, const Expr* special_answer);

static Expr* try_linearity(Expr* f, Expr* x) {
    Expr* target = NULL;                 /* a Plus we own (or borrow from f) */
    Expr* owned  = NULL;                 /* non-NULL when we built `target` */
    if (head_is(f, SYM_Plus) && f->data.function.arg_count >= 2) {
        target = f;
    } else if (times_has_plus_factor(f) && !has_pseudoelliptic_radical(f, x)
               && node_count_capped(f, 256) < 256) {
        /* Distribute a product over a sum factor: Integrate is linear, so
         * c (g + h) -> c g + c h, integrated term-by-term.  This is what combines
         * an exponential product such as E^{-9x}(a E^{2x} - b E^{2x}) into the
         * sum a E^{-7x} - b E^{-7x}; the whole-integrand substitution path
         * (DerivativeDivides) otherwise routes the un-distributed product through
         * a fractional-power base substitution (u = E^{2x}), which is slow and,
         * for funcapp/symbolic coefficients, returns a branch-WRONG antiderivative
         * (a spurious (-1)^(1/d) factor).  try_rational has already consumed any
         * polynomial/rational Times-Plus, so this fires only on transcendental /
         * radical products.  The commit-only-if-every-term-closes guard below
         * leaves a product whose distributed pieces are individually
         * non-elementary on the whole-integrand cascade, so no sum that is
         * elementary only as a whole is lost.  The has_pseudoelliptic_radical
         * gate above additionally skips a product sharing a Sqrt/odd-root of a
         * degree>=3 polynomial (Goursat's pseudo-elliptic F/R^p domain):
         * distributing there manufactures individually non-elementary elliptic
         * pieces that each grind through PMT before the guard rejects the
         * split, so the integrand is left intact for the Goursat stage. */
        Expr* g = apply1_eval("Expand", f);
        if (g && head_is(g, SYM_Plus) && g->data.function.arg_count >= 2) {
            target = g; owned = g;
        } else if (g) expr_free(g);
    }
    /* TrigReduce only when no sum factor distributed: before (it ran first),
     * Tan[1 + x] (-I + Tan[1 + x]) was TrigReduce'd into double-angle terms
     * that Weierstrass integrated into a 47156-leaf answer, where the
     * distributed -I Tan[1 + x] + Tan[1 + x]^2 closes in 21 leaves; then
     * LogByParts spent 35 s on Log[x] times it (FriCAS comparison C4) */
    if (!target && integrand_has_trig(f) && trig_all_in_x(f, x)
               && !(is_rational_trig_in_x(f) && trig_in_denominator(f))
               && node_count_capped(f, 256) < 256) {
        Expr* tr = apply1_eval("TrigReduce", f);
        Expr* g  = tr ? apply1_eval("Expand", tr) : NULL;
        if (tr) expr_free(tr);
        if (g && head_is(g, SYM_Plus) && g->data.function.arg_count >= 2) {
            target = g; owned = g;
        } else { if (g) expr_free(g); return NULL; }
    }
    if (!target) return NULL;

    size_t n = target->data.function.arg_count;
    Expr** parts = malloc(n * sizeof(Expr*));
    size_t got = 0;
    bool ok = true;
    /* A sum this stage BUILT (the TrigReduce or the product-distribution
     * rewrite) is speculative: its pieces run with the heavy tail stages
     * suppressed, as LogByParts' do, so a piece that does not close cheaply
     * declines at once.  Without it each non-elementary piece paid the whole
     * special-function tail: x Log[Tan[x]] Tan[x] (1 + Tan[x]^2) spent 55 s
     * here before the Risch stage certified it (FriCAS comparison C1.2).  The
     * user's own sum keeps the full cascade per term. */
    if (owned) g_integrate_no_special++;
    for (size_t i = 0; i < n; i++) {
        Expr* gi = call_stage("Integrate", target->data.function.args[i], x);
        if (!gi || result_contains_head(gi, "Integrate")) {
            if (gi) expr_free(gi);
            ok = false;
            break;
        }
        parts[got++] = gi;
    }
    if (owned) g_integrate_no_special--;
    if (!ok) {
        for (size_t i = 0; i < got; i++) expr_free(parts[i]);
        free(parts);
        if (owned) expr_free(owned);
        return NULL;
    }
    Expr* sum = expr_new_function(expr_new_symbol(SYM_Plus), parts, n);
    free(parts);
    if (owned) expr_free(owned);
    Expr* r = evaluate(sum);   /* evaluate BORROWS sum */
    expr_free(sum);
    /* Each term closed, but with a special function the integrand does not
     * contain: the pieces are non-elementary, and their sum may still be
     * elementary, the special parts cancelling only up to identities the
     * evaluator does not apply (Erf[(-I/2) (2 + 2 x)] beside Erfi[1 + x]).
     * D[-x E^(2 x + x^2)] came back with four Erf/Erfi terms (benchmark 260
     * one-elem-30).  The whole integrand then goes to the Risch decision once,
     * under a budget, and its verified elementary answer replaces the special
     * one; otherwise the special answer stands. */
    if (r && lin_special_added(r, f)) {
        Expr* e = lin_whole_decision(f, x, r);
        if (e) { expr_free(r); return e; }
    }
    return r;
}

/* K Sin[a x^2+b x+c] / K Cos[...] -> FresnelS/FresnelC (complete the square). */
static Expr* try_fresnel(Expr* f, Expr* x) {
    return integrate_fresnel_try(f, x);
}

/* K x^p E^(a x^m), p SYMBOLIC -> the incomplete Gamma[(p+1)/m, -a x^m].  Gated to
 * a symbolic exponent so a numeric one keeps its elementary / Erf answer from the
 * later stages; see integrate_gammapower.c for why it is worth a stage of its own
 * (the general stages SEARCH for 12.9 s before declining on this shape). */
static Expr* try_gammapower(Expr* f, Expr* x) {
    return integrate_gammapower_try(f, x);
}

/* c Log[g] K, K carrying a trig/hyperbolic kernel of x -> one integration by
 * parts (Log[g] INT K - INT K'-log-weight), closing the Log*trig family to a
 * Log*trig + SinIntegral/CosIntegral form instead of the ~3.8-12 s
 * ParallelMixedSpecial search; see integrate_logbyparts.c.  Diff-back verified,
 * so it declines (never emits a wrong form) on a mis-match. */
static Expr* try_logbyparts(Expr* f, Expr* x) {
    return integrate_logbyparts_try(f, x);
}

/* Stage: polylogarithm ladders (src/internal/PolyLogLadder.m).
 *
 * Two exact constructions, loaded lazily on first use:
 *   - R(x) Log[a x + b]^k (rational R, poles anywhere -- algebraic or complex
 *     roots of any multiplicity -- and any log power, one linear log kernel per
 *     term): partial fractions in the kernel variable W = a x + b closed by the
 *     polylogarithm ladder INT Log[W]^k/(W - c) = Log[W]^k Log[1 - W/c] +
 *     k Sum (-1)^t (k-1)!/(k-1-t)! Log[W]^(k-1-t) PolyLog[t+2, W/c];
 *   - a polynomial in x times a rational function of trig/hyperbolic functions
 *     of linear arguments: TrigToExp in one exponential kernel T = E^(base x),
 *     partial fractions in T, and the exponential ladder for x^n/(T - rho)
 *     (rho-derivatives of it for repeated roots).
 * Both used to be missing: Integrate[Log[x]/(1 + x^2), x],
 * Integrate[Log[x]^2/(1 + x), x] and Integrate[x^2 Csc[x], x] all came back
 * unevaluated (Mathar corpus, the largest failure class).  The package accepts
 * a result only after a differentiation check; anything outside the class
 * returns $Failed and the cascade continues. */
static MthLazyLoad pll_load;   /* attempt state; see mathilda_lazy_due */
static bool pll_load_succeeded = false;

static bool pll_has_head(const Expr* e, const char* name) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    if (e->data.function.head->type == EXPR_SYMBOL && e->data.function.head->data.symbol.name == intern_symbol(name))
        return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (pll_has_head(e->data.function.args[i], name)) return true;
    return false;
}
/* f has no Log/PolyLog and no trig/hyperbolic head: only the ladder's
 * exponential-only route (Campaign D7) can take it. */
static bool pll_exponential_only(const Expr* f) {
    static const char* const heads[] = { "Log", "PolyLog", "Sin", "Cos", "Tan", "Cot", "Sec", "Csc",
                                         "Sinh", "Cosh", "Tanh", "Coth", "Sech", "Csch" };
    for (size_t k = 0; k < sizeof(heads) / sizeof(heads[0]); k++)
        if (pll_has_head(f, heads[k])) return false;
    return true;
}

static Expr* try_polylogladder(Expr* f, Expr* x) {
    /* The exponential-only route answers the user's integrand, not a piece of
     * another stage's reduction: a substitution x = E^u (u = Log[x]) turns a
     * NON-elementary piece of an elementary integrand into u E^(2 u)/(1 + E^u)^2,
     * and its dilogarithm answer made Linearity close Int (1/(1 + x) - x Log[x]/
     * (1 + x)^2 + Log[x]/(1 + x)) with cancelling, uncombined PolyLogs (259
     * prim-elem-3) and gave Int Log[t]/(1 + t^2)^3 a PolyLog[2, I/t] form whose
     * limit at t = 0 failed (the definite integral stayed open). */
    if (!integrate_in_user_variable(x) && pll_exponential_only(f)) return NULL;
    if (mathilda_lazy_due(&pll_load)) {
        mth_msg_suppress_push();
        pll_load_succeeded = mathilda_lazy_load_module(&pll_load, "PolyLogLadder.m") != 0;
        mth_msg_suppress_pop();
        if (!pll_load_succeeded)
            mth_message("Integrate`PolyLogLadder", "nofile",
                "cannot locate src/internal/PolyLogLadder.m on disk.");
    }
    if (!pll_load_succeeded) return NULL;
    mth_msg_suppress_push();
    Expr* result = call_stage("PolyLogLadder`Integrate", f, x);
    mth_msg_suppress_pop();
    if (!result) return NULL;
    /* Any atom is a decline: the package answers $Failed, and a symbol read in
     * while loading a module can carry a context prefix (`...`$Failed), so the
     * name is not compared at all -- an antiderivative is never a bare symbol
     * here (the stage only accepts integrands that depend on x). */
    if (result_is_unresolved(result, "PolyLogLadder`Integrate") ||
        result->type != EXPR_FUNCTION ||
        result_contains_head(result, "Integrate") ||
        result_contains_head(result, "Return") || result_contains_head(result, "Throw")) {
        expr_free(result);
        return NULL;
    }
    return result;
}

/* Stage: holonomic ansatz (src/internal/Holonomic.m).
 *
 * x^alpha L(x) times monomials in Bessel J/Y/I/K, Airy and Sin/Cos kernels of
 * linear argument.  Each kernel family spans a 2-dimensional space closed
 * under d/dx with Laurent-polynomial coefficients, so a product of kernels
 * lives in a finite-dimensional differential module; the package seeks an
 * antiderivative in that module with Laurent-polynomial coefficients by
 * solving one linear system (Integrate[BesselJ[1, x]^4/x, x],
 * Integrate[BesselJ[nu, x]^2/x^4, x], Integrate[x^(1 + mu + nu) BesselJ[mu, x]
 * BesselY[nu, x], x] used to come back unevaluated).  Exact by construction
 * and re-checked symbolically; anything else is $Failed and the cascade
 * continues.  Gated on a Bessel or Airy head, so it costs nothing elsewhere. */
static MthLazyLoad hol_load;   /* attempt state; see mathilda_lazy_due */
static bool hol_load_succeeded = false;

static bool hol_has_kernel(const Expr* e) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    const Expr* h = e->data.function.head;
    if (h->type == EXPR_SYMBOL) {
        const char* n = h->data.symbol.name;
        if (n == SYM_BesselJ || n == SYM_BesselY ||
            n == SYM_BesselI || n == SYM_BesselK ||
            n == SYM_AiryAi || n == SYM_AiryBi ||
            n == SYM_AiryAiPrime || n == SYM_AiryBiPrime)
            return true;
    }
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (hol_has_kernel(e->data.function.args[i])) return true;
    return false;
}

static Expr* try_holonomic(Expr* f, Expr* x) {
    if (!hol_has_kernel(f)) return NULL;
    if (mathilda_lazy_due(&hol_load)) {
        mth_msg_suppress_push();
        hol_load_succeeded = mathilda_lazy_load_module(&hol_load, "Holonomic.m") != 0;
        mth_msg_suppress_pop();
        if (!hol_load_succeeded)
            mth_message("Integrate`Holonomic", "nofile",
                "cannot locate src/internal/Holonomic.m on disk.");
    }
    if (!hol_load_succeeded) return NULL;
    mth_msg_suppress_push();
    Expr* result = call_stage("Holonomic`Integrate", f, x);
    mth_msg_suppress_pop();
    if (!result) return NULL;
    /* any atom is a decline (the package's $Failed), as for PolyLogLadder */
    if (result_is_unresolved(result, "Holonomic`Integrate") ||
        result->type != EXPR_FUNCTION ||
        result_contains_head(result, "Integrate") ||
        result_contains_head(result, "Return") || result_contains_head(result, "Throw")) {
        expr_free(result);
        return NULL;
    }
    return result;
}

/* Stage: Bessel hypergeometric closed forms (src/internal/BesselHyper.m).
 *
 * c x^m Z1(b x^p) [Z2(b x^p)], Z in {J, Y, I, K}: the product's power series
 * (the Cauchy product of two Bessel series sums by Chu-Vandermonde to a 2F3)
 * integrated term by term into a HypergeometricPFQ, or -- for integer and
 * symbolic orders of Y / K, where the series route divides by Sin[nu Pi] --
 * its Mellin-Barnes MeijerG integrated under the contour.  Integer order
 * differences reduce to diagonal products by the recurrences and the
 * Wronskian.  Runs after Holonomic so an antiderivative that closes in Bessel
 * functions keeps that form; this covers the ones that do not
 * (Integrate[BesselJ[1/3, x]^2, x], Integrate[BesselK[0, x], x], ...).
 * Exact by construction; anything outside the class is $Failed. */
static MthLazyLoad bh_load;   /* attempt state; see mathilda_lazy_due */
static bool bh_load_succeeded = false;

static Expr* try_besselhyper(Expr* f, Expr* x) {
    if (!hol_has_kernel(f)) return NULL;
    if (mathilda_lazy_due(&bh_load)) {
        mth_msg_suppress_push();
        bh_load_succeeded = mathilda_lazy_load_module(&bh_load, "BesselHyper.m") != 0;
        mth_msg_suppress_pop();
        if (!bh_load_succeeded)
            mth_message("Integrate`BesselHypergeometric", "nofile",
                "cannot locate src/internal/BesselHyper.m on disk.");
    }
    if (!bh_load_succeeded) return NULL;
    mth_msg_suppress_push();
    Expr* result = call_stage("BesselHyper`Integrate", f, x);
    mth_msg_suppress_pop();
    if (!result) return NULL;
    if (result_is_unresolved(result, "BesselHyper`Integrate") ||
        result->type != EXPR_FUNCTION ||
        result_contains_head(result, "Integrate") ||
        result_contains_head(result, "Return") || result_contains_head(result, "Throw")) {
        expr_free(result);
        return NULL;
    }
    return result;
}

/* Stage 2: recursive transcendental Risch integrator.
 * A decision procedure over a differential transcendental tower, with
 * rational / logarithmic / exponential / special-function cases, each
 * correct by construction (it fires only behind an exact certificate, so
 * it emits no wrong closed forms and needs no differentiation check).  The
 * former parallel-Risch (pmint) heuristics Integrate`RischNorman and
 * Integrate`RischNormanBlake were removed in v0.163: ParallelMixedTower (a
 * later stage) subsumes both -- the transcendental case and the simple radical. */
static Expr* try_rischtranscendental(Expr* f, Expr* x) {
    Expr* result = call_stage("Integrate`RischTranscendental", f, x);
    if (!result) return NULL;
    if (result_is_unresolved(result, "Integrate`RischTranscendental")) {
        expr_free(result);
        return NULL;
    }
    /* "Correct by construction" did not hold: the single-extension ansatz let
     * SolveAlways solve for the user's parameters, and
     * Integrate[(1 + a + a E^u + u)/((1 + E^u)(1 + u)), u] shipped the a = 0
     * answer u - Log[1 + E^u] (review F1, 2026-11-16; fixed at the root in
     * rt_solve_ansatz).  The stage's answer is now checked like every
     * other's: rt_answer_verified (PossibleZeroQ of the residual, or of its
     * PowerExpand for an answer stated on the principal branch), else a decline. */
    bool ok = rt_answer_verified(result, f, x);
    if (!ok) { expr_free(result); return NULL; }
    return result;
}

/* An early, budgeted Risch probe for a LARGE transcendental integrand
 * (FriCAS comparison, C1.2).  On a tower integrand of a hundred-odd nodes the
 * cheap stages ahead of Risch grind before declining -- Linearity integrates
 * each term of the sum through the whole cascade, DerivativeDivides searches
 * substitutions: 4 s + 11.6 s unloaded, past 30 s under load, on integrands
 * that RischTranscendental closes in under a second (benchmark 259: 34
 * Automatic timeouts).  For such an integrand -- at least
 * RISCH_EARLY_MIN_NODES nodes, an Exp/Log/trig/hyperbolic kernel of x, no
 * radical of x -- the Risch stage runs first under a short budget
 * (Integrate`$RischEarlyBudget, default RISCH_EARLY_BUDGET_DEFAULT seconds).
 * It takes an answer only (verified as at stage 13); a decline, a certificate
 * or a timeout leaves the cascade exactly as before, except that a COMPLETED
 * probe (no timeout) spares stage 13 the same work.  Small integrands keep the
 * old order, where the cheap stages give the simpler forms. */
#define RISCH_EARLY_MIN_NODES 60
#define RISCH_EARLY_BUDGET_DEFAULT 4.0

/* An x-dependent Power with a non-integer exponent (a radical of x), or an
 * Exp/Log/trig/hyperbolic kernel of x: *rad and *kern record which. */
static void risch_early_scan(const Expr* e, const Expr* x, bool* rad, bool* kern) {
    if (!e || e->type != EXPR_FUNCTION || *rad) return;
    const Expr* h = e->data.function.head;
    if (h->type == EXPR_SYMBOL && depends_on_var(e, x)) {
        const char* n = h->data.symbol.name;
        if (n == SYM_Power && e->data.function.arg_count == 2) {
            const Expr* b = e->data.function.args[0];
            const Expr* p = e->data.function.args[1];
            bool base_e = b->type == EXPR_SYMBOL && b->data.symbol.name == SYM_E;
            if (base_e) *kern = true;
            else if (depends_on_var(b, x) && !(p->type == EXPR_INTEGER || p->type == EXPR_BIGINT)) {
                if (depends_on_var(p, x)) *kern = true; else *rad = true;
            }
        } else if (n == SYM_Log || n == SYM_Exp || n == SYM_Sin || n == SYM_Cos || n == SYM_Tan ||
                   n == SYM_Cot || n == SYM_Sec || n == SYM_Csc ||
                   strcmp(n, "Sinh") == 0 || strcmp(n, "Cosh") == 0 || strcmp(n, "Tanh") == 0 ||
                   strcmp(n, "Coth") == 0 || strcmp(n, "Sech") == 0 || strcmp(n, "Csch") == 0)
            *kern = true;
    }
    risch_early_scan(h, x, rad, kern);
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        risch_early_scan(e->data.function.args[i], x, rad, kern);
}

/* *completed: the probe ran to its end (an answer, a decline or a certificate),
 * as opposed to hitting its budget or being out of scope. */
static Expr* try_rischtranscendental_early(Expr* f, Expr* x, bool* completed) {
    *completed = false;
    if (node_count_capped(f, RISCH_EARLY_MIN_NODES) < RISCH_EARLY_MIN_NODES) return NULL;
    bool rad = false, kern = false;
    risch_early_scan(f, x, &rad, &kern);
    if (rad || !kern) return NULL;
    double budget = cascade_budget("Integrate`$RischEarlyBudget", RISCH_EARLY_BUDGET_DEFAULT);
    Expr* call = expr_new_function(expr_new_symbol("Integrate`RischTranscendental"),
        (Expr*[]){ expr_copy(f), expr_copy(x) }, 2);
    if (budget > 0)
        call = expr_new_function(expr_new_symbol(SYM_CPUTimeConstrained), (Expr*[]){
            call, expr_new_real(budget), expr_new_symbol(SYM_DollarAborted) }, 3);
    Expr* r = evaluate(call);
    expr_free(call);
    if (!r) return NULL;
    if (r->type == EXPR_SYMBOL && r->data.symbol.name == SYM_DollarAborted) { expr_free(r); return NULL; }
    *completed = true;
    if (result_is_unresolved(r, "Integrate`RischTranscendental") || !rt_answer_verified(r, f, x)) {
        expr_free(r);
        return NULL;
    }
    return r;
}

/* Stage 15c: two rewrites for the special-function tail (Campaign D7, the
 * cases FriCAS closes with Erf / Ei / PolyLog and the cascade left open).
 *  (a) A hyperbolic integrand in exponentials: Expand[Together[
 *      TrigToExp[f]]] is integrated once.  x^2 Tanh[x^2]/(1 + Tanh[x^2]) is
 *      x^2/2 - x^2 E^(-2 x^2)/2 (an Erf answer), Log[1 + x]/(1 + Coth[x]) is
 *      Log[1 + x]/2 - Log[1 + x] E^(-2 x)/2 (Ei by parts): no stage reads the
 *      hyperbolic spelling that way.
 *  (b) c Log[g], g carrying a trig/hyperbolic kernel, by parts with V = x:
 *      c (x Log[g] - INT x g'/g).  Log[Tan[x]/x] leaves x Csc[x] Sec[x] - 1,
 *      which the polylogarithm ladder closes.
 * Each answer is verified against f (rt_answer_verified); neither rewrite
 * re-enters itself (a static depth guard). */
/* A trig (circular) or hyperbolic head of x; hyp_only restricts it to the
 * hyperbolic ones. */
static bool exp_rewrite_scan(const Expr* e, const Expr* x, bool hyp_only) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    const Expr* h = e->data.function.head;
    if (h->type == EXPR_SYMBOL && depends_on_var((Expr*)e, (Expr*)x)) {
        const char* n = h->data.symbol.name;
        if (!hyp_only && (n == SYM_Sin || n == SYM_Cos || n == SYM_Tan || n == SYM_Cot || n == SYM_Sec || n == SYM_Csc))
            return true;
        if (strcmp(n, "Sinh") == 0 || strcmp(n, "Cosh") == 0 || strcmp(n, "Tanh") == 0 ||
            strcmp(n, "Coth") == 0 || strcmp(n, "Sech") == 0 || strcmp(n, "Csch") == 0)
            return true;
    }
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (exp_rewrite_scan(e->data.function.args[i], x, hyp_only)) return true;
    return false;
}
static bool exp_rewrite_has_trighyp(const Expr* e, const Expr* x) { return exp_rewrite_scan(e, x, false); }

static int exp_rewrite_depth = 0;

/* The rewritten integrand runs the whole cascade, so it is capped: a decline
 * here must stay cheap (Integrate`$ExpRewriteBudget, default 1 s; the closing cases take 0.1-0.4 s). */
#define EXP_REWRITE_BUDGET_DEFAULT 1.0
static Expr* exp_rewrite_integrate(Expr* g, Expr* x) {
    double budget = cascade_budget("Integrate`$ExpRewriteBudget", EXP_REWRITE_BUDGET_DEFAULT);
    Expr* call = expr_new_function(expr_new_symbol(SYM_Integrate), (Expr*[]){ expr_copy(g), expr_copy(x) }, 2);
    if (budget > 0)
        call = expr_new_function(expr_new_symbol(SYM_CPUTimeConstrained), (Expr*[]){
            call, expr_new_real(budget), expr_new_symbol(SYM_DollarFailed) }, 3);
    Expr* r = evaluate(call);
    expr_free(call);
    if (r && r->type == EXPR_SYMBOL && r->data.symbol.name == SYM_DollarFailed) { expr_free(r); return NULL; }
    return r;
}

static Expr* exp_rewrite_accept(Expr* F, Expr* f, Expr* x) {
    if (!F) return NULL;
    if (result_contains_head(F, "Integrate") || result_is_unresolved(F, "Integrate") ||
        (F->type == EXPR_FUNCTION && head_is(F, SYM_List)) || !rt_answer_verified(F, f, x)) {
        expr_free(F);
        return NULL;
    }
    return F;
}

static Expr* try_exp_rewrite(Expr* f, Expr* x) {
    if (exp_rewrite_depth > 0 || !exp_rewrite_has_trighyp(f, x) || node_count_capped(f, 200) >= 200)
        return NULL;
    Expr* result = NULL;
    exp_rewrite_depth++;
    /* (b) c Log[g] by parts, V = x */
    Expr* logf = NULL; Expr* c = NULL;
    if (head_is(f, SYM_Log) && f->data.function.arg_count == 1) { logf = f; c = expr_new_integer(1); }
    else if (head_is(f, SYM_Times)) {
        size_t nl = 0, li = 0;
        for (size_t i = 0; i < f->data.function.arg_count; i++) {
            Expr* a = f->data.function.args[i];
            if (head_is(a, SYM_Log) && a->data.function.arg_count == 1 && depends_on_var(a, x)) { nl++; li = i; }
            else if (depends_on_var(a, x)) { nl = 99; break; }
        }
        if (nl == 1) {
            logf = f->data.function.args[li];
            Expr* q = expr_new_function(expr_new_symbol(SYM_Times), (Expr*[]){ expr_copy(f),
                expr_new_function(expr_new_symbol(SYM_Power), (Expr*[]){ expr_copy(logf), expr_new_integer(-1) }, 2) }, 2);
            c = evaluate(q); expr_free(q);
        }
    }
    if (logf && c && exp_rewrite_has_trighyp(logf, x)) {
        Expr* g = logf->data.function.args[0];
        Expr* dg = expr_new_function(expr_new_symbol(SYM_D), (Expr*[]){ expr_copy(g), expr_copy(x) }, 2);
        Expr* w = expr_new_function(expr_new_symbol(SYM_Times), (Expr*[]){ expr_copy(x), dg,
            expr_new_function(expr_new_symbol(SYM_Power), (Expr*[]){ expr_copy(g), expr_new_integer(-1) }, 2) }, 3);
        Expr* wt = apply1_eval("Together", w);
        expr_free(w);
        Expr* R = wt ? exp_rewrite_integrate(wt, x) : NULL;
        if (wt) expr_free(wt);
        if (R && !result_contains_head(R, "Integrate") && !head_is(R, SYM_List)) {
            Expr* F = expr_new_function(expr_new_symbol(SYM_Times), (Expr*[]){ expr_copy(c),
                expr_new_function(expr_new_symbol(SYM_Plus), (Expr*[]){
                    expr_new_function(expr_new_symbol(SYM_Times), (Expr*[]){ expr_copy(x), expr_copy(logf) }, 2),
                    expr_new_function(expr_new_symbol(SYM_Times), (Expr*[]){ expr_new_integer(-1), R }, 2) }, 2) }, 2);
            Expr* Fe = evaluate(F); expr_free(F);
            result = exp_rewrite_accept(Fe, f, x);
        } else if (R) expr_free(R);
    }
    if (c) expr_free(c);
    /* (a) the exponential spelling, for a HYPERBOLIC integrand only: a circular
     * one is already read over Q(i) by the Risch stage and LogByParts, and the
     * rewrite then only costs its budget (twice: the fixed point re-enters) */
    if (!result && exp_rewrite_scan(f, x, true)) {
        Expr* t = apply1_eval("TrigToExp", f);
        Expr* tg = t ? apply1_eval("Together", t) : NULL;
        Expr* g = tg ? apply1_eval("Expand", tg) : NULL;
        if (t) expr_free(t);
        if (tg) expr_free(tg);
        if (g && !exp_rewrite_has_trighyp(g, x) && !expr_eq(g, f)) {
            Expr* F = exp_rewrite_integrate(g, x);
            result = exp_rewrite_accept(F, f, x);
        }
        if (g) expr_free(g);
    }
    exp_rewrite_depth--;
    return result;
}

/* Stage 3: CRC integral table.  Loaded from disk on first invocation
 * (lazy) so unaffected sessions pay nothing for it.  The table bounds its own
 * rule recursion (Integrate`CRCRec, 256 levels) and checks every answer on the
 * real line before returning it; see src/internal/CRCMathTablesIntegrals.m. */
static MthLazyLoad crc_load;        /* attempt state; see mathilda_lazy_due */
static bool crc_load_succeeded  = false;

/* Load the CRC integral table lazily. Path resolution (mathilda_resolve_
 * internal) is CWD-independent and matches what LoadModule uses, so this works
 * from a relocated/installed binary as well as from the repo root or tests/. */
static void crc_lazy_load(void) {
    if (!mathilda_lazy_due(&crc_load)) return;

    char path[2048];
    if (!mathilda_resolve_internal("CRCMathTablesIntegrals.m",
                                   path, sizeof(path))) {
        mathilda_lazy_record(&crc_load, 0);
        mth_message("Integrate`CRCTable", "nofile",
            "cannot locate src/internal/CRCMathTablesIntegrals.m on disk.");
        return;
    }

    /* The attempt is recorded only once the read has run to its end: a read
     * cut short by an abort (or a timeout jump, which never returns here) left
     * the table half defined, and the next call reads it again.  A COMPLETE
     * read is final for the symtab generation: the file's last statement
     * Protects IntegrateTable, so a second read fails on every rule
     * (SetDelayed::write) -- see mathilda_lazy_due. */
    int opened = 0;
    Expr* res = mathilda_run_file(path, &opened);
    bool aborted = res && eval_is_inflight_abort(res);
    bool failed = res && res->type == EXPR_SYMBOL
                      && res->data.symbol.name == SYM_DollarFailed;
    if (res) expr_free(res);
    if (aborted) return;
    mathilda_lazy_record(&crc_load, opened);
    crc_load_succeeded = opened && !failed;
}

static Expr* try_crctable(Expr* f, Expr* x) {
    crc_lazy_load();
    if (!crc_load_succeeded) return NULL;

    Expr* result = call_stage("Integrate`CRCTable", f, x);
    if (!result) return NULL;

    /* $Failed: the table declined -- its answer failed the real-line
     * derivative check, or a rule recursed past the table's depth bound. */
    if (result->type == EXPR_SYMBOL && result->data.symbol.name == SYM_DollarFailed) {
        expr_free(result);
        return NULL;
    }

    /* "Failed" sentinels: either the public head is unresolved (no
     * rule matched the CRCTable wrapper) or the internal IntegrateTable
     * head leaked through (table lookup found no matching formula).
     * The IntegrateTable scan is deep — a partial-match rule like
     * `IntegrateTable[a_ f_, x_] /; FreeQ[a, x] := a IntegrateTable[f, x]`
     * can leave `IntegrateTable[...]` nested under Times/Plus when the
     * inner call has no matching formula; that must also count as
     * unresolved so Integrate falls back to its own unevaluated form. */
    if (result_is_unresolved(result, "Integrate`CRCTable") ||
        result_contains_head(result, "IntegrateTable")) {
        expr_free(result);
        return NULL;
    }
    return result;
}

/* Stage: the Gradshteyn & Ryzhik table (src/internal/GRTable.m, records in
 * src/internal/GRTables/).  The engine and each interval's records load on
 * first use.  A record matches by unification: its parameters are solved from
 * the query, the book's conditions are checked, and the answer is tested
 * numerically before it is returned.  The table holds only formulas the rest
 * of the cascade does not close (tools/gr/build_table.py), and it runs LAST in
 * both cascades, so it fills gaps rather than replacing an algorithm.
 * $Failed or a surviving engine head is a decline. */
#define MAX_GR_DEPTH 8
static int gr_depth = 0;
static MthLazyLoad gr_load;   /* attempt state; see mathilda_lazy_due */
static bool gr_load_succeeded = false;

static bool gr_lazy_load(void) {
    if (mathilda_lazy_due(&gr_load)) {
        mth_msg_suppress_push();
        gr_load_succeeded = mathilda_lazy_load_module(&gr_load, "GRTable.m") != 0;
        mth_msg_suppress_pop();
        if (!gr_load_succeeded)
            mth_message("Integrate`GRTable", "nofile",
                "cannot locate src/internal/GRTable.m on disk.");
    }
    return gr_load_succeeded;
}

/* Evaluate one engine call (consumed); NULL on a decline.  The depth guard
 * stops a table answer whose self-check integrates from re-entering. */
/* r holds ComplexInfinity or Indeterminate anywhere inside.  A table or
 * convolution formula valid off a set of parameter values (Csc[nu Pi] for
 * non-integer nu) instantiated ON that set is a 0 * Infinity husk, not a
 * value: Integrate[E^(n x - beta Sinh[x]), {x, 0, Infinity}, Assumptions ->
 * Element[n, Integers] && n >= 1 && beta > 0] returned
 * -(-1)^n Pi (AngerJ[-n, beta] - BesselJ[-n, beta]) ComplexInfinity
 * (Mathar M7296).  The stage declines; the cascade goes on. */
static bool result_has_singular_value(const Expr* e) {
    if (!e) return false;
    if (e->type == EXPR_SYMBOL)
        return e->data.symbol.name == SYM_ComplexInfinity ||
               e->data.symbol.name == SYM_Indeterminate;
    if (e->type != EXPR_FUNCTION) return false;
    if (result_has_singular_value(e->data.function.head)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (result_has_singular_value(e->data.function.args[i])) return true;
    return false;
}

/* ---- Gamma[a, 0]: the incomplete gamma at its branch point --------------
 *
 * Several stages produce Gamma[a, 0] for a symbolic a: Newton-Leibniz
 * evaluates the antiderivative -Gamma[a, t] of t^(a-1) E^-t at t = 0, and the
 * G&R table instantiates Gamma[nu, mu u] at u = 0.  As a value it is
 * Gamma[a] exactly when Re[a] > 0 -- the integral converges at the endpoint --
 * and the integral DIVERGES otherwise; left as is it states neither, and it
 * was returned even under Assumptions refuting convergence
 * (Integrate[t^k E^-t, {t, 0, Infinity}, Assumptions -> k < -1]).  Each such
 * occurrence is rewritten to Gamma[a] under the condition Re[a] > 0, decided
 * against the assumptions: proved -> the bare value, refuted -> no value
 * (NULL: the integral diverges), open -> a ConditionalExpression stating it.
 * A numeric a is left alone (Gamma[a, 0] evaluates itself there). */
static Expr* gz_rewrite(const Expr* e, Expr** conds, size_t* nc, size_t cap) {
    if (e->type != EXPR_FUNCTION) return expr_copy((Expr*)e);
    size_t n = e->data.function.arg_count;
    if (n == 2 && e->data.function.head->type == EXPR_SYMBOL &&
        e->data.function.head->data.symbol.name == SYM_Gamma &&
        e->data.function.args[1]->type == EXPR_INTEGER &&
        e->data.function.args[1]->data.integer == 0 && *nc < cap) {
        Expr* a = e->data.function.args[0];
        Expr* nq = eval_and_free(expr_new_function(expr_new_symbol(SYM_NumericQ),
                                     (Expr*[]){ expr_copy(a) }, 1));
        bool numeric = nq && nq->type == EXPR_SYMBOL && nq->data.symbol.name == SYM_True;
        if (nq) expr_free(nq);
        if (!numeric) {
            Expr* a2 = gz_rewrite(a, conds, nc, cap);
            if (*nc < cap) {
                Expr* re = expr_new_function(expr_new_symbol(SYM_Re),
                                             (Expr*[]){ expr_copy(a2) }, 1);
                conds[(*nc)++] = expr_new_function(expr_new_symbol(SYM_Greater),
                                     (Expr*[]){ re, expr_new_integer(0) }, 2);
                return expr_new_function(expr_new_symbol(SYM_Gamma),
                                         (Expr*[]){ a2 }, 1);
            }
            return expr_new_function(expr_copy(e->data.function.head),
                                     (Expr*[]){ a2, expr_new_integer(0) }, 2);
        }
    }
    Expr** args = malloc((n ? n : 1) * sizeof(Expr*));
    for (size_t i = 0; i < n; i++)
        args[i] = gz_rewrite(e->data.function.args[i], conds, nc, cap);
    Expr* r = expr_new_function(expr_copy(e->data.function.head), args, n);
    free(args);
    return r;
}

/* Consumes r; returns the resolved value, or NULL when the assumptions refute
 * convergence.  See the block comment above. */
static Expr* definite_resolve_gamma_at_zero(Expr* r, Expr* assumptions) {
    Expr* conds[16];
    size_t nc = 0;
    Expr* v = gz_rewrite(r, conds, &nc, 16);
    if (nc == 0) { expr_free(v); return r; }
    Expr* cond = nc == 1 ? conds[0]
                         : expr_new_function(expr_new_symbol(SYM_And), conds, nc);
    Expr* sc = eval_and_free(assumptions
        ? expr_new_function(expr_new_symbol(SYM_Simplify),
                            (Expr*[]){ cond, expr_copy(assumptions) }, 2)
        : expr_new_function(expr_new_symbol(SYM_Simplify), (Expr*[]){ cond }, 1));
    if (sc && assumptions && !(sc->type == EXPR_SYMBOL &&
                               (sc->data.symbol.name == SYM_True ||
                                sc->data.symbol.name == SYM_False))) {
        Expr* rf = eval_and_free(expr_new_function(expr_new_symbol(SYM_Refine),
                                     (Expr*[]){ expr_copy(sc), expr_copy(assumptions) }, 2));
        if (rf && rf->type == EXPR_SYMBOL &&
            (rf->data.symbol.name == SYM_True || rf->data.symbol.name == SYM_False)) {
            expr_free(sc); sc = rf;
        } else if (rf) expr_free(rf);
    }
    if (!sc) { expr_free(v); return r; }
    if (sc->type == EXPR_SYMBOL && sc->data.symbol.name == SYM_False) {
        expr_free(sc); expr_free(v); expr_free(r);
        return NULL;
    }
    expr_free(r);
    if (sc->type == EXPR_SYMBOL && sc->data.symbol.name == SYM_True) {
        expr_free(sc);
        return eval_and_free(v);
    }
    Expr* out;
    if (v->type == EXPR_FUNCTION && v->data.function.head->type == EXPR_SYMBOL &&
        v->data.function.head->data.symbol.name == SYM_ConditionalExpression &&
        v->data.function.arg_count == 2) {
        Expr* both = expr_new_function(expr_new_symbol(SYM_And),
                         (Expr*[]){ expr_copy(v->data.function.args[1]), sc }, 2);
        out = expr_new_function(expr_new_symbol(SYM_ConditionalExpression),
                  (Expr*[]){ expr_copy(v->data.function.args[0]), both }, 2);
        expr_free(v);
    } else {
        out = expr_new_function(expr_new_symbol(SYM_ConditionalExpression),
                                (Expr*[]){ v, sc }, 2);
    }
    return eval_and_free(out);
}

static Expr* gr_run(Expr* call, const char* engine_head) {
    if (gr_depth >= MAX_GR_DEPTH) { expr_free(call); return NULL; }
    gr_depth++;
    mth_msg_suppress_push();
    Expr* r = evaluate(call);
    mth_msg_suppress_pop();
    gr_depth--;
    expr_free(call);
    if (!r) return NULL;
    if ((r->type == EXPR_SYMBOL && (r->data.symbol.name == SYM_DollarFailed ||
                                    r->data.symbol.name == SYM_Indeterminate ||
                                    r->data.symbol.name == SYM_ComplexInfinity)) ||
        result_has_singular_value(r) ||
        result_contains_head(r, engine_head) ||
        result_contains_head(r, "Integrate")) {
        expr_free(r);
        return NULL;
    }
    return r;
}

static Expr* try_grtable(Expr* f, Expr* x) {
    if (!gr_lazy_load()) return NULL;
    Expr* call = expr_new_function(expr_new_symbol("GRTable`RunIndefinite"),
        (Expr*[]){ expr_copy(f), expr_copy(x) }, 2);
    return gr_run(call, "GRTable`RunIndefinite");
}

/* A ConditionalExpression is a decline unless the method is pinned
 * (conditional_ok): its open condition is a book condition the Assumptions
 * did not settle, often the case split of a sibling formula (a parity, or
 * p^2 <= 1 under p^2 >= 1), so the cascade goes on, as at the Roach early
 * slot. */
static Expr* try_grtable_definite(Expr* f, Expr* x, Expr* a, Expr* b, Expr* assumptions,
                                  bool conditional_ok) {
    if (!gr_lazy_load()) return NULL;
    Expr* call = expr_new_function(expr_new_symbol("GRTable`RunDefinite"),
        (Expr*[]){ expr_copy(f), expr_copy(x), expr_copy(a), expr_copy(b),
                   assumptions ? expr_copy(assumptions) : expr_new_symbol(SYM_True) }, 5);
    Expr* r = gr_run(call, "GRTable`RunDefinite");
    if (r && !conditional_ok && r->type == EXPR_FUNCTION &&
        r->data.function.head->type == EXPR_SYMBOL &&
        r->data.function.head->data.symbol.name == SYM_ConditionalExpression) {
        expr_free(r);
        return NULL;
    }
    return r;
}

/* Stage: ParallelMixedTower.  A parallel (Risch-Norman) integrator over a
 * simple radical in a mixed transcendental tower (S. Blake, Parallel
 * Integration over Simple Radical Extensions II), implemented as a Wolfram-
 * language package in src/internal/mixed/ParallelMixed.m and loaded lazily on
 * first use exactly like the CRC table above -- sessions that never reach this
 * cascade stage pay nothing for it. */
static MthLazyLoad pmt_load;   /* attempt state; see mathilda_lazy_due */
static bool pmt_load_succeeded  = false;
/* Async-jump defer (crash-safety inside TimeConstrained) + re-entry guard; see
 * core.c.  tc_async_region_active is non-zero while a heavy method is already
 * running, so the package's internal Integrate[] on a sub-problem declines here
 * rather than re-entering the method and looping. */
void tc_async_defer_push(void);
void tc_async_defer_pop(void);
int  tc_async_region_active(void);

static void pmt_lazy_load(void) {
    if (!mathilda_lazy_due(&pmt_load)) return;
    /* mathilda_load_module rather than a bare mathilda_run_file: it carries a
     * load-once memo keyed on the relpath, which ParallelMixedSpecial.m also
     * loads Part II through.  Without the shared memo a session that reaches
     * both methods parsed and evaluated this 217 KB file TWICE (~1 s each),
     * re-running EndPackage[] and the logrewrite load -- harmless semantically
     * (the definitions are just re-Set) but a visible cold-start cost and a
     * source of duplicated Print output. */
    if (mathilda_lazy_load_module(&pmt_load, "mixed/ParallelMixed.m")) {
        pmt_load_succeeded = true;
        return;
    }
    mth_message("Integrate`ParallelMixedTower", "nofile",
        "cannot locate src/internal/mixed/ParallelMixed.m on disk.");
}

/* Cold-session autoload of the package's public functions.  The package is
 * loaded lazily (above), so in a fresh session ParallelMixed`BuildTower[...],
 * ParallelMixed`ParallelIntegrateMixed[...] or ParallelMixed`ParallelMixedData[...]
 * used to stay unevaluated, with no message, until some Integrate call had
 * reached the method.  Each public function symbol carries this builtin: before
 * the load it loads the package and re-evaluates the call (now meeting the
 * package's DownValues); once loaded it returns NULL at once, so the package's
 * own rules apply and the cost is one flag test per call.  The KummerRadicals`
 * functions (shared with Trager) load their own file the same way.  A busy flag
 * stops a call made while the file is being read from re-entering the load. */
static MthLazyLoad kummer_load;   /* attempt state; see mathilda_lazy_due */
static bool kummer_load_succeeded = false;
static int  pm_autoload_busy = 0;

static void kummer_lazy_load(void) {
    if (!mathilda_lazy_due(&kummer_load)) return;
    if (mathilda_lazy_load_module(&kummer_load, "mixed/KummerRadicals.m"))
        kummer_load_succeeded = true;
}

static Expr* pm_autoload(Expr* res, void (*loader)(void), const bool* loaded) {
    if (*loaded || pm_autoload_busy) return NULL;
    pm_autoload_busy = 1;
    loader();
    pm_autoload_busy = 0;
    if (!*loaded) return NULL;
    return evaluate(res);   /* borrows res; the package's rules now apply */
}

static Expr* builtin_pmt_autoload(Expr* res) {
    return pm_autoload(res, pmt_lazy_load, &pmt_load_succeeded);
}

static Expr* builtin_kummer_autoload(Expr* res) {
    return pm_autoload(res, kummer_lazy_load, &kummer_load_succeeded);
}

/* True iff `r` is a {"not elementary", ...} list -- the ParallelMixedTower
 * package's RIGOROUS non-elementarity certificate (paper Algorithm 4, the three
 * guarded NotElementary exits: a non-constant residue exactly decided in the
 * residue field, a proved non-torsion residue divisor, or a verified
 * residue-free holomorphic remainder insolvable under the exact proved bounds).
 * A {"failed", ...} list, by contrast, is an inconclusive give-up that proves
 * nothing -- the classical parallel method's failure -- and must NOT warn.  The
 * package draws that boundary internally; here we only read the leading tag. */
static bool pmt_is_nonelementary_certificate(const Expr* r) {
    if (!r || r->type != EXPR_FUNCTION) return false;
    Expr* h = r->data.function.head;
    if (!h || h->type != EXPR_SYMBOL || h->data.symbol.name != SYM_List) return false;
    if (r->data.function.arg_count < 1) return false;
    const Expr* a0 = r->data.function.args[0];
    return a0 && a0->type == EXPR_STRING
        && strcmp(a0->data.string, "not elementary") == 0;
}

/* The reason of a certificate withdrawn because the integrand is identically
 * zero on part of its domain (integrate_vanishes_on_region): there 0 is an
 * antiderivative, so "not elementary" would hold on the other part only, and
 * the verdict is "undecided". */
static const char INTG_ZERO_REGION[] =
    "the integrand is zero on part of its domain and has no elementary antiderivative on another";
static void integrate_announce_incomplete(Expr* f, Expr* x, const Expr* result);
static const char* incomplete_reason(const Expr* r);
/* How often RischTranscendental withdrew its certificate that way; the cascade
 * compares it around the stage, as it does g_integrate_nonelem_announced. */
static unsigned long g_integrate_zero_region_count = 0;

/* A method's result `r` (consumed): a {"not elementary", ...} certificate for
 * an f that is zero on part of its domain becomes {"implementation
 * incomplete", INTG_ZERO_REGION}; anything else is returned as it is. */
static Expr* intg_certificate_on_domain(Expr* r, const Expr* f, const Expr* x) {
    if (!pmt_is_nonelementary_certificate(r) || !integrate_vanishes_on_region(f, x)) return r;
    expr_free(r);
    Expr* items[2] = { expr_new_string("implementation incomplete"), expr_new_string(INTG_ZERO_REGION) };
    return expr_new_function(expr_new_symbol(SYM_List), items, 2);
}

/* The Integrate`ParallelMixedTower method symbol.  A thin C builtin so the
 * qualified-symbol surface Integrate`ParallelMixedTower[f, x] is callable from a
 * cold session without paying the ~1s package load until it is actually reached:
 * the builtin loads the .m worker lazily and delegates to it, returning the
 * worker's value unchanged -- the antiderivative, $Failed, or a List
 * certificate/failure.
 *
 * The delegation runs inside an async-jump-deferred region
 * (tc_async_defer_push/pop): the package is malloc-heavy, and under an outer
 * TimeConstrained the SIGPROF handler could otherwise siglongjmp out of a
 * regular malloc (an Expr node, a FLINT structure) and crash.  Deferred, the
 * deadline is still enforced at safe points (tc_check_deadline every rewrite
 * step, tc_alloc_safepoint after each GMP alloc), so a runaway is still aborted
 * -- just cleanly.  tc_async_region_active doubles as the single re-entry guard
 * through which both the direct call and the cascade stage pass.  Both the defer
 * count and the message-suppression depth are save/restored by tc_run_guarded,
 * so a timeout unwinding through here leaves neither stuck.
 *
 * Time budgets.  The package carries three CPU-time backstops
 * ($ParallelMixedTimeBudget 45 s for the solve, $ParallelMixedVerifyBudget 15 s
 * for the numeric verification, $RewriteBudget 30 s for the real-form rewrite of
 * the logarithms).  They exist for the Automatic cascade, which runs this stage
 * on integrands nobody chose for it and must get out of the way.  An explicit
 * request -- Method -> "ParallelMixedTower" or the qualified symbol -- is a
 * deliberate request for the full decision, so all three are Blocked to
 * Infinity: the method runs until it answers, declines on its own terms, or the
 * caller's TimeConstrained fires.  (An exhausted verify budget ACCEPTED the
 * antiderivative unverified as the principal branch; unbounded, every explicit
 * answer is verified to completion.)  The cascade arms pmt_in_cascade, consumed
 * here exactly like pms_in_cascade (see its comment), so an unwind out of a
 * cascade call cannot hand the backstops to the next explicit call or vice versa. */
static int pmt_in_cascade = 0;

/* Evaluate a heavy method's package call (borrowed) under a recovery point:
 * a FLINT exception raised inside (FLINT::exc) becomes the failure tuple
 * {"failed", "internal error: FLINT exception"} -- a decline, so the cascade
 * moves on -- instead of aborting the whole top-level evaluation.
 *
 * A $RecursionLimit overflow inside does not abort: it leaves every enclosing
 * loop in a one-rewrite degraded mode, in which the package's own decline
 * branches can be skipped, so nothing produced in that state is evidence of
 * anything -- neither an antiderivative nor a certificate.  It becomes the
 * failure tuple, and the overflow, now contained, is cleared: left set, the
 * REST of the cascade ran degraded (the GR table's lookup stopped after one
 * rewrite and was accepted as an answer). */
static Expr* integrate_method_eval_guarded(Expr* call) {
    bool faulted = false;
    bool overflow_before = eval_overflow_fired();
    Expr* r = tc_evaluate_fault_guarded(call, &faulted);
    if (!overflow_before && eval_overflow_fired()) {
        if (r) expr_free(r);
        eval_overflow_clear();
        return expr_new_function(expr_new_symbol(SYM_List),
            (Expr*[]){ expr_new_string("failed"),
                       expr_new_string("internal error: $RecursionLimit exceeded") }, 2);
    }
    if (r) return r;
    return expr_new_function(expr_new_symbol(SYM_List),
        (Expr*[]){ expr_new_string("failed"),
                   expr_new_string(faulted ? "internal error: FLINT exception"
                                           : "internal error: evaluation abandoned") }, 2);
}

static Expr* builtin_integrate_pmt(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count != 2) return NULL;
    if (tc_async_region_active()) return NULL;   /* no self re-entry / nested heavy method */
    pmt_lazy_load();
    if (!pmt_load_succeeded) return NULL;

    int cascade = pmt_in_cascade;
    pmt_in_cascade = 0;            /* consume; see pms_in_cascade */

    tc_async_defer_push();
    /* Suppress the package's own diagnostics (BuildTower::function on an
     * unsupported generator, etc.): as a method probe it must not spew to the
     * user.  The fired-counter that the package's internal Check reads still
     * advances while suppressed, so its failure detection is unaffected. */
    mth_msg_suppress_push();
    Expr* result;
    if (cascade) {
        Expr* call = expr_new_function(
            expr_new_symbol("ParallelMixed`ParallelIntegrateMixed"),
            (Expr*[]){ expr_copy(res->data.function.args[0]),
                       expr_copy(res->data.function.args[1]) }, 2);
        result = integrate_method_eval_guarded(call);
        expr_free(call);
    } else {
        /* Block[{$ParallelMixedTimeBudget = Infinity, $ParallelMixedVerifyBudget
         * = Infinity, $RewriteBudget = Infinity}, worker[f, x]] -- Block so the
         * backstops are restored on every exit path, including a TimeConstrained
         * unwind; fully qualified, since a misspelt context would bind a
         * different symbol and silently leave the backstop in force. */
        static const char* const budgets[] = {
            "ParallelMixed`$ParallelMixedTimeBudget",
            "ParallelMixed`$ParallelMixedVerifyBudget",
            "ParallelMixed`$RewriteBudget" };
        Expr* binds[3];
        for (int i = 0; i < 3; i++)
            binds[i] = expr_new_function(expr_new_symbol(SYM_Set),
                (Expr*[]){ expr_new_symbol(budgets[i]), expr_new_symbol(SYM_Infinity) }, 2);
        Expr* call = expr_new_function(
            expr_new_symbol("ParallelMixed`ParallelIntegrateMixed"),
            (Expr*[]){ expr_copy(res->data.function.args[0]),
                       expr_copy(res->data.function.args[1]) }, 2);
        Expr* locals = expr_new_function(expr_new_symbol(SYM_List), binds, 3);
        Expr* blk = expr_new_function(expr_new_symbol(SYM_Block),
                                      (Expr*[]){ locals, call }, 2);
        result = integrate_method_eval_guarded(blk);
        expr_free(blk);
    }
    mth_msg_suppress_pop();
    tc_async_defer_pop();
    /* $RecursionLimit inside the package: integrate_method_eval_guarded. */
    /* A {"not elementary", ...} certificate is the package's PROOF that no
     * elementary antiderivative exists -- report it Mathematica-style, exactly
     * as RischTranscendental does for its own field decision.  Emitted after the
     * message-mute region (the diagnostic is about the user's integrand, not a
     * package probe) and after the async-defer pop.  The result itself is
     * returned unchanged: the qualified-symbol surface still exposes the raw
     * certificate, and the cascade/Method stage (try_parallelmixedtower) still
     * discards the List to leave Integrate[...] unevaluated. */
    result = intg_certificate_on_domain(result, res->data.function.args[0], res->data.function.args[1]);
    if (pmt_is_nonelementary_certificate(result))
        integrate_announce_nonelementary(res->data.function.args[0],
                                         res->data.function.args[1]);
    integrate_announce_incomplete(res->data.function.args[0], res->data.function.args[1], result);
    return result;   /* expression, $Failed, or a List certificate/failure */
}

/* True if e is (structurally) a rational function -- built only from numbers,
 * symbols, Plus, Times, Rational/Complex, and Power with an integer exponent.  A
 * non-integer power (a radical) or any other head (Log, Exp, Sin, ...) makes it
 * non-rational.  ParallelMixedTower's value is the radical/transcendental-tower
 * case; a pure rational function is BronsteinRational's job (an earlier stage),
 * so the cascade must NOT spend this stage's search on one -- notably a
 * PARAMETRIC rational that BronsteinRational declines, which would otherwise
 * burn the full iPIM attempt before failing anyway. */
static bool pmt_is_rational_structure(const Expr* e) {
    if (!e) return true;
    switch (e->type) {
        case EXPR_INTEGER: case EXPR_BIGINT: case EXPR_REAL: case EXPR_SYMBOL:
            return true;
        case EXPR_FUNCTION: {
            if (e->data.function.head->type != EXPR_SYMBOL) return false;
            const char* h = e->data.function.head->data.symbol.name;
            size_t n = e->data.function.arg_count;
            if (h == SYM_Plus || h == SYM_Times ||
                h == SYM_Rational || h == SYM_Complex) {
                for (size_t i = 0; i < n; i++)
                    if (!pmt_is_rational_structure(e->data.function.args[i]))
                        return false;
                return true;
            }
            if (h == SYM_Power && n == 2) {
                if (e->data.function.args[1]->type != EXPR_INTEGER) return false;
                return pmt_is_rational_structure(e->data.function.args[0]);
            }
            return false;   /* Log, Exp, Sin, Sqrt(=Power^rational), ... */
        }
        default: return false;   /* String, NDArray, ... */
    }
}

/* True iff `e` contains the symbol `x` anywhere (structural). */
static bool pmt_depends(const Expr* e, const Expr* x) {
    if (!e) return false;
    if (expr_eq((Expr*)e, (Expr*)x)) return true;
    if (e->type != EXPR_FUNCTION) return false;
    if (pmt_depends(e->data.function.head, x)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (pmt_depends(e->data.function.args[i], x)) return true;
    return false;
}

/* ParallelMixedTower decides ELEMENTARY integrands: a tower of exp/log over the
 * rational functions, with trig/hyperbolic (and their inverses) and radicals
 * rewritten into it.  A kernel outside that class applied to an x-dependent
 * argument -- LegendreP[n, m, Cos[x]], an unknown g[Cos[x]] -- is not modelled:
 * the package used to treat it as a CONSTANT after substituting a tower variable
 * for its argument, returning a confident wrong antiderivative with the tower
 * variable leaked into it (Mathar M13537: (2 g[r25])/(n + n Tan[...]^2) for
 * Integrate[g[Cos[t]] Sin[n (z - t)], t]).  Such an integrand is outside the
 * stage's class, so it declines. */
static bool pmt_has_foreign_kernel(const Expr* e, const Expr* x) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    if (!pmt_depends(e, x)) return false;
    if (e->data.function.head->type != EXPR_SYMBOL) return true;
    static const char* const ELEM[] = {
        "Plus", "Times", "Power", "Sqrt", "Exp", "Log", "Rational", "Complex",
        "Sin", "Cos", "Tan", "Cot", "Sec", "Csc",
        "Sinh", "Cosh", "Tanh", "Coth", "Sech", "Csch",
        "ArcSin", "ArcCos", "ArcTan", "ArcCot", "ArcSec", "ArcCsc",
        "ArcSinh", "ArcCosh", "ArcTanh", "ArcCoth", "ArcSech", "ArcCsch", NULL };
    const char* h = e->data.function.head->data.symbol.name;
    bool ok = false;
    for (int i = 0; ELEM[i]; i++) if (strcmp(h, ELEM[i]) == 0) { ok = true; break; }
    if (!ok) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (pmt_has_foreign_kernel(e->data.function.args[i], x)) return true;
    return false;
}

/* True iff `r` mentions a user-level symbol that occurs in neither `f` nor `x`
 * -- a variable leaked out of an internal substitution.  System symbols (Pi, E,
 * I, builtin heads) are exempt, and so are the bound variables of a Function
 * (RootSum[Function[z, ...], ...]); a Module local (Temporary) is NOT exempt
 * anywhere else, since an attribute alone once let the unassigned
 * ParallelMixed`Private`r$NNN through as the "antiderivative". */
#define PMT_MAX_BOUND 32
static bool pmt_leaks_symbol_b(const Expr* r, const Expr* f, const Expr* x,
                               const Expr** bound, int nb) {
    if (!r) return false;
    if (r->type == EXPR_SYMBOL) {
        for (int i = 0; i < nb; i++)
            if (expr_eq((Expr*)r, (Expr*)bound[i])) return false;
        if (pmt_depends(f, r) || expr_eq((Expr*)r, (Expr*)x)) return false;
        SymbolDef* d = symtab_lookup(r->data.symbol.name);
        if (d && (d->module_temp || (d->attributes & ATTR_TEMPORARY))) return true;
        if (d && (d->is_system || d->builtin_func || d->attributes)) return false;
        return true;
    }
    if (r->type != EXPR_FUNCTION) return false;
    const Expr* h = r->data.function.head;
    if (h->type == EXPR_SYMBOL && h->data.symbol.name == SYM_Function &&
        r->data.function.arg_count >= 2) {
        /* Function[v, body] / Function[{v1, ...}, body]: v is bound in body */
        const Expr* v = r->data.function.args[0];
        const Expr* nbound[PMT_MAX_BOUND];
        int n = nb < PMT_MAX_BOUND ? nb : PMT_MAX_BOUND;
        for (int i = 0; i < n; i++) nbound[i] = bound[i];
        if (v->type == EXPR_SYMBOL && n < PMT_MAX_BOUND) nbound[n++] = v;
        else if (v->type == EXPR_FUNCTION)
            for (size_t i = 0; i < v->data.function.arg_count && n < PMT_MAX_BOUND; i++)
                if (v->data.function.args[i]->type == EXPR_SYMBOL)
                    nbound[n++] = v->data.function.args[i];
        for (size_t i = 1; i < r->data.function.arg_count; i++)
            if (pmt_leaks_symbol_b(r->data.function.args[i], f, x, nbound, n)) return true;
        return false;
    }
    if (pmt_leaks_symbol_b(h, f, x, bound, nb)) return true;
    for (size_t i = 0; i < r->data.function.arg_count; i++)
        if (pmt_leaks_symbol_b(r->data.function.args[i], f, x, bound, nb)) return true;
    return false;
}

static bool pmt_leaks_symbol(const Expr* r, const Expr* f, const Expr* x) {
    return pmt_leaks_symbol_b(r, f, x, NULL, 0);
}

/* Automatic-cascade / Method -> "ParallelMixedTower" stage: evaluate the method
 * symbol and decline (continue the cascade) unless it returned an
 * antiderivative.  ParallelIntegrateMixed signals "no result" with $Failed (a
 * tower-build failure) or a List (a certificate {"not elementary", ...} or a
 * failure tuple {"failed", ...}); an antiderivative is never a bare List.  An
 * unresolved head means the .m worker never loaded. */
/* True when `result`, returned by the ParallelMixedTower method symbol for
 * (f, x), is not an antiderivative: an unresolved head, $Failed, a List (a
 * certificate or a failure tuple), a leaked internal symbol, or the worker's
 * own call left unevaluated (its package definitions are missing). */
static bool pmt_result_declines(const Expr* result, const Expr* f, const Expr* x) {
    return result_is_unresolved((Expr*)result, "Integrate`ParallelMixedTower") ||
        (result->type == EXPR_SYMBOL &&
         result->data.symbol.name == SYM_DollarFailed) ||
        (result->type == EXPR_FUNCTION &&
         result->data.function.head->type == EXPR_SYMBOL &&
         result->data.function.head->data.symbol.name == SYM_List) ||
        pmt_leaks_symbol(result, f, x) ||
        result_contains_head((Expr*)result, "ParallelMixed`ParallelIntegrateMixed");
}

static bool pms_symbolic_transcendental_power(const Expr* e, const Expr* x);
static Expr* try_parallelmixedtower(Expr* f, Expr* x, bool cascade) {
    /* Skip pure rational functions -- BronsteinRational owns them (see above). */
    if (pmt_is_rational_structure(f)) return NULL;
    /* the Automatic cascade skips a symbolic power of a transcendental function,
     * as for ParallelMixedSpecial: ArcSin[b x]^-k spent 45 s here to decline.
     * The elementary closes of such powers (Sin[x]^n Cos[x], Log[x]^n/x) are
     * DerivativeDivides', earlier in the cascade. */
    if (cascade && pms_symbolic_transcendental_power(f, x)) return NULL;
    if (pmt_has_foreign_kernel(f, x)) return NULL;   /* outside the elementary class */
    pmt_in_cascade = cascade;   /* consumed by builtin_integrate_pmt: backstop budgets */
    Expr* result = call_stage("Integrate`ParallelMixedTower", f, x);
    pmt_in_cascade = 0;         /* the builtin may have declined before consuming it */
    if (!result) return NULL;
    if (pmt_result_declines(result, f, x)) {
        expr_free(result);
        return NULL;
    }
    return result;
}

/* ------------------------------------------------------------------------- *
 * Methods: Trager and TragerKauers.
 * ------------------------------------------------------------------------- *
 * Trager's algorithm for algebraic functions over a simple radical extension
 * (Trager 1984; Integrate[f, x, Method -> "Trager"]) and the same pipeline with
 * Kauers' Groebner-basis heuristic for the logarithmic part (Kauers 2008;
 * Method -> "TragerKauers").  Both are written in Mathilda's own language in
 * src/internal/trager/ and loaded on first use.  The worker
 * Trager`TragerIntegrate[f, x, engine] returns the antiderivative (verified
 * exactly before it is returned), {"not elementary", reason} -- a proof -- or
 * {"failed", reason}.  Method -> "Trager" also runs in the Automatic cascade
 * (try_trager_cascade, gated and budgeted); TragerKauers does not. */
/* Integrate::incomplete (defined with integrate_announce_nonelementary below):
 * a decision method stopped because the integrand is outside the class it
 * decides, or a branch of the algorithm is not implemented yet. */
static void integrate_announce_incomplete(Expr* f, Expr* x, const Expr* result);
/* Integrate::tragerclass: under the explicit Method -> "Trager", an integrand
 * outside the class of algebraic functions the method decides (kind 1: a
 * transcendental function, try Method -> "Bronstein"; kind 2: not an algebraic
 * function at all).  The method's result list is unchanged, so every other
 * route behaves as before; only this message replaces Integrate::incomplete. */
static void integrate_announce_outside_class(Expr* f, Expr* x, const Expr* result, int kind);
static int intg_trager_outside_kind(void);
static void integrate_announce_kind(Expr* f, Expr* x, const char* why, int kind);
/* The method a Trager-family announcement names: "Trager", "TragerKauers" or
 * "Groebner" (a static literal), set by integrate_trager_common around its
 * call; the pending copy is the label at the time the message was held. */
static const char* g_trager_method_label = "Trager";
static const char* g_integrate_incomplete_pending_label = "Trager";
static const char* intg_failed_reason(const Expr* r);

static MthLazyLoad trager_load;   /* attempt state; see mathilda_lazy_due */
static bool trager_load_succeeded = false;

static void trager_lazy_load(void) {
    if (!mathilda_lazy_due(&trager_load)) return;
    if (mathilda_lazy_load_module(&trager_load, "trager/Trager.m")) {
        trager_load_succeeded = true;
        return;
    }
    mth_message("Integrate`Trager", "nofile",
        "cannot locate src/internal/trager/Trager.m on disk.");
}

/* ---- Is the innermost Integrate call a pinned method? -------------------
 * g_integrate_pinned is 1 while the innermost Integrate frame was given an
 * explicit Method -> "X" (indefinite or definite), and while a method's
 * qualified symbol (Integrate`Trager[f, x], ...) runs outside any Integrate;
 * 0 under Automatic.  It is saved, set and restored per frame, not counted,
 * so an Automatic sub-integral that a pinned method spawns (DerivativeDivides'
 * substituted integrand) is Automatic again inside.  The method packages read
 * it through Integrate`PinnedMethodQ[] and, when it is True, take only their
 * own algorithm's steps: a shortcut through the Automatic cascade (a rational
 * part handed to Integrate, Bronstein's kernel substitution, Roach's
 * integration by parts) is replaced by the method's own sub-algorithm or
 * skipped.  Registered with the TimeConstrained unwind registry
 * (integrate_init), so a timeout inside a pinned call cannot leave it set. */
static int g_integrate_pinned = 0;
static int g_integrate_definite_depth;   /* defined with the definite path */

/* Automatic Integrate frames entered while a pinned method was running: the
 * audit counter behind Integrate`PinnedCascadeCount[] (a test reads it before
 * and after a pinned call).  Only ever increased. */
static long g_integrate_pinned_cascades = 0;

static Expr* builtin_integrate_pinned_cascade_count(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count != 0) return NULL;
    return expr_new_integer((int64_t)g_integrate_pinned_cascades);
}

static int integrate_pin_set(int pinned) {
    int saved = g_integrate_pinned;
    g_integrate_pinned = pinned;
    return saved;
}

/* A qualified method symbol: pinned when called outside any Integrate, else
 * the enclosing frame decides (the cascade calls the same symbols). */
static int integrate_pin_toplevel(void) {
    return integrate_pin_set(g_integrate_depth == 0 && g_integrate_definite_depth == 0
                             ? 1 : g_integrate_pinned);
}

static Expr* builtin_integrate_pinned_q(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count != 0) return NULL;
    return expr_new_symbol(g_integrate_pinned ? SYM_True : SYM_False);
}

/* Integrate`InsideQ[]: True while any Integrate frame (indefinite or definite)
 * is active.  A method package's own entry point called outside every
 * Integrate (Trager`TragerIntegrate typed at the prompt) is a pinned request
 * of that method, as a qualified method symbol is (integrate_pin_toplevel);
 * the package reads this to tell it from the same entry called by the
 * cascade. */
static Expr* builtin_integrate_inside_q(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count != 0) return NULL;
    return expr_new_symbol(g_integrate_depth > 0 || g_integrate_definite_depth > 0 ? SYM_True : SYM_False);
}

/* Method -> {"Trager" | "TragerKauers", "AlgebraicPart" -> "Trager" | "BronsteinLazy"}:
 * the value parsed from the last Method option (NULL: not given), and the value
 * active for the explicit Trager stage now running.  integrate_trager_common
 * consumes the active value (clearing it for nested calls, so the cascade's
 * own Integrate`Trager calls never inherit it) and passes it to
 * Trager`TragerIntegrate as a trailing "AlgebraicPart" -> value rule. */
static const char* g_trager_algebraic_part_parsed = NULL;
static const char* g_trager_algebraic_part_active = NULL;

/* Shared body of the two method symbols: `engine` is "Trager" or "Kauers".
 * Same async-defer / message-suppression discipline as the ParallelMixedTower
 * symbol (see builtin_integrate_pmt); a {"not elementary", ...} certificate is
 * announced as Integrate::nonelem after both regions are popped. */
static Expr* integrate_trager_common(Expr* res, const char* engine) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count != 2) return NULL;
    if (tc_async_region_active()) return NULL;   /* no nested heavy method */
    trager_lazy_load();
    if (!trager_load_succeeded) return NULL;

    /* the explicit stage's AlgebraicPart, taken (and cleared) here so that the
     * nested calls of this evaluation do not inherit it */
    const char* algebraic_part = g_trager_algebraic_part_active;
    g_trager_algebraic_part_active = NULL;
    Expr* args[4] = { expr_copy(res->data.function.args[0]),
                      expr_copy(res->data.function.args[1]),
                      expr_new_string(engine), NULL };
    size_t nargs = 3;
    if (algebraic_part) {
        Expr* rule_args[2] = { expr_new_string("AlgebraicPart"), expr_new_string(algebraic_part) };
        args[3] = expr_new_function(expr_new_symbol(SYM_Rule), rule_args, 2);
        nargs = 4;
    }
    Expr* call = expr_new_function(expr_new_symbol("Trager`TragerIntegrate"), args, nargs);
    const char* saved_label = g_trager_method_label;
    g_trager_method_label = strcmp(engine, "Groebner") == 0 ? "Groebner"
                          : strcmp(engine, "Kauers") == 0 ? "TragerKauers" : "Trager";
    tc_async_defer_push();
    mth_msg_suppress_push();
    Expr* result = integrate_method_eval_guarded(call);
    mth_msg_suppress_pop();
    tc_async_defer_pop();
    expr_free(call);
    result = intg_certificate_on_domain(result, res->data.function.args[0], res->data.function.args[1]);
    if (pmt_is_nonelementary_certificate(result))
        integrate_announce_nonelementary(res->data.function.args[0],
                                         res->data.function.args[1]);
    /* the explicit method only (not the cascade's stage, which calls the same
     * symbol unpinned and must stay as it was): an integrand outside the
     * algebraic class gets Integrate::tragerclass, not Integrate::incomplete */
    int outside = g_integrate_pinned ? intg_trager_outside_kind() : 0;
    if (outside)
        integrate_announce_outside_class(res->data.function.args[0],
                                         res->data.function.args[1], result, outside);
    else if (g_integrate_pinned && intg_failed_reason(result))
        /* the pinned method stopped with {"failed", reason} (an internal
         * invariant, a heuristic that did not close): no verdict, so the call
         * stays unevaluated -- say so, or Check[] would see a clean evaluation.
         * The cascade's unpinned probe of the same symbol stays silent. */
        integrate_announce_kind(res->data.function.args[0], res->data.function.args[1],
                                intg_failed_reason(result), 3);
    else
        integrate_announce_incomplete(res->data.function.args[0],
                                      res->data.function.args[1], result);
    g_trager_method_label = saved_label;
    return result;   /* antiderivative, or a {"not elementary"|"implementation incomplete"|"failed", reason} List */
}

static Expr* builtin_integrate_trager(Expr* res) {
    int pin = integrate_pin_toplevel();
    Expr* r = integrate_trager_common(res, "Trager");
    g_integrate_pinned = pin;
    return r;
}

static Expr* builtin_integrate_trager_kauers(Expr* res) {
    int pin = integrate_pin_toplevel();
    Expr* r = integrate_trager_common(res, "Kauers");
    g_integrate_pinned = pin;
    return r;
}

/* Method -> "Groebner": the Groebner decision procedure for the logarithmic
 * part on a one-point model (src/internal/trager/GroebnerLogPart.m), through
 * the same pipeline (Hermite reduction, components, back-substitution,
 * presentation) and with no fallback to Trager's construction. */
static Expr* builtin_integrate_groebner(Expr* res) {
    int pin = integrate_pin_toplevel();
    Expr* r = integrate_trager_common(res, "Groebner");
    g_integrate_pinned = pin;
    return r;
}

/* Method -> "Trager" / "TragerKauers" stage: decline (leave Integrate
 * unevaluated) unless the method symbol returned an antiderivative. */
static Expr* try_trager(Expr* f, Expr* x, const char* head) {
    Expr* result = call_stage(head, f, x);
    if (!result) return NULL;
    bool decline =
        result_is_unresolved(result, head) ||
        (result->type == EXPR_FUNCTION &&
         result->data.function.head->type == EXPR_SYMBOL &&
         result->data.function.head->data.symbol.name == SYM_List) ||
        result_contains_head(result, "Trager`TragerIntegrate");
    if (decline) {
        expr_free(result);
        return NULL;
    }
    return result;
}

/* ------------------------------------------------------------------------- *
 * Method: GeneralisedGoursat.
 * ------------------------------------------------------------------------- *
 * The root-free symmetry reduction of Integral F(t)/R(t)^p dt, p in {1/2, 1/3,
 * 2/3, 1/4, 3/4}, written in Mathilda in src/internal/goursat/ (a port of the
 * sympy reference goursat.py of the cube-root Goursat paper, 2026-11-26).  It
 * replaced the C GoursatAlgebraic (integrate_goursat.c, deleted at parity on
 * 2026-11-28) both as Method -> "GeneralisedGoursat" and as the Automatic
 * cascade's pseudo-elliptic stage (try_goursat below).
 *
 * The package entry GeneralisedGoursat`GoursatIntegrate[f, x] returns a
 * verified antiderivative, {"not elementary", partial, residual} -- the
 * remaining integral of residual (f = D[partial, x] + residual) is certified
 * non-elementary -- or $Failed (decline, undecided, unverified).  The method
 * symbol returns that answer as is; the Method stage returns the antiderivative,
 * partial + Integrate[residual, x] for a certificate with a non-zero partial
 * part, and declines otherwise.  The residual is Hermite-reduced, so a second
 * pass over it has partial part 0 and declines: there is no recursion. */
static MthLazyLoad gg_load;   /* attempt state; see mathilda_lazy_due */
static bool gg_load_succeeded = false;

static bool gg_lazy_load(void) {
    if (mathilda_lazy_due(&gg_load)) {
        mth_msg_suppress_push();
        gg_load_succeeded =
            mathilda_lazy_load_module(&gg_load, "goursat/GeneralisedGoursat.m") != 0;
        mth_msg_suppress_pop();
        if (!gg_load_succeeded)
            mth_message("Integrate`GeneralisedGoursat", "nofile",
                "cannot locate src/internal/goursat/GeneralisedGoursat.m on disk.");
    }
    return gg_load_succeeded;
}

/* Integrate`GeneralisedGoursat[f, x]: the package's answer under a CPU-time
 * budget ($GeneralisedGoursatBudget seconds, default 30; Infinity for none),
 * $Failed on decline or exhaustion. */
/* GeneralisedGoursat`GoursatIntegrate[f, x] under `budget` seconds (0: none),
 * messages muted; NULL when the package cannot be loaded.  Borrows f and x. */
#define GG_PRESENT_BUDGET 10.0  /* CPU seconds of the presentation pass (runs only on an answer, never on a decline) */
static Expr* gg_run(Expr* f, Expr* x, double budget) {
    if (!gg_lazy_load()) return NULL;
    Expr* call = expr_new_function(expr_new_symbol("GeneralisedGoursat`GoursatIntegrate"),
        (Expr*[]){ expr_copy(f), expr_copy(x) }, 2);
    if (budget > 0)
        call = expr_new_function(expr_new_symbol(SYM_CPUTimeConstrained),
            (Expr*[]){ call, expr_new_real(budget), expr_new_symbol(SYM_DollarFailed) }, 3);
    mth_msg_suppress_push();
    Expr* r = evaluate(call);
    expr_free(call);
    /* The verified answer as presented (goursat/Present.m: small RootSums as
     * real ArcTan/ArcTanh/Log terms, each rewrite verified again), under a CPU
     * budget of its own, after the reduction's: the presentation can cost
     * time, never the answer -- on expiry the answer as the reduction wrote
     * it is kept. */
    if (r && r->type == EXPR_FUNCTION) {
        Expr* pres = expr_new_function(expr_new_symbol("GeneralisedGoursat`GoursatPresent"),
            (Expr*[]){ expr_copy(f), expr_copy(r), expr_copy(x) }, 3);
        pres = expr_new_function(expr_new_symbol(SYM_CPUTimeConstrained),
            (Expr*[]){ pres, expr_new_real(GG_PRESENT_BUDGET), expr_copy(r) }, 3);
        Expr* p = evaluate(pres);
        expr_free(pres);
        if (p && p->type == EXPR_FUNCTION) {
            expr_free(r);
            r = p;
        } else if (p) {
            expr_free(p);
        }
    }
    mth_msg_suppress_pop();
    return r;
}

static Expr* builtin_integrate_generalised_goursat(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count != 2) return NULL;
    int pin = integrate_pin_toplevel();
    Expr* r = gg_run(res->data.function.args[0], res->data.function.args[1],
                     cascade_budget("Integrate`$GeneralisedGoursatBudget", 30.0));
    g_integrate_pinned = pin;
    return r;
}

static Expr* gg_answer(Expr* r, Expr* x, bool allow_partial);

/* Method -> "GeneralisedGoursat". */
static Expr* try_generalised_goursat(Expr* f, Expr* x) {
    return gg_answer(call_stage("Integrate`GeneralisedGoursat", f, x), x, true);
}

/* True if `e` carries a radical Power[R, k/n], n in {2, 3, 4}, R a polynomial
 * in x of degree >= 3 (n = 2) or >= 2 (n = 3, 4): the package's domain.  A
 * structural gate, so the Automatic cascade loads the package only for an
 * integrand it can apply to. */
static bool gg_radical_shape(const Expr* e, const Expr* x) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    if (head_is((Expr*)e, SYM_Power) && e->data.function.arg_count == 2 &&
        head_is(e->data.function.args[1], SYM_Rational)) {
        const Expr* q = e->data.function.args[1];
        const Expr* den = q->data.function.arg_count == 2 ? q->data.function.args[1] : NULL;
        if (den && den->type == EXPR_INTEGER &&
            (den->data.integer == 2 || den->data.integer == 3 || den->data.integer == 4)) {
            long d = poly_degree_in(e->data.function.args[0], x);
            if (d >= (den->data.integer == 2 ? 3 : 2)) return true;
        }
    }
    if (gg_radical_shape(e->data.function.head, x)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (gg_radical_shape(e->data.function.args[i], x)) return true;
    return false;
}

/* Stage 17 of the Automatic cascade: the pseudo-elliptic F/R^p reduction
 * (Goursat's algorithm and its cube-/fourth-root generalisations), bounded by
 * Integrate`$GeneralisedGoursatCascadeBudget seconds (default 10).  Only a
 * verified elementary antiderivative is taken: a non-elementary certificate is
 * a decline here, so ParallelMixedSpecial after it may still give the
 * special-function (elliptic) answer. */
static Expr* try_goursat(Expr* f, Expr* x) {
    if (!gg_radical_shape(f, x)) return NULL;
    return gg_answer(gg_run(f, x, cascade_budget("Integrate`$GeneralisedGoursatCascadeBudget", 10.0)),
                     x, false);
}

/* The package's answer `r` (consumed) as an antiderivative, or NULL (decline).
 * {"not elementary", partial, residual} becomes
 * partial + Inactive[Integrate][residual, x] when allow_partial and partial is
 * non-zero.  Inactive, not Integrate: an explicit Method -> "GeneralisedGoursat"
 * runs that method alone, and an active Integrate[residual, x] would hand the
 * certified non-elementary remainder to the Automatic cascade (1/(x^3
 * Sqrt[x^3 - 1]) came back with an EllipticF term).  The same convention as
 * ParallelMixedSpecial's partial mode. */
static Expr* gg_answer(Expr* r, Expr* x, bool allow_partial) {
    if (!r) return NULL;
    /* any atom ($Failed, possibly context-qualified) is a decline */
    if (r->type != EXPR_FUNCTION || result_is_unresolved(r, "Integrate`GeneralisedGoursat") ||
        result_contains_head(r, "GeneralisedGoursat`GoursatIntegrate")) {
        expr_free(r);
        return NULL;
    }
    if (head_is(r, SYM_List)) {
        /* {"not elementary", partial, residual} */
        Expr* out = NULL;
        if (allow_partial && r->data.function.arg_count == 3 &&
            r->data.function.args[0]->type == EXPR_STRING &&
            strcmp(r->data.function.args[0]->data.string, "not elementary") == 0) {
            Expr* partial = r->data.function.args[1];
            bool zero = partial->type == EXPR_INTEGER && partial->data.integer == 0;
            if (!zero)
                out = expr_new_function(expr_new_symbol(SYM_Plus),
                    (Expr*[]){ expr_copy(partial),
                               expr_new_function(
                                   expr_new_function(expr_new_symbol(SYM_Inactive),
                                       (Expr*[]){ expr_new_symbol(SYM_Integrate) }, 1),
                                   (Expr*[]){ expr_copy(r->data.function.args[2]),
                                              expr_copy(x) }, 2) }, 2);
        }
        expr_free(r);
        return out;
    }
    if (result_contains_head(r, "Integrate") || result_contains_head(r, "Return") ||
        result_contains_head(r, "Throw")) {
        expr_free(r);
        return NULL;
    }
    return r;
}

/* ------------------------------------------------------------------------- *
 * Method: GeneralisedGunther.
 * ------------------------------------------------------------------------- *
 * Guenther's method as an algorithm (Blake, "Guenther's Method as an
 * Algorithm", 2026): f r^(-m/n), r a polynomial or rational function of x,
 * integrated as a reduced sum of pullbacks u = A/(B y^j) from the projective
 * line -- Hermite step, residues, the Pade reconstruction of u and the integer
 * N.  Written in Mathilda in src/internal/gunther/ (a port of the sympy
 * reference gunther.py) and loaded on first use.  The package entry
 * GeneralisedGunther`GuntherIntegrate[f, x] returns an antiderivative verified
 * exactly (PossibleZeroQ[D[F, x] - f]) or $Failed: a decline never asserts
 * non-elementarity, since the method decides a proper subclass of the
 * elementary integrals.  The answer is presented by the radical engine's
 * shared pipeline (GuntherPresent -> Trager`Private`presentable), under a CPU
 * budget of its own after the method's.  Also a stage of the Automatic
 * cascade, just before Trager (try_gunther_cascade, "08a+"). */
static MthLazyLoad gu_load;   /* attempt state; see mathilda_lazy_due */
static bool gu_load_succeeded = false;

static bool gu_lazy_load(void) {
    if (mathilda_lazy_due(&gu_load)) {
        mth_msg_suppress_push();
        gu_load_succeeded =
            mathilda_lazy_load_module(&gu_load, "gunther/GeneralisedGunther.m") != 0;
        mth_msg_suppress_pop();
        if (!gu_load_succeeded)
            mth_message("Integrate`GeneralisedGunther", "nofile",
                "cannot locate src/internal/gunther/GeneralisedGunther.m on disk.");
    }
    return gu_load_succeeded;
}

#define GU_PRESENT_BUDGET 6.0   /* CPU seconds of the presentation pass */
#define GU_PRESENT_EXPIRED "GeneralisedGunther`Private`$PresentExpired"

/* The CPU seconds the C backstop allows beyond the presentation's own budget:
 * GuntherPresent[f, F, x, t, jumping] keeps its progress when t runs out,
 * verifying it within 1.5 s more (presentVerifyTime[]) and, with `jumping`,
 * repairing a jumping real form within 3 s more (RootSumPresent repairTime[]). */
#define GU_PRESENT_BACKSTOP_SLACK 6.0

/* The verified answer r (consumed) presented by GuntherPresent under `budget`
 * CPU seconds: the presented form, or r itself when the pass changes nothing
 * or runs out with no verified real form found (*expired is then set, when
 * non-NULL).  The pass is anytime: on expiry it keeps the best verified real
 * form it reached when that form is continuous (with `jumping` -- the pinned
 * method and the held answer, not the cascade's share -- a jumping one gets
 * one more repair first).  Messages muted; call inside
 * gu_run's async-deferred region or a region of its own. */
static Expr* gu_present(Expr* f, Expr* r, Expr* x, double budget, bool jumping, bool* expired) {
    Expr* pres = expr_new_function(expr_new_symbol("GeneralisedGunther`GuntherPresent"),
        (Expr*[]){ expr_copy(f), expr_copy(r), expr_copy(x), expr_new_real(budget),
                   expr_new_symbol(jumping ? SYM_True : SYM_False) }, 5);
    pres = expr_new_function(expr_new_symbol(SYM_CPUTimeConstrained),
        (Expr*[]){ pres, expr_new_real(budget + GU_PRESENT_BACKSTOP_SLACK),
                   expr_new_symbol(GU_PRESENT_EXPIRED) }, 3);
    Expr* p = evaluate(pres);
    expr_free(pres);
    if (p && p->type == EXPR_FUNCTION) {
        expr_free(r);
        return p;
    }
    if (p && p->type == EXPR_SYMBOL && p->data.symbol.name == intern_symbol(GU_PRESENT_EXPIRED) && expired)
        *expired = true;
    if (p) expr_free(p);
    return r;
}

/* GeneralisedGunther`GuntherIntegrate[f, x] under `budget` CPU seconds (0:
 * none), messages muted, then presented under `present_budget` (the answer as
 * computed is kept on expiry, and *present_expired set when non-NULL).  NULL
 * when the package cannot be loaded.  Borrows f and x.  The package is
 * malloc-heavy, so it runs in an async-jump-deferred region (as the Trager and
 * Bronstein symbols do), under integrate_method_eval_guarded: a FLINT
 * exception or a $RecursionLimit overflow inside becomes a decline ($Failed). */
static Expr* gu_run(Expr* f, Expr* x, double budget, double present_budget, bool jumping,
                    bool* present_expired) {
    if (!gu_lazy_load()) return NULL;
    Expr* call = expr_new_function(expr_new_symbol("GeneralisedGunther`GuntherIntegrate"),
        (Expr*[]){ expr_copy(f), expr_copy(x) }, 2);
    if (budget > 0)
        call = expr_new_function(expr_new_symbol(SYM_CPUTimeConstrained),
            (Expr*[]){ call, expr_new_real(budget), expr_new_symbol(SYM_DollarFailed) }, 3);
    tc_async_defer_push();
    mth_msg_suppress_push();
    Expr* r = integrate_method_eval_guarded(call);
    expr_free(call);
    if (head_is(r, SYM_List)) {   /* {"failed", "internal error: ..."} */
        expr_free(r);
        r = expr_new_symbol(SYM_DollarFailed);
    }
    if (r && r->type == EXPR_FUNCTION)
        r = gu_present(f, r, x, present_budget, jumping, present_expired);
    mth_msg_suppress_pop();
    tc_async_defer_pop();
    return r;
}

/* Integrate`GeneralisedGunther[f, x]: the verified, presented answer under
 * Integrate`$GeneralisedGuntherBudget CPU seconds (default 30; Infinity for
 * none), $Failed on decline or exhaustion. */
static Expr* builtin_integrate_generalised_gunther(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count != 2) return NULL;
    int pin = integrate_pin_toplevel();
    Expr* r = gu_run(res->data.function.args[0], res->data.function.args[1],
                     cascade_budget("Integrate`$GeneralisedGuntherBudget", 30.0),
                     GU_PRESENT_BUDGET, true, NULL);
    g_integrate_pinned = pin;
    return r;
}

/* Method -> "GeneralisedGunther": the antiderivative, or NULL (decline). */
static Expr* try_generalised_gunther(Expr* f, Expr* x) {
    Expr* r = call_stage("Integrate`GeneralisedGunther", f, x);
    if (!r) return NULL;
    if (r->type != EXPR_FUNCTION || head_is(r, SYM_List) ||
        result_is_unresolved(r, "Integrate`GeneralisedGunther") ||
        result_contains_head(r, "GeneralisedGunther`GuntherIntegrate") ||
        result_contains_head(r, "Integrate") || result_contains_head(r, "Inactive")) {
        expr_free(r);
        return NULL;
    }
    return r;
}

/* ------------------------------------------------------------------------- *
 * Method: LaurentPolynomialReduction.
 * ------------------------------------------------------------------------- *
 * The Laurent polynomial substitution method as an algorithm (Blake,
 * Algorithm L): f r^(n/m) reduced to A(u) Q(u)^(n/m), u a Laurent polynomial
 * in a Moebius frame with poles among 0, oo and the rational zeros and poles
 * of the integrand, deg Q in {1, 2}.  The type of u comes from the orders of
 * the integrand, u from one polynomial square root and A from two remainders:
 * nothing is searched for.  Written in Mathilda in src/internal/laurent/ (a
 * port of the sympy reference laurent_subst.py) and loaded on first use.
 * LaurentReduction`LaurentIntegrate[f, x] returns an antiderivative verified
 * exactly, {"reduced", F, g} (m >= 3, quadratic Q: only the odd part of A
 * integrates; f = D[F, x] + g, verified), or $Failed.  A decline says only
 * that no tight Laurent reduction exists in the frames tried.  Method only:
 * not a stage of the Automatic cascade. */
static MthLazyLoad lr_load;   /* attempt state; see mathilda_lazy_due */
static bool lr_load_succeeded = false;

static bool lr_lazy_load(void) {
    if (mathilda_lazy_due(&lr_load)) {
        mth_msg_suppress_push();
        lr_load_succeeded =
            mathilda_lazy_load_module(&lr_load, "laurent/LaurentReduction.m") != 0;
        mth_msg_suppress_pop();
        if (!lr_load_succeeded)
            mth_message("Integrate`LaurentPolynomialReduction", "nofile",
                "cannot locate src/internal/laurent/LaurentReduction.m on disk.");
    }
    return lr_load_succeeded;
}

/* The CPU seconds of the presentation pass: Integrate`$LaurentPolynomialReduction
 * PresentBudget, default 1; 0 skips the pass, Infinity removes the bound (-1).
 * The pass is the radical engine's shared pipeline: on the two suites of the
 * paper it costs a median 0.06 s and shrinks about half the answers, but on
 * answers with nested constants it can take 4-6 s for a third fewer leaves,
 * where the reduction itself took 0.05 s -- hence the short default. */
#define LR_PRESENT_BUDGET 1.0
static double lr_present_budget(void) {
    Expr* v = eval_and_free(expr_new_symbol("Integrate`$LaurentPolynomialReductionPresentBudget"));
    double b = LR_PRESENT_BUDGET;
    if (v) {
        if (v->type == EXPR_INTEGER && v->data.integer >= 0) b = (double)v->data.integer;
        else if (v->type == EXPR_REAL && v->data.real >= 0) b = v->data.real;
        else if (v->type == EXPR_SYMBOL && v->data.symbol.name == intern_symbol("Infinity")) b = -1;
        expr_free(v);
    }
    return b;
}

/* LaurentReduction`LaurentIntegrate[f, x] under `budget` CPU seconds (0: none),
 * messages muted, then an elementary answer presented by LaurentPresent under
 * lr_present_budget() (the answer as computed is kept on expiry).  NULL when the
 * package cannot be loaded.  Borrows f and x.  Runs in an async-jump-deferred
 * region under integrate_method_eval_guarded, as the GeneralisedGunther
 * symbol does: an internal exception becomes a decline ($Failed). */
static Expr* lr_run(Expr* f, Expr* x, double budget) {
    if (!lr_lazy_load()) return NULL;
    Expr* call = expr_new_function(expr_new_symbol("LaurentReduction`LaurentIntegrate"),
        (Expr*[]){ expr_copy(f), expr_copy(x) }, 2);
    if (budget > 0)
        call = expr_new_function(expr_new_symbol(SYM_CPUTimeConstrained),
            (Expr*[]){ call, expr_new_real(budget), expr_new_symbol(SYM_DollarFailed) }, 3);
    tc_async_defer_push();
    mth_msg_suppress_push();
    Expr* r = integrate_method_eval_guarded(call);
    expr_free(call);
    if (r && head_is(r, SYM_List) &&
        !(r->data.function.arg_count == 3 && r->data.function.args[0]->type == EXPR_STRING &&
          strcmp(r->data.function.args[0]->data.string, "reduced") == 0)) {
        expr_free(r);   /* {"failed", "internal error: ..."} */
        r = expr_new_symbol(SYM_DollarFailed);
    }
    double pb = (r && r->type == EXPR_FUNCTION && !head_is(r, SYM_List)) ? lr_present_budget() : 0;
    if (pb != 0) {
        Expr* pres = expr_new_function(expr_new_symbol("LaurentReduction`LaurentPresent"),
            (Expr*[]){ expr_copy(f), expr_copy(r), expr_copy(x) }, 3);
        if (pb > 0)
            pres = expr_new_function(expr_new_symbol(SYM_CPUTimeConstrained),
                (Expr*[]){ pres, expr_new_real(pb), expr_copy(r) }, 3);
        Expr* p = evaluate(pres);
        expr_free(pres);
        if (p && p->type == EXPR_FUNCTION) {
            expr_free(r);
            r = p;
        } else if (p) {
            expr_free(p);
        }
    }
    mth_msg_suppress_pop();
    tc_async_defer_pop();
    return r;
}

/* Integrate`LaurentPolynomialReduction[f, x]: the verified, presented answer
 * (or {"reduced", F, g}) under Integrate`$LaurentPolynomialReductionBudget CPU
 * seconds (default 30; Infinity for none), $Failed on decline or exhaustion. */
static Expr* builtin_integrate_laurent(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count != 2) return NULL;
    int pin = integrate_pin_toplevel();
    Expr* r = lr_run(res->data.function.args[0], res->data.function.args[1],
                     cascade_budget("Integrate`$LaurentPolynomialReductionBudget", 30.0));
    g_integrate_pinned = pin;
    return r;
}

/* Method -> "LaurentPolynomialReduction": the antiderivative, the odd part
 * plus Inactive[Integrate][g, x] for {"reduced", F, g} (Inactive, so the
 * remainder is not handed to the Automatic cascade: an explicit Method runs
 * that method alone, the GeneralisedGoursat convention), or NULL (decline). */
static Expr* try_laurent(Expr* f, Expr* x) {
    Expr* r = call_stage("Integrate`LaurentPolynomialReduction", f, x);
    if (!r) return NULL;
    if (r->type != EXPR_FUNCTION || result_is_unresolved(r, "Integrate`LaurentPolynomialReduction") ||
        result_contains_head(r, "LaurentReduction`LaurentIntegrate")) {
        expr_free(r);
        return NULL;
    }
    if (head_is(r, SYM_List)) {
        Expr* out = NULL;
        if (r->data.function.arg_count == 3 && r->data.function.args[0]->type == EXPR_STRING &&
            strcmp(r->data.function.args[0]->data.string, "reduced") == 0)
            out = expr_new_function(expr_new_symbol(SYM_Plus),
                (Expr*[]){ expr_copy(r->data.function.args[1]),
                           expr_new_function(
                               expr_new_function(expr_new_symbol(SYM_Inactive),
                                   (Expr*[]){ expr_new_symbol(SYM_Integrate) }, 1),
                               (Expr*[]){ expr_copy(r->data.function.args[2]), expr_copy(x) }, 2) }, 2);
        expr_free(r);
        return out;
    }
    if (result_contains_head(r, "Integrate") || result_contains_head(r, "Inactive")) {
        expr_free(r);
        return NULL;
    }
    return r;
}

/* ------------------------------------------------------------------------- *
 * Method: Bronstein.
 * ------------------------------------------------------------------------- *
 * Bronstein's algorithm for mixed algebraic-transcendental integrands with ONE
 * radical on top of a Log/Exp tower (Bronstein 1990, "Integration of
 * elementary functions"; Integrate[f, x, Method -> "Bronstein"]).  Written in
 * Mathilda's own language in src/internal/bronstein/ and loaded on first use
 * (it loads the Trager package, which it builds on).  The worker
 * Bronstein`BronsteinIntegrate[f, x] returns the antiderivative (verified by
 * PossibleZeroQ before it is returned), {"not elementary", reason} -- a proof
 * -- or {"failed", reason}. */
static MthLazyLoad bronstein_load;   /* attempt state; see mathilda_lazy_due */
static bool bronstein_load_succeeded = false;

static void bronstein_lazy_load(void) {
    if (!mathilda_lazy_due(&bronstein_load)) return;
    if (mathilda_lazy_load_module(&bronstein_load, "bronstein/Bronstein.m")) {
        bronstein_load_succeeded = true;
        return;
    }
    mth_message("Integrate`Bronstein", "nofile",
        "cannot locate src/internal/bronstein/Bronstein.m on disk.");
}

/* Integrate`Bronstein[f, x]: same async-defer / message-suppression discipline
 * as the Trager symbol; a {"not elementary", ...} certificate is announced as
 * Integrate::nonelem after both regions are popped. */
static Expr* builtin_integrate_bronstein_body(Expr* res);
static Expr* builtin_integrate_bronstein(Expr* res) {
    int pin = integrate_pin_toplevel();
    Expr* r = builtin_integrate_bronstein_body(res);
    g_integrate_pinned = pin;
    return r;
}

static Expr* builtin_integrate_bronstein_body(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count != 2) return NULL;
    if (tc_async_region_active()) return NULL;   /* no nested heavy method */
    bronstein_lazy_load();
    if (!bronstein_load_succeeded) return NULL;

    Expr* args[2] = { expr_copy(res->data.function.args[0]),
                      expr_copy(res->data.function.args[1]) };
    Expr* call = expr_new_function(expr_new_symbol("Bronstein`BronsteinIntegrate"), args, 2);
    tc_async_defer_push();
    mth_msg_suppress_push();
    Expr* result = integrate_method_eval_guarded(call);
    mth_msg_suppress_pop();
    tc_async_defer_pop();
    expr_free(call);
    result = intg_certificate_on_domain(result, res->data.function.args[0], res->data.function.args[1]);
    if (pmt_is_nonelementary_certificate(result))
        integrate_announce_nonelementary(res->data.function.args[0],
                                         res->data.function.args[1]);
    integrate_announce_incomplete(res->data.function.args[0],
                                  res->data.function.args[1], result);
    return result;   /* antiderivative, or a {"not elementary"|"implementation incomplete"|"failed", reason} List */
}

/* Method -> "Bronstein" stage: decline (leave Integrate unevaluated) unless
 * the method symbol returned an antiderivative. */
static Expr* try_bronstein(Expr* f, Expr* x) {
    const char* head = "Integrate`Bronstein";
    Expr* result = call_stage(head, f, x);
    if (!result) return NULL;
    bool decline =
        result_is_unresolved(result, head) ||
        (result->type == EXPR_FUNCTION &&
         result->data.function.head->type == EXPR_SYMBOL &&
         result->data.function.head->data.symbol.name == SYM_List) ||
        result_contains_head(result, "Bronstein`BronsteinIntegrate");
    if (decline) {
        expr_free(result);
        return NULL;
    }
    return result;
}

/* ------------------------------------------------------------------------- *
 * Method: Bertrand.
 * ------------------------------------------------------------------------- *
 * Bertrand's algorithm for hyperelliptic integrals (ISSAC '94): Risch-Trager
 * on y^2 = f(x) with Cantor's arithmetic in the Jacobian (Mumford
 * representations), torsion orders by reduction modulo two good primes, and
 * the principal generator by one extended Euclidean algorithm.  Written in
 * Mathilda's own language in src/internal/bertrand/ (it loads the Trager
 * package, whose field layer, residue field and Q-basis it reuses).  The
 * worker Bertrand`BertrandIntegrate[f, x] returns the antiderivative
 * (verified), {"not elementary", reason} -- a proof -- or {"failed", reason}
 * (outside one square root over Q of genus >= 1). */
static MthLazyLoad bertrand_load;   /* attempt state; see mathilda_lazy_due */
static bool bertrand_load_succeeded = false;

static void bertrand_lazy_load(void) {
    if (!mathilda_lazy_due(&bertrand_load)) return;
    if (mathilda_lazy_load_module(&bertrand_load, "bertrand/Bertrand.m")) {
        bertrand_load_succeeded = true;
        return;
    }
    mth_message("Integrate`Bertrand", "nofile",
        "cannot locate src/internal/bertrand/Bertrand.m on disk.");
}

/* Integrate`Bertrand[f, x]: the async-defer / message-suppression discipline
 * of the Trager and Bronstein symbols; a {"not elementary", ...} certificate
 * is announced as Integrate::nonelem after both regions are popped. */
static Expr* bertrand_run(Expr* res, bool cascade) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count != 2) return NULL;
    if (tc_async_region_active()) return NULL;   /* no nested heavy method */
    bertrand_lazy_load();
    if (!bertrand_load_succeeded) return NULL;

    Expr* args[3] = { expr_copy(res->data.function.args[0]),
                      expr_copy(res->data.function.args[1]),
                      expr_new_string("Cascade") };
    Expr* call = expr_new_function(expr_new_symbol("Bertrand`BertrandIntegrate"), args, cascade ? 3 : 2);
    if (!cascade) expr_free(args[2]);
    tc_async_defer_push();
    mth_msg_suppress_push();
    Expr* result = integrate_method_eval_guarded(call);
    mth_msg_suppress_pop();
    tc_async_defer_pop();
    expr_free(call);
    result = intg_certificate_on_domain(result, res->data.function.args[0], res->data.function.args[1]);
    if (pmt_is_nonelementary_certificate(result))
        integrate_announce_nonelementary(res->data.function.args[0],
                                         res->data.function.args[1]);
    integrate_announce_incomplete(res->data.function.args[0], res->data.function.args[1], result);
    return result;   /* antiderivative, or a {"not elementary"|"failed", reason} List */
}

static Expr* builtin_integrate_bertrand(Expr* res) {
    int pin = integrate_pin_toplevel();
    Expr* r = bertrand_run(res, false);
    g_integrate_pinned = pin;
    return r;
}

/* Integrate`BertrandCascade[f, x]: the Automatic cascade's call -- the same,
 * except that a curve needing a model over a number field (an even-degree
 * radicand with no rational root) declines at once and goes to Trager. */
static Expr* builtin_integrate_bertrand_cascade(Expr* res) { return bertrand_run(res, true); }

/* Method -> "Bertrand" stage: decline (leave Integrate unevaluated) unless
 * the method symbol returned an antiderivative. */
static Expr* try_bertrand(Expr* f, Expr* x) {
    const char* head = "Integrate`Bertrand";
    Expr* result = call_stage(head, f, x);
    if (!result) return NULL;
    bool decline =
        result_is_unresolved(result, head) ||
        (result->type == EXPR_FUNCTION &&
         result->data.function.head->type == EXPR_SYMBOL &&
         result->data.function.head->data.symbol.name == SYM_List) ||
        result_contains_head(result, "Bertrand`BertrandIntegrate");
    if (decline) {
        expr_free(result);
        return NULL;
    }
    return result;
}

/* ------------------------------------------------------------------------- *
 * The per-method decision predicates Trager`ElementaryIntegralQ,
 * Bronstein`ElementaryIntegralQ and GeneralisedGoursat`ElementaryIntegralQ.
 * ------------------------------------------------------------------------- *
 * Each is a DownValue of its method's package (Trager.m, Bronstein.m,
 * GeneralisedGoursat.m): True when the method returns a verified
 * antiderivative, False when it returns its non-elementarity certificate,
 * unevaluated (with an ElementaryIntegralQ::undec message) otherwise -- the
 * contract of Risch`ElementaryIntegralQ.  The packages are read lazily, so
 * this builtin stands in for the symbol until then: it carries the usage (so
 * ?Ctx`ElementaryIntegralQ answers in a fresh session) and the Protected
 * attribute, and on a call loads the package and evaluates the call again,
 * which the DownValue -- tried before any builtin -- now answers.  Once the
 * package holds the definition the builtin is reached only when the DownValue
 * declined (no verdict, already reported, or a call it does not match), and
 * leaves the call alone. */
static bool trager_load_ok(void)    { trager_lazy_load();    return trager_load_succeeded; }
static bool bronstein_load_ok(void) { bronstein_lazy_load(); return bronstein_load_succeeded; }
static bool bertrand_load_ok(void)  { bertrand_lazy_load();  return bertrand_load_succeeded; }

static Expr* method_eiq_autoload(Expr* res, const char* name, bool (*load)(void)) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count != 2) return NULL;
    if (symtab_get_down_values(name)) return NULL;          /* the DownValue declined */
    if (!load() || !symtab_get_down_values(name)) return NULL;
    Expr* r = evaluate(res);                                /* borrows res */
    if (!r || expr_eq(r, res)) { expr_free(r); return NULL; }
    return r;
}

static Expr* builtin_trager_eiq(Expr* res) {
    return method_eiq_autoload(res, "Trager`ElementaryIntegralQ", trager_load_ok);
}
/* Trager`GroebnerLogPart and the other public routines of the Groebner
 * decision procedure (GroebnerLogPart.m): the same stand-in for any argument
 * count -- load the package on the first call and evaluate the call again,
 * which its DownValues (tried before the builtin) then answer. */
static Expr* builtin_trager_public_autoload(Expr* res) {
    if (res->type != EXPR_FUNCTION) return NULL;
    Expr* h = res->data.function.head;
    if (!h || h->type != EXPR_SYMBOL) return NULL;
    const char* name = h->data.symbol.name;
    if (symtab_get_down_values(name)) return NULL;          /* loaded: the DownValues declined */
    if (!trager_load_ok() || !symtab_get_down_values(name)) return NULL;
    Expr* r = evaluate(res);                                /* borrows res */
    if (!r || expr_eq(r, res)) { expr_free(r); return NULL; }
    return r;
}
static Expr* builtin_bronstein_eiq(Expr* res) {
    return method_eiq_autoload(res, "Bronstein`ElementaryIntegralQ", bronstein_load_ok);
}
/* Bronstein`ParameterBranchFreeQ[f, x]: the same stand-in (a DownValue in
 * src/internal/bronstein/DField.m); the Trager package asks it before it
 * returns a certificate for an integrand with parameters. */
static Expr* builtin_bronstein_param_branch(Expr* res) {
    return method_eiq_autoload(res, "Bronstein`ParameterBranchFreeQ", bronstein_load_ok);
}
static Expr* builtin_bertrand_eiq(Expr* res) {
    return method_eiq_autoload(res, "Bertrand`ElementaryIntegralQ", bertrand_load_ok);
}
/* Bertrand`BertrandData[f, x]: the same stand-in (a DownValue in
 * src/internal/bertrand/Data.m once the package is read). */
static Expr* builtin_bertrand_data(Expr* res) {
    return method_eiq_autoload(res, "Bertrand`BertrandData", bertrand_load_ok);
}
static Expr* builtin_goursat_eiq(Expr* res) {
    return method_eiq_autoload(res, "GeneralisedGoursat`ElementaryIntegralQ", gg_lazy_load);
}

/* ------------------------------------------------------------------------- *
 * Automatic-cascade stages: Trager and Bronstein.
 * ------------------------------------------------------------------------- *
 * Both are complete decision procedures in their scope, so they run in the
 * Automatic cascade (after LogByParts, before ParallelMixedTower), each behind a
 * cheap STRUCTURAL gate and a CPU-time budget:
 *   - Trager:    an x-dependent radical, and nothing but rational operations and
 *                rational powers (no transcendental head of x, no algebraic
 *                constant);
 *   - Bronstein: a radical whose radicand contains a Log/Exp kernel of x, and no
 *                head other than rational operations, powers and Log.
 * A budget expiry is not a decline but a deferral: the cascade continues (a
 * budget must never stop the cascade), and when no later elementary stage
 * closes the integrand the method is resumed with no budget (try_cascade_resumed).  A certificate {"not elementary", ...} is announced by the
 * method symbol (Integrate::nonelem) and sets *nonelem so the cascade skips its
 * remaining ELEMENTARY-only stages (ParallelMixedTower, Goursat) -- the special-
 * function stages still run, since an Erf / elliptic answer is still wanted.
 * The budgets are the zero-argument-safe symbols $TragerCascadeBudget and
 * $BronsteinCascadeBudget (seconds; Infinity = none). */
#define TRAGER_CASCADE_BUDGET_DEFAULT 10
#define BERTRAND_CASCADE_BUDGET_DEFAULT 10
#define BRONSTEIN_CASCADE_BUDGET_DEFAULT 10
#define GUNTHER_CASCADE_BUDGET_DEFAULT 2

/* Symbolic parameters in the Trager / Bronstein stages (Phase 4.4 step 6).
 * Both methods decide over Q(a) since v0.6574/v0.6578; the cascade lets a
 * parametric integrand reach a stage named by Integrate`$CascadeParameters
 * (True = both, or a list of stage names).  The default {"Trager"} is the
 * outcome of the step-6 A/B run (benchmarks/258-parametric-ab): over the 1661
 * parametric cases Trager's stage gives 225 better and no wrong answer, while
 * Bronstein's gives ~100 answers far larger than the later stage's (its
 * tower presentation) and stays opt-in.  The flag is read once per gate call
 * (cg_params_begin) and consulted by cg_param_symbol. */
static bool g_cg_params = false;

/* True for the stage when Integrate`$CascadeParameters is True, or a List
 * holding the stage's name ("Trager" / "Bronstein" / "BronsteinGeneral"). */
static void cg_params_begin(const char* stage) {
    Expr* v = eval_and_free(expr_new_symbol("Integrate`$CascadeParameters"));
    g_cg_params = false;
    if (v && v->type == EXPR_SYMBOL) {
        g_cg_params = v->data.symbol.name == intern_symbol("True");
    } else if (v && v->type == EXPR_FUNCTION && v->data.function.head->type == EXPR_SYMBOL &&
               v->data.function.head->data.symbol.name == SYM_List) {
        for (size_t i = 0; i < v->data.function.arg_count; i++) {
            const Expr* a = v->data.function.args[i];
            if (a->type == EXPR_STRING && strcmp(a->data.string, stage) == 0) g_cg_params = true;
        }
    }
    if (v) expr_free(v);
}

/* A symbolic parameter: a symbol other than x that is not a Constant (Pi, E,
 * ...) and not a System` or Mathilda` symbol -- what the packages'
 * tragerParamsOf reads as a transcendental constant. */
static bool cg_param_symbol(const Expr* e, const Expr* x) {
    if (!g_cg_params || e->type != EXPR_SYMBOL || e->data.symbol.name == x->data.symbol.name) return false;
    const char* name = e->data.symbol.name;
    SymbolDef* def = symtab_lookup(name);
    if (def && (def->attributes & ATTR_CONSTANT)) return false;
    if (strchr(name, '`')) return strncmp(name, "System`", 7) != 0;
    return strcmp(context_home(name, def), "Global`") == 0;
}

/* Radicals of rational numbers (Sqrt[2], 3^(1/3)) admitted as constants by
 * cg_algebraic_only: only at the nested-radical stage (try_trager_nested) and
 * the algebraic-constant stage (try_trager_constants), where Trager's
 * constant-field pre-pass (trager/Constants.m) takes them and no earlier
 * answer is displaced.  The early Trager stage keeps them out. */
static bool g_cg_constants = false;

/* Gaussian rationals (I, 1/2 + 3 I/4) admitted as constants by
 * cg_algebraic_only: only at the algebraic-constant stage
 * (try_trager_constants, after every other elementary stage). */
static bool g_cg_complex = false;
/* Root objects of x admitted (cg_algebraic_only): the Trager gate only, the
 * one stage that takes Root[p(#, x) &, k] as a curve. */
static bool g_cg_root = false;

/* Is e built from x, numbers, Plus/Times and Power with an integer or rational
 * exponent only (base algebraic in x), with no numeric radical (an algebraic
 * constant; g_cg_constants admits radicals of rational numbers, g_cg_complex
 * Gaussian rationals)?  Sets *has_rad when some Power[b, r] (r a non-integer
 * rational) has a base depending on x. */
static bool cg_rational_number(const Expr* e) {
    return e->type == EXPR_INTEGER || e->type == EXPR_BIGINT || rt_head_is(e, "Rational");
}

/* A polynomial over Q in Slot[1] and x: the body of Root[p &, k] when the Root
 * is an algebraic function of x the Trager stage takes as a curve. */
static bool cg_root_poly(const Expr* e, const Expr* x) {
    if (!e) return false;
    if (e->type == EXPR_INTEGER || e->type == EXPR_BIGINT) return true;
    if (e->type == EXPR_SYMBOL) return e->data.symbol.name == x->data.symbol.name;
    if (e->type != EXPR_FUNCTION) return false;
    if (rt_head_is(e, "Rational")) return true;
    if (rt_head_is(e, "Slot"))
        return e->data.function.arg_count == 1 && e->data.function.args[0]->type == EXPR_INTEGER &&
               e->data.function.args[0]->data.integer == 1;
    if (rt_head_is(e, "Plus") || rt_head_is(e, "Times")) {
        for (size_t i = 0; i < e->data.function.arg_count; i++)
            if (!cg_root_poly(e->data.function.args[i], x)) return false;
        return true;
    }
    if (rt_head_is(e, "Power") && e->data.function.arg_count == 2) {
        const Expr* k = e->data.function.args[1];
        return k->type == EXPR_INTEGER && k->data.integer > 0 && cg_root_poly(e->data.function.args[0], x);
    }
    return false;
}

static bool cg_algebraic_only(const Expr* e, const Expr* x, bool* has_rad) {
    if (!e) return false;
    switch (e->type) {
        case EXPR_INTEGER: case EXPR_BIGINT: return true;
        /* only x: a symbolic parameter (or Pi, E, ...) keeps the integrand out
         * of the cascade's Trager stage.  Method -> "Trager" answers over Q(a)
         * since v0.6574 (Phase 4.4), but the Automatic cascade takes those
         * answers only after the A/B gate of step 6 (BRONSTEIN_PLAN.md "Phase
         * 4.4: plan"): no answer that is worse where another stage answered. */
        case EXPR_SYMBOL: return e->data.symbol.name == x->data.symbol.name || cg_param_symbol(e, x);
        case EXPR_FUNCTION: break;
        default: return false;                  /* Real, String, ... */
    }
    if (rt_head_is(e, "Rational")) return true;
    /* Root[p(#, x) &, k], p over Q depending on both: an algebraic function of
     * x, which Trager integrates on the curve p(x, y) = 0 (Root objects of x
     * as curves, v0.7286).  Without it the cascade declined every such
     * integrand while Method -> "Trager" answered it (R6, reviewer A). */
    if (g_cg_root && rt_head_is(e, "Root") && e->data.function.arg_count == 2 &&
        e->data.function.args[1]->type == EXPR_INTEGER && rt_head_is(e->data.function.args[0], "Function") &&
        e->data.function.args[0]->data.function.arg_count == 1) {
        const Expr* body = e->data.function.args[0]->data.function.args[0];
        if (!cg_root_poly(body, x) || !depends_on_var(body, x)) return false;
        *has_rad = true;
        return true;
    }
    /* Surd[u, n], u in Q(x) depending on x and n >= 2 an integer: the real
     * root, an algebraic function of x like u^(1/n), which the Trager
     * package integrates as the principal radical and maps back, verified on
     * the real line (surdIntegrate, trager/Validate.m).  The Trager gate only,
     * as for Root: without it D[x CubeRoot[x^2 - 1], x] came back from the
     * Automatic cascade unevaluated, with no message, while Method ->
     * "Trager" answered it in 0.3 s (R6-C05). */
    if (g_cg_root && rt_head_is(e, "Surd") && e->data.function.arg_count == 2) {
        const Expr* u = e->data.function.args[0];
        const Expr* n = e->data.function.args[1];
        bool inner = false;
        if (n->type != EXPR_INTEGER || n->data.integer < 2 || !depends_on_var(u, x) ||
            !cg_algebraic_only(u, x, &inner) || inner)
            return false;
        *has_rad = true;
        return true;
    }
    /* a Gaussian rational (I, 1/2 + 3 I/4): Q(i), under g_cg_complex only */
    if (rt_head_is(e, "Complex"))
        return g_cg_complex && e->data.function.arg_count == 2 &&
               cg_rational_number(e->data.function.args[0]) &&
               cg_rational_number(e->data.function.args[1]);
    if (rt_head_is(e, "Plus") || rt_head_is(e, "Times")) {
        for (size_t i = 0; i < e->data.function.arg_count; i++)
            if (!cg_algebraic_only(e->data.function.args[i], x, has_rad)) return false;
        return true;
    }
    if (rt_head_is(e, "Power") && e->data.function.arg_count == 2) {
        const Expr* b = e->data.function.args[0];
        const Expr* r = e->data.function.args[1];
        bool rat = rt_head_is(r, "Rational");
        if (!(r->type == EXPR_INTEGER || rat)) return false;
        if (rat) {
            if (!depends_on_var(b, x))                  /* algebraic constant */
                return g_cg_constants && cg_rational_number(b);
            *has_rad = true;
        }
        return cg_algebraic_only(b, x, has_rad);
    }
    return false;
}

/* Bronstein gate: only Plus/Times/Power/Log over x and numbers.  Records
 *   *has_mixed_rad -- a radical whose base contains a Log or an E-power kernel
 *                     of x (Shape A, the radical on top);
 *   *has_x_rad     -- a radical whose base depends on x;
 *   *has_kernel    -- a Log or E-power kernel of x anywhere (inside a radical
 *                     base or not).
 * Shape B (the radical below the tower, v0.6527-28) is has_x_rad together with
 * a kernel: a radical of x and a Log/Exp of x, in either nesting. */
/* A symbol the Bronstein gate admits: x, or a Constant symbol (Pi, E, ...).
 * A symbolic parameter is kept out of the cascade until the Phase 4.4 A/B
 * gate (Method -> "Bronstein" answers it over Q(a)). */
static bool cg_symbol_ok(const Expr* e, const Expr* x) {
    if (e->data.symbol.name == x->data.symbol.name || cg_param_symbol(e, x)) return true;
    SymbolDef* def = symtab_lookup(e->data.symbol.name);
    return def && (def->attributes & ATTR_CONSTANT);
}

static bool cg_mixed_only(const Expr* e, const Expr* x, bool* has_mixed_rad,
                          bool* has_x_rad, bool* has_kernel) {
    if (!e) return false;
    switch (e->type) {
        case EXPR_INTEGER: case EXPR_BIGINT: return true;
        case EXPR_SYMBOL: return cg_symbol_ok(e, x);
        case EXPR_FUNCTION: break;
        default: return false;
    }
    if (rt_head_is(e, "Rational")) return true;
    if (rt_head_is(e, "Log") && e->data.function.arg_count == 1 &&
        depends_on_var(e->data.function.args[0], x))
        *has_kernel = true;
    if (rt_head_is(e, "Plus") || rt_head_is(e, "Times") ||
        (rt_head_is(e, "Log") && e->data.function.arg_count == 1)) {
        for (size_t i = 0; i < e->data.function.arg_count; i++)
            if (!cg_mixed_only(e->data.function.args[i], x, has_mixed_rad, has_x_rad, has_kernel))
                return false;
        return true;
    }
    if (rt_head_is(e, "Power") && e->data.function.arg_count == 2) {
        const Expr* b = e->data.function.args[0];
        const Expr* r = e->data.function.args[1];
        if (b->type == EXPR_SYMBOL && b->data.symbol.name == intern_symbol("E")) {
            if (depends_on_var(r, x)) *has_kernel = true;
            return cg_mixed_only(r, x, has_mixed_rad, has_x_rad, has_kernel);
        }
        bool rat = rt_head_is(r, "Rational");
        if (!(r->type == EXPR_INTEGER || rat)) return false;
        if (rat) {
            if (!depends_on_var(b, x)) return false;   /* algebraic constant */
            *has_x_rad = true;
            if (rt_find_exp_of_x((Expr*)b, (Expr*)x) || rt_find_log_of_x((Expr*)b, (Expr*)x))
                *has_mixed_rad = true;
        }
        return cg_mixed_only(b, x, has_mixed_rad, has_x_rad, has_kernel);
    }
    return false;
}

/* A radical whose base holds another radical in x. */
static bool has_nested_x_radical(const Expr* e, const Expr* x) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    if (head_is((Expr*)e, SYM_Power) && e->data.function.arg_count == 2
        && head_is(e->data.function.args[1], SYM_Rational)
        && has_x_radical(e->data.function.args[0], x))
        return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (has_nested_x_radical(e->data.function.args[i], x)) return true;
    return false;
}

/* Does e hold an algebraic constant -- a Gaussian rational (I) or a radical
 * of a rational number (Sqrt[3], 2^(1/3))? */
static bool cg_has_alg_constant(const Expr* e, const Expr* x) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    if (rt_head_is(e, "Complex")) return true;
    if (rt_head_is(e, "Power") && e->data.function.arg_count == 2 &&
        rt_head_is(e->data.function.args[1], "Rational") &&
        !depends_on_var(e->data.function.args[0], x))
        return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (cg_has_alg_constant(e->data.function.args[i], x)) return true;
    return false;
}

/* Nested radicals are kept out of the cascade's Trager stage.  Method ->
 * "Trager" unnests them (src/internal/algebraic/Unnest.m), but the stage runs
 * before DerivativeDivides, ChebychevAlgebraic and ParallelMixedTower, and on
 * the 157-case DDI nested probe it took 112 of their answers (101 in a new
 * form, 63 of them larger) for 10 new ones.  They reach Trager later, at the
 * nested-radical stage just before ParallelMixedTower (try_trager_nested),
 * where only what the earlier stages left open is decided. */
static bool cascade_gate_trager(const Expr* f, const Expr* x) {
    bool has_rad = false;
    cg_params_begin("Trager");
    g_cg_root = true;
    bool ok = cg_algebraic_only(f, x, &has_rad) && has_rad && !has_nested_x_radical(f, x);
    g_cg_root = false;
    return ok;
}

/* The general engine's class (cascade_gate_bronstein_general): Plus, Times and
 * Power of any exponent, Log, the circular and hyperbolic functions and their
 * inverses (the method rewrites them by TrigToExp), over x, rational and
 * Gaussian numbers and admitted symbols.  Records a radical of x and a
 * transcendental kernel of x. */
static bool cg_general_ok(const Expr* e, const Expr* x, bool* has_x_rad, bool* has_kernel) {
    static const char* const heads[] = {
        "Log", "Exp", "Sin", "Cos", "Tan", "Cot", "Sec", "Csc", "Sinh", "Cosh", "Tanh", "Coth",
        "Sech", "Csch", "ArcSin", "ArcCos", "ArcTan", "ArcCot", "ArcSec", "ArcCsc", "ArcSinh",
        "ArcCosh", "ArcTanh", "ArcCoth", "ArcSech", "ArcCsch" };
    if (!e) return false;
    if (e->type == EXPR_INTEGER || e->type == EXPR_BIGINT) return true;
    if (e->type == EXPR_SYMBOL) return cg_symbol_ok(e, x);
    if (e->type != EXPR_FUNCTION) return false;
    if (rt_head_is(e, "Rational")) return true;
    size_t n = e->data.function.arg_count;
    if (rt_head_is(e, "Complex"))
        return n == 2 && cg_rational_number(e->data.function.args[0]) &&
               cg_rational_number(e->data.function.args[1]);
    bool known = rt_head_is(e, "Plus") || rt_head_is(e, "Times");
    if (rt_head_is(e, "Power") && n == 2) {
        const Expr* b = e->data.function.args[0];
        const Expr* r = e->data.function.args[1];
        known = true;
        if (rt_head_is(r, "Rational")) {
            if (depends_on_var(b, x)) *has_x_rad = true;
        } else if (r->type != EXPR_INTEGER && depends_on_var(e, x)) {
            *has_kernel = true;
        }
    }
    for (size_t k = 0; !known && n == 1 && k < sizeof heads / sizeof heads[0]; k++)
        if (rt_head_is(e, heads[k])) {
            known = true;
            if (depends_on_var(e, x)) *has_kernel = true;
        }
    if (!known) return false;
    for (size_t i = 0; i < n; i++)
        if (!cg_general_ok(e->data.function.args[i], x, has_x_rad, has_kernel)) return false;
    return true;
}

static bool cascade_gate_bronstein_general(const Expr* f, const Expr* x) {
    bool has_x_rad = false, has_kernel = false;
    cg_params_begin("BronsteinGeneral");
    return cg_general_ok(f, x, &has_x_rad, &has_kernel) && has_x_rad && has_kernel;
}

static bool cascade_gate_bronstein(const Expr* f, const Expr* x) {
    bool has_mixed = false, has_x_rad = false, has_kernel = false;
    cg_params_begin("Bronstein");
    if (!cg_mixed_only(f, x, &has_mixed, &has_x_rad, &has_kernel)) return false;
    return has_mixed || (has_x_rad && has_kernel);     /* Shape A, or Shape B */
}

/* The square-root radicals of x in e all share one base: *base is set to the
 * first one met (NULL on entry), and false is returned on a radical of x whose
 * exponent is not a half-integer or whose base differs structurally. */
static bool cg_one_sqrt_base(const Expr* e, const Expr* x, const Expr** base) {
    if (!e || e->type != EXPR_FUNCTION) return true;
    if (head_is((Expr*)e, SYM_Power) && e->data.function.arg_count == 2
        && head_is(e->data.function.args[1], SYM_Rational)
        && depends_on_var(e->data.function.args[0], (Expr*)x)) {
        const Expr* q = e->data.function.args[1];
        const Expr* den = q->data.function.args[1];
        if (den->type != EXPR_INTEGER || den->data.integer != 2) return false;
        if (!*base) *base = e->data.function.args[0];
        else if (!expr_eq((Expr*)*base, e->data.function.args[0])) return false;
        return true;
    }
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (!cg_one_sqrt_base(e->data.function.args[i], x, base)) return false;
    return true;
}

/* Bertrand gate: Trager's (an algebraic function of x with a radical, no
 * nested radicals; symbolic parameters only when Integrate`$CascadeParameters
 * names "Bertrand") and every radical a square root of one base.  The genus
 * (>= 1) is the method's own fast check: a genus-0 radicand declines in about
 * a millisecond and Trager runs as before. */
static bool cascade_gate_bertrand(const Expr* f, const Expr* x) {
    bool has_rad = false;
    const Expr* base = NULL;
    cg_params_begin("Bertrand");
    if (!(cg_algebraic_only(f, x, &has_rad) && has_rad && !has_nested_x_radical(f, x))) return false;
    return cg_one_sqrt_base(f, x, &base) && base != NULL;
}

static bool cascade_gate_bertrand_nested(const Expr* f, const Expr* x);

/* The radicals of x in e -- Power[b, r], r a non-integer rational, b depending
 * on x -- all share one base: *base is set to the first one met (NULL on
 * entry), and false is returned on a second, structurally different base. */
static bool cg_one_radical_base(const Expr* e, const Expr* x, const Expr** base) {
    if (!e || e->type != EXPR_FUNCTION) return true;
    if (head_is((Expr*)e, SYM_Power) && e->data.function.arg_count == 2
        && head_is(e->data.function.args[1], SYM_Rational)
        && depends_on_var(e->data.function.args[0], (Expr*)x)) {
        if (!*base) *base = e->data.function.args[0];
        else if (!expr_eq((Expr*)*base, e->data.function.args[0])) return false;
        return true;
    }
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (!cg_one_radical_base(e->data.function.args[i], x, base)) return false;
    return true;
}

/* GeneralisedGunther gate: Trager's (an algebraic function of x with a
 * radical, no nested radicals, no algebraic constant) with every radical of x
 * over ONE radicand -- f r^(-m/n), r a polynomial or rational function of x,
 * the method's class.  Symbolic parameters only when
 * Integrate`$CascadeParameters names "GeneralisedGunther" (or is True): over
 * Q(params) the Trager stage's answers won the A/B of Phase 4.4 step 6, and
 * this stage has had no such run.  Structural and microseconds: nothing is
 * loaded when it fails. */
static bool cascade_gate_gunther(const Expr* f, const Expr* x) {
    bool has_rad = false;
    const Expr* base = NULL;
    cg_params_begin("GeneralisedGunther");
    if (!(cg_algebraic_only(f, x, &has_rad) && has_rad && !has_nested_x_radical(f, x))) return false;
    return cg_one_radical_base(f, x, &base) && base != NULL;
}

/* Integrate`CascadeGateQ["Trager" | "Bronstein" | "BronsteinGeneral" | "Bertrand" | "BertrandNested" | "GeneralisedGunther", f, x] -- the cascade gates,
 * exposed for direct testing. */
static Expr* builtin_integrate_cascadegateq(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count != 3) return NULL;
    Expr* which = res->data.function.args[0];
    Expr* f = res->data.function.args[1];
    Expr* x = res->data.function.args[2];
    if (which->type != EXPR_STRING || x->type != EXPR_SYMBOL) return NULL;
    bool r;
    if (strcmp(which->data.string, "Trager") == 0) r = cascade_gate_trager(f, x);
    else if (strcmp(which->data.string, "Bronstein") == 0) r = cascade_gate_bronstein(f, x);
    else if (strcmp(which->data.string, "BronsteinGeneral") == 0) r = cascade_gate_bronstein_general(f, x);
    else if (strcmp(which->data.string, "Bertrand") == 0) r = cascade_gate_bertrand(f, x);
    else if (strcmp(which->data.string, "BertrandNested") == 0) r = cascade_gate_bertrand_nested(f, x);
    else if (strcmp(which->data.string, "GeneralisedGunther") == 0) r = cascade_gate_gunther(f, x);
    else return NULL;
    return expr_new_symbol(r ? "True" : "False");
}

/* The cascade budget held by the symbol `name` (seconds), or `dflt` when it is
 * unset or not a positive number; 0 means Infinity (no TimeConstrained). */
static double cascade_budget(const char* name, double dflt) {
    Expr* v = eval_and_free(expr_new_symbol(name));
    double b = dflt;
    if (v) {
        if (v->type == EXPR_INTEGER && v->data.integer > 0) b = (double)v->data.integer;
        else if (v->type == EXPR_REAL && v->data.real > 0) b = v->data.real;
        else if (v->type == EXPR_SYMBOL && v->data.symbol.name == intern_symbol("Infinity")) b = 0;
        expr_free(v);
    }
    return b;
}

/* What TimeConstrained returns when a cascade decider's budget runs out: a
 * symbol of its own, so an expiry is told apart from a decline ($Failed). */
#define CASCADE_BUDGET_EXPIRED "Integrate`Private`$CascadeBudgetExpired"

/* Run the method symbol `head` on (f, x) under `budget` seconds (0: none); an
 * antiderivative, or NULL (decline).  A {"not elementary", ...} certificate sets
 * *nonelem; an expired budget sets *expired (when non-NULL). */
static Expr* run_cascade_decider_call(Expr* call, const char* head, double budget,
                                      bool* nonelem, bool* expired);

static Expr* run_cascade_decider(const char* head, double budget, Expr* f, Expr* x,
                                 bool* nonelem, bool* expired) {
    Expr* call = expr_new_function(expr_new_symbol(head),
        (Expr*[]){ expr_copy(f), expr_copy(x) }, 2);
    return run_cascade_decider_call(call, head, budget, nonelem, expired);
}

/* run_cascade_decider on a prepared call (consumed): head names the decider
 * whose unevaluated or failed result is a decline. */
static Expr* run_cascade_decider_call(Expr* call, const char* head, double budget,
                                      bool* nonelem, bool* expired) {
    if (budget > 0)
        call = expr_new_function(expr_new_symbol(SYM_CPUTimeConstrained), (Expr*[]){
            call, expr_new_real(budget), expr_new_symbol(CASCADE_BUDGET_EXPIRED) }, 3);
    Expr* r = evaluate(call);
    expr_free(call);
    if (!r) return NULL;
    if (r->type == EXPR_SYMBOL && r->data.symbol.name == intern_symbol(CASCADE_BUDGET_EXPIRED)) {
        if (expired) *expired = true;
        expr_free(r);
        return NULL;
    }
    if (r->type == EXPR_FUNCTION && r->data.function.head->type == EXPR_SYMBOL &&
        r->data.function.head->data.symbol.name == SYM_List) {
        /* a certificate withdrawn on a region ends the elementary stages too:
         * no later one can close the integrand off that region */
        const char* why = incomplete_reason(r);
        if (nonelem && (pmt_is_nonelementary_certificate(r) || (why && strcmp(why, INTG_ZERO_REGION) == 0)))
            *nonelem = true;
        expr_free(r);
        return NULL;
    }
    if ((r->type == EXPR_SYMBOL && r->data.symbol.name == SYM_DollarFailed) ||
        result_is_unresolved(r, head) ||
        result_contains_head(r, "Trager`TragerIntegrate") ||
        result_contains_head(r, "Bronstein`BronsteinIntegrate") ||
        result_contains_head(r, "Bertrand`BertrandIntegrate")) {
        expr_free(r);
        return NULL;
    }
    return r;
}

/* The budgeted first attempt.  *expired is set when the budget ran out: the
 * cascade then resumes the method, unbudgeted, once every other elementary
 * stage has had its turn (try_cascade_resumed). */
/* The number of RootSum subexpressions of e. */
static size_t count_rootsums(const Expr* e) {
    if (!e || e->type != EXPR_FUNCTION) return 0;
    size_t n = head_is(e, SYM_RootSum) ? 1 : 0;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        n += count_rootsums(e->data.function.args[i]);
    return n;
}

static Expr* try_goursat(Expr* f, Expr* x);

static Expr* try_trager_cascade(Expr* f, Expr* x, bool* nonelem, bool* expired) {
    if (!cascade_gate_trager(f, x)) return NULL;
    Expr* rt = run_cascade_decider("Integrate`Trager",
                                   cascade_budget("$TragerCascadeBudget", TRAGER_CASCADE_BUDGET_DEFAULT),
                                   f, x, nonelem, expired);
    /* A Trager answer that keeps a RootSum on a pseudo-elliptic integrand:
     * GeneralisedGoursat (stage 17, which used to answer these when the Trager
     * stage ran out of budget over Q(params)) is offered the integrand, and its
     * verified answer is kept when it has fewer RootSums, or as many and fewer
     * leaves.  1/((x^4 + b)^2 (x^4 + a)^(1/4)): Trager's RootSum of degree 4
     * over Q(a, b) (leaf 290) against Goursat's ArcTan + ArcTanh (leaf 116). */
    if (rt && count_rootsums(rt) > 0 && has_pseudoelliptic_radical(f, x)) {
        Expr* rg = try_goursat(f, x);
        if (rg) {
            size_t nt = count_rootsums(rt), ng = count_rootsums(rg);
            if (ng < nt || (ng == nt && leaf_count_internal(rg, true) < leaf_count_internal(rt, true))) {
                expr_free(rt);
                return rg;
            }
            expr_free(rg);
        }
    }
    return rt;
}

/* Bertrand runs before Trager on its narrower class (one square root, genus
 * >= 1): a decline or an expired budget leaves the integrand to Trager, a
 * certificate skips Trager and the rest of the elementary stages. */
/* The outer radicals of a nested integrand -- radicals of x whose base holds
 * another radical of x -- are all square roots of one base (*base, NULL on
 * entry).  The inner radicals are not looked at: Unnest.m flattens them, and
 * Bertrand's own model check decides whether the image is one square root. */
static bool cg_one_sqrt_outer(const Expr* e, const Expr* x, const Expr** base) {
    if (!e || e->type != EXPR_FUNCTION) return true;
    if (head_is((Expr*)e, SYM_Power) && e->data.function.arg_count == 2
        && head_is(e->data.function.args[1], SYM_Rational)
        && has_x_radical(e->data.function.args[0], x)) {
        const Expr* den = e->data.function.args[1]->data.function.args[1];
        if (den->type != EXPR_INTEGER || den->data.integer != 2) return false;
        if (!*base) *base = e->data.function.args[0];
        else if (!expr_eq((Expr*)*base, e->data.function.args[0])) return false;
        return true;
    }
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (!cg_one_sqrt_outer(e->data.function.args[i], x, base)) return false;
    return true;
}

/* Bertrand at the nested-radical stage: an algebraic function of x over Q (no
 * algebraic constants; parameters only as $CascadeParameters allows) with
 * nested radicals whose outer radicals are square roots of one base.  Whether
 * the unnested image is hyperelliptic of genus >= 1 is the method's check. */
static bool cascade_gate_bertrand_nested(const Expr* f, const Expr* x) {
    bool has_rad = false;
    const Expr* base = NULL;
    cg_params_begin("Bertrand");
    if (!has_nested_x_radical(f, x)) return false;
    if (!(cg_algebraic_only(f, x, &has_rad) && has_rad)) return false;
    return cg_one_sqrt_outer(f, x, &base) && base != NULL;
}

static Expr* try_bertrand_cascade(Expr* f, Expr* x, bool* nonelem) {
    if (!cascade_gate_bertrand(f, x)) return NULL;
    return run_cascade_decider("Integrate`BertrandCascade",
                               cascade_budget("$BertrandCascadeBudget", BERTRAND_CASCADE_BUDGET_DEFAULT),
                               f, x, nonelem, NULL);
}

/* GeneralisedGunther just before Trager ("08a+"): on its class (one radicand,
 * cascade_gate_gunther) it answers in about 0.1 s many integrands Trager runs
 * out of budget on (benchmark 265: 78 that Trager does not answer, 77 of them
 * Trager time-outs at 30 s).  A decline or an expired $GuntherCascadeBudget
 * (CPU seconds, default 2) leaves the integrand to Trager exactly as before.
 * It never proves non-elementarity, so it never ends the cascade with a
 * certificate.  Skipped inside another heavy method's region, like the Trager
 * symbol.
 *
 * A real answer always beats a RootSum, whatever their sizes.  So a verified
 * answer with no RootSum left after presentation (GU_CASCADE_PRESENT_BUDGET
 * here) ends the search, but one that keeps a RootSum is only HELD
 * (gu_held_slot): Trager still runs, and
 * gu_take_held keeps Trager's answer when it has fewer RootSums, the held one
 * otherwise (Trager declined or has as many).  When Trager's budget runs out
 * the held answer gets the rest of its presentation at once and is taken if
 * that removes its RootSums; otherwise it stays held until the later stages
 * and the resumed Trager have run, and is then weighed against whatever
 * closed the integrand.  Without
 * the hold, 29 answers of the first cascade run went from a real form to a
 * smaller RootSum.  The stage presents for GU_CASCADE_PRESENT_BUDGET only: the
 * presentations that run out of the full GU_PRESENT_BUDGET always kept their
 * RootSum on the corpora, and their 6 s ahead of Trager pushed integrals that
 * took 22-29 s past a 30 s limit.  A held answer whose presentation ran out
 * gets the rest of it in gu_take_held, only when Trager's answer is not
 * RootSum-free.
 *
 * The held answer lives in a slot per Integrate depth, not on the C stack, so
 * a TimeConstrained backstop jump out of Trager cannot leak it: the next
 * Gunther stage at the same depth frees a stale one. */
#define GU_HELD_DEPTHS 64
#define GU_CASCADE_PRESENT_BUDGET 2.0   /* the stage's presentation; the rest after Trager */
typedef struct { Expr* e; bool needs_present; } GuHeld;
static GuHeld g_gu_held[GU_HELD_DEPTHS];

static GuHeld* gu_held_slot(void) {
    int d = g_integrate_depth;
    return (d >= 0 && d < GU_HELD_DEPTHS) ? &g_gu_held[d] : NULL;
}

static Expr* try_gunther_cascade(Expr* f, Expr* x) {
    GuHeld* slot = gu_held_slot();
    if (slot && slot->e) {          /* stale: its frame was unwound */
        expr_free(slot->e);
        slot->e = NULL;
    }
    if (tc_async_region_active() || !cascade_gate_gunther(f, x)) return NULL;
    bool expired = false;
    Expr* r = gu_run(f, x, cascade_budget("$GuntherCascadeBudget", GUNTHER_CASCADE_BUDGET_DEFAULT),
                     GU_CASCADE_PRESENT_BUDGET, false, &expired);
    if (!r) return NULL;
    if (r->type != EXPR_FUNCTION || head_is(r, SYM_List) ||
        result_contains_head(r, "GeneralisedGunther`GuntherIntegrate") ||
        result_contains_head(r, "Integrate") || result_contains_head(r, "Inactive")) {
        expr_free(r);
        return NULL;
    }
    if (count_rootsums(r) == 0 || !slot) return r;
    slot->e = r;                    /* held for gu_take_held, after Trager */
    slot->needs_present = expired;
    return NULL;
}

/* After the Trager stage: `result` (consumed; NULL when nothing closed the
 * integrand) against the held GeneralisedGunther answer, if any.  A result
 * with no RootSum wins at once.  Otherwise the held answer is first given the
 * rest of its presentation (GU_PRESENT_BUDGET, when the stage's share ran
 * out); with no RootSum left it is taken.  Else the result wins only with
 * fewer RootSums -- or, when `defer` (Trager's budget ran out, so the later
 * stages and the resumed Trager may still find a real form), the held answer
 * goes back to its slot for the second call after them.  *taken is set when
 * the held answer is returned. */
static Expr* gu_take_held(Expr* result, Expr* f, Expr* x, bool defer, bool* taken) {
    GuHeld* slot = gu_held_slot();
    if (!slot || !slot->e) return result;
    Expr* held = slot->e;
    slot->e = NULL;
    if (result && count_rootsums(result) == 0) {
        expr_free(held);
        return result;
    }
    if (slot->needs_present) {
        slot->needs_present = false;
        tc_async_defer_push();
        mth_msg_suppress_push();
        held = gu_present(f, held, x, GU_PRESENT_BUDGET, true, NULL);
        mth_msg_suppress_pop();
        tc_async_defer_pop();
    }
    if (count_rootsums(held) > 0) {
        if (defer && !result) {
            slot->e = held;
            return NULL;
        }
        if (result && count_rootsums(result) < count_rootsums(held)) {
            expr_free(held);
            return result;
        }
    }
    if (result) expr_free(result);
    *taken = true;
    return held;
}

static Expr* try_bronstein_cascade(Expr* f, Expr* x, bool* nonelem, bool* expired) {
    if (!cascade_gate_bronstein(f, x)) return NULL;
    return run_cascade_decider("Integrate`Bronstein",
                               cascade_budget("$BronsteinCascadeBudget", BRONSTEIN_CASCADE_BUDGET_DEFAULT),
                               f, x, nonelem, expired);
}

/* CPU seconds ParallelMixedTower gets, beside a Trager answer at the nested
 * stage, to offer a smaller one. */
#define TRAGER_NESTED_PMT_PROBE 3

/* CPU seconds ParallelMixedTower gets when a decision procedure's cascade
 * budget ran out (see the cascade, "16 ParallelMixedTower"). */
#define PMT_AFTER_EXPIRY_PROBE 3

/* The same after the nested-radical stage's Trager budget ran out.  Longer:
 * on a nested radical ParallelMixedTower's quick closes take a few seconds
 * (DDI chebychev_5-viii, (a x^(1/3) + b)^(5/3)/(c x^(1/3) + d)^(2/3): 5.2 s),
 * and with 3 s the cascade lost them to a resumed Trager that ran to the
 * caller's limit. */
#define PMT_AFTER_NESTED_EXPIRY_PROBE 10

/* Algebraic constants ("18b", adversarial B03): an integrand of Trager's class
 * that also holds an algebraic constant -- a radical of a rational number
 * (Sqrt[3], 2^(1/3)) or a Gaussian rational (I) -- and no nested radical.
 * Every Trager-family stage before keeps it out (the early Trager, Bertrand
 * and GeneralisedGunther gates: their engines work over Q), so Automatic
 * returned such an integrand unevaluated, with no message, while Method ->
 * "Trager" answers it through its constant-field pre-pass
 * (src/internal/trager/Constants.m: number fields and Q(i)).
 *
 * The stage runs after every other stage that answers in elementary terms or
 * not -- GeneralisedGoursat, the resumed decision procedures, the deferred
 * ParallelMixedTower and ParallelMixedSpecial -- before only the Meijer-G and
 * table look-ups, so it answers what everything else left open and displaces
 * no answer.  Placed at the nested-radical stage "16a" it took 78 of the first
 * 82 constant-bearing integrands of benchmark 265 from GeneralisedGoursat, at
 * 2x the time and up to 26x the size; just before ParallelMixedSpecial it took
 * 3 of 20 two-log integrands over Q(Sqrt[2], Sqrt[3], Sqrt[5], I) from it, in
 * a form 8-17x the size (Trager writes the combined constant field).  Its cost
 * is what it declines: one Trager run under $TragerCascadeBudget, on an
 * integrand no other stage closed, and a certificate is announced as at
 * "08b".  An expiry is a deferral, as at every other budgeted decider stage
 * (a budget must never stop the cascade): *expired is set, the remaining
 * stages (Roach, the G&R table) run, and the method is resumed with no budget
 * when they too leave the integrand open (try_cascade_resumed).  Formerly an
 * expiry was final, so 1/((x^2 - x - Sqrt[3]) Sqrt[x^7 + 2]) stayed
 * unevaluated where the pinned method certifies it (R4-C04). */
static Expr* try_trager_constants(Expr* f, Expr* x, bool* nonelem, bool* expired) {
    bool has_rad = false;
    cg_params_begin("Trager");
    if (has_nested_x_radical(f, x) || !cg_has_alg_constant(f, x)) return NULL;
    g_cg_constants = g_cg_complex = true;
    bool in_class = cg_algebraic_only(f, x, &has_rad);
    g_cg_constants = g_cg_complex = false;
    if (!in_class || !has_rad) return NULL;
    return run_cascade_decider("Integrate`Trager",
                               cascade_budget("$TragerCascadeBudget", TRAGER_CASCADE_BUDGET_DEFAULT),
                               f, x, nonelem, expired);
}

/* Block[{Integrate`$TragerNestedStage = True}, Integrate`Trager[f, x]], a new
 * call.  At the nested-radical stage only, Trager's general-curve engine (an
 * arbitrary plane curve by a primitive element,
 * src/internal/trager/GeneralPipeline.m) runs after the radical, Kummer and
 * Unnest routes decline (DDI Vol. 1: four nested-radical integrals answered,
 * 0.1-6 s; v0.7041).  Without the flag a nested radical that Unnest cannot
 * flatten is "implementation incomplete" at once, so the resumed run carries
 * it too. */
static Expr* trager_nested_call(Expr* f, Expr* x) {
    Expr* inner = expr_new_function(expr_new_symbol("Integrate`Trager"),
        (Expr*[]){ expr_copy(f), expr_copy(x) }, 2);
    Expr* set = expr_new_function(expr_new_symbol(SYM_Set), (Expr*[]){
        expr_new_symbol("Integrate`$TragerNestedStage"), expr_new_symbol(SYM_True) }, 2);
    return expr_new_function(expr_new_symbol(SYM_Block), (Expr*[]){
        expr_new_function(expr_new_symbol(SYM_List), (Expr*[]){ set }, 1), inner }, 2);
}

/* The nested-radical stage's Trager run resumed with no budget, after its
 * budget expired and nothing since closed the integrand (try_cascade_resumed
 * for the early stage). */
static Expr* try_trager_nested_resumed(Expr* f, Expr* x, bool* nonelem) {
    return run_cascade_decider_call(trager_nested_call(f, x), "Integrate`Trager", 0, nonelem, NULL);
}

/* ParallelMixedTower under `secs` CPU seconds, with the guards of
 * try_parallelmixedtower; NULL on a decline or an expired budget. */
static Expr* try_parallelmixedtower_probe(Expr* f, Expr* x, int secs) {
    if (pmt_is_rational_structure(f)) return NULL;
    if (pms_symbolic_transcendental_power(f, x)) return NULL;
    if (pmt_has_foreign_kernel(f, x)) return NULL;
    Expr* call = expr_new_function(expr_new_symbol(SYM_CPUTimeConstrained), (Expr*[]){
        expr_new_function(expr_new_symbol("Integrate`ParallelMixedTower"),
                          (Expr*[]){ expr_copy(f), expr_copy(x) }, 2),
        expr_new_integer(secs),
        expr_new_symbol(CASCADE_BUDGET_EXPIRED) }, 3);
    pmt_in_cascade = 1;
    Expr* r = evaluate(call);
    pmt_in_cascade = 0;
    expr_free(call);
    if (!r) return NULL;
    if ((r->type == EXPR_SYMBOL && r->data.symbol.name == intern_symbol(CASCADE_BUDGET_EXPIRED)) ||
        pmt_result_declines(r, f, x)) {
        expr_free(r);
        return NULL;
    }
    return r;
}

/* The verified answer rt, or ParallelMixedTower's when `secs` CPU seconds give
 * it a verified one with fewer leaves.  Takes rt. */
static Expr* pmt_smaller_offer(Expr* rt, Expr* f, Expr* x, int secs) {
    if (pmt_is_rational_structure(f) || pmt_has_foreign_kernel(f, x)) return rt;
    Expr* call = expr_new_function(expr_new_symbol(SYM_CPUTimeConstrained), (Expr*[]){
        expr_new_function(expr_new_symbol("Integrate`ParallelMixedTower"),
                          (Expr*[]){ expr_copy(f), expr_copy(x) }, 2),
        expr_new_integer(secs),
        expr_new_symbol(CASCADE_BUDGET_EXPIRED) }, 3);
    pmt_in_cascade = 1;         /* consumed by builtin_integrate_pmt: backstop budgets */
    Expr* rp = evaluate(call);
    pmt_in_cascade = 0;
    expr_free(call);
    if (!rp) return rt;
    if ((rp->type == EXPR_SYMBOL && rp->data.symbol.name == intern_symbol(CASCADE_BUDGET_EXPIRED)) ||
        pmt_result_declines(rp, f, x) ||
        leaf_count_internal(rp, true) >= leaf_count_internal(rt, true)) {
        expr_free(rp);
        return rt;
    }
    expr_free(rt);
    return rp;
}

/* Nested radicals: Trager through the shared unnesting pre-pass
 * (src/internal/algebraic/Unnest.m), just before ParallelMixedTower.
 *
 * The early Trager stage keeps nested radicals out (cascade_gate_trager): the
 * cheap stages after it (DerivativeDivides, ChebychevAlgebraic) close the
 * simple chains in their own forms.  What reaches this point they left open,
 * and ParallelMixedTower is the only method left that tries it.  On the
 * 157-case DDI nested probe (v0.6944) the two compare as follows on the 34
 * integrands the cascade gave to ParallelMixedTower: both answer every one,
 * Trager in 0.06-1.6 s against 0.1-18 s, the smaller in 20 -- and the larger
 * in 14, up to 4x (Sqrt[1 + Sqrt[1 + x^2]]: 262 leaves against 66).  On 18
 * more, ParallelMixedTower times out at 30 s or declines and Trager answers in
 * under 5 s.
 *
 * Bertrand runs before Trager on a nested integrand whose outer radicals are
 * square roots of one base (v0.6985; cascade_gate_bertrand_nested).
 *
 * So Trager runs first, under the usual Trager budget; when it answers,
 * ParallelMixedTower gets TRAGER_NESTED_PMT_PROBE CPU seconds and the smaller
 * verified antiderivative (LeafCount) is returned.  A certificate from Trager
 * is a proof for the integrand (the unnesting substitutions are rational
 * changes of variable; Unnest.m, "Certificates") and sets *nonelem, which ends
 * the elementary stages.  When Trager declines, ParallelMixedTower runs next as
 * before.
 *
 * When Trager's budget runs out, *expired is set and the decision is deferred,
 * as at the early Trager stage: ParallelMixedTower gets
 * PMT_AFTER_NESTED_EXPIRY_PROBE CPU seconds, Trager is then resumed with no
 * budget (try_trager_nested_resumed), and ParallelMixedTower runs in full only
 * if the resumed run declines too.  An expiry here used to be a plain
 * decline, so the full ParallelMixedTower run (45 s when it fails) came
 * straight after it: x^4/(1 - x Sqrt[x^2 + 1] Sqrt[1 - x^2 - Sqrt[x^2 + 1]]),
 * which Trager answers in 10.6 s, just past the 10 s budget, timed out at
 * 40 s. */
static Expr* try_trager_nested(Expr* f, Expr* x, bool* nonelem, bool* expired) {
    bool has_rad = false;
    cg_params_begin("Trager");
    if (!has_nested_x_radical(f, x)) return NULL;
    g_cg_constants = true;
    bool in_class = cg_algebraic_only(f, x, &has_rad);
    g_cg_constants = false;
    if (!in_class || !has_rad) return NULL;
    /* Bertrand first when the outer radicals are square roots of one base:
     * through the same unnesting pre-pass, on a hyperelliptic image it is
     * faster than Trager with smaller answers (benchmark 269, family B9).  A
     * certificate ends the stage; a decline (genus-0 image, a model over
     * Q(theta), out of scope) or an expired budget hands over to Trager. */
    Expr* rt = NULL;
    if (cascade_gate_bertrand_nested(f, x)) {
        rt = run_cascade_decider("Integrate`BertrandCascade",
                                 cascade_budget("$BertrandCascadeBudget", BERTRAND_CASCADE_BUDGET_DEFAULT),
                                 f, x, nonelem, NULL);
        if (!rt && *nonelem) return NULL;
    }
    if (!rt) {
        /* the general-curve engine runs inside the same budget; an expiry
         * defers the decision (*expired) to try_trager_nested_resumed, after
         * ParallelMixedTower's probe */
        rt = run_cascade_decider_call(trager_nested_call(f, x), "Integrate`Trager",
                                      cascade_budget("$TragerCascadeBudget", TRAGER_CASCADE_BUDGET_DEFAULT),
                                      nonelem, expired);
    }
    if (!rt) return NULL;

    return pmt_smaller_offer(rt, f, x, TRAGER_NESTED_PMT_PROBE);
}

/* Algebraic functions at any level of the tower: Bronstein's full algorithm
 * (Theorems 1 and 2 of his 1990 paper; src/internal/bronstein/General*.m),
 * Block[{Integrate`$BronsteinGeneralStage = True}, Integrate`Bronstein[f, x]].
 *
 * The early Bronstein stage runs the single-radical routes only
 * (brGeneralQ[]): the stages after it close many nested radicals and radicals
 * inside a kernel by a substitution, in smaller forms (E^Sqrt[x]/Sqrt[1 +
 * E^Sqrt[x]]: 51 leaves against 309).  What is still open here gets the full
 * algorithm under $BronsteinCascadeBudget, and ParallelMixedTower a short
 * budget to offer a smaller answer, as for Trager's nested radicals.  A
 * certificate sets *nonelem.  An expired budget is a decline: the stages after
 * it (Goursat, the special functions) still have their turn.  Outermost
 * Integrate only: Linearity and the by-parts stages integrate many pieces. */
static Expr* bronstein_general_call(Expr* f, Expr* x) {
    Expr* inner = expr_new_function(expr_new_symbol("Integrate`Bronstein"),
        (Expr*[]){ expr_copy(f), expr_copy(x) }, 2);
    Expr* set = expr_new_function(expr_new_symbol(SYM_Set), (Expr*[]){
        expr_new_symbol("Integrate`$BronsteinGeneralStage"), expr_new_symbol(SYM_True) }, 2);
    return expr_new_function(expr_new_symbol(SYM_Block), (Expr*[]){
        expr_new_function(expr_new_symbol(SYM_List), (Expr*[]){ set }, 1), inner }, 2);
}

/* Leaves above which the general engine's answer counts as large. */
#define BRONSTEIN_GENERAL_LARGE_LEAVES 200
/* CPU seconds of ParallelMixedTower ahead of the engine for a parametric f. */
#define BRONSTEIN_GENERAL_PARAM_PROBE 8

/* A symbolic parameter (cg_param_symbol) occurs in e. */
static bool cg_has_parameter(const Expr* e, const Expr* x) {
    if (!e) return false;
    if (e->type == EXPR_SYMBOL) return cg_param_symbol(e, x);
    if (e->type != EXPR_FUNCTION) return false;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (cg_has_parameter(e->data.function.args[i], x)) return true;
    return false;
}

static Expr* try_bronstein_general(Expr* f, Expr* x, bool* nonelem) {
    if (!cascade_gate_bronstein_general(f, x)) return NULL;
    /* ParallelMixedTower first, for a few seconds: it answers in under a second
     * what costs the engine its whole budget (D[Log[x + Sqrt[x + Sqrt[E^x + 1]]], x]).
     * With a parameter the engine works over Q(a) and is several times slower,
     * so the answer is taken whatever its size (benchmark 258: the engine added
     * 9-19 s to a 200-leaf answer without finding a smaller one); without one
     * a large answer still has the engine's to beat. */
    bool param = cg_has_parameter(f, x);
    Expr* rp = try_parallelmixedtower_probe(f, x, param ? BRONSTEIN_GENERAL_PARAM_PROBE : TRAGER_NESTED_PMT_PROBE);
    if (rp && (param || leaf_count_internal(rp, true) <= BRONSTEIN_GENERAL_LARGE_LEAVES)) return rp;
    if (rp) {
        Expr* rb = run_cascade_decider_call(bronstein_general_call(f, x), "Integrate`Bronstein",
                                            cascade_budget("$BronsteinCascadeBudget", BRONSTEIN_CASCADE_BUDGET_DEFAULT),
                                            nonelem, NULL);
        *nonelem = false;   /* a verified answer is in hand */
        if (!rb) return rp;
        bool keep = leaf_count_internal(rp, true) <= leaf_count_internal(rb, true);
        expr_free(keep ? rb : rp);
        return keep ? rp : rb;
    }
    Expr* r = run_cascade_decider_call(bronstein_general_call(f, x), "Integrate`Bronstein",
                                       cascade_budget("$BronsteinCascadeBudget", BRONSTEIN_CASCADE_BUDGET_DEFAULT),
                                       nonelem, NULL);
    if (!r) return NULL;
    /* a large answer is worth a longer search for a smaller one */
    return pmt_smaller_offer(r, f, x, leaf_count_internal(r, true) > BRONSTEIN_GENERAL_LARGE_LEAVES
                                          ? PMT_AFTER_NESTED_EXPIRY_PROBE : TRAGER_NESTED_PMT_PROBE);
}

static Expr* try_bronstein_general_resumed(Expr* f, Expr* x, bool* nonelem) {
    return run_cascade_decider_call(bronstein_general_call(f, x), "Integrate`Bronstein", 0, nonelem, NULL);
}

/* A decision procedure whose budget ran out, resumed with no budget.
 *
 * Trager and Bronstein are complete in their scope, and the cascade budget is
 * a scheduling choice, not a give-up: it lets the cheaper specialists after
 * them (GeneralisedGoursat closes pseudo-elliptic integrands in a second that
 * Trager needs minutes for) answer first.  When none of them closes the
 * integrand, the method is run again to completion -- before
 * ParallelMixedSpecial, so its elementary answer is preferred to a
 * special-function one.  Without this the cascade returned unevaluated what
 * the method decides in 10-40 s (14 cases of benchmark 262, 22 of 263).  Only
 * at the outermost Integrate: a nested pass (a speculative sub-integral) must
 * still decline promptly.  The user's TimeConstrained bounds it as usual. */
static Expr* try_cascade_resumed(const char* head, Expr* f, Expr* x, bool* nonelem) {
    return run_cascade_decider(head, 0, f, x, nonelem, NULL);
}

/* Special-function heads an elementary antiderivative never needs.  Linearity
 * asks whether its sum brought one in that the integrand f does not carry. */
static const char* const LIN_SPECIAL_HEADS[] = {
    "Erf", "Erfi", "Erfc", "ExpIntegralEi", "ExpIntegralE", "LogIntegral", "PolyLog",
    "FresnelS", "FresnelC", "SinIntegral", "CosIntegral", "SinhIntegral", "CoshIntegral",
    "Gamma", "EllipticF", "EllipticE", "EllipticPi", "Hypergeometric2F1", "HypergeometricPFQ"
};

static bool lin_special_added(const Expr* r, const Expr* f) {
    for (size_t k = 0; k < sizeof(LIN_SPECIAL_HEADS) / sizeof(LIN_SPECIAL_HEADS[0]); k++)
        if (result_contains_head(r, LIN_SPECIAL_HEADS[k]) && !result_contains_head(f, LIN_SPECIAL_HEADS[k]))
            return true;
    return false;
}

/* The Risch decision on the whole of a Linearity integrand whose term-by-term
 * answer is special: RischTranscendental when f has no radical of x (budget
 * Integrate`$RischEarlyBudget), the Bronstein method when it has one (budget
 * $BronsteinCascadeBudget).  The answer is taken only when it is verified and
 * brings in no special head of its own; a certificate, a decline or a timeout
 * keeps the special answer.  Not re-entered: the Bronstein method integrates
 * pieces through the cascade, which may reach Linearity again. */
static int lin_whole_depth = 0;

static Expr* lin_whole_decision(Expr* f, Expr* x, const Expr* special_answer) {
    (void)special_answer;
    if (lin_whole_depth > 0) return NULL;
    bool rad = false, kern = false;
    risch_early_scan(f, x, &rad, &kern);
    Expr* r = NULL;
    lin_whole_depth++;
    if (!rad && kern) {
        double budget = cascade_budget("Integrate`$RischEarlyBudget", RISCH_EARLY_BUDGET_DEFAULT);
        Expr* call = expr_new_function(expr_new_symbol("Integrate`RischTranscendental"),
            (Expr*[]){ expr_copy(f), expr_copy(x) }, 2);
        if (budget > 0)
            call = expr_new_function(expr_new_symbol(SYM_CPUTimeConstrained), (Expr*[]){
                call, expr_new_real(budget), expr_new_symbol(SYM_DollarAborted) }, 3);
        r = evaluate(call);
        expr_free(call);
        if (r && ((r->type == EXPR_SYMBOL && r->data.symbol.name == SYM_DollarAborted) ||
                  result_is_unresolved(r, "Integrate`RischTranscendental") ||
                  (r->type == EXPR_FUNCTION && r->data.function.head->type == EXPR_SYMBOL &&
                   r->data.function.head->data.symbol.name == SYM_List) ||
                  !rt_answer_verified(r, f, x))) {
            expr_free(r);
            r = NULL;
        }
    } else if (rad) {
        /* an expiry keeps the special answer: this is an improvement, not the last word */
        r = run_cascade_decider("Integrate`Bronstein",
                                cascade_budget("$BronsteinCascadeBudget", BRONSTEIN_CASCADE_BUDGET_DEFAULT),
                                f, x, NULL, NULL);
    }
    lin_whole_depth--;
    if (r && lin_special_added(r, f)) { expr_free(r); r = NULL; }
    return r;
}

/* ------------------------------------------------------------------------- *
 * Stage: ParallelMixedSpecial.
 * ------------------------------------------------------------------------- *
 * The SPECIAL-FUNCTION stage of the same parallel (Risch-Norman) method: the
 * ansatz of ParallelMixedTower extended with special-function kernels, so the
 * answer may contain ExpIntegralEi, LogIntegral, Erf / Erfc / Erfi, the
 * incomplete Gamma[s, z], SinIntegral / CosIntegral, and the elliptic
 * EllipticF / EllipticE / EllipticPi of a pencil.  Implemented as a Wolfram-
 * language module in src/internal/ParallelMixedSpecial.m, which is loaded INTO
 * ParallelMixed`Private` (the logrewrite.m pattern) and so reaches Part II's
 * internals by their short names -- see the file's own header.
 *
 * Contract of the worker.  IntegrateSurfaceSpecial[f, x, opts] answers with the
 * PAIR {answer, verified} on success, or a status List: {"failed", reason, ...}
 * (inconclusive), {"not elementary", ...} (a proof), {"not in class", ...} (the
 * integrand is outside the class the stage decides).  This builtin unwraps a
 * VERIFIED, COMPLETE pair to the bare antiderivative and otherwise hands back
 * what the package said, with two exceptions that are declines in the package's
 * own {"failed", reason} shape: an unverified pair {answer, False} (an
 * unverified expression is not a result) and an answer holding an
 * Inactive[Integrate] (it verifies vacuously).  `Head[r] === List` remains the
 * caller's test for "no answer". */
static MthLazyLoad pms_load;   /* attempt state; see mathilda_lazy_due */
static bool pms_load_succeeded = false;

static void pms_lazy_load(void) {
    if (!mathilda_lazy_due(&pms_load)) return;
    /* mathilda_load_module, not mathilda_run_file: the module has its own
     * load-once memo keyed on the relpath, and the special module loads Part II
     * through the same mechanism.  Going through the memo is what stops the
     * 217 KB Part II file being parsed and evaluated TWICE (~1 s each) when both
     * methods are reached in one session -- see the note on pmt_lazy_load. */
    /* Muted across the load so a build without the file reports ONE message --
     * the method-level one below, which names the method -- instead of that plus
     * the loader's own LoadModule::nofile. Load-time chatter from the package is
     * a probe's noise here, the same judgement builtin_integrate_pmt makes for
     * the per-call diagnostics; a parser error still prints, being exempt from
     * the funnel. */
    mth_msg_suppress_push();
    int ok = mathilda_lazy_load_module(&pms_load, "ParallelMixedSpecial.m");
    mth_msg_suppress_pop();
    if (ok) {
        pms_load_succeeded = true;
        return;
    }
    mth_message("Integrate`ParallelMixedSpecial", "nofile",
        "cannot locate src/internal/ParallelMixedSpecial.m on disk.");
}

/* True iff e contains Inactive[Integrate][...]: an integral left unevaluated
 * (the head of the node is the compound Inactive[Integrate]). */
static bool contains_inactive_integrate(const Expr* e) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    const Expr* h = e->data.function.head;
    if (h && h->type == EXPR_FUNCTION && h->data.function.head->type == EXPR_SYMBOL &&
        h->data.function.head->data.symbol.name == SYM_Inactive &&
        h->data.function.arg_count == 1 && h->data.function.args[0]->type == EXPR_SYMBOL &&
        h->data.function.args[0]->data.symbol.name == SYM_Integrate) return true;
    if (contains_inactive_integrate(h)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (contains_inactive_integrate(e->data.function.args[i])) return true;
    return false;
}

/* {"failed", reason}: the stage's own decline shape. */
static Expr* pms_failed_list(const char* reason) {
    return expr_new_function(expr_new_symbol(SYM_List),
        (Expr*[]){ expr_new_string("failed"), expr_new_string(reason) }, 2);
}

/* {answer, False} with answer not a String (a status list starts with one). */
static bool pms_unverified_pair(const Expr* r) {
    if (!r || r->type != EXPR_FUNCTION || r->data.function.arg_count != 2) return false;
    const Expr* h = r->data.function.head;
    if (!h || h->type != EXPR_SYMBOL || h->data.symbol.name != SYM_List) return false;
    const Expr* v = r->data.function.args[1];
    return r->data.function.args[0]->type != EXPR_STRING &&
           v->type == EXPR_SYMBOL && v->data.symbol.name == SYM_False;
}

/* {answer, verified} with verified === True -> the answer; else NULL. */
static Expr* pms_verified_answer(Expr* r) {
    if (!r || r->type != EXPR_FUNCTION) return NULL;
    Expr* h = r->data.function.head;
    if (!h || h->type != EXPR_SYMBOL || h->data.symbol.name != SYM_List) return NULL;
    if (r->data.function.arg_count != 2) return NULL;
    const Expr* v = r->data.function.args[1];
    if (!v || v->type != EXPR_SYMBOL || v->data.symbol.name != SYM_True) return NULL;
    Expr* ans = r->data.function.args[0];
    r->data.function.args[0] = NULL;          /* move out; caller frees the wrapper */
    return ans;
}

/* CPU-time budget, in seconds, that the AUTOMATIC CASCADE allows the special
 * stage -- scoping down the package's own $SpecialTimeBudget (45 s, the parity
 * value with Part II) for the duration of one cascade call.
 *
 * Why the cascade needs its own, much smaller, number.  The stage runs LAST, on
 * every integrand no earlier stage closed, and Algorithm S6's kernel search
 * escalates through six {split, retry} configurations: on an integrand with two
 * transcendental generators and no kernel that can close it, the ansatz grows
 * until the linear solve dominates.  Measured: Integrate[Sin[x^2 + Log[x]] Cos[x],
 * {x, 0, 1}] -- a plain user-level call, and one of the cases in
 * tests/test_integrate_newton_leibniz.c -- ran past 120 s before this gate, and
 * x^3 Sin[x] Log[x]^2 costs 12.1 s.  An explicit Method -> "ParallelMixedSpecial"
 * (or the qualified symbol) is a deliberate request for that search and keeps the
 * full 45 s; the cascade is not, and must get out of the way.
 *
 * Choosing the value (measured at v0.240, $SpecialTimeBudget raised to 120 so
 * the budget is not what is being timed -- the table is in
 * docs/notes/MATHILDA_PARALLEL_MIXED_SPECIAL_PLAN.md).  Every integrand this stage CLOSES
 * closes fast: 0.019 s (x E^x^2) to 0.187 s (Sin[x]/x), with the elliptic
 * pencils at 0.07-0.08 s.  The slowest work that is not a close is the
 * Log[x] Sin[x] / Cos[x] Log[x] pair at 3.19 / 3.34 s -- a special answer found
 * but withheld by strict mode for want of a certificate.  So 10 s leaves every
 * close a ~50x margin AND keeps that pair entirely inside the budget, which is
 * what stops the certificate work of the plan (the route from 247 to 305) from
 * needing this number changed to take effect.  It remains 4.5x below the
 * package default, which is the point.
 *
 * The stress corpus is unaffected either way: its harness drives
 * IntegrateSurfaceSpecial directly and pins both budgets to the 120 s cap. */
#define PMS_CASCADE_BUDGET_SECONDS 10
/* The same stage on a binomial Chebychev proves non-elementary
 * (integrate_chebychev_nonelementary).  On every such binomial without an
 * elliptic pencil it ran its whole 10 s and closed nothing.  Those binomials
 * are exactly the Formula algorithm's integration probes inside FunctionExpand,
 * which each paid the 10 s (cut to the probe's 3 s), so FunctionExpand of a 2F1
 * with no named form took ~6 s.
 *
 * The pencils it does close fall in two well-separated groups (CPU seconds,
 * v0.6815, x86-64): the quartic ones in 0.06-0.10 s (1/Sqrt[1 - x^4] ->
 * EllipticF[ArcSin[x], -1]), the cubic ones in 0.85-2.0 s (1/Sqrt[1 + x^3]:
 * 0.85 s for a 120-leaf EllipticF form with (-1)^(1/3) moduli; x/Sqrt[1 + x^3]:
 * 2.0 s, 269 leaves; (1 + x^3)^(-1/3): 1.5 s).  A cubic binomial falls through
 * to the Chebychev 2F1 two stages on (integrate_chebychev_hypergeometric:
 * exact, branch-safe, x Hypergeometric2F1[1/2, 1/3, 4/3, -x^3]), the better
 * answer.  The budget sits between the groups, ~3x from each: the former 1 s
 * sat ON the cubic group, so whether 1/Sqrt[1 + x^3] closed here depended on a
 * few percent of CPU time (and, while it was a wall-clock budget, on how busy
 * the machine was).  A budget must be far from the work on both sides, so
 * that neither a faster nor a slower machine moves a case across it.
 *
 * That margin did not hold: later speedups brought the cubic group down to
 * 0.26-0.45 s (x86-64, v0.6910), onto this budget again.  So the budget no
 * longer picks the answer.  try_binomial_special computes the 2F1 as well and
 * keeps the smaller candidate; every cubic pencil is larger than its 2F1, so
 * the cubic group gives the 2F1 whether or not PMS finishes in time, and the
 * budget only has to stay above the quartic group (0.03-0.10 s). */
#define PMS_BINOMIAL_BUDGET_SECONDS 0.3

/* Armed by try_parallelmixedspecial when it is running the stage as part of the
 * Automatic cascade rather than on an explicit Method -> / qualified-symbol
 * request.  A plain int, not a counter: the stage cannot re-enter itself
 * (tc_async_region_active bars that), so there is no nesting to track.
 *
 * CONSUMED, not merely read, by the builtin below: an outer TimeConstrained can
 * siglongjmp out of the middle of the stage, which would otherwise leave the
 * flag armed and silently give the cascade's tight budget to the next EXPLICIT
 * Method -> call in the session.  Clearing it at the point of use makes that
 * unwind harmless without a save/restore dance. */
static double pms_in_cascade = 0;   /* the cascade budget in CPU seconds; 0 = explicit call */

static Expr* builtin_integrate_pms(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count != 2) return NULL;
    if (tc_async_region_active()) return NULL;   /* no self re-entry / nested heavy method */
    pms_lazy_load();
    if (!pms_load_succeeded) return NULL;

    double cascade = pms_in_cascade;
    pms_in_cascade = 0;            /* consume; see the flag's own comment */

    tc_async_defer_push();
    mth_msg_suppress_push();
    Expr* raw;
    if (cascade) {
        /* Block[{$SpecialTimeBudget = n}, worker[f, x]].
         * Block, not Set: dynamic scope restores the package's own default on
         * every exit path, including the TimeConstrained unwind (v0.238 made
         * Block restore OwnValues and DownValues across that unwind), so an
         * explicit Method -> call later in the same session still gets 45 s.
         *
         * Fully qualified: the budget is exported from the ParallelMixed`
         * public section (mixed/ParallelMixed.m).  Before v0.523 the resolver
         * left every `$name` bare (issue #104), so this Blocked the bare name;
         * a wrong spelling here binds a DIFFERENT symbol and silently leaves
         * the 45 s default in force. */
        Expr* call = expr_new_function(
            expr_new_symbol("ParallelMixed`Private`IntegrateSurfaceSpecial"),
            (Expr*[]){ expr_copy(res->data.function.args[0]),
                       expr_copy(res->data.function.args[1]) }, 2);
        Expr* bind = expr_new_function(
            expr_new_symbol(SYM_Set),
            (Expr*[]){ expr_new_symbol("ParallelMixed`$SpecialTimeBudget"),
                       expr_new_real(cascade) }, 2);
        Expr* locals = expr_new_function(expr_new_symbol(SYM_List), (Expr*[]){ bind }, 1);
        Expr* blk = expr_new_function(expr_new_symbol(SYM_Block),
                                      (Expr*[]){ locals, call }, 2);
        raw = evaluate(blk);
        expr_free(blk);
    } else {
        raw = call_stage("ParallelMixed`Private`IntegrateSurfaceSpecial",
                         res->data.function.args[0], res->data.function.args[1]);
    }
    mth_msg_suppress_pop();
    tc_async_defer_pop();
    if (!raw) return NULL;

    Expr* ans = pms_verified_answer(raw);
    if (ans) {
        expr_free(raw);
        /* A "verified" answer that still holds an Inactive[Integrate] is no
         * antiderivative: D of Inactive[Integrate][h, x] is h, so it verifies
         * vacuously -- Inactive[Integrate][f, x] itself came back as the
         * success of 1/((2 + x^2) Sqrt[1 - x^4]).  A decline, here and on the
         * Method -> path alike; the partial answer is
         * ParallelMixed`ParallelIntegrateSpecial[f, x, "Partial" -> True]. */
        if (contains_inactive_integrate(ans)) {
            expr_free(ans);
            return pms_failed_list("only a partial answer: an integral stays unevaluated");
        }
        return ans;
    }
    /* {answer, False}: a candidate that did not differentiate back.  It is
     * not shown -- an unverified expression is not a result. */
    if (pms_unverified_pair(raw)) {
        expr_free(raw);
        return pms_failed_list("the candidate antiderivative did not differentiate back to the integrand");
    }

    /* Not a verified pair.  A {"not elementary", ...} certificate is a PROOF, so
     * it warns exactly as ParallelMixedTower's does; {"failed", ...} and
     * {"not in class", ...} prove nothing and stay silent. */
    raw = intg_certificate_on_domain(raw, res->data.function.args[0], res->data.function.args[1]);
    if (pmt_is_nonelementary_certificate(raw))
        integrate_announce_nonelementary(res->data.function.args[0],
                                         res->data.function.args[1]);
    integrate_announce_incomplete(res->data.function.args[0], res->data.function.args[1], raw);
    return raw;
}

/* ParallelMixed`ParallelIntegrateSpecial[f, x, opts]: the PUBLIC entry of the
 * special-function stage (the worker's own entry points are
 * ParallelMixed`Private` symbols).  A C builtin so that the call works in a
 * fresh session: it loads src/internal/ParallelMixedSpecial.m on first use
 * (the module loads Part II itself) and evaluates the package's
 * ParallelMixed`Private`PublicIntegrateSpecial, which owns the contract --
 * a verified, complete antiderivative, a {"failed" | "not elementary" |
 * "not in class", ...} list, or with "Details" -> True an Association.
 * Messages are muted and asynchronous TimeConstrained delivery deferred
 * exactly as for the method symbol above; the worker's budget
 * (ParallelMixed`$SpecialTimeBudget, 45 s) is the explicit-call one.
 * Declines (stays unevaluated) on a non-Symbol variable or a non-option
 * trailing argument. */
static Expr* builtin_pm_integrate_special(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count < 2) return NULL;
    if (res->data.function.args[1]->type != EXPR_SYMBOL) return NULL;
    for (size_t i = 2; i < res->data.function.arg_count; i++) {
        const Expr* o = res->data.function.args[i];
        if (o->type != EXPR_FUNCTION || o->data.function.head->type != EXPR_SYMBOL ||
            (o->data.function.head->data.symbol.name != SYM_Rule &&
             o->data.function.head->data.symbol.name != SYM_RuleDelayed)) return NULL;
    }
    if (tc_async_region_active()) return NULL;   /* no nested heavy method */
    pms_lazy_load();
    if (!pms_load_succeeded) return NULL;

    size_t n = res->data.function.arg_count;
    Expr** args = malloc(n * sizeof(Expr*));
    if (!args) return NULL;
    for (size_t i = 0; i < n; i++) args[i] = expr_copy(res->data.function.args[i]);
    Expr* call = expr_new_function(
        expr_new_symbol("ParallelMixed`Private`PublicIntegrateSpecial"), args, n);
    free(args);

    tc_async_defer_push();
    mth_msg_suppress_push();
    Expr* r = evaluate(call);
    mth_msg_suppress_pop();
    tc_async_defer_pop();
    expr_free(call);
    if (!r || result_contains_head(r, "ParallelMixed`Private`PublicIntegrateSpecial")) {
        expr_free(r);
        return NULL;
    }
    return r;
}

/* Automatic-cascade / Method -> "ParallelMixedSpecial" stage.  Declines unless
 * the method returned an antiderivative, i.e. unless the builtin above unwrapped
 * a verified pair -- so a List of any shape, $Failed, and an unresolved head all
 * continue the cascade.
 *
 * Deliberately NOT gated on has_pseudoelliptic_radical, the gate that keeps
 * ParallelMixedTower off a genus>0 F/R^p curve.  That gate is right for the
 * elementary-only stage, which grinds on such a curve and closes nothing -- and
 * exactly wrong here, because an elliptic pencil IS this stage's subject:
 * 1/Sqrt[x^3 - x] is pseudo-elliptic by that test and closes as
 * -Sqrt[2] EllipticF[ArcSin[Sqrt[2]/Sqrt[1 + x]], 1/2].  The rational-structure
 * skip is kept: a pure rational function is BronsteinRational's. */
/* g contains x inside a transcendental head (Sin, Log, ArcSin, ...: any head
 * but Plus/Times/Power) or as an exponent (E^x, 2^x). */
static bool pms_transcendental_in(const Expr* e, const Expr* x) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    const Expr* h = e->data.function.head;
    if (h->type == EXPR_SYMBOL) {
        const char* n = h->data.symbol.name;
        if (n == SYM_Power && e->data.function.arg_count == 2) {
            if (depends_on_var(e->data.function.args[1], x)) return true;
            return pms_transcendental_in(e->data.function.args[0], x);
        }
        if (n != SYM_Plus && n != SYM_Times && depends_on_var(e, x)) return true;
    }
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (pms_transcendental_in(e->data.function.args[i], x)) return true;
    return false;
}

/* Some g(x)^p with p SYMBOLIC (free of x, not a number) and g transcendental in
 * x: Sin[l x]^n, Log[l x]^k, ArcSin[b x]^-k.  Such a power is no element of a
 * finitely generated differential field the special stage's ansatz ranges
 * over, so the stage can only exhaust its budget: measured 10.1 s of a 10.2 s
 * cascade on Sin[l x]^n, the same on Cos/Tan/Log powers, and 55 s on
 * ArcSin[b x]^-k -- each a decline.  That cost reached DSolve, whose PDE
 * characteristics spend a 6 s budget on such a quadrature (Polyanin 6.6.18-19). */
static bool pms_symbolic_transcendental_power(const Expr* e, const Expr* x) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    if (e->data.function.head->type == EXPR_SYMBOL && e->data.function.head->data.symbol.name == SYM_Power
        && e->data.function.arg_count == 2) {
        const Expr* b = e->data.function.args[0];
        const Expr* p = e->data.function.args[1];
        bool numeric = p->type == EXPR_INTEGER || p->type == EXPR_BIGINT || p->type == EXPR_REAL
            || (p->type == EXPR_FUNCTION && p->data.function.head->type == EXPR_SYMBOL
                && (p->data.function.head->data.symbol.name == SYM_Rational
                    || p->data.function.head->data.symbol.name == SYM_Complex));
        if (!numeric && !depends_on_var(p, x) && pms_transcendental_in(b, x)) return true;
    }
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (pms_symbolic_transcendental_power(e->data.function.args[i], x)) return true;
    return false;
}

/* budget: the cascade's seconds (PMS_*_BUDGET_SECONDS), or 0 for an explicit
 * Method -> request, which keeps the package's own default. */
static Expr* try_parallelmixedspecial(Expr* f, Expr* x, double budget) {
    if (pmt_is_rational_structure(f)) return NULL;
    /* the Automatic cascade skips a symbolic power of a transcendental function
     * (pms_symbolic_transcendental_power); an explicit Method -> still runs */
    if (budget > 0 && pms_symbolic_transcendental_power(f, x)) return NULL;
    pms_in_cascade = budget;            /* budget scope; see PMS_CASCADE_BUDGET_SECONDS */
    Expr* result = call_stage("Integrate`ParallelMixedSpecial", f, x);
    pms_in_cascade = 0;                 /* belt-and-braces: the builtin consumed it */
    if (!result) return NULL;

    /* An antiderivative never mentions a symbol absent from the integrand: the
     * pms_leaks check rejects a partially-evaluated package body that escaped
     * with Module locals (fp$NNN, T$NNN) -- Mathar M8041's
     * {ParallelIntegrateSpecial[fp$58989, ...], AllTrue[None, False &]} reached
     * the user that way -- and $Aborted is a timeout, not an answer. */
    bool decline =
        result_is_unresolved(result, "Integrate`ParallelMixedSpecial") ||
        (result->type == EXPR_SYMBOL &&
         (result->data.symbol.name == SYM_DollarFailed ||
          result->data.symbol.name == SYM_DollarAborted)) ||
        (result->type == EXPR_FUNCTION &&
         result->data.function.head->type == EXPR_SYMBOL &&
         result->data.function.head->data.symbol.name == SYM_List) ||
        pmt_leaks_symbol(result, f, x) ||
        /* the worker's own call left unevaluated (its package definitions are
         * missing) is not an antiderivative */
        result_contains_head(result, "ParallelMixed`Private`IntegrateSurfaceSpecial") ||
        /* complete answers only: an integral left inactive, up to the whole
         * integrand (Inactive[Integrate][x^3/Sqrt[2 + x^6], x]), is no
         * antiderivative, and it hid Trager's certificate from Automatic on 35
         * algebraic integrands (FriCAS comparison, C1.1).  An explicit Method ->
         * is held to the same rule (the builtin already declines such an
         * answer; this is the belt to its braces). */
        contains_inactive_integrate(result);
    if (decline) {
        expr_free(result);
        return NULL;
    }
    return result;
}

extern int g_integrate_no_hypergeometric;   /* defined with the cascade below */

/* The special-function answer for a binomial x^p (a x^r + b)^q that Chebychev
 * proves non-elementary (integrate_chebychev_nonelementary).
 *
 * Two candidates: the Chebychev 2F1 (integrate_chebychev_hypergeometric:
 * exact, branch-safe, computed directly, written as a named function when
 * FunctionExpand has one) and the elliptic pencil ParallelMixedSpecial may
 * find.  Both are verified antiderivatives; the smaller one (LeafCount) is the
 * answer, the 2F1 on a tie.  So 1/Sqrt[1 - x^4] keeps EllipticF[ArcSin[x], -1]
 * (7 leaves against the 2F1's named form) and 1/Sqrt[1 + x^3] is
 * x Hypergeometric2F1[1/2, 1/3, 4/3, -x^3] (11 leaves against a 120-leaf
 * EllipticF form with (-1)^(1/3) moduli).
 *
 * Before, the first candidate to arrive was the answer, and which arrived
 * first was decided by PMS_BINOMIAL_BUDGET_SECONDS: the cubic pencils took
 * 0.26-0.45 CPU s against a 0.3 s budget, so Integrate[1/Sqrt[1 + x^3], x]
 * was the EllipticF form on an idle machine and the 2F1 on a loaded one.  Now
 * the budget only bounds the search for a SMALLER answer: a pencil PMS finds
 * after it would have lost the comparison anyway (the cubic ones all do), so
 * the answer no longer depends on where the budget falls. */
static Expr* integrate_verify_stage(int stage, Expr* r, const Expr* f, const Expr* x);
/* `row` is the Integrate`VerificationStats row the 2F1's checks count in. */
static Expr* try_binomial_special(Expr* f, Expr* x, int row) {
    /* The 2F1 is exact by construction, but its named form (FunctionExpand)
     * need not be the same function on the 2F1's cut: both are differentiated
     * back, the named one first, the bare 2F1 if it fails. */
    Expr* cheb = NULL;
    if (!g_integrate_no_hypergeometric) {
        cheb = integrate_verify_stage(row, integrate_chebychev_hypergeometric_form(f, x, true), f, x);
        if (cheb && eval_is_inflight_unwind(cheb)) return cheb;   /* an Abort: pass it on */
        /* The bare 2F1 too, kept when the named form is more than three times
         * its size: a named function is preferred (x/(x^4)^(1/4) EllipticF[...]
         * for 1/Sqrt[1 + x^4], 23 leaves against 17), but FunctionExpand's
         * named form of x 2F1(1/2, 1/3; 4/3; -x^3) is a 181-leaf sum of two
         * EllipticF, the 2F1 itself 11 leaves. */
        Expr* bare = integrate_verify_stage(row, integrate_chebychev_hypergeometric_form(f, x, false), f, x);
        if (bare && eval_is_inflight_unwind(bare)) { if (cheb) expr_free(cheb); return bare; }
        if (!cheb) cheb = bare;
        else if (bare && 3 * leaf_count_internal(bare, true) < leaf_count_internal(cheb, true)) {
            expr_free(cheb);
            cheb = bare;
        } else if (bare) expr_free(bare);
    }
    Expr* pms = try_parallelmixedspecial(f, x, PMS_BINOMIAL_BUDGET_SECONDS);
    if (!cheb) return pms;
    if (!pms) return cheb;
    if (leaf_count_internal(pms, true) < leaf_count_internal(cheb, true)) {
        expr_free(cheb);
        return pms;
    }
    expr_free(pms);
    return cheb;
}

/* Method-option parsing.  Mirrors the canonical SYM_Method / SYM_Rule
 * idiom (see src/list.c:1480-1491 and src/facint.c:1276-1310). */
typedef enum {
    METHOD_AUTOMATIC = 0,
    METHOD_RATIONAL,
    METHOD_DERIVATIVE_DIVIDES,
    METHOD_LINEAR_RADICALS,
    METHOD_QUADRATIC_RADICALS,
    METHOD_LINEAR_RATIO_RADICALS,
    METHOD_CHEBYCHEV,
    METHOD_GENERALISED_GOURSAT, /* src/internal/goursat/GeneralisedGoursat.m */
    METHOD_GENERALISED_GUNTHER, /* src/internal/gunther/GeneralisedGunther.m */
    METHOD_LAURENT_POLYNOMIAL_REDUCTION, /* src/internal/laurent/LaurentReduction.m */
    METHOD_WEIERSTRASS,
    METHOD_RISCH_TRANSCENDENTAL,
    METHOD_CRCTABLE,
    METHOD_GRTABLE,          /* Gradshteyn & Ryzhik table (src/internal/GRTable.m) */
    METHOD_POLYLOG_LADDER,
    METHOD_HOLONOMIC,
    METHOD_BESSEL_HYPERGEOMETRIC,
    METHOD_PARALLEL_MIXED_TOWER,
    METHOD_PARALLEL_MIXED_SPECIAL,
    METHOD_TRAGER,           /* Trager's algorithm, simple radicals (src/internal/trager) */
    METHOD_TRAGER_KAUERS,    /* the same with Kauers' log-part heuristic */
    METHOD_GROEBNER,         /* the Groebner decision procedure for the log part (GroebnerLogPart.m) */
    METHOD_BRONSTEIN,        /* Bronstein 1990: one radical over a Log/Exp tower (src/internal/bronstein) */
    METHOD_BERTRAND,         /* Bertrand 1994: hyperelliptic y^2 = f, Cantor arithmetic (src/internal/bertrand) */
    METHOD_UNDEFINED,
    METHOD_NEWTON_LEIBNIZ,   /* definite-only: selects the real-axis FTC mechanism */
    METHOD_LINE_INTEGRAL,    /* definite-only: selects the complex contour mechanism */
    METHOD_RESIDUE,          /* definite-only: selects the residue-theorem mechanism */
    METHOD_DIFF_UNDER_INT,   /* definite-only: differentiation under the integral sign */
    METHOD_RAMANUJAN,        /* definite-only: Mellin / Ramanujan Master Theorem (half-line) */
    METHOD_SYMMETRY,         /* definite-only: origin-symmetry (odd -> 0, even -> 2 half) */
    METHOD_BETA,             /* definite-only: Euler-Beta on [0,1] */
    METHOD_TRIG_POWER,       /* definite-only: Sin^m Cos^n over [0,Pi/2]/[0,Pi]/[0,2Pi] */
    METHOD_SINPOW_MONO,      /* definite-only: Sin[r x]^k / x^m on [0,Inf) */
    METHOD_OSC_POWER,        /* definite-only: Cos/Sin[b x^n] on [0,Inf) */
    METHOD_RATIONAL_LOG,     /* definite-only: R(x) Log[x]^n on [0,Inf) */
    METHOD_INTEGRAL_REP,     /* definite-only: special-function integral reps (half-line) */
    METHOD_MEIJER_CONV,      /* definite-only: Meijer G convolution of two kernels (half-line) */
    METHOD_ROACH,            /* Roach's Meijer G algorithm (src/internal/RoachIntegrate.m); also indefinite (eq. 26) */
    METHOD_PIECEWISE,        /* definite-only: Abs/Sign/Heaviside/UnitStep/Min/Max/Piecewise */
    METHOD_SERIES,           /* definite-only: series term-by-term on [0,1] (R(x) Log[x]^k) */
    METHOD_KING,             /* definite-only: general King reflection x -> a+b-x */
    METHOD_GLASSER,          /* definite-only: Glasser's Master Theorem over the whole line */
    METHOD_FEYNMAN_PARAM,    /* definite-only: parameter/Frullani-log (Sum c x^e)/Log[x] on [0,1] */
    METHOD_WALLIS_SERIES,    /* definite-only: trig poly x E^(a Sin + b Cos) over k Pi/2 bounds */
    METHOD_INVALID
} IntegrateMethod;

/* Map a method-name string to its enum, or METHOD_INVALID if unrecognised. */
static IntegrateMethod method_from_string(const char* s) {
    if (strcmp(s, "Automatic")   == 0) return METHOD_AUTOMATIC;
    if (strcmp(s, "BronsteinRational") == 0) return METHOD_RATIONAL;
    if (strcmp(s, "DerivativeDivides") == 0) return METHOD_DERIVATIVE_DIVIDES;
    if (strcmp(s, "LinearRadicals") == 0) return METHOD_LINEAR_RADICALS;
    if (strcmp(s, "QuadraticRadicals") == 0) return METHOD_QUADRATIC_RADICALS;
    if (strcmp(s, "LinearRatioRadicals") == 0) return METHOD_LINEAR_RATIO_RADICALS;
    if (strcmp(s, "ChebychevAlgebraic") == 0) return METHOD_CHEBYCHEV;
    if (strcmp(s, "GeneralisedGoursat") == 0) return METHOD_GENERALISED_GOURSAT;
    if (strcmp(s, "GeneralisedGunther") == 0) return METHOD_GENERALISED_GUNTHER;
    if (strcmp(s, "LaurentPolynomialReduction") == 0) return METHOD_LAURENT_POLYNOMIAL_REDUCTION;
    if (strcmp(s, "Weierstrass") == 0) return METHOD_WEIERSTRASS;
    if (strcmp(s, "RischTranscendental") == 0) return METHOD_RISCH_TRANSCENDENTAL;
    if (strcmp(s, "CRCTable")    == 0) return METHOD_CRCTABLE;
    if (strcmp(s, "GRTable")     == 0) return METHOD_GRTABLE;
    if (strcmp(s, "PolyLogLadder") == 0) return METHOD_POLYLOG_LADDER;
    if (strcmp(s, "Holonomic") == 0) return METHOD_HOLONOMIC;
    if (strcmp(s, "BesselHypergeometric") == 0) return METHOD_BESSEL_HYPERGEOMETRIC;
    if (strcmp(s, "ParallelMixedTower") == 0) return METHOD_PARALLEL_MIXED_TOWER;
    if (strcmp(s, "ParallelMixedSpecial") == 0) return METHOD_PARALLEL_MIXED_SPECIAL;
    if (strcmp(s, "Trager") == 0) return METHOD_TRAGER;
    if (strcmp(s, "TragerKauers") == 0) return METHOD_TRAGER_KAUERS;
    if (strcmp(s, "Groebner") == 0) return METHOD_GROEBNER;
    if (strcmp(s, "Bronstein") == 0) return METHOD_BRONSTEIN;
    if (strcmp(s, "Bertrand") == 0) return METHOD_BERTRAND;
    if (strcmp(s, "Undefined")   == 0) return METHOD_UNDEFINED;
    if (strcmp(s, "NewtonLeibniz") == 0) return METHOD_NEWTON_LEIBNIZ;
    if (strcmp(s, "LineIntegral") == 0) return METHOD_LINE_INTEGRAL;
    if (strcmp(s, "Residue") == 0 || strcmp(s, "ContourResidue") == 0)
        return METHOD_RESIDUE;
    if (strcmp(s, "DiffUnderInt") == 0 ||
        strcmp(s, "DifferentiationUnderIntegral") == 0)
        return METHOD_DIFF_UNDER_INT;
    if (strcmp(s, "Symmetry") == 0) return METHOD_SYMMETRY;
    if (strcmp(s, "Beta") == 0) return METHOD_BETA;
    if (strcmp(s, "TrigPower") == 0) return METHOD_TRIG_POWER;
    if (strcmp(s, "SinPowerMonomial") == 0) return METHOD_SINPOW_MONO;
    if (strcmp(s, "OscillatoryPower") == 0) return METHOD_OSC_POWER;
    if (strcmp(s, "RationalLog") == 0) return METHOD_RATIONAL_LOG;
    if (strcmp(s, "RamanujanMasterTheorem") == 0 || strcmp(s, "Mellin") == 0)
        return METHOD_RAMANUJAN;
    if (strcmp(s, "IntegralRepresentation") == 0) return METHOD_INTEGRAL_REP;
    if (strcmp(s, "MeijerConvolution") == 0) return METHOD_MEIJER_CONV;
    if (strcmp(s, "Roach") == 0) return METHOD_ROACH;
    if (strcmp(s, "Piecewise") == 0) return METHOD_PIECEWISE;
    if (strcmp(s, "SeriesExpansion") == 0 || strcmp(s, "SeriesTermByTerm") == 0)
        return METHOD_SERIES;
    if (strcmp(s, "King") == 0 || strcmp(s, "Reflection") == 0) return METHOD_KING;
    if (strcmp(s, "Glasser") == 0 || strcmp(s, "GlasserMasterTheorem") == 0) return METHOD_GLASSER;
    if (strcmp(s, "FeynmanParameter") == 0) return METHOD_FEYNMAN_PARAM;
    if (strcmp(s, "WallisSeries") == 0) return METHOD_WALLIS_SERIES;
    return METHOD_INVALID;
}

/* Parse the `Method -> ...` option.  The RHS may be:
 *   - the symbol `Automatic` or a bare method-name string;
 *   - a list `{"<method>", subopt -> val, ...}` carrying method sub-options
 *     (mirrors the FactorInteger list-form in src/facint.c:1173).  The only
 *     recognised sub-option is `"Substitution" -> u`, valid only for
 *     "DerivativeDivides": on success `*out_sub` is set to an owned copy of `u`
 *     (the caller must free it).
 * `*out_sub` is always initialised (to NULL) before any other work. */
/* The rational integrator's sub-options of the last parsed
 * Method -> {"BronsteinRational", "Hermite" -> ..., ...} (see intrat.h). */
static IntratMethodOptions g_rational_method_opts;
/* Set by parse_method_option when the METHOD_INVALID it returns is a method
 * sub-option whose own message (Integrate::bdmtdopt) has been emitted, so
 * the caller does not add the generic Integrate::method. */
static bool g_method_subopt_reported = false;

static IntegrateMethod parse_method_option(Expr* opt, Expr** out_sub) {
    *out_sub = NULL;
    g_method_subopt_reported = false;
    g_trager_algebraic_part_parsed = NULL;
    intrat_method_options_default(&g_rational_method_opts);
    if (opt->type != EXPR_FUNCTION) return METHOD_INVALID;
    if (opt->data.function.head->type != EXPR_SYMBOL) return METHOD_INVALID;
    const char* hd = opt->data.function.head->data.symbol.name;
    if ((hd != SYM_Rule && hd != SYM_RuleDelayed) ||
        opt->data.function.arg_count != 2) return METHOD_INVALID;
    Expr* lhs = opt->data.function.args[0];
    Expr* rhs = opt->data.function.args[1];
    if (lhs->type != EXPR_SYMBOL || lhs->data.symbol.name != SYM_Method)
        return METHOD_INVALID;

    /* Accept either a string ("Automatic") or the symbol Automatic. */
    if (rhs->type == EXPR_SYMBOL && rhs->data.symbol.name == SYM_Automatic)
        return METHOD_AUTOMATIC;

    /* List form: {"<method>", subopt -> val, ...}. */
    if (rhs->type == EXPR_FUNCTION &&
        rhs->data.function.head->type == EXPR_SYMBOL &&
        rhs->data.function.head->data.symbol.name == SYM_List &&
        rhs->data.function.arg_count >= 1) {
        Expr* mname = rhs->data.function.args[0];
        if (mname->type != EXPR_STRING) return METHOD_INVALID;
        IntegrateMethod m = method_from_string(mname->data.string);
        if (m == METHOD_INVALID) return METHOD_INVALID;
        for (size_t i = 1; i < rhs->data.function.arg_count; i++) {
            Expr* so = rhs->data.function.args[i];
            if (so->type != EXPR_FUNCTION ||
                so->data.function.head->type != EXPR_SYMBOL) goto bad_subopt;
            const char* sh = so->data.function.head->data.symbol.name;
            if ((sh != SYM_Rule && sh != SYM_RuleDelayed) ||
                so->data.function.arg_count != 2) goto bad_subopt;
            Expr* skey = so->data.function.args[0];
            Expr* sval = so->data.function.args[1];
            if (m == METHOD_RATIONAL) {
                int sr = intrat_method_suboption(so, &g_rational_method_opts);
                if (sr > 0) continue;
                /* a sub-option of ours with an invalid value: the rational
                 * integrator has already said which values it accepts */
                if (sr < 0) {
                    if (*out_sub) { expr_free(*out_sub); *out_sub = NULL; }
                    g_method_subopt_reported = true;
                    return METHOD_INVALID;
                }
            }
            if (skey->type == EXPR_STRING &&
                strcmp(skey->data.string, "AlgebraicPart") == 0 &&
                (m == METHOD_TRAGER || m == METHOD_TRAGER_KAUERS)) {
                if (sval->type == EXPR_STRING &&
                    (strcmp(sval->data.string, "Trager") == 0 ||
                     strcmp(sval->data.string, "BronsteinLazy") == 0)) {
                    /* a static literal: the parsed value outlives the option */
                    g_trager_algebraic_part_parsed =
                        strcmp(sval->data.string, "Trager") == 0 ? "Trager" : "BronsteinLazy";
                    continue;
                }
                {
                    char* vs = expr_to_string_fullform(sval);
                    mth_message("Integrate", "bdmtdopt",
                        "Value %s of the Trager sub-option \"AlgebraicPart\" is not one of "
                        "\"Trager\", \"BronsteinLazy\".", vs ? vs : "?");
                    free(vs);
                }
                if (*out_sub) { expr_free(*out_sub); *out_sub = NULL; }
                g_method_subopt_reported = true;
                return METHOD_INVALID;
            }
            if (skey->type == EXPR_STRING &&
                strcmp(skey->data.string, "Substitution") == 0 &&
                m == METHOD_DERIVATIVE_DIVIDES) {
                if (*out_sub) expr_free(*out_sub);
                *out_sub = expr_copy(sval);
                continue;
            }
            goto bad_subopt;
        }
        return m;
    bad_subopt:
        if (*out_sub) { expr_free(*out_sub); *out_sub = NULL; }
        return METHOD_INVALID;
    }

    if (rhs->type != EXPR_STRING) return METHOD_INVALID;
    return method_from_string(rhs->data.string);
}

/* Parse a definite integral's trailing `Method -> "..."` option.  `*name` is set
 * to a borrowed method-name string to pass through to the inner indefinite
 * Integrate (NULL for Automatic and for the definite mechanisms NewtonLeibniz /
 * LineIntegral / Residue, which select the mechanism itself).  `*mech` is set to
 * the chosen definite mechanism so the dispatcher knows whether to engage the
 * residue method and/or fall through to Newton-Leibniz.  Returns false on a
 * malformed / unrecognised option. */
static bool definite_parse_method(Expr* opt, const char** name,
                                  IntegrateMethod* mech) {
    *name = NULL;
    *mech = METHOD_AUTOMATIC;
    if (opt->type != EXPR_FUNCTION || opt->data.function.arg_count != 2)
        return false;
    if (opt->data.function.head->type != EXPR_SYMBOL) return false;
    const char* hd = opt->data.function.head->data.symbol.name;
    if (hd != SYM_Rule && hd != SYM_RuleDelayed) return false;
    Expr* lhs = opt->data.function.args[0];
    Expr* rhs = opt->data.function.args[1];
    if (lhs->type != EXPR_SYMBOL || lhs->data.symbol.name != SYM_Method) return false;
    if (rhs->type == EXPR_SYMBOL && rhs->data.symbol.name == SYM_Automatic) return true;
    if (rhs->type != EXPR_STRING) return false;
    IntegrateMethod m = method_from_string(rhs->data.string);
    if (m == METHOD_INVALID) return false;
    *mech = m;
    /* NewtonLeibniz / LineIntegral / Residue / DiffUnderInt name the definite
     * mechanism itself; the actual mechanism is chosen from the spec type, so
     * they pass NULL through to the inner indefinite Integrate. */
    if (m == METHOD_AUTOMATIC || m == METHOD_NEWTON_LEIBNIZ ||
        m == METHOD_LINE_INTEGRAL || m == METHOD_RESIDUE ||
        m == METHOD_DIFF_UNDER_INT || m == METHOD_RAMANUJAN ||
        m == METHOD_SYMMETRY || m == METHOD_BETA ||
        m == METHOD_TRIG_POWER || m == METHOD_SINPOW_MONO ||
        m == METHOD_OSC_POWER || m == METHOD_RATIONAL_LOG ||
        m == METHOD_INTEGRAL_REP || m == METHOD_MEIJER_CONV ||
        m == METHOD_ROACH || m == METHOD_PIECEWISE ||
        m == METHOD_GRTABLE || m == METHOD_GLASSER ||
        m == METHOD_WALLIS_SERIES) return true;
    *name = rhs->data.string;   /* borrowed: valid while `res` is alive */
    return true;
}

/* True iff `opt` is a Rule/RuleDelayed whose LHS is the symbol `sym`. */

/* The default TimeConstraint for the Automatic cascade, in seconds.
 *
 * Chosen by measurement, not by taste. Profiling the cascade from the inside
 * (MATHILDA_INTEGRATE_PROFILE=1) over the integrands it fails to close shows
 * `try_derivdivides` is very nearly the whole cost -- 25.05 s of a 25.06 s
 * cascade on `Sqrt[Sin[x]]/(Sin[x]^2 + 1)`, against 0.003 s for the ten stages
 * ahead of it. Timing the stage on the integrands it DOES close bounds the price
 * of cutting it off: median 0.40 s, p90 1.72 s, and only one close in 45 runs
 * longer than 3 s -- and that one (an ArcCos/Log mixed radical) is closed by
 * ParallelMixedTower three stages later in 0.21 s. So 3 s costs no answers and
 * caps the cases that currently do not terminate. Override per call with
 * `TimeConstraint -> t`, or `Infinity` for the old unbounded behaviour. */
#define INTEGRATE_DEFAULT_TIME_CONSTRAINT 3.0

/* An option whose LHS is the named (non-interned) symbol, e.g. "TimeConstraint".
 * Mirrors is_rule_with_lhs in src/simp/simp_builtins.c, which is how the same
 * option is matched on Simplify / FullSimplify / Refine. */
static bool integrate_option_is(const Expr* opt, const char* name) {
    if (!opt || opt->type != EXPR_FUNCTION || opt->data.function.arg_count != 2)
        return false;
    const Expr* h = opt->data.function.head;
    if (!h || h->type != EXPR_SYMBOL) return false;
    if (h->data.symbol.name != SYM_Rule && h->data.symbol.name != SYM_RuleDelayed)
        return false;
    const Expr* lhs = opt->data.function.args[0];
    return lhs->type == EXPR_SYMBOL && strcmp(lhs->data.symbol.name, name) == 0;
}

/* TimeConstraint value -> seconds. Infinity (symbol or DirectedInfinity) and any
 * non-positive or unreadable value mean unbounded, matching
 * simp_parse_time_budget. A {t, ...} list takes its first element. */
static double integrate_parse_time_constraint(const Expr* e) {
    if (!e) return HUGE_VAL;
    if (e->type == EXPR_SYMBOL && e->data.symbol.name == SYM_Infinity)
        return HUGE_VAL;
    if (e->type == EXPR_FUNCTION && e->data.function.head
        && e->data.function.head->type == EXPR_SYMBOL) {
        const char* h = e->data.function.head->data.symbol.name;
        if (h == SYM_DirectedInfinity) return HUGE_VAL;
        if (h == SYM_List && e->data.function.arg_count >= 1)
            return integrate_parse_time_constraint(e->data.function.args[0]);
    }
    double v;
    if (common_machine_real_value((Expr*)e, &v) && v > 0.0) return v;
    return HUGE_VAL;
}

static bool option_lhs_is(Expr* opt, const char* sym) {
    if (opt->type != EXPR_FUNCTION || opt->data.function.arg_count != 2) return false;
    if (opt->data.function.head->type != EXPR_SYMBOL) return false;
    const char* hd = opt->data.function.head->data.symbol.name;
    if (hd != SYM_Rule && hd != SYM_RuleDelayed) return false;
    Expr* lhs = opt->data.function.args[0];
    return lhs->type == EXPR_SYMBOL && lhs->data.symbol.name == sym;
}

/* A trailing argument the option loops do not read (audit G26).  A rule
 * whose name is not an option of Integrate is Integrate::optx, as for every
 * builtin with options; any other non-option argument is Integrate::nonopt.
 * A Method rule with an unknown value stays Integrate::method (the caller).
 * Said once per input, keyed on the top-level evaluation too, so a repeated
 * input is told again.  The call stays unevaluated. */
static bool integrate_is_rule(const Expr* opt) {
    return opt && opt->type == EXPR_FUNCTION && opt->data.function.arg_count == 2 &&
           opt->data.function.head->type == EXPR_SYMBOL &&
           (opt->data.function.head->data.symbol.name == SYM_Rule ||
            opt->data.function.head->data.symbol.name == SYM_RuleDelayed);
}

static void integrate_bad_option_message(const Expr* res, const Expr* opt, size_t pos) {
    static uint64_t last_warned_hash = 0;
    uint64_t h = expr_hash((Expr*)res) ^ (eval_toplevel_id() * UINT64_C(0x9E3779B97F4A7C15));
    if (h == last_warned_hash) return;
    last_warned_hash = h;
    char* cs = expr_to_string((Expr*)res);
    if (integrate_is_rule(opt)) {
        const Expr* lhs = opt->data.function.args[0];
        char* ls = expr_to_string((Expr*)lhs);
        mth_message("Integrate", "optx", "Unknown option %s in %s.",
                    lhs->type == EXPR_STRING ? lhs->data.string : (ls ? ls : ""),
                    cs ? cs : "");
        free(ls);
    } else {
        char* os = expr_to_string((Expr*)opt);
        mth_message("Integrate", "nonopt",
                    "Options expected (instead of %s) beyond position %zu in %s. "
                    "An option must be a rule or a list of rules.",
                    os ? os : "", pos, cs ? cs : "");
        free(os);
    }
    free(cs);
}

/* Definite / iterated integration Integrate[f, {x,a,b}, {y,c,d}, ..., opts].
 * Reduces innermost-first (the last spec is the inner integral) so an inner
 * bound may depend on an outer variable.  Returns NULL (unevaluated) if any
 * stage cannot be evaluated. */
/* Definite stage: Log Gamma against a trigonometric polynomial of period 1
 * over [0, 1] (src/internal/KummerLogGamma.m), by the moments of Kummer's
 * Fourier series of Log Gamma: INT_0^1 LogGamma[x] Sin[2 Pi k x] dx =
 * (EulerGamma + Log[2 Pi k])/(2 Pi k), the Cos moment 1/(4 k), Raabe's
 * Log[2 Pi]/2 for the constant.  Loaded lazily; only the interval {x, 0, 1}
 * and an integrand carrying LogGamma or Gamma reach the package.  $Failed
 * or a surviving Integrate is a decline. */
static MthLazyLoad klg_load;   /* attempt state; see mathilda_lazy_due */
static bool klg_load_succeeded = false;

static Expr* try_kummer_loggamma(Expr* f, Expr* x, Expr* a, Expr* b) {
    if (!(a->type == EXPR_INTEGER && a->data.integer == 0)) return NULL;
    if (!(b->type == EXPR_INTEGER && b->data.integer == 1)) return NULL;
    if (!result_contains_head(f, "LogGamma") && !result_contains_head(f, "Gamma")) return NULL;
    if (mathilda_lazy_due(&klg_load)) {
        mth_msg_suppress_push();
        klg_load_succeeded = mathilda_lazy_load_module(&klg_load, "KummerLogGamma.m") != 0;
        mth_msg_suppress_pop();
        if (!klg_load_succeeded)
            mth_message("Integrate`KummerLogGamma", "nofile",
                "cannot locate src/internal/KummerLogGamma.m on disk.");
    }
    if (!klg_load_succeeded) return NULL;
    mth_msg_suppress_push();
    Expr* r = call_stage("KummerLogGamma`Run", f, x);
    mth_msg_suppress_pop();
    if (!r) return NULL;
    if ((r->type == EXPR_SYMBOL && r->data.symbol.name == SYM_DollarFailed) ||
        result_contains_head(r, "Integrate") ||
        result_contains_head(r, "KummerLogGamma`Run")) {
        expr_free(r);
        return NULL;
    }
    return r;
}

/* Definite stage: a trigonometric polynomial times E^, Cos, Sin, Cosh or
 * Sinh of a Sin[x] + b Cos[x], over an interval with endpoints at integer
 * multiples of Pi/2 (src/internal/WallisSeries.m): the integral
 * representations of BesselI/J and StruveL/H.  The kernel's power series is
 * integrated term by term (Wallis), the two parity halves summed as 1F2 by
 * their term ratio and reduced by FunctionExpand.  Exact by construction.
 *
 * The gate is structural and cheap: both endpoints k Pi/2 for an integer k,
 * and a kernel head whose argument carries Sin[x] or Cos[x].  Everything else
 * pays two tree walks. */
static MthLazyLoad wls_load;   /* attempt state; see mathilda_lazy_due */
static bool wls_load_succeeded = false;

/* e is k Pi/2 for an integer k: 0, Pi, n Pi, (n/2) Pi */
static bool wls_half_pi_multiple(const Expr* e) {
    if (e->type == EXPR_INTEGER) return e->data.integer == 0;
    if (e->type == EXPR_SYMBOL) return e->data.symbol.name == SYM_Pi;
    if (!head_is(e, SYM_Times) || e->data.function.arg_count != 2) return false;
    const Expr* c = e->data.function.args[0];
    const Expr* p = e->data.function.args[1];
    if (!(p->type == EXPR_SYMBOL && p->data.symbol.name == SYM_Pi)) return false;
    if (c->type == EXPR_INTEGER) return true;
    if (head_is(c, SYM_Rational) && c->data.function.arg_count == 2) {
        const Expr* d = c->data.function.args[1];
        return d->type == EXPR_INTEGER && d->data.integer == 2;
    }
    return false;
}

/* e contains Sin[x] or Cos[x] */
static bool wls_has_trig_of(const Expr* e, const Expr* x) {
    if (e->type != EXPR_FUNCTION) return false;
    if ((head_is(e, SYM_Sin) || head_is(e, SYM_Cos)) && e->data.function.arg_count == 1 &&
        expr_eq(e->data.function.args[0], x))
        return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (wls_has_trig_of(e->data.function.args[i], x)) return true;
    return false;
}

/* e contains E^u, Cos[u], Sin[u], Cosh[u] or Sinh[u] with u carrying Sin[x]
 * or Cos[x] */
static bool wls_has_kernel(const Expr* e, const Expr* x) {
    if (e->type != EXPR_FUNCTION) return false;
    size_t n = e->data.function.arg_count;
    const Expr* u = NULL;
    if (head_is(e, SYM_Power) && n == 2 && e->data.function.args[0]->type == EXPR_SYMBOL &&
        e->data.function.args[0]->data.symbol.name == SYM_E)
        u = e->data.function.args[1];
    else if (n == 1 && (head_is(e, SYM_Cos) || head_is(e, SYM_Sin) ||
                        head_is(e, SYM_Cosh) || head_is(e, SYM_Sinh)))
        u = e->data.function.args[0];
    if (u && wls_has_trig_of(u, x)) return true;
    for (size_t i = 0; i < n; i++)
        if (wls_has_kernel(e->data.function.args[i], x)) return true;
    return false;
}

static Expr* try_wallis_series(Expr* f, Expr* x, Expr* a, Expr* b) {
    if (!wls_half_pi_multiple(a) || !wls_half_pi_multiple(b)) return NULL;
    if (!wls_has_kernel(f, x)) return NULL;
    if (mathilda_lazy_due(&wls_load)) {
        mth_msg_suppress_push();
        wls_load_succeeded = mathilda_lazy_load_module(&wls_load, "WallisSeries.m") != 0;
        mth_msg_suppress_pop();
        if (!wls_load_succeeded)
            mth_message("Integrate`WallisSeries", "nofile",
                "cannot locate src/internal/WallisSeries.m on disk.");
    }
    if (!wls_load_succeeded) return NULL;
    Expr* call = expr_new_function(expr_new_symbol("WallisSeries`Run"),
        (Expr*[]){ expr_copy(f), expr_copy(x), expr_copy(a), expr_copy(b) }, 4);
    mth_msg_suppress_push();
    Expr* r = evaluate(call);
    mth_msg_suppress_pop();
    expr_free(call);
    if (!r) return NULL;
    if ((r->type == EXPR_SYMBOL && (r->data.symbol.name == SYM_DollarFailed ||
                                    r->data.symbol.name == SYM_Indeterminate ||
                                    r->data.symbol.name == SYM_ComplexInfinity)) ||
        result_has_singular_value(r) ||
        result_contains_head(r, "Integrate") ||
        result_contains_head(r, "WallisSeries`Run")) {
        expr_free(r);
        return NULL;
    }
    return r;
}

/* Definite stage: Meijer G convolution (src/internal/MeijerConvolution.m),
 * loaded lazily.  Half-line (0, Infinity) only; any atom result (the package's
 * $Failed) or a surviving Integrate is a decline. */
static MthLazyLoad mcv_load;   /* attempt state; see mathilda_lazy_due */
static bool mcv_load_succeeded = false;

/* The divergence protocol (integrate_converge.h): a closed-form stage that has
 * PROVED the integral divergent records it and declines; right after such a
 * stage the cascade takes the record for this very problem, emits
 * Integrate::idiv and stops, so no later method grinds on a divergent integral
 * (or returns an analytic continuation for it).  Not under PrincipalValue,
 * where a divergent ordinary integral may still have a principal value. */
#define DEFINITE_STOP_IF_DIVERGENT()                                            \
    do {                                                                        \
        if (!r && !principal_value &&                                           \
            integrate_conv_take_divergence(cur, x, a, b, assumptions)) {        \
            integrate_emit_idiv(cur, a, b);                                     \
            expr_free(cur);                                                     \
            expr_free(range_as);  /* the step's outer-range assumptions */      \
            return NULL;                                                        \
        }                                                                       \
    } while (0)

static Expr* try_meijer_convolution(Expr* f, Expr* x, Expr* a, Expr* b, Expr* assumptions) {
    if (!(a->type == EXPR_INTEGER && a->data.integer == 0)) return NULL;
    if (!(b->type == EXPR_SYMBOL && b->data.symbol.name == SYM_Infinity)) return NULL;
    if (mathilda_lazy_due(&mcv_load)) {
        mth_msg_suppress_push();
        mcv_load_succeeded = mathilda_lazy_load_module(&mcv_load, "MeijerConvolution.m") != 0;
        mth_msg_suppress_pop();
        if (!mcv_load_succeeded)
            mth_message("Integrate`MeijerConvolution", "nofile",
                "cannot locate src/internal/MeijerConvolution.m on disk.");
    }
    if (!mcv_load_succeeded) return NULL;
    Expr* call = expr_new_function(expr_new_symbol("MeijerConvolution`Run"),
        (Expr*[]){ expr_copy(f), expr_copy(x),
                   assumptions ? expr_copy(assumptions) : expr_new_symbol(SYM_True) }, 3);
    mth_msg_suppress_push();
    Expr* r = evaluate(call);
    mth_msg_suppress_pop();
    expr_free(call);
    if (!r) return NULL;
    /* An atomic answer is a value (0, Pi, Catalan, ...) unless it is the
     * stage's $Failed: the MeijerG it builds can evaluate all the way to a
     * number (the J1(x) Y1(3x) integral is exactly 0). */
    if ((r->type == EXPR_SYMBOL && (r->data.symbol.name == SYM_DollarFailed ||
                                    r->data.symbol.name == SYM_Indeterminate ||
                                    r->data.symbol.name == SYM_ComplexInfinity)) ||
        result_has_singular_value(r) ||
        result_contains_head(r, "Integrate") ||
        result_contains_head(r, "MeijerConvolution`Run") ||
        result_contains_head(r, "Throw")) {
        expr_free(r);
        return NULL;
    }
    return r;
}

/* Definite stage: Roach's Meijer G algorithm (src/internal/RoachIntegrate.m),
 * loaded lazily like MeijerConvolution. Any real interval. A $Failed or
 * a surviving Integrate is a decline. */
#define ROACH_CASCADE_BUDGET_SECONDS 10
static MthLazyLoad roach_load;   /* attempt state; see mathilda_lazy_due */
static bool roach_load_succeeded = false;

/* budget > 0: the call runs under TimeConstrained[..., budget] (the automatic
 * cascade); 0: unbounded (the pinned method).  pv: the Cauchy principal value
 * (Roach`RunPV: a pole kernel 1/(1 - c x^q) is the Hilbert-kernel G function,
 * and the answer is checked by a symmetric-excision quadrature). */
static Expr* try_roach(Expr* f, Expr* x, Expr* a, Expr* b, Expr* assumptions, int budget,
                       bool pv, bool early) {
    if (mathilda_lazy_due(&roach_load)) {
        mth_msg_suppress_push();
        roach_load_succeeded = mathilda_lazy_load_module(&roach_load, "RoachIntegrate.m") != 0;
        mth_msg_suppress_pop();
        if (!roach_load_succeeded)
            mth_message("Integrate`Roach", "nofile",
                "cannot locate src/internal/RoachIntegrate.m on disk.");
    }
    if (!roach_load_succeeded) return NULL;
    Expr* call = expr_new_function(expr_new_symbol(pv ? "Roach`RunPV" :
                                                   early ? "Roach`RunEarly" : "Roach`Run"),
        (Expr*[]){ expr_copy(f), expr_copy(x), expr_copy(a), expr_copy(b),
                   assumptions ? expr_copy(assumptions) : expr_new_symbol(SYM_True) }, 5);
    if (budget > 0)
        call = expr_new_function(expr_new_symbol(SYM_CPUTimeConstrained), (Expr*[]){
            call, expr_new_integer(budget), expr_new_symbol(SYM_DollarFailed) }, 3);
    unsigned long fired0 = mth_msg_fired_count();
    mth_msg_suppress_push();
    Expr* r = evaluate(call);
    mth_msg_suppress_pop();
    mth_msg_fired_restore(fired0);
    expr_free(call);
    if (!r) return NULL;
    if ((r->type == EXPR_SYMBOL && (r->data.symbol.name == SYM_DollarFailed ||
                                    r->data.symbol.name == SYM_Indeterminate ||
                                    r->data.symbol.name == SYM_ComplexInfinity)) ||
        result_has_singular_value(r) ||
        result_contains_head(r, "Integrate") ||
        result_contains_head(r, "Roach`Run") ||
        result_contains_head(r, "Roach`RunPV") ||
        result_contains_head(r, "Roach`RunEarly") ||
        result_contains_head(r, "Throw")) {
        expr_free(r);
        return NULL;
    }
    /* In the automatic cascade, an answer conditioned on more than the
     * assumptions is a decline. Roach`Run returns a bare value when the PBM
     * 2.24.1 conditions follow from the assumptions; a ConditionalExpression
     * means they do not. Those conditions are sufficient, not necessary, so
     * the condition can cut away part of the assumed region on which the
     * integral is perfectly finite: x^n E^(-mu x)/(beta + x) came back
     * conditioned on n < 1 under n >= 0, undefined at n = 4. The pinned
     * Method -> "Roach" still returns it. */
    if (budget > 0 && r->type == EXPR_FUNCTION &&
        r->data.function.head->type == EXPR_SYMBOL &&
        r->data.function.head->data.symbol.name == SYM_ConditionalExpression) {
        expr_free(r);
        return NULL;
    }
    return r;
}

/* Indefinite stage: an antiderivative by Adamchik and Marichev's formula
 * (ISSAC '90 eq. 26) -- int_0^x t^s G(c t^q) dt as one Meijer G function,
 * reduced by FunctionExpand (src/internal/RoachIntegrate.m,
 * Roach`RunIndefinite). The .m side declines anything it leaves as MeijerG
 * and checks every answer by differentiating it. Loaded with try_roach.
 * budget > 0 caps it under TimeConstrained (the automatic cascade). */
#define ROACH_INDEFINITE_BUDGET_SECONDS 5
/* An antiderivative's additive constant is arbitrary, and the Meijer-G route
 * leaves one when its G function reduces through Erfc = 1 - Erf: Integrate[
 * E^(-1/Log[x])/(x Log[x]^(3/2)), x] came back as -Sqrt[Pi] (-1 + Erf[..]),
 * where the reference gives -Sqrt[Pi] Erf[..] (Knowles' Erf family).  The
 * x-free terms of a top-level sum, or of the one sum factor of a product
 * whose other factors are x-free, are dropped; any other shape is kept.
 * Takes ownership of r. */
static Expr* roach_drop_additive_constant(Expr* r, const Expr* x) {
    Expr* sum = NULL;
    if (head_is(r, SYM_Plus)) sum = r;
    else if (head_is(r, SYM_Times)) {
        for (size_t i = 0; i < r->data.function.arg_count; i++) {
            Expr* a = r->data.function.args[i];
            if (!depends_on_var(a, (Expr*)x)) continue;
            if (sum || !head_is(a, SYM_Plus)) return r;   /* not c * (sum) */
            sum = a;
        }
    }
    if (!sum) return r;
    size_t n = sum->data.function.arg_count, keep = 0;
    for (size_t i = 0; i < n; i++)
        if (depends_on_var(sum->data.function.args[i], (Expr*)x)) keep++;
    if (keep == 0 || keep == n) return r;
    Expr** terms = malloc(keep * sizeof(Expr*));
    size_t k = 0;
    for (size_t i = 0; i < n; i++)
        if (depends_on_var(sum->data.function.args[i], (Expr*)x))
            terms[k++] = expr_copy(sum->data.function.args[i]);
    Expr* nsum = expr_new_function(expr_new_symbol(SYM_Plus), terms, keep);
    free(terms);
    Expr* out;
    if (sum == r) out = nsum;
    else {
        size_t m = r->data.function.arg_count;
        Expr** fs = malloc(m * sizeof(Expr*));
        for (size_t i = 0; i < m; i++)
            fs[i] = r->data.function.args[i] == sum ? nsum : expr_copy(r->data.function.args[i]);
        out = expr_new_function(expr_new_symbol(SYM_Times), fs, m);
        free(fs);
    }
    Expr* ev = evaluate(out);   /* evaluate BORROWS out */
    expr_free(out);
    if (!ev) return r;
    expr_free(r);
    return ev;
}

static Expr* try_roach_indefinite(Expr* f, Expr* x, int budget) {
    if (mathilda_lazy_due(&roach_load)) {
        mth_msg_suppress_push();
        roach_load_succeeded = mathilda_lazy_load_module(&roach_load, "RoachIntegrate.m") != 0;
        mth_msg_suppress_pop();
        if (!roach_load_succeeded)
            mth_message("Integrate`Roach", "nofile",
                "cannot locate src/internal/RoachIntegrate.m on disk.");
    }
    if (!roach_load_succeeded) return NULL;
    /* Under g_integrate_no_hypergeometric (a Formula-algorithm probe) the .m
     * side declines a pFq answer before finishing it: FunctionExpand of that
     * pFq is the probe's own question (Erfi[Sqrt[t]]/t integrates to the
     * 2F2 whose FunctionExpand asked for it), a 12 s circle per call. */
    Expr* call = expr_new_function(expr_new_symbol("Roach`RunIndefinite"),
        (Expr*[]){ expr_copy(f), expr_copy(x), expr_new_symbol(SYM_True),
                   expr_new_symbol(g_integrate_no_hypergeometric ? "True" : "False") }, 4);
    if (budget > 0)
        call = expr_new_function(expr_new_symbol(SYM_CPUTimeConstrained), (Expr*[]){
            call, expr_new_integer(budget), expr_new_symbol(SYM_DollarFailed) }, 3);
    unsigned long fired0 = mth_msg_fired_count();
    mth_msg_suppress_push();
    Expr* r = evaluate(call);
    mth_msg_suppress_pop();
    mth_msg_fired_restore(fired0);
    expr_free(call);
    if (!r) return NULL;
    if ((r->type == EXPR_SYMBOL && (r->data.symbol.name == SYM_DollarFailed ||
                                    r->data.symbol.name == SYM_Indeterminate ||
                                    r->data.symbol.name == SYM_ComplexInfinity)) ||
        result_has_singular_value(r) ||
        result_contains_head(r, "Integrate") ||
        result_contains_head(r, "Roach`RunIndefinite") ||
        result_contains_head(r, "MeijerG") ||
        result_contains_head(r, "Throw")) {
        expr_free(r);
        return NULL;
    }
    return roach_drop_additive_constant(r, x);
}

/* ---- Pythagorean pre-pass for definite integrands ------------------------
 *
 * a Cos[v]^2 + a Sin[v]^2 and 1/(r^2 Cos[t]^2 + r^2 Sin[t]^2) are constants /
 * simple powers in disguise.  The symbolic coefficient hides the identity from
 * the trig stages, and the interval stages then grind on a periodic integrand
 * that is not what it seems.  The cure is the cheap one: let Simplify see the
 * integrand first.
 *
 * Gate (structural, one tree walk, no allocation): a Plus node one of whose
 * terms carries Sin[u(x)]^even and another Cos[u(x)]^even, i.e. the only shape
 * where sin^2 + cos^2 can cancel.  Every other integrand -- the overwhelmingly
 * common case -- pays that walk and nothing else.  The Simplify result is
 * adopted only when it is strictly smaller, so the pre-pass can never make an
 * integrand worse. */

/* True iff `t` (a term) holds Sin/Cos[u]^k, k an even integer >= 2, u free of
 * nothing in particular but containing x; sets *sin_or_cos to 1 (Sin) / 2 (Cos). */
static int int_pyth_term_kind(const Expr* t, const Expr* x) {
    if (t->type != EXPR_FUNCTION) return 0;
    if (head_is(t, SYM_Power) && t->data.function.arg_count == 2) {
        const Expr* b = t->data.function.args[0];
        const Expr* e = t->data.function.args[1];
        if (e->type == EXPR_INTEGER && e->data.integer >= 2 && e->data.integer % 2 == 0 &&
            b->type == EXPR_FUNCTION && b->data.function.arg_count == 1 &&
            (head_is(b, SYM_Sin) || head_is(b, SYM_Cos)) &&
            depends_on_var(b->data.function.args[0], x))
            return head_is(b, SYM_Sin) ? 1 : 2;
        return 0;
    }
    int k = 0;
    for (size_t i = 0; i < t->data.function.arg_count; i++)
        k |= int_pyth_term_kind(t->data.function.args[i], x);
    return k;
}

static bool int_pyth_gate(const Expr* e, const Expr* x) {
    if (e->type != EXPR_FUNCTION) return false;
    if (head_is(e, SYM_Plus)) {
        int k = 0;
        for (size_t i = 0; i < e->data.function.arg_count; i++)
            k |= int_pyth_term_kind(e->data.function.args[i], x);
        if (k == 3) return true;
    }
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (int_pyth_gate(e->data.function.args[i], x)) return true;
    return false;
}

/* Takes ownership of cur; returns cur, or its strictly smaller simplification. */
static Expr* integrate_pythagorean_prepass(Expr* cur, const Expr* x) {
    if (!int_pyth_gate(cur, x)) return cur;
    Expr* s = eval_and_free(expr_new_function(expr_new_symbol(SYM_Simplify),
                                              (Expr*[]){ expr_copy(cur) }, 1));
    if (s && !result_contains_head(s, "Integrate") &&
        leaf_count_internal(s, true) < leaf_count_internal(cur, true)) {
        expr_free(cur);
        return s;
    }
    if (s) expr_free(s);
    return cur;
}

/* ---- Outer-range assumptions of an iterated integral (issue #231) --------
 *
 * Integrate[f, {x, a, b}, {y, c, d}] integrates y first, then x.  While y is
 * integrated, x is a parameter that is known to range over [a, b]; without
 * that fact a stage that must decide a sign (Abs[x + y] on y in [0, 1]) or a
 * convergence condition (E^(-x y) on y in [0, Infinity)) declines, and the
 * whole iterated integral stays unevaluated -- although it closes when the
 * user restates the range as an Assumptions option.  The cascade therefore
 * integrates the k-th spec under the user's assumptions conjoined with one
 * range fact for every outer spec 1..k-1:
 *
 *   both limits finite    a < x < b when a < b is provable, b < x < a when
 *                         b < a is, Min[a, b] <= x <= Max[a, b] otherwise
 *   one limit infinite    x > finite limit,  or x < finite limit
 *   both limits infinite  Element[x, Reals]
 *
 * The facts are strict where the order is known: the endpoints are a null set
 * of the outer integral, and the inner integral may hold only off them
 * (E^(-x y) over y in [0, Infinity) converges for x > 0, not at x = 0).
 * An empty range {x, a, a} adds nothing (the fold makes it 0).
 *
 * A fact is added only for a real-axis spec whose finite limits are provably
 * real (under the user's assumptions and the outer facts already gathered,
 * so a limit depending on an outer variable is judged in its range); a
 * complex or line spec, or a limit not known to be real, adds nothing.  An
 * outer variable that a more inner spec rebinds is shadowed and skipped.
 * The facts are scoped to the step: they never reach the final Refine of the
 * folded result, which is still gated on the user's own option. */

static bool ira_is_pos_inf(const Expr* e) {
    if (e->type == EXPR_SYMBOL) return e->data.symbol.name == SYM_Infinity;
    return head_is(e, SYM_DirectedInfinity) && e->data.function.arg_count == 1 &&
           e->data.function.args[0]->type == EXPR_INTEGER &&
           e->data.function.args[0]->data.integer == 1;
}

static bool ira_is_neg_inf(const Expr* e) {
    if (head_is(e, SYM_DirectedInfinity) && e->data.function.arg_count == 1 &&
        e->data.function.args[0]->type == EXPR_INTEGER &&
        e->data.function.args[0]->data.integer == -1) return true;
    return head_is(e, SYM_Times) && e->data.function.arg_count == 2 &&
           e->data.function.args[0]->type == EXPR_INTEGER &&
           e->data.function.args[0]->data.integer == -1 &&
           ira_is_pos_inf(e->data.function.args[1]);
}

/* The conjunction of the user's assumptions and the facts gathered so far
 * (owned; True when there are none). */
static Expr* ira_context(const Expr* user, Expr** facts, size_t nf) {
    size_t n = (user ? 1 : 0) + nf;
    if (n == 0) return expr_new_symbol(SYM_True);
    Expr** a = malloc(n * sizeof(Expr*));
    size_t i = 0;
    if (user) a[i++] = expr_copy((Expr*)user);
    for (size_t j = 0; j < nf; j++) a[i++] = expr_copy(facts[j]);
    Expr* out = (n == 1) ? a[0] : expr_new_function(expr_new_symbol(SYM_And), a, n);
    free(a);
    return out;
}

/* Refine[q, ctx] === True.  Takes ownership of q. */
static bool ira_proves(Expr* q, const Expr* ctx) {
    Expr* r = eval_and_free(expr_new_function(expr_new_symbol(SYM_Refine),
                  (Expr*[]){ q, expr_copy((Expr*)ctx) }, 2));
    bool ok = r && r->type == EXPR_SYMBOL && r->data.symbol.name == SYM_True;
    if (r) expr_free(r);
    return ok;
}

static bool ira_is_real(const Expr* lim, const Expr* ctx) {
    if (lim->type == EXPR_INTEGER || lim->type == EXPR_BIGINT || lim->type == EXPR_REAL)
        return true;
    if (head_is(lim, SYM_Rational)) return true;
    return ira_proves(expr_new_function(expr_new_symbol(SYM_Element),
                          (Expr*[]){ expr_copy((Expr*)lim), expr_new_symbol(SYM_Reals) }, 2),
                      ctx);
}

/* Inequality[lo, rel, x, rel, hi] */
static Expr* ira_ineq(const Expr* lo, const char* rel, const Expr* x, const Expr* hi) {
    return expr_new_function(expr_new_symbol(SYM_Inequality), (Expr*[]){
        expr_copy((Expr*)lo), expr_new_symbol(rel), expr_copy((Expr*)x),
        expr_new_symbol(rel), expr_copy((Expr*)hi) }, 5);
}

static Expr* ira_rel(const char* rel, const Expr* x, const Expr* c) {
    return expr_new_function(expr_new_symbol(rel),
                             (Expr*[]){ expr_copy((Expr*)x), expr_copy((Expr*)c) }, 2);
}

/* The range fact for one real spec {x, a, b}, or NULL when none is sound. */
static Expr* ira_range_fact(const Expr* x, const Expr* a, const Expr* b, const Expr* ctx) {
    bool ap = ira_is_pos_inf(a), an = ira_is_neg_inf(a);
    bool bp = ira_is_pos_inf(b), bn = ira_is_neg_inf(b);
    bool a_inf = ap || an, b_inf = bp || bn;
    if (a_inf && b_inf) {
        if (ap == bp) return NULL;                       /* empty: {x, Inf, Inf} */
        return expr_new_function(expr_new_symbol(SYM_Element),
                   (Expr*[]){ expr_copy((Expr*)x), expr_new_symbol(SYM_Reals) }, 2);
    }
    if (a_inf || b_inf) {
        const Expr* fin = a_inf ? b : a;
        if (!ira_is_real(fin, ctx)) return NULL;
        bool up = ap || bp;                              /* the open end is +Infinity */
        return ira_rel(up ? SYM_Greater : SYM_Less, x, fin);
    }
    if (expr_eq((Expr*)a, (Expr*)b)) return NULL;        /* empty: the fold gives 0 */
    if (!ira_is_real(a, ctx) || !ira_is_real(b, ctx)) return NULL;
    if (ira_proves(ira_rel(SYM_Less, a, b), ctx)) return ira_ineq(a, SYM_Less, x, b);
    if (ira_proves(ira_rel(SYM_Less, b, a), ctx)) return ira_ineq(b, SYM_Less, x, a);
    Expr* lo = expr_new_function(expr_new_symbol(SYM_Min),
                   (Expr*[]){ expr_copy((Expr*)a), expr_copy((Expr*)b) }, 2);
    Expr* hi = expr_new_function(expr_new_symbol(SYM_Max),
                   (Expr*[]){ expr_copy((Expr*)a), expr_copy((Expr*)b) }, 2);
    Expr* out = ira_ineq(lo, SYM_LessEqual, x, hi);
    expr_free(lo);
    expr_free(hi);
    return out;
}

/* ---- the integrand on its real range (issue #280) --------------------------
 *
 * Over a real range the variable is real, so Re[x] is x, Im[x] is 0,
 * Conjugate[x] is x, and Abs / Arg / Sign of an expression in x resolve where
 * its sign is known on the range.  No stage reads those heads that way:
 * Integrate[E^(2 Re[y]), {y, 0, 5}] stayed unevaluated (the indefinite cascade
 * rightly declines E^(2 Re[y]) for a complex y).  So an integrand carrying one
 * of them over x is refined under the range fact of its own spec (and the
 * assumptions), which holds on the whole range but its endpoints -- a null
 * set, so the integral is unchanged.  Returns the refined integrand (owned)
 * or NULL when there is nothing to refine or Refine leaves it as it is. */
static bool irr_has_real_part_head(const Expr* e, const Expr* x) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    if ((head_is(e, SYM_Re) || head_is(e, SYM_Im) || head_is(e, SYM_Conjugate) ||
         head_is(e, SYM_Arg) || head_is(e, SYM_Abs) || head_is(e, SYM_Sign)) &&
        e->data.function.arg_count == 1 && pmt_depends(e->data.function.args[0], x))
        return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (irr_has_real_part_head(e->data.function.args[i], x)) return true;
    return false;
}

static Expr* integrate_real_range_refine(const Expr* f, const Expr* x, const Expr* a,
                                         const Expr* b, const Expr* assumptions) {
    if (x->type != EXPR_SYMBOL || !irr_has_real_part_head(f, x)) return NULL;
    Expr* ctx = ira_context(assumptions, NULL, 0);
    Expr* fact = ira_range_fact(x, a, b, ctx);
    if (!fact) { expr_free(ctx); return NULL; }
    Expr* as = (ctx->type == EXPR_SYMBOL && ctx->data.symbol.name == SYM_True)
             ? fact
             : expr_new_function(expr_new_symbol(SYM_And), (Expr*[]){ ctx, fact }, 2);
    if (as == fact) expr_free(ctx);
    Expr* r = eval_and_free(expr_new_function(expr_new_symbol(SYM_Refine),
                  (Expr*[]){ expr_copy((Expr*)f), as }, 2));
    if (!r || expr_eq(r, (Expr*)f)) { if (r) expr_free(r); return NULL; }
    return r;
}

/* The assumptions under which spec k (1-based) of res is integrated: the user's
 * option conjoined with the range facts of specs 1..k-1.  Owned, or NULL when
 * no fact applies (the caller then uses the user's option unchanged). */
static Expr* integrate_outer_range_assumptions(const Expr* res, size_t k, const Expr* user) {
    if (k < 2) return NULL;
    Expr** facts = malloc((k - 1) * sizeof(Expr*));
    size_t nf = 0;
    for (size_t j = 1; j < k; j++) {
        const Expr* sp = res->data.function.args[j];
        if (!head_is(sp, SYM_List) || sp->data.function.arg_count != 3 ||
            integrate_line_spec_is_complex(sp)) continue;
        const Expr* x = sp->data.function.args[0];
        if (x->type != EXPR_SYMBOL && x->type != EXPR_FUNCTION) continue;
        bool shadowed = false;                          /* rebound further in */
        for (size_t i = j + 1; i <= k && !shadowed; i++) {
            const Expr* si = res->data.function.args[i];
            if (head_is(si, SYM_List) && si->data.function.arg_count >= 1 &&
                expr_eq((Expr*)si->data.function.args[0], (Expr*)x)) shadowed = true;
        }
        if (shadowed) continue;
        Expr* ctx = ira_context(user, facts, nf);
        Expr* fact = ira_range_fact(x, sp->data.function.args[1], sp->data.function.args[2], ctx);
        expr_free(ctx);
        if (fact) facts[nf++] = fact;
    }
    Expr* out = nf ? ira_context(user, facts, nf) : NULL;
    for (size_t j = 0; j < nf; j++) expr_free(facts[j]);
    free(facts);
    return out;
}

/* ---- the messages of the definite cascade ----------------------------------
 *
 * The cascade tries one stage after another, and most of them only probe: a
 * residue classification, a limit at an infinite end, a sub-integral that
 * may diverge.  Their warnings (Power::infy, Infinity::indet, Greater::nord, a
 * sub-range's Integrate::idiv) are noise when another stage answers, and
 * printing them is a wrong answer under Check[]: Check[Integrate[Sech[x]^2,
 * {x, -Infinity, Infinity}], "FAILED"] was "FAILED" beside the correct 2.
 * So integrate_definite holds every message of the call (mth_msg_hold_begin)
 * and replays at its end:
 *   - on an answer: the messages of the stage that answered (DEF_MARK marks
 *     where each stage begins; the declined stages' are dropped per spec),
 *     less any Integrate::idiv, which a value contradicts;
 *   - on a decline: the cascade's own Integrate::* diagnostics (idiv, ...),
 *     each distinct text once; a failed probe's arithmetic noise is dropped.
 * A Quiet or Check inside the call sees its messages as before (message.h). */
#define DEF_MARK() do { if (!r) stage_start = mth_msg_hold_count(); } while (0)

static Expr* integrate_definite_body(Expr* res);

static bool def_msg_is(const char* head, const char* tag, const char* h, const char* t) {
    return head && tag && strcmp(head, h) == 0 && (!t || strcmp(tag, t) == 0);
}

/* The kept messages of an answered call: all but Integrate::idiv. */
static int def_keep_answered(const char* head, const char* tag, const char* text, void* ctx) {
    (void)text; (void)ctx;
    return !def_msg_is(head, tag, "Integrate", "idiv");
}

/* The kept messages of a declined call: Integrate::*, one per distinct
 * tag and text (ctx: the "tag:text" keys kept so far). */
typedef struct { char** seen; size_t n, cap; } DefSeen;
static int def_keep_declined(const char* head, const char* tag, const char* text, void* ctx) {
    if (!def_msg_is(head, tag, "Integrate", NULL)) return 0;
    DefSeen* S = (DefSeen*)ctx;
    size_t tl = strlen(tag), xl = text ? strlen(text) : 0;
    for (size_t i = 0; i < S->n; i++) {
        const char* k = S->seen[i];
        if (strncmp(k, tag, tl) == 0 && k[tl] == ':' &&
            strcmp(k + tl + 1, text ? text : "") == 0) return 0;
    }
    char* key = malloc(tl + xl + 2);
    if (!key) return 1;
    memcpy(key, tag, tl);
    key[tl] = ':';
    memcpy(key + tl + 1, text ? text : "", xl + 1);
    if (S->n == S->cap) {
        size_t nc = S->cap ? 2 * S->cap : 8;
        char** g = realloc(S->seen, nc * sizeof(char*));
        if (!g) { free(key); return 1; }
        S->seen = g;
        S->cap = nc;
    }
    S->seen[S->n++] = key;
    return 1;
}

/* ---- assumptions on a bound variable ----------------------------------------
 *
 * The variable of integration is bound: in Integrate[Abs[x], {x, -1, 1},
 * Assumptions -> x > 0] the x of the integrand runs over [-1, 1], and the x
 * the assumption speaks of is a different (free) symbol.  Applying it gave
 * Refine[Abs[x], x > 0 && -1 < x < 1] = x and the value 0, where the integral
 * is 1.  So every conjunct that mentions a variable of integration is dropped
 * before any stage sees the assumptions -- the option's, and the ambient
 * $Assumptions that Refine, Limit and Simplify read inside the stages.  A
 * comparison chain is split into its links first, so the links free of the
 * variables survive (0 < a < x keeps 0 < a).  No message is given: such an
 * assumption cannot change the value, exactly like one about a symbol the
 * integral does not contain (Assumptions -> b > 0), which is also silent. */
static bool def_mentions_any(const Expr* e, Expr* const* vars, size_t nv) {
    if (!e) return false;
    if (e->type == EXPR_SYMBOL) {
        for (size_t i = 0; i < nv; i++)
            if (e->data.symbol.name == vars[i]->data.symbol.name) return true;
        return false;
    }
    if (e->type != EXPR_FUNCTION) return false;
    if (def_mentions_any(e->data.function.head, vars, nv)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (def_mentions_any(e->data.function.args[i], vars, nv)) return true;
    return false;
}

/* Append to (*out, *n) the conjuncts of `as` free of vars (copies). */
static void def_free_conjuncts(const Expr* as, Expr* const* vars, size_t nv,
                               Expr*** out, size_t* n, size_t* cap) {
    if (head_is(as, SYM_And) || head_is(as, SYM_List)) {
        for (size_t i = 0; i < as->data.function.arg_count; i++)
            def_free_conjuncts(as->data.function.args[i], vars, nv, out, n, cap);
        return;
    }
    if (!def_mentions_any(as, vars, nv)) {
        if (*n == *cap) {
            *cap = *cap ? 2 * *cap : 8;
            *out = realloc(*out, *cap * sizeof(Expr*));
        }
        (*out)[(*n)++] = expr_copy((Expr*)as);
        return;
    }
    /* Inequality[e1, r1, e2, r2, e3, ...]: keep its links free of vars */
    size_t ac = head_is(as, SYM_Inequality) ? as->data.function.arg_count : 0;
    if (ac >= 3 && ac % 2 == 1) {
        for (size_t i = 0; i + 2 < ac; i += 2) {
            const Expr* rel = as->data.function.args[i + 1];
            if (rel->type != EXPR_SYMBOL) continue;
            Expr* link = expr_new_function(expr_new_symbol(rel->data.symbol.name),
                (Expr*[]){ expr_copy(as->data.function.args[i]),
                           expr_copy(as->data.function.args[i + 2]) }, 2);
            def_free_conjuncts(link, vars, nv, out, n, cap);
            expr_free(link);
        }
    }
}

/* `as` without its conjuncts that mention vars (owned; True when none is
 * left), or NULL when no conjunct mentions them. */
static Expr* def_strip_bound(const Expr* as, Expr* const* vars, size_t nv) {
    if (!as || nv == 0 || !def_mentions_any(as, vars, nv)) return NULL;
    Expr** keep = NULL;
    size_t n = 0, cap = 0;
    def_free_conjuncts(as, vars, nv, &keep, &n, &cap);
    Expr* out = n == 0 ? expr_new_symbol(SYM_True)
              : n == 1 ? keep[0]
              : expr_new_function(expr_new_symbol(SYM_And), keep, n);
    free(keep);
    return out;
}

static Expr* integrate_definite_held(Expr* res);

/* Close a hold region of the definite path: replay what an answered or a
 * declined call keeps (see above). */
static void def_msg_release(size_t mark, bool answered) {
    if (answered) {
        mth_msg_hold_end(mark, def_keep_answered, NULL);
        return;
    }
    DefSeen S = { NULL, 0, 0 };
    mth_msg_hold_end(mark, def_keep_declined, &S);
    for (size_t i = 0; i < S.n; i++) free(S.seen[i]);
    free(S.seen);
}

static Expr* integrate_definite(Expr* res) {
    /* the variables of integration: the symbols heading the leading specs */
    size_t argc = res->data.function.arg_count, nv = 0;
    Expr* vars[16];
    for (size_t i = 1; i < argc && nv < 16 &&
                       integrate_line_is_contour_spec(res->data.function.args[i]); i++) {
        const Expr* sp = res->data.function.args[i];
        if (head_is(sp, SYM_List) && sp->data.function.arg_count >= 1 &&
            sp->data.function.args[0]->type == EXPR_SYMBOL)
            vars[nv++] = sp->data.function.args[0];
    }
    /* the option: a copy of the call with the stripped value (none if True).
     * Assumptions :> $Assumptions (the Options default, which SetOptions
     * injects) and Assumptions -> Automatic both mean the ambient value. */
    Rule* ar = symtab_get_own_values("$Assumptions");
    const Expr* amb = (ar && ar->replacement) ? ar->replacement : NULL;
    Expr* res2 = NULL;
    for (size_t t = 1; t < argc; t++) {
        Expr* opt = res->data.function.args[t];
        if (!option_lhs_is(opt, SYM_Assumptions)) continue;
        const Expr* v = opt->data.function.args[1];
        bool ambient = v->type == EXPR_SYMBOL &&
                       (v->data.symbol.name == SYM_Automatic ||
                        strcmp(v->data.symbol.name, "$Assumptions") == 0);
        if (ambient) v = amb ? amb : NULL;
        Expr* st = v ? def_strip_bound(v, vars, nv) : NULL;
        if (!st && ambient) st = v ? expr_copy((Expr*)v) : expr_new_symbol(SYM_True);
        if (!st) break;
        bool none = st->type == EXPR_SYMBOL && st->data.symbol.name == SYM_True;
        Expr** a = malloc(argc * sizeof(Expr*));
        size_t w = 0;
        for (size_t j = 0; j < argc; j++) {
            if (j != t) a[w++] = expr_copy(res->data.function.args[j]);
            else if (!none)
                a[w++] = expr_new_function(expr_copy(opt->data.function.head),
                             (Expr*[]){ expr_copy(opt->data.function.args[0]), st }, 2);
        }
        if (none) expr_free(st);
        res2 = expr_new_function(expr_copy(res->data.function.head), a, w);
        free(a);
        break;
    }
    Expr* call = res2 ? res2 : res;
    /* the ambient $Assumptions: shadowed by its stripped value for the call */
    Expr* amb_st = amb ? def_strip_bound(amb, vars, nv) : NULL;
    Expr* out;
    if (amb_st) {
        Expr* set = expr_new_function(expr_new_symbol(SYM_Set),
                        (Expr*[]){ expr_new_symbol("$Assumptions"), amb_st }, 2);
        void* frame = mth_block_enter((Expr* const*)&set, 1);
        Expr* thrown = mth_block_thrown(frame);
        out = thrown ? thrown : integrate_definite_held(call);
        mth_block_leave(frame);
        expr_free(set);
    } else {
        out = integrate_definite_held(call);
    }
    if (res2) expr_free(res2);
    return out;
}

/* integrate_definite_body with the call's messages held (see above). */
static Expr* integrate_definite_held(Expr* res) {
    size_t mark = mth_msg_hold_begin();
    Expr* out = integrate_definite_body(res);
    def_msg_release(mark, out != NULL);
    return out;
}

static Expr* integrate_definite_body(Expr* res) {
    size_t argc = res->data.function.arg_count;
    Expr* f = res->data.function.args[0];

    /* Leading run of range / contour specs, then at most one trailing Method
     * option.  A contour spec `{x, z0, ..., zn}` (polyline, or any non-real
     * endpoint) is a superset of the real 3-element range spec. */
    size_t nspecs = 0;
    while (1 + nspecs < argc &&
           integrate_line_is_contour_spec(res->data.function.args[1 + nspecs]))
        nspecs++;
    if (nspecs == 0) return NULL;

    /* A complete elliptic integral written as a trigonometric quadratic is
     * named before the cascade: the general stages grind on it (tens of
     * seconds, or not at all with a symbolic parameter) before the elliptic
     * stage is reached. */
    if (nspecs == 1 && head_is(res->data.function.args[1], SYM_List)
        && res->data.function.args[1]->data.function.arg_count == 3) {
        Expr* sp = res->data.function.args[1];
        Expr* eq = integrate_elliptic_trig_quadratic(f, sp->data.function.args[0],
                       sp->data.function.args[1], sp->data.function.args[2]);
        if (eq) return eq;
    }

    const char* method = NULL;
    IntegrateMethod mech = METHOD_AUTOMATIC;
    Expr* user_assumptions = NULL;   /* borrowed from res: the Assumptions option value */
    bool principal_value = false;
    size_t tail = 1 + nspecs;
    /* Trailing options, in any order: Method, Assumptions, TimeConstraint,
     * PrincipalValue, GeneratedParameters.  A Method value that names no
     * method is Integrate::method; any other trailing argument is
     * Integrate::optx (an unknown option name) or Integrate::nonopt (not a
     * rule) -- see integrate_bad_option_message.  Each leaves the call
     * unevaluated. */
    for (size_t t = tail; t < argc; t++) {
        Expr* opt = res->data.function.args[t];
        if (option_lhs_is(opt, SYM_Assumptions)) {
            user_assumptions = opt->data.function.args[1];   /* borrowed */
            continue;
        }
        /* TimeConstraint -> t: same option as on the indefinite form.  The
         * definite path integrates indefinitely first, so the budget reaches the
         * kernel search through that call. */
        if (integrate_option_is(opt, "TimeConstraint")) {
            /* keyed on f and the spec's variable, as the inner indefinite
             * Integrate[f, x] is; only for the user's integral, not a stage's */
            const Expr* sp0 = res->data.function.args[1];
            const Expr* xv = (sp0->type == EXPR_FUNCTION && sp0->data.function.arg_count >= 1)
                           ? sp0->data.function.args[0] : sp0;
            if (g_integrate_depth == 0)
                integrate_arm_budget(
                    integrate_parse_time_constraint(opt->data.function.args[1]), f, xv);
            continue;
        }
        /* PrincipalValue -> True / False (not an interned system symbol; match
         * by name).  Selects the Cauchy principal value for interior poles. */
        if (opt->type == EXPR_FUNCTION && opt->data.function.arg_count == 2 &&
            opt->data.function.head->type == EXPR_SYMBOL &&
            (opt->data.function.head->data.symbol.name == SYM_Rule ||
             opt->data.function.head->data.symbol.name == SYM_RuleDelayed) &&
            opt->data.function.args[0]->type == EXPR_SYMBOL &&
            strcmp(opt->data.function.args[0]->data.symbol.name, "PrincipalValue") == 0) {
            Expr* rhs = opt->data.function.args[1];
            principal_value = (rhs->type == EXPR_SYMBOL && rhs->data.symbol.name == SYM_True);
            continue;
        }
        /* GeneratedParameters -> v: accepted, as in the reference; no stage
         * introduces new parameters */
        if (integrate_option_is(opt, "GeneratedParameters")) continue;
        if (!option_lhs_is(opt, SYM_Method)) {
            integrate_bad_option_message(res, opt, tail);
            return NULL;
        }
        if (definite_parse_method(opt, &method, &mech)) continue;
        static uint64_t last_warned_hash = 0;
        /* once per input: keyed on the top-level evaluation too, so a repeated
         * input is told again */
        uint64_t h = expr_hash(res) ^ (eval_toplevel_id() * UINT64_C(0x9E3779B97F4A7C15));
        if (h != last_warned_hash) {
            mth_message("Integrate", "method", "Method option value is not a recognised integration method name.");
            last_warned_hash = h;
        }
        return NULL;
    }

    /* A limit that is no number (audit I27, I28): Indeterminate makes the
     * integral Indeterminate, and ComplexInfinity (no direction) leaves it
     * unevaluated, as in the reference -- never an Integrate::idiv. */
    for (size_t k = 1; k <= nspecs; k++) {
        const Expr* sp = res->data.function.args[k];
        if (!head_is(sp, SYM_List)) continue;
        for (size_t j = 1; j < sp->data.function.arg_count; j++) {
            const Expr* l = sp->data.function.args[j];
            if (l->type != EXPR_SYMBOL) continue;
            if (l->data.symbol.name == SYM_Indeterminate) return expr_new_symbol(SYM_Indeterminate);
            if (l->data.symbol.name == SYM_ComplexInfinity) return NULL;
        }
    }

    /* Fold from the innermost (last) spec outward.  Spec k is integrated
     * under `assumptions`: the user's option, conjoined with the ranges of
     * the outer specs 1..k-1 when any applies (range_as, owned; see
     * integrate_outer_range_assumptions). */
    Expr* cur = expr_copy(f);
    Expr* range_as = NULL;
    Expr* assumptions = user_assumptions;
    for (size_t k = nspecs; k >= 1; k--) {
        Expr* spec = res->data.function.args[1 + (k - 1)];
        Expr* r = NULL;
        /* The messages of this step: held by integrate_definite's region.
         * stage_start is where the messages of the stage that answered
         * begin (DEF_MARK, before every stage); the earlier stages' are
         * dropped once one answers. */
        size_t spec_base = mth_msg_hold_count(), stage_start = spec_base;
        expr_free(range_as);
        range_as = integrate_outer_range_assumptions(res, k, user_assumptions);
        assumptions = range_as ? range_as : user_assumptions;
        if (integrate_line_spec_is_complex(spec)) {
            /* Complex line / contour integral (non-real endpoint or polyline). */
            DEF_MARK();
            r = integrate_line_from_spec(cur, spec, method);
        } else {
            /* Real-axis definite integral.  Under Automatic (or an explicit
             * Method -> "Residue") try the residue-theorem method first: for
             * improper / periodic forms it yields cleaner, NIntegrate-verified
             * closed forms.  On NULL it falls through to Newton-Leibniz, except
             * when the user pinned "Residue" (strict: no fallback). */
            Expr* x = spec->data.function.args[0];
            Expr* a = spec->data.function.args[1];
            Expr* b = spec->data.function.args[2];
            r = NULL;
            bool diverges = false;
            if (mech == METHOD_AUTOMATIC) cur = integrate_pythagorean_prepass(cur, x);
            {   /* Re / Im / Conjugate / Abs / Arg / Sign of x on its real range */
                Expr* rr = integrate_real_range_refine(cur, x, a, b, assumptions);
                if (rr) { expr_free(cur); cur = rr; }
            }
            /* Exact identities, ahead of every method: an empty interval
             * integrates to 0, and a DiracDelta[linear] integrand sifts to a
             * point value (impulse / Green's-function forcing).  DiracDelta is
             * otherwise inert, so these are the sole source of a value for such
             * inputs and never override an existing result. */
            DEF_MARK();
            if (expr_eq(a, b)) r = expr_new_integer(0);
            DEF_MARK();
            if (!r) r = integrate_dirac_try(cur, x, a, b);
            if (!r && integrate_dirac_in(cur, x)) {     /* see integrate_dirac.h */
                expr_free(cur);
                expr_free(range_as);
                return NULL;
            }
            /* Whole-line Log[Abs[affine]]/(quadratic) -- taken BEFORE piecewise,
             * which would otherwise split at the Abs breakpoint into two
             * half-infinite pieces that grind in the parametric cascade. */
            DEF_MARK();
            if (!r && mech == METHOD_AUTOMATIC)
                r = integrate_logabs_quad_try(cur, x, a, b, assumptions);
            /* Piecewise integrands (Abs/Sign/HeavisideTheta/UnitStep/Min/Max/
             * Piecewise in x): split the interval at the interior breakpoints,
             * reduce each sub-interval to its single active branch, integrate,
             * and sum.  Runs early -- ahead of residue/FTC, none of which model
             * a branch switch -- and declines cheaply (no target head) for every
             * other integrand. */
            DEF_MARK();
            if (!r && (mech == METHOD_AUTOMATIC || mech == METHOD_PIECEWISE))
                r = integrate_piecewise_try(cur, x, a, b, assumptions);
            /* Polynomial times Gaussians (issue #270): the endpoint values of
             * the completed square, with the convergence condition Re[A] > 0
             * decided under the assumptions.  Ahead of residue / Newton-Leibniz
             * / the table stages, which ground for seconds on a symbolic or
             * transcendental coefficient in front of the square. */
            DEF_MARK();
            if (!r && mech == METHOD_AUTOMATIC && integrate_gaussian_gate(cur, x)) {
                r = integrate_gaussian_definite_try(cur, x, a, b, assumptions);
                DEFINITE_STOP_IF_DIVERGENT();
            }
            /* An integrand carrying an arbitrary/undefined function cannot be
             * closed by the improper/parametric methods; under Automatic they
             * are skipped for it (they churn for seconds before declining),
             * leaving the integral in its correct unevaluated form.  Pinned
             * methods are honoured regardless: the guard is an Automatic-only
             * cost cut, so it is false under any explicit Method (a pinned
             * Symmetry or King on f[x] - f[-x] must still run). */
            bool has_undef = mech == METHOD_AUTOMATIC &&
                             integrate_has_undefined_function(cur, x);
            bool nl_idiv_held = false;   /* see integrate_idiv_defer_begin */
            /* Glasser's Master Theorem: f(u) over the whole line with
             * u = k x - a + (simple poles, Tan, Cot of x, every residue of the
             * sign opposite to k) integrates as f over the line, divided by
             * |k|.  Ahead of Residue and Symmetry: the residue method grinds on
             * the rational members of the family (seconds for
             * 1/(1 + (x - 1/(x - 1) - 2/(x + 3))^2)^2, where the substitution
             * leaves 1/(1 + y^2)^2), and Symmetry's even half-line reduction of
             * a Tan / Cot member (1/(1 + (x + Tan[x])^2)) cannot close.
             * Structurally gated: free on any integrand without a pole term
             * inside a Plus/Times of x. */
            DEF_MARK();
            if (!r && !has_undef && (mech == METHOD_AUTOMATIC || mech == METHOD_GLASSER))
                r = integrate_glasser_try(cur, x, a, b, assumptions);
            /* Trigonometric polynomial times E^/Cos/Sin/Cosh/Sinh of
             * a Sin[x] + b Cos[x] over k Pi/2 bounds: the Bessel and Struve
             * integral representations, exact by term-by-term Wallis
             * integration and 1F2 summation.  Ahead of Residue, which owns
             * only the full-period members and took seconds on a symbolic
             * coefficient; two structural walks reject everything else. */
            DEF_MARK();
            if (!r && !has_undef && (mech == METHOD_AUTOMATIC || mech == METHOD_WALLIS_SERIES))
                r = try_wallis_series(cur, x, a, b);
            DEF_MARK();
            if (!r && !has_undef && (mech == METHOD_AUTOMATIC || mech == METHOD_RESIDUE))
                r = integrate_residue_try(cur, x, a, b, assumptions, &diverges,
                                          principal_value);
            /* The residue method conclusively found a pole on the integration
             * contour: the integral does not converge.  Emit Integrate::idiv
             * and stop -- do NOT fall through to Newton-Leibniz (which would
             * re-derive the same divergence and emit a duplicate warning). */
            if (!r && diverges) {
                integrate_emit_idiv(cur, a, b);
                expr_free(cur);
                expr_free(range_as);
                return NULL;
            }
            /* Origin-symmetry reduction, after residue (which keeps its clean
             * closed forms for the families it owns) but before the general FTC:
             * an odd integrand over a symmetric interval is 0 with no
             * antiderivative, and an even one halves the interval -- often
             * unlocking the half-line Ramanujan/Mellin path for a non-rational
             * even integrand that residue does not own.  It only claims a value
             * once the half converges, so a divergent principal value is never
             * reported as 0, and NULL always falls through unchanged. */
            DEF_MARK();
            if (!r && !has_undef && (mech == METHOD_AUTOMATIC || mech == METHOD_SYMMETRY))
                r = integrate_symmetry_try(cur, x, a, b, assumptions, principal_value);
            DEFINITE_STOP_IF_DIVERGENT();
            /* Deterministic, correct-by-construction transform reductions run
             * BEFORE the Newton-Leibniz FTC search (confidence-first ordering,
             * the rule the Weierstrass and Symmetry placements already follow):
             * each is gated by a cheap structural shape test and closes exactly
             * the half-line / canonical-interval family it owns, so a
             * symbolic-exponent integrand (x^(s-1) f, Sin^a Cos^b, ...) yields
             * its closed form at once -- instead of first letting FTC grind a
             * doomed elementary-antiderivative search (Risch / ParallelMixed*)
             * for tens of seconds and emit a spurious Integrate::nonelem.  Each
             * declines (NULL, cheaply: the interval/shape check is first) on a
             * shape it does not own, so FTC below still owns the integer-power
             * and genuinely elementary cases. */
            /* Euler-Beta: x^(k-1)(1-x)^(l-1) [Log weights] on [0,1]; then the
             * Euler->Beta*2F1 generalization with one extra linear factor
             * (alpha+beta x)^e. */
            /* Half-line x^(c-1) Log[x]^k / (1 +/- x^d): d^k/ds^k of the base Csc/Cot
             * Mellin at s = c.  Tightly gated to [0,Inf) and that exact shape.  Runs
             * after residue (its convergence prover needs the assumption context
             * residue sets up) but before the [0,1] Beta/series block. */
            DEF_MARK();
            if (!r && !has_undef && mech == METHOD_AUTOMATIC)
                r = integrate_mellin_logpow_try(cur, x, a, b, principal_value, assumptions);
            /* Log-weighted rational x^(c-1) Log[x]^n/(1-x^m) on [0,1] -- the l=0
             * limit the Beta stage cannot represent; runs first so it also
             * avoids the spurious Beta[c,0]=ComplexInfinity Infinity::indet. */
            DEF_MARK();
            if (!r && !has_undef && (mech == METHOD_AUTOMATIC || mech == METHOD_BETA))
                r = integrate_ratlog01_try(cur, x, a, b, assumptions);
            /* Series term-by-term on [0,1]: R(x) Log[x]^k over a root-of-unity
             * denominator 1 +/- x^d.  The alternating (1 + x^d) sibling of
             * ratlog01 above (which owns the 1 - x^m HurwitzZeta case): expand
             * the geometric series, integrate term-by-term, resum with Sum[]
             * (-> Catalan / DirichletBeta / Zeta).  Runs in the pre-FTC [0,1]
             * block -- these integrands have non-elementary (PolyLog)
             * antiderivatives, so letting Newton-Leibniz grind them would only
             * emit a spurious Integrate::nonelem; the cyclotomic probe declines
             * non-matches instantly and the value is NIntegrate-cross-checked. */
            DEF_MARK();
            if (!r && !has_undef && (mech == METHOD_AUTOMATIC || mech == METHOD_SERIES))
                r = integrate_series_try(cur, x, a, b, assumptions);
            /* Parameter / Frullani-logarithm family on [0,1]:
             * (Sum c_i x^(e_i))/Log[x] -> Sum c_i Log[e_i+1] (Sum c_i = 0),
             * i.e. differentiation under the integral sign w.r.t. the exponent
             * with the inner x-power integral taken directly as 1/(e+1).  Cheap
             * structural gate (needs a 1/Log[x] weight); closes e.g.
             * (x^a-1)/Log[x] -> Log[a+1] that the FTC/Beta cascade leaves
             * unevaluated.  Correct-by-construction + NIntegrate-cross-checked. */
            DEF_MARK();
            if (!r && !has_undef && (mech == METHOD_AUTOMATIC || mech == METHOD_FEYNMAN_PARAM))
                r = integrate_feynparam_try(cur, x, a, b, assumptions);
            DEF_MARK();
            if (!r && !has_undef && (mech == METHOD_AUTOMATIC || mech == METHOD_BETA))
                r = integrate_beta_try(cur, x, a, b, assumptions);
            DEFINITE_STOP_IF_DIVERGENT();
            DEF_MARK();
            if (!r && !has_undef && (mech == METHOD_AUTOMATIC || mech == METHOD_BETA))
                r = integrate_euler_2f1_try(cur, x, a, b, assumptions);
            /* Half-Beta: x^(c-1)(1-x^2)^e Log[x]^i on [0,1] (substitution t=x^2),
             * the quadratic-radical shape the plain Beta stage cannot match. */
            DEF_MARK();
            if (!r && !has_undef && (mech == METHOD_AUTOMATIC || mech == METHOD_BETA))
                r = integrate_halfbeta_try(cur, x, a, b, assumptions);
            /* Reductions into the Beta family for a symbolic exponent (whose
             * antiderivative is non-elementary, so Newton-Leibniz would only
             * grind): t = Tan[x] on [0, b <= Pi/4], and by parts for
             * x^p ArcSin[x] / ArcCos[x] on [0, 1].  Each declines unless a
             * Beta stage closes the rewritten integrand. */
            DEF_MARK();
            if (!r && !has_undef && (mech == METHOD_AUTOMATIC || mech == METHOD_BETA))
                r = integrate_tanbeta_try(cur, x, a, b, assumptions);
            DEF_MARK();
            if (!r && !has_undef && (mech == METHOD_AUTOMATIC || mech == METHOD_BETA))
                r = integrate_invtrig_beta_try(cur, x, a, b, assumptions);
            /* Sin^m Cos^n over a canonical trig interval ([0,Pi/2], [0,Pi], [0,2Pi]). */
            DEF_MARK();
            if (!r && !has_undef && (mech == METHOD_AUTOMATIC || mech == METHOD_TRIG_POWER))
                r = integrate_trigpower_try(cur, x, a, b, assumptions);
            DEFINITE_STOP_IF_DIVERGENT();
            /* Log[Sin[x]] / Log[Cos[x]] over a canonical [0, Pi/2] or [0, Pi]
             * interval (the classical log-sine values -(Pi/2)Log2 / -Pi Log2). */
            DEF_MARK();
            if (!r && !has_undef && mech == METHOD_AUTOMATIC)
                r = integrate_logtrig_try(cur, x, a, b, assumptions);
            /* Poisson log integral Integrate[Log[A + B Cos[x]], {x,0,Pi}]. */
            DEF_MARK();
            if (!r && !has_undef && mech == METHOD_AUTOMATIC)
                r = integrate_poissonlog_try(cur, x, a, b, assumptions);
            /* King's-property reflection: Integrate[x g(x), {x,0,c}] with g
             * invariant under x -> c-x (e.g. x Sin[x]/(1+Cos[x]^2) on [0,Pi]). */
            DEF_MARK();
            if (!r && !has_undef && (mech == METHOD_AUTOMATIC || mech == METHOD_KING))
                r = integrate_kingreflect_try(cur, x, a, b, assumptions);
            /* General King reflection x -> a+b-x: when f(x)+f(a+b-x) collapses
             * to a constant c (e.g. 1/(1+Tan[x]^Sqrt[2]) on [0,Pi/2], c=1) the
             * value is c (b-a)/2.  Runs before FTC so these no-elementary-
             * antiderivative integrands are closed without a spurious
             * Integrate::nonelem; constancy is numerically screened and the
             * value NIntegrate-cross-checked, so a mis-detection declines. */
            DEF_MARK();
            if (!r && !has_undef && (mech == METHOD_AUTOMATIC || mech == METHOD_KING))
                r = integrate_king_try(cur, x, a, b, assumptions);
            DEFINITE_STOP_IF_DIVERGENT();
            /* Raabe's integral: Integrate[Log[Gamma[x]], {x, t, t+1}]. */
            DEF_MARK();
            if (!r && !has_undef && mech == METHOD_AUTOMATIC)
                r = integrate_raabe_try(cur, x, a, b, assumptions);
            /* Kummer's Fourier series: Log Gamma times a period-1
             * trigonometric polynomial over [0, 1] (Raabe's LogGamma[x]
             * spelling included). */
            DEF_MARK();
            if (!r && !has_undef && mech == METHOD_AUTOMATIC)
                r = try_kummer_loggamma(cur, x, a, b);
            /* Mellin / Ramanujan Master Theorem: half-line ∫₀^∞ x^(s-1) f(x) dx
             * of a transcendental f (Gaussian moments, Gamma/Bessel/trig
             * transforms) that residue does not own.  Under Automatic it runs
             * before FTC and DiffUnderInt; the pinned mechanism has no fallback. */
            DEF_MARK();
            if (!r && !has_undef && (mech == METHOD_AUTOMATIC || mech == METHOD_RAMANUJAN ||
                       mech == METHOD_OSC_POWER))
                r = integrate_ramanujan_try(cur, x, a, b, assumptions);
            DEFINITE_STOP_IF_DIVERGENT();
            /* Principal value of x^(c-1)/(1-x^d) (on-axis pole at x=1; the d-th
             * roots of unity defeat the residue root-finder on a symbolic d). */
            DEF_MARK();
            if (!r && !has_undef && principal_value && mech == METHOD_AUTOMATIC)
                r = integrate_mellinpv_oneminus_try(cur, x, a, b, principal_value, assumptions);
            /* Integral-representation recognizer: a half-line integrand that IS a
             * classical integral representation of a special function
             * (Laplace-Bessel, Bessel-K, Airy) — no elementary antiderivative, so
             * the Mellin/residue/FTC families do not close it, but the closed form
             * is immediate once the shape matches and its convergence gate is
             * proved.  After Ramanujan (the general Mellin gets first crack), before
             * FTC/DiffUnderInt. */
            DEF_MARK();
            if (!r && !has_undef && (mech == METHOD_AUTOMATIC || mech == METHOD_INTEGRAL_REP))
                r = integrate_intrep_try(cur, x, a, b, assumptions);
            DEFINITE_STOP_IF_DIVERGENT();
            /* Meijer G convolution: C x^alpha K1(x) K2(x) on (0, Infinity) for
             * Bessel J/Y/K, exponential, Gaussian, trig and (a^2+x^2)^-r kernels
             * at arbitrary scales (src/internal/MeijerConvolution.m).  After
             * the table stages (they own their closed forms), before FTC. */
            DEF_MARK();
            if (!r && !has_undef && (mech == METHOD_AUTOMATIC || mech == METHOD_MEIJER_CONV))
                r = try_meijer_convolution(cur, x, a, b, assumptions);
            /* Roach's algorithm: every factor a Meijer G function (PBM sec. 8.4
             * table), the one- and two-G integration theorems under the full
             * PBM 2.24.1 conditions, G -> named functions by the Formula
             * algorithm; any real interval. Pinned only (v0.6200). */
            /* Roach's elliptic integrals: R(x, Sqrt[P]) with P a cubic or
             * quartic, by Carlson's reduction (src/calculus/integrate_elliptic.c,
             * self-verified against a 90-digit quadrature). */
            DEF_MARK();
            if (!r && !has_undef && mech == METHOD_ROACH)
                r = integrate_elliptic_try(cur, x, a, b, assumptions);
            DEF_MARK();
            if (!r && !has_undef && mech == METHOD_ROACH)
                r = try_roach(cur, x, a, b, assumptions, 0, principal_value, false);
            /* Roach's Meijer G method, early, for a product of a higher
             * transcendental function with powers and binomials that its
             * one- and two-G theorems cover (Roach`RunEarly screens the
             * integrand syntactically and declines anything else at once).
             * Newton-Leibniz and DiffUnderInt run a nested cascade per
             * antiderivative attempt or parameter derivative and grind on
             * that class: the Adamchik-Marichev demo
             * INT_0^1 x^(p-1) (1 - x^2)^(b-1) BesselJ[v, c x] spent over 60 s
             * there and closes here in about a second. Answers are checked
             * numerically, and a ConditionalExpression is a decline, as in
             * the late slot. Elementary integrands are not screened in, so
             * their answers keep the Newton-Leibniz form. */
            DEF_MARK();
            if (!r && !has_undef && !principal_value && mech == METHOD_AUTOMATIC)
                r = try_roach(cur, x, a, b, assumptions, ROACH_CASCADE_BUDGET_SECONDS, false, true);
            /* Newton-Leibniz (FTC) unless the user pinned Residue, the
             * parameter-differentiation mechanism, the Ramanujan/Mellin
             * mechanism, the symmetry mechanism, or a Beta mechanism.  Runs
             * after the deterministic reductions above so it only sees the
             * integrand classes none of them owns. */
            DEF_MARK();
            if (!r && mech != METHOD_RESIDUE && mech != METHOD_DIFF_UNDER_INT &&
                mech != METHOD_RAMANUJAN && mech != METHOD_SYMMETRY &&
                mech != METHOD_BETA && mech != METHOD_TRIG_POWER &&
                mech != METHOD_SINPOW_MONO && mech != METHOD_OSC_POWER &&
                mech != METHOD_RATIONAL_LOG && mech != METHOD_INTEGRAL_REP &&
                mech != METHOD_MEIJER_CONV && mech != METHOD_ROACH &&
                mech != METHOD_PIECEWISE && mech != METHOD_SERIES &&
                mech != METHOD_KING && mech != METHOD_FEYNMAN_PARAM &&
                mech != METHOD_GRTABLE && mech != METHOD_GLASSER &&
                mech != METHOD_WALLIS_SERIES) {
                /* Under PrincipalValue in the automatic cascade the Roach PV
                 * fallback below may still close what Newton-Leibniz reports
                 * divergent, so its idiv is held until that has run. */
                bool hold = principal_value && mech == METHOD_AUTOMATIC && !has_undef;
                bool saved = false;
                if (hold) saved = integrate_idiv_defer_begin();
                r = integrate_newton_leibniz_try_pv(cur, x, a, b, method,
                                                    principal_value, assumptions);
                if (hold) nl_idiv_held = integrate_idiv_defer_end(saved);
            }
            /* Sin[r x]^k / x^m half-line (ssp) and R(x) Log[x]^n (log*rat):
             * under Automatic these are pre-passes inside Ramanujan; the pinned
             * methods route directly here. */
            DEF_MARK();
            if (!r && mech == METHOD_SINPOW_MONO)
                r = integrate_sinpowmono_try(cur, x, a, b, assumptions);
            DEF_MARK();
            if (!r && mech == METHOD_RATIONAL_LOG)
                r = integrate_ratlogpow_try(cur, x, a, b, assumptions);
            DEFINITE_STOP_IF_DIVERGENT();
            /* Logarithmic substitution x = E^(+-t) (issue #257): an improper
             * x^p G(Log[x]) on [a, Infinity) or (0, b] is exactly a Laplace-type
             * integral in t on a half line (on the whole line for (0, Infinity)),
             * which the Mellin, Gaussian and FTC stages close with their
             * convergence conditions.  After Newton-Leibniz, so the integrals it
             * already closes keep their form; its structural gate declines any
             * integrand with x outside a logarithm or a monomial at once. */
            DEF_MARK();
            if (!r && !has_undef && !principal_value && mech == METHOD_AUTOMATIC)
                r = integrate_logsubst_try(cur, x, a, b, assumptions);
            /* Differentiation under the integral sign: last resort under
             * Automatic (parameter-dependent improper/periodic integrals that
             * residue and FTC cannot close), or the pinned mechanism.  Skipped
             * under PrincipalValue: if the PV-capable stages (residue, N-L)
             * already declined, this ordinary-integral method would compute a
             * value ACROSS the interior pole (a divergent / complex artifact),
             * so a PV request that they cannot close is left unevaluated. */
            DEF_MARK();
            if (!r && !has_undef && !principal_value &&
                (mech == METHOD_AUTOMATIC || mech == METHOD_DIFF_UNDER_INT))
                r = integrate_diffunderint_try(cur, x, a, b, assumptions);
            /* Roach's elliptic and Meijer G stages as the last fallback under
             * Automatic: after Newton-Leibniz, every table stage and
             * DiffUnderInt, so they only see integrals those all declined and
             * cannot change an answer they give. Roach has its own budget (the
             * PMS pattern). Every answer either returns has been checked
             * numerically. Not under PrincipalValue, where their theorems give
             * the ordinary integral. Where DiffUnderInt also closes an integral
             * its form is the simpler one
             * (Pi Log[1 + a] for INT Log[1 + a^2 x^2]/(1 + x^2)). */
            DEF_MARK();
            if (!r && !has_undef && !principal_value && mech == METHOD_AUTOMATIC)
                r = integrate_elliptic_try(cur, x, a, b, assumptions);
            DEF_MARK();
            if (!r && !has_undef && !principal_value && mech == METHOD_AUTOMATIC)
                r = try_roach(cur, x, a, b, assumptions, ROACH_CASCADE_BUDGET_SECONDS, false, false);
            /* The G&R table, LAST (pinned: alone): a reference table is the
             * fallback after every algorithm, so an integral any method closes
             * keeps that method's form.  It holds only formulas the cascade did
             * not close (tools/gr/build_table.py), a lookup is one hashed
             * bucket, and an answer with no free symbols is checked against
             * NIntegrate.  Not under PrincipalValue: the book's values are
             * ordinary integrals. */
            DEF_MARK();
            if (!r && !has_undef && !principal_value &&
                (mech == METHOD_AUTOMATIC || mech == METHOD_GRTABLE))
                r = try_grtable_definite(cur, x, a, b, assumptions,
                                         mech == METHOD_GRTABLE);
            /* Under PrincipalValue the late fallback is Roach's PV theorem: the
             * pole kernel as the Hilbert-kernel G function inside the one- and
             * two-G theorems. It only sees integrals every PV-capable stage
             * (residue, Mellin PV, Newton-Leibniz) declined, and each answer is
             * checked against a symmetric-excision PV quadrature. */
            DEF_MARK();
            if (!r && !has_undef && principal_value && mech == METHOD_AUTOMATIC)
                r = try_roach(cur, x, a, b, assumptions, ROACH_CASCADE_BUDGET_SECONDS, true, false);
            /* nothing answered: the held Newton-Leibniz diagnostic stands */
            if (!r && nl_idiv_held) integrate_emit_idiv(cur, a, b);
            /* A real-axis definite integral must evaluate to a value free of
             * its integration variable: a result still containing x is a leaked
             * antiderivative (a stage returned F(x) instead of F(b)-F(a)), which
             * is always wrong -- discard it and leave the integral unevaluated
             * rather than return an expression in the dummy variable. */
            if (r && depends_on_var(r, x)) { expr_free(r); r = NULL; }
            if (r) r = definite_resolve_gamma_at_zero(r, assumptions);
        }
        expr_free(cur);
        if (!r) { expr_free(range_as); return NULL; }
        mth_msg_hold_drop(spec_base, stage_start);   /* the declined stages' */
        cur = r;
    }
    expr_free(range_as);
    assumptions = user_assumptions;
    /* Special-function closed forms.  A method stage can close the integral in
     * a representation the user should not see: MeijerConvolution answers in
     * MeijerG, Newton-Leibniz leaves PolyLog/Log values at roots of unity
     * (E^(I Pi/4), I, ...) whose conjugate pairs cancel to Catalan / Zeta.
     * fe_reduce_definite_result rewrites those through FunctionExpand's rules
     * and keeps a rewrite only when it is a genuine closed form. */
    if (cur) cur = fe_reduce_definite_result(cur, assumptions);
    /* Assumption-aware result cleanup.  When the call carried an explicit
     * Assumptions option, Refine the folded result so a definite integral
     * returns the reduced closed form a method stage left equal-but-unsimplified
     * (Sqrt[(a^2+b^2)/a^2] -> Sqrt[a^2+b^2]/a, Sqrt[p^2] -> p, Abs/Sign under a
     * proved sign, ...).  Gated on `assumptions`, so no assumption-free call
     * changes form.  On any failure the original result is kept. */
    if (cur && assumptions) {
        Expr* call = expr_new_function(expr_new_symbol(SYM_Refine),
            (Expr*[]){ expr_copy(cur), expr_copy(assumptions) }, 2);
        Expr* refined = evaluate(call);
        expr_free(call);
        /* Keep the refinement unless it INTRODUCED a complex value -- Refine can
         * strip a Re[] that was protecting realness (Re[CosIntegral[a] -
         * CosIntegral[-a]] = 0 -> the complex CosIntegral[a] - CosIntegral[-a]),
         * which would turn a correct real principal value into a wrong one. */
        if (refined) {
            if (nl_numeric_is_complex(refined) && !nl_numeric_is_complex(cur))
                expr_free(refined);                 /* reject: refinement went complex */
            else if (result_has_singular_value(refined) && !result_has_singular_value(cur)) {
                /* The refinement exposed a 0 * Infinity husk: the closed form
                 * holds off the assumed set (Csc[nu Pi] at integer nu), so
                 * the unrefined form is not a value there either. */
                expr_free(refined);
                expr_free(cur);
                return NULL;
            }
            else { expr_free(cur); cur = refined; }
        }
    }
    /* A value carrying ComplexInfinity / Indeterminate is no value (see
     * result_has_singular_value): leave the integral unevaluated. */
    if (cur && result_has_singular_value(cur)) { expr_free(cur); return NULL; }
    return cur;
}

/* Nesting depth of the method cascade (see integrate.h). */
int g_integrate_depth = 0;

/* The variable of the outermost Integrate frame, borrowed from its call for the
 * length of that cascade (set on every depth-0 entry, so a frame a longjmp left
 * never outlives the next top-level call).  See integrate_in_user_variable. */
static const Expr* g_integrate_user_var = NULL;

bool integrate_in_user_variable(const Expr* x) {
    if (g_integrate_depth <= 1) return true;
    return g_integrate_user_var && x && expr_eq(g_integrate_user_var, x);
}

/* The integrand the Integrate::nonelem diagnostic names while the top-level
 * cascade runs on a constant-split integrand (integrate_split_constant): the
 * user's c g, not the g the stages see.  NULL when nothing was split.  Borrowed
 * for the duration of the cascade; set on every depth-0 entry, so a value
 * stranded by an unwinding TimeConstrained is overwritten before it is read. */
static Expr* g_integrate_named_f = NULL;

/* ------------------------------------------------------------------------
 * TimeConstraint: the cascade's budget, in CPU seconds of this process
 * (mth_cpu_seconds).  CPU, not elapsed, time: the budget decides which stages
 * run and so which answer comes back, and an elapsed-time budget ran out at a
 * different stage on a busy machine -- the same integral, a different answer.
 *
 * Owned HERE, not by any one stage, and checked between stages at EVERY depth.
 * That placement is forced. Bounding a single stage's own loops cannot bound it,
 * because the expensive work is a recursive cascade DESCENT the stage initiates:
 * try_direct_kernel -> Integrate[qu, u] re-enters the switch, and the stages that
 * then run (try_linearity above all -- 43.5% of the measured decline cost, and
 * itself a per-term recursion) know nothing about the caller's deadline.
 * Measured: with the budget inside derivdivides only, `TimeConstraint -> 3` let a
 * case run 30 s because one nested descent ran 27 s uninterrupted, while `-> 1`
 * stopped at 1.9 s purely because the deadline had already passed before that
 * descent began. Checked between stages at every depth, every unit of work is
 * bounded by construction.
 *
 * Armed once per user-level integral: keyed on the top-level evaluation
 * (eval_toplevel_id()) AND the integral (a hash of the integrand and its
 * variable), not per builtin_integrate entry.  The evaluator's fixed point
 * re-enters several times for one user-level Integrate, and re-arming would
 * multiply the budget by the number of passes; the definite path's inner
 * indefinite Integrate[f, x] has the same key, so a TimeConstraint given on
 * the definite integral is the one that applies.  A DIFFERENT integral in the
 * same top-level evaluation (DSolve's quadratures, a Table of integrals) gets
 * its own budget -- keyed on the epoch alone, every integral after the first
 * 3 s of such an evaluation would start with its budget already spent.
 * ---------------------------------------------------------------------- */
static double   g_intg_deadline   = HUGE_VAL;
static uint64_t g_intg_budget_ep  = 0;
static uint64_t g_intg_budget_key = 0;
static bool     g_intg_budget_set = false;

static void integrate_arm_budget(double seconds, const Expr* f, const Expr* x) {
    seconds *= mth_tc_scale();          /* MATHILDA_TC_SCALE, as TimeConstrained */
    uint64_t ep = eval_toplevel_id();
    uint64_t key = expr_hash(f) * UINT64_C(1000003) ^ expr_hash(x);
    if (g_intg_budget_set && ep == g_intg_budget_ep && key == g_intg_budget_key) return;
    g_intg_budget_ep = ep;
    g_intg_budget_key = key;
    g_intg_budget_set = true;
    g_intg_deadline = (seconds > 0.0 && seconds < HUGE_VAL)
                          ? mth_cpu_seconds() + seconds : HUGE_VAL;
    /* The same deadline bounds DerivativeDivides' kernel search, the stage that
     * is nearly the whole cost of a cascade that fails to close (see
     * integrate_derivdivides.h).  Every nested descent of this integral shares
     * the one cutoff. */
    integrate_derivdivides_set_budget(seconds);
}

/* Kept for the in-stage bounds to consult via integrate.h; the cascade itself
 * deliberately does NOT short-circuit on it -- see the note on IP_STAGE. */
MATHILDA_MAYBE_UNUSED static bool integrate_budget_spent(void) {
    return g_intg_deadline < HUGE_VAL && mth_cpu_seconds() >= g_intg_deadline;
}


/* ------------------------------------------------------------------------
 * MATHILDA_INTEGRATE_PROFILE=1 -- per-stage cost of the Automatic cascade.
 *
 * WHAT THIS EXISTS TO ANSWER. A cascade stage is charged for the inputs it
 * DECLINES, not the ones it closes: a stage that closes is the fast path by
 * construction, while every integrand that reaches it and cannot be closed pays
 * the stage's full search. So "is the cascade ordered wrong?" is a question
 * about decline cost by position, and that cannot be answered from outside --
 * the pinned `Integrate`<Method>` surface measures something DIFFERENT, because
 * some cascade call sites are deliberately cheaper than the explicit method:
 * `try_derivdivides` routes a PSEUDO-ELLIPTIC integrand to the direct-quotient
 * path only, and `try_parallelmixedtower` is skipped for that shape entirely. So
 * a pinned-surface measurement is representative for most integrands and wrong
 * for those, and only an inside measurement can tell you which you have. (Here
 * the two agree: on Sqrt[Sin[x]]/(Sin[x]^2 + 1), which is not pseudo-elliptic
 * and so takes the full path, the pinned surface reports 15.0 s against its 15 s
 * cap and the cascade 25.05 s against a 25 s cap -- the same stage, saturating
 * whatever bound it is given.)
 *
 * Costs nothing when off: one cached int test per stage, no clock call. Same
 * family of knob as MATHILDA_PACK_DIAG / MATHILDA_NO_PACK.
 * ---------------------------------------------------------------------- */
typedef enum {
    IP_UNDEFINED = 0, IP_STEP, IP_RATIONAL, IP_LINRAD, IP_QUADRAD, IP_LINRATIORAD,
    IP_CHEBYCHEV, IP_FRESNEL, IP_GAMMAPOWER, IP_LINEARITY, IP_LINARG,
    IP_WEIERSTRASS, IP_DERIVDIVIDES, IP_RISCHTRANS, IP_CRCTABLE, IP_GRTABLE, IP_POLYLOG,
    IP_HOLONOMIC, IP_BESSELHYPER, IP_LOGBYPARTS, IP_TRAGER, IP_BRONSTEIN, IP_PMT,
    IP_GOURSAT, IP_PMS, IP_ROACH, IP_RISCHEARLY, IP_SPECIALBYPARTS, IP_EXPREWRITE, IP_RESUMED,
    IP_TRAGERNESTED, IP_BRONSTEINGENERAL, IP_BERTRAND, IP_GUNTHER, IP_TRAGERCONST,
    IP_RESUMEDBRONSTEIN, IP_RESUMEDNESTED, IP_RESUMEDCONST,
    IP_ELLIPTICTRIG, IP_SAWTOOTH, IP_GAUSSIAN,
    IP_NSTAGES
} IntegrateProfStage;

static const char* const ip_stage_name[IP_NSTAGES] = {
    "01 Undefined", "01b UnitStep", "02 BronsteinRational", "03 LinearRadicals",
    "04 QuadraticRadicals", "05 LinearRatioRadicals", "06 ChebychevAlgebraic",
    "07 Fresnel", "08 GammaPower", "09 Linearity", "10 LinearArgSubst",
    "11 Weierstrass", "12 DerivativeDivides", "13 RischTranscendental",
    "14 CRCTable", "20 GRTable", "14b PolyLogLadder", "14c Holonomic", "14d BesselHypergeometric", "15 LogByParts",
    "08b Trager", "08c Bronstein", "16 ParallelMixedTower", "17 GeneralisedGoursat", "18 ParallelMixedSpecial",
    "19 RoachMeijerG", "08d RischEarly", "15b SpecialByParts", "15c ExpRewrite",
    "17b Trager resumed", "16a Trager (nested radicals)", "16b Bronstein (general)", "08a Bertrand",
    "08a+ GeneralisedGunther", "18b Trager (algebraic constants)",
    "17c Bronstein resumed", "17d Trager (nested) resumed", "21 Trager (constants) resumed",
    "01c EllipticTrig", "01d InverseTrigSawtooth", "07b Gaussian"
};

/* The public name of each stage, the value of Integrate`$LastCascadeStage
 * (see ip_note_stage).  Stable and readable: the profile labels above carry the
 * historical position numbers, which move when the cascade is reordered; these
 * do not.  Most are the Method -> "..." name of the stage's algorithm.  The
 * mapping is documented in docs/spec/builtins/calculus.md
 * (Integrate`$LastCascadeStage). */
static const char* const ip_stage_public[IP_NSTAGES] = {
    "Undefined", "UnitStep", "BronsteinRational", "LinearRadicals",
    "QuadraticRadicals", "LinearRatioRadicals", "ChebychevAlgebraic",
    "Fresnel", "GammaPower", "Linearity", "LinearArgument",
    "Weierstrass", "DerivativeDivides", "RischTranscendental",
    "CRCTable", "GRTable", "PolyLogLadder", "Holonomic", "BesselHypergeometric", "LogByParts",
    "Trager", "Bronstein", "ParallelMixedTower", "GeneralisedGoursat", "ParallelMixedSpecial",
    "Roach", "RischTranscendentalEarly", "SpecialByParts", "ExpRewrite",
    "TragerResumed", "TragerNested", "BronsteinGeneral", "Bertrand",
    "GeneralisedGunther", "TragerConstants",
    "BronsteinResumed", "TragerNestedResumed", "TragerConstantsResumed",
    "EllipticTrig", "InverseTrigSawtooth", "Gaussian"
};

/* Integrate`$LastCascadeStage bookkeeping, outermost Automatic frame only:
 * the stage whose answer the cascade returned, and the first stage that
 * proved the integrand non-elementary (-1: none yet). */
static int g_ip_close_stage = -1;
static int g_ip_cert_stage  = -1;

/* Record what a stage did at the outermost frame: an answer (r non-NULL and
 * not an in-flight Abort/Throw) names the closing stage; else a certificate
 * raised during the stage (`cert`) names the first certifying stage. */
static void ip_note_stage(int stage, const Expr* r, bool cert) {
    if (g_integrate_depth != 1) return;
    if (r) {
        if (!eval_is_inflight_unwind(r)) g_ip_close_stage = stage;
    } else if (cert && g_ip_cert_stage < 0) {
        g_ip_cert_stage = stage;
    }
}

/* Integrate`$LastCascadeStage := value, without the evaluation-clock bump
 * (diagnostic bookkeeping, as $MessageList: no stamp depends on it). */
static void ip_publish_stage_value(Expr* value) {
    Expr* sym = expr_new_symbol(SYM_IntegrateLastCascadeStage);
    symtab_set_bookkeeping_value(SYM_IntegrateLastCascadeStage, sym, value);
    expr_free(sym);
    expr_free(value);
}

/* Publish the outcome of the outermost Automatic cascade: the closing stage's
 * name, "<stage> (certificate)" when nothing answered and a stage proved the
 * integrand non-elementary, None when neither. */
static void ip_publish_stage(bool answered) {
    char buf[96];
    if (answered && g_ip_close_stage >= 0) {
        ip_publish_stage_value(expr_new_string(ip_stage_public[g_ip_close_stage]));
    } else if (!answered && g_ip_cert_stage >= 0) {
        snprintf(buf, sizeof buf, "%s (certificate)", ip_stage_public[g_ip_cert_stage]);
        ip_publish_stage_value(expr_new_string(buf));
    } else {
        ip_publish_stage_value(expr_new_symbol(SYM_None));
    }
}
static long   g_ip_entries = 0;   /* cascade passes over one integrand */
static double g_ip_secs[IP_NSTAGES];
static long   g_ip_calls[IP_NSTAGES];
static long   g_ip_closes[IP_NSTAGES];
static long   g_ip_aborted[IP_NSTAGES];
static int    g_ip_on = -1;              /* -1 = env not yet read */

/* Monotonic seconds. CLOCK_MONOTONIC is immune to NTP steps; falls back to the
 * CPU clock when the syscall is unavailable.  Wall time: the profiler reports
 * elapsed cost.  (The cascade BUDGETS read mth_cpu_seconds instead.)  Kept local rather
 * than reaching into a simp-internal header. */
static double ip_mono_seconds(void);

static double ip_mono_seconds(void) {
    return mth_mono_seconds();   /* portable monotonic clock; see src/mtime.c */
}

static void ip_flush_inflight(void);

static void ip_dump(void) {
    ip_flush_inflight();
    double tot = 0.0;
    for (int i = 0; i < IP_NSTAGES; i++) tot += g_ip_secs[i];
    fprintf(stderr, "\n=== Integrate cascade profile (outermost frame only) ===\n");
    fprintf(stderr, "  %-24s %7s %7s %7s %10s %9s %7s\n",
            "stage", "calls", "closes", "abort", "total(s)", "mean(s)", "share");
    for (int i = 0; i < IP_NSTAGES; i++) {
        if (!g_ip_calls[i]) continue;
        fprintf(stderr, "  %-24s %7ld %7ld %7ld %10.3f %9.4f %6.1f%%\n",
                ip_stage_name[i], g_ip_calls[i], g_ip_closes[i], g_ip_aborted[i],
                g_ip_secs[i],
                g_ip_secs[i] / (double)g_ip_calls[i],
                tot > 0.0 ? 100.0 * g_ip_secs[i] / tot : 0.0);
    }
    fprintf(stderr, "  %-24s %7ld %7s %7s %10.3f\n", "TOTAL", g_ip_entries, "", "", tot);
    fprintf(stderr, "  (TOTAL calls = cascade passes over the SAME integrand:"
                    " the evaluator fixed point re-enters)\n");
    fprintf(stderr, "========================================================\n");
}

static bool ip_enabled(void) {
    if (g_ip_on < 0) {
        const char* s = getenv("MATHILDA_INTEGRATE_PROFILE");
        g_ip_on = (s && *s && strcmp(s, "0") != 0) ? 1 : 0;
        if (g_ip_on) atexit(ip_dump);
    }
    return g_ip_on == 1;
}

/* Accounted only at the OUTERMOST cascade frame.  A stage that recurses into
 * Integrate would otherwise be charged its callees' time as well, and the
 * per-stage totals would sum past the wall clock -- which is exactly what the
 * first cut of this profiler did (36.7 s of stage time under a 25 s bound).
 * Note the cascade can still run several times for ONE user-level Integrate:
 * the evaluator's fixed point re-evaluates the expression, so g_ip_entries
 * counts those passes and the per-pass mean is total/entries, not total/calls. */
/* The stage currently in flight at the outermost frame, and when it started.
 * REQUIRED, not bookkeeping: a stage killed by the caller's TimeConstrained is
 * unwound by siglongjmp, so its ip_account() never runs and the most expensive
 * stage on every aborting integrand -- the only ones whose cost we care about --
 * would be invisible. ip_flush_inflight() charges it instead, called when the
 * next outermost pass begins and again at exit. */
static int    g_ip_cur    = -1;
static double g_ip_cur_t0 = 0.0;

static void ip_flush_inflight(void) {
    if (g_ip_cur < 0) return;
    g_ip_secs[g_ip_cur] += ip_mono_seconds() - g_ip_cur_t0;
    g_ip_calls[g_ip_cur]++;              /* an abandoned stage closed nothing */
    g_ip_aborted[g_ip_cur]++;
    g_ip_cur = -1;
}

/* `r` is the stage's result.  An in-flight Abort[] (the caller's
 * TimeConstrained fired inside the stage: the timeout is a cooperative abort,
 * so the stage RETURNS the sentinel instead of being unwound) or Throw is not
 * a close: it is counted as an abort.  Before, a stage cut off this way was
 * reported as having closed the integrand while the user got $Aborted
 * (ParallelMixedTower on x^4/(1 - x Sqrt[x^2+1] Sqrt[1 - x^2 - Sqrt[x^2+1]])
 * under a 40 s limit). */
static void ip_account(int stage, double t0, const Expr* r) {
    if (g_integrate_depth != 1) return;
    g_ip_secs[stage] += ip_mono_seconds() - t0;
    g_ip_calls[stage]++;
    if (r && eval_is_inflight_unwind(r)) g_ip_aborted[stage]++;
    else if (r) g_ip_closes[stage]++;
}

/* NOTE -- this macro briefly also skipped a stage once the TimeConstraint was
 * spent, i.e. it TERMINATED the cascade. Measured over 150 integrands that cost
 * EIGHT closes (125 -> 117) and is the wrong semantics: the stages after the
 * expensive one are cheap (PMT 0.27 s, PMS 0.34 s mean) and are often the ones
 * that close the integrand, so abandoning them to save time on a stage that
 * already failed trades an answer for nothing. A budget belongs AROUND one
 * stage's own search, after which the cascade continues -- which needs the hard
 * bound discussed in call_stage_bounded's removal note.
 *
 * Time one cascade stage. Only the OUTERMOST frame is accounted: a stage that
 * recurses into Integrate would otherwise be charged its callees' time too and
 * the shares would not sum. */
/* Every stage is also an overflow boundary (stage_contain_overflow): a stage
 * whose evaluation tripped $RecursionLimit declines, and the flag is cleared so
 * the stages after it run normally. */
/* It also records the stage for Integrate`$LastCascadeStage (ip_note_stage):
 * a certificate is a cascade_nonelem raised, or Integrate::nonelem announced,
 * during the stage.  The macro is expanded only in the Automatic case of the
 * cascade, where cascade_nonelem is in scope. */
#define IP_STAGE(stage, callexpr)                                            \
    do {                                                                     \
        if (!result) {                                                       \
            bool _ip_ovf0 = eval_overflow_fired();                           \
            bool _ip_ne0 = cascade_nonelem;                                  \
            int _ip_ann0 = g_integrate_nonelem_announced;                    \
            if (ip_enabled()) {                                              \
                double _ip_t0 = ip_mono_seconds();                           \
                if (g_integrate_depth == 1) {                                \
                    g_ip_cur = (stage); g_ip_cur_t0 = _ip_t0;                \
                }                                                            \
                result = (callexpr);                                         \
                result = stage_contain_overflow(result, _ip_ovf0);           \
                if (g_integrate_depth == 1) g_ip_cur = -1;                   \
                ip_account((stage), _ip_t0, result);                         \
            } else {                                                         \
                result = (callexpr);                                         \
                result = stage_contain_overflow(result, _ip_ovf0);           \
            }                                                                \
            ip_note_stage((stage), result,                                   \
                          (cascade_nonelem && !_ip_ne0) ||                   \
                          g_integrate_nonelem_announced != _ip_ann0);        \
        }                                                                    \
    } while (0)

/* A cascade stage is the boundary at which a $RecursionLimit overflow is
 * contained.  The evaluator's overflow flag is sticky for the rest of the
 * top-level evaluation and makes every fixed-point loop stop after one rewrite,
 * so a stage that overflowed may hand back a half-evaluated value, and every
 * stage after it runs degraded: in the 2026-11-12 shootout ParallelMixedSpecial
 * overflowed on 9/(x (..)^(3/2) + x^3 (..)^(3/2)), the GR table's lookup then
 * stopped at Quiet[GRTable`Private`runIndef[..]], which passed as an answer and
 * evaluated to $Failed, and Linearity summed that with its other terms'
 * Trager failure objects into the user's result.  So the stage's result is
 * dropped (a decline -- nothing computed in that state is evidence) and the
 * flag is cleared, unless it was already set when the stage began (an
 * enclosing frame's overflow, not ours to contain). */
static Expr* stage_contain_overflow(Expr* result, bool overflow_before) {
    if (overflow_before || !eval_overflow_fired()) return result;
    if (result) expr_free(result);
    eval_overflow_clear();
    return NULL;
}

/* ----------------------------------------------------------------------
 * Answer verification by differentiation (docs/design/integrate_verification.md).
 *
 * Two places in the indefinite path produced an antiderivative nobody
 * differentiated back: the "correct by construction" substitution stages
 * 02-06 (BronsteinRational, LinearRadicals, QuadraticRadicals,
 * LinearRatioRadicals, ChebychevAlgebraic), and intsimp_finalize, which
 * rewrites every closed answer by identities.  Both are now checked.
 *
 * The verdict on a residual R (an expression that must vanish identically):
 *   PASS          zero_test_decide(R) is TRUE, or -- the principal-branch
 *                 convention the Risch stage's rt_answer_verified also uses --
 *                 zero_test_decide(PowerExpand[R]) is TRUE;
 *   FAIL          both are FALSE: a decisive non-zero;
 *   INCONCLUSIVE  neither is TRUE and at least one is UNKNOWN.
 * zero_test_decide is PossibleZeroQ's three-valued engine (PossibleZeroQ
 * itself reports UNKNOWN as True), so PASS is PossibleZeroQ's True minus its
 * "assumed zero when uncertain" cases, which are reported separately.
 *
 * Policy: a FAIL is never returned.  A stage answer that FAILS is a bug: the
 * stage declines and the cascade continues.  An INCONCLUSIVE stage answer is
 * kept -- it is what PossibleZeroQ[D[F, x] - f] calls True, the verifier policy
 * of every other stage.  A rewrite (intsimp_finalize) that is not PASS is
 * undone: the unrewritten answer is already verified and the rewrite is only
 * cosmetic, so an uncertain rewrite is never worth keeping.
 *
 * Diagnosis, never a user message: the counters below are read by
 * Integrate`VerificationStats[], and MATHILDA_INTEGRATE_PROFILE=1 prints each
 * failure (stage, integrand) to stderr as it happens.
 * ---------------------------------------------------------------------- */
typedef enum { IV_PASS = 0, IV_PASS_PE, IV_INCONCLUSIVE, IV_FAIL, IV_SKIPPED, IV_NVERDICTS } IntVerdict;
static const char* const iv_verdict_name[IV_NVERDICTS] = {
    "Pass", "PassPowerExpand", "Inconclusive", "Fail", "Skipped" };
/* rows: the stages, plus one row for the intsimp_finalize rewrite */
#define IV_ROW_REWRITE IP_NSTAGES
static long g_iv_count[IP_NSTAGES + 1][IV_NVERDICTS];
static double g_iv_secs[IP_NSTAGES + 1];   /* wall seconds spent checking */
static int  g_iv_depth = 0;   /* re-entry guard: D / PossibleZeroQ never verify recursively */

/* The verdict on the residual R (borrowed, evaluated). */
static IntVerdict iv_residual_verdict(const Expr* R) {
    ZeroTestResult z = zero_test_decide(R);
    if (z == ZERO_TEST_TRUE) return IV_PASS;
    Expr* pe = eval_and_free(expr_new_function(expr_new_symbol("PowerExpand"),
                                               (Expr*[]){ expr_copy((Expr*)R) }, 1));
    /* an Abort met here is not evidence either way (the deadline that raised
     * it fires again at the caller's next poll) */
    ZeroTestResult z2 = (pe && !eval_is_inflight_unwind(pe)) ? zero_test_decide(pe)
                                                             : ZERO_TEST_UNKNOWN;
    if (pe) expr_free(pe);
    if (z2 == ZERO_TEST_TRUE) return IV_PASS_PE;
    if (z == ZERO_TEST_UNKNOWN || z2 == ZERO_TEST_UNKNOWN) return IV_INCONCLUSIVE;
    return IV_FAIL;
}

/* D[F, x] - g, evaluated (g may be NULL: then D[F, x]).  Borrows. */
static Expr* iv_residual(const Expr* F, const Expr* g, const Expr* x) {
    Expr* d = expr_new_function(expr_new_symbol(SYM_D),
                  (Expr*[]){ expr_copy((Expr*)F), expr_copy((Expr*)x) }, 2);
    if (!g) return eval_and_free(d);
    return eval_and_free(expr_new_function(expr_new_symbol(SYM_Plus), (Expr*[]){ d,
        expr_new_function(expr_new_symbol(SYM_Times),
            (Expr*[]){ expr_new_integer(-1), expr_copy((Expr*)g) }, 2) }, 2));
}

static void iv_note(int row, IntVerdict v, const Expr* f) {
    g_iv_count[row][v]++;
    if (v == IV_FAIL && ip_enabled()) {
        char* s = expr_to_string((Expr*)f);
        fprintf(stderr, "[integrate-verify] %s: answer FAILED D[F, x] == f for %s\n",
                row == IV_ROW_REWRITE ? "intsimp_finalize rewrite" : ip_stage_name[row],
                s ? s : "?");
        free(s);
    }
}

/* Is there anything to check?  An in-flight Abort/Throw sentinel is not an
 * answer; an inexact integrand or answer is not checked exactly. */
static bool iv_checkable(const Expr* r, const Expr* f) {
    return r && !eval_is_inflight_unwind(r) && g_iv_depth == 0
        && !internal_contains_inexact(r) && !(f && internal_contains_inexact(f));
}

/* A "correct by construction" stage's answer r (owned) for f: returned when it
 * is not a decisive failure, else freed and NULL (the stage declines). */
static Expr* integrate_verify_stage(int stage, Expr* r, const Expr* f, const Expr* x) {
    if (!r) return NULL;
    if (!iv_checkable(r, f)) { if (!eval_is_inflight_unwind(r)) g_iv_count[stage][IV_SKIPPED]++; return r; }
    double t0 = mth_mono_seconds();
    g_iv_depth++;
    Expr* R = iv_residual(r, f, x);
    g_iv_depth--;
    if (R && eval_is_inflight_unwind(R)) {        /* an Abort/timeout inside D: pass it on */
        expr_free(r);
        g_iv_secs[stage] += mth_mono_seconds() - t0;
        return R;
    }
    g_iv_depth++;
    IntVerdict v = R ? iv_residual_verdict(R) : IV_INCONCLUSIVE;
    if (R) expr_free(R);
    g_iv_depth--;
    g_iv_secs[stage] += mth_mono_seconds() - t0;
    iv_note(stage, v, f);
    if (v == IV_FAIL) { expr_free(r); return NULL; }
    return r;
}

/* The kernels of e abstracted: every subexpression in x that is not built
 * from x by +, *, and powers with x-free exponents (a Log, an ArcTan, an
 * EllipticE, E^x, ...) is replaced by a scratch symbol, the same symbol for
 * structurally equal kernels.  Algebraic subterms (radicals of x) stay.
 * Records each kernel (borrowed) and its stand-in (owned by the caller) in K.
 * Returns owned. */
typedef struct { Expr** k; Expr** s; size_t n, cap; } IvKernels;
static Expr* iv_abstract_kernels(const Expr* e, const Expr* x, IvKernels* K) {
    if (e->type != EXPR_FUNCTION || !saw_has(e, x)) return expr_copy((Expr*)e);
    const Expr* h = e->data.function.head;
    bool arith = head_is(e, SYM_Plus) || head_is(e, SYM_Times)
        || (head_is(e, SYM_Power) && e->data.function.arg_count == 2
            && !saw_has(e->data.function.args[1], x));
    if (arith) {
        size_t n = e->data.function.arg_count;
        Expr** a = malloc(sizeof(Expr*) * (n ? n : 1));
        for (size_t i = 0; i < n; i++) a[i] = iv_abstract_kernels(e->data.function.args[i], x, K);
        Expr* out = expr_new_function(expr_copy((Expr*)h), a, n);
        free(a);
        return out;
    }
    for (size_t i = 0; i < K->n; i++)
        if (expr_eq(K->k[i], (Expr*)e)) return expr_copy(K->s[i]);
    if (K->n == K->cap) {
        K->cap = K->cap ? 2 * K->cap : 8;
        K->k = realloc(K->k, sizeof(Expr*) * K->cap);
        K->s = realloc(K->s, sizeof(Expr*) * K->cap);
    }
    K->k[K->n] = (Expr*)e;                                   /* borrowed */
    K->s[K->n] = mth_scratch_symbol("Integrate`VerifyKernel");
    return expr_copy(K->s[K->n++]);
}

/* intsimp_finalize's rewrite: `before` (an answer as a stage returned it) and
 * `after` (its rewrite), both owned.  Returns `after` when the rewrite is an
 * identity up to a constant -- PASS on D[after - before, x] -- else `before`.
 * The difference is the cheap, local form of the check: the evaluator cancels
 * every summand the rewrite left alone, so only the changed terms reach D and
 * the zero test (and a rewrite of x-free constants only differentiates to 0
 * at once).  An unchanged answer costs one structural comparison. */
static Expr* integrate_verify_rewrite(Expr* before, Expr* after, const Expr* x, const Expr* f) {
    if (!before) return after;
    if (!after || expr_eq(before, after)) { expr_free(before); return after; }
    if (!iv_checkable(after, NULL) || internal_contains_inexact(before)
        || result_contains_head(after, "Integrate")) {
        g_iv_count[IV_ROW_REWRITE][IV_SKIPPED]++;
        expr_free(before);
        return after;
    }
    double t0 = mth_mono_seconds();
    g_iv_depth++;
    Expr* delta = eval_and_free(expr_new_function(expr_new_symbol(SYM_Plus), (Expr*[]){
        expr_copy(after), expr_new_function(expr_new_symbol(SYM_Times),
            (Expr*[]){ expr_new_integer(-1), expr_copy(before) }, 2) }, 2));
    IntVerdict v = IV_INCONCLUSIVE;
    if (delta && eval_is_inflight_unwind(delta)) {   /* an Abort/timeout: pass it on */
        g_iv_depth--;
        expr_free(before); expr_free(after);
        return delta;
    }
    if (delta && !saw_has(delta, x)) v = IV_PASS;            /* a constant */
    if (delta && v != IV_PASS) {
        /* Most rewrites are identities, not merely identities up to a
         * constant (recombining the algebraic part, merging the coefficients
         * of one kernel, x-free powers).  Their delta vanishes with every
         * transcendental kernel read as an independent symbol: a zero test of
         * an algebraic expression, where differentiating the kernels (an
         * EllipticE of a radical) would make the residual ten times larger
         * (0.78 s of a 3 s Trager answer).  Only TRUE is taken from it. */
        IvKernels K = { NULL, NULL, 0, 0 };
        Expr* abs_delta = eval_and_free(iv_abstract_kernels(delta, x, &K));
        if (abs_delta && zero_test_decide(abs_delta) == ZERO_TEST_TRUE) v = IV_PASS;
        if (abs_delta) expr_free(abs_delta);
        for (size_t i = 0; i < K.n; i++) expr_free(K.s[i]);
        free(K.k); free(K.s);
    }
    if (delta && v != IV_PASS) {
        Expr* R = iv_residual(delta, NULL, x);
        if (R && eval_is_inflight_unwind(R)) {
            g_iv_depth--;
            expr_free(delta); expr_free(before); expr_free(after);
            return R;
        }
        v = R ? iv_residual_verdict(R) : IV_INCONCLUSIVE;
        if (R) expr_free(R);
    }
    if (delta) expr_free(delta);
    g_iv_depth--;
    g_iv_secs[IV_ROW_REWRITE] += mth_mono_seconds() - t0;
    iv_note(IV_ROW_REWRITE, v, f);
    if (v == IV_PASS || v == IV_PASS_PE) { expr_free(before); return after; }
    expr_free(after);
    return before;
}

/* The real spelling of the hyperbolic arctangents of an answer F (owned) for
 * an algebraic integrand f (SI II, Lemma ch15:lem:orient).  For real t with
 * |t| != 1, ArcTanh[t] and ArcTanh[1/t] have one derivative and at most one of
 * them is real, and on an interval where 1 - t^2 has no zero |t| - 1 keeps its
 * sign.  The Trager stages present their answers so (realArcTanhForm, their
 * last pass); the other stages did not, and the Automatic Integrate returned
 * -2/5 ArcTanh[1/Sqrt[1 + x^5]] for 1/(x Sqrt[x^5 + 1]) (ChebychevAlgebraic),
 * complex on (-1, 0) where the integrand is real.  Trager`RealArcTanhForm
 * takes ArcTanh[1/t] when |t| > 1 wherever f is real, the double angle
 * ArcTanh[2 t/(1 + t^2)]/2 when neither spelling is real on every interval,
 * and keeps the answer only when it verifies.  Only for an answer with an
 * ArcTanh of x and an integrand with a radical of x (the Trager package is
 * loaded for nothing else), under a CPU budget: on expiry, F as it was. */
#define IRA_BUDGET 10.0
static bool has_x_arctanh(const Expr* e, const Expr* x) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    if (head_is((Expr*)e, SYM_ArcTanh) && e->data.function.arg_count == 1
        && depends_on_var(e->data.function.args[0], (Expr*)x))
        return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (has_x_arctanh(e->data.function.args[i], x)) return true;
    return false;
}
static Expr* integrate_real_arctanh(const Expr* f, Expr* F, const Expr* x) {
    if (!F || eval_is_inflight_unwind(F) || !f || !has_x_radical(f, x)
        || internal_contains_inexact(f) || result_contains_head(F, "Integrate"))
        return F;
    if (!has_x_arctanh(F, x) || !trager_load_ok()) return F;
    Expr* call = expr_new_function(expr_new_symbol("Trager`RealArcTanhForm"),
        (Expr*[]){ expr_copy((Expr*)f), expr_copy(F), expr_copy((Expr*)x) }, 3);
    call = expr_new_function(expr_new_symbol(SYM_CPUTimeConstrained),
        (Expr*[]){ call, expr_new_real(IRA_BUDGET), expr_copy(F) }, 3);
    mth_msg_suppress_push();
    Expr* G = evaluate(call);
    mth_msg_suppress_pop();
    expr_free(call);
    if (G && eval_is_inflight_unwind(G)) { expr_free(F); return G; }
    if (!G || G->type == EXPR_SYMBOL || result_contains_head(G, "Trager`RealArcTanhForm")) {
        if (G) expr_free(G);
        return F;
    }
    expr_free(F);
    return G;
}

/* Integrate`VerificationStats[] -> {row -> {verdict -> count, ...}, ...} over
 * the rows with any count. */
static Expr* builtin_integrate_verification_stats(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count != 0) return NULL;
    Expr** rows = malloc(sizeof(Expr*) * (IP_NSTAGES + 1));
    size_t nr = 0;
    for (int i = 0; i <= IP_NSTAGES; i++) {
        long tot = 0;
        for (int v = 0; v < IV_NVERDICTS; v++) tot += g_iv_count[i][v];
        if (!tot) continue;
        Expr* cells[IV_NVERDICTS + 1];
        for (int v = 0; v < IV_NVERDICTS; v++)
            cells[v] = expr_new_function(expr_new_symbol(SYM_Rule), (Expr*[]){
                expr_new_string(iv_verdict_name[v]), expr_new_integer((int64_t)g_iv_count[i][v]) }, 2);
        cells[IV_NVERDICTS] = expr_new_function(expr_new_symbol(SYM_Rule), (Expr*[]){
            expr_new_string("Seconds"), expr_new_real(g_iv_secs[i]) }, 2);
        rows[nr++] = expr_new_function(expr_new_symbol(SYM_Rule), (Expr*[]){
            expr_new_string(i == IV_ROW_REWRITE ? "Rewrite" : ip_stage_name[i]),
            expr_new_function(expr_new_symbol(SYM_List), cells, IV_NVERDICTS + 1) }, 2);
    }
    Expr* out = expr_new_function(expr_new_symbol(SYM_List), rows, nr);
    free(rows);
    return out;
}

/* Speculative-integration suppression counter (see integrate.h). */
int g_integrate_quiet = 0;

/* Heavy-tail-stage suppression counter (see integrate.h).  Raised by LogByParts
 * around its recursive sub-integrals so a non-closing reduction declines promptly
 * instead of paying ParallelMixedTower/Special twice. */
int g_integrate_no_special = 0;
int g_integrate_no_hypergeometric = 0;

/* De-dup flag for the user-facing Integrate::nonelem diagnostic within ONE
 * top-level Integrate cascade.  Two cascade stages can each PROVE the same
 * integrand non-elementary -- RischTranscendental (line ~1220) and, right after
 * it, ParallelMixedTower (line ~1226) -- so without this guard
 * Integrate[Exp[x^2], x] would print the identical warning twice.  Reset to 0
 * when a fresh top-level cascade begins (g_integrate_depth crosses 0 -> 1);
 * set to 1 by the first stage that speaks.  The direct qualified-symbol surface
 * runs at depth 0 with only one method active and does not consult it. */
static int g_integrate_nonelem_announced = 0;

/* The Quiet frame depth when the current top-level cascade began: a held
 * message raised under a Quiet entered INSIDE the cascade (frame index >= this)
 * is emitted at once instead (see integrate_announce_nonelementary). */
static int g_integrate_cascade_quiet_depth = 0;

/* Deferred payload for that diagnostic inside a cascade.  A stage that PROVES
 * non-elementarity is not the last word: a LATER stage may still produce a
 * non-elementary antiderivative in closed form, and since v0.241 it routinely
 * does -- Integrate[Log[x] Sin[x], x] is proved non-elementary by
 * RischTranscendental and then ANSWERED CosIntegral[x] - Cos[x] Log[x] by
 * ParallelMixedSpecial, three stages later.  Warning and then answering is not
 * incoherent (the answer is indeed not elementary) but it is noise no other CAS
 * emits, so the message is held until the cascade is done and printed only if
 * nothing answered.  Held as strings, not Expr*, so no ownership crosses the
 * cascade.  intg_nonelem_pending_clear() drops a held message without printing;
 * it also runs on cascade ENTRY, so a message stranded by a TimeConstrained
 * siglongjmp cannot surface against an unrelated later integrand. */
static char* g_integrate_nonelem_pending_f = NULL;
static char* g_integrate_nonelem_pending_x = NULL;

static void intg_nonelem_pending_clear(void) {
    free(g_integrate_nonelem_pending_f); g_integrate_nonelem_pending_f = NULL;
    free(g_integrate_nonelem_pending_x); g_integrate_nonelem_pending_x = NULL;
}

/* Deferred Integrate::incomplete inside a cascade, held like the nonelem
 * payload above and printed at the cascade exit only when nothing answered and
 * no stage proved non-elementarity (a certificate is the stronger statement).
 * The first stage that reports it wins. */
static char* g_integrate_incomplete_pending_f = NULL;
static char* g_integrate_incomplete_pending_x = NULL;
static char* g_integrate_incomplete_pending_why = NULL;
/* 0: Integrate::incomplete; 1, 2: Integrate::tragerclass (with / without the
 * Bronstein suggestion), see integrate_announce_outside_class */
static int g_integrate_incomplete_pending_kind = 0;

static void intg_incomplete_pending_clear(void) {
    free(g_integrate_incomplete_pending_f);   g_integrate_incomplete_pending_f = NULL;
    free(g_integrate_incomplete_pending_x);   g_integrate_incomplete_pending_x = NULL;
    free(g_integrate_incomplete_pending_why); g_integrate_incomplete_pending_why = NULL;
    g_integrate_incomplete_pending_kind = 0;
}

static void intg_incomplete_message_kind(const char* fs, const char* xs, const char* why, int kind) {
    if (kind == 1) {
        mth_message("Integrate", "tragerclass",
                    "The integrand %s holds a transcendental function of %s: Method -> \"Trager\" decides algebraic "
                    "functions only; try Method -> \"Bronstein\", which takes elementary towers of Log and Exp.",
                    fs ? fs : "?", xs ? xs : "?");
    } else if (kind == 2) {
        /* the reason without its own "outside Trager's class: " prefix */
        const char* pre = "outside Trager's class: ";
        const char* w = why ? why : "?";
        if (strncmp(w, pre, strlen(pre)) == 0) w += strlen(pre);
        mth_message("Integrate", "tragerclass",
                    "The integrand %s is outside the class of algebraic functions of %s that Method -> \"Trager\" "
                    "decides: %s.",
                    fs ? fs : "?", xs ? xs : "?", w);
    }
    else if (kind == 3)
        mth_message("Integrate", "tragerfail",
                    "Method -> \"%s\" stopped on the integrand %s in %s without an antiderivative or a "
                    "non-elementarity certificate: %s.",
                    g_trager_method_label, fs ? fs : "?", xs ? xs : "?", why ? why : "?");
    else if (why && strcmp(why, INTG_ZERO_REGION) == 0)
        mth_message("Integrate", "incomplete",
                    "The integrand %s was not decided in %s: %s.",
                    fs ? fs : "?", xs ? xs : "?", why);
    else
        mth_message("Integrate", "incomplete",
                    "The integrand %s was not decided in %s: implementation incomplete (%s).",
                    fs ? fs : "?", xs ? xs : "?", why ? why : "?");
}

/* The message tag of an announcement kind (integrate_announce_kind): 0
 * incomplete, 1 and 2 tragerclass, 3 tragerfail. */
static const char* intg_incomplete_kind_tag(int kind) {
    return kind == 3 ? "tragerfail" : kind ? "tragerclass" : "incomplete";
}

static void intg_incomplete_message(const char* fs, const char* xs, const char* why) {
    intg_incomplete_message_kind(fs, xs, why, 0);
}

/* Nesting depth of the DEFINITE driver (integrate_definite_scoped).
 *
 * Integrate::nonelem says that an ANTIDERIVATIVE is not elementary, so it is a
 * statement about indefinite integrals only and a definite call never makes it.
 * A definite integral first tries an indefinite antiderivative (Newton-Leibniz),
 * and that probe runs a complete top-level indefinite cascade (depth 0 -> 1 -> 0)
 * whose exit would flush a held Integrate::nonelem.  Whatever the probe proved,
 * the definite call's answer does not depend on it: a later DEFINITE stage
 * (differentiation under the integral sign, Mellin, contour residues, Glasser,
 * ...) may still answer, as
 * Integrate[Log[1 + a^2 x^2]/(1 + x^2), {x, 0, Infinity}, Assumptions -> a > 0]
 * = Pi Log[1 + a] does, and when none does the definite integral is simply
 * returned unevaluated -- a definite integral of an integrand with no elementary
 * antiderivative is not thereby out of reach (Integrate[Exp[-x^2],
 * {x, -Infinity, Infinity}] = Sqrt[Pi]).  The message is not cosmetic either: it
 * marks the evaluation as failed, so Check[] would return its failure branch for
 * a call that merely stayed unevaluated.  While this is > 0 every
 * Integrate::nonelem the probes produce is therefore DROPPED (Integrate::incomplete
 * likewise, see integrate_announce_kind and the cascade exit). */
static int   g_integrate_definite_depth = 0;

static void intg_nonelem_pending_flush(void) {
    /* Inside a definite integral: never said (see g_integrate_definite_depth). */
    if (g_integrate_definite_depth == 0
        && g_integrate_nonelem_pending_f && g_integrate_nonelem_pending_x)
        mth_message("Integrate", "nonelem",
                    "The integrand %s has no antiderivative elementary in %s.",
                    g_integrate_nonelem_pending_f, g_integrate_nonelem_pending_x);
    intg_nonelem_pending_clear();
}

static Expr* integrate_definite(Expr* res);

/* ---- exponent normal form (integrate_definite_scoped) ---- */
static bool ies_has(const Expr* e, const Expr* x) {
    if (expr_eq(e, x)) return true;
    if (e->type != EXPR_FUNCTION) return false;
    if (ies_has(e->data.function.head, x)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (ies_has(e->data.function.args[i], x)) return true;
    return false;
}
static bool ies_is_exp(const Expr* e) {
    return head_is(e, SYM_Power) && e->data.function.arg_count == 2
        && e->data.function.args[0]->type == EXPR_SYMBOL
        && e->data.function.args[0]->data.symbol.name == SYM_E;
}
/* A copy of e with every exponent of E expanded (unevaluated rebuild). */
static Expr* ies_expand_exponents(const Expr* e) {
    if (e->type != EXPR_FUNCTION) return expr_copy((Expr*)e);
    size_t n = e->data.function.arg_count;
    Expr** a = malloc(sizeof(Expr*) * (n ? n : 1));
    for (size_t i = 0; i < n; i++) a[i] = ies_expand_exponents(e->data.function.args[i]);
    if (ies_is_exp(e)) {
        Expr* ex = expr_new_function(expr_new_symbol(SYM_Expand), (Expr*[]){ a[1] }, 1);
        a[1] = evaluate(ex);
        expr_free(ex);
    }
    Expr* r = expr_new_function(expr_copy(e->data.function.head), a, n);
    free(a);
    return r;
}
/* {K, g} with f == K g: exponents expanded, and the x-free part c of each
 * top-level E^(c + p(x)) moved into K = prod E^c.  NULL if nothing to split. */
static Expr* intg_exponent_split(const Expr* f, const Expr* x) {
    Expr* g0 = ies_expand_exponents(f);
    Expr* g = evaluate(g0);
    expr_free(g0);
    if (!g) return NULL;
    size_t nf = head_is(g, SYM_Times) ? g->data.function.arg_count : 1;
    Expr* const* fa = head_is(g, SYM_Times) ? g->data.function.args : &g;
    Expr** gk = malloc(sizeof(Expr*) * nf);
    Expr** kk = malloc(sizeof(Expr*) * nf);
    size_t nk = 0;
    for (size_t i = 0; i < nf; i++) {
        const Expr* t = fa[i];
        if (ies_is_exp(t) && head_is(t->data.function.args[1], SYM_Plus)) {
            const Expr* p = t->data.function.args[1];
            size_t np = p->data.function.arg_count, nc = 0, nv = 0;
            Expr** cv = malloc(sizeof(Expr*) * np);
            Expr** vv = malloc(sizeof(Expr*) * np);
            for (size_t j = 0; j < np; j++) {
                Expr* pj = expr_copy(p->data.function.args[j]);
                if (ies_has(pj, x)) vv[nv++] = pj; else cv[nc++] = pj;
            }
            if (nc > 0 && nv > 0) {
                kk[nk++] = expr_new_function(expr_new_symbol(SYM_Power), (Expr*[]){
                    expr_new_symbol(SYM_E), expr_new_function(expr_new_symbol(SYM_Plus), cv, nc) }, 2);
                gk[i] = expr_new_function(expr_new_symbol(SYM_Power), (Expr*[]){
                    expr_new_symbol(SYM_E), expr_new_function(expr_new_symbol(SYM_Plus), vv, nv) }, 2);
            } else {
                for (size_t j = 0; j < nc; j++) expr_free(cv[j]);
                for (size_t j = 0; j < nv; j++) expr_free(vv[j]);
                gk[i] = expr_copy((Expr*)t);
            }
            free(cv); free(vv);
        } else {
            gk[i] = expr_copy((Expr*)t);
        }
    }
    expr_free(g);
    Expr* gt = expr_new_function(expr_new_symbol(SYM_Times), gk, nf);
    Expr* gv = evaluate(gt);
    expr_free(gt);
    Expr* kt = expr_new_function(expr_new_symbol(SYM_Times), kk, nk);
    Expr* kv = evaluate(kt);
    expr_free(kt);
    free(gk); free(kk);
    return expr_new_function(expr_new_symbol(SYM_List), (Expr*[]){ kv, gv }, 2);
}

/* ---- variable-free factors out of a definite integral (issue #270) ----
 *
 * exp(A + B) = exp(A) exp(B): the part A of an exponent that is free of every
 * integration variable, found at any depth of the exponent as written (a sum,
 * and a variable-free multiple of a sum: -Pi ((x - 6)^2 + (y - 3)^2) gives
 * A = -Pi (y - 3)^2 and B = -Pi (x - 6)^2, without expanding either), moves
 * into a constant factor with the variable-free factors of the integrand.
 * The cascade then sees the integrand with no constant in it: the stages that
 * complete a square, read a Mellin exponent or take limits at the endpoints
 * never carry the parameters of the constant through their algebra. */
static bool ixs_free(const Expr* e, Expr* const* vars, size_t nv) {
    for (size_t i = 0; i < nv; i++) if (ies_has(e, vars[i])) return false;
    return true;
}

/* u = A + B with A variable-free; *A, *B owned (unevaluated sums). */
static void ixs_split_exponent(const Expr* u, Expr* const* vars, size_t nv, Expr** A, Expr** B) {
    if (ixs_free(u, vars, nv)) { *A = expr_copy((Expr*)u); *B = expr_new_integer(0); return; }
    if (head_is(u, SYM_Plus)) {
        size_t n = u->data.function.arg_count;
        Expr** as = malloc(n * sizeof(Expr*));
        Expr** bs = malloc(n * sizeof(Expr*));
        for (size_t i = 0; i < n; i++)
            ixs_split_exponent(u->data.function.args[i], vars, nv, &as[i], &bs[i]);
        *A = expr_new_function(expr_new_symbol(SYM_Plus), as, n);
        *B = expr_new_function(expr_new_symbol(SYM_Plus), bs, n);
        free(as); free(bs);
        return;
    }
    if (head_is(u, SYM_Times)) {
        /* c * inner, c variable-free and exactly one dependent factor */
        size_t n = u->data.function.arg_count, dep = n, ndep = 0;
        for (size_t i = 0; i < n; i++)
            if (!ixs_free(u->data.function.args[i], vars, nv)) { dep = i; ndep++; }
        if (ndep == 1) {
            Expr *a1, *b1;
            ixs_split_exponent(u->data.function.args[dep], vars, nv, &a1, &b1);
            Expr** as = malloc(n * sizeof(Expr*));
            Expr** bs = malloc(n * sizeof(Expr*));
            for (size_t i = 0; i < n; i++) {
                as[i] = i == dep ? a1 : expr_copy(u->data.function.args[i]);
                bs[i] = i == dep ? b1 : expr_copy(u->data.function.args[i]);
            }
            *A = expr_new_function(expr_new_symbol(SYM_Times), as, n);
            *B = expr_new_function(expr_new_symbol(SYM_Times), bs, n);
            free(as); free(bs);
            return;
        }
    }
    *A = expr_new_integer(0);
    *B = expr_copy((Expr*)u);
}

/* {K, g} with f == K g, K the variable-free factors of f and of its
 * exponentials' exponents, or NULL when there is nothing to move. */
static Expr* intg_extract_constant_factor(const Expr* f, Expr* const* vars, size_t nv) {
    if (ixs_free(f, vars, nv)) return NULL;
    size_t nf = head_is(f, SYM_Times) ? f->data.function.arg_count : 1;
    Expr* const* fa = head_is(f, SYM_Times) ? f->data.function.args : (Expr* const*)&f;
    Expr** ks = malloc(nf * sizeof(Expr*));
    Expr** gs = malloc(nf * sizeof(Expr*));
    size_t nk = 0, ng = 0;
    for (size_t i = 0; i < nf; i++) {
        const Expr* t = fa[i];
        /* an explicit number stays with the integrand: 2 x integrates to x^2,
         * not 2 (x^2/2) */
        bool number = t->type == EXPR_INTEGER || t->type == EXPR_BIGINT || t->type == EXPR_REAL
                   || head_is(t, SYM_Rational) || head_is(t, SYM_Complex);
        if (number) { gs[ng++] = expr_copy((Expr*)t); continue; }
        if (ixs_free(t, vars, nv)) { ks[nk++] = expr_copy((Expr*)t); continue; }
        if (ies_is_exp(t)) {
            Expr *A, *B;
            ixs_split_exponent(t->data.function.args[1], vars, nv, &A, &B);
            Expr* Av = eval_and_free(A);
            if (Av && !(Av->type == EXPR_INTEGER && Av->data.integer == 0)) {
                ks[nk++] = expr_new_function(expr_new_symbol(SYM_Power),
                               (Expr*[]){ expr_new_symbol(SYM_E), Av }, 2);
                gs[ng++] = expr_new_function(expr_new_symbol(SYM_Power),
                               (Expr*[]){ expr_new_symbol(SYM_E), B }, 2);
                continue;
            }
            if (Av) expr_free(Av);
            expr_free(B);
        }
        gs[ng++] = expr_copy((Expr*)t);
    }
    if (nk == 0) { for (size_t i = 0; i < ng; i++) expr_free(gs[i]); free(ks); free(gs); return NULL; }
    Expr* K = eval_and_free(expr_new_function(expr_new_symbol(SYM_Times), ks, nk));
    Expr* g = eval_and_free(expr_new_function(expr_new_symbol(SYM_Times), gs, ng));
    free(ks); free(gs);
    if (!K || !g || (K->type == EXPR_INTEGER && K->data.integer == 1) || ixs_free(g, vars, nv)) {
        if (K) expr_free(K);
        if (g) expr_free(g);
        return NULL;
    }
    return expr_new_function(expr_new_symbol(SYM_List), (Expr*[]){ K, g }, 2);
}

/* ---- symbolic bounds over a rational integrand's real poles ---- */
static Expr* isb_f(const char* h, size_t n, Expr** a) {
    return expr_new_function(expr_new_symbol(h), a, n);
}
static Expr* isb_ev(const char* h, size_t n, Expr** a) { return eval_and_free(isb_f(h, n, a)); }
static bool isb_true(const Expr* e) { return e && e->type == EXPR_SYMBOL && e->data.symbol.name == SYM_True; }

/* The real singular points of an elementary f, as "targets": expressions u
 * whose real zeros (and real poles) are the points where f is not analytic on
 * the real line.  A pole of f is a zero of the base of a negative power; a
 * branch point is a zero of a radicand (non-integer power) or of a Log
 * argument, or u = +/-1 under ArcSin/ArcCos/ArcTanh.  Off those points, along
 * the real line, f is continuous (a Log or a radical of a negative real is on
 * its cut but continuous along it).  Returns false for anything outside the
 * recognised set (Tan, a symbolic exponent, a power of x to an x-power), so
 * the caller declines rather than miss a singular point. */
static bool isb_push(Expr*** z, size_t* n, size_t* cap, Expr* u) {
    if (*n == *cap) {
        *cap = *cap ? 2 * *cap : 8;
        *z = realloc(*z, *cap * sizeof(Expr*));
    }
    (*z)[(*n)++] = u;
    return true;
}
static bool isb_sing_targets(const Expr* e, const Expr* x, Expr*** z, size_t* n, size_t* cap) {
    if (!ies_has(e, x)) return true;
    if (e->type != EXPR_FUNCTION) return e->type == EXPR_SYMBOL;   /* x itself */
    size_t na = e->data.function.arg_count;
    Expr* const* a = e->data.function.args;
    if (head_is(e, SYM_Plus) || head_is(e, SYM_Times)) {
        for (size_t i = 0; i < na; i++)
            if (!isb_sing_targets(a[i], x, z, n, cap)) return false;
        return true;
    }
    if (head_is(e, SYM_Power) && na == 2) {
        if (!ies_has(a[0], x)) return isb_sing_targets(a[1], x, z, n, cap);  /* c^g(x) */
        if (ies_has(a[1], x)) return false;
        const Expr* k = a[1];
        bool int_pos = k->type == EXPR_INTEGER && k->data.integer > 0;
        bool num = k->type == EXPR_INTEGER || k->type == EXPR_REAL ||
                   head_is(k, SYM_Rational);
        if (!num) return false;
        if (!int_pos) isb_push(z, n, cap, expr_copy(a[0]));
        return isb_sing_targets(a[0], x, z, n, cap);
    }
    if (na != 1) return false;
    if (head_is(e, SYM_Log)) {
        isb_push(z, n, cap, expr_copy(a[0]));
        return isb_sing_targets(a[0], x, z, n, cap);
    }
    if (head_is(e, SYM_ArcSin) || head_is(e, SYM_ArcCos) || head_is(e, SYM_ArcTanh)) {
        isb_push(z, n, cap, isb_ev("Plus", 2, (Expr*[]){ expr_copy(a[0]), expr_new_integer(-1) }));
        isb_push(z, n, cap, isb_ev("Plus", 2, (Expr*[]){ expr_copy(a[0]), expr_new_integer(1) }));
        return isb_sing_targets(a[0], x, z, n, cap);
    }
    if (head_is(e, SYM_Sin) || head_is(e, SYM_Cos) || head_is(e, SYM_Sinh) ||
        head_is(e, SYM_Cosh) || head_is(e, SYM_ArcTan) || head_is(e, SYM_ArcSinh) ||
        head_is(e, SYM_Erf))
        return isb_sing_targets(a[0], x, z, n, cap);
    return false;
}

/* Is p a polynomial in x whose only variable is x (or a constant)? */
static bool isb_numeric_poly(const Expr* p, const Expr* x) {
    Expr* pq = isb_ev("PolynomialQ", 2, (Expr*[]){ expr_copy((Expr*)p), expr_copy((Expr*)x) });
    Expr* vars = isb_ev("Variables", 1, (Expr*[]){ expr_copy((Expr*)p) });
    bool ok = isb_true(pq) && head_is(vars, SYM_List) &&
              (vars->data.function.arg_count == 0 ||
               (vars->data.function.arg_count == 1 && expr_eq(vars->data.function.args[0], x)));
    expr_free(pq); expr_free(vars);
    return ok;
}

/* The distinct real singular points of f in x (see isb_sing_targets), as an
 * evaluated List of exact reals; NULL when f is outside the recognised set or
 * a target is not rational in x with numeric coefficients. */
static Expr* isb_singular_points(const Expr* f, const Expr* x) {
    Expr** z = NULL; size_t n = 0, cap = 0;
    bool ok = isb_sing_targets(f, x, &z, &n, &cap);
    Expr** pts = NULL; size_t np = 0, pcap = 0;
    for (size_t i = 0; i < n; i++) {
        if (ok) {
            Expr* tg  = isb_ev("Together", 1, (Expr*[]){ expr_copy(z[i]) });
            Expr* nd[2] = { isb_ev("Numerator", 1, (Expr*[]){ expr_copy(tg) }),
                            isb_ev("Denominator", 1, (Expr*[]){ tg }) };
            for (int q = 0; q < 2; q++) {
                if (ok && !isb_numeric_poly(nd[q], x)) ok = false;
                if (ok && ies_has(nd[q], x)) {
                    Expr* eq = isb_f("Equal", 2, (Expr*[]){ expr_copy(nd[q]), expr_new_integer(0) });
                    Expr* sol = isb_ev("Solve", 3, (Expr*[]){ eq, expr_copy((Expr*)x),
                                                               expr_new_symbol(SYM_Reals) });
                    if (!head_is(sol, SYM_List)) ok = false;
                    else if (sol->data.function.arg_count > 0) {
                        Expr* r = isb_ev("ReplaceAll", 2, (Expr*[]){ expr_copy((Expr*)x), sol });
                        sol = NULL;
                        if (!head_is(r, SYM_List)) ok = false;
                        else for (size_t j = 0; j < r->data.function.arg_count; j++)
                            isb_push(&pts, &np, &pcap, expr_copy(r->data.function.args[j]));
                        expr_free(r);
                    }
                    if (sol) expr_free(sol);
                }
                expr_free(nd[q]);
            }
        }
        expr_free(z[i]);
    }
    free(z);
    Expr* out = NULL;
    if (ok) {
        Expr* l = expr_new_function(expr_new_symbol(SYM_List), pts, np);
        out = isb_ev("DeleteDuplicates", 1, (Expr*[]){ l });
    } else {
        for (size_t i = 0; i < np; i++) expr_free(pts[i]);
    }
    free(pts);
    return out;
}

/* Integrate[f, {x, a, b}] with a symbolic bound and an elementary f whose
 * real singular points (poles and branch points, isb_singular_points) are
 * numeric: the answer depends on where a and b lie against those points
 * p1 < ... < pk, so the integral is taken under
 * the assumption that both bounds lie in one gap (pj, pj+1), and the answer
 * proved on most gaps is returned with the condition that names them:
 * Integrate[1/x, {x, a, b}] is ConditionalExpression[-Log[a] + Log[b],
 * (a < 0 && b < 0) || (a > 0 && b > 0)] (audit Integrate#5: it stayed
 * unevaluated), and Integrate[Log[x], {x, 2, t}] is
 * ConditionalExpression[2 - t - 2 Log[2] + t Log[t], t > 0] (#181).  A gap's
 * answer joins another's only when Simplify under that gap's condition proves
 * the difference 0.  NULL when nothing applies. */
static Expr* integrate_symbolic_bounds_conditional(Expr* res) {
    if (res->data.function.arg_count != 2) return NULL;
    Expr* spec = res->data.function.args[1];
    if (!head_is(spec, SYM_List) || spec->data.function.arg_count != 3) return NULL;
    Expr* f = res->data.function.args[0];
    Expr* x = spec->data.function.args[0];
    Expr* bd[2] = { spec->data.function.args[1], spec->data.function.args[2] };
    if (x->type != EXPR_SYMBOL) return NULL;
    bool sym[2];
    double num[2] = { 0.0, 0.0 };
    for (int k = 0; k < 2; k++) {
        if (ies_has(bd[k], x)) return NULL;
        Expr* nq = isb_ev("NumericQ", 1, (Expr*[]){ expr_copy(bd[k]) });
        sym[k] = !isb_true(nq);
        expr_free(nq);
        if (!sym[k]) {
            Expr* nv = isb_ev("N", 1, (Expr*[]){ expr_copy(bd[k]) });
            bool ok = nv && nv->type == EXPR_REAL;
            if (ok) num[k] = nv->data.real;
            expr_free(nv);
            if (!ok) return NULL;                    /* complex or infinite bound */
        } else if (bd[k]->type != EXPR_SYMBOL) {
            return NULL;                             /* only a bare symbol bound */
        }
    }
    if (!sym[0] && !sym[1]) return NULL;
    for (int k = 0; k < 2; k++)
        if (sym[k] && ies_has(f, bd[k])) return NULL;
    /* f's real singular points: the poles of a rational f, and the branch
     * points of an elementary one (Log[x] on {2, t} splits at 0). */
    Expr* roots = isb_singular_points(f, x);
    if (!roots) return NULL;
    if (!head_is(roots, SYM_List) || roots->data.function.arg_count == 0 ||
        roots->data.function.arg_count > 4) { expr_free(roots); return NULL; }
    size_t k = roots->data.function.arg_count;
    Expr* sorted = isb_ev("SortBy", 2, (Expr*[]){ roots, expr_new_symbol(SYM_N) });
    if (!head_is(sorted, SYM_List) || sorted->data.function.arg_count != k) { expr_free(sorted); return NULL; }
    double pv[4];
    for (size_t i = 0; i < k; i++) {
        Expr* nv = isb_ev("N", 1, (Expr*[]){ expr_copy(sorted->data.function.args[i]) });
        bool ok = nv && nv->type == EXPR_REAL;
        if (ok) pv[i] = nv->data.real;
        expr_free(nv);
        if (!ok) { expr_free(sorted); return NULL; }
    }
    /* Gap j is (p_j, p_{j+1}), p_0 = -oo, p_{k+1} = +oo. */
    size_t ng = k + 1;
    Expr** cond = calloc(ng, sizeof(Expr*));
    Expr** val  = calloc(ng, sizeof(Expr*));
    for (size_t j = 0; j < ng; j++) {
        bool fits = true;
        for (int q = 0; q < 2 && fits; q++)
            /* closed: a numeric bound on a singular point (Log[x] on {0, t})
             * is an improper endpoint of both neighbouring gaps */
            if (!sym[q]) fits = (j == 0 || num[q] >= pv[j - 1]) && (j == k || num[q] <= pv[j]);
        if (!fits) continue;
        Expr* cs[4]; size_t nc = 0;
        for (int q = 0; q < 2; q++) {
            if (!sym[q]) continue;
            if (j > 0)  cs[nc++] = isb_f("Greater", 2, (Expr*[]){ expr_copy(bd[q]), expr_copy(sorted->data.function.args[j - 1]) });
            if (j < k)  cs[nc++] = isb_f("Less", 2, (Expr*[]){ expr_copy(bd[q]), expr_copy(sorted->data.function.args[j]) });
        }
        Expr* c = (nc == 1) ? cs[0] : isb_f("And", nc, cs);
        Expr* opt = isb_f("Rule", 2, (Expr*[]){ expr_new_symbol(SYM_Assumptions), expr_copy(c) });
        /* Quiet: a gap where the integral diverges is not the user's answer. */
        Expr* r = isb_ev("Quiet", 1, (Expr*[]){
                      isb_f("Integrate", 3, (Expr*[]){ expr_copy(f), expr_copy(spec), opt }) });
        if (!r || head_is(r, SYM_Integrate) || ies_has(r, x) ||
            head_is(r, SYM_ConditionalExpression)) {
            if (r) expr_free(r);
            expr_free(c);
            continue;
        }
        cond[j] = c;
        val[j] = r;
    }
    expr_free(sorted);
    /* The candidate answer proved on the most gaps; ties go to the higher gap. */
    Expr* out = NULL;
    size_t best = ng, best_cover = 0;
    bool* covers = calloc(ng * ng, sizeof(bool));
    for (size_t i = ng; i-- > 0;) {
        if (!val[i]) continue;
        size_t cover = 0;
        for (size_t j = 0; j < ng; j++) {
            if (!val[j]) continue;
            bool same = (i == j) || expr_eq(val[i], val[j]);
            if (!same) {
                Expr* d = isb_f("Plus", 2, (Expr*[]){ expr_copy(val[i]),
                              isb_f("Times", 2, (Expr*[]){ expr_new_integer(-1), expr_copy(val[j]) }) });
                Expr* z = isb_ev("Simplify", 2, (Expr*[]){ d, expr_copy(cond[j]) });
                same = z && z->type == EXPR_INTEGER && z->data.integer == 0;
                expr_free(z);
            }
            covers[i * ng + j] = same;
            if (same) cover++;
        }
        if (cover > best_cover) { best_cover = cover; best = i; }
    }
    if (best < ng) {
        Expr** cs = malloc(sizeof(Expr*) * ng);
        size_t nc = 0;
        for (size_t j = 0; j < ng; j++)
            if (covers[best * ng + j]) cs[nc++] = expr_copy(cond[j]);
        Expr* c = (nc == 1) ? cs[0] : isb_f("Or", nc, cs);
        free(cs);
        out = isb_ev("ConditionalExpression", 2, (Expr*[]){ expr_copy(val[best]), c });
    }
    for (size_t j = 0; j < ng; j++) { if (cond[j]) expr_free(cond[j]); if (val[j]) expr_free(val[j]); }
    free(cond); free(val); free(covers);
    return out;
}

/* ---- symbolic bounds that occur in the integrand: rescale to [0, 1] ---- */

/* g rational in u with numeric coefficients, with no real zero or pole in the
 * open interval (0, 1): +1 or -1 by its sign there, 0 otherwise. */
static int isb_unit_sign(const Expr* g, const Expr* u) {
    Expr* tg = isb_ev("Together", 1, (Expr*[]){ expr_copy((Expr*)g) });
    Expr* nd[2] = { isb_ev("Numerator", 1, (Expr*[]){ expr_copy(tg) }),
                    isb_ev("Denominator", 1, (Expr*[]){ tg }) };
    bool ok = true;
    for (int q = 0; q < 2 && ok; q++) {
        if (!isb_numeric_poly(nd[q], u)) { ok = false; break; }
        if (!ies_has(nd[q], u)) continue;
        Expr* eq = isb_f("Equal", 2, (Expr*[]){ expr_copy(nd[q]), expr_new_integer(0) });
        Expr* sol = isb_ev("Solve", 3, (Expr*[]){ eq, expr_copy((Expr*)u), expr_new_symbol(SYM_Reals) });
        if (!head_is(sol, SYM_List)) { expr_free(sol); ok = false; break; }
        if (sol->data.function.arg_count == 0) { expr_free(sol); continue; }
        Expr* r = isb_ev("N", 1, (Expr*[]){
                      isb_ev("ReplaceAll", 2, (Expr*[]){ expr_copy((Expr*)u), sol }) });
        if (!head_is(r, SYM_List)) ok = false;
        /* a zero or pole strictly inside (0, 1) changes the sign; one at an
         * endpoint does not */
        for (size_t j = 0; ok && j < r->data.function.arg_count; j++) {
            const Expr* v = r->data.function.args[j];
            if (v->type == EXPR_INTEGER) continue;
            if (v->type != EXPR_REAL ||
                (v->data.real > 1e-12 && v->data.real < 1.0 - 1e-12)) ok = false;
        }
        if (r) expr_free(r);
    }
    expr_free(nd[0]); expr_free(nd[1]);
    if (!ok) return 0;
    Expr* mid = isb_ev("N", 1, (Expr*[]){ isb_ev("ReplaceAll", 2, (Expr*[]){ expr_copy((Expr*)g),
                    isb_f("Rule", 2, (Expr*[]){ expr_copy((Expr*)u), isb_ev("Rational", 2,
                        (Expr*[]){ expr_new_integer(1), expr_new_integer(2) }) }) }) });
    int sg = 0;
    if (mid && mid->type == EXPR_REAL) sg = mid->data.real > 0 ? 1 : (mid->data.real < 0 ? -1 : 0);
    else if (mid && mid->type == EXPR_INTEGER) sg = mid->data.integer > 0 ? 1 : (mid->data.integer < 0 ? -1 : 0);
    if (mid) expr_free(mid);
    return sg;
}

/* A copy of e (an integrand in u on [0, 1]) with each radical and Log split
 * into its u-free and u-dependent parts: (c g)^r = c^r g^r and
 * Log[c g] = Log[c] + Log[g], where g, the u-dependent factors of the factored
 * argument, is a rational function of u that keeps one sign on (0, 1) (taken
 * positive by moving a -1 into c).  Both identities hold for principal values
 * whenever g > 0, whatever c is, complex included. */
static Expr* isb_split_params(const Expr* e, const Expr* u) {
    if (e->type != EXPR_FUNCTION) return expr_copy((Expr*)e);
    size_t n = e->data.function.arg_count;
    Expr** a = malloc(sizeof(Expr*) * (n ? n : 1));
    for (size_t i = 0; i < n; i++) a[i] = isb_split_params(e->data.function.args[i], u);
    Expr* r = expr_new_function(expr_copy(e->data.function.head), a, n);
    free(a);
    bool is_pow = head_is(r, SYM_Power) && n == 2 && !ies_has(r->data.function.args[1], u) &&
                  (head_is(r->data.function.args[1], SYM_Rational) ||
                   r->data.function.args[1]->type == EXPR_REAL);
    bool is_log = head_is(r, SYM_Log) && n == 1;
    if (!is_pow && !is_log) return r;
    Expr* base = r->data.function.args[0];
    if (!ies_has(base, u)) return r;
    Expr* fac = isb_ev("Factor", 1, (Expr*[]){ expr_copy(base) });
    size_t nf = head_is(fac, SYM_Times) ? fac->data.function.arg_count : 1;
    Expr* const* fa = head_is(fac, SYM_Times) ? fac->data.function.args : &fac;
    Expr** cs = malloc(sizeof(Expr*) * (nf + 1));
    Expr** gs = malloc(sizeof(Expr*) * nf);
    size_t nc = 0, ng = 0;
    for (size_t i = 0; i < nf; i++)
        if (ies_has(fa[i], u)) gs[ng++] = expr_copy(fa[i]); else cs[nc++] = expr_copy(fa[i]);
    expr_free(fac);
    Expr* g = isb_ev("Times", ng, gs);
    int sg = nc ? isb_unit_sign(g, u) : 0;
    if (sg == 0) {
        expr_free(g);
        for (size_t i = 0; i < nc; i++) expr_free(cs[i]);
        free(cs); free(gs);
        return r;
    }
    if (sg < 0) {
        g = isb_ev("Times", 2, (Expr*[]){ expr_new_integer(-1), g });
        cs[nc++] = expr_new_integer(-1);
    }
    Expr* c = isb_ev("Times", nc, cs);
    free(cs); free(gs);
    Expr* out;
    if (is_pow) {
        Expr* k = r->data.function.args[1];
        out = isb_ev("Times", 2, (Expr*[]){
                  isb_ev("Power", 2, (Expr*[]){ c, expr_copy(k) }),
                  isb_ev("Power", 2, (Expr*[]){ g, expr_copy(k) }) });
    } else {
        out = isb_ev("Plus", 2, (Expr*[]){ isb_ev("Log", 1, (Expr*[]){ c }),
                                           isb_ev("Log", 1, (Expr*[]){ g }) });
    }
    expr_free(r);
    return out;
}

/* Is e, after the parameters are split off, free of every symbol but u and the
 * numeric constants -- does it evaluate to a number at a sample u? */
static bool isb_u_only(const Expr* e, const Expr* u) {
    Expr* at = isb_ev("ReplaceAll", 2, (Expr*[]){ expr_copy((Expr*)e),
                   isb_f("Rule", 2, (Expr*[]){ expr_copy((Expr*)u), isb_ev("Rational", 2,
                       (Expr*[]){ expr_new_integer(3), expr_new_integer(7) }) }) });
    Expr* nq = isb_ev("NumericQ", 1, (Expr*[]){ at });
    bool ok = isb_true(nq);
    expr_free(nq);
    return ok;
}

/* Integrate[f, {x, a, b}] with a symbolic bound whose symbols occur in f:
 * Integrate[Sqrt[s^2 - x^2], {x, 0, s}] (#181).  The substitution
 * x = a + (b - a) u maps the segment onto [0, 1] -- an identity for the
 * integral along the straight path, whatever a and b are -- and
 * isb_split_params separates the parameters out of each radical and Log.  If
 * every term of the result is then K(params) k(u) with k free of parameters,
 * the answer is the sum of K times the parameter-free definite integrals of k
 * on [0, 1], valid for every value of the parameters: (Pi s Sqrt[s^2])/4
 * here, as the reference gives.  NULL when a term will not separate. */
static Expr* integrate_symbolic_bounds_rescale(Expr* res) {
    if (res->data.function.arg_count != 2) return NULL;
    Expr* spec = res->data.function.args[1];
    if (!head_is(spec, SYM_List) || spec->data.function.arg_count != 3) return NULL;
    Expr* f = res->data.function.args[0];
    Expr* x = spec->data.function.args[0];
    Expr* a = spec->data.function.args[1];
    Expr* b = spec->data.function.args[2];
    if (x->type != EXPR_SYMBOL || ies_has(a, x) || ies_has(b, x)) return NULL;
    /* some bound symbol occurs in f, and neither bound is infinite */
    Expr* vars = isb_ev("Variables", 1, (Expr*[]){
                     isb_f("List", 2, (Expr*[]){ expr_copy(a), expr_copy(b) }) });
    bool shared = false;
    for (size_t i = 0; head_is(vars, SYM_List) && i < vars->data.function.arg_count; i++)
        if (ies_has(f, vars->data.function.args[i])) shared = true;
    expr_free(vars);
    if (!shared) return NULL;
    for (int q = 0; q < 2; q++) {
        Expr* fin = isb_ev("FreeQ", 2, (Expr*[]){ expr_copy(q ? b : a),
                                                 expr_new_symbol(SYM_DirectedInfinity) });
        bool ok = isb_true(fin);
        expr_free(fin);
        if (!ok) return NULL;
    }
    Expr* u = expr_new_symbol("Integrate`ISBPrivate`u");
    Expr* len = isb_ev("Plus", 2, (Expr*[]){ expr_copy(b),
                    isb_ev("Times", 2, (Expr*[]){ expr_new_integer(-1), expr_copy(a) }) });
    Expr* xs = isb_ev("Plus", 2, (Expr*[]){ expr_copy(a),
                    isb_ev("Times", 2, (Expr*[]){ expr_copy(len), expr_copy(u) }) });
    Expr* h0 = isb_ev("Times", 2, (Expr*[]){ len,
                    isb_ev("ReplaceAll", 2, (Expr*[]){ expr_copy(f),
                        isb_f("Rule", 2, (Expr*[]){ expr_copy(x), xs }) }) });
    Expr* h1 = isb_split_params(h0, u);
    expr_free(h0);
    Expr* h = isb_ev("Expand", 1, (Expr*[]){ h1 });
    size_t nt = head_is(h, SYM_Plus) ? h->data.function.arg_count : 1;
    Expr* const* ts = head_is(h, SYM_Plus) ? h->data.function.args : &h;
    Expr** parts = malloc(sizeof(Expr*) * nt);
    size_t np = 0;
    bool ok = true;
    Expr* range = isb_f("List", 3, (Expr*[]){ expr_copy(u), expr_new_integer(0), expr_new_integer(1) });
    for (size_t i = 0; i < nt && ok; i++) {
        const Expr* t = ts[i];
        size_t nf = head_is(t, SYM_Times) ? t->data.function.arg_count : 1;
        Expr* const* fa = head_is(t, SYM_Times) ? t->data.function.args : (Expr* const*)&t;
        Expr** ks = malloc(sizeof(Expr*) * nf);
        Expr** gs = malloc(sizeof(Expr*) * nf);
        size_t nk = 0, ng = 0;
        for (size_t j = 0; j < nf; j++)
            if (ies_has(fa[j], u)) gs[ng++] = expr_copy(fa[j]); else ks[nk++] = expr_copy(fa[j]);
        Expr* K = isb_ev("Times", nk, ks);
        Expr* g = isb_ev("Times", ng, gs);
        free(ks); free(gs);
        if (!isb_u_only(g, u)) { ok = false; expr_free(K); expr_free(g); break; }
        Expr* I = isb_ev("Integrate", 2, (Expr*[]){ g, expr_copy(range) });
        if (!I || ies_has(I, u) ||
            head_is(I, SYM_ConditionalExpression) || !isb_u_only(I, u)) {
            ok = false; expr_free(K); if (I) expr_free(I); break;
        }
        parts[np++] = isb_ev("Times", 2, (Expr*[]){ K, I });
    }
    expr_free(range);
    expr_free(h);
    expr_free(u);
    Expr* out = NULL;
    if (ok) out = isb_ev("Plus", np, parts);
    else for (size_t i = 0; i < np; i++) expr_free(parts[i]);
    free(parts);
    return out;
}

/* Does a definite call carry Method -> m with m other than "Automatic"?  (Its
 * options trail the range specs; integrate_definite validates them.) */
static int integrate_definite_method_pinned(const Expr* res) {
    for (size_t i = 2; i < res->data.function.arg_count; i++) {
        const Expr* o = res->data.function.args[i];
        if (option_lhs_is((Expr*)o, SYM_Method)) {
            const Expr* v = o->data.function.args[1];
            return !(v->type == EXPR_STRING && strcmp(v->data.string, "Automatic") == 0) &&
                   !(v->type == EXPR_SYMBOL && v->data.symbol.name == SYM_Automatic);
        }
    }
    return 0;
}

/* integrate_definite, bracketed by the definite depth that silences
 * Integrate::nonelem (see g_integrate_definite_depth). */
/* True when `e` is +-Infinity (the symbol or DirectedInfinity[+-1]). */
static bool intg_is_infinite_bound(const Expr* e) {
    if (!e) return false;
    if (e->type == EXPR_SYMBOL) return e->data.symbol.name == SYM_Infinity;
    return e->type == EXPR_FUNCTION && e->data.function.head->type == EXPR_SYMBOL &&
           e->data.function.head->data.symbol.name == SYM_DirectedInfinity;
}

static bool integ_mentions_integrate(const Expr* e);
static Expr* integrate_definite_scoped(Expr* res);

/* Decimal coefficients on an infinite range: the residue / symmetry / limit
 * machinery tests poles and terms for exact zero, which a float pole such as
 * Sqrt[-1.5] never satisfies (Integrate[1/(x^2+1.5), {x,-Infinity,Infinity}]
 * came back 0).  Follow the exact path instead: rationalise every inexact leaf,
 * integrate the exact problem, numericalise the value.  Returns NULL when the
 * input has no inexact leaf, the range is finite, or the exact problem does not
 * close (the caller then runs the historical path). */
static Expr* integrate_definite_inexact_infinite(Expr* res) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count < 2) return NULL;
    Expr* sp = res->data.function.args[1];
    if (!head_is(sp, SYM_List) || sp->data.function.arg_count != 3) return NULL;
    if (!intg_is_infinite_bound(sp->data.function.args[1]) &&
        !intg_is_infinite_bound(sp->data.function.args[2])) return NULL;
    CommonInexactInfo info = common_scan_inexact(res);
    if (!info.has_inexact) return NULL;
    Expr* rat = common_rationalize_input(res, info.min_bits);
    if (!rat) return NULL;
    /* The rationalisation pass evaluates its result, so `rat` is normally the
     * exact VALUE already; an Integrate head means it stayed unevaluated and
     * the exact problem is run through the driver directly. */
    Expr* ex = head_is(rat, SYM_Integrate) ? integrate_definite_scoped(rat) : expr_copy(rat);
    expr_free(rat);
    if (!ex) return NULL;
    if (integ_mentions_integrate(ex)) { expr_free(ex); return NULL; }
    Expr* num = common_numericalize_result(ex, info.min_bits);
    expr_free(ex);
    return num;
}

/* ---- A limit that names the integration variable (issue #225) ----------
 *
 * The variable of a definite integral is local to its integrand (and to the
 * limits of the specs inside it), so Integrate[f[t], {t, 0, t}] is
 * Integrate[f[u], {u, 0, t}] with the t of the limit free.  Run as written, the
 * definite stages read the limit's t as the variable: the Newton-Leibniz stage
 * threw the answer away as a leaked antiderivative and an improper-integral
 * stage returned the value at an infinite limit (Integrate[E^(-t), {t, 0, t}]
 * was 1).  intg_scope_bound_vars renames such a variable to a fresh t$nnn
 * (mth_scratch_symbol, reclaimed afterwards) in the integrand and in the limits
 * of the specs it encloses; the user's Assumptions keep naming the free t. */

static bool intg_mentions_sym(const Expr* e, const char* name) {
    if (e->type == EXPR_SYMBOL) return e->data.symbol.name == name;
    if (e->type != EXPR_FUNCTION) return false;
    if (intg_mentions_sym(e->data.function.head, name)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (intg_mentions_sym(e->data.function.args[i], name)) return true;
    return false;
}

/* `e` with every occurrence of the symbol `name` replaced by `to`; a new tree
 * that shares every untouched subtree (expr_copy is a reference). */
static Expr* intg_rename_sym(Expr* e, const char* name, Expr* to) {
    if (e->type == EXPR_SYMBOL && e->data.symbol.name == name) return expr_copy(to);
    if (e->type != EXPR_FUNCTION || !intg_mentions_sym(e, name)) return expr_copy(e);
    size_t n = e->data.function.arg_count;
    Expr** a = malloc((n ? n : 1) * sizeof(Expr*));
    for (size_t i = 0; i < n; i++) a[i] = intg_rename_sym(e->data.function.args[i], name, to);
    Expr* out = expr_new_function(intg_rename_sym(e->data.function.head, name, to), a, n);
    free(a);
    return out;
}

#define INTG_MAX_RENAMED 8

/* The renames in force, innermost last, for integrate_display_form: fresh
 * name -> the user's name (both interned).  A nested definite integral may push
 * more; the depth is a TimeConstrained unwind counter. */
#define INTG_RENAME_STACK 32
static int g_intg_renamed_n = 0;
static const char* g_intg_renamed_fresh[INTG_RENAME_STACK];
static const char* g_intg_renamed_orig[INTG_RENAME_STACK];

/* The integrands moved out of their constant factor by
 * intg_extract_constant_factor, innermost last: a message about the extracted
 * integrand g names the integrand as the user gave it.  Owned copies, freed
 * when the slot is reused; the depth is a TimeConstrained unwind counter. */
#define INTG_DISP_STACK 8
static int g_intg_disp_n = 0;
static Expr* g_intg_disp_g[INTG_DISP_STACK];
static Expr* g_intg_disp_f[INTG_DISP_STACK];
static int g_intg_extracting = 0;   /* once: g has no constant factor left */

static void intg_disp_push(const Expr* g, const Expr* f) {
    if (g_intg_disp_n >= INTG_DISP_STACK) return;
    int i = g_intg_disp_n;
    if (g_intg_disp_g[i]) expr_free(g_intg_disp_g[i]);
    if (g_intg_disp_f[i]) expr_free(g_intg_disp_f[i]);
    g_intg_disp_g[i] = expr_copy((Expr*)g);
    g_intg_disp_f[i] = expr_copy((Expr*)f);
    g_intg_disp_n++;
}

Expr* integrate_display_form(Expr* e) {
    Expr* out = NULL;
    for (int i = g_intg_disp_n - 1; i >= 0 && !out; i--)
        if (g_intg_disp_g[i] && expr_eq(e, g_intg_disp_g[i])) out = expr_copy(g_intg_disp_f[i]);
    if (!out) out = expr_copy(e);
    for (int i = g_intg_renamed_n - 1; i >= 0; i--) {
        if (!intg_mentions_sym(out, g_intg_renamed_fresh[i])) continue;
        Expr* orig = expr_new_symbol(g_intg_renamed_orig[i]);
        Expr* back = intg_rename_sym(out, g_intg_renamed_fresh[i], orig);
        expr_free(orig);
        expr_free(out);
        out = back;
    }
    return out;
}

/* A copy of the definite call `res` in which each spec variable that occurs
 * in its own limits is renamed, or NULL when none does.  The fresh names are
 * stored in fresh[0..*nfresh), and the names they replace in orig[] (interned;
 * the returned call keeps the symbols alive).  A variable that an inner spec
 * binds again is left alone. */
static Expr* intg_scope_bound_vars(Expr* res, const char** fresh, const char** orig,
                                   size_t* nfresh) {
    *nfresh = 0;
    if (res->type != EXPR_FUNCTION) return NULL;
    size_t argc = res->data.function.arg_count;
    size_t ns = 0;
    while (1 + ns < argc && integrate_line_is_contour_spec(res->data.function.args[1 + ns])) ns++;
    Expr* cur = NULL;
    for (size_t k = 1; k <= ns && *nfresh < INTG_MAX_RENAMED; k++) {
        Expr* work = cur ? cur : res;
        Expr* sp = work->data.function.args[k];
        if (!head_is(sp, SYM_List) || sp->data.function.arg_count < 2) continue;
        Expr* x = sp->data.function.args[0];
        if (x->type != EXPR_SYMBOL) continue;
        const char* xn = x->data.symbol.name;
        bool in_limits = false;
        for (size_t i = 1; i < sp->data.function.arg_count && !in_limits; i++)
            in_limits = intg_mentions_sym(sp->data.function.args[i], xn);
        if (!in_limits) continue;
        bool rebound = false;
        for (size_t j = k + 1; j <= ns && !rebound; j++) {
            Expr* sj = work->data.function.args[j];
            rebound = head_is(sj, SYM_List) && sj->data.function.arg_count >= 1 &&
                      sj->data.function.args[0]->type == EXPR_SYMBOL &&
                      sj->data.function.args[0]->data.symbol.name == xn;
        }
        if (rebound) continue;
        Expr* s = mth_scratch_symbol(xn);
        Expr** a = malloc(argc * sizeof(Expr*));
        a[0] = eval_and_free(intg_rename_sym(work->data.function.args[0], xn, s));
        for (size_t j = 1; j < argc; j++) {
            Expr* sj = work->data.function.args[j];
            if (j < k || j > ns) { a[j] = expr_copy(sj); continue; }
            size_t m = sj->data.function.arg_count;
            Expr** b = malloc(m * sizeof(Expr*));
            for (size_t i = 0; i < m; i++) {
                Expr* p = sj->data.function.args[i];
                if (j == k) b[i] = i == 0 ? expr_copy(s) : expr_copy(p);
                else b[i] = i == 0 ? expr_copy(p) : eval_and_free(intg_rename_sym(p, xn, s));
            }
            a[j] = expr_new_function(expr_copy(sj->data.function.head), b, m);
            free(b);
        }
        Expr* next = expr_new_function(expr_copy(work->data.function.head), a, argc);
        free(a);
        orig[*nfresh] = xn;
        fresh[(*nfresh)++] = s->data.symbol.name;
        expr_free(s);
        if (cur) expr_free(cur);
        cur = next;
    }
    return cur;
}

/* ---- an assumption must not lose an answer (audit E236, E231) ---------------
 *
 * The assumptions only narrow the parameters, so an answer the cascade finds
 * without them -- valid for every value, or under a condition -- holds under
 * them too.  Yet several stages decline on an assumption they cannot use where
 * the assumption-free path closes: Integrate[Sqrt[x], {x, 0, b}] is
 * 2/3 b^(3/2) for every b, while Assumptions -> b < 0 stayed unevaluated (the
 * range then lies on the cut of Sqrt, which Newton-Leibniz declines; the
 * symbolic-bounds stages run only on an option-free call).  So when the call
 * with assumptions declined without proving divergence, it is run again
 * without them (the option dropped, $Assumptions blocked to True) and its
 * answer is taken under the assumptions: a ConditionalExpression's condition
 * is refined -- True gives the value, False no answer, anything else stays
 * the (narrower) condition -- and the value is refined as the cascade's own
 * results are.  Outermost frame only, after every other route. */
/* The symbols of e (not heads, not Infinity / Pi / E / I), at most cap. */
static void irg_collect_symbols(const Expr* e, Expr** out, size_t* n, size_t cap) {
    if (!e) return;
    if (e->type == EXPR_SYMBOL) {
        const char* s = e->data.symbol.name;
        if (s == SYM_Infinity || s == SYM_Pi || s == SYM_E || s == SYM_I ||
            s == SYM_ComplexInfinity || s == SYM_EulerGamma) return;
        for (size_t i = 0; i < *n; i++) if (out[i]->data.symbol.name == s) return;
        if (*n < cap) out[(*n)++] = (Expr*)e;
        return;
    }
    if (e->type != EXPR_FUNCTION) return;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        irg_collect_symbols(e->data.function.args[i], out, n, cap);
}

static Expr* integrate_definite_assumption_free(Expr* res) {
    size_t argc = res->data.function.arg_count;
    const Expr* as = NULL;
    size_t at = argc;
    for (size_t t = 2; t < argc; t++)
        if (option_lhs_is(res->data.function.args[t], SYM_Assumptions)) {
            at = t;
            as = res->data.function.args[t]->data.function.args[1];
        }
    if (!as || (as->type == EXPR_SYMBOL && as->data.symbol.name == SYM_True)) return NULL;
    /* Only an assumption about a limit: it places the range (on a cut, past a
     * singular point), which is what a stage may fail to use.  An assumption
     * on the integrand's parameters is what decides convergence; without it
     * the cascade only has more to do (Sin[a x] Cos[b x]/x under a, b > 0
     * took a minute more for nothing). */
    Expr* lim_syms[32];
    size_t nls = 0;
    for (size_t t = 1; t < argc && integrate_line_is_contour_spec(res->data.function.args[t]); t++) {
        const Expr* sp = res->data.function.args[t];
        for (size_t j = 1; j < sp->data.function.arg_count; j++)
            irg_collect_symbols(sp->data.function.args[j], lim_syms, &nls, 32);
    }
    if (nls == 0 || !def_mentions_any(as, lim_syms, nls)) return NULL;
    Expr** a = malloc(argc * sizeof(Expr*));
    size_t w = 0;
    for (size_t t = 0; t < argc; t++)
        if (t != at) a[w++] = expr_copy(res->data.function.args[t]);
    Expr* bare = expr_new_function(expr_copy(res->data.function.head), a, w);
    free(a);
    Expr* set = expr_new_function(expr_new_symbol(SYM_Set),
                    (Expr*[]){ expr_new_symbol("$Assumptions"), expr_new_symbol(SYM_True) }, 2);
    void* frame = mth_block_enter((Expr* const*)&set, 1);
    Expr* thrown = mth_block_thrown(frame);
    Expr* r0 = NULL;
    if (thrown) expr_free(thrown);
    else {
        unsigned long idiv0 = integrate_idiv_emitted_count();
        r0 = integrate_definite(bare);
        if (!r0 && integrate_idiv_emitted_count() == idiv0 && w == 2)
            r0 = integrate_symbolic_bounds_conditional(bare);
    }
    mth_block_leave(frame);
    expr_free(set);
    expr_free(bare);
    if (!r0) return NULL;
    Expr* val = r0;
    Expr* cond = NULL;
    if (head_is(r0, SYM_ConditionalExpression) && r0->data.function.arg_count == 2) {
        cond = eval_and_free(expr_new_function(expr_new_symbol(SYM_Refine),
                   (Expr*[]){ expr_copy(r0->data.function.args[1]), expr_copy((Expr*)as) }, 2));
        val = expr_copy(r0->data.function.args[0]);
        expr_free(r0);
        if (!cond || (cond->type == EXPR_SYMBOL && cond->data.symbol.name == SYM_False)) {
            if (cond) expr_free(cond);
            expr_free(val);
            return NULL;
        }
        if (cond->type == EXPR_SYMBOL && cond->data.symbol.name == SYM_True) {
            expr_free(cond);
            cond = NULL;
        }
    }
    Expr* rv = eval_and_free(expr_new_function(expr_new_symbol(SYM_Refine),
                   (Expr*[]){ expr_copy(val), expr_copy((Expr*)as) }, 2));
    /* keep the refinement unless it went complex or singular (as the
     * dispatcher's own final Refine) */
    if (rv && !(nl_numeric_is_complex(rv) && !nl_numeric_is_complex(val)) &&
        !(result_has_singular_value(rv) && !result_has_singular_value(val))) {
        expr_free(val);
        val = rv;
    } else if (rv) {
        expr_free(rv);
    }
    if (!cond) return val;
    return eval_and_free(expr_new_function(expr_new_symbol(SYM_ConditionalExpression),
                             (Expr*[]){ val, cond }, 2));
}

static Expr* integrate_definite_scoped(Expr* res) {
    {
        const char* fresh[INTG_MAX_RENAMED];
        const char* orig[INTG_MAX_RENAMED];
        size_t nfresh = 0;
        Expr* res2 = intg_scope_bound_vars(res, fresh, orig, &nfresh);
        if (res2) {
            int saved_n = g_intg_renamed_n;
            for (size_t i = 0; i < nfresh && g_intg_renamed_n < INTG_RENAME_STACK; i++) {
                g_intg_renamed_fresh[g_intg_renamed_n] = fresh[i];
                g_intg_renamed_orig[g_intg_renamed_n++] = orig[i];
            }
            Expr* r = integrate_definite_scoped(res2);
            g_intg_renamed_n = saved_n;
            /* a value still naming a renamed variable is not an answer */
            for (size_t i = 0; r && i < nfresh; i++)
                if (intg_mentions_sym(r, fresh[i])) { expr_free(r); r = NULL; }
            expr_free(res2);
            return r;
        }
    }
    if (g_integrate_definite_depth == 0) {
        Expr* ri = integrate_definite_inexact_infinite(res);
        if (ri) return ri;
    }
    /* Variable-free factors out first, the x-free parts of exponents included
     * (see intg_extract_constant_factor): Integrate[K g, specs] = K
     * Integrate[g, specs], for one spec or several. */
    if (g_integrate_definite_depth == 0 && !g_intg_extracting && res->type == EXPR_FUNCTION
        && res->data.function.arg_count >= 2) {
        Expr* vars[16];
        size_t nv = 0;
        for (size_t i = 1; i < res->data.function.arg_count && nv < 16; i++) {
            Expr* sp = res->data.function.args[i];
            if (!head_is(sp, SYM_List) || sp->data.function.arg_count < 2
                || sp->data.function.args[0]->type != EXPR_SYMBOL) break;
            vars[nv++] = sp->data.function.args[0];
        }
        Expr* kg = nv ? intg_extract_constant_factor(res->data.function.args[0], vars, nv) : NULL;
        if (kg) {
            size_t n = res->data.function.arg_count;
            Expr** a = malloc(n * sizeof(Expr*));
            a[0] = expr_copy(kg->data.function.args[1]);
            for (size_t i = 1; i < n; i++) a[i] = expr_copy(res->data.function.args[i]);
            Expr* res2 = expr_new_function(expr_copy(res->data.function.head), a, n);
            free(a);
            int disp_saved = g_intg_disp_n;
            intg_disp_push(kg->data.function.args[1], res->data.function.args[0]);
            g_intg_extracting++;
            Expr* r2 = integrate_definite_scoped(res2);
            g_intg_extracting--;
            g_intg_disp_n = disp_saved;
            expr_free(res2);
            Expr* out = r2 ? eval_and_free(expr_new_function(expr_new_symbol(SYM_Times),
                                 (Expr*[]){ expr_copy(kg->data.function.args[0]), r2 }, 2))
                           : NULL;
            expr_free(kg);
            return out;
        }
    }
    g_integrate_definite_depth++;
    int pin_saved = integrate_pin_set(integrate_definite_method_pinned(res));
    unsigned long idiv0 = integrate_idiv_emitted_count();
    Expr* r = integrate_definite(res);
    g_integrate_pinned = pin_saved;
    /* a proved divergence is final: no rewritten retry (it would only say
     * Integrate::idiv a second time, for the rewritten integrand) */
    bool proved_divergent = integrate_idiv_emitted_count() != idiv0;
    /* Exponent normal form, once, at the outermost definite frame.  The family
     * recognisers read an exponential's exponent as a polynomial (or Laurent
     * polynomial) in x with no constant term, so a factored exponent hides the
     * integrand from all of them: E^(-(x - 1/x)^2) is E^2 E^(-x^2 - x^-2), the
     * Cauchy-Schlomilch integral, which they close only as K * E^(-x^2 - x^-2).
     * Expand every exponent, move the x-free part of a top-level exponential's
     * exponent into a constant factor K, and retry on the rest when that
     * changed the integrand.  (The evaluator would fold E^c back into the
     * exponent, so K stays outside the Integrate.) */
    if (!r && !proved_divergent && g_integrate_definite_depth == 1 && res->type == EXPR_FUNCTION
        && res->data.function.arg_count >= 2
        && head_is(res->data.function.args[1], SYM_List)
        && res->data.function.args[1]->data.function.arg_count == 3) {
        Expr* f0 = res->data.function.args[0];
        Expr* xv = res->data.function.args[1]->data.function.args[0];
        Expr* kg = intg_exponent_split(f0, xv);
        if (kg && head_is(kg, SYM_List) && kg->data.function.arg_count == 2
            && !expr_eq(kg->data.function.args[1], f0)) {
            Expr** a = malloc(res->data.function.arg_count * sizeof(Expr*));
            a[0] = expr_copy(kg->data.function.args[1]);
            for (size_t i = 1; i < res->data.function.arg_count; i++)
                a[i] = expr_copy(res->data.function.args[i]);
            Expr* res2 = expr_new_function(expr_copy(res->data.function.head), a,
                                           res->data.function.arg_count);
            free(a);
            Expr* r2 = integrate_definite(res2);
            expr_free(res2);
            if (r2)
                r = eval_and_free(expr_new_function(expr_new_symbol(SYM_Times),
                        (Expr*[]){ expr_copy(kg->data.function.args[0]), r2 }, 2));
        }
        if (kg) expr_free(kg);
    }
    if (!r && !proved_divergent && g_integrate_definite_depth == 1 && res->type == EXPR_FUNCTION)
        r = integrate_symbolic_bounds_conditional(res);
    if (!r && !proved_divergent && g_integrate_definite_depth == 1 && res->type == EXPR_FUNCTION)
        r = integrate_symbolic_bounds_rescale(res);
    if (!r && !proved_divergent && g_integrate_definite_depth == 1 && res->type == EXPR_FUNCTION)
        r = integrate_definite_assumption_free(res);
    g_integrate_definite_depth--;
    return r;
}

/* Emit the user-facing "no elementary antiderivative" diagnostic for the
 * ORIGINAL integrand, shared by every method that can PROVE non-elementarity
 * (currently RischTranscendental and ParallelMixedTower).  The caller is
 * responsible for having established the proof (a RischTranscendental field
 * decision, or a {"not elementary", ...} certificate from the ParallelMixedTower
 * package); this routine only handles the gating and the message so the two
 * methods stay byte-identical and cannot double-print.
 *
 * Gating mirrors the historical RischTranscendental site: silent for internal
 * recursion (depth > 1, where naming a gensym variable would be meaningless),
 * silent under speculative integration (g_integrate_quiet, e.g. the Kovacic
 * solver / DSolve), and at most once per top-level cascade (depth == 1).  Inside
 * a definite integral it is never said (see g_integrate_definite_depth): the
 * message is about antiderivatives.  Routed through the mth_message funnel, so Quiet[]
 * silences it and Check[] catches it. */
void integrate_announce_zero_region(Expr* f, Expr* x) {
    g_integrate_zero_region_count++;
    integrate_announce_kind(f, x, INTG_ZERO_REGION, 0);
}

void integrate_announce_nonelementary(Expr* f, Expr* x) {
    if (g_integrate_depth > 1) return;    /* internal recursion: stay silent   */
    if (g_integrate_quiet != 0) return;   /* speculative / DSolve suppression   */
    /* In the cascade the stages see the integrand with its x-free constant
     * factor split off; the message names the integrand as the user gave it. */
    if (g_integrate_depth == 1 && g_integrate_named_f) f = g_integrate_named_f;
    char* fs = expr_to_string(f);
    char* xs = expr_to_string(x);
    /* Raised under a Quiet entered inside the cascade that covers it (a method's .m code calling
     * Quiet[Integrate`RischTranscendental[g, u]] on a transformed integrand,
     * inside an outer cascade): emit it now, silently, for the Check[]s inside
     * that Quiet.  Held, it was printed at the OUTER cascade's exit, outside
     * the Quiet, naming the internal integrand -- and its de-dup then dropped
     * the outer method's own message (Campaign D1, 2026-11-21). */
    if (g_integrate_depth == 1 && mth_msg_quiet_cover("Integrate", "nonelem") >= g_integrate_cascade_quiet_depth) {
        mth_message("Integrate", "nonelem", "The integrand %s has no antiderivative elementary in %s.", fs ? fs : "?", xs ? xs : "?");
        free(fs); free(xs);
        return;
    }
    if (g_integrate_depth == 1 && fs && xs) {  /* cascade: at most one stage speaks */
        if (g_integrate_nonelem_announced) { free(fs); free(xs); return; }
        g_integrate_nonelem_announced = 1;
        /* HOLD it: a later stage may still answer.  Flushed at the cascade exit
         * only when nothing did (see the comment on the pending payload). */
        intg_nonelem_pending_clear();
        g_integrate_nonelem_pending_f = fs;   /* ownership moves to the payload */
        g_integrate_nonelem_pending_x = xs;
        return;
    }
    /* depth 0 -- the direct qualified-symbol surface, one method, no cascade to
     * change its mind: say it now -- unless a definite integral is probing it,
     * which never says it (see g_integrate_definite_depth). */
    if (g_integrate_definite_depth > 0) { free(fs); free(xs); return; }
    mth_message("Integrate", "nonelem", "The integrand %s has no antiderivative elementary in %s.", fs ? fs : "?", xs ? xs : "?");
    free(fs); free(xs);
}

/* The reason string of a {"implementation incomplete", reason} method result,
 * or NULL for any other value (borrowed from `r`). */
static const char* incomplete_reason(const Expr* r) {
    if (!r || r->type != EXPR_FUNCTION || r->data.function.head->type != EXPR_SYMBOL
        || r->data.function.head->data.symbol.name != SYM_List
        || r->data.function.arg_count < 2) return NULL;
    const Expr* a0 = r->data.function.args[0];
    const Expr* a1 = r->data.function.args[1];
    if (a0->type != EXPR_STRING || strcmp(a0->data.string, "implementation incomplete") != 0)
        return NULL;
    return a1->type == EXPR_STRING ? a1->data.string : "unspecified";
}

/* Emit Integrate::incomplete for a {"implementation incomplete", reason} result
 * of a decision method (Bronstein, Trager): the integrand is outside the class
 * the method decides, or inside it on a branch not implemented yet.  Same
 * gating as integrate_announce_nonelementary: silent in internal recursion and
 * speculative integration; held until the cascade exit inside a cascade (a later
 * stage may still answer); dropped inside a definite integral (its other stages
 * may answer, and a spurious message would make Check[] fail a call that
 * succeeds).  Routed through the mth_message funnel (Quiet / Check). */
static void integrate_announce_kind(Expr* f, Expr* x, const char* why, int kind);
static void integrate_announce_incomplete(Expr* f, Expr* x, const Expr* result) {
    const char* why = incomplete_reason(result);
    if (!why) return;
    integrate_announce_kind(f, x, why, 0);
}

/* The reason string of a {"implementation incomplete" | "failed", reason}
 * method result, or NULL (borrowed from `r`). */
static const char* intg_failure_reason(const Expr* r) {
    if (!r || r->type != EXPR_FUNCTION || r->data.function.head->type != EXPR_SYMBOL
        || r->data.function.head->data.symbol.name != SYM_List
        || r->data.function.arg_count < 2) return NULL;
    const Expr* a0 = r->data.function.args[0];
    const Expr* a1 = r->data.function.args[1];
    if (a0->type != EXPR_STRING ||
        (strcmp(a0->data.string, "implementation incomplete") != 0 && strcmp(a0->data.string, "failed") != 0))
        return NULL;
    return a1->type == EXPR_STRING ? a1->data.string : "unspecified";
}

/* The reason string of a {"failed", reason} method result (no verdict), or
 * NULL (borrowed from `r`). */
static const char* intg_failed_reason(const Expr* r) {
    if (!r || r->type != EXPR_FUNCTION || r->data.function.head->type != EXPR_SYMBOL
        || r->data.function.head->data.symbol.name != SYM_List
        || r->data.function.arg_count < 2) return NULL;
    const Expr* a0 = r->data.function.args[0];
    const Expr* a1 = r->data.function.args[1];
    if (a0->type != EXPR_STRING || strcmp(a0->data.string, "failed") != 0) return NULL;
    return a1->type == EXPR_STRING ? a1->data.string : "unspecified";
}

/* Trager`TragerOutsideClass[] after a Trager call: 1 ("Bronstein": a
 * transcendental integrand), 2 ("plain": not an algebraic function), 0
 * otherwise.  Read only when the call returned a failure list. */
static int intg_trager_outside_kind(void) {
    Expr* call = expr_new_function(expr_new_symbol("Trager`TragerOutsideClass"), NULL, 0);
    Expr* v = evaluate(call);
    expr_free(call);
    int kind = 0;
    if (v && v->type == EXPR_STRING) {
        if (strcmp(v->data.string, "Bronstein") == 0) kind = 1;
        else if (strcmp(v->data.string, "plain") == 0) kind = 2;
    }
    if (v) expr_free(v);
    return kind;
}

static void integrate_announce_outside_class(Expr* f, Expr* x, const Expr* result, int kind) {
    const char* why = intg_failure_reason(result);
    if (!why) return;
    integrate_announce_kind(f, x, why, kind);
}

/* The gating of Integrate::incomplete, for either message kind. */
static void integrate_announce_kind(Expr* f, Expr* x, const char* why, int kind) {
    if (g_integrate_depth > 1) return;
    if (g_integrate_quiet != 0) return;
    if (g_integrate_depth == 1 && g_integrate_named_f) f = g_integrate_named_f;
    if (g_integrate_depth == 1 &&
        mth_msg_quiet_cover("Integrate", intg_incomplete_kind_tag(kind)) >= g_integrate_cascade_quiet_depth) {
        /* raised under a Quiet entered inside the cascade: never held past it
         * (see integrate_announce_nonelementary) */
        char* fs = expr_to_string(f);
        char* xs = expr_to_string(x);
        intg_incomplete_message_kind(fs, xs, why, kind);
        free(fs); free(xs);
        return;
    }
    if (g_integrate_depth == 1) {
        if (g_integrate_incomplete_pending_why) return;   /* the first stage wins */
        g_integrate_incomplete_pending_f = expr_to_string(f);
        g_integrate_incomplete_pending_x = expr_to_string(x);
        g_integrate_incomplete_pending_why = strdup(why);
        g_integrate_incomplete_pending_kind = kind;
        g_integrate_incomplete_pending_label = g_trager_method_label;
        return;
    }
    if (g_integrate_definite_depth > 0) return;
    char* fs = expr_to_string(f);
    char* xs = expr_to_string(x);
    intg_incomplete_message_kind(fs, xs, why, kind);
    free(fs); free(xs);
}

/* True when e has a rational power of an x-dependent base, or a Root/RootSum:
 * the cheap structural precondition for asking the Bronstein scope classifier. */
static bool intg_has_algebraic_of_x(const Expr* e, const Expr* x) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    const Expr* h = e->data.function.head;
    if (h->type == EXPR_SYMBOL &&
        (h->data.symbol.name == intern_symbol("Root") || h->data.symbol.name == intern_symbol("RootSum"))
        && depends_on_var(e, x))
        return true;
    if (h->type == EXPR_SYMBOL && h->data.symbol.name == SYM_Power && e->data.function.arg_count == 2) {
        const Expr* ex = e->data.function.args[1];
        bool rat = ex->type == EXPR_FUNCTION && ex->data.function.head->type == EXPR_SYMBOL
                   && ex->data.function.head->data.symbol.name == intern_symbol("Rational");
        if (rat && depends_on_var(e->data.function.args[0], x)) return true;
    }
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (intg_has_algebraic_of_x(e->data.function.args[i], x)) return true;
    return false;
}

/* The Automatic cascade declined and no stage reported: when the integrand is
 * algebraic over an elementary tower but outside one simple radical extension
 * (nested radicals, a non-cyclic compositum, a general algebraic function), or
 * uses an in-scope construct the decision procedure does not yet take, say so
 * (Integrate::incomplete) rather than leave the integral silently unevaluated.
 * Asks Bronstein`BronsteinScope, which only builds the tower record. */
static void intg_scope_incomplete(Expr* f, Expr* x) {
    if (!intg_has_algebraic_of_x(f, x)) return;
    if (tc_async_region_active()) return;
    bronstein_lazy_load();
    if (!bronstein_load_succeeded) return;
    Expr* call = expr_new_function(expr_new_symbol("Bronstein`BronsteinScope"),
        (Expr*[]){ expr_copy(f), expr_copy(x) }, 2);
    tc_async_defer_push();
    mth_msg_suppress_push();
    Expr* r = integrate_method_eval_guarded(call);
    mth_msg_suppress_pop();
    tc_async_defer_pop();
    expr_free(call);
    const char* why = incomplete_reason(r);
    if (why) {
        Expr* fn = g_integrate_named_f ? g_integrate_named_f : f;
        char* fs = expr_to_string(fn);
        char* xs = expr_to_string(x);
        intg_incomplete_message(fs, xs, why);
        free(fs); free(xs);
    }
    if (r) expr_free(r);
}

/* Fail-memo: the indefinite integrands the method cascade has FAILED on
 * (returned NULL for) so far in the CURRENT top-level evaluation.
 *
 * The evaluator's fixed-point loop re-invokes builtin_integrate a second time
 * on an integrand whose only change since the first attempt was Orderless
 * canonicalisation of its factors -- e.g. Integrate[Log[x] Log[Log[x]]/x^2, x]
 * enters the full cascade twice with a byte-identical integrand. That second
 * pass re-runs the entire (multi-second, Eliminate/Solve-driven) search and
 * re-emits every diagnostic, for a result the first pass already proved is
 * NULL. Since the cascade is deterministic, a re-entry with the same
 * (integrand, variable, method) inside the SAME top-level evaluation must yield
 * the same NULL, so we short-circuit it.
 *
 * The table is a small fixed array keyed on the top-level evaluation id
 * (eval_toplevel_id): when a new user command starts, `intg_fail_epoch` no
 * longer matches and the table is emptied -- so it self-invalidates every
 * command (where a changed definition could legitimately make the same integral
 * solvable) with no explicit reset, and needs no dynamic allocation. Several
 * distinct failing integrals in one command (a List of Integrate calls, which
 * itself re-evaluates) each get their own slot, so none re-emits when the outer
 * structure takes a second pass. Beyond the capacity the memo simply stops
 * helping (extra integrals re-run) -- a graceful degradation, never wrong. */
#define INTG_FAIL_SLOTS 32
static uint64_t intg_fail_epoch = 0;   /* eval_toplevel_id the table belongs to */
static int      intg_fail_count = 0;   /* live entries in intg_fail_tab          */
/* `silent`: recorded inside a definite integral, whose probes never say
 * Integrate::nonelem (see g_integrate_definite_depth) -- so a later INDEFINITE
 * call on the same integrand in the same command, which owes the user that
 * message, must not be short-circuited by it (it re-runs, and its own failure
 * then clears the flag). */
static struct { uint64_t hf, hx; int method; bool silent; } intg_fail_tab[INTG_FAIL_SLOTS];

/* Drop the table if we have crossed into a new top-level evaluation. */
static void intg_fail_sync_epoch(uint64_t tid) {
    if (tid != intg_fail_epoch) { intg_fail_epoch = tid; intg_fail_count = 0; }
}
static int intg_fail_find(uint64_t hf, uint64_t hx, int method) {
    for (int i = 0; i < intg_fail_count; i++)
        if (intg_fail_tab[i].hf == hf && intg_fail_tab[i].hx == hx
            && intg_fail_tab[i].method == method)
            return i;
    return -1;
}
/* A recorded failure that may short-circuit this call: any, inside a definite
 * integral; outside one, only a failure whose diagnostics were not withheld. */
static bool intg_fail_seen(uint64_t hf, uint64_t hx, int method) {
    int i = intg_fail_find(hf, hx, method);
    if (i < 0) return false;
    return !intg_fail_tab[i].silent || g_integrate_definite_depth > 0;
}
static void intg_fail_record(uint64_t hf, uint64_t hx, int method) {
    bool silent = g_integrate_definite_depth > 0;
    int i = intg_fail_find(hf, hx, method);
    if (i >= 0) {                                    /* already noted */
        if (!silent) intg_fail_tab[i].silent = false;
        return;
    }
    if (intg_fail_count >= INTG_FAIL_SLOTS) return;  /* full: degrade gracefully */
    intg_fail_tab[intg_fail_count].hf = hf;
    intg_fail_tab[intg_fail_count].hx = hx;
    intg_fail_tab[intg_fail_count].method = method;
    intg_fail_tab[intg_fail_count].silent = silent;
    intg_fail_count++;
}

static Expr* builtin_integrate_body(Expr* res);

/* Integrate as a whole is an overflow boundary too (stage_contain_overflow):
 * the cascade contains each stage's overflow, and this covers what runs
 * outside it -- an explicit Method, the definite-integral front ends -- so a
 * $RecursionLimit inside Integrate never degrades the user's evaluation around
 * the call.  The overflowed call is left unevaluated. */
/* An x-free SUM of algebraic constants (GoldenRatio, radicals of numbers,
 * Root, AlgebraicNumber) that is exactly zero but not simplified --
 * GoldenRatio^2 - GoldenRatio - 1 -- is replaced by 0 before any stage runs.
 * Otherwise the stages treat it as a nonzero constant: Int E^(g x^2) x came back
 * E^(g x^2)/(2 g), a division by zero that the derivative check accepted (a
 * rational identity in g).  RootReduce decides an algebraic constant exactly.
 * Gap register G-nf-7 (review of Phase 4.3). */
static bool int_algebraic_constant_marker(const Expr* e) {
    if (!e) return false;
    if (e->type == EXPR_SYMBOL) return e->data.symbol.name == intern_symbol("GoldenRatio");
    if (e->type != EXPR_FUNCTION) return false;
    const Expr* h = e->data.function.head;
    const char* hn = (h && h->type == EXPR_SYMBOL) ? h->data.symbol.name : NULL;
    if (hn == intern_symbol("Root") || hn == intern_symbol("AlgebraicNumber")) return true;
    if (hn == intern_symbol("Power") && e->data.function.arg_count == 2) {
        const Expr* p = e->data.function.args[1];
        if (p->type == EXPR_FUNCTION && p->data.function.head->type == EXPR_SYMBOL &&
            p->data.function.head->data.symbol.name == intern_symbol("Rational")) return true;
    }
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (int_algebraic_constant_marker(e->data.function.args[i])) return true;
    return false;
}
static bool int_only_algebraic_atoms(const Expr* e) {
    if (!e) return false;
    if (e->type == EXPR_INTEGER || e->type == EXPR_BIGINT) return true;
    if (e->type == EXPR_SYMBOL) return e->data.symbol.name == intern_symbol("GoldenRatio");
    if (e->type != EXPR_FUNCTION) return false;
    const Expr* h = e->data.function.head;
    const char* hn = (h && h->type == EXPR_SYMBOL) ? h->data.symbol.name : NULL;
    if (hn == intern_symbol("Rational") || hn == intern_symbol("Complex") ||
        hn == intern_symbol("Root") || hn == intern_symbol("AlgebraicNumber")) return true;
    if (hn != intern_symbol("Plus") && hn != intern_symbol("Times") && hn != intern_symbol("Power")) return false;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (!int_only_algebraic_atoms(e->data.function.args[i])) return false;
    return true;
}
/* Returns a NEW expression with every zero algebraic-constant sum replaced by 0,
 * or NULL when nothing changed. */
static Expr* int_zero_algebraic_constants(const Expr* e) {
    if (!e || e->type != EXPR_FUNCTION) return NULL;
    const Expr* h = e->data.function.head;
    const char* hn = (h && h->type == EXPR_SYMBOL) ? h->data.symbol.name : NULL;
    if (hn == intern_symbol("Plus") && int_only_algebraic_atoms(e) && int_algebraic_constant_marker(e)) {
        Expr* r = rt_eval1("RootReduce", expr_copy((Expr*)e));
        bool zero = r && r->type == EXPR_INTEGER && r->data.integer == 0;
        if (r) expr_free(r);
        return zero ? expr_new_integer(0) : NULL;
    }
    /* expr_copy is a reference-count bump: never mutate a copy in place (that
     * corrupted the caller's integrand) -- build a fresh node instead */
    size_t n = e->data.function.arg_count;
    Expr** nargs = NULL;
    bool changed = false;
    for (size_t i = 0; i < n; i++) {
        Expr* ni = int_zero_algebraic_constants(e->data.function.args[i]);
        if (ni) {
            if (!nargs) {
                nargs = malloc(sizeof(Expr*) * n);
                for (size_t j = 0; j < n; j++) nargs[j] = NULL;
            }
            nargs[i] = ni; changed = true;
        }
    }
    if (!changed) return NULL;
    for (size_t j = 0; j < n; j++)
        if (!nargs[j]) nargs[j] = expr_copy(e->data.function.args[j]);
    Expr* out = expr_new_function(expr_copy(e->data.function.head), nargs, n);
    free(nargs);
    return out;
}

/* GenerateConditions -> v (audit Integrate#3).  The option is removed and
 * the integral evaluated without it; with v = False a ConditionalExpression
 * answer is replaced by its value (the condition is not generated), so
 * Integrate[E^(-a x), {x, 0, Infinity}, GenerateConditions -> False] is 1/a.
 * True and Automatic keep the default behaviour, which states conditions.
 * NULL when the call carries no GenerateConditions option, or when the
 * stripped call did not evaluate; *had_option tells the two apart.  The
 * caller must not go on to evaluate a call that carried the option: the
 * stripped call was the whole attempt (running the cascade again would double
 * its cost), and the option is unknown to the Method/option parsers below, so
 * they would mistake it for a bad Method value and emit a spurious
 * Integrate::method after the stripped call's own messages (which Check[]
 * then sees). */
static Expr* integrate_strip_generate_conditions(Expr* res, bool* had_option) {
    *had_option = false;
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count < 3) return NULL;
    size_t argc = res->data.function.arg_count;
    size_t at = argc;
    for (size_t t = 2; t < argc; t++)
        if (integrate_option_is(res->data.function.args[t], "GenerateConditions")) { at = t; break; }
    if (at == argc) return NULL;
    *had_option = true;
    Expr* v = res->data.function.args[at]->data.function.args[1];
    bool drop = v->type == EXPR_SYMBOL && v->data.symbol.name == SYM_False;
    Expr** a = malloc(sizeof(Expr*) * (argc - 1));
    size_t k = 0;
    for (size_t t = 0; t < argc; t++)
        if (t != at) a[k++] = expr_copy(res->data.function.args[t]);
    Expr* r = eval_and_free(expr_new_function(expr_new_symbol(SYM_Integrate), a, k));
    free(a);
    if (!r) return NULL;
    if (head_is(r, SYM_Integrate)) {
        /* Not done: keep the call as written (option included). */
        expr_free(r);
        return NULL;
    }
    if (drop && head_is(r, SYM_ConditionalExpression) && r->data.function.arg_count == 2) {
        Expr* val = expr_copy(r->data.function.args[0]);
        expr_free(r);
        r = val;
    }
    /* GenerateConditions -> True on an INDEFINITE integral: the antiderivative
     * holds at the generic parameter value, and Trager`GenericConditions
     * (src/internal/trager/Conditions.m) names the exceptional locus, the
     * polynomials c_i in the parameters off whose zeros it holds (Theorem C of
     * docs/notes/TRAGER_PARAMETERS.md); the answer becomes
     * ConditionalExpression[F, c_1 != 0 && ...].  Without parameters ({}) the
     * answer is returned as it is.  Outside the theorem's scope (None: a
     * nested radical of x, dependent radicals of the parameters, an atom the
     * locus does not read) the condition request cannot be honoured, and the
     * generic answer is returned with Integrate::gencond saying so -- never
     * silently, as if it held without conditions (a definite integral's
     * undecided condition is likewise stated, never dropped). */
    bool want = v->type == EXPR_SYMBOL && v->data.symbol.name == SYM_True;
    if (want && res->data.function.args[1]->type == EXPR_SYMBOL &&
        !head_is(r, SYM_ConditionalExpression)) {
        trager_lazy_load();
        Expr* call = expr_new_function(expr_new_symbol("Trager`GenericConditions"),
            (Expr*[]){ expr_copy(res->data.function.args[0]), expr_copy(r),
                       expr_copy(res->data.function.args[1]) }, 3);
        Expr* cs = eval_and_free(call);
        if (cs && head_is(cs, SYM_List) && cs->data.function.arg_count > 0) {
            size_t m = cs->data.function.arg_count;
            Expr** ne = malloc(sizeof(Expr*) * m);
            for (size_t i = 0; i < m; i++)
                ne[i] = expr_new_function(expr_new_symbol(SYM_Unequal),
                    (Expr*[]){ expr_copy(cs->data.function.args[i]), expr_new_integer(0) }, 2);
            Expr* cond = m == 1 ? ne[0] : expr_new_function(expr_new_symbol(SYM_And), ne, m);
            free(ne);
            r = eval_and_free(expr_new_function(expr_new_symbol(SYM_ConditionalExpression),
                (Expr*[]){ r, cond }, 2));
        } else if (!cs || !head_is(cs, SYM_List)) {
            mth_message("Integrate", "gencond",
                "Conditions on the parameters could not be generated for this antiderivative "
                "(outside the scope of the exceptional-locus computation: nested radicals, or "
                "dependent radicals of the parameters); it holds at generic parameter values.");
        }
        if (cs) expr_free(cs);
    }
    return r;
}

/* ---- real form of a complex-exponential antiderivative ---- */
static bool irf_has_complex(const Expr* e) {
    if (!e) return false;
    if (e->type == EXPR_SYMBOL) return e->data.symbol.name == SYM_I;
    if (e->type != EXPR_FUNCTION) return false;
    if (head_is(e, SYM_Complex)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (irf_has_complex(e->data.function.args[i])) return true;
    return false;
}
static bool irf_has_head(const Expr* e, const char* h) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    if (head_is(e, h)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (irf_has_head(e->data.function.args[i], h)) return true;
    return false;
}

/* Every E^(p + I q) in e (p, q the parts of a polynomial exponent with
 * numeric coefficients, so p + I q is the exponent identically) written
 * E^p (Cos[q] + I Sin[q]) -- an identity for every complex value of the
 * variables.  *changed is set when one was rewritten. */
static Expr* irf_split_exp(const Expr* e, bool* changed) {
    if (e->type != EXPR_FUNCTION) return expr_copy((Expr*)e);
    if (head_is(e, SYM_Power) && e->data.function.arg_count == 2 &&
        e->data.function.args[0]->type == EXPR_SYMBOL &&
        e->data.function.args[0]->data.symbol.name == SYM_E &&
        irf_has_complex(e->data.function.args[1])) {
        Expr* ex = e->data.function.args[1];
        Expr* p = eval_and_free(expr_new_function(expr_new_symbol(SYM_ComplexExpand),
                      (Expr*[]){ expr_new_function(expr_new_symbol(SYM_Re), (Expr*[]){ expr_copy(ex) }, 1) }, 1));
        Expr* q = eval_and_free(expr_new_function(expr_new_symbol(SYM_ComplexExpand),
                      (Expr*[]){ expr_new_function(expr_new_symbol(SYM_Im), (Expr*[]){ expr_copy(ex) }, 1) }, 1));
        Expr* chk = eval_and_free(expr_new_function(expr_new_symbol(SYM_Expand), (Expr*[]){
            expr_new_function(expr_new_symbol(SYM_Plus), (Expr*[]){ expr_copy(p),
                expr_new_function(expr_new_symbol(SYM_Times), (Expr*[]){ expr_new_symbol(SYM_I), expr_copy(q) }, 2),
                expr_new_function(expr_new_symbol(SYM_Times), (Expr*[]){ expr_new_integer(-1), expr_copy(ex) }, 2) }, 3) }, 1));
        bool ok = chk && chk->type == EXPR_INTEGER && chk->data.integer == 0 &&
                  !irf_has_complex(p) && !irf_has_complex(q) &&
                  !irf_has_head(p, SYM_Re) && !irf_has_head(q, SYM_Im);
        expr_free(chk);
        if (ok) {
            *changed = true;
            Expr* trig = expr_new_function(expr_new_symbol(SYM_Plus), (Expr*[]){
                expr_new_function(expr_new_symbol(SYM_Cos), (Expr*[]){ expr_copy(q) }, 1),
                expr_new_function(expr_new_symbol(SYM_Times), (Expr*[]){ expr_new_symbol(SYM_I),
                    expr_new_function(expr_new_symbol(SYM_Sin), (Expr*[]){ expr_copy(q) }, 1) }, 2) }, 2);
            Expr* out = expr_new_function(expr_new_symbol(SYM_Times), (Expr*[]){
                expr_new_function(expr_new_symbol(SYM_Power), (Expr*[]){ expr_new_symbol(SYM_E), p }, 2),
                trig }, 2);
            expr_free(q);
            return out;
        }
        expr_free(p); expr_free(q);
        return expr_copy((Expr*)e);
    }
    size_t n = e->data.function.arg_count;
    Expr** a = malloc(sizeof(Expr*) * (n ? n : 1));
    for (size_t i = 0; i < n; i++) a[i] = irf_split_exp(e->data.function.args[i], changed);
    Expr* out = expr_new_function(expr_copy(e->data.function.head), a, n);
    free(a);
    return out;
}

/* An antiderivative of a real-looking integrand (no I) that came back in
 * complex exponentials -- Integrate[E^x Sin[x], x] was
 * (-1/4 + I/4) E^((1 - I) x) + (-1/4 - I/4) E^((1 + I) x) -- is put back in
 * real form, 1/2 E^x (-Cos[x] + Sin[x]) (audit DSolve#4, whose linear
 * first-order quadrature integrates exactly that).  Only an exact identity is
 * applied, and only when every I cancels.  Consumes r. */
static Expr* integrate_real_exp_form(const Expr* f, Expr* r) {
    if (!r || irf_has_complex(f) || !irf_has_complex(r) || head_is(r, SYM_Integrate)) return r;
    if (leaf_count_internal(r, true) > 400) return r;
    bool changed = false;
    Expr* sp = irf_split_exp(r, &changed);
    if (!changed) { expr_free(sp); return r; }
    Expr* ex = eval_and_free(expr_new_function(expr_new_symbol(SYM_Expand), (Expr*[]){ sp }, 1));
    if (!ex || irf_has_complex(ex)) { if (ex) expr_free(ex); return r; }
    Expr* simp = eval_and_free(expr_new_function(expr_new_symbol(SYM_Simplify), (Expr*[]){ expr_copy(ex) }, 1));
    bool phase = simp && ((irf_has_head(simp, SYM_ArcTan) && !irf_has_head(ex, SYM_ArcTan)) ||
                          irf_has_complex(simp));
    Expr* out;
    if (simp && !phase) { out = simp; expr_free(ex); }
    else {
        if (simp) expr_free(simp);
        out = eval_and_free(expr_new_function(expr_new_symbol(SYM_Together), (Expr*[]){ ex }, 1));
    }
    expr_free(r);
    return out;
}

/* The ambient $Assumptions (as extended by Assuming) when the call carries no
 * Assumptions option and the ambient value is not the default True; an owned
 * copy, else NULL.  The common case is one own-value lookup and a symbol test. */
static Expr* integrate_ambient_assumptions(const Expr* res) {
    Rule* r = symtab_get_own_values("$Assumptions");
    if (!r || !r->replacement) return NULL;
    const Expr* v = r->replacement;
    if (v->type == EXPR_SYMBOL && v->data.symbol.name == SYM_True) return NULL;
    for (size_t t = 2; t < res->data.function.arg_count; t++)
        if (option_lhs_is(res->data.function.args[t], SYM_Assumptions)) return NULL;
    return expr_copy((Expr*)v);
}

/* A copy of call with `name -> value` appended; takes ownership of value. */
static Expr* integrate_with_option(const Expr* call, const char* name, Expr* value) {
    size_t n = call->data.function.arg_count;
    Expr** a = malloc((n + 1) * sizeof(Expr*));
    for (size_t i = 0; i < n; i++) a[i] = expr_copy(call->data.function.args[i]);
    a[n] = expr_new_function(expr_new_symbol(SYM_Rule),
               (Expr*[]){ expr_new_symbol(name), value }, 2);
    Expr* out = expr_new_function(expr_copy(call->data.function.head), a, n + 1);
    free(a);
    return out;
}

/* ---- integration over a region (audit F24, F25, F26) -----------------------
 *
 * Integrate[f, {x1, ..., xn} \[Element] reg] is the iterated integral over the
 * cell decomposition of reg: the membership condition of reg in the xi (an
 * ImplicitRegion's own condition, renamed to the xi, or RegionMember's for a
 * named region -- Disk, Rectangle, Cuboid, Ball, ...) is put through
 * Reduce[cond, {x1, ..., xn}, Reals], whose answer is a disjunction of cells
 * lo1 <= x1 <= hi1 && lo2(x1) <= x2 <= hi2(x1) && ...; each cell is the
 * iterated integral Integrate[f, {x1, lo1, hi1}, ..., {xn, lon, hin}], and the
 * cells are summed.  A condition Reduce does not put in that shape, or a cell
 * integral that stays unevaluated, declines (the input stays as written). */
static bool irg_bound_of(const Expr* c, const Expr* v, Expr** lo, Expr** hi) {
    if (!head_is(c, SYM_Inequality) || c->data.function.arg_count != 5) return false;
    if (!expr_eq(c->data.function.args[2], (Expr*)v)) return false;
    const Expr* r1 = c->data.function.args[1];
    const Expr* r2 = c->data.function.args[3];
    bool up = (r1->type == EXPR_SYMBOL && r2->type == EXPR_SYMBOL) &&
              (r1->data.symbol.name == SYM_Less || r1->data.symbol.name == SYM_LessEqual) &&
              (r2->data.symbol.name == SYM_Less || r2->data.symbol.name == SYM_LessEqual);
    if (!up) return false;
    *lo = expr_copy(c->data.function.args[0]);
    *hi = expr_copy(c->data.function.args[4]);
    return true;
}

/* One cell (an And of chained bounds, one per variable in order) as the
 * iterated-integral call, or NULL when the cell has another shape. */
static Expr* irg_cell_call(const Expr* f, const Expr* cell, Expr* const* vars, size_t nv,
                           const Expr* res, size_t opt_from) {
    size_t nc = head_is(cell, SYM_And) ? cell->data.function.arg_count : 1;
    if (nc != nv) return NULL;
    size_t argc = res->data.function.arg_count;
    Expr** a = malloc((1 + nv + (argc - opt_from)) * sizeof(Expr*));
    size_t w = 0;
    a[w++] = expr_copy((Expr*)f);
    for (size_t i = 0; i < nv; i++) {
        Expr *lo = NULL, *hi = NULL;
        bool ok = false;
        for (size_t k = 0; !ok && k < nc; k++)       /* the conjunct bounding vars[i] */
            ok = irg_bound_of(nc == 1 ? cell : cell->data.function.args[k], vars[i], &lo, &hi);
        /* a bound may name only the variables before vars[i] */
        for (size_t j = i; ok && j < nv; j++)
            if (pmt_depends(lo, vars[j]) || pmt_depends(hi, vars[j])) ok = false;
        if (!ok) {
            if (lo) expr_free(lo);
            if (hi) expr_free(hi);
            for (size_t k = 0; k < w; k++) expr_free(a[k]);
            free(a);
            return NULL;
        }
        a[w++] = expr_new_function(expr_new_symbol(SYM_List),
                     (Expr*[]){ expr_copy(vars[i]), lo, hi }, 3);
    }
    for (size_t t = opt_from; t < argc; t++) a[w++] = expr_copy(res->data.function.args[t]);
    Expr* call = expr_new_function(expr_new_symbol(SYM_Integrate), a, w);
    free(a);
    return call;
}

static Expr* integrate_region_try(Expr* res) {
    if (res->data.function.arg_count < 2) return NULL;
    const Expr* el = res->data.function.args[1];
    if (!head_is(el, SYM_Element) || el->data.function.arg_count != 2) return NULL;
    const Expr* vl = el->data.function.args[0];
    const Expr* reg = el->data.function.args[1];
    if (!head_is(vl, SYM_List) || vl->data.function.arg_count == 0 ||
        vl->data.function.arg_count > 8) return NULL;
    size_t nv = vl->data.function.arg_count;
    Expr* vars[8];
    for (size_t i = 0; i < nv; i++) {
        if (vl->data.function.args[i]->type != EXPR_SYMBOL) return NULL;
        vars[i] = vl->data.function.args[i];
    }
    /* the membership condition in the xi */
    Expr* cond = NULL;
    if (head_is(reg, SYM_ImplicitRegion) && reg->data.function.arg_count == 2) {
        const Expr* rv = reg->data.function.args[1];
        if (!head_is(rv, SYM_List) || rv->data.function.arg_count != nv) return NULL;
        Expr** rules = malloc(nv * sizeof(Expr*));
        for (size_t i = 0; i < nv; i++)
            rules[i] = expr_new_function(expr_new_symbol(SYM_Rule),
                           (Expr*[]){ expr_copy(rv->data.function.args[i]), expr_copy(vars[i]) }, 2);
        Expr* rl = expr_new_function(expr_new_symbol(SYM_List), rules, nv);
        free(rules);
        cond = eval_and_free(expr_new_function(expr_new_symbol(SYM_ReplaceAll),
                   (Expr*[]){ expr_copy(reg->data.function.args[0]), rl }, 2));
    } else if ((head_is(reg, SYM_Rectangle) || head_is(reg, SYM_Cuboid)) &&
               reg->data.function.arg_count <= 2) {
        /* Rectangle[lo, hi] / Cuboid[lo, hi]: lo_i <= x_i <= hi_i (hi = lo + 1
         * when omitted, lo = the origin when both are) */
        size_t ra = reg->data.function.arg_count;
        const Expr* lo = ra >= 1 ? reg->data.function.args[0] : NULL;
        const Expr* hi = ra == 2 ? reg->data.function.args[1] : NULL;
        if ((lo && (!head_is(lo, SYM_List) || lo->data.function.arg_count != nv)) ||
            (hi && (!head_is(hi, SYM_List) || hi->data.function.arg_count != nv)))
            return NULL;
        Expr** cj = malloc(nv * sizeof(Expr*));
        for (size_t i = 0; i < nv; i++) {
            Expr* l = lo ? expr_copy(lo->data.function.args[i]) : expr_new_integer(0);
            Expr* h = hi ? expr_copy(hi->data.function.args[i])
                         : expr_new_function(expr_new_symbol(SYM_Plus),
                               (Expr*[]){ expr_copy(l), expr_new_integer(1) }, 2);
            cj[i] = expr_new_function(expr_new_symbol(SYM_Inequality), (Expr*[]){
                        l, expr_new_symbol(SYM_LessEqual), expr_copy(vars[i]),
                        expr_new_symbol(SYM_LessEqual), h }, 5);
        }
        cond = eval_and_free(nv == 1 ? cj[0] : expr_new_function(expr_new_symbol(SYM_And), cj, nv));
        free(cj);
    } else if ((head_is(reg, SYM_Ball) || head_is(reg, SYM_Disk)) && reg->data.function.arg_count <= 2) {
        /* Ball[c, r] / Disk[c, r]: Sum (x_i - c_i)^2 <= r^2 (c the origin and
         * r = 1 when omitted); a list radius (an ellipse) goes to RegionMember */
        size_t ra = reg->data.function.arg_count;
        const Expr* c = ra >= 1 ? reg->data.function.args[0] : NULL;
        const Expr* r = ra == 2 ? reg->data.function.args[1] : NULL;
        if ((c && (!head_is(c, SYM_List) || c->data.function.arg_count != nv)) ||
            (r && head_is(r, SYM_List)))
            return NULL;
        Expr** sq = malloc(nv * sizeof(Expr*));
        for (size_t i = 0; i < nv; i++) {
            Expr* d = c ? expr_new_function(expr_new_symbol(SYM_Plus), (Expr*[]){ expr_copy(vars[i]),
                              expr_new_function(expr_new_symbol(SYM_Times), (Expr*[]){
                                  expr_new_integer(-1), expr_copy(c->data.function.args[i]) }, 2) }, 2)
                        : expr_copy(vars[i]);
            sq[i] = expr_new_function(expr_new_symbol(SYM_Power), (Expr*[]){ d, expr_new_integer(2) }, 2);
        }
        Expr* lhs = expr_new_function(expr_new_symbol(SYM_Plus), sq, nv);
        free(sq);
        Expr* rhs = r ? expr_new_function(expr_new_symbol(SYM_Power),
                            (Expr*[]){ expr_copy((Expr*)r), expr_new_integer(2) }, 2)
                      : expr_new_integer(1);
        cond = eval_and_free(expr_new_function(expr_new_symbol(SYM_LessEqual),
                                 (Expr*[]){ lhs, rhs }, 2));
    } else {
        cond = eval_and_free(expr_new_function(expr_new_symbol(SYM_RegionMember),
                   (Expr*[]){ expr_copy((Expr*)reg), expr_copy((Expr*)vl) }, 2));
        if (!cond || head_is(cond, SYM_RegionMember)) { if (cond) expr_free(cond); return NULL; }
    }
    if (!cond) return NULL;
    /* the cells, in disjunctive normal form */
    Expr* red = eval_and_free(expr_new_function(expr_new_symbol(SYM_LogicalExpand),
                    (Expr*[]){ expr_new_function(expr_new_symbol(SYM_Reduce),
                        (Expr*[]){ cond, expr_copy((Expr*)vl), expr_new_symbol(SYM_Reals) }, 3) }, 1));
    if (!red) return NULL;
    size_t ncell = head_is(red, SYM_Or) ? red->data.function.arg_count : 1;
    if (ncell > 16 || (red->type == EXPR_SYMBOL)) { expr_free(red); return NULL; }
    Expr** parts = malloc(ncell * sizeof(Expr*));
    size_t np = 0;
    bool ok = true;
    for (size_t i = 0; ok && i < ncell; i++) {
        const Expr* cell = ncell == 1 ? red : red->data.function.args[i];
        Expr* call = irg_cell_call(res->data.function.args[0], cell, vars, nv, res, 2);
        Expr* v = call ? eval_and_free(call) : NULL;
        if (!v || integ_mentions_integrate(v)) { if (v) expr_free(v); ok = false; break; }
        parts[np++] = v;
    }
    expr_free(red);
    Expr* out = NULL;
    /* several cells: their sum, with the numeric factors distributed (the
     * annulus' cells sum to 3 Pi only once 2 (Sqrt[3]/2 - Pi/3) is expanded) */
    if (ok && np == 1) out = parts[0];
    else if (ok)
        out = eval_and_free(expr_new_function(expr_new_symbol(SYM_Expand),
                  (Expr*[]){ expr_new_function(expr_new_symbol(SYM_Plus), parts, np) }, 1));
    else for (size_t i = 0; i < np; i++) expr_free(parts[i]);
    free(parts);
    return out;
}

/* integrate_definite_scoped with the messages of the whole attempt held,
 * the rewritten retries of the outermost frame included (the exponent normal
 * form, the constant factor): a message of a first attempt that declined must
 * not stand beside the value a retry finds.  Same rule as integrate_definite's
 * own region, which nests inside this one. */
static Expr* integrate_definite_scoped_held(Expr* res) {
    size_t mark = mth_msg_hold_begin();
    Expr* out = integrate_definite_scoped(res);
    def_msg_release(mark, out != NULL);
    return out;
}

/* ---- contradictory assumptions (audit E242, E243, E253) ---------------------
 *
 * From a contradiction every statement follows, so a stage that consults the
 * assumptions could "prove" any convergence condition: Integrate[E^(-a x),
 * {x, 0, Infinity}, Assumptions -> a > 0 && a < 0] returned 1/a.  As in the
 * reference, the integral is left unevaluated with Integrate::cas (or
 * Integrate::fas for an assumption that is literally False).  The test is
 * Reduce[assumptions, vars] === False under a small CPU budget, as
 * SumConvergence does; an undecided Reduce is no contradiction.  Only for the
 * user's call (the outermost definite frame): the stages' own sub-integrals
 * carry derived assumptions. */
static void iau_collect(const Expr* e, Expr*** v, size_t* n, size_t* cap) {
    if (!e) return;
    if (e->type == EXPR_SYMBOL) {
        const char* s = e->data.symbol.name;
        if (s == SYM_True || s == SYM_False || s == SYM_Integers || s == SYM_Reals ||
            s == SYM_Complexes || strcmp(s, "Rationals") == 0 || strcmp(s, "Primes") == 0 ||
            strcmp(s, "Algebraics") == 0)
            return;
        Expr* nq = eval_and_free(expr_new_function(expr_new_symbol(SYM_NumericQ),
                                     (Expr*[]){ expr_copy((Expr*)e) }, 1));
        bool num = nq && nq->type == EXPR_SYMBOL && nq->data.symbol.name == SYM_True;
        if (nq) expr_free(nq);
        if (num) return;
        for (size_t i = 0; i < *n; i++) if ((*v)[i]->data.symbol.name == s) return;
        if (*n == *cap) {
            *cap = *cap ? 2 * *cap : 4;
            *v = realloc(*v, *cap * sizeof(Expr*));
        }
        (*v)[(*n)++] = (Expr*)e;
        return;
    }
    if (e->type != EXPR_FUNCTION) return;
    bool ineq = head_is(e, SYM_Inequality);      /* relations in the odd slots */
    for (size_t i = 0; i < e->data.function.arg_count; i++) {
        if (ineq && (i % 2) == 1) continue;
        iau_collect(e->data.function.args[i], v, n, cap);
    }
}

static bool integrate_assumptions_unusable(const Expr* res) {
    const Expr* as = NULL;
    for (size_t t = 2; t < res->data.function.arg_count; t++)
        if (option_lhs_is(res->data.function.args[t], SYM_Assumptions))
            as = res->data.function.args[t]->data.function.args[1];
    Rule* ar = symtab_get_own_values("$Assumptions");
    if (!as || (as->type == EXPR_SYMBOL && (as->data.symbol.name == SYM_Automatic ||
                                           strcmp(as->data.symbol.name, "$Assumptions") == 0)))
        as = (ar && ar->replacement) ? ar->replacement : NULL;
    if (!as || as->type == EXPR_STRING) return false;
    if (as->type == EXPR_SYMBOL && as->data.symbol.name == SYM_False) {
        mth_message("Integrate", "fas", "Warning: one or more assumptions evaluated to False.");
        return true;
    }
    if (as->type != EXPR_FUNCTION) return false;
    Expr** v = NULL;
    size_t n = 0, cap = 0;
    iau_collect(as, &v, &n, &cap);
    if (n == 0) { free(v); return false; }
    Expr** a = malloc(n * sizeof(Expr*));
    for (size_t i = 0; i < n; i++) a[i] = expr_copy(v[i]);
    free(v);
    Expr* vars = expr_new_function(expr_new_symbol(SYM_List), a, n);
    free(a);
    Expr* red = expr_new_function(expr_new_symbol(SYM_Reduce),
                    (Expr*[]){ expr_copy((Expr*)as), vars }, 2);
    Expr* call = expr_new_function(expr_new_symbol("Internal`CPUTimeConstrained"),
                     (Expr*[]){ red, expr_new_real(0.5), expr_new_symbol("$Failed") }, 3);
    Expr* sat = eval_and_free(expr_new_function(expr_new_symbol(SYM_Quiet),
                                  (Expr*[]){ call }, 1));
    bool contradictory = sat && sat->type == EXPR_SYMBOL && sat->data.symbol.name == SYM_False;
    if (sat) expr_free(sat);
    if (contradictory) {
        char* t = expr_to_string_outputform((Expr*)as);
        mth_message("Integrate", "cas", "Warning: contradictory assumption(s) %s encountered.",
                    t ? t : "");
        free(t);
    }
    return contradictory;
}

Expr* builtin_integrate(Expr* res) {
    /* An Assumptions -> lo < x < hi option is read as the Inequality it
     * abbreviates (the assumption readers are written against Inequality). */
    { Expr* cc = comparison_chains_assumptions_call(res); if (cc) return cc; }
    {
        bool had_gc = false;
        Expr* gc = integrate_strip_generate_conditions(res, &had_gc);
        if (had_gc) return gc;   /* NULL: the stripped call declined; stay as written */
    }
    /* A LinkedList integrand / expression maps as a List does: one call per
     * element, the answers in a new LinkedList (linkedlist.h, ll_map_arg). */
    if (res->type == EXPR_FUNCTION && res->data.function.arg_count >= 2 &&
        res->data.function.args[0]->type == EXPR_LINKEDLIST)
        return ll_map_arg(res, 0);
    bool overflow_before = eval_overflow_fired();
    if (res->type == EXPR_FUNCTION && res->data.function.arg_count >= 2 &&
        int_algebraic_constant_marker(res->data.function.args[0])) {
        Expr* nf0 = int_zero_algebraic_constants(res->data.function.args[0]);
        Expr* nf = NULL;
        if (nf0) {                /* evaluate: Integrate holds its arguments, and a  */
            nf = evaluate(nf0);   /* raw E^(0 x^2) crashed the rational canonicaliser */
            expr_free(nf0);
        }
        if (nf) {
            Expr* call = expr_copy(res);
            expr_free(call->data.function.args[0]);
            call->data.function.args[0] = nf;
            return call;       /* re-evaluated by the evaluator with the zero simplified */
        }
    }
    Expr* out = stage_contain_overflow(builtin_integrate_body(res), overflow_before);
    if (out && res->type == EXPR_FUNCTION && res->data.function.arg_count == 2 &&
        res->data.function.args[1]->type == EXPR_SYMBOL)
        out = integrate_real_exp_form(res->data.function.args[0], out);
    return out;
}

/* Does `e` still hold an unevaluated Integrate (a sub-integral that failed)? */
static bool integ_mentions_integrate(const Expr* e) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    if (head_is(e, SYM_Integrate)) return true;
    if (integ_mentions_integrate(e->data.function.head)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (integ_mentions_integrate(e->data.function.args[i])) return true;
    return false;
}

static Expr* builtin_integrate_body(Expr* res) {
    if (res->type != EXPR_FUNCTION) return NULL;
    size_t argc = res->data.function.arg_count;
    if (argc < 2) return NULL;

    Expr* f = res->data.function.args[0];

    /* Thread over a list integrand: Integrate[{f1, ..., fn}, spec...] gives
     * {Integrate[f1, spec...], ..., Integrate[fn, spec...]}.  Integrate is
     * deliberately NOT Listable (that would also thread over a `{x, a, b}`
     * range spec), so the integrand-only threading is handled explicitly here.
     * We build the List of sub-Integrate calls and let the evaluator recurse
     * into each element (which stays symbolic if a piece cannot be done). */
    if (f->type == EXPR_FUNCTION &&
        f->data.function.head->type == EXPR_SYMBOL &&
        f->data.function.head->data.symbol.name == SYM_List) {
        size_t n = f->data.function.arg_count;
        Expr** elems = malloc(n * sizeof(Expr*));
        for (size_t i = 0; i < n; i++) {
            Expr** sub = malloc(argc * sizeof(Expr*));
            sub[0] = expr_copy(f->data.function.args[i]);
            for (size_t j = 1; j < argc; j++)
                sub[j] = expr_copy(res->data.function.args[j]);
            elems[i] = expr_new_function(expr_new_symbol(SYM_Integrate), sub, argc);
            free(sub);
        }
        Expr* out = expr_new_function(expr_new_symbol(SYM_List), elems, n);
        free(elems);
        return out;
    }

    /* Integrate#2: a multiple integral with an indefinite variable among its
     * specs, Integrate[f, x, y] or Integrate[f, {x, 0, 1}, y].  The second
     * and later specs were parsed as options (a bogus Integrate::method).  The
     * last spec is innermost: integrate over it, then over the rest.  An
     * all-definite multiple integral keeps the scoped definite path below. */
    {
        size_t pend = argc;
        while (pend > 2 && (head_is(res->data.function.args[pend - 1], SYM_Rule)
                            || head_is(res->data.function.args[pend - 1], SYM_RuleDelayed)))
            pend--;
        bool all_specs = pend >= 3, any_indef = false;
        for (size_t i = 1; all_specs && i < pend; i++) {
            Expr* s = res->data.function.args[i];
            if (s->type == EXPR_SYMBOL) { any_indef = true; continue; }
            if (!(s->type == EXPR_FUNCTION && s->data.function.head->type == EXPR_SYMBOL
                  && s->data.function.head->data.symbol.name == SYM_List
                  && s->data.function.arg_count >= 1
                  && s->data.function.args[0]->type == EXPR_SYMBOL))
                all_specs = false;
        }
        if (all_specs && any_indef) {
            size_t nopt = argc - pend;
            Expr** ia = malloc(sizeof(Expr*) * (2 + nopt));
            ia[0] = expr_copy(f);
            ia[1] = expr_copy(res->data.function.args[pend - 1]);
            for (size_t i = 0; i < nopt; i++) ia[2 + i] = expr_copy(res->data.function.args[pend + i]);
            Expr* inner = eval_and_free(expr_new_function(expr_new_symbol(SYM_Integrate), ia, 2 + nopt));
            free(ia);
            if (!inner || integ_mentions_integrate(inner)) { expr_free(inner); return NULL; }
            size_t on = argc - 1;
            Expr** oa = malloc(sizeof(Expr*) * on);
            oa[0] = inner;
            for (size_t i = 1; i + 1 < pend; i++) oa[i] = expr_copy(res->data.function.args[i]);
            for (size_t i = 0; i < nopt; i++) oa[pend - 1 + i] = expr_copy(res->data.function.args[pend + i]);
            Expr* outer = expr_new_function(expr_new_symbol(SYM_Integrate), oa, on);
            free(oa);
            return outer;
        }
    }

    /* A definite integral of a series in its own variable integrates the
     * truncated polynomial, as the reference does (Integrate[Series[Cos[x],
     * {x, 0, 5}], {x, 0, a}] is a - a^3/6 + a^5/120).  The definite machinery
     * would otherwise sample the series antiderivative at numbers, where a
     * SeriesData has no value (SeriesData::ssdn). */
    {
        Expr* f0 = res->data.function.args[0];
        Expr* sp = res->data.function.args[1];
        if (f0->type == EXPR_FUNCTION && f0->data.function.head->type == EXPR_SYMBOL &&
            f0->data.function.head->data.symbol.name == SYM_SeriesData &&
            f0->data.function.arg_count == 6 &&
            sp->type == EXPR_FUNCTION && sp->data.function.head->type == EXPR_SYMBOL &&
            sp->data.function.head->data.symbol.name == SYM_List &&
            sp->data.function.arg_count == 3 &&
            expr_eq(sp->data.function.args[0], f0->data.function.args[0])) {
            Expr** na = malloc(sizeof(Expr*) * argc);
            na[0] = eval_and_free(expr_new_function(expr_new_symbol(intern_symbol("Normal")),
                                                    (Expr*[]){ expr_copy(f0) }, 1));
            for (size_t i = 1; i < argc; i++) na[i] = expr_copy(res->data.function.args[i]);
            Expr* out = expr_new_function(expr_new_symbol(SYM_Integrate), na, argc);
            free(na);
            return out;
        }
    }

    /* Definite form: the second argument is a `{x, a, b}` range spec or a
     * `{x, z0, ..., zn}` complex line/contour spec.  Handles the iterated
     * multi-spec form too. */
    if (head_is(res->data.function.args[1], SYM_Element))
        return integrate_region_try(res);
    if (integrate_line_is_contour_spec(res->data.function.args[1])) {
        if (g_integrate_definite_depth == 0 && integrate_assumptions_unusable(res))
            return NULL;
        Expr* amb = integrate_ambient_assumptions(res);
        if (!amb) return integrate_definite_scoped_held(res);
        /* Assumptions defaults to $Assumptions: run the definite driver on a
         * copy carrying the ambient value as an explicit option, so every
         * stage reads it exactly as it reads the user's option.  res itself
         * is untouched, so a declined call stays as written. */
        Expr* res2 = integrate_with_option(res, SYM_Assumptions, amb);
        Expr* r = integrate_definite_scoped_held(res2);
        expr_free(res2);
        return r;
    }

    /* Trailing options are parsed as a loop below, so more than one is allowed
     * (`Integrate[f, x, Method -> "...", TimeConstraint -> 3]`).  The loop
     * rejects anything that is neither a recognised option nor a method name. */

    Expr* x = res->data.function.args[1];

    /* The integration variable must be a (single) symbol so we can
     * compute derivatives, partial fractions, ... in it. */
    if (x->type != EXPR_SYMBOL) return NULL;

    /* Applied InterpolatingFunction objects integrate to a fresh antiderivative
     * InterpolatingFunction, mirroring how D differentiates them.  This is
     * handled before the inexact-rationalisation scan below: the object embeds
     * Real sample data that must NOT be force-rationalised. */
    {
        Expr* interp = integrate_interp(f, x);
        if (interp) return interp;
    }

    /* SeriesData integrates term-by-term to a new SeriesData. Handle this
     * before the inexact-rationalisation scan and method cascade, none of
     * which understand the SeriesData head. */
    if (f->type == EXPR_FUNCTION &&
        f->data.function.head->type == EXPR_SYMBOL &&
        f->data.function.head->data.symbol.name == SYM_SeriesData &&
        f->data.function.arg_count == 6) {
        /* A series the term-by-term rule declines (a coefficient depending on
         * x other than through Log[x - x0], a moving expansion point) stays
         * unevaluated: the cascade below would treat SeriesData as an
         * ordinary function of its six slots. */
        return series_integrate(f, x);
    }

    /* Parse the optional Method -> "..." option.  `method_sub` captures the
     * user-pinned substitution from the
     * `{"DerivativeDivides", "Substitution" -> u}` list form (NULL otherwise);
     * it is freed below alongside `coerced`. */
    IntegrateMethod method = METHOD_AUTOMATIC;
    Expr* method_sub = NULL;
    /* An `Assumptions -> ...` option is accepted on the indefinite form for
     * surface compatibility (it constrains parameter domains); the indefinite
     * cascade does not yet consume it, so it is simply skipped here rather than
     * mis-parsed as a Method value. */
    /* TimeConstraint -> t bounds the kernel search of the one stage that is, by
     * measurement, nearly the whole cost of a cascade that fails to close (see
     * integrate_derivdivides.h).  Default 3 s; Infinity restores the unbounded
     * search.  A trailing option may appear in any order and any combination,
     * which is why this is a loop rather than the single-option test it replaced. */
    double time_constraint = INTEGRATE_DEFAULT_TIME_CONSTRAINT;
    bool time_constraint_given = false;
    for (size_t t = 2; t < argc; t++) {
        Expr* opt = res->data.function.args[t];
        if (option_lhs_is(opt, SYM_Assumptions)) continue;   /* accepted, not yet consumed */
        /* PrincipalValue selects a definite-integral mechanism; an
         * antiderivative has no interior poles to treat, so it is a no-op. */
        if (integrate_option_is(opt, "PrincipalValue")) continue;
        if (integrate_option_is(opt, "TimeConstraint")) {
            time_constraint = integrate_parse_time_constraint(opt->data.function.args[1]);
            time_constraint_given = true;
            continue;
        }
        if (integrate_option_is(opt, "GeneratedParameters")) continue;
        if (!option_lhs_is(opt, SYM_Method)) {
            integrate_bad_option_message(res, opt, 2);
            return NULL;
        }
        method = parse_method_option(opt, &method_sub);
        if (method == METHOD_INVALID && g_method_subopt_reported) return NULL;
        if (method == METHOD_INVALID) {
            static uint64_t last_warned_hash = 0;
            uint64_t h = expr_hash(res) ^ (eval_toplevel_id() * UINT64_C(0x9E3779B97F4A7C15));
            if (h != last_warned_hash) {
                mth_message("Integrate", "method", "Method option value is not one of \"Automatic\", \"BronsteinRational\", \"DerivativeDivides\", \"LinearRadicals\", \"QuadraticRadicals\", \"LinearRatioRadicals\", \"ChebychevAlgebraic\", \"GeneralisedGoursat\", \"GeneralisedGunther\", \"Weierstrass\", \"RischTranscendental\", \"CRCTable\", \"GRTable\", \"ParallelMixedTower\", \"ParallelMixedSpecial\", \"Trager\", \"TragerKauers\", \"Groebner\", \"Bronstein\", \"Bertrand\", \"NewtonLeibniz\", \"LineIntegral\".");
                last_warned_hash = h;
            }
            return NULL;
        }
    }

    /* Pythagorean pre-pass (see integrate_pythagorean_prepass): the indefinite
     * form of 1/(r^2 Cos[t]^2 + r^2 Sin[t]^2) came back as an ArcTan[Tan[t/2]]
     * + Floor[...] antiderivative of what is simply 1/r^2.  Re-enter with the
     * simplified integrand; if that does not close either, leave the user's
     * call as written. */
    if (method == METHOD_AUTOMATIC && x->type == EXPR_SYMBOL && int_pyth_gate(f, x)) {
        Expr* f2 = integrate_pythagorean_prepass(expr_copy(f), x);
        if (!expr_eq(f2, f)) {
            Expr** na = malloc(argc * sizeof(Expr*));
            na[0] = f2;
            for (size_t i = 1; i < argc; i++) na[i] = expr_copy(res->data.function.args[i]);
            Expr* call = expr_new_function(expr_copy(res->data.function.head), na, argc);
            free(na);
            Expr* r = eval_and_free(call);
            if (r && result_contains_head(r, "Integrate")) { expr_free(r); r = NULL; }
            if (method_sub) expr_free(method_sub);
            return r;
        }
        expr_free(f2);
    }

    /* A real variable (Assumptions -> Element[x, Reals], x > 0, ... or the
     * ambient $Assumptions): Abs, Sign, Max and Min of arguments in x are
     * written with UnitStep (Abs[u] = u (2 UnitStep[u] - 1), Max[a, b] =
     * a + (b - a) UnitStep[b - a], ...), whose step stage gives the
     * antiderivative continuous on the real line: Integrate[Abs[x], x,
     * Assumptions -> Element[x, Reals]] = -x^2/2 + x^2 UnitStep[x].  Over a
     * complex variable (the default) these heads are not holomorphic and have
     * no antiderivative, so without the assumption the integral stays as it
     * is (review_2 section 7). */
    if (method == METHOD_AUTOMATIC && integrate_real_step_rewrite_due(res, f, x)) {
        Expr* r = integrate_real_step_rewrite(f, x);
        if (r) return r;
    }

    /* Fail-memo short-circuit: if the deterministic cascade already returned
     * NULL for this exact (integrand, variable, method) earlier in THIS
     * top-level evaluation, it will do so again -- skip the redundant second
     * search and its duplicate diagnostics.  Keyed on the incoming integrand
     * `f`: both fixed-point passes see the same Orderless-canonicalised arg, so
     * their hashes match even though the eval clock churned between them.  See
     * the intg_fail_* declaration above. */
    uint64_t intg_hf = expr_hash(f);
    uint64_t intg_hx = expr_hash(x);
    intg_fail_sync_epoch(eval_toplevel_id());
    if (intg_fail_seen(intg_hf, intg_hx, (int)method)) {
        if (method_sub) expr_free(method_sub);
        return NULL;
    }

    /* Inexact integrands: route through the shared preprocessor in
     * common.c -- if `f` contains any inexact leaf, force-rationalise
     * it (with bit-exact ½-ulp fallback so transcendental floats like
     * N[Pi] still become rationals), integrate exactly, then
     * numericalise the result so the user observes inexact-in /
     * inexact-out semantics.  Same contract as Solve.
     *
     * The scan also captures the *minimum* precision (in bits) across
     * every inexact leaf, which is then used both as the rationalisation
     * tolerance and as the precision of the final numericalised result. */
    CommonInexactInfo inexact = common_scan_inexact(f);
    Expr* coerced = NULL;
    Expr* effective_f = f;
    /* For an inexact integrand the transcendental-Risch a^u debasing must stay OFF:
     * the float base is rationalised to a large exact fraction below, and debasing
     * it would fabricate an exact Log-based closed form that numericalises to a
     * degraded exponent (2.71828^x -> 2.71828^(0.999999 x)).  Inexact-in stays
     * inexact-out / unevaluated instead.  Restored before returning. */
    bool debase_saved = true;
    if (inexact.has_inexact) {
        debase_saved = rt_transcendental_set_debase(false);
        coerced = common_rationalize_input(f, inexact.min_bits);
        if (!coerced) { rt_transcendental_set_debase(debase_saved); return NULL; }
        effective_f = coerced;
        /* The fail-memo again, on the EXACT form (issue #191): this path runs
         * the cascade on `coerced`, so a failure the cascade already recorded
         * for that exact integrand in this top-level evaluation decides this
         * call too -- -0.5 + E^Cos[x] after -1/2 + E^Cos[x] (DSolve solves a
         * decimal equation exactly, then numericalises its answer).  Looked up,
         * never recorded: the exact call ran with a^u debasing ON, this one runs
         * with it OFF (above), and debasing is an exact rewrite that only adds
         * closed forms, so an exact failure implies this one -- while a failure
         * here says nothing about the exact call. */
        if (intg_fail_seen(expr_hash(coerced), intg_hx, (int)method)) {
            rt_transcendental_set_debase(debase_saved);
            expr_free(coerced);
            if (method_sub) expr_free(method_sub);
            return NULL;
        }
    }

    /* Enter the cascade one level deeper.  A sub-integral spawned by an internal
     * substitution (DerivativeDivides, ...) re-enters here at depth >= 2, which
     * is how the RischTranscendental stage tells the user's integrand from an
     * internal recursion variable when deciding whether to name it in a
     * nonelem diagnostic. */
    /* Arm the TimeConstraint for this descent, at the OUTERMOST frame only: the
     * deadline is absolute, so every nested re-entry from a stage's own recursion
     * inherits the same cutoff -- which is the point, since that fan-out is what
     * is being bounded.  An explicit `Method -> ...` is a deliberate request for
     * the full search and is left unbounded unless the caller passed
     * TimeConstraint themselves. */
    if (g_integrate_depth == 0 && (method == METHOD_AUTOMATIC || time_constraint_given))
        integrate_arm_budget(time_constraint, res->data.function.args[0],
                             res->data.function.args[1]);

    /* Integrate[c g, x] = c Integrate[g, x]: the cascade runs on g alone (see
     * integrate_split_constant).  The Integrate::nonelem diagnostic still names
     * the integrand as given (g_integrate_named_f). */
    Expr* split_c = NULL;
    Expr* split_g = NULL;
    Expr* named_saved = g_integrate_named_f;
    if (method == METHOD_AUTOMATIC
        && integrate_split_constant(effective_f, x, &split_c, &split_g)) {
        if (g_integrate_depth == 0) g_integrate_named_f = effective_f;
        effective_f = split_g;
    } else if (g_integrate_depth == 0) {
        g_integrate_named_f = NULL;
    }
    /* Over the integrand's own field: a kernel that cancels (issue #172). */
    Expr* reduced_f = NULL;
    if (method == METHOD_AUTOMATIC
        && (reduced_f = integrate_cancel_kernels(effective_f, x)) != NULL) {
        if (g_integrate_depth == 0 && !g_integrate_named_f) g_integrate_named_f = effective_f;
        effective_f = reduced_f;
    }

    const Expr* user_var_saved = g_integrate_user_var;
    if (g_integrate_depth == 0) g_integrate_user_var = x;
    g_integrate_depth++;
    /* Fresh top-level cascade: clear the Integrate::nonelem de-dup flag so the
     * first stage that proves non-elementarity (RischTranscendental or, after
     * it, ParallelMixedTower) speaks exactly once.  A sub-integral re-enters at
     * depth >= 2 and must NOT clear it. */
    if (g_integrate_depth == 1) {
        g_integrate_nonelem_announced = 0;
        g_integrate_cascade_quiet_depth = mth_msg_quiet_depth();
        intg_nonelem_pending_clear();   /* drop anything a longjmp stranded */
        intg_incomplete_pending_clear();
    }

    Expr* result = NULL;
    /* this frame decides whether the packages below may use the cascade */
    if (g_integrate_pinned && method == METHOD_AUTOMATIC) g_integrate_pinned_cascades++;
    int pin_saved = integrate_pin_set(method != METHOD_AUTOMATIC);
    bool cascade_nonelem = false;   /* a Trager/Bronstein certificate in this pass */
    bool trager_expired = false, bronstein_expired = false;   /* budget ran out: resume later */
    bool trager_nested_expired = false;   /* the nested-radical stage's budget ran out */
    bool trager_const_expired = false;    /* the algebraic-constant stage's budget ran out */
    switch (method) {
        case METHOD_AUTOMATIC:
            /* Depth 1 only: a NESTED pass (a stage recursing into Integrate --
             * the cascade switch runs at every depth) would otherwise flush the
             * outermost stage still in flight and charge it only the few ms
             * before the recursion began, losing the rest of its cost. */
            if (ip_enabled() && g_integrate_depth == 1) {
                ip_flush_inflight(); g_ip_entries++;
            }
            /* Integrate`$LastCascadeStage: a fresh outermost pass; None until
             * it ends (a run cut short by TimeConstrained leaves None, not the
             * previous call's stage) */
            if (g_integrate_depth == 1) {
                g_ip_close_stage = g_ip_cert_stage = -1;
                ip_publish_stage_value(expr_new_symbol(SYM_None));
            }
            IP_STAGE(IP_UNDEFINED, try_undefined(effective_f, x));
            /* A step factor with a linear argument, g(x) UnitStep[x - a]: the
             * continuous antiderivative (G(x) - G(a)) UnitStep[x - a].  Cheap
             * structural gate (a top-level step factor), and first because no
             * later stage integrates a step at all -- they would only grind. */
            IP_STAGE(IP_STEP,         integrate_step_indefinite_try(effective_f, x));
            /* (A + B Sin[k x]^2)^(+-1/2), (A + B Cos[k x])^(+-1/2): incomplete
             * EllipticF/E by definition -- a structural recogniser the cascade
             * would otherwise grind on for its whole budget. */
            if (!result) {
                result = integrate_elliptic_trig_indefinite(effective_f, x);
                ip_note_stage(IP_ELLIPTICTRIG, result, false);
            }
            if (!result) {
                result = try_invtrig_sawtooth(effective_f, x);
                ip_note_stage(IP_SAWTOOTH, result, false);
            }
            /* Stages 02-06 are correct by construction; their answers are
             * differentiated back all the same (integrate_verify_stage): a
             * decisive failure is a bug, and the stage then declines. */
            IP_STAGE(IP_RATIONAL,     integrate_verify_stage(IP_RATIONAL,
                                          try_rational(effective_f, x), effective_f, x));
            IP_STAGE(IP_LINRAD,       integrate_verify_stage(IP_LINRAD,
                                          try_linrad(effective_f, x), effective_f, x));
            IP_STAGE(IP_QUADRAD,      integrate_verify_stage(IP_QUADRAD,
                                          try_quadrad(effective_f, x), effective_f, x));
            IP_STAGE(IP_LINRATIORAD,  integrate_verify_stage(IP_LINRATIORAD,
                                          try_linratiorad(effective_f, x), effective_f, x));
            /* Chebychev binomial differentials: a fast, deterministic
             * rationalising substitution that closes (correct by construction),
             * so it runs ahead of the Eliminate/Solve search and Risch-Norman. */
            IP_STAGE(IP_CHEBYCHEV,    integrate_verify_stage(IP_CHEBYCHEV,
                                          try_chebychev(effective_f, x), effective_f, x));
            /* A binomial Chebychev proves non-elementary: DerivativeDivides'
             * substitution search spends 1-3 s on it and closes nothing (its
             * special-function forms come from ParallelMixedSpecial and the
             * Roach 2F1 stage below).  It matters most inside FunctionExpand:
             * the Formula algorithm's integration probes are such binomials,
             * and each paid that search. */
            bool binom_nonelem = !result && integrate_chebychev_nonelementary(effective_f, x);
            /* Fresnel: K Sin/Cos of a quadratic -> FresnelS/FresnelC by completing
             * the square (the trig sibling of the Gaussian -> Erf recognizer),
             * deterministic and diff-back verified. */
            IP_STAGE(IP_FRESNEL,      try_fresnel(effective_f, x));
            /* Polynomial times Gaussians -> Erf by completing the square once
             * per exponent (issue #270): closed form, no search, and the
             * x-free part of each exponent stays one factor E^k.  Ahead of
             * RischTranscendental, whose Erfi form with unnormalised symbolic
             * coefficients ((5 Pi^2 + 72 Pi^3)/(5 Pi^(5/2) + 72 Pi^(7/2)))
             * cost the definite integral of the issue 19 s of limits. */
            if (integrate_gaussian_gate(effective_f, x))
                IP_STAGE(IP_GAUSSIAN, integrate_gaussian_indefinite_try(effective_f, x));
            /* Symbolic power times an exponential -> incomplete Gamma.  Before the
             * general stages because they SEARCH on this shape (12.9 s to decline on
             * x^n E^(-x)); gated to a symbolic exponent, so nothing with a numeric
             * one is diverted from its elementary / Erf answer below. */
            IP_STAGE(IP_GAMMAPOWER,   try_gammapower(effective_f, x));
            /* The complete decision procedures for one radical: Trager (algebraic)
             * and Bronstein (a radical over a Log/Exp tower).  After the cheap
             * specialised radical stages (which give the familiar closed forms for
             * linear, quadratic and Chebychev radicals) and BEFORE the general
             * search stages -- Linearity's term-by-term split, DerivativeDivides'
             * substitution search, RischTranscendental -- which on these shapes
             * only grind: the 2026-11-12 cascade stress run timed out at 60 s in
             * exactly those three stages on integrands Bronstein closes in under
             * a second (term-by-term splitting also breaks the cancellation
             * between non-elementary terms that the whole integrand relies on).
             * Gated (structural, microseconds) and budgeted; a decline is fast and
             * the cascade continues unchanged; a certificate skips the remaining
             * elementary-only stages.  Skipped under g_integrate_no_special. */
            if (!g_integrate_no_special) {
                IP_STAGE(IP_BERTRAND,  try_bertrand_cascade(effective_f, x, &cascade_nonelem));
                /* GeneralisedGunther: one radicand, ~2 s CPU, never a certificate */
                if (!result && !cascade_nonelem)
                IP_STAGE(IP_GUNTHER,   try_gunther_cascade(effective_f, x));
                if (!result && !cascade_nonelem)
                IP_STAGE(IP_TRAGER,    try_trager_cascade(effective_f, x, &cascade_nonelem, &trager_expired));
                /* a held GeneralisedGunther answer (it kept a RootSum) against
                 * Trager's; when Trager's budget ran out and it still keeps a
                 * RootSum after its full presentation, it stays held until the
                 * later stages and the resumed Trager have had their turn
                 * (gu_take_held below), as they may still find a real form */
                {
                    bool gu_taken = false;
                    result = gu_take_held(result, effective_f, x, trager_expired, &gu_taken);
                    if (gu_taken) cascade_nonelem = trager_expired = false;   /* a verified answer */
                    if (gu_taken) ip_note_stage(IP_GUNTHER, result, false);
                }
                IP_STAGE(IP_BRONSTEIN, try_bronstein_cascade(effective_f, x, &cascade_nonelem,
                                                             &bronstein_expired));
            }
            /* Weierstrass before derivative-divides: it is a domain-specific,
             * deterministic algorithm for rational trig/hyperbolic integrands
             * that is guaranteed to close (and verified by construction), so it
             * runs ahead of the more expensive Eliminate/Solve substitution
             * search and ahead of Risch-Norman's complex-logarithm forms. */
            /* Linearity before Weierstrass: term-by-term over a Plus so trig
             * polynomials (Sin[2x]+Sin[3x], constant-coeff forcing sums) get the
             * clean additive antiderivative instead of a divergent/looping
             * tan-half-angle form.  Declines unless every term closes. */
            /* the early Risch probe for a large tower integrand (C1.2) */
            bool risch_early_done = false;
            {
                int ann0 = g_integrate_nonelem_announced;
                unsigned long zr0 = g_integrate_zero_region_count;
                IP_STAGE(IP_RISCHEARLY, try_rischtranscendental_early(effective_f, x, &risch_early_done));
                if (!result && (g_integrate_nonelem_announced != ann0 || g_integrate_zero_region_count != zr0)) cascade_nonelem = true;
            }
            IP_STAGE(IP_LINEARITY,    try_linearity(effective_f, x));
            /* Linear-argument substitution before Weierstrass: pull a shared
             * non-trivial linear argument a*x+b out of a rational trig integrand
             * (u = a*x+b) so the bare-argument form closes cleanly, instead of
             * Weierstrass exploding Sec[3x]^2 into a degree-12 Tan[x/2] rational.
             * Declines unless every x sits in a kernel of one such argument with
             * a kernel in a denominator, so other integrands are untouched. */
            IP_STAGE(IP_LINARG,       try_linarg(effective_f, x));
            IP_STAGE(IP_WEIERSTRASS,  try_weierstrass(effective_f, x));
            if (!binom_nonelem)
                IP_STAGE(IP_DERIVDIVIDES, try_derivdivides(effective_f, x));
            /* Chebychev binomials whose base is a binomial only after expansion
             * (Sqrt[2 c x^(5/2) + 4 d x^3] = x^(5/4) Sqrt[2 c + 4 d Sqrt[x]]).
             * After DerivativeDivides, which closes some of these (Sqrt[x +
             * Sqrt[x]]) in the integrand's own radical; the strict form keeps
             * its early slot above.  Profiled under the same stage. */
            IP_STAGE(IP_CHEBYCHEV,    integrate_verify_stage(IP_CHEBYCHEV,
                                          integrate_chebychev_general_try(effective_f, x), effective_f, x));
            /* Recursive transcendental Risch: correct by construction, adding
             * closed forms the earlier stages missed (logarithmic polynomials,
             * Gaussians -> Erf, exp/x -> ExpIntegralEi, 1/Log -> LogIntegral,
             * Log[1+ax]/x -> PolyLog).  The former RischNorman / RischNormanBlake
             * pmint heuristics that ran here were removed in v0.163 -- the
             * ParallelMixedTower stage below subsumes both. */
            /* A certificate here (the integrand has no elementary integral)
             * skips the elementary-only ParallelMixedTower and Goursat stages,
             * as Trager's and Bronstein's do: they could only grind (benchmark
             * 259: x Log[Tan[x]] Tan[x] (1 + Tan[x]^2) timed out there). */
            if (!risch_early_done) {
                int ann0 = g_integrate_nonelem_announced;
                unsigned long zr0 = g_integrate_zero_region_count;
                IP_STAGE(IP_RISCHTRANS,   try_rischtranscendental(effective_f, x));
                if (!result && (g_integrate_nonelem_announced != ann0 || g_integrate_zero_region_count != zr0)) cascade_nonelem = true;
            }
            IP_STAGE(IP_CRCTABLE,     try_crctable(effective_f, x));
            /* Log[g] times a trig/hyperbolic kernel -> one integration by parts.
             * After the cheap elementary stages (the `if (!result)` short-circuit
             * means it sees only integrands those declined) and before the
             * grinding tower / special-function tail, so the Log*trig family --
             * which otherwise costs ParallelMixedSpecial 3.8-12 s -- closes to a
             * Log*trig + SinIntegral/CosIntegral form.  Diff-back verified;
             * declines (cascade continues) on any mis-match. */
            /* Polylogarithm ladders: R(x) Log[a x + b]^k and polynomial x trig
             * rationals -> PolyLog closed forms.  Before LogByParts and the
             * grinding tower tail: cheap structural gate, exact construction,
             * diff-back accepted. */
            IP_STAGE(IP_POLYLOG,      try_polylogladder(effective_f, x));
            /* Bessel / Airy kernel products: one linear system in the kernels'
             * differential module, before the tower tail grinds on them. */
            IP_STAGE(IP_HOLONOMIC,    try_holonomic(effective_f, x));
            /* ...and the hypergeometric / MeijerG closed form when no
             * Bessel-product antiderivative exists. */
            IP_STAGE(IP_BESSELHYPER,  try_besselhyper(effective_f, x));
            IP_STAGE(IP_LOGBYPARTS,   try_logbyparts(effective_f, x));
            /* an Ei/Erf/Erfi/Erfc/li factor by parts (Campaign D7): the Risch
             * decision has no closed form for these, the by-parts residual is
             * elementary and often closes with another special function */
            IP_STAGE(IP_SPECIALBYPARTS, integrate_specialbyparts_try(effective_f, x));
            /* a trig/hyperbolic integrand in exponentials, and Log[g] by parts
             * with V = x (Campaign D7): Erf/Ei/PolyLog forms the stages above
             * reach only in the exponential spelling */
            if (!g_integrate_no_special)
                IP_STAGE(IP_EXPREWRITE, try_exp_rewrite(effective_f, x));
            /* The parallel Risch-Norman integrator over a mixed tower.  After
             * the CRC table so a tabled integral is answered cleanly and
             * cheaply rather than paying this stage's package load and search
             * on every case the table already covers.  Skipped for a pseudo-
             * elliptic F/R^p integrand (Goursat's exclusive domain): PMT's
             * tower search over that genus>0 algebraic curve only grinds --
             * tens of seconds before declining (e.g. 45s on
             * (t^4+2t^3-4)/(t^2 Sqrt[(t^2-1)(t^2-4)])) -- and closes nothing,
             * so the integrand goes straight to the Goursat stage that does.
             * The explicit Method -> "ParallelMixedTower" is unaffected.
             * Also skipped when g_integrate_no_special is raised (a speculative
             * sub-integral of LogByParts): a reduction that does not close at a
             * cheap stage must decline promptly, not grind the tower. */
            /* Nested radicals the stages above left open: Trager through the
             * unnesting pre-pass, ParallelMixedTower offered a short budget to
             * beat its answer (try_trager_nested).  A certificate ends the
             * elementary stages below; an expired budget defers Trager's
             * decision like the early stage's (the resumption below). */
            if (!g_integrate_no_special && !cascade_nonelem)
                IP_STAGE(IP_TRAGERNESTED, try_trager_nested(effective_f, x, &cascade_nonelem,
                                                             &trager_nested_expired));
            /* Radicals anywhere in a Log/Exp tower that are still open: Bronstein's
             * full algorithm (try_bronstein_general).  When the early stage's
             * budget ran out, its resumption below carries the full algorithm. */
            if (!g_integrate_no_special && !cascade_nonelem && !bronstein_expired && g_integrate_depth == 1)
                IP_STAGE(IP_BRONSTEINGENERAL, try_bronstein_general(effective_f, x, &cascade_nonelem));
            /* After a decision procedure ran out of its budget (Trager and
             * Bronstein are complete on their class, so it was still on its way
             * to a verdict), ParallelMixedTower gets only PMT_AFTER_EXPIRY_PROBE
             * CPU seconds here; the method is resumed below, and only when it
             * too declines does ParallelMixedTower run in full.  On the DDI
             * corpus (803 integrals) the full run here took 45 s and closed
             * nothing on danger-d1-v-p/m, which Trager answers in 23 s -- both
             * were lost to the 60 s limit -- while the quick closes after an
             * expiry (chebychev_5-vii, 1.2 s) fit in the probe.  After the
             * nested-radical stage's expiry the probe is
             * PMT_AFTER_NESTED_EXPIRY_PROBE.  Outermost Integrate only, as the
             * resumption itself. */
            bool dp_expired = (trager_expired || bronstein_expired || trager_nested_expired)
                              && g_integrate_depth == 1;
            bool pmt_ok = !g_integrate_no_special && !has_pseudoelliptic_radical(effective_f, x);
            if (pmt_ok && !cascade_nonelem) {
                if (dp_expired)
                    IP_STAGE(IP_PMT,  try_parallelmixedtower_probe(effective_f, x,
                                          trager_nested_expired ? PMT_AFTER_NESTED_EXPIRY_PROBE
                                                                : PMT_AFTER_EXPIRY_PROBE));
                else
                    IP_STAGE(IP_PMT,  try_parallelmixedtower(effective_f, x, true));
            }
            /* Goursat pseudo-elliptic (and cube-/fourth-root) reductions to
             * genus-0 curves.  Runs last, after ParallelMixedTower: it is a
             * specialist for pseudo-elliptic F/R^p (p in {1/2,1/3,2/3,1/4,3/4})
             * that the general methods above do not close, so every earlier
             * stage gets first crack at any integrand it also handles.  (The
             * grind-prone search stages -- linearity's product-split,
             * derivative-divides' Eliminate/Solve, and PMT's tower search --
             * are gated off above for exactly this F/R^p shape, on which they
             * only spin before declining, so such an integrand reaches this
             * stage promptly.)  Still correct-by-construction (an internal
             * differentiate-back guard), so a decline here leaves the integral
             * unevaluated rather than wrong.  Skipped under g_integrate_no_special
             * (a LogByParts speculative sub-integral). */
            if (!g_integrate_no_special && !cascade_nonelem)
                IP_STAGE(IP_GOURSAT,  try_goursat(effective_f, x));
            /* Trager / Bronstein resumed with no budget when their budgeted
             * attempt ran out and nothing since has closed the integrand (see
             * try_cascade_resumed).  Outermost Integrate only. */
            if (!g_integrate_no_special && !cascade_nonelem && g_integrate_depth == 1) {
                if (trager_expired)
                    IP_STAGE(IP_RESUMED, try_cascade_resumed("Integrate`Trager", effective_f, x,
                                                             &cascade_nonelem));
                if (bronstein_expired)
                    IP_STAGE(IP_RESUMEDBRONSTEIN, try_bronstein_general_resumed(effective_f, x,
                                                             &cascade_nonelem));
                if (trager_nested_expired)
                    IP_STAGE(IP_RESUMEDNESTED, try_trager_nested_resumed(effective_f, x, &cascade_nonelem));
            }
            {   /* the held GeneralisedGunther answer, if Trager's budget ran out:
                 * whatever closed the integrand since wins with fewer RootSums */
                bool gu_taken = false;
                result = gu_take_held(result, effective_f, x, false, &gu_taken);
                if (gu_taken) cascade_nonelem = false;
                if (gu_taken) ip_note_stage(IP_GUNTHER, result, false);
            }
            /* ParallelMixedTower in full, deferred from above, once the resumed
             * method has also declined */
            if (pmt_ok && dp_expired && !cascade_nonelem)
                IP_STAGE(IP_PMT,      try_parallelmixedtower(effective_f, x, true));
            /* ParallelMixedSpecial: the special-function stage, and the LAST
             * stage of the cascade.
             *
             * Last for two reasons. It is the only stage that may answer with a
             * non-elementary function (ExpIntegralEi, Erf, the elliptic family,
             * ...), and an ELEMENTARY antiderivative is always the better answer
             * -- so every stage that could produce one, Goursat's pseudo-elliptic
             * reductions included, gets first crack. And it is a general search,
             * so it costs least where it is reached only by integrands nothing
             * cheaper could close.
             *
             * Note it is NOT gated on has_pseudoelliptic_radical, unlike
             * ParallelMixedTower just above: that gate keeps the elementary-only
             * stage off a genus>0 F/R^p curve, where it grinds and closes
             * nothing, and an elliptic pencil is precisely what THIS stage
             * closes. try_parallelmixedspecial keeps the rational-structure skip.
             *
             * Complete answers only: the cascade calls the surface that returns
             * an antiderivative or declines, never the partial mode, so plain
             * Integrate[f, x] can no more return a half-solved
             * `answer + Inactive[Integrate][remainder, x]` than it could before.
             * Skipped under g_integrate_no_special (a LogByParts speculative
             * sub-integral): the whole point of the flag is to not pay this
             * search twice. */
            /* A binomial Chebychev proves non-elementary takes the smaller of
             * its 2F1 and a PMS elliptic pencil (try_binomial_special), so the
             * answer does not depend on PMS_BINOMIAL_BUDGET_SECONDS. */
            if (!g_integrate_no_special && binom_nonelem)
                IP_STAGE(IP_PMS,      try_binomial_special(effective_f, x, IP_PMS));
            else if (!g_integrate_no_special)
                IP_STAGE(IP_PMS,      try_parallelmixedspecial(effective_f, x,
                                                               PMS_CASCADE_BUDGET_SECONDS));
            /* Trager on an algebraic-constant integrand that nothing above
             * closed, ParallelMixedSpecial included (try_trager_constants) */
            if (!g_integrate_no_special && !cascade_nonelem)
                IP_STAGE(IP_TRAGERCONST, try_trager_constants(effective_f, x, &cascade_nonelem,
                                                              &trager_const_expired));
            /* Adamchik-Marichev eq. 26 (Roach`RunIndefinite): x^s F(c x^q),
             * F with a Meijer G form, integrates to one G function, which
             * FunctionExpand writes as pFq or named functions. After every
             * other stage, ParallelMixedSpecial included: its answers are
             * usually hypergeometric, and anything an earlier stage closes
             * keeps that form. Its own budget; skipped under
             * g_integrate_no_special like the other tail stages. */
            /* A binomial Chebychev proves non-elementary had its 2F1 in the
             * PMS slot above (integrate_chebychev_hypergeometric: exact,
             * branch-safe).  Roach's route to the same 2F1 went through a
             * FunctionExpand that cost ~6 s when the 2F1 has no named form,
             * and wrote (b + a x^r)^q as b^q (1 + a x^r/b)^q, wrong off the
             * principal branch (1/Sqrt[-1 + x^6] for |x| < 1), so it is
             * skipped for them. */
            if (!g_integrate_no_special && !binom_nonelem)
                IP_STAGE(IP_ROACH,    try_roach_indefinite(effective_f, x,
                                                           ROACH_INDEFINITE_BUDGET_SECONDS));
            /* The G&R table, LAST: a reference table is the fallback after
             * every algorithm, so an integrand any method closes keeps that
             * method's form.  It holds only formulas the cascade did not close
             * (tools/gr/build_table.py), a lookup is one hashed bucket, and
             * every answer is diff-checked before it is returned. */
            IP_STAGE(IP_GRTABLE,      try_grtable(effective_f, x));
            /* the algebraic-constant stage resumed with no budget, after its
             * budget ran out and nothing since closed the integrand (R4-C04).
             * Outermost Integrate only, as the other resumed stages. */
            if (trager_const_expired && !g_integrate_no_special && !cascade_nonelem && g_integrate_depth == 1)
                IP_STAGE(IP_RESUMEDCONST, try_cascade_resumed("Integrate`Trager", effective_f, x, &cascade_nonelem));
            /* the outermost Automatic pass is over: Integrate`$LastCascadeStage */
            if (g_integrate_depth == 1) ip_publish_stage(result != NULL && !eval_is_inflight_unwind(result));
            break;
        case METHOD_RATIONAL: {
            IntratMethodOptions saved_ro;
            intrat_method_options_install(&g_rational_method_opts, &saved_ro);
            result = try_rational(effective_f, x);
            intrat_method_options_restore(&saved_ro);
            break;
        }
        case METHOD_DERIVATIVE_DIVIDES:
            /* Explicit method runs the thorough Eliminate/Solve search in
             * addition to the direct quotient (the Automatic cascade uses the
             * direct strategy only).  A user-pinned `"Substitution" -> u`
             * restricts the search to that single kernel. */
            result = method_sub
                   ? integrate_derivdivides_with_sub(effective_f, x, method_sub)
                   : integrate_derivdivides_full(effective_f, x);
            break;
        case METHOD_LINEAR_RADICALS:
            result = try_linrad(effective_f, x);
            break;
        case METHOD_QUADRATIC_RADICALS:
            result = try_quadrad(effective_f, x);
            break;
        case METHOD_LINEAR_RATIO_RADICALS:
            result = try_linratiorad(effective_f, x);
            break;
        case METHOD_CHEBYCHEV:
            result = integrate_chebychev_general_try(effective_f, x);
            break;
        case METHOD_GENERALISED_GOURSAT:
            result = try_generalised_goursat(effective_f, x);
            break;
        case METHOD_GENERALISED_GUNTHER:
            result = try_generalised_gunther(effective_f, x);
            break;
        case METHOD_LAURENT_POLYNOMIAL_REDUCTION:
            result = try_laurent(effective_f, x);
            break;
        case METHOD_WEIERSTRASS:
            result = integrate_jeffrey_full(effective_f, x);
            break;
        case METHOD_RISCH_TRANSCENDENTAL:
            result = try_rischtranscendental(effective_f, x);
            break;
        case METHOD_CRCTABLE:
            result = try_crctable(effective_f, x);
            break;
        case METHOD_GRTABLE:
            result = try_grtable(effective_f, x);
            break;
        case METHOD_POLYLOG_LADDER:
            result = try_polylogladder(effective_f, x);
            break;
        case METHOD_HOLONOMIC:
            result = try_holonomic(effective_f, x);
            break;
        case METHOD_BESSEL_HYPERGEOMETRIC:
            result = try_besselhyper(effective_f, x);
            break;
        case METHOD_PARALLEL_MIXED_TOWER:
            /* Explicit request: no internal time budgets (builtin_integrate_pmt). */
            result = try_parallelmixedtower(effective_f, x, false);
            break;
        case METHOD_PARALLEL_MIXED_SPECIAL:
            /* Explicit request: the package's full $SpecialTimeBudget, not the
             * cascade's tight one (see PMS_CASCADE_BUDGET_SECONDS). */
            result = try_parallelmixedspecial(effective_f, x, 0);
            break;
        case METHOD_TRAGER: {
            const char* saved_ap = g_trager_algebraic_part_active;
            g_trager_algebraic_part_active = g_trager_algebraic_part_parsed;
            result = try_trager(effective_f, x, "Integrate`Trager");
            g_trager_algebraic_part_active = saved_ap;
            break;
        }
        case METHOD_TRAGER_KAUERS: {
            const char* saved_ap = g_trager_algebraic_part_active;
            g_trager_algebraic_part_active = g_trager_algebraic_part_parsed;
            result = try_trager(effective_f, x, "Integrate`TragerKauers");
            g_trager_algebraic_part_active = saved_ap;
            break;
        }
        case METHOD_GROEBNER:
            result = try_trager(effective_f, x, "Integrate`Groebner");
            break;
        case METHOD_BRONSTEIN:
            result = try_bronstein(effective_f, x);
            break;
        case METHOD_BERTRAND:
            result = try_bertrand(effective_f, x);
            break;
        case METHOD_UNDEFINED:
            result = try_undefined(effective_f, x);
            break;
        case METHOD_ROACH:
            /* Adamchik-Marichev eq. 26: the indefinite form of the Meijer G
             * method; unbudgeted when pinned. */
            result = try_roach_indefinite(effective_f, x, 0);
            break;
        case METHOD_NEWTON_LEIBNIZ:
        case METHOD_LINE_INTEGRAL:
        case METHOD_RESIDUE:
        case METHOD_DIFF_UNDER_INT:
        case METHOD_RAMANUJAN:
        case METHOD_SYMMETRY:
        case METHOD_BETA:
        case METHOD_TRIG_POWER:
        case METHOD_SINPOW_MONO:
        case METHOD_OSC_POWER:
        case METHOD_RATIONAL_LOG:
        case METHOD_INTEGRAL_REP:
        case METHOD_MEIJER_CONV:
        case METHOD_PIECEWISE:
        case METHOD_SERIES:
        case METHOD_KING:
        case METHOD_GLASSER:
        case METHOD_FEYNMAN_PARAM:
        case METHOD_WALLIS_SERIES:
            /* Definite-only mechanisms: each evaluates an integral over an
             * interval and has no antiderivative to offer, so the indefinite
             * Integrate[f, x, Method -> <one of them>] is left unevaluated
             * (no message: a recognised method that does not apply declines
             * silently, as a pinned indefinite method does on an integrand
             * outside its class).  They used to fall through into the Roach
             * case above, which answered with an unbudgeted Meijer-G search:
             * Method -> "TrigPower" integrated x E^x, and "Beta" ran 6 s. */
            break;
        case METHOD_INVALID:
            break;  /* unreachable: handled above */
    }
    g_integrate_pinned = pin_saved;

    /* Single post-method normalisation chokepoint: flatten x-free
     * reciprocal/product powers across every method's output, and — for
     * radical-bearing antiderivatives — recombine the algebraic part and
     * tidy inverse-trig arguments.  Runs on the symbolic result before the
     * inexact path numericalises it.  See intsimp_finalize. */
    g_integrate_named_f = named_saved;   /* no stage announces past this point */
    if (result && split_c) result = integrate_apply_constant(split_c, result);
    if (result) {
        /* the rewrite is an identity up to a constant, or it is undone */
        Expr* before = expr_copy(result);
        result = intsimp_finalize(result, x);   /* takes ownership */
        result = integrate_verify_rewrite(before, result, x, effective_f);
    }
    if (result && method == METHOD_AUTOMATIC && g_integrate_depth == 1 && !inexact.has_inexact)
        result = integrate_real_arctanh(effective_f, result, x);
    if (split_c) expr_free(split_c);
    if (split_g) expr_free(split_g);
    if (reduced_f) expr_free(reduced_f);

    if (coerced) expr_free(coerced);
    if (method_sub) expr_free(method_sub);

    if (inexact.has_inexact && result) {
        /* A rationalised primitive can have a tiny common factor multiplying
         * huge integer coefficients.  Absorb it while still exact, before
         * Chop can erase a finite contribution at a bound (issue #306). */
        result = internal_inexact_rescale_absorb(result);
        /* common_numericalize_result keeps the base of E^u: Integrate[
         * E^(-0.5 x), x] is -2. E^(-0.5 x), not -2./2.71828^(0.5 x) (audit
         * DSolve#1). */
        Expr* numeric = common_numericalize_result(result, inexact.min_bits);
        expr_free(result);
        result = numeric;
    }

    rt_transcendental_set_debase(debase_saved);   /* no-op unless the inexact path disabled it */

    g_integrate_depth--;
    g_integrate_user_var = user_var_saved;

    /* The cascade is over: a stage that proved non-elementarity gets to speak
     * only if no LATER stage produced a closed form.  ParallelMixedSpecial now
     * answers a good many integrands RischTranscendental had already proved
     * non-elementary, and warning about an answer we are about to print is
     * noise. */
    if (g_integrate_depth == 0) {
        /* A certificate outranks "implementation incomplete": report the
         * latter only when nothing answered and nothing was proved. */
        bool proved = g_integrate_nonelem_pending_f != NULL || g_integrate_nonelem_announced;
        if (result) intg_nonelem_pending_clear(); else intg_nonelem_pending_flush();
        if (!result && !proved && g_integrate_definite_depth == 0 && g_integrate_quiet == 0) {
            if (g_integrate_incomplete_pending_why)
                {
                    const char* saved_label = g_trager_method_label;
                    g_trager_method_label = g_integrate_incomplete_pending_label;
                intg_incomplete_message_kind(g_integrate_incomplete_pending_f,
                                                 g_integrate_incomplete_pending_x,
                                                 g_integrate_incomplete_pending_why,
                                                 g_integrate_incomplete_pending_kind);
                    g_trager_method_label = saved_label;
                }
            else if (method == METHOD_AUTOMATIC)
                intg_scope_incomplete(f, x);
        }
        intg_incomplete_pending_clear();
    }

    /* Record a failure so the fixed-point loop's redundant re-entry on the
     * identical integrand (same top-level evaluation) short-circuits above.
     * Only the outermost user call arms the memo: an inner sub-integral's
     * failure is expected and must not suppress an unrelated outer retry. */
    if (!result && g_integrate_depth == 0 && !eval_abort_raised())  /* not a cut-short run */
        intg_fail_record(intg_hf, intg_hx, (int)method);

    return result;
}

/* ------------------------------------------------------------------ *
 *  Method symbols of the package-backed stages                        *
 * ------------------------------------------------------------------ *
 * Integrate`PolyLogLadder / Holonomic / BesselHypergeometric [f, x] and
 * Integrate`MeijerConvolution[f, {x, 0, Infinity}] run one stage alone, as
 * every other method has a qualified symbol: the stage's own try_* (lazy
 * load, decline tests, verification), the antiderivative or value on
 * success, unevaluated on a decline (the Integrate`Weierstrass convention). */
static bool intg_indef_args(Expr* res) {
    return res->type == EXPR_FUNCTION && res->data.function.arg_count == 2 &&
           res->data.function.args[1]->type == EXPR_SYMBOL;
}
static Expr* builtin_integrate_polylogladder(Expr* res) {
    if (!intg_indef_args(res)) return NULL;
    int pin = integrate_pin_toplevel();
    Expr* r = try_polylogladder(res->data.function.args[0], res->data.function.args[1]);
    g_integrate_pinned = pin;
    return r;
}
static Expr* builtin_integrate_holonomic(Expr* res) {
    if (!intg_indef_args(res)) return NULL;
    int pin = integrate_pin_toplevel();
    Expr* r = try_holonomic(res->data.function.args[0], res->data.function.args[1]);
    g_integrate_pinned = pin;
    return r;
}
static Expr* builtin_integrate_besselhyper(Expr* res) {
    if (!intg_indef_args(res)) return NULL;
    int pin = integrate_pin_toplevel();
    Expr* r = try_besselhyper(res->data.function.args[0], res->data.function.args[1]);
    g_integrate_pinned = pin;
    return r;
}
/* [f, {x, a, b}, Assumptions -> as]: true with x, a, b, as (NULL when absent)
 * borrowed from res; false for any other shape or option. */
static bool intg_definite_args(Expr* res, Expr** x, Expr** a, Expr** b, Expr** as) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count < 2) return false;
    Expr* spec = res->data.function.args[1];
    if (!head_is(spec, SYM_List) || spec->data.function.arg_count != 3 ||
        spec->data.function.args[0]->type != EXPR_SYMBOL) return false;
    *x = spec->data.function.args[0];
    *a = spec->data.function.args[1];
    *b = spec->data.function.args[2];
    *as = NULL;
    for (size_t t = 2; t < res->data.function.arg_count; t++) {
        Expr* opt = res->data.function.args[t];
        if ((head_is(opt, SYM_Rule) || head_is(opt, SYM_RuleDelayed)) &&
            opt->data.function.arg_count == 2 &&
            opt->data.function.args[0]->type == EXPR_SYMBOL &&
            opt->data.function.args[0]->data.symbol.name == SYM_Assumptions) {
            *as = opt->data.function.args[1];
            continue;
        }
        return false;
    }
    return true;
}
/* Integrate`MeijerConvolution[f, {x, 0, Infinity}, Assumptions -> a]. */
static Expr* builtin_integrate_meijerconv(Expr* res) {
    Expr *x, *a, *b, *as;
    if (!intg_definite_args(res, &x, &a, &b, &as)) return NULL;
    int pin = integrate_pin_toplevel();
    Expr* r = try_meijer_convolution(res->data.function.args[0], x, a, b, as);
    g_integrate_pinned = pin;
    return r;
}
/* Integrate`WallisSeries[f, {x, a, b}]: the Bessel/Struve integral
 * representations over k Pi/2 bounds. */
static Expr* builtin_integrate_wallis(Expr* res) {
    Expr *x, *a, *b, *as;
    if (!intg_definite_args(res, &x, &a, &b, &as)) return NULL;
    int pin = integrate_pin_toplevel();
    Expr* r = try_wallis_series(res->data.function.args[0], x, a, b);
    g_integrate_pinned = pin;
    return r;
}
/* Integrate`GRTable[f, x] / [f, {x, a, b}, Assumptions -> as]: the pinned
 * method's table lookup (a ConditionalExpression answer is kept, as pinned). */
static Expr* builtin_integrate_grtable(Expr* res) {
    Expr *x, *a, *b, *as, *r;
    int pin = integrate_pin_toplevel();
    if (intg_indef_args(res))
        r = try_grtable(res->data.function.args[0], res->data.function.args[1]);
    else if (intg_definite_args(res, &x, &a, &b, &as))
        r = try_grtable_definite(res->data.function.args[0], x, a, b, as, true);
    else
        r = NULL;
    g_integrate_pinned = pin;
    return r;
}
/* Integrate`Roach[f, x] / [f, {x, a, b}, Assumptions -> as]: the pinned
 * method -- the indefinite G-function form unbudgeted; a definite integral
 * by Carlson's elliptic reduction first, then the one- and two-G theorems. */
static Expr* builtin_integrate_roach(Expr* res) {
    Expr *x, *a, *b, *as, *r;
    int pin = integrate_pin_toplevel();
    if (intg_indef_args(res)) {
        r = try_roach_indefinite(res->data.function.args[0], res->data.function.args[1], 0);
    } else if (intg_definite_args(res, &x, &a, &b, &as)) {
        Expr* f = res->data.function.args[0];
        r = integrate_elliptic_try(f, x, a, b, as);
        if (!r) r = try_roach(f, x, a, b, as, 0, false, false);
    } else {
        r = NULL;
    }
    g_integrate_pinned = pin;
    return r;
}

void integrate_init(void) {
    /* nesting counters a TimeConstrained unwind must restore */
    tc_register_unwind_counter(&exp_rewrite_depth);
    tc_register_unwind_counter(&g_irs_depth);
    tc_register_unwind_counter(&g_iv_depth);
    tc_register_unwind_counter(&gr_depth);
    tc_register_unwind_counter(&lin_whole_depth);
    tc_register_unwind_counter(integrate_linarg_depth_counter());
    symtab_add_builtin("Integrate", builtin_integrate);
    /* A TimeConstrained timeout that siglongjmps out of a definite integral
     * must not leave the definite depth raised, or every later Integrate::nonelem
     * would be deferred forever. */
    tc_register_unwind_counter(&g_integrate_definite_depth);
    tc_register_unwind_counter(&g_intg_renamed_n);
    tc_register_unwind_counter(&g_intg_disp_n);
    tc_register_unwind_counter(&g_intg_extracting);
    tc_register_unwind_counter(&g_integrate_pinned);
    tc_register_unwind_counter(integrate_idiv_defer_counter());
    /* Raised around speculative quadratures all over DSolve; a TimeConstrained abort
     * inside one left it raised for the rest of the session (every later
     * Integrate::nonelem silenced, and the Risch stage gated on it skipped). */
    tc_register_unwind_counter(&g_integrate_quiet);
    /* The cascade depth: a timeout inside a NESTED Integrate (e.g. a
     * DerivativeDivides candidate's bounded sub-integral) left it raised, so every
     * later top-level Integrate ran as "nested" -- Integrate::nonelem silenced for
     * the rest of the session, and the depth-1 bookkeeping skipped. */
    tc_register_unwind_counter(&g_integrate_depth);
    /* LogByParts' speculative sub-integral guard, same shape. */
    tc_register_unwind_counter(&g_integrate_no_special);
    tc_register_unwind_counter(&g_integrate_no_hypergeometric);

    /* The ParallelMixedTower method symbol (lazy-loads src/internal/mixed/
     * ParallelMixed.m on first use).  Registered here so the qualified-symbol
     * surface Integrate`ParallelMixedTower[f, x] works from a cold session. */
    /* the public ParallelMixed` and KummerRadicals` functions evaluate in a
     * fresh session (autoload stubs; see builtin_pmt_autoload) */
    {
        static const char* const pm_public[][2] = {
            { "ParallelMixed`Tower",
              "ParallelMixed`Tower[gens, derivs, q, m] is the differential tower F(gens)(y), y^m = q, of the parallel mixed-tower integrator." },
            { "ParallelMixed`TowerD",
              "ParallelMixed`TowerD[T, u] is the derivation of the tower T applied to an element u given by its coordinates." },
            { "ParallelMixed`BuildTower",
              "ParallelMixed`BuildTower[f, x] constructs the differential tower of f: {T, the integrand on T, the back-substitution, y}." },
            { "ParallelMixed`ClassifyPrime",
              "ParallelMixed`ClassifyPrime[T, p] classifies the primes over p: {branch, eta, delta, special} (Definition 4.3)." },
            { "ParallelMixed`CertifyNonconstant",
              "ParallelMixed`CertifyNonconstant[tau, gens] decides whether a residue tau is not a constant: True, False or Undecided." },
            { "ParallelMixed`ParallelIntegrateMixed",
              "ParallelMixed`ParallelIntegrateMixed[f, x] integrates f by the parallel (Risch-Norman) method over a simple radical in a mixed tower." },
            { "ParallelMixed`ParallelMixedData",
              "ParallelMixed`ParallelMixedData[f, x] describes one run of ParallelIntegrateMixed on f as an Association (tower, primes, residues, logands, bounds, ansatz, rungs, verdict, certificate)." },
        };
        for (size_t i = 0; i < sizeof pm_public / sizeof pm_public[0]; i++) {
            symtab_add_builtin(pm_public[i][0], builtin_pmt_autoload);
            symtab_set_docstring(pm_public[i][0], pm_public[i][1]);
        }
        static const char* const km_public[][2] = {
            { "KummerRadicals`KummerSplit",
              "KummerRadicals`KummerSplit[f, x] writes f, rational in x and flat radicals, as Kummer pieces {{M, g, single}, ...} with f = Sum g M." },
            { "KummerRadicals`KummerIntegrate",
              "KummerRadicals`KummerIntegrate[pieces, f, x, integrators] integrates f piece by piece over its Kummer split." },
            { "KummerRadicals`KummerRationalize",
              "KummerRadicals`KummerRationalize[f, x] writes f with a denominator free of radicals." },
            { "KummerRadicals`PowerFreeRoot",
              "KummerRadicals`PowerFreeRoot[R, L] is {root, sf, c}: R^(1/L) = c sf^(1/L) with sf L-th-power free." },
        };
        for (size_t i = 0; i < sizeof km_public / sizeof km_public[0]; i++) {
            symtab_add_builtin(km_public[i][0], builtin_kummer_autoload);
            symtab_set_docstring(km_public[i][0], km_public[i][1]);
        }
        mathilda_lazy_context_register("ParallelMixed`", pmt_lazy_load);
        mathilda_lazy_context_register("KummerRadicals`", kummer_lazy_load);
    }
    symtab_add_builtin("Integrate`ParallelMixedTower", builtin_integrate_pmt);
    symtab_get_def("Integrate`ParallelMixedTower")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("Integrate`ParallelMixedTower",
        "Integrate`ParallelMixedTower[f, x] integrates f with respect to x by the "
        "parallel (Risch-Norman) method over a simple radical in a mixed "
        "transcendental tower (S. Blake, Parallel Integration over Simple Radical "
        "Extensions II). Called directly it returns the package's raw value: the "
        "antiderivative, {\"not elementary\", ...} (a certificate) or {\"failed\", "
        "reason, ...}; Integrate's cascade and Method -> \"ParallelMixedTower\" treat "
        "either list as a decline. When the method PROVES "
        "the integrand has no elementary antiderivative it issues Integrate::nonelem, "
        "as RischTranscendental does. Called directly (or via Method -> "
        "\"ParallelMixedTower\") it has no internal time budget; the Automatic "
        "cascade bounds it by $ParallelMixedTimeBudget.");
    /* The GeneralisedGoursat method symbol (lazy-loads
     * src/internal/goursat/GeneralisedGoursat.m). */
    symtab_add_builtin("Integrate`GeneralisedGoursat", builtin_integrate_generalised_goursat);
    symtab_get_def("Integrate`GeneralisedGoursat")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("Integrate`GeneralisedGoursat",
        "Integrate`GeneralisedGoursat[f, x] integrates f in Q(x, R^(1/n)), n in {2, 3, 4}, "
        "a single squarefree radicand R of genus 1 (deg R in {3, 4} for n = 2, {2, 3} for "
        "n = 3, a(x - e)^4 + b for n = 4), by the root-free generalisation of Goursat's "
        "pseudo-elliptic reduction: Hermite reduction on y^n = R, the Klein four-group, "
        "Goursat's order-3 substitutions and the cube-root eigen-decomposition through "
        "covariants of R, descent by polynomial remainders, and second-level reductions of "
        "third-kind residuals. It returns the antiderivative (verified exactly by formal "
        "differentiation), {\"not elementary\", partial, residual} when the integral of "
        "residual (f = D[partial, x] + residual) is proved non-elementary, or $Failed. "
        "Bounded by Integrate`$GeneralisedGoursatBudget seconds (default 30); as the Automatic "
        "cascade's pseudo-elliptic stage, by Integrate`$GeneralisedGoursatCascadeBudget "
        "(default 10), and only an elementary answer is taken there.");
    /* The GeneralisedGunther method symbol (lazy-loads
     * src/internal/gunther/GeneralisedGunther.m). */
    symtab_add_builtin("Integrate`GeneralisedGunther", builtin_integrate_generalised_gunther);
    symtab_get_def("Integrate`GeneralisedGunther")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("Integrate`GeneralisedGunther",
        "Integrate`GeneralisedGunther[f, x] integrates f in K(x, R^(1/n)) -- one radicand R, "
        "a polynomial or rational function of x over Q, Q(params) or Q(theta), any n >= 2 -- "
        "as a reduced sum of Guenther pullbacks u = A/(B y^j), y^n = R, by Algorithm G of "
        "Blake's Guenther paper: a Hermite step, the residues, the Pade (extended Euclid) "
        "reconstruction of u and the integer N (Riemann-Hurwitz for n >= 3, the order "
        "modulo good primes for n = 2). It returns the antiderivative, verified exactly "
        "(PossibleZeroQ[D[F, x] - f]) and presented like the radical engine's, or $Failed "
        "when it declines; a decline never asserts non-elementarity. Bounded by "
        "Integrate`$GeneralisedGuntherBudget CPU seconds (default 30). Also a stage of the "
        "Automatic cascade, after Bertrand and before the early Trager stage (budget "
        "$GuntherCascadeBudget; there it never issues a certificate).");
    /* The LaurentPolynomialReduction method symbol (lazy-loads
     * src/internal/laurent/LaurentReduction.m). */
    symtab_add_builtin("Integrate`LaurentPolynomialReduction", builtin_integrate_laurent);
    symtab_get_def("Integrate`LaurentPolynomialReduction")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("Integrate`LaurentPolynomialReduction",
        "Integrate`LaurentPolynomialReduction[f, x] integrates f in K(x, R^(1/n)) -- one radicand "
        "R, a polynomial or rational function of x, over Q, Q(params) or with algebraic constants "
        "-- by Algorithm L of Blake's Laurent paper: each component f r^(n/m) is reduced to "
        "Integral A(u) Q(u)^(n/m) du, u a Laurent polynomial in a Moebius frame with poles among "
        "0, oo and the rational zeros and poles of the integrand, deg Q in {1, 2}. The type of u "
        "is read off the orders (or two residues) of the integrand, u is one polynomial square "
        "root and A comes from two remainders; nothing is searched for. It returns the "
        "antiderivative, verified exactly (PossibleZeroQ[D[F, x] - f]) and presented like the "
        "radical engine's; {\"reduced\", F, g} when only the odd part of A integrates (m >= 3, "
        "deg Q = 2; f = D[F, x] + g, verified); or $Failed when no tight Laurent reduction exists "
        "in the frames tried (a decline never asserts non-elementarity). Bounded by "
        "Integrate`$LaurentPolynomialReductionBudget CPU seconds (default 30). Method only: not "
        "a stage of the Automatic cascade.");
    /* The package-backed stages' method symbols (lazy-load their .m). */
    symtab_add_builtin("Integrate`PolyLogLadder", builtin_integrate_polylogladder);
    symtab_get_def("Integrate`PolyLogLadder")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("Integrate`PolyLogLadder",
        "Integrate`PolyLogLadder[f, x] integrates R0(x) + Sum R_ik(x) Log[a_i x + b_i]^k -- R "
        "rational in x, each logarithm of a LINEAR argument, denominators of degree <= 4 with "
        "roots of any multiplicity, symbolic parameters allowed -- in polylogarithms: in the "
        "kernel variable W = a x + b, partial fractions over the roots of R's denominator and "
        "the ladder Int Log[W]^k/(W - c) = Log[W]^k Log[1 - W/c] + k Sum (-1)^t (k-1)!/(k-1-t)! "
        "Log[W]^(k-1-t) PolyLog[t+2, W/c]. Also a polynomial times a rational function of "
        "trig, hyperbolic and exponential functions of linear arguments (x^2 Csc[x], "
        "x/(1 + E^x)), through one exponential kernel. The answer is checked by "
        "differentiation; unevaluated when the integrand is outside the class. Also a stage "
        "of the Automatic cascade (src/internal/PolyLogLadder.m).");
    symtab_add_builtin("Integrate`Holonomic", builtin_integrate_holonomic);
    symtab_get_def("Integrate`Holonomic")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("Integrate`Holonomic",
        "Integrate`Holonomic[f, x] integrates x^alpha L(x) times monomials in Bessel (J, Y, "
        "I, K), Airy (Ai, Bi) and trig (Sin, Cos) kernels of linear arguments by a rational "
        "ansatz in their finite differential module: each family spans a 2-dimensional "
        "space closed under d/dx (orders nu0 + k rewritten by the three-term recurrence), "
        "F = x^alpha Sum c_(M,k) x^k M is sought by a linear system, exact by construction "
        "and re-checked symbolically. The lower exponent bound is exact (the regular "
        "singular point 0); the upper one is a heuristic (super-reduction at Infinity is "
        "not implemented), so unevaluated means no answer in the window tried, not "
        "non-elementary. Also a stage of the Automatic cascade (src/internal/Holonomic.m).");
    symtab_add_builtin("Integrate`BesselHypergeometric", builtin_integrate_besselhyper);
    symtab_get_def("Integrate`BesselHypergeometric")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("Integrate`BesselHypergeometric",
        "Integrate`BesselHypergeometric[f, x] integrates c x^m Z1(w) or c x^m Z1(w) Z2(w), "
        "w = b x^p, Z in {BesselJ, BesselY, BesselI, BesselK}, in closed form as "
        "HypergeometricPFQ or MeijerG: the defining series (J_mu J_nu by Chu-Vandermonde as "
        "a 2F3), term-by-term integration of x^m w^lam pFq(kap w^2) (a Log[x] term when the "
        "new parameter is a non-positive integer), and Mellin-Barnes MeijerG forms for "
        "integer or symbolic orders of Y and K. For the integrals with no antiderivative in "
        "Bessel functions (Z_nu^2, Z_nu, J_mu J_nu with mu - nu non-integer); in the "
        "Automatic cascade it runs after Holonomic. Unevaluated outside the class "
        "(src/internal/BesselHyper.m).");
    symtab_add_builtin("Integrate`GRTable", builtin_integrate_grtable);
    symtab_get_def("Integrate`GRTable")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("Integrate`GRTable",
        "Integrate`GRTable[f, x] and Integrate`GRTable[f, {x, a, b}] (option Assumptions) look "
        "f up in the Gradshteyn & Ryzhik integral table (lazy-loaded): an indefinite entry, or a "
        "definite one whose conditions are decided from Assumptions; a condition they leave open "
        "gives a ConditionalExpression. A closed answer with no free symbols is checked against "
        "NIntegrate. Unevaluated when no entry matches. Also a stage of the Automatic cascade, "
        "where a ConditionalExpression is a decline.");
    symtab_add_builtin("Integrate`Roach", builtin_integrate_roach);
    symtab_get_def("Integrate`Roach")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("Integrate`Roach",
        "Integrate`Roach[f, x] and Integrate`Roach[f, {x, a, b}] (option Assumptions) integrate "
        "by the Meijer G method (Adamchik-Marichev 1990, Roach 1996-97): each factor written as "
        "a G function from the PBM 8.4 table (elementary, Bessel and Bessel products, Erf, Ei, "
        "Si/Ci, Fresnel, incomplete Gamma, elliptic K/E, pFq, U, MeijerG). A definite integral "
        "on any real interval: first R(x, Sqrt[P]), P a cubic or quartic, by Carlson's elliptic "
        "reduction, then the one- and two-G theorems under the PBM 2.24.1 conditions; an "
        "indefinite one by int_0^y t^(a-1) G(w t) dt = y^a G'(w y). The G result is reduced by "
        "FunctionExpand and checked (numerically when definite, by differentiation when "
        "indefinite); a ConditionalExpression when Assumptions do not prove the conditions. "
        "Unbudgeted here; unevaluated on a decline (src/internal/RoachIntegrate.m).");
    symtab_add_builtin("Integrate`WallisSeries", builtin_integrate_wallis);
    symtab_get_def("Integrate`WallisSeries")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("Integrate`WallisSeries",
        "Integrate`WallisSeries[f, {x, a, b}] evaluates a trigonometric polynomial times "
        "E^, Cos, Sin, Cosh or Sinh of a Sin[x] + b Cos[x] over endpoints that are integer "
        "multiples of Pi/2 (the Bessel and Struve integral representations): the kernel's "
        "power series is integrated term by term (Wallis integrals), each parity half summed "
        "as a 1F2 from its term ratio and reduced to BesselI/J, StruveL/H or elementary "
        "functions by FunctionExpand. a Sin[x] + b Cos[x] with both a, b non-zero needs whole "
        "periods. Exact; unevaluated on a decline (src/internal/WallisSeries.m).");
    symtab_add_builtin("Integrate`MeijerConvolution", builtin_integrate_meijerconv);
    symtab_get_def("Integrate`MeijerConvolution")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("Integrate`MeijerConvolution",
        "Integrate`MeijerConvolution[f, {x, 0, Infinity}] (option Assumptions) evaluates "
        "C x^alpha K1(x) K2(x) over the half line by the Meijer G convolution theorem "
        "(Prudnikov-Brychkov-Marichev 2.24.1.1): each kernel -- BesselJ, BesselY, BesselK, "
        "BesselJ^2, E^(-p x), E^(-p x^2), Cos, Sin, (a^2 + x^2)^-r -- is written as a "
        "G-function of u = x^2, the product integrated to one MeijerG and reduced to named "
        "functions where possible. Valid only where each kernel identity holds at its scale "
        "(Re b > 0 for BesselY, BesselK; Re p > 0 for E^(-p x)) and the integral converges "
        "(Integrate`ConvergenceCertificate), both proved from Assumptions. Unevaluated on a "
        "decline (src/internal/MeijerConvolution.m).");
    symtab_add_builtin("Integrate`VerificationStats", builtin_integrate_verification_stats);
    symtab_get_def("Integrate`VerificationStats")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("Integrate`VerificationStats",
        "Integrate`VerificationStats[] gives the session's counts of the differentiation "
        "checks on indefinite antiderivatives, as {row -> {\"Pass\" -> n, "
        "\"PassPowerExpand\" -> n, \"Inconclusive\" -> n, \"Fail\" -> n, \"Skipped\" -> n, \"Seconds\" -> t}, ...}, t the wall time spent checking. "
        "A row is a cascade stage whose answer is checked by the zero test behind "
        "PossibleZeroQ applied to D[F, x] - f (02 BronsteinRational to 06 "
        "ChebychevAlgebraic, and 18 ParallelMixedSpecial for the special-function "
        "answer of a non-elementary binomial), or \"Rewrite\": the final "
        "normalisation of every answer, checked as D[rewritten - original, x] == 0. "
        "A failing stage answer is dropped (the stage declines); a rewrite that does "
        "not pass is undone. An audit counter, never a message.");
    symtab_add_builtin("Integrate`PinnedCascadeCount", builtin_integrate_pinned_cascade_count);
    symtab_get_def("Integrate`PinnedCascadeCount")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("Integrate`PinnedCascadeCount",
        "Integrate`PinnedCascadeCount[] is the number of Automatic Integrate calls made "
        "so far in the session from inside a pinned method (see Integrate`PinnedMethodQ). "
        "An audit counter: the difference across one Integrate[f, x, Method -> \"X\"] "
        "is how often method X handed a sub-problem to the Automatic cascade.");
    symtab_add_builtin("Integrate`PinnedMethodQ", builtin_integrate_pinned_q);
    symtab_get_def("Integrate`PinnedMethodQ")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("Integrate`PinnedMethodQ",
        "Integrate`PinnedMethodQ[] is True while the innermost Integrate call was given "
        "an explicit Method -> \"X\" (or a method's qualified symbol such as "
        "Integrate`Trager[f, x] runs outside any Integrate), False under Automatic. A "
        "method package reads it to keep a pinned call inside its own algorithm: it "
        "then never hands a sub-problem to the Automatic cascade.");
    symtab_add_builtin("Integrate`InsideQ", builtin_integrate_inside_q);
    symtab_get_def("Integrate`InsideQ")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("Integrate`InsideQ",
        "Integrate`InsideQ[] is True while an Integrate call (indefinite or definite) is "
        "being evaluated, False outside every one. A method package reads it to treat its "
        "own entry point called outside Integrate (Trager`TragerIntegrate at the prompt) "
        "as a pinned request of the method.");
    /* The Trager / TragerKauers method symbols (lazy-load
     * src/internal/trager/Trager.m). */
    symtab_add_builtin("Integrate`Trager", builtin_integrate_trager);
    /* ?Trager`* and ?Bronstein`* (Names on those contexts) load the packages
     * first, so their libraries are listed in a fresh session too */
    mathilda_lazy_context_register("Trager`", trager_lazy_load);
    mathilda_lazy_context_register("Bronstein`", bronstein_lazy_load);
    symtab_get_def("Integrate`Trager")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("Integrate`Trager",
        "Integrate`Trager[f, x] integrates f, an algebraic function of x over Qbar, by "
        "Trager's algorithm (Trager 1984): one radical r(x)^(1/n), r in Q(x), by the "
        "radical engine for simple radical extensions; several radicals, nested radicals "
        "and real roots Surd[u, n] by the Kummer split, Unnest and the general plane-curve "
        "engine; algebraic-number constants and symbolic parameters in the constant "
        "field. The steps: Hermite reduction on an integral "
        "basis, Rothstein-Trager residues, residue divisors as ideals, principal "
        "generators by normalisation at infinity, and torsion orders by reduction "
        "modulo two primes. It returns the antiderivative (verified exactly), "
        "{\"not elementary\", reason} -- a proof, also announced as Integrate::nonelem "
        "-- {\"implementation incomplete\", reason} -- a site not implemented yet "
        "(some combinations of symbolic parameters with constants, Pi and E together), "
        "announced as Integrate::incomplete -- or {\"failed\", reason}, announced under "
        "a pinned method as Integrate::tragerfail; an integrand that is not an algebraic "
        "function of x is announced as Integrate::tragerclass.");
    symtab_add_builtin("Integrate`TragerKauers", builtin_integrate_trager_kauers);
    symtab_get_def("Integrate`TragerKauers")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("Integrate`TragerKauers",
        "Integrate`TragerKauers[f, x] is Integrate`Trager with the logarithmic part "
        "found by Kauers' Groebner-basis heuristic (Kauers 2008): for each irreducible "
        "factor of the residue polynomial, the least power of the residue ideal that is "
        "principal modulo the curve gives the logand. Faster on many inputs but "
        "incomplete: it returns {\"failed\", reason} where the heuristic does not "
        "close. Non-elementarity certificates come only from the shared Hermite and "
        "residue stages.");
    symtab_add_builtin("Integrate`Groebner", builtin_integrate_groebner);
    symtab_get_def("Integrate`Groebner")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("Integrate`Groebner",
        "Integrate`Groebner[f, x] integrates f, an algebraic function of x, through "
        "Trager's pipeline with the logarithmic part of each component decided by "
        "Groebner bases (src/internal/trager/GroebnerLogPart.m): on a one-point model "
        "of the curve (a C_ab model, or the ring of the functions with poles only at a "
        "rational place, presented by Miura's relations), the Q-basis residue divisors as pairs of "
        "ideals, their only possible orders by reduction modulo two primes, and one "
        "principality test each by the weighted (pole-order) monomial order -- a "
        "decision procedure. It returns the verified antiderivative, {\"not elementary\", "
        "reason} (announced as Integrate::nonelem), or {\"failed\", reason} where no "
        "rational place is found or the constant field is not Q; there is no fallback to "
        "Trager's construction.");
    /* The public routines of the Groebner decision procedure: autoload stubs,
     * so they evaluate in a fresh session (Trager.m defines them). */
    {
        static const char* const gb_public[][2] = {
            { "Trager`GroebnerLogPart",
              "Trager`GroebnerLogPart[f, x] decides the elementarity of the integral of f (algebraic over Q: one radical power on a curve Y^m = G, several components, nested radicals and several radicands through Unnest and the Kummer split) by the Groebner decision procedure on a one-point model of each curve and returns its record (Curve, Model, Residues, QBasis, Divisors, Ideals, Orders, Bases, Weights, Degrees, Generators, LogPart, Remainder, Verdict, Certificate, Engine)." },
            { "Trager`ResidueDivisorIdeals",
              "Trager`ResidueDivisorIdeals[f, x] is the Q-basis residue divisors delta_j = A_j - B_j of f as pairs of ideals on its one-point model." },
            { "Trager`WeightedOrder",
              "Trager`WeightedOrder[m, G, x] is the one-point (C_ab) model of Y^m = G(x) with its pole-order weighted monomial order, or None." },
            { "Trager`GroebnerTorsionOrder",
              "Trager`GroebnerTorsionOrder[f, x] is the only possible order of each Q-basis residue divisor of f, by reduction modulo two good primes (Infinity with a certificate when they disagree)." },
            { "Trager`OnePointModel",
              "Trager`OnePointModel[y^m == G, {x, y}] is a one-point model of the curve y^m = G(x) over Q: the ring of the functions with poles only at a rational place P (at infinity when there is one, else an ordinary point), presented by Groebner relations in Miura's form -- the Weierstrass semigroup at P, functions u_i of pole orders n_i from the Riemann-Roch spaces L(k P), and the weighted order under which leading monomials give pole orders. A C_ab curve is its own model." },
            { "Trager`PrincipalGenerator", NULL },
        };
        for (size_t i = 0; i < sizeof gb_public / sizeof gb_public[0]; i++) {
            symtab_add_builtin(gb_public[i][0], builtin_trager_public_autoload);
            if (gb_public[i][1]) symtab_set_docstring(gb_public[i][0], gb_public[i][1]);
        }
    }
    /* The Bronstein method symbol (lazy-loads src/internal/bronstein/Bronstein.m). */
    symtab_add_builtin("Integrate`Bronstein", builtin_integrate_bronstein);
    symtab_get_def("Integrate`Bronstein")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("Integrate`Bronstein",
        "Integrate`Bronstein[f, x] integrates f, an elementary function of x built from "
        "rational operations, logarithms, exponentials and algebraic functions at any level "
        "(nested radicals, several radicals, radicals inside a logarithm or an exponential), "
        "by Bronstein's algorithm (Bronstein "
        "1990): Hermite reduction at the normal places, reduction at the special places, "
        "residues and the resultant criterion, residue divisors over the coefficient "
        "field Q(x, ...) with torsion orders by specialization, and the algebraic part "
        "by a certified Risch differential equation. Purely algebraic integrands go to "
        "Trager's algorithm, purely transcendental ones to the transcendental Risch "
        "algorithm. It returns the antiderivative (verified), {\"not elementary\", "
        "reason} -- a proof, also announced as Integrate::nonelem -- {\"implementation "
        "incomplete\", reason} -- no verdict: a transcendental constant, or a branch not "
        "implemented yet, announced as Integrate::incomplete -- or {\"failed\", reason} "
        "(a non-elementary input or a resource bound). A symbol other than x (not a System` "
        "constant) is a symbolic parameter, a constant with derivative 0: verdicts are exact "
        "over Q(parameters), so an antiderivative holds outside a Zariski-closed set of "
        "parameter values and a non-elementarity certificate outside a countable one.");
    /* The Bertrand method symbol (lazy-loads src/internal/bertrand/Bertrand.m). */
    symtab_add_builtin("Integrate`Bertrand", builtin_integrate_bertrand);
    symtab_get_def("Integrate`Bertrand")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("Integrate`Bertrand",
        "Integrate`Bertrand[f, x] integrates f, a rational function of x and one square root "
        "Sqrt[b(x)], b in Q(x), whose curve y^2 = f has genus >= 1, by Bertrand's algorithm "
        "(Bertrand 1994): hyperelliptic Hermite reduction, residues in +- pairs, residue divisors "
        "in Mumford form, torsion orders by Cantor's arithmetic modulo two good primes, and the "
        "logand u + v y by one extended Euclidean algorithm. An even-degree radicand is moved to "
        "an odd model through a rational root, or a root over a number field. It returns the "
        "antiderivative (verified), {\"not elementary\", reason} -- a proof, also announced as "
        "Integrate::nonelem -- or {\"failed\", reason} (outside its class: parameters, "
        "algebraic constants, several radicals, genus 0).");
    symtab_add_builtin("Integrate`BertrandCascade", builtin_integrate_bertrand_cascade);
    symtab_get_def("Integrate`BertrandCascade")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("Integrate`BertrandCascade",
        "Integrate`BertrandCascade[f, x] is Integrate`Bertrand[f, x] as the Automatic Integrate "
        "cascade calls it: an even-degree radicand with no rational root (a model over a number "
        "field, slower than Trager there) declines at once, so that Trager decides it.");
    /* The per-method decision predicates (DownValues of the packages; these
     * builtins load the package on the first call -- see method_eiq_autoload). */
    symtab_add_builtin("Trager`ElementaryIntegralQ", builtin_trager_eiq);
    symtab_get_def("Trager`ElementaryIntegralQ")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("Trager`ElementaryIntegralQ",
        "Trager`ElementaryIntegralQ[f, x] decides whether f has an antiderivative\n"
        "elementary in x by Trager's algorithm (Method -> \"Trager\"): True if the method\n"
        "exhibits an elementary closed form (verified exactly), False if it proves none\n"
        "exists (a pole at infinity or a nonzero holomorphic part of the Hermite remainder,\n"
        "a residue divisor of infinite order), or unevaluated, with an\n"
        "ElementaryIntegralQ::undec message, when f is not an algebraic function of x,\n"
        "reaches a site not implemented yet, or the method has no verdict.");
    symtab_add_builtin("Bronstein`ElementaryIntegralQ", builtin_bronstein_eiq);
    symtab_get_def("Bronstein`ElementaryIntegralQ")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("Bronstein`ElementaryIntegralQ",
        "Bronstein`ElementaryIntegralQ[f, x] decides whether f has an antiderivative\n"
        "elementary in x by Bronstein's algorithm (Method -> \"Bronstein\"): True if the\n"
        "method exhibits an elementary closed form (verified), False if it proves none\n"
        "exists (residue and Risch-DE certificates on the tower of logarithms,\n"
        "exponentials and algebraic functions), or unevaluated, with an\n"
        "ElementaryIntegralQ::undec message, when the method has no verdict.\n"
        "Other symbols than x are parameters: the verdict is generic over Q(parameters).");
    symtab_add_builtin("Bronstein`ParameterBranchFreeQ", builtin_bronstein_param_branch);
    symtab_get_def("Bronstein`ParameterBranchFreeQ")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("Bronstein`ParameterBranchFreeQ",
        "Bronstein`ParameterBranchFreeQ[f, x] is True when no branch of a radical or logarithm of f "
        "is fixed by the sign of a symbolic parameter, so that a non-elementarity certificate for f "
        "holds for generic parameters. It is False for a x + Sqrt[a^2 x^2], which is 2 a x or 0, and "
        "when the function field of f could not be built.");
    symtab_add_builtin("Bertrand`ElementaryIntegralQ", builtin_bertrand_eiq);
    symtab_get_def("Bertrand`ElementaryIntegralQ")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("Bertrand`ElementaryIntegralQ",
        "Bertrand`ElementaryIntegralQ[f, x] decides whether f has an antiderivative\n"
        "elementary in x by Bertrand's algorithm (Method -> \"Bertrand\"): True if the\n"
        "method exhibits an elementary closed form (verified), False if it proves none\n"
        "exists (a second-kind pole at infinity, a holomorphic remainder, a residue\n"
        "divisor of infinite order), or unevaluated, with an ElementaryIntegralQ::undec\n"
        "message, when f is outside one square root over Q of genus >= 1.");
    symtab_add_builtin("Bertrand`BertrandData", builtin_bertrand_data);
    symtab_get_def("Bertrand`BertrandData")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("Bertrand`BertrandData",
        "Bertrand`BertrandData[f, x] runs Bertrand's algorithm on f (a rational function of x and one "
        "square root, genus >= 1) and returns its intermediate objects as an Association instead of "
        "an antiderivative: \"Genus\", \"Curve\" (the squarefree radicand f, w^2 = f), \"w\", "
        "\"RationalPart\" and \"B\" (integrand = RationalPart + B w); the model \"OddModel\" F(t) in "
        "\"ModelVariable\", \"WeierstrassPoint\" (Infinity for odd degree, else the root a moved to "
        "infinity), \"Transformation\" (x -> a + 1/t, or None), \"WeierstrassPolynomial\" (the "
        "irreducible factor a is a root of when a is not rational, else None); \"Hermite\" -> {U, P, Q} "
        "(B w dx = d(U w) + P/(Q w) dx on the model); \"ResiduePolynomial\" R(Z), \"ResidueField\" "
        "(\"Q\" or its minimal polynomial), \"Residues\", \"QBasis\"; \"Divisors\" -> the basis "
        "divisors E_i in Mumford form {A, B}; \"GoodPrimes\", \"OrdersModP\" (per divisor, "
        "<|p -> order of E_i mod p|>), \"CandidateOrders\" (the only possible order n_i, Infinity "
        "when none); \"Generators\" -> {u, v} with u + v w of divisor n_i E_i (None when n_i E_i is "
        "not principal), \"LogCoefficients\"; and \"Verdict\" (\"Elementary\", \"NonElementary\", "
        "\"Declined\" or \"Failed\") with \"Reason\". A key is present only when its stage ran. The "
        "log part is always the Q-basis construction, and the order of each E_i is computed at every "
        "good prime.");
    symtab_add_builtin("GeneralisedGoursat`ElementaryIntegralQ", builtin_goursat_eiq);
    symtab_get_def("GeneralisedGoursat`ElementaryIntegralQ")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("GeneralisedGoursat`ElementaryIntegralQ",
        "GeneralisedGoursat`ElementaryIntegralQ[f, x] decides whether f has an\n"
        "antiderivative elementary in x by the generalised Goursat reduction (Method ->\n"
        "\"GeneralisedGoursat\"): True if the method exhibits an elementary closed form\n"
        "(verified exactly), False if it proves none exists (a nonzero Hermite-reduced\n"
        "residual of the second kind), or unevaluated, with an ElementaryIntegralQ::undec\n"
        "message, when f is outside Q(x, R^(1/n)), n in {2, 3, 4}, of genus 1, the\n"
        "residual is of the third kind, or Integrate`$GeneralisedGoursatBudget runs out.");
    /* The Automatic-cascade gates of the Trager / Bronstein stages, and their budgets. */
    symtab_add_builtin("Integrate`CascadeGateQ", builtin_integrate_cascadegateq);
    symtab_get_def("Integrate`CascadeGateQ")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("Integrate`CascadeGateQ",
        "Integrate`CascadeGateQ[\"Trager\" | \"Bronstein\" | \"BronsteinGeneral\" | \"Bertrand\" | \"BertrandNested\" | \"GeneralisedGunther\", f, x] is the structural "
        "gate of the Trager / Bronstein / Bertrand stage of the Automatic Integrate cascade: True "
        "when f is an algebraic function of x with a radical (Trager), has a radical whose radicand "
        "contains a Log/Exp kernel of x and no other functions (Bronstein), has a radical of x and a "
        "transcendental kernel anywhere (BronsteinGeneral), or is an algebraic "
        "function of x whose radicals are all square roots of one radicand (Bertrand), or has nested "
        "radicals whose outer radicals are square roots of one radicand (BertrandNested, the Bertrand "
        "attempt at the nested-radical stage), or is an algebraic function of x whose radicals all "
        "have one radicand (GeneralisedGunther).");
    {   /* symtab_add_own_value copies both pattern and value */
        Expr* sym = expr_new_symbol("$TragerCascadeBudget");
        Expr* rhs = expr_new_integer(TRAGER_CASCADE_BUDGET_DEFAULT);
        symtab_add_own_value("$TragerCascadeBudget", sym, rhs);
        expr_free(sym); expr_free(rhs);
        sym = expr_new_symbol("$BronsteinCascadeBudget");
        rhs = expr_new_integer(BRONSTEIN_CASCADE_BUDGET_DEFAULT);
        symtab_add_own_value("$BronsteinCascadeBudget", sym, rhs);
        expr_free(sym); expr_free(rhs);
        sym = expr_new_symbol("$BertrandCascadeBudget");
        rhs = expr_new_integer(BERTRAND_CASCADE_BUDGET_DEFAULT);
        symtab_add_own_value("$BertrandCascadeBudget", sym, rhs);
        expr_free(sym); expr_free(rhs);
        sym = expr_new_symbol("$GuntherCascadeBudget");
        rhs = expr_new_integer(GUNTHER_CASCADE_BUDGET_DEFAULT);
        symtab_add_own_value("$GuntherCascadeBudget", sym, rhs);
        expr_free(sym); expr_free(rhs);
        sym = expr_new_symbol("Integrate`$CascadeParameters");
        rhs = expr_new_function(expr_new_symbol(SYM_List), (Expr*[]){ expr_new_string("Trager"),
            expr_new_string("BronsteinGeneral") }, 2);
        symtab_add_own_value("Integrate`$CascadeParameters", sym, rhs);
        expr_free(sym); expr_free(rhs);
    }
    {   /* Integrate`$LastCascadeStage: None until an Automatic Integrate runs */
        Expr* sym = expr_new_symbol(SYM_IntegrateLastCascadeStage);
        Expr* rhs = expr_new_symbol(SYM_None);
        symtab_add_own_value(SYM_IntegrateLastCascadeStage, sym, rhs);
        expr_free(sym); expr_free(rhs);
    }
    symtab_set_docstring(SYM_IntegrateLastCascadeStage,
        "Integrate`$LastCascadeStage is the name of the stage that closed the last outermost "
        "Automatic Integrate[f, x] (indefinite): a string such as \"BronsteinRational\", "
        "\"DerivativeDivides\", \"RischTranscendental\", \"Bertrand\", \"GeneralisedGunther\", "
        "\"Trager\", \"TragerNested\", \"Bronstein\", \"BronsteinGeneral\", \"ParallelMixedTower\", "
        "\"GeneralisedGoursat\", \"ParallelMixedSpecial\" (mostly the Method -> \"...\" name of "
        "the stage's algorithm). When nothing answered and a stage proved the integrand has no "
        "elementary antiderivative it is \"<stage> (certificate)\", e.g. \"Bertrand (certificate)\"; "
        "None when neither (or before any Automatic Integrate). Set only by the outermost frame: "
        "a sub-integral a stage computes does not change it. A pinned Method -> \"...\" call "
        "leaves it unchanged; a call answered from the failure memo of the same evaluation keeps "
        "the value of the first pass.");
    symtab_set_docstring("Integrate`$CascadeParameters",
        "Integrate`$CascadeParameters (default {\"Trager\", \"BronsteinGeneral\"}) names the stages of the Automatic "
        "Integrate cascade that an integrand with symbolic parameters may reach: a list of stage "
        "names (\"Trager\", \"Bronstein\", \"BronsteinGeneral\", ...), True for all, False for none. "
        "\"Trager\" also covers Trager inside ParallelMixedTower's Kummer pieces. A parameter is "
        "a transcendental constant: an antiderivative holds for all values outside a proper "
        "Zariski-closed set, a non-elementary verdict outside a countable set. "
        "Method -> \"Trager\" | \"Bronstein\" answers parametric integrands regardless.");
    symtab_set_docstring("$TragerCascadeBudget",
        "$TragerCascadeBudget is the CPU-time budget in seconds (default 10) of the Trager "
        "stage of the Automatic Integrate cascade. Past it the cascade moves on to its later "
        "stages, and if none of them closes the integral, Trager is resumed with no budget before "
        "the special-function stages. Infinity removes the budget. An explicit Method -> \"Trager\" "
        "is unbudgeted.");
    symtab_set_docstring("$BertrandCascadeBudget",
        "$BertrandCascadeBudget is the CPU-time budget in seconds (default 10) of the Bertrand "
        "stage of the Automatic Integrate cascade, which runs just before Trager on integrands "
        "with one square root. Past it, or on a decline, Trager runs as before. Infinity removes "
        "the budget. An explicit Method -> \"Bertrand\" is unbudgeted.");
    symtab_set_docstring("$GuntherCascadeBudget",
        "$GuntherCascadeBudget is the CPU-time budget in seconds (default 2) of the "
        "GeneralisedGunther stage of the Automatic Integrate cascade, which runs just before "
        "Trager on integrands with one radicand. Past it, or on a decline, Trager runs as before; "
        "a found answer is then presented under a budget of its own. Infinity removes the budget. "
        "An explicit Method -> \"GeneralisedGunther\" uses Integrate`$GeneralisedGuntherBudget.");
    symtab_set_docstring("$BronsteinCascadeBudget",
        "$BronsteinCascadeBudget is the CPU-time budget in seconds (default 10) of the Bronstein "
        "stage of the Automatic Integrate cascade. Past it the cascade moves on to its later "
        "stages, and if none of them closes the integral, Bronstein is resumed with no budget before "
        "the special-function stages. Infinity removes the budget. An explicit Method -> \"Bronstein\" "
        "is unbudgeted.");
    /* The ParallelMixedSpecial method symbol (lazy-loads
     * src/internal/ParallelMixedSpecial.m, which loads Part II itself). */
    symtab_add_builtin("Integrate`ParallelMixedSpecial", builtin_integrate_pms);
    symtab_get_def("Integrate`ParallelMixedSpecial")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("Integrate`ParallelMixedSpecial",
        "Integrate`ParallelMixedSpecial[f, x] integrates f with respect to x by the "
        "SPECIAL-FUNCTION stage of the parallel (Risch-Norman) method over a mixed "
        "tower (S. Blake): the ansatz of Integrate`ParallelMixedTower extended with "
        "special-function kernels, so the answer may contain ExpIntegralEi, "
        "LogIntegral, Erf, Erfc, Erfi, the incomplete Gamma[s, z], SinIntegral, "
        "CosIntegral, or the elliptic EllipticF, EllipticE and EllipticPi of a "
        "pencil. It returns the antiderivative (verified by differentiation, with no "
        "integral left unevaluated), or a certificate / failure list "
        "that Integrate's cascade treats as a decline. The public entry with "
        "\"Details\" is ParallelMixed`ParallelIntegrateSpecial. When the method PROVES the "
        "integrand has no elementary antiderivative it issues Integrate::nonelem.");
    /* Its public entry, ParallelMixed`ParallelIntegrateSpecial (see
     * builtin_pm_integrate_special): registered here so it is callable in a
     * fresh session, before the ParallelMixed` package is read. */
    symtab_add_builtin("ParallelMixed`ParallelIntegrateSpecial", builtin_pm_integrate_special);
    symtab_get_def("ParallelMixed`ParallelIntegrateSpecial")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("ParallelMixed`ParallelIntegrateSpecial",
        "ParallelMixed`ParallelIntegrateSpecial[f, x] integrates f in x by the special-function "
        "stage of the parallel integrator (the method Integrate[f, x, Method -> "
        "\"ParallelMixedSpecial\"]) and returns the antiderivative, verified by differentiation, "
        "in elementary functions and the special functions of a kernel: ExpIntegralEi, "
        "LogIntegral, SinIntegral, CosIntegral, Erf, Erfc, Erfi, Gamma[s, z] at rational s, and "
        "EllipticF, EllipticE, EllipticPi of an elliptic pencil (a cubic or a Legendre quartic "
        "radicand). Otherwise it returns a list: {\"not elementary\", ...} (a proof), "
        "{\"not in class\", ...}, or {\"failed\", reason, ...}; an unverified candidate and an "
        "answer that leaves an integral unevaluated are failures. Options: \"Details\" -> True "
        "returns an Association with keys \"Answer\", \"Elementary\" (the elementary part), "
        "\"Terms\" (the special terms), \"Kernels\" (per kernel: its kind, coefficient, the "
        "kernel element, the special function, and its data -- s, v, omega for Gamma[s, -v]; "
        "generator, radicand and pole for an elliptic kernel), \"Certificate\" (of "
        "non-elementarity), \"Independence\", \"Necessity\" and \"Additive\"; \"Partial\" "
        "-> True returns I + Inactive[Integrate][r, x] when no complete answer exists; "
        "\"Verbose\" -> True prints the trace. The package is loaded on first use.");

    /* NOT Listable: Listable would thread over a definite-integral range
     * spec `{x, a, b}` element-wise (producing garbage like
     * {Integrate[f,x], Integrate[f,a], Integrate[f,b]}).  The `{x,a,b}` form
     * is recognised explicitly at the top of builtin_integrate and routed to
     * the definite (Newton-Leibniz) path. */
    symtab_get_def("Integrate")->attributes |= ATTR_PROTECTED;
    symtab_set_docstring("Integrate",
        "Integrate[f, x] gives the indefinite integral of f with respect to x.\n"
        "Integrate[f, {x, xmin, xmax}] gives the definite integral by the\n"
        "fundamental theorem of calculus (Method -> \"NewtonLeibniz\").\n"
        "Integrate[f, {x, xmin, xmax}, {y, ymin, ymax}, ...] gives the iterated\n"
        "multiple integral (innermost/last spec integrated first; inner bounds\n"
        "may depend on outer variables).  See also Integrate`SingularPoints.\n"
        "Integrate[f, {x, y, ...} \\[Element] reg] integrates over a region (ImplicitRegion,\n"
        "Rectangle, Cuboid, Disk, Ball, ...) as the iterated integrals of its Reduce cells.\n"
        "Options: Assumptions (an assumption on the variable of integration is dropped:\n"
        "the variable is bound), GenerateConditions, PrincipalValue, GeneratedParameters,\n"
        "Method, TimeConstraint; contradictory assumptions give Integrate::cas.\n"
        "Integrate[f, x, Method -> \"<name>\"] dispatches directly to a single\n"
        "subroutine, bypassing the default cascade.  Accepted method names:\n"
        "  \"Automatic\"          — the full dispatch cascade (default)\n"
        "  \"BronsteinRational\"  — Integrate`BronsteinRational (polynomial / rational)\n"
        "  \"DerivativeDivides\"  — Integrate`DerivativeDivides (substitution u(x); direct + Eliminate/Solve)\n"
        "  \"LinearRadicals\"     — Integrate`LinearRadicals (rationalise radicals of a x + b)\n"
        "  \"QuadraticRadicals\"  — Integrate`QuadraticRadicals (Euler substitution for Sqrt[a x^2 + b x + c])\n"
        "  \"LinearRatioRadicals\" — Integrate`LinearRatioRadicals (rationalise radicals of (a x + b)/(c x + d))\n"
        "  \"ChebychevAlgebraic\" — Integrate`ChebychevAlgebraic (binomial x^p (a x^r + b)^q via Chebychev's theorem)\n"
        "  \"GeneralisedGoursat\" — Integrate`GeneralisedGoursat (pseudo-elliptic F/R^p, p in {1/2,1/3,2/3,1/4,3/4}: the root-free generalisation of Goursat's reduction, with an honest verdict; src/internal/goursat)\n"
        "  \"GeneralisedGunther\" — Integrate`GeneralisedGunther (f R^(-m/n), any n: Guenther's substitution u = A/(B y^j) found by residues and a Pade reconstruction; verified; src/internal/gunther)\n"
        "  \"LaurentPolynomialReduction\" — Integrate`LaurentPolynomialReduction (radical integrands f r^(n/m):\n"
        "                          the Laurent polynomial substitution u = r/z^(wm), or one polynomial square root,\n"
        "                          reducing to a rational integral (arXiv:2004.04910); verified exactly; a partial\n"
        "                          answer is F + Inactive[Integrate][g, x]; Method only, not a cascade stage;\n"
        "                          src/internal/laurent)\n"
        "  \"Weierstrass\"        — Integrate`Weierstrass (continuous tan(x/2) / tanh(x/2) substitution)\n"
        "  \"RischTranscendental\"       — Integrate`RischTranscendental (recursive transcendental Risch; correct by construction)\n"
        "  \"PolyLogLadder\"      — Integrate`PolyLogLadder (R(x) Log[a x + b]^k, R rational, in polylogarithms by\n"
        "                          partial fractions and the PolyLog ladder; also polynomial x rational trig/exp)\n"
        "  \"Holonomic\"          — Integrate`Holonomic (x^alpha L(x) x monomials in Bessel/Airy/trig kernels by a\n"
        "                          rational ansatz in their differential module; upper degree bound heuristic)\n"
        "  \"BesselHypergeometric\" — Integrate`BesselHypergeometric (x^m Z1(b x^p) [Z2(b x^p)], Z a Bessel\n"
        "                          function, as HypergeometricPFQ/MeijerG; runs after Holonomic under Automatic)\n"
        "  \"CRCTable\"           — Integrate`CRCTable (lazy-loaded CRC integral table)\n"
        "  \"GRTable\"            — the Gradshteyn & Ryzhik table (lazy-loaded; also on definite integrals)\n"
        "  \"ParallelMixedTower\" — Integrate`ParallelMixedTower (parallel Risch-Norman over a simple radical in a mixed transcendental tower; Blake II)\n"
        "  \"ParallelMixedSpecial\" — Integrate`ParallelMixedSpecial (the same over a mixed tower with special-function kernels: Ei, li, erf, incomplete Gamma, Si, Ci, elliptic F/E/Pi)\n"
        "  \"Trager\"             — Integrate`Trager (Trager 1984: algebraic functions over Qbar -- one radical, several or nested radicals, Surd, plane curves;\n"
        "                          decides elementarity, torsion by reduction mod p; also an Automatic cascade stage)\n"
        "  \"TragerKauers\"       — Integrate`TragerKauers (the same with Kauers' 2008 Groebner heuristic for the log part)\n"
        "  \"Groebner\"           — Integrate`Groebner (the Groebner decision procedure for the log part on a one-point model: Q-basis\n"
        "                          residue divisors as ideals, two-prime orders, the weighted-order principality test; no fallback)\n"
        "  \"Bronstein\"          — Integrate`Bronstein (Bronstein 1990: algebraic functions over a Log/Exp tower; decides elementarity)\n"
        "  \"Bertrand\"           — Integrate`Bertrand (Bertrand 1994: hyperelliptic y^2 = f(x), Cantor arithmetic; decides\n"
        "                          elementarity for one square root over Q of genus >= 1; an Automatic stage before Trager)\n"
        "  \"Undefined\"          — Integrate`Undefined (unknown functions u[x], u'[x]; Roach §1.7)\n"
        "  \"NewtonLeibniz\"       — real definite integrals via F(b)-F(a) (implicit for the {x,a,b} form)\n"
        "  \"LineIntegral\"        — complex contour integrals (implicit for the {x,z0,...,zn} form)\n"
        "  \"Residue\"             — improper/periodic real definite integrals by the residue theorem\n"
        "  (\"ContourResidue\")     (rational/Fourier on (-Inf,Inf), rational-in-Sin/Cos over a period,\n"
        "                          principal values, even half-lines): Integrate`ContourResidue;\n"
        "                          tried before NewtonLeibniz under Automatic\n"
        "  \"DiffUnderInt\"         — parameter-dependent definite integrals by differentiation under the\n"
        "  (\"DifferentiationUnderIntegral\") integral sign (Feynman's trick): Integrate`DiffUnderInt;\n"
        "                          Laplace/Fourier, sinc, and even-rational half-line families;\n"
        "                          tried after Residue and NewtonLeibniz in the definite cascade\n"
        "  \"RamanujanMasterTheorem\" — half-line Int_0^Inf x^(s-1) f(x) dx by the Mellin transform /\n"
        "  (\"Mellin\")              Ramanujan Master Theorem: Integrate`RamanujanMasterTheorem;\n"
        "                          exp/Gaussian/algebraic/Cos/Sin/ArcTan/Log/BesselJ/pFq/PolyLog\n"
        "                          kernels (monomial x^k substitution; Erf, incomplete Gamma, BesselJ^2\n"
        "                          reduced to pFq); also the exp-geometric kernel 1/(E^(c x)+g)\n"
        "                          (Bose-Einstein / Fermi-Dirac -> Gamma*PolyLog), a Frullani pre-pass\n"
        "                          (f(a x)-f(b x))/x -> (f(0)-f(Inf)) Log[b/a], and a Log[x]^k weight;\n"
        "                          strip-gated, yielding a ConditionalExpression when\n"
        "                          Assumptions do not prove convergence; after NewtonLeibniz under Automatic\n"
        "  Definite-only families (each also an Automatic definite stage, except as noted):\n"
        "  \"Symmetry\"            — Integrate`Symmetry: [-c, c] or one period by parity (odd -> 0, even -> 2 x half),\n"
        "                          0 claimed only for a convergent integral\n"
        "  \"Beta\"                — Integrate`Beta: x^(k-1) (1-x)^(l-1) [Log[x]^i Log[1-x]^j] on [0, 1] as Beta\n"
        "                          and its parameter derivatives\n"
        "  \"TrigPower\"           — Integrate`TrigPower: Sin^m Cos^n over [0, Pi/2], [0, Pi], [0, 2 Pi]\n"
        "  \"SinPowerMonomial\"    — Integrate`SinPowerMonomial: Sin[r x]^k / x^m on [0, Infinity) (a pre-pass of\n"
        "                          RamanujanMasterTheorem under Automatic)\n"
        "  \"OscillatoryPower\"    — Integrate`OscillatoryPower: Cos/Sin[b x^n] on [0, Infinity), Fresnel type\n"
        "                          (through the Mellin engine)\n"
        "  \"RationalLog\"         — Integrate`RationalLog: R(x) Log[x]^n on [0, Infinity), poles on the negative\n"
        "                          axis, by the Mellin transform (a pre-pass of RamanujanMasterTheorem under Automatic)\n"
        "  \"IntegralRepresentation\" — Integrate`IntegralRepresentation: half-line integrals that are classical\n"
        "                          representations (Laplace-Bessel, Weber-Schafheitlin, BesselK, Airy, LerchPhi)\n"
        "  \"MeijerConvolution\"   — Integrate`MeijerConvolution: C x^alpha K1(x) K2(x) on [0, Infinity) by the\n"
        "                          G-function convolution theorem (Bessel, exp, trig, Gaussian, (a^2 + x^2)^-r kernels)\n"
        "  \"Piecewise\"           — Integrate`Piecewise: Abs/Sign/HeavisideTheta/UnitStep/Min/Max/Piecewise\n"
        "                          integrands, split at the proved breakpoints\n"
        "  \"King\"                — Integrate`King: the reflection x -> a + b - x, when f(x) + f(a + b - x) is\n"
        "  (\"Reflection\")          constant or simpler than f (1/(1 + Tan[x]^s) over [0, Pi/2])\n"
        "  \"Glasser\"             — Integrate`Glasser: Glasser's Master Theorem on (-Infinity, Infinity), u = k x - a\n"
        "  (\"GlasserMasterTheorem\") + Sum r/(x - b) + Tan/Cot terms with residues opposite to k (x - 1/x, x + Tan[x])\n"
        "  \"FeynmanParameter\"    — Integrate`FeynmanParameter: (Sum c_i x^e_i)/Log[x] on [0, 1] = Sum c_i Log[e_i + 1]\n"
        "                          (Sum c_i = 0), by differentiating under the integral sign in the exponent\n"
        "  \"WallisSeries\"        — Integrate`WallisSeries: trig polynomial x E^/Cos/Sin/Cosh/Sinh of\n"
        "                          a Sin[x] + b Cos[x] over k Pi/2 bounds -> BesselI/J, StruveL/H (term-by-term\n"
        "                          Wallis integrals summed as 1F2; a and b both non-zero: whole periods)\n"
        "  \"SeriesExpansion\"     — Integrate`SeriesExpansion: c R(x) Log[x]^k on [0, 1] over a 1 +/- x^d denominator,\n"
        "  (\"SeriesTermByTerm\")    term by term and resummed (Catalan, DirichletBeta, Zeta)\n"
        "  \"Roach\"               — the Meijer G method (Adamchik-Marichev 1990, Roach 1996-97):\n"
        "                          each factor written as a G function (PBM 8.4 table: elementary,\n"
        "                          Bessel and Bessel products, Erf, Ei, Si/Ci, Fresnel, incomplete Gamma,\n"
        "                          elliptic K/E, pFq, U, MeijerG); definite integrals by the one- and\n"
        "                          two-G theorems under the PBM 2.24.1 conditions (any real interval,\n"
        "                          rational power ratios, principal values); a symbolic endpoint or an\n"
        "                          indefinite integral by int_0^y t^(a-1) G(w t) dt = y^a G'(w y);\n"
        "                          the G result reduced by FunctionExpand. Every answer is checked\n"
        "                          numerically (definite) or by differentiation (indefinite); a\n"
        "                          ConditionalExpression when Assumptions do not prove the conditions.\n"
        "                          Under Automatic: an early slot for higher transcendental integrands\n"
        "                          it covers, a last definite fallback, and the last indefinite stage\n"
        "Method -> {\"DerivativeDivides\", \"Substitution\" -> u} pins the kernel u(x),\n"
        "trialing only that substitution.\n"
        "Method -> {\"Trager\", \"AlgebraicPart\" -> \"BronsteinLazy\"} finds an algebraic\n"
        "integral on a general curve by Bronstein's lazy Hermite reduction, without the\n"
        "integral basis (\"Trager\", the default, builds it).\n"
        "Named methods are strict: failure returns unevaluated, with no fallback.\n"
        "Integrate[f, x, TimeConstraint -> t] gives the cascade a budget of t\n"
        "seconds of CPU time (default 3; Infinity for no budget) -- CPU, not elapsed,\n"
        "time, so the answer does not depend on machine load.  It is checked BETWEEN\n"
        "stages, at every recursion depth, and inside the substitution stage's\n"
        "kernel and branch loops and its Eliminate/Solve calls -- so it stops the\n"
        "cascade progressing once spent, but it is not yet a hard bound: a single\n"
        "long-running evaluation inside one stage can overrun it.  It matters only\n"
        "for integrands Integrate cannot close; measured from inside the cascade\n"
        "(MATHILDA_INTEGRATE_PROFILE=1), two stages account for 90.8% of that cost\n"
        "-- the linearity split (43.5%) and the substitution search (47.3%) -- while\n"
        "the eight cheap exact stages ahead of them are together under 0.1%.  An\n"
        "explicit Method -> name is a deliberate request for the full search and\n"
        "carries no budget unless you pass TimeConstraint yourself.\n"
        "The CRCTable rules are loaded from disk on first use only.\n"
        "An applied 1-D InterpolatingFunction integrates to its antiderivative\n"
        "InterpolatingFunction (mirroring D).");

    /* Initialise the Integrate` package: HermiteReduce, IntegratePolynomial,
     * helpers, and the explicit `Integrate`BronsteinRational` entry. */
    intrat_init();

    /* Cherry 1986 Thm 4.4 Sigma-decomposition: Integrate`SigmaDecomposition
     * (also the engine behind the logarithmic-integral non-existence decision). */
    void cherry_sigma_init(void);
    cherry_sigma_init();

    /* Direct debuggable surfaces for every Cherry engine: Integrate`Cherry`Ei /
     * ExpMultiterm / Li / Dilog / DilogExp. */
    void cherry_builtins_init(void);
    cherry_builtins_init();

    /* Undefined-function integrator (Roach §1.7): Integrate`Undefined. */
    integrate_unknown_init();

    /* Derivative-divides substitution: Integrate`DerivativeDivides. */
    integrate_derivdivides_init();

    /* Linear-radical rationalising substitution: Integrate`LinearRadicals. */
    integrate_linrad_init();

    /* Quadratic-radical (Euler) substitution: Integrate`QuadraticRadicals. */
    integrate_quadrad_init();

    /* Linear-ratio-radical (Möbius) substitution: Integrate`LinearRatioRadicals. */
    integrate_linratiorad_init();

    /* Chebychev binomial differential: Integrate`ChebychevAlgebraic. */
    integrate_chebychev_init();

    /* Continuous Weierstrass substitution (Jeffrey & Rich 1994):
     * Integrate`Weierstrass. */
    integrate_jeffrey_init();

    /* Definite integration by the fundamental theorem of calculus:
     * Integrate`NewtonLeibniz and the pole detector Integrate`SingularPoints. */
    integrate_newton_leibniz_init();

    /* Origin-symmetry reduction: Integrate`Symmetry (odd -> 0, even -> 2 half).
     * Tried first in the definite dispatch. */
    integrate_symmetry_init();
    integrate_logsubst_init();

    /* Glasser's Master Theorem over the whole line: Integrate`Glasser. */
    integrate_glasser_init();

    /* Piecewise integrands: Integrate`Piecewise (Abs/Sign/HeavisideTheta/
     * UnitStep/Min/Max/Piecewise); split at interior breakpoints. */
    integrate_piecewise_init();

    /* Euler-Beta reductions: Integrate`Beta ([0,1]) and Integrate`TrigPower
     * (Sin^m Cos^n over a canonical trig interval). */
    integrate_beta_init();

    /* Complex line / contour integration: Integrate`LineIntegral and the
     * on-path singularity detector Integrate`PathSingularPoints. */
    integrate_line_init();

    /* Definite integration by the residue theorem: Integrate`ContourResidue.
     * Engaged before Newton-Leibniz for a single real spec under Automatic. */
    integrate_residue_init();

    /* Definite integration by differentiation under the integral sign
     * (Feynman's trick): Integrate`DiffUnderInt.  Last resort in the definite
     * cascade, after residue and Newton-Leibniz. */
    integrate_diffunderint_init();
    integrate_ramanujan_init();
    integrate_intrep_init();
    /* The shared convergence certificate of the closed-form definite
     * methods: Integrate`ConvergenceCertificate. */
    integrate_converge_init();
    integrate_series_init();
    integrate_king_init();
    integrate_feynparam_init();

    /* Recursive transcendental Risch integrator:
     * Integrate`RischTranscendental.  Correct by construction. */
    integrate_risch_transcendental_init();

    /* Bronstein differential-field foundation (Symbolic Integration I, Ch. 3):
     * splitting factorization / canonical representation primitives, exposed as
     * the Risch` internal builtins and reused by the recursive integrator. */
    integrate_risch_canonical_init();

    /* Bronstein structure theorems (Symbolic Integration I, §9.3): the Q-linear
     * decision of whether a proposed new exp/log monomial is algebraically
     * independent of the tower or reducible. */
    integrate_risch_structure_init();

    /* Bronstein hypertangent case (Symbolic Integration I, §5.10): direct real
     * integration over a tangent monomial (polynomial part). */
    integrate_risch_hypertangent_init();

    /* Bronstein coupled differential systems (Symbolic Integration I, Ch. 8) +
     * the hypertangent reduced case (§5.10): CoupledDESystem via the reduction
     * to a Risch DE over C(i)(x), and pole-peeling over a tangent monomial. */
    integrate_risch_coupled_init();

    /* Bronstein Hermite reduction (Symbolic Integration I, §5.3): the literal
     * quadratic HermiteReduce over the tower derivation, f = D[g] + h + r. */
    integrate_risch_hermite_init();

    /* Pre-register Integrate`CRCTable so ?Integrate`CRCTable shows a
     * docstring even before the lazy load fires.  The actual rule
     * definition is added when CRCMathTablesIntegrals.m is Get-loaded
     * on first call — that DownValue install must NOT be blocked by
     * Protected, so we deliberately leave attributes empty here.  The
     * lazy load itself promotes Integrate`CRCTable to Protected via
     * SetAttributes inside CRCMathTablesIntegrals.m. */
    symtab_get_def("Integrate`CRCTable");
    symtab_set_docstring("Integrate`CRCTable",
        "Integrate`CRCTable[f, x] looks up f in the CRC Standard Mathematical\n"
        "Tables (31st ed.) integral table. Returns the antiderivative on a hit,\n"
        "or the unevaluated form if no rule applies. The table file\n"
        "(src/internal/CRCMathTablesIntegrals.m) is loaded from disk on first\n"
        "use only.");
}
