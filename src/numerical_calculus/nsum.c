/*
 * nsum.c — NSum[f, {i, imin, imax (, di)}, opts]   (see nsum.h)
 *
 * Strategy
 * --------
 * NSum holds its arguments, evaluates the iterator bounds, then Block-localises
 * the index and evaluates the summand once per term.  Terms are reindexed to
 * k = 0, 1, 2, … with the actual index value x_k = imin + k·di, so a step di is
 * handled uniformly and multidimensional sums fall out by making the summand of
 * the outer sum an inner NSum[...] (HoldAll + localisation lets a dependent
 * inner bound such as {k,1,n} see the bound outer index).
 *
 * Methods are layered on one term machinery, machine and MPFR, real and
 * complex.  A finite range is never extrapolated (ns_finite: compensated direct
 * summation, then a verified finite Euler–Maclaurin estimate).  An infinite
 * range is dispatched to Euler–Maclaurin, Cohen–Villegas–Zagier, Wynn epsilon
 * or Levin (shared seqaccel kernels), after the Dirichlet, fast-decay and
 * phase-split front ends.
 *
 * Memory: receives `res` owned by the evaluator; returns a fresh Expr* on
 * success or NULL (unevaluated).  Never frees `res`.  Every temporary index
 * binding is removed on all return paths.
 */

#include "nsum.h"
#include "../sym_intern.h"   /* intern_symbol */
#include "iter.h"
#include "../modular.h"

#include <complex.h>
#include <float.h>
#include <limits.h>
#include <math.h>
#include <stdarg.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#ifdef USE_MPFR
#  include <mpfr.h>
#  include "numeric_complex.h"
#endif

#include "arithmetic.h"   /* is_complex, make_complex, is_rational */
#include "attr.h"
#include "compile/autocompile.h"   /* machine fast path for the summand */
#include "core.h"         /* tc_register_unwind_counter */
#include "eval.h"
#include "nc_accuracy.h"  /* shared AccuracyGoal/PrecisionGoal handling */
#include "numeric.h"
#include "rationalize.h"  /* internal_contains_inexact: off-lattice probes */
#include "seqaccel.h"
#include "nsum_blocks.h"
#include "dequad.h"
#include "denint.h"
#include "gkadapt.h"
#include "nc_phase.h"    /* phase splitting, Bessel -> Hankel */
#include "sym_names.h"
#include "symtab.h"
#include "sum/sum.h"
#include "message.h"
#include "flint_num_bridge.h"   /* flint_zeta_jet_mpfr */      /* sum_comparison_convergence, sum_term_growth */

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* Defaults (Mathematica-compatible where applicable). */
#define NS_DEF_NSUM_TERMS   15
#define NS_DEF_WYNN          1
#define NS_MAX_SEQ          64    /* cap on the partial-sum sequence length     */
#define NS_DIVERGE_FACTOR  1e6    /* lenient accept gate (Shanks may sum series) */
#define NS_LADDER_MAX       16    /* geometric far-tail rungs: 4,8,…,4·2^15≈131k */
#define NS_EM_MAX_HEAD    4096    /* cap on the adaptive Euler–Maclaurin base    */
#define NS_MAX_OUTER         4    /* outer indices a compiled inner summand takes */

/* ------------------------------------------------------------------ *
 *  Diagnostics                                                        *
 * ------------------------------------------------------------------ */

/* > 0 while an internal second estimate runs whose failure is not the user's
 * (ns_wynn_nonsmooth): its messages are muted and kept out of Check[]. */
static int g_ns_quiet = 0;

/* The head NSum's messages carry.  NProduct is computed as Exp[NSum[Log[f]]]
 * (nprod.c); a message about that internal sum is about the user's NProduct
 * and must say so.  nsum_eval_for_nproduct raises g_ns_pending_nprod for the
 * one NSum call it evaluates, and builtin_nsum moves it into g_ns_as_nprod for
 * the extent of that call (an NSum nested in the factor starts afresh). */
static int g_ns_pending_nprod = 0;
static int g_ns_as_nprod = 0;
/* The derivative twin handed over with the pending call (see NsOpts); read
 * only while g_ns_pending_nprod is raised, so a timeout that unwinds past
 * nsum_eval_for_nproduct (restoring the flag) can never expose it stale. */
static Expr* g_ns_pending_deriv = NULL;
static Expr* g_ns_cur_deriv = NULL;

static const char* ns_head(void) { return g_ns_as_nprod ? "NProduct" : "NSum"; }
static const char* ns_extra_opt(void) {
    return g_ns_as_nprod ? "NProductExtraFactors" : "NSumExtraTerms";
}

static void ns_warn(const char* tag, const char* fmt, ...) {
    va_list ap;
    va_start(ap, fmt);
    mth_message_v(g_ns_quiet > 0, ns_head(), tag, fmt, ap);
    va_end(ap);
}

Expr* nsum_eval_for_nproduct(Expr* nsum_call, Expr* deriv_body) {
    g_ns_pending_nprod = 1;
    g_ns_pending_deriv = deriv_body;
    Expr* r = eval_and_free(nsum_call);
    g_ns_pending_nprod = 0;
    g_ns_pending_deriv = NULL;
    return r;
}

/* ------------------------------------------------------------------ *
 *  Numeric leaf <-> C value helpers                                   *
 * ------------------------------------------------------------------ */

static bool ns_to_double_real(Expr* e, double* out) {
    if (!e) return false;
    int64_t rn, rd;
    switch (e->type) {
        case EXPR_INTEGER: *out = (double)e->data.integer;   return true;
        case EXPR_REAL:    *out = e->data.real;              return true;
        case EXPR_BIGINT:  *out = numeric_mpz_to_double(e->data.bigint); return true;
#ifdef USE_MPFR
        case EXPR_MPFR:    *out = mpfr_get_d(e->data.mpfr, MPFR_RNDN); return true;
#endif
        case EXPR_FUNCTION:
            if (is_rational(e, &rn, &rd)) { *out = (double)rn / (double)rd; return true; }
            return false;
        default: return false;
    }
}

static bool ns_to_complex(Expr* e, double _Complex* out) {
    if (!e) return false;
    double rv;
    if (ns_to_double_real(e, &rv)) { *out = rv + 0.0 * I; return true; }
    Expr *re, *im;
    if (is_complex(e, &re, &im)) {
        double r, i;
        if (ns_to_double_real(re, &r) && ns_to_double_real(im, &i)) {
            *out = r + i * I;
            return true;
        }
    }
    return false;
}

static Expr* ns_from_complex_d(double _Complex c) {
    double r = creal(c), i = cimag(c);
    if (i == 0.0) return expr_new_real(r);
    return make_complex(expr_new_real(r), expr_new_real(i));
}

#ifdef USE_MPFR
static Expr* ns_from_complex_mpfr(const mpfr_t re, const mpfr_t im) {
    if (mpfr_zero_p(im)) return expr_new_mpfr_copy(re);
    return make_complex(expr_new_mpfr_copy(re), expr_new_mpfr_copy(im));
}

static double ns_l1_d(const mpfr_t re, const mpfr_t im) {
    return fabs(mpfr_get_d(re, MPFR_RNDN)) + fabs(mpfr_get_d(im, MPFR_RNDN));
}
#endif

/* ------------------------------------------------------------------ *
 *  Block-style index binding (mirrors nlimit.c)                       *
 * ------------------------------------------------------------------ */

typedef struct {
    const char* name;
    int         token;     /* binding frame (modular.h mth_bind_push) */
    bool        valid;
} NsBind;

/* The indices of the NSum calls now running, innermost last.  An inner NSum of
 * a multidimensional sum sees an outer index only as a symbol bound (here) to
 * the outer term's value; the inner summand is compiled with the active outer
 * indices it mentions as extra parameters (ns_ctx_compile), so it is not
 * left to the interpreter for want of a value known at compile time.  A
 * TimeConstrained unwind resets the depth (tc_register_unwind_counter). */
#define NS_MAX_ACTIVE 16
static const char* g_ns_active[NS_MAX_ACTIVE];
static int g_ns_nactive = 0;

static void ns_bind_snapshot(NsBind* b, const char* name) {
    b->name = name;
    if (g_ns_nactive < 0) g_ns_nactive = 0;
    if (g_ns_nactive < NS_MAX_ACTIVE) g_ns_active[g_ns_nactive++] = name;
    /* Unwind-safe: a TimeConstrained timeout drains the frame. */
    b->token = mth_bind_push_name(name, MTH_BIND_ATTRS);
    b->valid = true;
}

static void ns_bind_clear_temp(SymbolDef* def) {
    Rule* curr = def->own_values;
    while (curr) {
        Rule* next = curr->next;
        expr_free(curr->pattern);
        expr_free(curr->replacement);
        free(curr);
        curr = next;
    }
    def->own_values = NULL;
}

static void ns_bind_set(NsBind* b, Expr* value) {
    SymbolDef* def = symtab_get_def(b->name);
    ns_bind_clear_temp(def);
    Expr* sym = expr_new_symbol(b->name);
    symtab_add_own_value(b->name, sym, value);   /* copies value internally */
    expr_free(sym);
}

static void ns_bind_restore(NsBind* b) {
    if (!b->valid) return;
    for (int i = g_ns_nactive - 1; i >= 0; i--) {          /* LIFO in practice */
        if (g_ns_active[i] != b->name) continue;
        for (int j = i + 1; j < g_ns_nactive; j++) g_ns_active[j - 1] = g_ns_active[j];
        g_ns_nactive--;
        break;
    }
    mth_bind_pop(b->token);   /* frees the temporary value */
    b->valid = false;
    eval_clock_bump();
}

/* ------------------------------------------------------------------ *
 *  Summand evaluation context                                         *
 * ------------------------------------------------------------------ */

typedef struct {
    Expr*       body;    /* borrowed summand (free in the index variable) */
    Expr*       imin;    /* borrowed evaluated lower bound (a number)      */
    Expr*       di;      /* borrowed evaluated step (a number, default 1)  */
    NsBind*     bind;
    NumericSpec spec;
    /* Machine fast path for the summand, or NULL when the body is outside the
     * compilable subset.  Every acceleration method here — direct, Wynn, Levin,
     * Euler–Maclaurin, CVZ, the far-tail ladder and the profiler — draws its
     * terms through ns_term_machine, so compiling once at the top covers all of
     * them.  Only built for a machine-precision request: the MPFR path needs
     * more than 53 bits per term and must keep the interpreter. */
    AutoCompiled* ac;
    /* Compiled MPFR fast path for a high-WorkingPrecision sum: the compiled body
     * evaluates the summand at the working precision, replacing the per-term
     * tree-walk.  Same faithful-degrade contract as `ac` (NULL result ⇒ interpret
     * that term). */
    AutoCompiled* ac_prec;
    /* Complex-input variant, for the Euler–Maclaurin derivative step, which
     * evaluates the summand on a Cauchy contour (Complex[MPFR,MPFR] points). */
    AutoCompiled* ac_prec_z;
    /* Active outer NSum indices the compiled programs take as parameters 2..,
     * after the index itself (see g_ns_active).  A program's own arity
     * (autocompiled_num_vars) says how many it takes: one compiled without
     * them, by a helper that copies this context, takes the index alone. */
    const char* outer[NS_MAX_OUTER];
    int         nouter;
} NsCtx;

/* The current value of an outer index (its temporary OwnValue), borrowed. */
static Expr* ns_outer_value(const char* name) {
    SymbolDef* def = symtab_get_def(name);
    return (def && def->own_values) ? def->own_values->replacement : NULL;
}

/* The actual index value x_k = imin + k·di as a fresh evaluated number. */
static Expr* ns_index_value(NsCtx* c, long k) {
    Expr* kk = expr_new_integer(k);
    Expr* term;
    {
        Expr** v = malloc(sizeof(Expr*) * 2);
        v[0] = kk; v[1] = expr_copy(c->di);
        term = expr_new_function(expr_new_symbol(SYM_Times), v, 2);
        free(v);
    }
    Expr** v = malloc(sizeof(Expr*) * 2);
    v[0] = expr_copy(c->imin); v[1] = term;
    Expr* sumexpr = expr_new_function(expr_new_symbol(SYM_Plus), v, 2);
    free(v);
    return eval_and_free(sumexpr);
}

#ifdef USE_MPFR
/* Argument vector for a compiled MPFR program: the index value, then the
 * current values of the outer indices it was compiled over.  False when an
 * outer index has no value (the caller then interprets). */
static bool ns_ac_args_expr(const NsCtx* c, const AutoCompiled* ac, Expr* value,
                            const Expr** xs) {
    xs[0] = value;
    size_t nv = autocompiled_num_vars(ac);
    for (size_t i = 1; i < nv; i++) {
        Expr* ov = (int)i <= c->nouter ? ns_outer_value(c->outer[i - 1]) : NULL;
        if (!ov) return false;
        xs[i] = ov;
    }
    return true;
}
#endif

/* Evaluate `e` with the index bound to `value` (consumed). Returns the
 * numericalised result (caller frees) or NULL. */
static Expr* ns_eval_expr_at(NsCtx* c, Expr* e, Expr* value) {
    /* A sample OFF the summation lattice {imin + k di} is an internal probe:
     * the continuity and step-function tests, the term-noise derivative, the
     * Euler–Maclaurin tail-integral and contour nodes, the log substitution.
     * The summand is not the user's term there, so nothing it says may reach
     * the user or an enclosing Check[]: NSum[1/(n IntegerLength[n]^2), ...]
     * printed IntegerLength::int at every continuous sample.  A lattice term
     * is built exactly (ns_index_value) whenever imin and di are exact, so an
     * inexact index value there is off the lattice; with an inexact imin or
     * di every term is inexact too and the samples cannot be told apart, so
     * they keep the arithmetic mute only. */
    bool probe = !internal_contains_inexact(c->imin)
              && !internal_contains_inexact(c->di)
              && internal_contains_inexact(value);
    unsigned long fired = probe ? mth_msg_fired_count() : 0;
    if (probe) mth_msg_suppress_push();
    ns_bind_set(c->bind, value);
    expr_free(value);
    eval_clock_bump();
    /* Every summand sample runs through here — head terms, the far-tail ladder,
     * the Euler–Maclaurin quadrature/contour nodes, the continuity probe.  These
     * are internal trial evaluations and their per-sample messages are noise: a
     * summand like 1/Prime[x] sampled at a continuous x would otherwise emit one
     * Prime::intpp per node.  Wolfram's NSum is silent about such probes; mute
     * arithmetic warnings for the duration of the sample (the counter is nestable
     * so a genuinely user-facing message outside NSum is unaffected). */
    arith_warnings_mute_push();
    Expr* raw = eval_and_free(expr_copy(e));
    Expr* num = raw ? numericalize(raw, c->spec) : NULL;
    arith_warnings_mute_pop();
    if (probe) {
        mth_msg_suppress_pop();
        mth_msg_fired_restore(fired);
    }
    expr_free(raw);
    return num;
}

/* The summand at a point the caller KNOWS is a probe (value consumed): silent
 * and invisible to Check[] even when imin or di is inexact, where
 * ns_eval_expr_at cannot tell a probe from a term by the value alone. */
static Expr* ns_eval_probe_at(NsCtx* c, Expr* value) {
    unsigned long fired = mth_msg_fired_count();
    mth_msg_suppress_push();
    Expr* num = ns_eval_expr_at(c, c->body, value);
    mth_msg_suppress_pop();
    mth_msg_fired_restore(fired);
    return num;
}

/* Evaluate the summand at the index value (consumed). */
static Expr* ns_eval_at(NsCtx* c, Expr* value) {
#ifdef USE_MPFR
    /* Compiled MPFR fast path: the index value is already a numeric Expr and the
     * compiled body returns the summand at the working precision, or NULL to
     * interpret this term. */
    if (c->ac_prec && c->spec.mode == NUMERIC_MODE_MPFR) {
        const Expr* xs[1 + NS_MAX_OUTER];
        if (ns_ac_args_expr(c, c->ac_prec, value, xs)) {
            /* arithmetic warnings muted, as on the interpreted path below
             * (Gamma's General::ovfl leaked from the far-tail probe) */
            arith_warnings_mute_push();
            Expr* r = autocompiled_eval_mpfr(c->ac_prec, xs);
            arith_warnings_mute_pop();
            if (r) { expr_free(value); return r; }
        }
    }
#endif
    return ns_eval_expr_at(c, c->body, value);
}

/* The summand at a real machine point via the compiled program, or false to
 * mean "use the interpreter for this one".  A failure is never an error: the
 * compiled program declines exactly where the interpreter would produce
 * something a double cannot carry (an exact value, a pole, a complex branch),
 * and the caller simply takes the slow path there. */
static bool ns_compiled_at(const NsCtx* c, double x, double _Complex* out) {
    if (!c->ac) return false;
    double _Complex v;
    double xs[1 + NS_MAX_OUTER];
    xs[0] = x;
    size_t nv = autocompiled_num_vars(c->ac);
    for (size_t i = 1; i < nv; i++) {
        Expr* ov = (int)i <= c->nouter ? ns_outer_value(c->outer[i - 1]) : NULL;
        if (!ov || !ns_to_double_real(ov, &xs[i])) return false;
    }
    if (!autocompiled_eval_complex(c->ac, xs, &v)) return false;
    if (!isfinite(creal(v)) || !isfinite(cimag(v))) return false;
    *out = v;
    return true;
}

/* The index value x_k = imin + k·di as a plain double, for the compiled path.
 * Returns false when either bound is not a real machine number (a complex or
 * symbolic step), which sends the term back to the interpreter. */
static bool ns_index_double(const NsCtx* c, long k, double* out) {
    double lo, step;
    if (!ns_to_double_real(c->imin, &lo) || !ns_to_double_real(c->di, &step)) return false;
    *out = lo + (double)k * step;
    return isfinite(*out);
}

/* term_k as a machine complex. */
static bool ns_term_machine(NsCtx* c, long k, double _Complex* out) {
    double idx;
    if (c->ac && ns_index_double(c, k, &idx) && ns_compiled_at(c, idx, out)) return true;
    Expr* num = ns_eval_at(c, ns_index_value(c, k));
    if (!num) return false;
    bool ok = ns_to_complex(num, out);
    if (ok && (!isfinite(creal(*out)) || !isfinite(cimag(*out)))) ok = false;
    expr_free(num);
    return ok;
}

#ifdef USE_MPFR
/* term_k as an MPFR complex (out_re, out_im pre-initialised by caller). */
static bool ns_term_mpfr(NsCtx* c, long k, mpfr_t out_re, mpfr_t out_im) {
    Expr* num = ns_eval_at(c, ns_index_value(c, k));
    if (!num) return false;
    bool inexact;
    bool ok = get_approx_mpfr(num, out_re, out_im, &inexact);
    if (ok && (!mpfr_number_p(out_re) || !mpfr_number_p(out_im))) ok = false;
    expr_free(num);
    return ok;
}
#endif

/* ------------------------------------------------------------------ *
 *  Iterator-bound classification                                      *
 * ------------------------------------------------------------------ */

static bool ns_is_infinite(Expr* e) {
    if (!e) return false;
    if (e->type == EXPR_SYMBOL)
        return e->data.symbol.name == SYM_Infinity || e->data.symbol.name == SYM_ComplexInfinity;
    if (e->type == EXPR_FUNCTION
        && e->data.function.head->type == EXPR_SYMBOL
        && e->data.function.head->data.symbol.name == SYM_DirectedInfinity)
        return true;
    /* -Infinity etc.: Times[..., Infinity] */
    if (e->type == EXPR_FUNCTION
        && e->data.function.head->type == EXPR_SYMBOL
        && e->data.function.head->data.symbol.name == SYM_Times) {
        for (size_t i = 0; i < e->data.function.arg_count; i++)
            if (ns_is_infinite(e->data.function.args[i])) return true;
    }
    return false;
}

/* ------------------------------------------------------------------ *
 *  Black-box summand detection                                        *
 *                                                                     *
 *  A summand that is itself a numeric routine (nested NSum/NProduct/…) *
 *  is only meaningful at integer indices and cannot be differentiated  *
 *  symbolically or sampled on a complex contour, so Euler–Maclaurin    *
 *  (which needs both) must never be applied to it — partial-sum         *
 *  extrapolation (Wynn / CVZ) is the only valid route.                 *
 * ------------------------------------------------------------------ */

static bool ns_head_is_numeric_blackbox(const char* s) {
    return s == SYM_NSum || s == SYM_NProduct || s == SYM_NIntegrate
        || s == SYM_NSeries || s == SYM_NLimit || s == SYM_NResidue
        || s == SYM_ND;
}

/* Does e mention the symbol named `name` (an interned pointer)? */
static bool ns_mentions_name(const Expr* e, const char* name) {
    if (!e) return false;
    if (e->type == EXPR_SYMBOL) return e->data.symbol.name == name;
    if (e->type != EXPR_FUNCTION) return false;
    if (ns_mentions_name(e->data.function.head, name)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (ns_mentions_name(e->data.function.args[i], name)) return true;
    return false;
}

static bool ns_body_is_blackbox(const Expr* e) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    if (e->data.function.head->type == EXPR_SYMBOL
        && ns_head_is_numeric_blackbox(e->data.function.head->data.symbol.name))
        return true;
    if (ns_body_is_blackbox(e->data.function.head)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (ns_body_is_blackbox(e->data.function.args[i])) return true;
    return false;
}

/* ------------------------------------------------------------------ *
 *  Options                                                            *
 * ------------------------------------------------------------------ */

typedef struct {
    const char* method;     /* SYM_Automatic / WynnEpsilon / EulerMaclaurin / ... */
    int   nsum_terms;       /* head terms summed explicitly                       */
    bool  nsum_terms_user;  /* user pinned NSumTerms (suppress adaptive base)     */
    int   extra_terms;      /* extrapolation-sequence length (-1 => auto)         */
    int   wynn;             /* WynnDegree                                         */
    int   levin_variant;    /* SeqaccelLevinVariant when method == SYM_Levin       */
    bool  verify;           /* VerifyConvergence                                  */
    bool  prec_mpfr;        /* WorkingPrecision selects MPFR                       */
    long  bits;             /* MPFR *internal* working precision in bits (guarded) */
    long  target_bits;      /* user-requested precision; result rounded back to it */
    double acc_goal;        /* AccuracyGoal digits (-1 => Infinity)               */
    double prec_goal;       /* PrecisionGoal digits (-1 => Automatic)            */
    /* Derivative twin (borrowed, may be NULL): an expression equal to the
     * top-level summand `deriv_of` as a function of the index, whose symbolic
     * derivatives the Euler–Maclaurin corrections take in its place.  NProduct
     * sums a cancellation-free 2 ArcTanh[g/(2 + g)] for accurate values, but
     * the derivatives of that form balloon (and push the corrections onto the
     * contour, ~10x dearer at MPFR), whereas those of the equal Log[1 + g] are
     * f'/f, compact and cancellation-free. */
    const Expr* deriv_of;
    Expr* deriv_body;
    /* The symbolic test proved the series divergent but could not read the
     * direction NProduct needs (see ns_divergent); the numeric profile is
     * asked for it instead of summing. */
    bool  div_known;
} NsOpts;

/* The expression whose symbolic derivatives stand for those of c's summand. */
static Expr* ns_deriv_source(const NsCtx* c, const NsOpts* o) {
    return (o->deriv_body && c->body == o->deriv_of) ? o->deriv_body : c->body;
}

static bool ns_is_known_option(const char* s) {
    return s == SYM_Method || s == SYM_WorkingPrecision || s == SYM_NSumTerms
        || s == SYM_NSumExtraTerms || s == SYM_WynnDegree || s == SYM_VerifyConvergence
        || s == SYM_AccuracyGoal || s == SYM_PrecisionGoal
        || s == SYM_Compiled || s == SYM_EvaluationMonitor;
}

static bool ns_is_option_arg(Expr* e) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    if (e->data.function.head->type != EXPR_SYMBOL) return false;
    const char* h = e->data.function.head->data.symbol.name;
    if (h != SYM_Rule && h != SYM_RuleDelayed) return false;
    if (e->data.function.arg_count != 2) return false;
    Expr* lhs = e->data.function.args[0];
    return lhs->type == EXPR_SYMBOL && ns_is_known_option(lhs->data.symbol.name);
}

static bool ns_parse_working_precision(Expr* val, bool* mpfr, long* bits) {
    if (val->type == EXPR_SYMBOL && val->data.symbol.name == SYM_MachinePrecision) {
        *mpfr = false; *bits = 0; return true;
    }
    double digits;
    if (!ns_to_double_real(val, &digits) || digits <= 0.0) return false;
#ifdef USE_MPFR
    if (digits <= NUMERIC_MACHINE_PRECISION_DIGITS) { *mpfr = false; *bits = 0; }
    else { *mpfr = true; *bits = numeric_digits_to_bits(digits); }
#else
    *mpfr = false; *bits = 0;
#endif
    return true;
}

/* AccuracyGoal / PrecisionGoal parsing is shared (accepts MachinePrecision and
 * distinguishes Automatic from Infinity — see nc_accuracy.h). */
static bool ns_parse_goal(Expr* v, double* out) {
    return nc_parse_goal(v, out);
}

/* Working precision in decimal digits for the active mode. */
static double ns_wp_digits(const NsOpts* o) {
#ifdef USE_MPFR
    if (o->prec_mpfr) {
        long b = o->target_bits > 0 ? o->target_bits : o->bits;
        if (b > 0) return numeric_bits_to_digits(b);
    }
#endif
    return NUMERIC_MACHINE_PRECISION_DIGITS;
}

/* True unless both goals are Infinity (accuracy not used as a criterion). */
static bool ns_goal_active(const NsOpts* o) {
    return !(isinf(o->acc_goal) && isinf(o->prec_goal));
}

static bool ns_apply_option(Expr* rule, NsOpts* o) {
    Expr* lhs = rule->data.function.args[0];
    Expr* rhs = rule->data.function.args[1];
    const char* name = lhs->data.symbol.name;

    if (name == SYM_Method) {
        /* Accept a bare symbol, or Method -> {sym, subopts...} (subopts ignored
         * for now: the EulerMaclaurin NIntegrate sub-method tuning lands later). */
        Expr* m = rhs;
        if (m->type == EXPR_FUNCTION && m->data.function.head->type == EXPR_SYMBOL
            && m->data.function.head->data.symbol.name == SYM_List
            && m->data.function.arg_count >= 1)
            m = m->data.function.args[0];
        if (m->type == EXPR_STRING) {
            /* tolerate "WynnEpsilon"-style string method names */
            const char* s = m->data.string;
            if (!strcmp(s, "WynnEpsilon") || !strcmp(s, "SequenceLimit")) o->method = SYM_WynnEpsilon;
            else if (!strcmp(s, "EulerMaclaurin") || !strcmp(s, "Integrate")) o->method = SYM_EulerMaclaurin;
            else if (!strcmp(s, "AlternatingSigns")) o->method = SYM_AlternatingSigns;
            else if (!strcmp(s, "Levin") || !strcmp(s, "LevinU")) { o->method = SYM_Levin; o->levin_variant = SEQACCEL_LEVIN_U; }
            else if (!strcmp(s, "LevinT")) { o->method = SYM_Levin; o->levin_variant = SEQACCEL_LEVIN_T; }
            else if (!strcmp(s, "LevinV")) { o->method = SYM_Levin; o->levin_variant = SEQACCEL_LEVIN_V; }
            else o->method = SYM_Automatic;
            return true;
        }
        if (m->type == EXPR_SYMBOL) {
            const char* sym = m->data.symbol.name;
            if (sym == SYM_WynnEpsilon || sym == SYM_SequenceLimit) o->method = SYM_WynnEpsilon;
            else if (sym == SYM_EulerMaclaurin || sym == SYM_Integrate
                     || sym == SYM_EulerSum) o->method = SYM_EulerMaclaurin;
            else if (sym == SYM_AlternatingSigns) o->method = SYM_AlternatingSigns;
            else if (sym == SYM_Levin) { o->method = SYM_Levin; o->levin_variant = SEQACCEL_LEVIN_U; }
            else o->method = SYM_Automatic;
            return true;
        }
        o->method = SYM_Automatic;
        return true;
    }
    if (name == SYM_WorkingPrecision) {
        if (!ns_parse_working_precision(rhs, &o->prec_mpfr, &o->bits)) {
            ns_warn("badopt", "invalid WorkingPrecision value");
            return false;
        }
        return true;
    }
    if (name == SYM_NSumTerms) {
        if (rhs->type == EXPR_INTEGER && rhs->data.integer >= 0) {
            o->nsum_terms = (int)rhs->data.integer; o->nsum_terms_user = true; return true;
        }
        ns_warn("badopt", "NSumTerms must be a non-negative integer"); return false;
    }
    if (name == SYM_NSumExtraTerms) {
        if (rhs->type == EXPR_INTEGER && rhs->data.integer >= 1) {
            o->extra_terms = (int)rhs->data.integer; return true;
        }
        /* Automatic is the registered default (Options[NSum]): the length
         * the method picks, as when the option is absent. */
        if (rhs->type == EXPR_SYMBOL && rhs->data.symbol.name == SYM_Automatic) {
            o->extra_terms = -1; return true;
        }
        ns_warn("badopt", "NSumExtraTerms must be a positive integer"); return false;
    }
    if (name == SYM_WynnDegree) {
        if (rhs->type == EXPR_INTEGER && rhs->data.integer >= 1) {
            o->wynn = (int)rhs->data.integer; return true;
        }
        ns_warn("badopt", "WynnDegree must be a positive integer"); return false;
    }
    if (name == SYM_VerifyConvergence) {
        if (rhs->type == EXPR_SYMBOL && rhs->data.symbol.name == SYM_True)  { o->verify = true;  return true; }
        if (rhs->type == EXPR_SYMBOL && rhs->data.symbol.name == SYM_False) { o->verify = false; return true; }
        ns_warn("badopt", "VerifyConvergence must be True or False"); return false;
    }
    if (name == SYM_AccuracyGoal)  return ns_parse_goal(rhs, &o->acc_goal);
    if (name == SYM_PrecisionGoal) return ns_parse_goal(rhs, &o->prec_goal);
    /* Compiled / EvaluationMonitor: accepted, ignored. */
    if (name == SYM_Compiled || name == SYM_EvaluationMonitor) return true;
    return false;
}

/* ------------------------------------------------------------------ *
 *  Accept gate                                                        *
 * ------------------------------------------------------------------ */

static bool ns_accept(double result_mag, double step, double maxsample) {
    if (!isfinite(result_mag) || !isfinite(step)) return false;
    if (maxsample < 1e-300) maxsample = 1e-300;
    if (result_mag > NS_DIVERGE_FACTOR * maxsample + 1.0) return false;
    if (step > 0.5 * maxsample + 1e-6) return false;
    return true;
}

/* Auto extrapolation-sequence length for the chosen precision. */
static int ns_seq_len(const NsOpts* o) {
    if (o->extra_terms > 0) {
        int L = o->extra_terms;
        if (L > NS_MAX_SEQ) L = NS_MAX_SEQ;
        return L;
    }
    int L = 12;
#ifdef USE_MPFR
    if (o->prec_mpfr) {
        /* TARGET precision: the guarded working precision would over-extend the
         * partial-sum sequence (and Wynn's bottom-corner denominators amplify). */
        long b = o->target_bits > 0 ? o->target_bits : o->bits;
        int want = (int)(b * 0.55) + 6;
        if (want > L) L = want;
    }
#endif
    if (L > NS_MAX_SEQ) L = NS_MAX_SEQ;
    if (L < 2 * o->wynn + 2) L = 2 * o->wynn + 2;
    return L;
}

/* ------------------------------------------------------------------ *
 *  Method: WynnEpsilon (partial-sum extrapolation)                    *
 * ------------------------------------------------------------------ */

/* Has the partial-sum sequence already converged?  A summand that decays
 * super-geometrically (Exp[-k^2], an eigen-series Exp[-BesselJZero[0, n]^2 t])
 * leaves partial sums that are constant to the working precision well before
 * the sequence ends.  Every difference in the epsilon / Levin tables is then
 * zero, the transforms have nothing to divide by and report failure -- for a
 * sum that is in fact known exactly.  When the last NS_SAT_RUN differences are
 * all below the target's resolution the last partial sum IS the answer, and
 * the largest of those differences its error.  Consulted only after the
 * transform has failed, so a sequence it could extrapolate is not affected. */
#define NS_SAT_RUN 3
static bool ns_seq_saturated_d(const double _Complex* P, int L, double* step) {
    if (L < NS_SAT_RUN + 1) return false;
    double scale = cabs(P[L - 1]), worst = 0.0;
    for (int j = L - NS_SAT_RUN; j < L; j++) {
        double d = cabs(P[j] - P[j - 1]);
        if (d > worst) worst = d;
    }
    if (!(worst <= 4.0 * DBL_EPSILON * scale)) return false;
    *step = worst;
    return true;
}

#ifdef USE_MPFR
static bool ns_seq_saturated_mpfr(mpfr_t* Pr, mpfr_t* Pi, int L, const NsOpts* o,
                                  double* step) {
    if (L < NS_SAT_RUN + 1) return false;
    long tb = numeric_width_precision_bits(o->target_bits > 0 ? o->target_bits : o->bits);
    mpfr_t d;
    mpfr_init2(d, mpfr_get_prec(Pr[0]));
    double worst = 0.0;
    bool ok = true;
    long es = mpfr_zero_p(Pr[L - 1]) ? LONG_MIN : (long)mpfr_get_exp(Pr[L - 1]);
    if (!mpfr_zero_p(Pi[L - 1]) && (long)mpfr_get_exp(Pi[L - 1]) > es)
        es = (long)mpfr_get_exp(Pi[L - 1]);
    for (int j = L - NS_SAT_RUN; j < L && ok; j++) {
        for (int part = 0; part < 2 && ok; part++) {
            mpfr_ptr a = part ? Pi[j] : Pr[j];
            mpfr_ptr b = part ? Pi[j - 1] : Pr[j - 1];
            mpfr_sub(d, a, b, MPFR_RNDN);
            if (mpfr_zero_p(d)) continue;
            if (es == LONG_MIN || (long)mpfr_get_exp(d) > es - (tb + 8)) ok = false;
            else { double v = fabs(mpfr_get_d(d, MPFR_RNDN)); if (v > worst) worst = v; }
        }
    }
    mpfr_clear(d);
    if (ok) *step = worst;
    return ok;
}
#endif

/* Machine path. count<0 means infinite; otherwise terms beyond `count` are 0.
 * With err_out non-NULL the extrapolation's own error estimate is stored there
 * and the goal warning is left to the caller (which may know the estimate is
 * not to be trusted, see ns_sum_infinite). */
static Expr* ns_wynn_machine(NsCtx* c, long count, const NsOpts* o, double* err_out) {
    int head = o->nsum_terms < 0 ? 0 : o->nsum_terms;
    int L = ns_seq_len(o);
    double _Complex* P = malloc(sizeof(double _Complex) * (size_t)L);
    if (!P) return NULL;

    double _Complex acc = 0.0;
    bool ok = true;
    long k = 0;
    for (; k < head; k++) {
        if (count >= 0 && k >= count) break;
        double _Complex t;
        if (!ns_term_machine(c, k, &t)) { ok = false; break; }
        acc += t;
    }
    P[0] = acc;
    for (int j = 1; ok && j < L; j++) {
        if (count >= 0 && k >= count) { P[j] = acc; k++; continue; }
        double _Complex t;
        if (!ns_term_machine(c, k, &t)) { ok = false; break; }
        acc += t;
        P[j] = acc;
        k++;
    }
    if (!ok) { free(P); ns_warn("nnum", "summand is not numerical at a term"); return NULL; }

    double maxsample = 0.0;
    for (int j = 0; j < L; j++) { double v = cabs(P[j]); if (v > maxsample) maxsample = v; }

    double _Complex result; double step = 0.0;
    bool got = seqaccel_wynn_machine(P, L, o->wynn, &result, &step);
    if ((!got || !ns_accept(cabs(result), step, maxsample))
        && ns_seq_saturated_d(P, L, &step)) {
        result = P[L - 1]; got = true;
    }
    free(P);
    if (!got) { ns_warn("ndterm", "not enough terms for WynnEpsilon"); return NULL; }
    if (!ns_accept(cabs(result), step, maxsample)) {
        ns_warn("ncvg", "failed to converge; try more %s or higher WorkingPrecision", ns_extra_opt());
        return NULL;
    }
    if (err_out) *err_out = step;
    else if (ns_goal_active(o)) {
        double tol = nc_combined_tol(o->acc_goal, o->prec_goal, cabs(result), ns_wp_digits(o));
        if (step > tol) nc_warn_goal(ns_head(), step, tol);
    }
    return ns_from_complex_d(result);
}

#ifdef USE_MPFR
static Expr* ns_wynn_mpfr(NsCtx* c, long count, const NsOpts* o, double* err_out) {
    int head = o->nsum_terms < 0 ? 0 : o->nsum_terms;
    int L = ns_seq_len(o);
    long bits = o->bits;
    mpfr_prec_t p = (mpfr_prec_t)bits;

    mpfr_t* Pr = malloc(sizeof(mpfr_t) * (size_t)L);
    mpfr_t* Pi = malloc(sizeof(mpfr_t) * (size_t)L);
    for (int j = 0; j < L; j++) { mpfr_init2(Pr[j], p); mpfr_init2(Pi[j], p); }
    mpfr_t accr, acci, tr, ti;
    mpfr_inits2(p, accr, acci, tr, ti, (mpfr_ptr)0);
    mpfr_set_ui(accr, 0, MPFR_RNDN); mpfr_set_ui(acci, 0, MPFR_RNDN);

    bool ok = true;
    long k = 0;
    for (; k < head; k++) {
        if (count >= 0 && k >= count) break;
        if (!ns_term_mpfr(c, k, tr, ti)) { ok = false; break; }
        mpfr_add(accr, accr, tr, MPFR_RNDN);
        mpfr_add(acci, acci, ti, MPFR_RNDN);
    }
    mpfr_set(Pr[0], accr, MPFR_RNDN); mpfr_set(Pi[0], acci, MPFR_RNDN);
    for (int j = 1; ok && j < L; j++) {
        if (count >= 0 && k >= count) {
            mpfr_set(Pr[j], accr, MPFR_RNDN); mpfr_set(Pi[j], acci, MPFR_RNDN); k++; continue;
        }
        if (!ns_term_mpfr(c, k, tr, ti)) { ok = false; break; }
        mpfr_add(accr, accr, tr, MPFR_RNDN);
        mpfr_add(acci, acci, ti, MPFR_RNDN);
        mpfr_set(Pr[j], accr, MPFR_RNDN); mpfr_set(Pi[j], acci, MPFR_RNDN);
        k++;
    }

    Expr* out = NULL;
    if (ok) {
        double maxsample = 0.0;
        for (int j = 0; j < L; j++) { double v = ns_l1_d(Pr[j], Pi[j]); if (v > maxsample) maxsample = v; }
        mpfr_t rr, ri; mpfr_init2(rr, p); mpfr_init2(ri, p);
        double step = 0.0; bool finite = false;
        bool got = seqaccel_wynn_mpfr(Pr, Pi, L, o->wynn, bits, rr, ri, &step, &finite);
        if (!(got && finite && ns_accept(ns_l1_d(rr, ri), step, maxsample))
            && ns_seq_saturated_mpfr(Pr, Pi, L, o, &step)) {
            mpfr_set(rr, Pr[L - 1], MPFR_RNDN); mpfr_set(ri, Pi[L - 1], MPFR_RNDN);
            got = finite = true;
        }
        if (got && finite && ns_accept(ns_l1_d(rr, ri), step, maxsample)) {
            if (err_out) *err_out = step;
            else if (ns_goal_active(o)) {
                double tol = nc_combined_tol(o->acc_goal, o->prec_goal, ns_l1_d(rr, ri), ns_wp_digits(o));
                if (step > tol) nc_warn_goal(ns_head(), step, tol);
            }
            out = ns_from_complex_mpfr(rr, ri);
        } else
            ns_warn("ncvg", "failed to converge; try more %s or higher WorkingPrecision", ns_extra_opt());
        mpfr_clear(rr); mpfr_clear(ri);
    } else {
        ns_warn("nnum", "summand is not numerical at a term");
    }

    for (int j = 0; j < L; j++) { mpfr_clear(Pr[j]); mpfr_clear(Pi[j]); }
    free(Pr); free(Pi);
    mpfr_clears(accr, acci, tr, ti, (mpfr_ptr)0);
    return out;
}
#endif

/* ------------------------------------------------------------------ *
 *  Method: Levin (partial-sum transformation, u/t/v)                  *
 * ------------------------------------------------------------------ */

/* Machine path.  Structurally identical to ns_wynn_machine but drives the
 * shared Levin kernel with o->levin_variant. */
static Expr* ns_levin_machine(NsCtx* c, long count, const NsOpts* o) {
    int head = o->nsum_terms < 0 ? 0 : o->nsum_terms;
    int L = ns_seq_len(o);
    double _Complex* P = malloc(sizeof(double _Complex) * (size_t)L);
    if (!P) return NULL;

    double _Complex acc = 0.0;
    bool ok = true;
    long k = 0;
    for (; k < head; k++) {
        if (count >= 0 && k >= count) break;
        double _Complex t;
        if (!ns_term_machine(c, k, &t)) { ok = false; break; }
        acc += t;
    }
    P[0] = acc;
    for (int j = 1; ok && j < L; j++) {
        if (count >= 0 && k >= count) { P[j] = acc; k++; continue; }
        double _Complex t;
        if (!ns_term_machine(c, k, &t)) { ok = false; break; }
        acc += t;
        P[j] = acc;
        k++;
    }
    if (!ok) { free(P); ns_warn("nnum", "summand is not numerical at a term"); return NULL; }

    double maxsample = 0.0;
    for (int j = 0; j < L; j++) { double v = cabs(P[j]); if (v > maxsample) maxsample = v; }

    double _Complex result; double step = 0.0;
    bool got = seqaccel_levin_machine(P, L, o->levin_variant, 1.0, &result, &step);
    if ((!got || !ns_accept(cabs(result), step, maxsample))
        && ns_seq_saturated_d(P, L, &step)) {
        result = P[L - 1]; got = true;
    }
    free(P);
    if (!got) { ns_warn("ndterm", "not enough terms for Levin"); return NULL; }
    if (!ns_accept(cabs(result), step, maxsample)) {
        ns_warn("ncvg", "failed to converge; try more %s or higher WorkingPrecision", ns_extra_opt());
        return NULL;
    }
    if (ns_goal_active(o)) {
        double tol = nc_combined_tol(o->acc_goal, o->prec_goal, cabs(result), ns_wp_digits(o));
        if (step > tol) nc_warn_goal(ns_head(), step, tol);
    }
    return ns_from_complex_d(result);
}

#ifdef USE_MPFR
static Expr* ns_levin_mpfr(NsCtx* c, long count, const NsOpts* o) {
    int head = o->nsum_terms < 0 ? 0 : o->nsum_terms;
    int L = ns_seq_len(o);
    long bits = o->bits;
    mpfr_prec_t p = (mpfr_prec_t)bits;

    mpfr_t* Pr = malloc(sizeof(mpfr_t) * (size_t)L);
    mpfr_t* Pi = malloc(sizeof(mpfr_t) * (size_t)L);
    for (int j = 0; j < L; j++) { mpfr_init2(Pr[j], p); mpfr_init2(Pi[j], p); }
    mpfr_t accr, acci, tr, ti;
    mpfr_inits2(p, accr, acci, tr, ti, (mpfr_ptr)0);
    mpfr_set_ui(accr, 0, MPFR_RNDN); mpfr_set_ui(acci, 0, MPFR_RNDN);

    bool ok = true;
    long k = 0;
    for (; k < head; k++) {
        if (count >= 0 && k >= count) break;
        if (!ns_term_mpfr(c, k, tr, ti)) { ok = false; break; }
        mpfr_add(accr, accr, tr, MPFR_RNDN);
        mpfr_add(acci, acci, ti, MPFR_RNDN);
    }
    mpfr_set(Pr[0], accr, MPFR_RNDN); mpfr_set(Pi[0], acci, MPFR_RNDN);
    for (int j = 1; ok && j < L; j++) {
        if (count >= 0 && k >= count) {
            mpfr_set(Pr[j], accr, MPFR_RNDN); mpfr_set(Pi[j], acci, MPFR_RNDN); k++; continue;
        }
        if (!ns_term_mpfr(c, k, tr, ti)) { ok = false; break; }
        mpfr_add(accr, accr, tr, MPFR_RNDN);
        mpfr_add(acci, acci, ti, MPFR_RNDN);
        mpfr_set(Pr[j], accr, MPFR_RNDN); mpfr_set(Pi[j], acci, MPFR_RNDN);
        k++;
    }

    Expr* out = NULL;
    if (ok) {
        double maxsample = 0.0;
        for (int j = 0; j < L; j++) { double v = ns_l1_d(Pr[j], Pi[j]); if (v > maxsample) maxsample = v; }
        mpfr_t rr, ri; mpfr_init2(rr, p); mpfr_init2(ri, p);
        double step = 0.0; bool finite = false;
        bool got = seqaccel_levin_mpfr(Pr, Pi, L, o->levin_variant, 1.0, bits, rr, ri, &step, &finite);
        if (!(got && finite && ns_accept(ns_l1_d(rr, ri), step, maxsample))
            && ns_seq_saturated_mpfr(Pr, Pi, L, o, &step)) {
            mpfr_set(rr, Pr[L - 1], MPFR_RNDN); mpfr_set(ri, Pi[L - 1], MPFR_RNDN);
            got = finite = true;
        }
        if (got && finite && ns_accept(ns_l1_d(rr, ri), step, maxsample)) {
            if (ns_goal_active(o)) {
                double tol = nc_combined_tol(o->acc_goal, o->prec_goal, ns_l1_d(rr, ri), ns_wp_digits(o));
                if (step > tol) nc_warn_goal(ns_head(), step, tol);
            }
            out = ns_from_complex_mpfr(rr, ri);
        } else
            ns_warn("ncvg", "failed to converge; try more %s or higher WorkingPrecision", ns_extra_opt());
        mpfr_clear(rr); mpfr_clear(ri);
    } else {
        ns_warn("nnum", "summand is not numerical at a term");
    }

    for (int j = 0; j < L; j++) { mpfr_clear(Pr[j]); mpfr_clear(Pi[j]); }
    free(Pr); free(Pi);
    mpfr_clears(accr, acci, tr, ti, (mpfr_ptr)0);
    return out;
}
#endif

/* ------------------------------------------------------------------ *
 *  Method: Direct (exact small finite sum)                            *
 * ------------------------------------------------------------------ */

/* Neumaier's compensated (improved Kahan) accumulator.  A long finite sum of
 * machine terms loses ~count·eps relative to plain left-to-right addition (1e7
 * terms: ~1e-9); the compensation keeps the error at ~2 eps of the sum of the
 * magnitudes, independent of the count, for two extra adds per term.  Real and
 * imaginary parts are compensated separately.  Correctness of the trick relies
 * on IEEE evaluation order, which the build's -ffp-contract=off (and the absence
 * of -ffast-math) guarantees. */
typedef struct { double s, c; } NsNeumaier;

static void ns_neu_add(NsNeumaier* a, double x) {
    double t = a->s + x;
    if (fabs(a->s) >= fabs(x)) a->c += (a->s - t) + x;
    else                       a->c += (x - t) + a->s;
    a->s = t;
}

static double ns_neu_value(const NsNeumaier* a) { return a->s + a->c; }

/* A complex compensated accumulator (two Neumaier lanes). */
typedef struct { NsNeumaier re, im; } NsCSum;

static void ns_csum_init(NsCSum* a) { a->re.s = a->re.c = a->im.s = a->im.c = 0.0; }

static void ns_csum_add(NsCSum* a, double _Complex t) {
    ns_neu_add(&a->re, creal(t));
    if (cimag(t) != 0.0) ns_neu_add(&a->im, cimag(t));
}

static double _Complex ns_csum_value(const NsCSum* a) {
    return ns_neu_value(&a->re) + I * ns_neu_value(&a->im);
}

/* Poll the TimeConstrained deadline this often inside a long direct loop (a
 * compiled term is ~10 ns, so 2^16 terms is well under a millisecond). */
#define NS_DIRECT_POLL_MASK 0xFFFFL

/* Accumulate the terms k in [k0, k1) into `acc`.  The compiled program serves
 * every term it can, with the index and outer-index arguments prepared once
 * outside the loop; a term the program declines (an exact value, a pole, a
 * complex branch) goes to the interpreter, exactly as ns_term_machine does.
 * False on a non-numerical term or an expired TimeConstrained deadline. */
static bool ns_direct_range_machine(NsCtx* c, long k0, long k1, NsCSum* acc) {
    double lo = 0.0, step = 0.0, xs[1 + NS_MAX_OUTER];
    bool fast = c->ac && ns_to_double_real(c->imin, &lo) && ns_to_double_real(c->di, &step);
    if (fast) {
        size_t nv = autocompiled_num_vars(c->ac);
        for (size_t i = 1; i < nv && fast; i++) {
            Expr* ov = (int)i <= c->nouter ? ns_outer_value(c->outer[i - 1]) : NULL;
            if (!ov || !ns_to_double_real(ov, &xs[i])) fast = false;
        }
    }
    for (long k = k0; k < k1; k++) {
        if (((k - k0) & NS_DIRECT_POLL_MASK) == NS_DIRECT_POLL_MASK && tc_deadline_passed())
            return false;
        double _Complex t;
        if (fast) {
            xs[0] = lo + (double)k * step;
            if (autocompiled_eval_complex(c->ac, xs, &t)
                && isfinite(creal(t)) && isfinite(cimag(t))) {
                ns_csum_add(acc, t);
                continue;
            }
        }
        if (!ns_term_machine(c, k, &t)) {
            ns_warn("nnum", "summand is not numerical at a term");
            return false;
        }
        ns_csum_add(acc, t);
    }
    return true;
}

static Expr* ns_direct_machine(NsCtx* c, long count) {
    NsCSum acc;
    ns_csum_init(&acc);
    if (!ns_direct_range_machine(c, 0, count, &acc)) return NULL;
    return ns_from_complex_d(ns_csum_value(&acc));
}

#ifdef USE_MPFR
/* MPFR direct sum.  The working precision already carries the ~2x + 32 bit
 * guard (builtin_nsum), so plain rounded addition loses at most log2(count)
 * of those guard bits — no compensation is needed. */
static Expr* ns_direct_mpfr(NsCtx* c, long count, long bits) {
    mpfr_prec_t p = (mpfr_prec_t)bits;
    mpfr_t accr, acci, tr, ti;
    mpfr_inits2(p, accr, acci, tr, ti, (mpfr_ptr)0);
    mpfr_set_ui(accr, 0, MPFR_RNDN); mpfr_set_ui(acci, 0, MPFR_RNDN);
    bool ok = true, numeric = true;
    for (long k = 0; k < count; k++) {
        if ((k & 0x3FFL) == 0x3FFL && tc_deadline_passed()) { ok = false; break; }
        if (!ns_term_mpfr(c, k, tr, ti)) { ok = false; numeric = false; break; }
        mpfr_add(accr, accr, tr, MPFR_RNDN);
        mpfr_add(acci, acci, ti, MPFR_RNDN);
    }
    Expr* out = ok ? ns_from_complex_mpfr(accr, acci) : NULL;
    if (!numeric) ns_warn("nnum", "summand is not numerical at a term");
    mpfr_clears(accr, acci, tr, ti, (mpfr_ptr)0);
    return out;
}
#endif

/* ------------------------------------------------------------------ *
 *  Method: Euler–Maclaurin                                            *
 *                                                                     *
 *  Σ_{x=N,N+di,…} f(x) ≈ (1/di)∫_N^∞ f dx + f(N)/2                    *
 *                        − Σ_{j≥1} B_{2j}/(2j)! · di^{2j-1} f^(2j-1)(N)*
 *  with N = imin + max(NSumTerms, settle)·di and the head terms summed         *
 *  exactly.  The tail integral uses exp-sinh quadrature (tolerance scaled to   *
 *  WorkingPrecision); the derivative corrections come from numerical contour   *
 *  (circle-DFT) Taylor coefficients and are truncated at the smallest term     *
 *  (the series is asymptotic).                                                 *
 * ------------------------------------------------------------------ */

/* Small held-expression builders. */
static Expr* ns_mk1(const char* h, Expr* a) {
    Expr** v = malloc(sizeof(Expr*)); v[0] = a;
    Expr* e = expr_new_function(expr_new_symbol(h), v, 1); free(v); return e;
}
static Expr* ns_mk2(const char* h, Expr* a, Expr* b) {
    Expr** v = malloc(sizeof(Expr*) * 2); v[0] = a; v[1] = b;
    Expr* e = expr_new_function(expr_new_symbol(h), v, 2); free(v); return e;
}

/* Numericalise a var-free constant expression (consumed) to machine complex. */
static bool ns_const_machine(Expr* e, double _Complex* out) {
    Expr* raw = eval_and_free(e);
    Expr* num = raw ? numericalize(raw, numeric_machine_spec()) : NULL;
    expr_free(raw);
    bool ok = num && ns_to_complex(num, out);
    expr_free(num);
    return ok;
}

/* Evaluate `e` at the index value `value` (consumed) to a machine complex.
 *
 * The compiled program covers this too, not just the integer-indexed terms: the
 * Euler–Maclaurin correction samples the SAME summand at continuous real x
 * (through ns_sample_x_machine below, once per quadrature node), and that is
 * where most of the work in an EM sum actually goes.  It applies only when the
 * expression being sampled IS the summand — the derivative expressions this
 * function is also called with are different trees and are not compiled. */
static bool ns_eval_complex_machine(NsCtx* c, Expr* e, Expr* value, double _Complex* out) {
    double x;
    if (c->ac && e == c->body && ns_to_double_real(value, &x)
        && ns_compiled_at(c, x, out)) {
        expr_free(value);
        return true;
    }
    Expr* num = ns_eval_expr_at(c, e, value);
    if (!num) return false;
    bool ok = ns_to_complex(num, out);
    if (ok && (!isfinite(creal(*out)) || !isfinite(cimag(*out)))) ok = false;
    expr_free(num);
    return ok;
}

/* exp-sinh integrand sample: f at a continuous real x, machine. */
static bool ns_sample_x_machine(void* vc, double x, double _Complex* out) {
    NsCtx* c = vc;
    return ns_eval_complex_machine(c, c->body, expr_new_real(x), out);
}

/* ------------------------------------------------------------------ *
 *  Tail integral for algebraically decaying summands (machine)        *
 *                                                                     *
 *  A summand f(x) ~ C x^-p with p just above 1 (1/(n^Pi+...)^(1/3),    *
 *  p = Pi/3) leaves ∫_X^∞ f dx ~ C X^(1-p)/(p-1) far from negligible   *
 *  at every X a double can hold: reaching 1e-12 relative needs         *
 *  X ~ 10^(12/(p-1)), i.e. 10^255 at p - 1 = 0.047, and the summand     *
 *  itself overflows (x^Pi) near 10^98.  The exp-sinh rule then loses    *
 *  its far tail to non-finite samples while its successive levels still *
 *  agree with each other, so it reports convergence on an integral that *
 *  is short by the whole unreached remainder (5e-5 relative here).      *
 *                                                                     *
 *  The tail is therefore split at a point X where the power law has     *
 *  been verified:                                                       *
 *      ∫_N^∞ f = ∫_{ln N}^{ln X} f(e^u) e^u du  +  X f(X) / (p(X) - 1),  *
 *  the first piece by adaptive Gauss–Kronrod on the logarithmic         *
 *  abscissa (the integrand there decays like e^{-(p-1)u}: smooth and    *
 *  short), the second analytically from the local exponent              *
 *      p(x) = -log2( f(2x) / f(x) ),                                    *
 *  which is exact for a pure power and converges to the true exponent   *
 *  as the lower-order terms x^-q die away.  X is the largest point of a *
 *  ladder N·10^(8j) at which f is a finite, normal, phase-stable power   *
 *  law; the same split taken one rung lower gives an independent        *
 *  estimate, and their difference is the reported error — so a          *
 *  remainder that is still moving (a slowly varying factor such as a     *
 *  log, or a correction x^-q with tiny q) shows up in the error rather   *
 *  than being silently absorbed.                                        *
 *                                                                     *
 *  Returns false when the summand is not an algebraic power law at      *
 *  large x (exponential decay underflows the ladder; oscillatory or     *
 *  logarithmic factors make p unstable; p <= 1 is not summable this way)*
 *  and the caller keeps the exp-sinh rule.                              *
 * ------------------------------------------------------------------ */

/* g(u) = f(e^u)·e^u — the tail integrand on the logarithmic abscissa. */
static bool ns_sample_logx_machine(void* vc, double u, double _Complex* out) {
    double x = exp(u);
    double _Complex f;
    if (!isfinite(x) || !ns_sample_x_machine(vc, x, &f)) return false;
    *out = f * x;
    return true;
}

/* A sample that carries full relative precision: finite and comfortably
 * normal.  An exact 0 is not "live" — it is either a genuine underflow or an
 * intermediate overflow (1/Infinity^(1/3)), and the two cannot be told apart. */
static bool ns_live_sample(double _Complex f) {
    double a = cabs(f);
    return isfinite(a) && a > 1e-280;
}

#define NS_ALG_LADDER_MAX 38          /* rungs N·10^(8j), j = 1..; < 10^300    */
#define NS_ALG_FINE_MAX   300         /* rungs N·10^j, j = 1..; < 10^300       */

#define NS_ALG_KEEP 4                 /* power-law rungs a walk keeps        */

/* Walk the ladder x_j = N·step^j for at most `maxr` rungs, stopping at the
 * first sample that is not live.  Leaves the last NS_ALG_KEEP consecutive
 * power-law rungs in X/P/F (the last index the farthest) and their run length
 * in *n; sets *far_mass to x·|f(x)| at the last live rung (0 if none) and
 * *live to the number of live rungs. */
static void ns_alg_ladder_walk(NsCtx* c, double Nd, double step, int maxr,
                               double X[NS_ALG_KEEP], double P[NS_ALG_KEEP],
                               double _Complex F[NS_ALG_KEEP],
                               int* n, double* far_mass, int* live) {
    *n = 0; *live = 0; *far_mass = 0.0;
    double x = Nd;
    for (int j = 0; j < maxr; j++) {
        x *= step;
        if (!isfinite(2.0 * x)) break;
        double _Complex f1, f2;
        if (!ns_sample_x_machine(c, x, &f1) || !ns_live_sample(f1)) break;
        *far_mass = x * cabs(f1);
        (*live)++;
        /* Local exponent p(x) = -log2(f(2x)/f(x)): exact for a pure power,
         * whose ratio is real positive (an oscillating x^(-a-ib) or
         * sin(x)/x^2 is not). */
        /* f(2x) already dead: the walk ends here, the run so far kept */
        if (!ns_sample_x_machine(c, 2.0 * x, &f2) || !ns_live_sample(f2)) break;
        double _Complex r = f2 / f1;
        bool pw = creal(r) > 0.0 && fabs(cimag(r)) <= 1e-10 * creal(r);
        if (!pw) { *n = 0; continue; }
        for (int i = 0; i + 1 < NS_ALG_KEEP; i++) { X[i] = X[i + 1]; P[i] = P[i + 1]; F[i] = F[i + 1]; }
        X[NS_ALG_KEEP - 1] = x; P[NS_ALG_KEEP - 1] = -log2(creal(r)); F[NS_ALG_KEEP - 1] = f1;
        (*n)++;
    }
}

/* Aitken's limit of three successive splits, or false when they do not
 * converge geometrically (ratio real, in (0, 0.2]). */
static bool ns_alg_aitken(double _Complex S0, double _Complex S1, double _Complex S2,
                          double _Complex* lim) {
    double _Complex D1 = S1 - S0, D2 = S2 - S1;
    if (!(cabs(D1) > 0.0)) return false;
    double _Complex rho = D2 / D1;
    double r = creal(rho);
    if (!(r > 0.0 && r <= 0.2 && fabs(cimag(rho)) <= 0.1 * r)) return false;
    *lim = S2 + D2 * rho / (1.0 - rho);
    return true;
}

/* Walk the ladder x_j = N·10^(8j).  Sets *far_mass to x·|f(x)| at the last
 * live rung (0 if none) — for any slowly varying decay, a lower estimate of
 * the integral mass beyond the reach of double-range quadrature.  Returns true
 * (with the split tail integral in *out, its error in *abserr) when the last
 * two live rungs show a settled, summable power law.
 *
 * A summand that is a ratio of huge quantities (4^k/Binomial[2k, k] ~
 * Sqrt[Pi k], Gamma[k + 1/2]/Gamma[k + 1]) stops evaluating long before
 * 10^300: 4^x leaves even the MPFR exponent range near x = 5e8, so every rung
 * of the 10^8 ladder after the first was dead, the split was never taken, and
 * exp-sinh silently dropped the mass beyond its last finite node (1.5e-4 of
 * Pi^2/2, and 7.5e-4 for the Gamma quotient).  When the coarse ladder has fewer
 * than two live rungs, the same test runs on the decade ladder N·10^j, whose
 * farthest settled rungs sit just below the point where the samples die.
 * Those rungs are close, so a split one rung lower is not an independent
 * estimate of the error but a 1/x-correction away.  The splits S(X_i)
 * converge geometrically instead (a correction x^-q gives the ratio
 * 10^-(p-1+q)), so they are extrapolated (Aitken) on the top three rungs, and
 * the error is the difference from the same extrapolation one rung lower.
 * Splits that do not converge geometrically keep the farthest split with the
 * plain difference as its error, as on the coarse ladder.
 *
 * `abstol` is a share of the whole sum's tolerance: a summand sampled with a
 * little noise (lgamma quotients, an MPFR promotion past the double range)
 * never meets 1e-14 relative on a piece that is a small part of the sum, and
 * the rule then ran to its 400-bisection cap (12,000 samples, 6 s, for
 * 4^k/(k^2 Binomial[2k, k])). */
static bool ns_tail_integral_algebraic_machine(NsCtx* c, double Nd, double abstol,
                                               double _Complex* out, double* abserr,
                                               double* far_mass) {
    enum { K = NS_ALG_KEEP, T = NS_ALG_KEEP - 1 };   /* T: the farthest rung */
    *far_mass = 0.0;
    if (!(Nd > 0.0)) return false;
    double X[K] = {0}, P[K] = {0};
    double _Complex F[K] = {0};
    int n = 0, live = 0;               /* consecutive power-law rungs ending here */
    bool fine = false;
    ns_alg_ladder_walk(c, Nd, 1e8, NS_ALG_LADDER_MAX, X, P, F, &n, far_mass, &live);
    if (live < 2) {
        double fm = 0.0;
        for (int i = 0; i < K; i++) { X[i] = P[i] = 0.0; F[i] = 0.0; }
        ns_alg_ladder_walk(c, Nd, 10.0, NS_ALG_FINE_MAX, X, P, F, &n, &fm, &live);
        if (fm > *far_mass) *far_mass = fm;
        fine = true;
    }
    if (n < 2) return false;
    /* A power law: the exponent has settled (tolerance far above the ~1e-15
     * roundoff of p, far below any visible drift) and is summable.  The
     * decade ladder ends where the samples die, often near 10^7, where a 1/x
     * correction still moves p by ~1e-7 between rungs: it allows 1e-5, since
     * a drift that is not a vanishing correction (a slowly varying log
     * factor moves p by ~1e-2 per decade there) shows up as splits that do
     * not converge geometrically, and so in the error. */
    if (!(fabs(P[T] - P[T - 1]) <= (fine ? 1e-5 : 1e-8) * fabs(P[T]))) return false;
    if (!(P[T] > 1.0 + 1e-6) || !(P[T - 1] > 1.0 + 1e-6)) return false;

    /* The rungs used: the top m (all summable, above N).  The coarse ladder
     * uses two; the decade ladder up to K, for the extrapolation. */
    int m = fine ? (n < K ? n : K) : 2;
    int lo = K - m;
    while (lo < T - 1 && !(P[lo] > 1.0 + 1e-6 && X[lo] > Nd)) lo++;
    m = K - lo;

    double at = abstol > 1e-300 ? abstol : 1e-300;
    /* base = int_N^{X_lo}, then the pieces between successive rungs */
    GkResult qb = gk_integrate_machine(ns_sample_logx_machine, c, log(Nd), log(X[lo]),
                                       at, 1e-14, 400, 0, false);
    if (qb.status == GK_NONNUMERIC) return false;
    double qerr = qb.abs_err;
    double _Complex S[K];              /* S[i] = int_N^{X_i} f + R(X_i) */
    double _Complex acc = qb.value;
    for (int i = lo; i < K; i++) {
        if (i > lo) {
            GkResult q = gk_integrate_machine(ns_sample_logx_machine, c, log(X[i - 1]), log(X[i]),
                                              at, 1e-14, 400, 0, false);
            if (q.status == GK_NONNUMERIC) return false;
            acc += q.value;
            qerr += q.abs_err;
        }
        S[i] = acc + X[i] * F[i] / (P[i] - 1.0);
    }
    *out = S[T];
    double split_err = cabs(S[T] - S[T - 1]);
    if (m >= 3) {
        double _Complex A2, A1;
        if (ns_alg_aitken(S[T - 2], S[T - 1], S[T], &A2)) {
            *out = A2;
            /* the extrapolation one rung lower measures A2's error; without
             * a fourth rung, the correction times its ratio once more */
            if (m >= 4 && ns_alg_aitken(S[T - 3], S[T - 2], S[T - 1], &A1))
                split_err = cabs(A2 - A1);
            else
                split_err = cabs(A2 - S[T]) * creal((S[T] - S[T - 1]) / (S[T - 1] - S[T - 2]));
        }
    }
    *abserr = split_err + qerr;
    return true;
}

#ifdef USE_MPFR
/* ------------------------------------------------------------------ *
 *  Tail integral for logarithmically slow summands                    *
 *                                                                     *
 *  1/(x Log[x]^2) and 1/(x Log[x] Log[Log[x]]^2) are not power laws: *
 *  int_X^oo f = 1/Log[X] (resp. 1/Log[Log[X]]) is still 1e-3 (0.17)   *
 *  at the largest double, so neither the power-law split above nor     *
 *  exp-sinh can reach the remainder, and the MPFR exp-sinh rule refines *
 *  forever on an integrand that never ends.  After d logarithmic        *
 *  substitutions x = E_d(t) (E_0 = t, E_(i+1) = e^(E_i)),                *
 *      int_N^oo f(x) dx = int_(L_d N)^oo g_d(t) dt,                      *
 *      g_d(t) = f(E_d(t)) E_d(t) E_(d-1)(t) ... E_1(t),                  *
 *  the slowly varying factors become algebraic: g_1 = 1/t^2 for the first*
 *  example, g_2 = 1/t^2 for the second.  The power-law split is then     *
 *  applied in t (abscissa s = log t, integrand h(s) = g(e^s) e^s):        *
 *      S(T) = int_(log t_N)^(log T) h ds + T g(T)/(p(T) - 1),             *
 *  p(T) = -log2(g(2T)/g(T)), on the ladder T_j = t_N 4^j, until two       *
 *  successive splits agree.  E_d(t) is far outside the double range, so  *
 *  the summand is sampled at MPFR precision, whose exponent range         *
 *  reaches x = 2^(2^30): T up to ~7e8 for d = 1 and ~20 for d = 2.       *
 *  The last split difference is the error estimate.                     *
 * ------------------------------------------------------------------ */

typedef struct {
    NsCtx  c;        /* the summand context, spec forced to MPFR at `bits` */
    int    depth;
    long   bits;
} NsLogSub;

/* h(s) = f(E_d(e^s)) · E_d · ... · E_1 · e^s at MPFR precision. */
static bool ns_logsub_h_mpfr(void* vc, const mpfr_t s, mpfr_t out_re, mpfr_t out_im) {
    NsLogSub* L = vc;
    mpfr_prec_t p = (mpfr_prec_t)L->bits;
    mpfr_t x, J;
    mpfr_inits2(p, x, J, (mpfr_ptr)0);
    mpfr_exp(x, s, MPFR_RNDN);                    /* t = e^s            */
    mpfr_set(J, x, MPFR_RNDN);                    /* dt/ds = t          */
    for (int i = 0; i < L->depth; i++) {
        mpfr_exp(x, x, MPFR_RNDN);                /* E_(i+1) = e^(E_i)  */
        mpfr_mul(J, J, x, MPFR_RNDN);
    }
    bool ok = mpfr_number_p(x) && mpfr_number_p(J) && !mpfr_zero_p(x);
    if (ok) {
        Expr* num = ns_eval_at(&L->c, expr_new_mpfr_copy(x));
        bool inexact;
        ok = num && get_approx_mpfr(num, out_re, out_im, &inexact);
        expr_free(num);
        if (ok) {
            mpfr_mul(out_re, out_re, J, MPFR_RNDN);
            mpfr_mul(out_im, out_im, J, MPFR_RNDN);
            ok = mpfr_number_p(out_re) && mpfr_number_p(out_im);
        }
    }
    mpfr_clears(x, J, (mpfr_ptr)0);
    return ok;
}

/* Machine view of h(s) for the Gauss–Kronrod pieces. */
static bool ns_logsub_h_machine(void* vc, double s, double _Complex* out) {
    NsLogSub* L = vc;
    mpfr_prec_t p = (mpfr_prec_t)L->bits;
    mpfr_t sm, re, im;
    mpfr_inits2(p, sm, re, im, (mpfr_ptr)0);
    mpfr_set_d(sm, s, MPFR_RNDN);
    bool ok = ns_logsub_h_mpfr(vc, sm, re, im);
    if (ok) {
        *out = mpfr_get_d(re, MPFR_RNDN) + I * mpfr_get_d(im, MPFR_RNDN);
        ok = isfinite(creal(*out)) && isfinite(cimag(*out));
    }
    mpfr_clears(sm, re, im, (mpfr_ptr)0);
    return ok;
}

/* int_(log t_N)^oo h ds for one depth.  `Nbase` is the tail start N (> e^e for
 * depth 2 to keep L_d N real and positive).  `machine` integrates the pieces
 * in double (the samples are still MPFR); otherwise tanh-sinh at `bits`.
 * Writes the value and its error estimate; returns false if the ladder could
 * not be built (non-numeric samples, not a decaying power law in t). */
static bool ns_tail_logsub(const NsCtx* c0, const mpfr_t Nbase, int depth, long bits,
                           bool machine, double reltol,
                           mpfr_t out_re, mpfr_t out_im, double* err) {
    *err = INFINITY;
    mpfr_prec_t p = (mpfr_prec_t)bits;
    NsLogSub L;
    L.c = *c0;
    L.c.spec.mode = NUMERIC_MODE_MPFR; L.c.spec.bits = bits;
    L.c.ac = NULL; L.c.ac_prec_z = NULL;
    L.c.ac_prec = NULL;
    {
        Expr* vsym = expr_new_symbol(c0->bind->name);
        const Expr* vs[1] = { vsym };
        L.c.ac_prec = autocompile_new_prec(c0->body, vs, 1, bits);
        expr_free(vsym);
    }
    L.depth = depth; L.bits = bits;

    mpfr_t tN, s0, s1, s2, h1r, h1i, h2r, h2i, acc_r, acc_i, pr, pi_, Sr, Si, Sp_r, Sp_i, tmp;
    mpfr_inits2(p, tN, s0, s1, s2, h1r, h1i, h2r, h2i, acc_r, acc_i, pr, pi_,
                Sr, Si, Sp_r, Sp_i, tmp, (mpfr_ptr)0);
    bool ok = true;
    mpfr_set(tN, Nbase, MPFR_RNDN);
    for (int i = 0; i < depth && ok; i++) {
        if (mpfr_cmp_ui(tN, 1) <= 0) ok = false;
        else mpfr_log(tN, tN, MPFR_RNDN);
    }
    if (ok && mpfr_sgn(tN) <= 0) ok = false;
    if (ok) mpfr_log(s0, tN, MPFR_RNDN);          /* s = log t */
    mpfr_set_ui(acc_r, 0, MPFR_RNDN); mpfr_set_ui(acc_i, 0, MPFR_RNDN);
    double qerr = 0.0, d_last = INFINITY, d_prev = INFINITY, hscale = 0.0;
    bool have_prev = false, converged = false;
    /* Ladder ratio q and power-probe ratio r: depth 2 has only t <= ~20 in
     * range, so it needs a finer ladder than depth 1 (t <= ~7e8). */
    const double ln4 = log(depth == 1 ? 4.0 : 1.5), ln2 = log(depth == 1 ? 2.0 : 1.1);
    for (int j = 1; ok && j <= 40; j++) {
        /* piece [s0 + (j-1) ln4, s0 + j ln4] */
        mpfr_set_d(tmp, (double)(j - 1) * ln4, MPFR_RNDN); mpfr_add(s1, s0, tmp, MPFR_RNDN);
        mpfr_set_d(tmp, (double)j * ln4, MPFR_RNDN);       mpfr_add(s2, s0, tmp, MPFR_RNDN);
        if (machine) {
            /* Absolute floor from the integrand's scale at the start: the
             * pieces shrink geometrically and a relative test alone would
             * chase roundoff on the small ones. */
            if (j == 1) {
                double _Complex h0;
                hscale = ns_logsub_h_machine(&L, mpfr_get_d(s0, MPFR_RNDN), &h0) ? cabs(h0) : 0.0;
            }
            GkResult q = gk_integrate_machine(ns_logsub_h_machine, &L,
                                              mpfr_get_d(s1, MPFR_RNDN), mpfr_get_d(s2, MPFR_RNDN),
                                              fmax(1e-300, 1e-16 * hscale), 1e-13, 50, 0, false);
            if (q.status == GK_NONNUMERIC) break;
            mpfr_set_d(pr, creal(q.value), MPFR_RNDN); mpfr_set_d(pi_, cimag(q.value), MPFR_RNDN);
            qerr += q.abs_err;
        } else {
            double ae = INFINITY;
            denint_tanhsinh_mpfr(ns_logsub_h_mpfr, &L, s1, s2, bits, 0.1 * reltol, 12,
                                 pr, pi_, &ae);
            if (!isfinite(ae) || !mpfr_number_p(pr) || !mpfr_number_p(pi_)) break;
            qerr += ae;
        }
        mpfr_add(acc_r, acc_r, pr, MPFR_RNDN); mpfr_add(acc_i, acc_i, pi_, MPFR_RNDN);
        /* remainder at T = e^(s2): h(log T)·ln r / ln(h(log T)/h(log rT)) */
        mpfr_set_d(tmp, ln2, MPFR_RNDN); mpfr_add(s1, s2, tmp, MPFR_RNDN);
        if (!ns_logsub_h_mpfr(&L, s2, h1r, h1i) || !ns_logsub_h_mpfr(&L, s1, h2r, h2i)) break;
        if (mpfr_sgn(h1r) == 0) break;
        double h1 = mpfr_get_d(h1r, MPFR_RNDN), h2 = mpfr_get_d(h2r, MPFR_RNDN);
        double h1im = mpfr_get_d(h1i, MPFR_RNDN), h2im = mpfr_get_d(h2i, MPFR_RNDN);
        /* a power law in t: same sign, real ratio in (0, 1) */
        if (!(h2 / h1 > 0.0 && h2 / h1 < 1.0)
            || fabs(h1im) > 1e-10 * fabs(h1) || fabs(h2im) > 1e-10 * fabs(h2)) {
            have_prev = false; continue;
        }
        mpfr_div(tmp, h1r, h2r, MPFR_RNDN);
        mpfr_log(tmp, tmp, MPFR_RNDN);              /* ln(h1/h2) = (p - 1) ln 2 */
        mpfr_t rem; mpfr_init2(rem, p);
        mpfr_set_d(rem, ln2, MPFR_RNDN);            /* ln r (exact enough: */
        mpfr_mul(rem, rem, h1r, MPFR_RNDN);         /*  r is the probe step) */
        mpfr_div(rem, rem, tmp, MPFR_RNDN);
        mpfr_add(Sr, acc_r, rem, MPFR_RNDN);
        mpfr_set(Si, acc_i, MPFR_RNDN);
        mpfr_clear(rem);
        if (have_prev) {
            mpfr_sub(tmp, Sr, Sp_r, MPFR_RNDN);
            d_prev = d_last;
            d_last = fabs(mpfr_get_d(tmp, MPFR_RNDN));
            double scale = fabs(mpfr_get_d(Sr, MPFR_RNDN)) + 1e-300;
            if (d_last <= reltol * scale && d_prev <= 10.0 * reltol * scale) {
                converged = true; break;
            }
            /* Not settling geometrically: the slowly varying factor survives
             * at this depth (a Log[Log[x]] seen from depth 1); give up on it. */
            if (j >= 3 && isfinite(d_prev) && d_last > 0.5 * d_prev) break;
        }
        mpfr_set(Sp_r, Sr, MPFR_RNDN); mpfr_set(Sp_i, Si, MPFR_RNDN);
        have_prev = true;
    }
    bool have = ok && isfinite(d_last);
    if (have) {
        mpfr_set(out_re, Sr, MPFR_RNDN);
        mpfr_set(out_im, Si, MPFR_RNDN);
        *err = d_last + qerr;
    }
    (void)converged;
    mpfr_clears(tN, s0, s1, s2, h1r, h1i, h2r, h2i, acc_r, acc_i, pr, pi_,
                Sr, Si, Sp_r, Sp_i, tmp, (mpfr_ptr)0);
    autocompiled_free(L.c.ac_prec);
    return have;
}

/* ------------------------------------------------------------------ *
 *  Tail integral for an algebraic summand that stops evaluating (MPFR) *
 *                                                                     *
 *  4^k/(k^2 Binomial[2k, k]) and Gamma[k + 1/2]/(k Gamma[k + 1]) decay  *
 *  like k^(-3/2), but as ratios of quantities that leave the MPFR       *
 *  exponent range near k = 1e8: past that every sample is Indeterminate.*
 *  exp-sinh then refines without end on an integrand whose far mass     *
 *  (~1e-4) it can never see -- 97 s, and wrong in the fourth digit.     *
 *  The split of the machine rule is taken on the decade ladder          *
 *  X_i = N 10^i up to the last live rung,                               *
 *      S(X) = int_N^X f + X f(X)/(p(X) - 1),                            *
 *  p(X) = -log2(f(2X)/f(X)).  For f ~ x^-p (c0 + c1/x + ...) the error  *
 *  of S(X) is a sum of geometric components in i (ratios 10^-(p-1+j)),  *
 *  which Wynn's epsilon algorithm removes one per two rungs; its last   *
 *  diagonal difference is the error.  Used only when the summand cannot *
 *  be sampled far out (the caller's probe at 2^(2^29) failed); a summand *
 *  that never stops on the ladder, or whose exponent does not settle,   *
 *  is left to exp-sinh.                                                 *
 * ------------------------------------------------------------------ */

#define NS_ALGM_RUNGS 200             /* rungs walked at most                 */
#define NS_ALGM_KEEP  28              /* settled rungs kept for Wynn          */
#define NS_ALGM_STEP  2               /* the ladder ratio                     */

static bool ns_sample_x_mpfr(void* vc, const mpfr_t x, mpfr_t out_re, mpfr_t out_im);

/* g(s) = f(e^s) e^s at MPFR: the tail integrand on the logarithmic abscissa. */
static bool ns_sample_logx_mpfr(void* vc, const mpfr_t s, mpfr_t out_re, mpfr_t out_im) {
    NsCtx* c = vc;
    mpfr_t x;
    mpfr_init2(x, mpfr_get_prec(out_re));
    mpfr_exp(x, s, MPFR_RNDN);
    bool ok = ns_sample_x_mpfr(c, x, out_re, out_im);
    if (ok) { mpfr_mul(out_re, out_re, x, MPFR_RNDN); mpfr_mul(out_im, out_im, x, MPFR_RNDN); }
    mpfr_clear(x);
    return ok;
}

static bool ns_tail_algebraic_mpfr(NsCtx* c, const mpfr_t Nbase, long bits, double reltol,
                                   mpfr_t out_re, mpfr_t out_im, double* err) {
    *err = INFINITY;
    mpfr_prec_t p = (mpfr_prec_t)bits;
    mpfr_t x, x2, f1r, f1i, f2r, f2i, t;
    mpfr_inits2(p, x, x2, f1r, f1i, f2r, f2i, t, (mpfr_ptr)0);
    /* the last NS_ALGM_KEEP settled rungs: X, f(X) and the local exponent
     * p(X), all at working precision (p(X) as a double alone capped the
     * split at ~1e-20) */
    mpfr_t RX[NS_ALGM_KEEP], RFr[NS_ALGM_KEEP], RFi[NS_ALGM_KEEP], RP[NS_ALGM_KEEP];
    for (int i = 0; i < NS_ALGM_KEEP; i++) {
        mpfr_init2(RX[i], p); mpfr_init2(RFr[i], p); mpfr_init2(RFi[i], p); mpfr_init2(RP[i], p);
    }
    int n = 0;                         /* consecutive settled rungs ending here */
    bool died = false;
    mpfr_set(x, Nbase, MPFR_RNDN);
    for (int j = 0; j < NS_ALGM_RUNGS; j++) {
        mpfr_mul_ui(x, x, NS_ALGM_STEP, MPFR_RNDN);
        if (!ns_sample_x_mpfr(c, x, f1r, f1i) || mpfr_zero_p(f1r)) { died = true; break; }
        mpfr_mul_2ui(x2, x, 1, MPFR_RNDN);
        /* f(2x) already dead: the walk ends here, the run so far kept */
        if (!ns_sample_x_mpfr(c, x2, f2r, f2i) || mpfr_zero_p(f2r)) { died = true; break; }
        mpfr_div(t, f2r, f1r, MPFR_RNDN);
        bool pw = mpfr_sgn(t) > 0
                  && fabs(mpfr_get_d(f1i, MPFR_RNDN)) <= 1e-10 * fabs(mpfr_get_d(f1r, MPFR_RNDN))
                  && fabs(mpfr_get_d(f2i, MPFR_RNDN)) <= 1e-10 * fabs(mpfr_get_d(f2r, MPFR_RNDN));
        if (pw) {
            mpfr_log2(t, t, MPFR_RNDN);
            mpfr_neg(t, t, MPFR_RNDN);                   /* p(X) */
            double pe = mpfr_get_d(t, MPFR_RNDN);
            if (pe > 50.0) break;      /* faster than any power: not this rule */
            pw = pe > 1.0 + 1e-6;
        }
        if (!pw) { n = 0; continue; }
        int k = n < NS_ALGM_KEEP ? n : NS_ALGM_KEEP - 1;
        if (n >= NS_ALGM_KEEP)                           /* drop the oldest */
            for (int i = 0; i + 1 < NS_ALGM_KEEP; i++) {
                mpfr_swap(RX[i], RX[i + 1]); mpfr_swap(RFr[i], RFr[i + 1]);
                mpfr_swap(RFi[i], RFi[i + 1]); mpfr_swap(RP[i], RP[i + 1]);
            }
        mpfr_set(RX[k], x, MPFR_RNDN); mpfr_set(RFr[k], f1r, MPFR_RNDN);
        mpfr_set(RFi[k], f1i, MPFR_RNDN); mpfr_set(RP[k], t, MPFR_RNDN);
        n++;
    }
    int m = n < NS_ALGM_KEEP ? n : NS_ALGM_KEEP;
    bool ok = died && m >= 5;
    if (ok) {
        double pt = mpfr_get_d(RP[m - 1], MPFR_RNDN), ps = mpfr_get_d(RP[m - 2], MPFR_RNDN);
        ok = fabs(pt - ps) <= 1e-5 * pt;
    }

    if (ok) {
        mpfr_t* Sr = malloc(sizeof(mpfr_t) * (size_t)m);
        mpfr_t* Si = malloc(sizeof(mpfr_t) * (size_t)m);
        for (int i = 0; i < m; i++) { mpfr_init2(Sr[i], p); mpfr_init2(Si[i], p); }
        mpfr_t a, b, qr, qi, accr, acci, at;
        mpfr_inits2(p, a, b, qr, qi, accr, acci, at, (mpfr_ptr)0);
        /* absolute floor for the pieces: the tail's scale X0 |f(X0)| */
        mpfr_mul(at, RX[0], RFr[0], MPFR_RNDN);
        mpfr_abs(at, at, MPFR_RNDN);
        mpfr_mul_d(at, at, 1e-4 * reltol, MPFR_RNDN);
        mpfr_log(a, Nbase, MPFR_RNDN);
        mpfr_set_ui(accr, 0, MPFR_RNDN); mpfr_set_ui(acci, 0, MPFR_RNDN);
        double qerr = 0.0;
        for (int i = 0; ok && i < m; i++) {
            mpfr_log(b, RX[i], MPFR_RNDN);
            double ae = INFINITY, prt = 1e-3 * reltol;
            bool conv = denint_tanhsinh_mpfr_abs(ns_sample_logx_mpfr, c, a, b, bits, prt, at,
                                                 14, qr, qi, &ae);
            if (!isfinite(ae) || !mpfr_number_p(qr) || !mpfr_number_p(qi)) { ok = false; break; }
            /* ae is the last level difference; a converged run certified the
             * next one (quadratic convergence) below the requested tolerance,
             * which is the error it carries -- the difference itself, ~1e3
             * times larger, made a 30-digit sum warn at 4e-31 actual error */
            qerr += conv ? prt * ns_l1_d(qr, qi) + mpfr_get_d(at, MPFR_RNDN) : ae;
            mpfr_add(accr, accr, qr, MPFR_RNDN); mpfr_add(acci, acci, qi, MPFR_RNDN);
            mpfr_set(a, b, MPFR_RNDN);
            /* S_i = acc + X f(X)/(p(X) - 1) */
            mpfr_sub_ui(t, RP[i], 1, MPFR_RNDN);
            mpfr_mul(Sr[i], RX[i], RFr[i], MPFR_RNDN); mpfr_div(Sr[i], Sr[i], t, MPFR_RNDN);
            mpfr_mul(Si[i], RX[i], RFi[i], MPFR_RNDN); mpfr_div(Si[i], Si[i], t, MPFR_RNDN);
            mpfr_add(Sr[i], Sr[i], accr, MPFR_RNDN); mpfr_add(Si[i], Si[i], acci, MPFR_RNDN);
        }
        if (ok) {
            double step = INFINITY; bool finite = false;
            bool got = seqaccel_wynn_mpfr((const mpfr_t*)Sr, (const mpfr_t*)Si, m, (m - 1) / 2,
                                          bits, out_re, out_im, &step, &finite);
            ok = got && finite && isfinite(step);
            if (ok) *err = step + qerr;
        }
        mpfr_clears(a, b, qr, qi, accr, acci, at, (mpfr_ptr)0);
        for (int i = 0; i < m; i++) { mpfr_clear(Sr[i]); mpfr_clear(Si[i]); }
        free(Sr); free(Si);
    }
    for (int i = 0; i < NS_ALGM_KEEP; i++) {
        mpfr_clear(RX[i]); mpfr_clear(RFr[i]); mpfr_clear(RFi[i]); mpfr_clear(RP[i]);
    }
    mpfr_clears(x, x2, f1r, f1i, f2r, f2i, t, (mpfr_ptr)0);
    return ok;
}

/* Best log-substituted tail over depths 1 and 2 (the smaller error wins). */
static bool ns_tail_logsub_best(const NsCtx* c, const mpfr_t Nbase, long bits, bool machine,
                                double reltol, mpfr_t out_re, mpfr_t out_im, double* err) {
    *err = INFINITY;
    mpfr_prec_t p = (mpfr_prec_t)bits;
    mpfr_t r, i;
    mpfr_inits2(p, r, i, (mpfr_ptr)0);
    bool any = false;
    for (int d = 1; d <= 2; d++) {
        double e;
        if (ns_tail_logsub(c, Nbase, d, bits, machine, reltol, r, i, &e) && e < *err) {
            mpfr_set(out_re, r, MPFR_RNDN); mpfr_set(out_im, i, MPFR_RNDN);
            *err = e; any = true;
            if (e <= 10.0 * reltol * (fabs(mpfr_get_d(r, MPFR_RNDN)) + 1e-300)) break;
        }
    }
    mpfr_clears(r, i, (mpfr_ptr)0);
    return any;
}
#endif /* USE_MPFR */

/* ------------------------------------------------------------------ *
 *  Numerical contour (circle-DFT) derivatives for the EM corrections  *
 *                                                                     *
 *  The Euler–Maclaurin corrections need the odd derivatives f^(2j-1)  *
 *  at the base point N.  Iterated symbolic D makes the expression tree *
 *  explode for composite summands (Log[...], …), truncating the series *
 *  and capping accuracy.  Instead we recover the Taylor coefficients   *
 *      a_m = f^(m)(N)/m!                                               *
 *  of the summand (as a function of the continuous index) from one DFT *
 *  of N_s samples on a circle |z-N| = r — Cauchy's formula, exactly as *
 *  NSeries does (nseries.c).  This is stable to full precision and     *
 *  never balloons.  The EM term B_{2j}/(2j)!·di^(2j-1)·f^(2j-1)(N)      *
 *  folds the m! into the coefficient as B_{2j}/(2j)·di^(2j-1)·a_(2j-1).  *
 *  The radius is chosen adaptively so the sampling disk is             *
 *  singularity-free (the Fourier coefficients must decay).             *
 * ------------------------------------------------------------------ */

/* Number of correction terms (asymptotic series; the loop also stops at the
 * series minimum).  Grows with the target precision so high WorkingPrecision
 * reaches its EM floor; capped to bound the contour order. */
static int ns_em_maxj(const NsOpts* o) {
    /* Machine precision saturates at ~12 correction terms — more only inflates
     * the contour order (and sample count) for no gain.  Arbitrary precision
     * scales with the target digit count. */
    if (!o->prec_mpfr) return 12;
    double digits = numeric_bits_to_digits(o->target_bits);
    int J = (int)(digits * 0.8) + 6;
    if (J < 12) J = 12;
    if (J > 64) J = 64;
    return J;
}

/* Contour sample count: a power of two with 4x oversampling beyond order M. */
static int ns_contour_samples(int M) {
    int ne = M < 1 ? 1 : M;
    int p = 0; while ((1 << p) < ne) p++;
    int N = 1 << (p + 2);
    if (N < 8) N = 8;
    while (N <= 2 * M) N <<= 1;
    return N;
}

/* Machine Taylor coefficients a[0..M] about the real point Nd, radius r.
 * Returns false on a non-numeric sample or if the Fourier coefficients fail to
 * decay (the disk is not singularity-free). */
static bool ns_taylor_machine(NsCtx* c, double Nd, double r, int M, double _Complex* a) {
    int Ns = ns_contour_samples(M);
    double _Complex* F = malloc(sizeof(double _Complex) * (size_t)Ns);
    if (!F) return false;
    bool ok = true;
    for (int j = 0; j < Ns; j++) {
        double th = 2.0 * M_PI * (double)j / (double)Ns;
        double zr = Nd + r * cos(th), zi = r * sin(th);
        Expr* zv = (zi == 0.0) ? expr_new_real(zr)
                               : make_complex(expr_new_real(zr), expr_new_real(zi));
        if (!ns_eval_complex_machine(c, c->body, zv, &F[j])) { ok = false; break; }
    }
    if (ok) {
        double cmax = 0.0, cM = 0.0;
        for (int m = 0; m <= M; m++) {
            int k = ((m % Ns) + Ns) % Ns;
            double _Complex acc = 0.0;
            for (int j = 0; j < Ns; j++) {
                double ang = -2.0 * M_PI * (double)j * (double)k / (double)Ns;
                acc += F[j] * (cos(ang) + I * sin(ang));
            }
            acc /= (double)Ns;                  /* c_k = a_m · r^m              */
            double ck = cabs(acc);
            if (ck > cmax) cmax = ck;
            if (m == M) cM = ck;
            a[m] = acc * pow(r, -(double)m);     /* a_m = c_k · r^(-m)          */
        }
        if (!(cM <= 1e-4 * (cmax + 1e-300))) ok = false;   /* decay gate */
    }
    free(F);
    return ok;
}

/* Adaptive radius: start near N/2 and halve until the disk is singularity-free. */
static bool ns_taylor_machine_auto(NsCtx* c, double Nd, int M, double _Complex* a) {
    double r = 0.5 * fabs(Nd);
    if (r < 1.0) r = 1.0;
    for (int tries = 0; tries < 8; tries++) {
        if (ns_taylor_machine(c, Nd, r, M, a)) return true;
        r *= 0.5;
        if (r < 1e-3) break;
    }
    return false;
}

/* B_{2j}/(2j) as a real double (the EM coefficient with the m! folded into the
 * contour coefficient a_m = f^(m)/m!). */
static double ns_em_bcoeff_machine(int j) {
    Expr* b = ns_mk1("BernoulliB", expr_new_integer(2 * j));
    Expr* ratio = ns_mk2("Times", b,
                         ns_mk2("Power", expr_new_integer(2 * j), expr_new_integer(-1)));
    double _Complex v;
    return ns_const_machine(ratio, &v) ? creal(v) : 0.0;
}

/* B_{2j}/(2j)! as a real double (for the symbolic path, which supplies the raw
 * derivative value f^(2j-1)(N) rather than the Taylor coefficient). */
static double ns_em_coeff_machine(int j) {
    Expr* b = ns_mk1("BernoulliB", expr_new_integer(2 * j));
    Expr* f = ns_mk1("Factorial", expr_new_integer(2 * j));
    Expr* ratio = ns_mk2("Times", b, ns_mk2("Power", f, expr_new_integer(-1)));
    double _Complex v;
    return ns_const_machine(ratio, &v) ? creal(v) : 0.0;
}

/* Bounded node count (min(size, limit+1)) without walking a huge tree.  Iterated
 * symbolic derivatives of composite summands (Log[…], 1/Fibonacci[x]) blow up;
 * the hybrid correction loop uses this to switch from symbolic D to numerical
 * contour derivatives once the tree balloons. */
static int ns_expr_size(const Expr* e, int limit) {
    if (!e || limit <= 0) return 0;
    int n = 1;
    if (e->type == EXPR_FUNCTION) {
        n += ns_expr_size(e->data.function.head, limit - n);
        for (size_t i = 0; i < e->data.function.arg_count && n <= limit; i++)
            n += ns_expr_size(e->data.function.args[i], limit - n);
    }
    return n;
}
#define NS_EM_MAX_NODES 1200   /* switch to contour once a derivative exceeds this */

/* Effective head-term count: sum exactly through any peak (the decay onset at
 * `settle`) so the tail integral starts in the monotone region — unless the
 * user pinned NSumTerms. */
static int ns_em_head(const NsOpts* o, long settle) {
    int m = o->nsum_terms < 0 ? 0 : o->nsum_terms;
    if (!o->nsum_terms_user) {
        long want = (settle > 0) ? settle + 4 : 0;
        /* Euler–Maclaurin's achievable accuracy is bounded by the asymptotic-
         * series minimum (~10^-2.4N in practice) at base N, so the base must
         * grow with the target precision: reaching `digits` places needs
         * N ~ 0.45*digits. The old base (settle+4) was precision-independent and
         * floored NSum at ~44 digits regardless of WorkingPrecision -- the tail
         * integral, correction count and guard bits already scale, only the base
         * did not. */
        long prec_base = (long)(0.45 * ns_wp_digits(o)) + 8;
        if (prec_base > want) want = prec_base;
        if (want > NS_EM_MAX_HEAD) want = NS_EM_MAX_HEAD;
        if ((int)want > m) m = (int)want;
    }
    return m;
}

static Expr* ns_em_machine(NsCtx* c, const char* var, NsOpts* o, long settle) {
    int m = ns_em_head(o, settle);
    double _Complex H = 0.0, tprev = 0.0, tlast = 0.0;
    for (int k = 0; k < m; k++) {
        double _Complex t;
        if (!ns_term_machine(c, k, &t)) return NULL;
        H += t;
        tprev = tlast; tlast = t;
    }
    /* A sign-alternating summand has an oscillatory continuous extension (e.g.
     * (-5)^x/x! = e^{x ln(-5)}/x!), so its values swing by many orders of
     * magnitude around the contour circle and the circle-DFT is ill-conditioned.
     * Detect it from the last two head terms' signs (no extra evaluation) and
     * keep to symbolic derivatives only — the original behaviour for such sums. */
    bool oscillatory = (m >= 2 && creal(tprev) != 0.0 && creal(tlast) != 0.0
                        && signbit(creal(tprev)) != signbit(creal(tlast)));

    Expr* Nval = ns_index_value(c, m);
    double Nd, ddi;
    if (!ns_to_double_real(Nval, &Nd) || !ns_to_double_real(c->di, &ddi) || ddi == 0.0) {
        expr_free(Nval); return NULL;
    }
    double _Complex fN;
    if (!ns_eval_complex_machine(c, c->body, expr_copy(Nval), &fN)) { expr_free(Nval); return NULL; }

    /* Tail integral: the split power-law rule when the summand decays
     * algebraically (exp-sinh cannot reach its remainder in double range),
     * else the exp-sinh half-line rule. */
    double _Complex Iv; double abserr;
    bool integ;
    double far_mass;
    /* a quarter of the sum's tolerance for each tail-integral piece, the
     * head sum standing for the result */
    double int_abstol = 0.25 * nc_combined_tol(o->acc_goal, o->prec_goal, cabs(H),
                                               NUMERIC_MACHINE_PRECISION_DIGITS);
    if (ns_tail_integral_algebraic_machine(c, Nd, int_abstol, &Iv, &abserr, &far_mass)) {
        integ = abserr <= 1e-12 * cabs(Iv);
        far_mass = 0.0;                       /* the remainder is accounted for */
    } else {
        bool done = false;
#ifdef USE_MPFR
        /* Still live at the farthest double (a logarithmic factor): the tail
         * integral in log-substituted variables, sampled at MPFR range. */
        if (far_mass > 1e-15) {
            mpfr_t Nb, lr, li;
            mpfr_inits2(96, Nb, lr, li, (mpfr_ptr)0);
            mpfr_set_d(Nb, Nd, MPFR_RNDN);
            double le;
            if (ns_tail_logsub_best(c, Nb, 96, true, 1e-14, lr, li, &le)) {
                double _Complex v = mpfr_get_d(lr, MPFR_RNDN) + I * mpfr_get_d(li, MPFR_RNDN);
                if (le < far_mass) {
                    Iv = v; abserr = le; far_mass = 0.0;
                    integ = true; done = true;
                }
            }
            mpfr_clears(Nb, lr, li, (mpfr_ptr)0);
        }
#endif
        if (!done)
            integ = dequad_halfline_machine(ns_sample_x_machine, c, Nd, 1e-12, 14, &Iv, &abserr);
    }
    double relerr = abserr / (cabs(Iv) + 1e-300);
    if (!integ && relerr > 1e-6) { expr_free(Nval); return NULL; }   /* fall back */
    /* The exp-sinh level difference cannot see mass beyond its farthest finite
     * sample (every level loses it alike); while the summand is still live out
     * there (a log-damped 1/(x Log[x]^2)), that mass belongs in the error. */
    if (far_mass > abserr) abserr = far_mass;

    double _Complex tail = Iv / ddi + fN / 2.0;

    /* Hybrid corrections: symbolic D as the primary (robust for simple summands —
     * exactly the original behaviour); switch to numerical contour derivatives
     * for the order at which the derivative tree balloons (composite summands
     * like Log[1+1/n^2], where symbolic D would truncate and cap accuracy). */
    int J = ns_em_maxj(o);
    int M = 2 * J - 1;
    double _Complex* a = NULL;            /* contour coeffs, computed on demand */
    bool a_tried = false, a_ok = false;
    ns_bind_clear_temp(symtab_get_def(var));
    Expr* dcur = expr_copy(ns_deriv_source(c, o));
    int cur = 0;
    bool ballooned = false;
    int napplied = 0;
    double prev_mag = INFINITY;
    double tol = nc_combined_tol(o->acc_goal, o->prec_goal, cabs(H + tail),
                                 NUMERIC_MACHINE_PRECISION_DIGITS);
    bool met = false;
    double dipow = ddi;                          /* di^(2j-1): di^1, ·= di^2 each step */
    for (int j = 1; j <= J; j++) {
        int ord = 2 * j - 1;
        double _Complex corr; bool have_corr = false;
        if (!ballooned) {
            /* A failed evaluation of the previous derivative (or the contour
             * fallback) can leave var bound to a sample point; D must see the
             * bare symbol, not D[f, 16.] (which is D::ivar). */
            ns_bind_clear_temp(symtab_get_def(var));
            while (dcur && cur < ord) {
                dcur = eval_and_free(ns_mk2("D", dcur, expr_new_symbol(var)));
                cur++;
                if (dcur && ns_expr_size(dcur, NS_EM_MAX_NODES + 1) > NS_EM_MAX_NODES) {
                    ballooned = true; break;
                }
            }
            double _Complex dval;
            if (dcur && !ballooned
                && ns_eval_complex_machine(c, dcur, expr_copy(Nval), &dval)) {
                ns_bind_clear_temp(symtab_get_def(var));   /* free var for next D */
                corr = ns_em_coeff_machine(j) * dipow * dval;   /* B/(2j)!·di·f^(ord) */
                have_corr = true;
            } else if (!dcur) {
                met = true;                       /* derivative vanished: EM exact */
                break;
            }
        }
        if (!have_corr) {                         /* symbolic failed/ballooned */
            if (oscillatory) {
                /* contour is unreliable for an oscillatory extension; if no
                 * correction was ever applied the bare integral is too poor —
                 * defer to Wynn (which sums alternating series well). */
                if (napplied == 0) { free(a); expr_free(dcur); expr_free(Nval); return NULL; }
                break;                            /* keep corrections summed so far */
            }
            if (!a_tried) {
                a_tried = true;
                a = malloc(sizeof(double _Complex) * (size_t)(M + 1));
                a_ok = a && ns_taylor_machine_auto(c, Nd, M, a);
            }
            if (!a_ok) break;                     /* keep corrections summed so far */
            corr = ns_em_bcoeff_machine(j) * dipow * a[ord];    /* B/(2j)·di·a_ord */
        }
        double mag = cabs(corr);
        if (j > 1 && mag > prev_mag) break;       /* asymptotic minimum */
        tail -= corr;
        napplied++;
        prev_mag = mag;
        if (mag < tol) { met = true; break; }
        dipow *= ddi * ddi;
    }
    /* Error estimate: the unconverged correction series plus the tail
     * integral's own estimate, which dominates for a slowly decaying summand. */
    {
        double est = abserr;
        if (!met && napplied > 0 && isfinite(prev_mag)) est += prev_mag;
        if (ns_goal_active(o) && est > tol) nc_warn_goal(ns_head(), est, tol);
    }
    free(a);
    expr_free(dcur);
    expr_free(Nval);
    /* Chop the sub-tolerance imaginary residual a contour DFT leaves on a
     * real-valued summand (genuinely complex sums keep |Im| ~ |Re|). */
    double _Complex r = H + tail;
    if (fabs(cimag(r)) < 1e-12 * (fabs(creal(r)) + 1.0)) r = creal(r);
    return ns_from_complex_d(r);
}

#ifdef USE_MPFR
/* f at a continuous real x, MPFR.  Routes through ns_eval_at (not
 * ns_eval_expr_at) so the Euler–Maclaurin tail integral also takes the compiled
 * MPFR fast path when the summand compiled. */
static bool ns_sample_x_mpfr(void* vc, const mpfr_t x, mpfr_t out_re, mpfr_t out_im) {
    NsCtx* c = vc;
    Expr* num = ns_eval_at(c, expr_new_mpfr_copy(x));
    if (!num) return false;
    bool inexact, ok = get_approx_mpfr(num, out_re, out_im, &inexact);
    if (ok && (!mpfr_number_p(out_re) || !mpfr_number_p(out_im))) ok = false;
    expr_free(num);
    return ok;
}

/* Evaluate `e` at the index value (consumed) -> (re,im) MPFR. */
static bool ns_eval_complex_mpfr(NsCtx* c, Expr* e, Expr* value, mpfr_t re, mpfr_t im) {
    /* Compiled complex-input fast path — only for the summand itself (e ==
     * c->body); a symbolic derivative body (dcur) keeps the interpreter.  The
     * contour point `value` is a Complex[MPFR,MPFR] (or real); the compiled body
     * returns f[value] at the working precision, or NULL to interpret. */
    if (c->ac_prec_z && e == c->body && c->spec.mode == NUMERIC_MODE_MPFR) {
        const Expr* xs[1 + NS_MAX_OUTER];
        Expr* r = ns_ac_args_expr(c, c->ac_prec_z, value, xs)
                  ? autocompiled_eval_mpfr(c->ac_prec_z, xs) : NULL;
        if (r) {
            bool inexact, ok = get_approx_mpfr(r, re, im, &inexact);
            if (ok && (!mpfr_number_p(re) || !mpfr_number_p(im))) ok = false;
            expr_free(r);
            expr_free(value);
            return ok;
        }
    }
    Expr* num = ns_eval_expr_at(c, e, value);
    if (!num) return false;
    bool inexact, ok = get_approx_mpfr(num, re, im, &inexact);
    if (ok && (!mpfr_number_p(re) || !mpfr_number_p(im))) ok = false;
    expr_free(num);
    return ok;
}

/* B_{2j}/(2j) as a real MPFR at `bits` (the EM coefficient with the m! folded
 * into the contour coefficient a_m = f^(m)/m!). */
static bool ns_em_bcoeff_mpfr(int j, long bits, mpfr_t out) {
    Expr* b = ns_mk1("BernoulliB", expr_new_integer(2 * j));
    Expr* ratio = ns_mk2("Times", b,
                         ns_mk2("Power", expr_new_integer(2 * j), expr_new_integer(-1)));
    NumericSpec spec; spec.mode = NUMERIC_MODE_MPFR; spec.bits = bits;
    Expr* raw = eval_and_free(ratio);
    Expr* num = raw ? numericalize(raw, spec) : NULL;
    expr_free(raw);
    bool ok = false, inexact;
    if (num) {
        mpfr_t im; mpfr_init2(im, (mpfr_prec_t)bits);
        ok = get_approx_mpfr(num, out, im, &inexact);
        mpfr_clear(im);
    }
    expr_free(num);
    return ok;
}

/* B_{2j}/(2j)! as a real MPFR (for the symbolic path: raw derivative value). */
static bool ns_em_coeff_mpfr(int j, long bits, mpfr_t out) {
    Expr* b = ns_mk1("BernoulliB", expr_new_integer(2 * j));
    Expr* f = ns_mk1("Factorial", expr_new_integer(2 * j));
    Expr* ratio = ns_mk2("Times", b, ns_mk2("Power", f, expr_new_integer(-1)));
    NumericSpec spec; spec.mode = NUMERIC_MODE_MPFR; spec.bits = bits;
    Expr* raw = eval_and_free(ratio);
    Expr* num = raw ? numericalize(raw, spec) : NULL;
    expr_free(raw);
    bool ok = false, inexact;
    if (num) {
        mpfr_t im; mpfr_init2(im, (mpfr_prec_t)bits);
        ok = get_approx_mpfr(num, out, im, &inexact);
        mpfr_clear(im);
    }
    expr_free(num);
    return ok;
}

/* MPFR Taylor coefficients a_re/a_im[0..M] about the base point Nbase (a number;
 * Nd is its double for the radius), radius r, at `bits`.  Decay-checked.  The
 * arrays must be pre-initialised by the caller. */
static bool ns_taylor_mpfr(NsCtx* c, const mpfr_t Nbase, double r, long bits,
                           int M, mpfr_t* a_re, mpfr_t* a_im) {
    int Ns = ns_contour_samples(M);
    mpfr_prec_t p = (mpfr_prec_t)bits;
    mpfr_t* Fr = malloc(sizeof(mpfr_t) * (size_t)Ns);
    mpfr_t* Fi = malloc(sizeof(mpfr_t) * (size_t)Ns);
    if (!Fr || !Fi) { free(Fr); free(Fi); return false; }

    mpfr_t pi2, theta, s, cth, zr, zi, rr;
    mpfr_inits2(p, pi2, theta, s, cth, zr, zi, rr, (mpfr_ptr)0);
    mpfr_const_pi(pi2, MPFR_RNDN); mpfr_mul_2ui(pi2, pi2, 1, MPFR_RNDN);
    mpfr_set_d(rr, r, MPFR_RNDN);

    bool ok = true; int filled = 0;
    for (int j = 0; j < Ns && ok; j++) {
        mpfr_mul_si(theta, pi2, j, MPFR_RNDN);
        mpfr_div_si(theta, theta, Ns, MPFR_RNDN);
        mpfr_sin_cos(s, cth, theta, MPFR_RNDN);
        mpfr_fma(zr, rr, cth, Nbase, MPFR_RNDN);    /* zr = N + r cos θ */
        mpfr_mul(zi, rr, s, MPFR_RNDN);             /* zi = r sin θ     */
        mpfr_init2(Fr[j], p); mpfr_init2(Fi[j], p); filled = j + 1;
        Expr* zv = mpfr_zero_p(zi) ? expr_new_mpfr_copy(zr)
                                   : make_complex(expr_new_mpfr_copy(zr),
                                                  expr_new_mpfr_copy(zi));
        if (!ns_eval_complex_mpfr(c, c->body, zv, Fr[j], Fi[j])) ok = false;
    }

    if (ok) {
        mpfr_t accr, acci, ang, wc, ws, t1, t2, scale, ckmag, cmax;
        mpfr_inits2(p, accr, acci, ang, wc, ws, t1, t2, scale, ckmag, cmax, (mpfr_ptr)0);
        mpfr_set_zero(cmax, 1);
        double cM_over = 0.0;
        for (int m = 0; m <= M; m++) {
            int k = ((m % Ns) + Ns) % Ns;
            mpfr_set_zero(accr, 1); mpfr_set_zero(acci, 1);
            for (int j = 0; j < Ns; j++) {
                mpfr_mul_si(ang, pi2, j, MPFR_RNDN);
                mpfr_mul_si(ang, ang, k, MPFR_RNDN);
                mpfr_div_si(ang, ang, Ns, MPFR_RNDN);
                mpfr_neg(ang, ang, MPFR_RNDN);
                mpfr_sin_cos(ws, wc, ang, MPFR_RNDN);
                mpfr_mul(t1, Fr[j], wc, MPFR_RNDN);
                mpfr_mul(t2, Fi[j], ws, MPFR_RNDN);
                mpfr_sub(t1, t1, t2, MPFR_RNDN); mpfr_add(accr, accr, t1, MPFR_RNDN);
                mpfr_mul(t1, Fr[j], ws, MPFR_RNDN);
                mpfr_mul(t2, Fi[j], wc, MPFR_RNDN);
                mpfr_add(t1, t1, t2, MPFR_RNDN); mpfr_add(acci, acci, t1, MPFR_RNDN);
            }
            mpfr_div_si(accr, accr, Ns, MPFR_RNDN);     /* c_k = a_m · r^m */
            mpfr_div_si(acci, acci, Ns, MPFR_RNDN);
            mpfr_hypot(ckmag, accr, acci, MPFR_RNDN);
            if (mpfr_cmp(ckmag, cmax) > 0) mpfr_set(cmax, ckmag, MPFR_RNDN);
            if (m == M) cM_over = mpfr_get_d(ckmag, MPFR_RNDN)
                                  / (mpfr_get_d(cmax, MPFR_RNDN) + 1e-300);
            mpfr_pow_si(scale, rr, -m, MPFR_RNDN);
            mpfr_mul(a_re[m], accr, scale, MPFR_RNDN);
            mpfr_mul(a_im[m], acci, scale, MPFR_RNDN);
        }
        if (!(cM_over <= 1e-4)) ok = false;             /* decay gate */
        mpfr_clears(accr, acci, ang, wc, ws, t1, t2, scale, ckmag, cmax, (mpfr_ptr)0);
    }

    for (int j = 0; j < filled; j++) { mpfr_clear(Fr[j]); mpfr_clear(Fi[j]); }
    free(Fr); free(Fi);
    mpfr_clears(pi2, theta, s, cth, zr, zi, rr, (mpfr_ptr)0);
    return ok;
}

static bool ns_taylor_mpfr_auto(NsCtx* c, const mpfr_t Nbase, double Nd, long bits,
                                int M, mpfr_t* a_re, mpfr_t* a_im) {
    double r = 0.5 * fabs(Nd);
    if (r < 1.0) r = 1.0;
    for (int tries = 0; tries < 8; tries++) {
        if (ns_taylor_mpfr(c, Nbase, r, bits, M, a_re, a_im)) return true;
        r *= 0.5;
        if (r < 1e-3) break;
    }
    return false;
}

static Expr* ns_em_mpfr(NsCtx* c, const char* var, NsOpts* o, long settle) {
    long bits = o->bits;
    mpfr_prec_t p = (mpfr_prec_t)bits;
    int m = ns_em_head(o, settle);

    mpfr_t Hr, Hi, tr, ti, tail_r, tail_i, Iv_r, Iv_i, fN_r, fN_i;
    mpfr_t ddi_m, dipow, bcoeff, coeff, dvr, dvi, cr, ci, Na;
    mpfr_inits2(p, Hr, Hi, tr, ti, tail_r, tail_i, Iv_r, Iv_i, fN_r, fN_i,
                ddi_m, dipow, bcoeff, coeff, dvr, dvi, cr, ci, Na, (mpfr_ptr)0);
    mpfr_set_ui(Hr, 0, MPFR_RNDN); mpfr_set_ui(Hi, 0, MPFR_RNDN);

    bool ok = true;
    int sgn_prev = 0, sgn_last = 0;
    for (int k = 0; k < m; k++) {
        if (!ns_term_mpfr(c, k, tr, ti)) { ok = false; break; }
        mpfr_add(Hr, Hr, tr, MPFR_RNDN); mpfr_add(Hi, Hi, ti, MPFR_RNDN);
        sgn_prev = sgn_last; sgn_last = mpfr_sgn(tr);
    }
    /* Oscillatory (sign-alternating) summand: keep to symbolic derivatives — the
     * contour DFT is ill-conditioned on its continuous extension (see machine). */
    bool oscillatory = (m >= 2 && sgn_prev * sgn_last < 0);

    Expr* Nval = ok ? ns_index_value(c, m) : NULL;
    double ddi = 0.0, Nd = 0.0;
    if (ok && (!ns_to_double_real(c->di, &ddi) || ddi == 0.0)) ok = false;
    if (ok) {
        NumericSpec spec; spec.mode = NUMERIC_MODE_MPFR; spec.bits = bits;
        Expr* nn = numericalize(Nval, spec);
        bool inexact; mpfr_t dummy; mpfr_init2(dummy, p);
        ok = nn && get_approx_mpfr(nn, Na, dummy, &inexact);
        expr_free(nn); mpfr_clear(dummy);
        if (ok) Nd = mpfr_get_d(Na, MPFR_RNDN);
    }
    if (ok) mpfr_set_d(ddi_m, ddi, MPFR_RNDN);
    if (ok) ok = ns_eval_complex_mpfr(c, c->body, expr_copy(Nval), fN_r, fN_i);

    /* Tail-integral accuracy scaled to the TARGET precision (not the guarded
     * working precision): reltol must sit just ABOVE the achievable floor so the
     * double-exponential rule's convergence gate trips in ~12–16 levels.  A
     * reltol below the floor would never trip and would refine to a
     * catastrophic node count (the source of the Log-summand slowdown). */
    double digits = numeric_bits_to_digits(o->target_bits);
    double reltol = pow(10.0, -(digits - 2.0));
    if (reltol < 1e-290) reltol = 1e-290;
    int mlev = 14 + (int)(digits / 8.0);
    if (mlev > 22) mlev = 22;

    double abserr = INFINITY; bool integ = false;
    double tail_err = 0.0;      /* certified-by-ladder tail error (log route) */
    bool logsub = false;
    if (ok && !oscillatory) {
        /* A summand still carrying mass at x = 2^(2^29) has a logarithmically
         * slow tail (1/(x Log[x]^2)): exp-sinh would refine without end on it.
         * Integrate it in log-substituted variables instead.  Not for a
         * sign-alternating summand: its continuous extension carries a phase
         * ((-1)^x = Cos[Pi x] + I Sin[Pi x]) whose value at 2^(2^29) needs Pi
         * to 2^29 bits -- the probe alone ran for minutes -- and such a
         * summand has no slow monotone tail for the probe to find. */
        mpfr_t xf, fr, fi;
        mpfr_inits2(p, xf, fr, fi, (mpfr_ptr)0);
        mpfr_set_ui_2exp(xf, 1, (mpfr_exp_t)1 << 29, MPFR_RNDN);
        double far = 0.0;
        if (ns_sample_x_mpfr(c, xf, fr, fi)) {
            mpfr_mul(fr, fr, xf, MPFR_RNDN); mpfr_mul(fi, fi, xf, MPFR_RNDN);
            far = ns_l1_d(fr, fi);
        } else {
            /* not even numeric out there (a ratio of quantities past the
             * MPFR range): an algebraic tail is split on the decade ladder */
            double ae;
            if (ns_tail_algebraic_mpfr(c, Na, bits, reltol, Iv_r, Iv_i, &ae)) {
                logsub = true; integ = true; abserr = ae; tail_err = ae;
            }
        }
        double scale = ns_l1_d(fN_r, fN_i) * fabs(Nd) + 1e-300;
        if (far > reltol * scale) {
            double le;
            if (ns_tail_logsub_best(c, Na, bits, false, 1e-3 * reltol, Iv_r, Iv_i, &le)) {
                logsub = true; integ = true; abserr = le; tail_err = le;
            }
        }
        mpfr_clears(xf, fr, fi, (mpfr_ptr)0);
    }
    if (ok && !logsub) {
        integ = dequad_halfline_mpfr(ns_sample_x_mpfr, c, Na, bits, reltol, mlev,
                                     Iv_r, Iv_i, &abserr);
        double relerr = abserr / (ns_l1_d(Iv_r, Iv_i) + 1e-300);
        if (!integ && relerr > 1e-6) ok = false;
    }

    Expr* out = NULL;
    if (ok) {
        mpfr_div(tail_r, Iv_r, ddi_m, MPFR_RNDN);
        mpfr_div(tail_i, Iv_i, ddi_m, MPFR_RNDN);
        mpfr_div_ui(tr, fN_r, 2, MPFR_RNDN); mpfr_add(tail_r, tail_r, tr, MPFR_RNDN);
        mpfr_div_ui(ti, fN_i, 2, MPFR_RNDN); mpfr_add(tail_i, tail_i, ti, MPFR_RNDN);

        /* Hybrid corrections: symbolic D primary (robust, original behaviour),
         * numerical contour derivatives as fallback once the derivative tree
         * balloons (composite summands). */
        int J = ns_em_maxj(o);
        int M = 2 * J - 1;
        mpfr_t* a_re = NULL; mpfr_t* a_im = NULL;   /* contour coeffs, on demand */
        bool a_tried = false, a_ok = false;
        mpfr_set(dipow, ddi_m, MPFR_RNDN);          /* di^1 */
        double prev_mag = INFINITY;
        double tol = nc_combined_tol(o->acc_goal, o->prec_goal,
                                     ns_l1_d(Hr, Hi) + ns_l1_d(tail_r, tail_i),
                                     ns_wp_digits(o));
        bool met = false;
        ns_bind_clear_temp(symtab_get_def(var));
        Expr* dcur = expr_copy(ns_deriv_source(c, o));
        int cur = 0;
        bool ballooned = false, bail = false;
        int napplied = 0;
        for (int j = 1; j <= J; j++) {
            int ord = 2 * j - 1;
            bool have_corr = false;
            if (!ballooned) {
                ns_bind_clear_temp(symtab_get_def(var));   /* bare var for D (see above) */
                while (dcur && cur < ord) {
                    dcur = eval_and_free(ns_mk2("D", dcur, expr_new_symbol(var)));
                    cur++;
                    if (dcur && ns_expr_size(dcur, NS_EM_MAX_NODES + 1) > NS_EM_MAX_NODES) {
                        ballooned = true; break;
                    }
                }
                if (dcur && !ballooned && ns_em_coeff_mpfr(j, bits, coeff)
                    && ns_eval_complex_mpfr(c, dcur, expr_copy(Nval), dvr, dvi)) {
                    ns_bind_clear_temp(symtab_get_def(var));
                    mpfr_mul(cr, coeff, dipow, MPFR_RNDN);   /* coeff·di^ord       */
                    mpfr_mul(ci, cr, dvi, MPFR_RNDN);        /* corr imag          */
                    mpfr_mul(cr, cr, dvr, MPFR_RNDN);        /* corr real          */
                    have_corr = true;
                } else if (!dcur) {
                    met = true;                     /* derivative vanished: EM exact */
                    break;
                }
            }
            if (!have_corr) {                       /* symbolic failed/ballooned */
                if (oscillatory) {
                    /* contour unreliable for an oscillatory extension; with no
                     * correction applied the bare integral is too poor — defer
                     * to Wynn. */
                    if (napplied == 0) bail = true;
                    break;
                }
                if (!a_tried) {
                    a_tried = true;
                    a_re = malloc(sizeof(mpfr_t) * (size_t)(M + 1));
                    a_im = malloc(sizeof(mpfr_t) * (size_t)(M + 1));
                    if (a_re && a_im) {
                        for (int i = 0; i <= M; i++) { mpfr_init2(a_re[i], p); mpfr_init2(a_im[i], p); }
                        a_ok = ns_taylor_mpfr_auto(c, Na, Nd, bits, M, a_re, a_im);
                    }
                }
                if (!a_ok) break;                   /* keep corrections so far */
                if (!ns_em_bcoeff_mpfr(j, bits, bcoeff)) break;
                mpfr_mul(cr, bcoeff, dipow, MPFR_RNDN);          /* bcoeff·di^ord  */
                mpfr_mul(ci, cr, a_im[ord], MPFR_RNDN);
                mpfr_mul(cr, cr, a_re[ord], MPFR_RNDN);
            }
            double mag = ns_l1_d(cr, ci);
            if (j > 1 && mag > prev_mag) break;     /* asymptotic minimum */
            mpfr_sub(tail_r, tail_r, cr, MPFR_RNDN);
            mpfr_sub(tail_i, tail_i, ci, MPFR_RNDN);
            napplied++;
            prev_mag = mag;
            if (mag < tol) { met = true; break; }
            mpfr_mul(dipow, dipow, ddi_m, MPFR_RNDN);
            mpfr_mul(dipow, dipow, ddi_m, MPFR_RNDN);
        }
        expr_free(dcur);
        if (a_re) { for (int i = 0; i <= M; i++) { mpfr_clear(a_re[i]); mpfr_clear(a_im[i]); } }
        free(a_re); free(a_im);

        if (!bail) {                                /* else NULL -> Wynn fallback */
            mpfr_add(tr, Hr, tail_r, MPFR_RNDN);
            mpfr_add(ti, Hi, tail_i, MPFR_RNDN);
            /* Chop the sub-tolerance imaginary residual on a real-valued summand. */
            {
                double thr = pow(10.0, -(digits - 2.0))
                             * (fabs(mpfr_get_d(tr, MPFR_RNDN)) + 1.0);
                if (fabs(mpfr_get_d(ti, MPFR_RNDN)) < thr) mpfr_set_zero(ti, 1);
            }
            out = ns_from_complex_mpfr(tr, ti);
            double est = tail_err
                         + ((!met && napplied > 0 && isfinite(prev_mag)) ? prev_mag : 0.0);
            if (ns_goal_active(o) && est > tol) nc_warn_goal(ns_head(), est, tol);
        }
    }

    expr_free(Nval);
    mpfr_clears(Hr, Hi, tr, ti, tail_r, tail_i, Iv_r, Iv_i, fN_r, fN_i,
                ddi_m, dipow, bcoeff, coeff, dvr, dvi, cr, ci, Na, (mpfr_ptr)0);
    return out;
}
#endif /* USE_MPFR */

/* ------------------------------------------------------------------ *
 *  Method: AlternatingSigns (Cohen–Villegas–Zagier, 2000)             *
 *                                                                     *
 *  For S = Σ_{k≥0} (-1)^k a_k the algorithm builds Chebyshev weights   *
 *  d_n = ((3+√8)^n + (3+√8)^{-n})/2 and a single pass over n terms      *
 *  yields ≈ n·log2(3+√8) ≈ 2.54 n bits.  Linear in the terms, so the   *
 *  a_k may be complex; the sign-normalised a_k = (-1)^k·term_k is used. *
 * ------------------------------------------------------------------ */

/* Number of CVZ terms for a target precision (bits). */
static int ns_cvz_terms(const NsOpts* o) {
    /* Scale the term count to the TARGET precision, not the guarded working
     * precision: CVZ on a non-completely-monotone (peaked/sawtooth) alternating
     * series is unstable with excess terms — its Chebyshev weights amplify the
     * deviation — so using guard-inflated bits here would lose accuracy.
     * The target's PRECISION, not its guard-padded width (numeric.h): the
     * guard bits are the rounding margin of the stored result, not digits
     * CVZ must converge to, and 16 bits more terms was enough to lose 11
     * digits of a peaked series at WorkingPrecision -> 30. */
    double bits = o->prec_mpfr ? (double)numeric_width_precision_bits(o->target_bits) : 53.0;
    int n = (int)ceil(bits / 2.54) + 6;
    if (n < 4) n = 4;
    return n;
}

static Expr* ns_cvz_machine(NsCtx* c, int n) {
    double d = pow(3.0 + sqrt(8.0), (double)n);
    d = (d + 1.0 / d) / 2.0;
    double b = -1.0, cc = -d;
    double _Complex s = 0.0;
    for (int k = 0; k < n; k++) {
        double _Complex term;
        if (!ns_term_machine(c, k, &term)) return NULL;
        double _Complex ak = ((k & 1) ? -1.0 : 1.0) * term;
        cc = b - cc;
        s += cc * ak;
        b = (double)(k + n) * (double)(k - n) * b / (((double)k + 0.5) * (double)(k + 1));
    }
    return ns_from_complex_d(s / d);
}

#ifdef USE_MPFR
static Expr* ns_cvz_mpfr(NsCtx* c, int n, long bits) {
    mpfr_prec_t p = (mpfr_prec_t)bits;
    mpfr_t d, b, cc, sr, si, tr, ti, akr, aki, tmp;
    mpfr_inits2(p, d, b, cc, sr, si, tr, ti, akr, aki, tmp, (mpfr_ptr)0);

    mpfr_set_ui(tmp, 8, MPFR_RNDN);
    mpfr_sqrt(tmp, tmp, MPFR_RNDN);
    mpfr_add_ui(tmp, tmp, 3, MPFR_RNDN);          /* 3 + √8 */
    mpfr_pow_ui(d, tmp, (unsigned long)n, MPFR_RNDN);
    mpfr_ui_div(tmp, 1, d, MPFR_RNDN);
    mpfr_add(d, d, tmp, MPFR_RNDN);
    mpfr_div_2ui(d, d, 1, MPFR_RNDN);             /* d_n */
    mpfr_set_si(b, -1, MPFR_RNDN);
    mpfr_neg(cc, d, MPFR_RNDN);
    mpfr_set_ui(sr, 0, MPFR_RNDN); mpfr_set_ui(si, 0, MPFR_RNDN);

    bool ok = true;
    for (int k = 0; k < n; k++) {
        if (!ns_term_mpfr(c, k, tr, ti)) { ok = false; break; }
        if (k & 1) { mpfr_neg(akr, tr, MPFR_RNDN); mpfr_neg(aki, ti, MPFR_RNDN); }
        else       { mpfr_set(akr, tr, MPFR_RNDN); mpfr_set(aki, ti, MPFR_RNDN); }
        mpfr_sub(cc, b, cc, MPFR_RNDN);           /* c = b - c */
        mpfr_mul(tmp, cc, akr, MPFR_RNDN); mpfr_add(sr, sr, tmp, MPFR_RNDN);
        mpfr_mul(tmp, cc, aki, MPFR_RNDN); mpfr_add(si, si, tmp, MPFR_RNDN);
        long num = (long)(k + n) * (long)(k - n);  /* (k+n)(k-n) */
        mpfr_mul_si(b, b, num, MPFR_RNDN);
        mpfr_mul_2ui(b, b, 1, MPFR_RNDN);          /* /((k+1/2)(k+1)) = ·2/((2k+1)(k+1)) */
        mpfr_div_ui(b, b, (unsigned long)(2 * k + 1), MPFR_RNDN);
        mpfr_div_ui(b, b, (unsigned long)(k + 1), MPFR_RNDN);
    }

    Expr* out = NULL;
    if (ok) {
        mpfr_div(sr, sr, d, MPFR_RNDN);
        mpfr_div(si, si, d, MPFR_RNDN);
        out = ns_from_complex_mpfr(sr, si);
    }
    mpfr_clears(d, b, cc, sr, si, tr, ti, akr, aki, tmp, (mpfr_ptr)0);
    return out;
}
#endif /* USE_MPFR */

/* ------------------------------------------------------------------ *
 *  Automatic method selection + convergence verification              *
 * ------------------------------------------------------------------ */

#define NS_PROBE_MAX 18

typedef struct { double _Complex t[NS_PROBE_MAX]; int n; bool ok; } NsProbe;

/* Full summand profile: head terms + a geometric far-tail magnitude ladder.
 * The ladder lets the classifier see structure (a peak, the decay onset, true
 * divergence) far beyond the first NS_PROBE_MAX terms — the head window alone
 * mishandles summands that peak or settle late (e.g. 1/(1+(k-20)^2)). */
typedef struct {
    NsProbe head;
    double  lmag[NS_LADDER_MAX];   /* |a_k| on the ladder k = 4,8,16,…    */
    long    lidx[NS_LADDER_MAX];
    int     nl;
    bool    ladder_ok;             /* every ladder sample was numeric     */
    bool    rising_far;            /* |a_k| still clearly growing far out  */
    long    settle;                /* decay-onset index (peak turned over), or -1 */
    bool    continuous;            /* summand numericalises off the integers */
    bool    step;                  /* ... but is a staircase there (ns_summand_is_step) */
    int     far_dir;               /* +1 / -1: the head's second half and the far
                                    * ladder are real and of that one sign; 0 not */
} NsProfile;

/* Does the summand have a value at a non-integer index?  Euler–Maclaurin samples
 * the summand on a continuous real interval (its tail integral) and on a complex
 * contour (its derivative estimates), so a summand defined ONLY at integers —
 * 1/Prime[n], PartitionsP[n], anything that rejects a fractional argument —
 * cannot be summed by EM: every continuous sample fails, EM bails, and the work
 * (and the per-sample messages) is wasted.  We detect this behaviourally rather
 * than by a head blacklist: evaluate the summand (through the interpreter, not
 * the compiled fast path, so the answer reflects the true mathematical value) at
 * two generic non-integer index points and ask whether either is a finite
 * number.  Two points, not one, so a continuous summand with an accidental pole
 * at one probe is not mistaken for integer-only. */
static bool ns_summand_numeric_at(NsCtx* c, double x) {
    double _Complex v;
    Expr* num = ns_eval_probe_at(c, expr_new_real(x));
    if (!num) return false;
    bool ok = ns_to_complex(num, &v)
              && isfinite(creal(v)) && isfinite(cimag(v));
    expr_free(num);
    return ok;
}

static bool ns_summand_is_continuous(NsCtx* c) {
    double lo;
    if (!ns_to_double_real(c->imin, &lo)) return true;  /* can't probe → assume yes */
    return ns_summand_numeric_at(c, lo + 0.5) || ns_summand_numeric_at(c, lo + 0.3);
}

/* |summand| at a real machine point through the interpreter, or false; *im
 * says whether the value was complex there. */
static bool ns_summand_abs_at(NsCtx* c, double x, double* out, bool* im) {
    Expr* num = ns_eval_probe_at(c, expr_new_real(x));
    if (!num) return false;
    double _Complex v;
    bool ok = ns_to_complex(num, &v) && isfinite(creal(v)) && isfinite(cimag(v));
    expr_free(num);
    if (ok) { *out = cabs(v); *im = cimag(v) != 0.0; }
    return ok;
}

/* Equal magnitudes: exactly, for two real values; to rounding when either is
 * complex (the phase e^(i Pi x) of (-1)^x is computed, not exact). */
static bool ns_same_abs(double v, double w, bool cplx) {
    if (!cplx) return v == w;
    return fabs(v - w) <= 64.0 * DBL_EPSILON * fmax(fabs(v), fabs(w));
}

/* Is the summand a step function of the index — t(Round[n]), t(Floor[n]),
 * anything constant on a neighbourhood of each integer — rather than a smooth
 * function that merely has values off the integers?  Such a summand passes the
 * continuity probe (it is numeric at n + 1/2), but its continuous extension is
 * a staircase: Euler–Maclaurin's contour derivatives and tail integral see the
 * jumps, not the series, and returned 3.32572 for Sum 1/(n IntegerLength[n]^2)
 * (true value 4.32597) with a confident error.  The test is exact equality of
 * the value at k with the values at k + 1/4 and k + 2/5 (or on the left side),
 * at three integers, with the summand not constant: no smooth function does
 * that.  The summand is then treated as integer-only.  Magnitudes are
 * compared, so a sign (-1)^n -- whose continuation e^(i Pi x) has modulus 1 --
 * does not hide the staircase under it: (-1)^n/IntegerLength[n] went to the
 * alternating-series accelerator as a smooth alternating series, which
 * summed the staircase of magnitudes to -0.75 (the sum is -1). */
static bool ns_summand_is_step(NsCtx* c) {
    double lo, di;
    if (!ns_to_double_real(c->imin, &lo) || !ns_to_double_real(c->di, &di) || di != 1.0)
        return false;
    /* Spread over several octaves, so that a staircase whose first step is
     * long (Floor[Log[2, n]] from n = 2: 2 on 4 <= n < 8) is seen to vary. */
    static const double ks[5] = { 2.0, 3.0, 5.0, 11.0, 23.0 };
    double first = 0.0;
    bool varies = false;
    for (int i = 0; i < 5; i++) {
        double k = lo + ks[i], v0, v1, v2;
        bool c0, c1, c2;
        if (!ns_summand_abs_at(c, k, &v0, &c0)) return false;
        if (i == 0) first = v0; else if (!ns_same_abs(v0, first, true)) varies = true;
        bool right = ns_summand_abs_at(c, k + 0.25, &v1, &c1) && ns_same_abs(v1, v0, c0 || c1)
                  && ns_summand_abs_at(c, k + 0.4, &v2, &c2) && ns_same_abs(v2, v0, c0 || c2);
        bool left = !right
                  && ns_summand_abs_at(c, k - 0.25, &v1, &c1) && ns_same_abs(v1, v0, c0 || c1)
                  && ns_summand_abs_at(c, k - 0.4, &v2, &c2) && ns_same_abs(v2, v0, c0 || c2);
        if (!right && !left) return false;
    }
    return varies;
}

/* Plateaus in the head: at least half of the consecutive pairs of terms have
 * exactly equal magnitudes.  No smooth law repeats a value, so an
 * integer-only summand that does is a staircase (IntegerLength[n],
 * Floor[Log[2, n]], DigitCount-type heads, which have no value off the
 * integers for ns_summand_is_step to probe), possibly under a sign. */
static bool ns_head_plateaus(const NsProbe* pr) {
    if (!pr->ok || pr->n < 8) return false;
    int eq = 0;
    for (int k = 1; k < pr->n; k++)
        if (cabs(pr->t[k]) == cabs(pr->t[k - 1])) eq++;
    return 2 * eq >= pr->n - 1;
}

/* Sample the first few terms at machine precision (used to classify the sum). */
static NsProbe ns_probe(NsCtx* c, long count) {
    NsProbe pr; pr.n = 0; pr.ok = true;
    for (int k = 0; k < NS_PROBE_MAX; k++) {
        if (count >= 0 && k >= count) break;
        double _Complex t;
        if (!ns_term_machine(c, k, &t)) { pr.ok = false; break; }
        pr.t[pr.n++] = t;
    }
    return pr;
}

/* Is a term of magnitude `mag` at the k-th index x indistinguishable from 0?
 * Rounding the index alone perturbs a machine summand by about
 * eps |x| |f'(x)|, so a term below a small multiple of that is noise however
 * fast that bound grows (Sin[Pi k] ~ k eps, a summand that is exactly 0 at the
 * integers).  f' is the central difference over x +- 1/4, which needs the
 * summand off the integers; when it has no value there nothing is noise. */
static bool ns_term_is_noise(NsCtx* c, long k, double mag) {
    double lo, di;
    if (!ns_to_double_real(c->imin, &lo) || !ns_to_double_real(c->di, &di)) return false;
    double x = lo + (double)k * di;
    double _Complex vp, vm;
    Expr* np = ns_eval_probe_at(c, expr_new_real(x + 0.25));
    Expr* nm = ns_eval_probe_at(c, expr_new_real(x - 0.25));
    bool ok = np && nm && ns_to_complex(np, &vp) && ns_to_complex(nm, &vm) &&
              isfinite(cabs(vp)) && isfinite(cabs(vm));
    expr_free(np); expr_free(nm);
    if (!ok) return false;
    double deriv = 2.0 * cabs(vp - vm);              /* |f(x+h) - f(x-h)| / (2h) */
    double scale = fmax(cabs(vp), cabs(vm));
    double noise = 64.0 * DBL_EPSILON * (fabs(x) * deriv + scale);
    return mag <= noise;
}

/* ------------------------------------------------------------------ *
 *  Staircase atoms                                                    *
 * ------------------------------------------------------------------ *
 *
 * A staircase atom of the index n is Floor[g], Ceiling[g], IntegerPart[g] or
 * Round[g] of a function g of n that is not itself integer-valued at the
 * integers (Floor[Sqrt[n]], Floor[n/3], Floor[Log[n]]; not Floor[2 n + 1]).
 * A summand holding one is a function of n that jumps wherever the atom does,
 * even when it varies between the jumps (1/(n Floor[Sqrt[n]]), where
 * ns_summand_is_step sees no plateau): Euler–Maclaurin integrates across the
 * jumps and the alternating-series accelerator reads the kinks as its moment
 * law -- (-1)^n/(n Floor[Sqrt[n]]) was -0.756069, silently, for -0.755447.
 * Such a summand is integer-only, and the integer-series engine sums it block
 * by block between the atom's breakpoints (ns_staircase_setup). */

/* Copy of e with every occurrence of the symbol var replaced by v. */
static Expr* ns_subst_sym(const Expr* e, const char* var, const Expr* v) {
    if (e->type == EXPR_SYMBOL && e->data.symbol.name == var) return expr_copy((Expr*)v);
    if (e->type != EXPR_FUNCTION) return expr_copy((Expr*)e);
    size_t n = e->data.function.arg_count;
    Expr** a = malloc(sizeof(Expr*) * (n ? n : 1));
    for (size_t i = 0; i < n; i++) a[i] = ns_subst_sym(e->data.function.args[i], var, v);
    Expr* out = expr_new_function(ns_subst_sym(e->data.function.head, var, v), a, n);
    free(a);
    return out;
}

#ifdef USE_MPFR   /* only the MPFR path below calls it */
/* Copy of e with every subexpression equal to atom replaced by v. */
static Expr* ns_subst_atom(const Expr* e, const Expr* atom, const Expr* v) {
    if (expr_eq((Expr*)e, (Expr*)atom)) return expr_copy((Expr*)v);
    if (e->type != EXPR_FUNCTION) return expr_copy((Expr*)e);
    size_t n = e->data.function.arg_count;
    Expr** a = malloc(sizeof(Expr*) * (n ? n : 1));
    for (size_t i = 0; i < n; i++) a[i] = ns_subst_atom(e->data.function.args[i], atom, v);
    Expr* out = expr_new_function(ns_subst_atom(e->data.function.head, atom, v), a, n);
    free(a);
    return out;
}
#endif

/* e (consumed) evaluated with every message muted and invisible to Check[]:
 * the callers are internal probes. */
static Expr* ns_quiet_eval(Expr* e) {
    unsigned long fired = mth_msg_fired_count();
    mth_msg_suppress_push();
    arith_warnings_mute_push();
    Expr* r = eval_and_free(e);
    arith_warnings_mute_pop();
    mth_msg_suppress_pop();
    mth_msg_fired_restore(fired);
    return r;
}

/* e under a CPU-time limit, quietly; NULL on timeout. */
static Expr* ns_quiet_eval_tc(Expr* e, int seconds) {
    const char* failed = intern_symbol("$Failed");
    Expr* r = ns_quiet_eval(expr_new_function(expr_new_symbol(SYM_CPUTimeConstrained),
        (Expr*[]){ e, expr_new_integer(seconds), expr_new_symbol(failed) }, 3));
    if (r && ns_mentions_name(r, failed)) { expr_free(r); r = NULL; }
    return r;
}

static bool ns_is_stair_head(const Expr* e) {
    if (!e || e->type != EXPR_FUNCTION || e->data.function.arg_count != 1 ||
        e->data.function.head->type != EXPR_SYMBOL)
        return false;
    const char* h = e->data.function.head->data.symbol.name;
    return h == SYM_Floor || h == SYM_Ceiling || h == SYM_IntegerPart || h == SYM_Round;
}

/* Is g integer-valued at the integers (at three of them, exactly)?  Then
 * Floor[g] is g there and no staircase. */
static bool ns_integer_valued(const Expr* g, const char* var) {
    static const int64_t pts[3] = { 7, 8, 11 };
    for (int i = 0; i < 3; i++) {
        Expr* v = expr_new_integer(pts[i]);
        Expr* r = ns_quiet_eval(ns_subst_sym(g, var, v));
        expr_free(v);
        bool in = r && expr_is_integer_like(r);
        expr_free(r);
        if (!in) return false;
    }
    return true;
}

/* The distinct staircase atoms of var in e, up to cap of them, into atoms[]
 * (copies; *n counts them, and keeps counting past cap). */
static void ns_stair_collect(const Expr* e, const char* var, Expr** atoms, int* n, int cap) {
    if (!e || e->type != EXPR_FUNCTION) return;
    if (ns_is_stair_head(e) && ns_mentions_name(e->data.function.args[0], var) &&
        !ns_integer_valued(e->data.function.args[0], var)) {
        bool dup = false;
        for (int i = 0; i < *n && i < cap && !dup; i++) dup = expr_eq(atoms[i], (Expr*)e);
        if (!dup) {
            if (*n < cap) atoms[*n] = expr_copy((Expr*)e);
            (*n)++;
        }
    }
    ns_stair_collect(e->data.function.head, var, atoms, n, cap);
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        ns_stair_collect(e->data.function.args[i], var, atoms, n, cap);
}

/* Does the summand hold a staircase atom of its index? */
static bool ns_has_staircase(const NsCtx* c) {
    if (!c->bind || !c->bind->name) return false;
    Expr* atoms[1];
    int n = 0;
    ns_stair_collect(c->body, c->bind->name, atoms, &n, 1);
    if (n > 0) expr_free(atoms[0]);
    return n > 0;
}

/* Build the head probe + far-tail magnitude ladder and derive the divergence
 * and decay-onset signals.  The ladder costs ~20 term evaluations and runs only
 * when verifying convergence or selecting the method automatically. */
static void ns_build_profile(NsCtx* c, long count, NsProfile* p) {
    p->head = ns_probe(c, count);
    p->nl = 0; p->ladder_ok = false; p->rising_far = false; p->settle = -1;
    p->continuous = true;
    p->step = false;
    p->far_dir = 0;
    /* The far-tail ladder samples deep indices.  For a nested numeric summand
     * with a dependent inner bound {k,1,n} that means a large inner computation
     * per sample for no benefit (the settle index is irrelevant there), so skip
     * the ladder for nested summands — but still allow Euler–Maclaurin, which is
     * valid for an independent inner bound {k,1,Infinity} and falls back on its
     * own otherwise. */
    if (ns_body_is_blackbox(c->body)) {
        /* An inner NSum whose range depends on this index ({j, 1, i}) is a
         * function of the integer i only: its value at a non-integer i is
         * not the summand interpolated, so Euler-Maclaurin -- which
         * integrates the summand over the reals -- does not apply (audit
         * NSum#3: NSum[1/(i j)^2, {i, 1, Infinity}, {j, 1, i}] was 1.8622,
         * the sum is 1.89407). */
        const Expr* b = c->body;
        if (b->type == EXPR_FUNCTION && b->data.function.head->type == EXPR_SYMBOL &&
            b->data.function.head->data.symbol.name == SYM_NSum && c->bind && c->bind->name) {
            for (size_t i = 1; i < b->data.function.arg_count; i++) {
                const Expr* sp = b->data.function.args[i];
                if (sp->type != EXPR_FUNCTION || sp->data.function.head->type != EXPR_SYMBOL ||
                    sp->data.function.head->data.symbol.name != SYM_List) continue;
                for (size_t k = 1; k < sp->data.function.arg_count; k++)
                    if (ns_mentions_name(sp->data.function.args[k], c->bind->name))
                        p->continuous = false;
            }
        }
        return;
    }
    /* Continuity: does the summand extend off the integers?  Set before the
     * monotone early-out below, because the integer-only cases we must keep away
     * from Euler–Maclaurin (1/Prime[n], …) are exactly the monotone-decreasing
     * ones that would otherwise take it. */
    p->continuous = ns_summand_is_continuous(c);
    if (p->continuous && ns_summand_is_step(c)) p->continuous = false, p->step = true;
    else if (p->continuous && ns_has_staircase(c)) p->continuous = false, p->step = true;
    else if (!p->continuous && ns_head_plateaus(&p->head)) p->step = true;
    /* If the head probe already shows a monotone-decreasing tail the summand has
     * settled (no late peak, not divergent), so skip the far-tail ladder — this
     * avoids ~16 extra summand evaluations per profile on the common case (and,
     * via the shared evaluator's per-call allocations, keeps memory churn down).
     * A peaked/rising head (e.g. 1/(1+(k-20)^2), or a divergent 2^k) is NOT
     * monotone here, so the ladder still runs for the cases that need it. */
    {
        const NsProbe* h = &p->head;
        int from = h->n / 2;
        bool mono = (h->n - from >= 3);
        for (int kk = from + 1; mono && kk < h->n; kk++)
            if (cabs(h->t[kk]) > cabs(h->t[kk - 1]) * 1.0000001) mono = false;
        if (mono) return;
    }
    p->ladder_ok = true;
    long k = 4;
    /* The sign of the far terms: every ladder sample and the second half of
     * the head probe real and of one sign.  The ladder alone (k = 4, 8, 16,
     * ...: all even) cannot see a (-1)^k; the consecutive head terms can. */
    int dir = 0;
    bool one_sign = p->head.ok && p->head.n >= 4;
    for (int i = p->head.n / 2; one_sign && i < p->head.n; i++) {
        double re = creal(p->head.t[i]), im = cimag(p->head.t[i]);
        int sg = re > 0 ? 1 : re < 0 ? -1 : 0;
        if (sg == 0 || fabs(im) > 1e-9 * fabs(re) || (dir != 0 && sg != dir)) one_sign = false;
        else dir = sg;
    }
    for (int j = 0; j < NS_LADDER_MAX; j++, k *= 2) {
        if (count >= 0 && k >= count) break;
        double _Complex t;
        if (!ns_term_machine(c, k, &t)) { p->ladder_ok = false; break; }
        p->lidx[p->nl] = k; p->lmag[p->nl] = cabs(t); p->nl++;
        double re = creal(t), im = cimag(t);
        int sg = re > 0 ? 1 : re < 0 ? -1 : 0;
        if (sg == 0 || fabs(im) > 1e-9 * fabs(re) || (dir != 0 && sg != dir)) one_sign = false;
        else dir = sg;
    }
    p->far_dir = one_sign && p->ladder_ok ? dir : 0;
    if (p->nl >= 3) {
        double a = p->lmag[p->nl - 3], b = p->lmag[p->nl - 2], cc = p->lmag[p->nl - 1];
        p->rising_far = (cc > 1.1 * b) && (b >= a);   /* sustained far-tail growth */
        if (p->rising_far && ns_term_is_noise(c, p->lidx[p->nl - 1], cc))
            p->rising_far = false;                    /* rounding, not growth */
        int peak = 0;
        for (int j = 1; j < p->nl; j++) if (p->lmag[j] > p->lmag[peak]) peak = j;
        if (peak < p->nl - 1) p->settle = p->lidx[peak + 1];   /* turned over -> known */
    }
}

/* Strictly real-and-sign-alternating terms? */
static bool ns_is_alternating(const NsProbe* pr) {
    if (pr->n < 4) return false;
    for (int k = 0; k < pr->n; k++) {
        double re = creal(pr->t[k]), im = cimag(pr->t[k]);
        if (fabs(im) > 1e-9 * (fabs(re) + 1e-300)) return false;
        if (re == 0.0) return false;
    }
    /* Compare the signs, not the sign of the product: on a fast-decaying
     * series the product of two adjacent terms underflows (1e-227 * 1e-240
     * is -0.0, which tests >= 0), so an alternating series of exponentially
     * small terms was taken for a non-alternating one. */
    for (int k = 1; k < pr->n; k++)
        if (signbit(creal(pr->t[k])) == signbit(creal(pr->t[k - 1]))) return false;
    return true;
}

/* |term| non-increasing from index `from`? */
static bool ns_mag_decreasing(const NsProbe* pr, int from) {
    for (int k = from + 1; k < pr->n; k++)
        if (cabs(pr->t[k]) > cabs(pr->t[k - 1]) * 1.0000001) return false;
    return pr->n - from >= 3;
}

/* Clear divergence: the term magnitude is still growing far into the tail
 * (sampled on the geometric ladder).  Peaked-then-decaying and harmonic-like
 * sums turn over / decay and are NOT flagged — preserving NSum's deliberate
 * blindness to ratios → 1, while no longer mistaking a late peak for growth. */
static bool ns_diverges(const NsProfile* p) {
    return p->rising_far;
}

/* Resolve Automatic to a concrete method from the profile. */
static const char* ns_choose_method(const NsProfile* p) {
    const NsProbe* pr = &p->head;
    /* Strictly sign-alternating with magnitude monotone from the start ->
     * Cohen–Villegas–Zagier.  (A peaked alternating series like (-5)^i/i! is
     * NOT in this class: CVZ assumes |a_k| decreasing from k=0, so peaked or
     * sawtooth-magnitude alternating series fall through to Euler–Maclaurin /
     * Wynn instead.) */
    if (ns_is_alternating(pr) && ns_mag_decreasing(pr, 0)) return SYM_AlternatingSigns;
    if (!pr->ok || pr->n < 4) return SYM_WynnEpsilon;
    /* Euler–Maclaurin needs a summand that extends off the integers (it samples a
     * continuous tail integral and a complex derivative contour).  For an
     * integer-only summand — 1/Prime[n] and friends — that model does not exist,
     * so the only valid route is partial-sum extrapolation. */
    if (p->continuous) {
        /* far tail located a peak then decays -> Euler–Maclaurin with adaptive base */
        if (p->ladder_ok && !p->rising_far && p->nl >= 2
            && p->lmag[p->nl - 1] < p->lmag[p->nl - 2])
            return SYM_EulerMaclaurin;
        if (ns_mag_decreasing(pr, pr->n / 2)) return SYM_EulerMaclaurin;   /* head tail monotone */
    }
    return SYM_WynnEpsilon;
}

/* ------------------------------------------------------------------ *
 *  Single-variable driver                                             *
 * ------------------------------------------------------------------ */

/* Direct machine/MPFR sum dispatch over `count` terms. */
static Expr* ns_direct(NsCtx* c, long count, const NsOpts* o) {
    if (count < 0) count = 0;
#ifdef USE_MPFR
    return o->prec_mpfr ? ns_direct_mpfr(c, count, o->bits) : ns_direct_machine(c, count);
#else
    return ns_direct_machine(c, count);
#endif
}

static double ns_expr_mag(const Expr* e);

/* Partial-sum extrapolation for a summand defined only at the integers
 * (DivisorSigma[0, n]/n^2, 1/Prime[n]^2, ...).  Such a summand is not a smooth
 * function of n, so its partial sums carry an irregular, arithmetic remainder
 * (d(n) jumps between 2 and ~n^eps): Wynn's epsilon algorithm has no model for
 * it, and the last-step difference it reports as its error describes the
 * transform's own convergence, not the distance to the sum.  On
 * Sum[DivisorSigma[0, n]/n^2] it reported 1.2e-7 for an answer 0.064 off.
 * The extrapolation is therefore run from two head lengths, N and 2N; both are
 * estimates of the same sum, so their difference bounds the error of the
 * better one honestly, and that (not the step) is what the accuracy-goal test
 * sees.  A summand with a genuine closed form never reaches here (see
 * ns_dirichlet); one that does gets the best value and a truthful warning. */
static Expr* ns_wynn_nonsmooth(NsCtx* c, const NsOpts* o, double* err_out) {
    double e1 = INFINITY, e2 = INFINITY;
#ifdef USE_MPFR
    Expr* w1 = o->prec_mpfr ? ns_wynn_mpfr(c, -1, o, &e1) : ns_wynn_machine(c, -1, o, &e1);
#else
    Expr* w1 = ns_wynn_machine(c, -1, o, &e1);
#endif
    if (!w1) return NULL;
    NsOpts o2 = *o;
    o2.nsum_terms = 2 * (o->nsum_terms > 0 ? o->nsum_terms : 1);
    g_ns_quiet++;                      /* the first estimate stands if this fails */
#ifdef USE_MPFR
    Expr* w2 = o->prec_mpfr ? ns_wynn_mpfr(c, -1, &o2, &e2) : ns_wynn_machine(c, -1, &o2, &e2);
#else
    Expr* w2 = ns_wynn_machine(c, -1, &o2, &e2);
#endif
    g_ns_quiet--;
    Expr* out;
    double err;
    if (w2) {
        Expr* d = eval_and_free(ns_mk2("Plus", expr_copy(w2),
                                       ns_mk2("Times", expr_new_integer(-1), expr_copy(w1))));
        double dm = ns_expr_mag(d);
        expr_free(d);
        err = (e2 > dm) ? e2 : dm;
        out = w2;
        expr_free(w1);
    } else {
        out = w1;
        err = e1;
    }
    if (err_out) { *err_out = err; return out; }
    if (ns_goal_active(o)) {
        double tol = nc_combined_tol(o->acc_goal, o->prec_goal, ns_expr_mag(out),
                                     ns_wp_digits(o));
        if (err > tol) nc_warn_goal(ns_head(), err, tol);
    }
    return out;
}

#ifdef USE_MPFR
/* The summand at an exact integer index, for the integer-series engine
 * (nsum_blocks.c).  `ctx` is a copy of the caller's context at the engine's
 * MPFR precision, interpreter only (the indices run far past a double). */
typedef struct { NsCtx ctx; } NsIntSeq;

static bool ns_intseq_term(void* ud, const mpz_t n, mpfr_t out) {
    NsIntSeq* s = (NsIntSeq*)ud;
    int64_t nv;
    Expr* v = expr_mpz_get_int64(n, &nv) ? expr_new_integer(nv)
                                         : expr_new_bigint_from_mpz(n);
    Expr* num = ns_eval_expr_at(&s->ctx, s->ctx.body, v);
    if (!num) return false;
    mpfr_t im;
    mpfr_init2(im, mpfr_get_prec(out));
    bool inexact;
    bool ok = get_approx_mpfr(num, out, im, &inexact) && mpfr_zero_p(im)
              && mpfr_number_p(out);
    mpfr_clear(im);
    expr_free(num);
    return ok;
}

static bool ns_ar_head(const Expr* e);
static bool ns_ar_mentions(const Expr* e, const char* var);

/* The breakpoints of a staircase summand, for the integer-series engine
 * (nsum_blocks.h NsbBreaks).  The summand is f(n, s(n)) with s = H[g] one
 * staircase atom (H = Floor, Ceiling, IntegerPart, Round) of an increasing g,
 * and f smooth in n; block k is the level set s = k, and its first index
 *     start(k) = min{n : s(n) >= k}
 * is read off g's inverse: Ceiling[g^-1(k)] for Floor and IntegerPart,
 * Floor[g^-1(k - 1)] + 1 for Ceiling, Ceiling[g^-1(k - 1/2)] for Round (the
 * inverse from Solve, checked numerically, its value rounded exactly).  The
 * candidate is then CORRECTED by evaluating the atom itself, exactly, at the
 * integers next to it, so every breakpoint the engine uses satisfies
 * s(start - 1) < k <= s(start) whatever the inverse's branch or rounding:
 * squares for Floor[Sqrt[n]], cubes for Floor[n^(1/3)], Ceiling[E^k] for
 * Floor[Log[n]], 3 k for Floor[n/3]. */
#define NS_STAIR_CACHE 8
typedef struct {
    NsCtx*      c;               /* the summand's context: its bind is the index */
    Expr*       atom;            /* the staircase atom (owned)                    */
    const char* head;
    Expr*       inv;             /* g^-1 in the symbol K (owned)                 */
    const char* K;
    mpz_t       lo;              /* the first index: the atom is not asked below */
    mpz_t       ck[NS_STAIR_CACHE], cv[NS_STAIR_CACHE];
    bool        cu[NS_STAIR_CACHE];
    int         cnext;
} NsStair;

static Expr* ns_mpz_expr(const mpz_t z) {
    int64_t v;
    return expr_mpz_get_int64(z, &v) ? expr_new_integer(v) : expr_new_bigint_from_mpz(z);
}

/* s(n), exactly; false unless it is an integer. */
static bool ns_stair_atom_at(NsStair* st, const mpz_t n, mpz_t out) {
    ns_bind_set(st->c->bind, ns_mpz_expr(n));
    eval_clock_bump();
    Expr* r = ns_quiet_eval(expr_copy(st->atom));
    bool ok = r && expr_is_integer_like(r);
    if (ok) expr_to_mpz(r, out);
    expr_free(r);
    return ok;
}

static bool ns_stair_index(void* ud, const mpz_t n, mpz_t out) {
    return ns_stair_atom_at((NsStair*)ud, n, out);
}

static bool ns_stair_start(void* ud, const mpz_t k, mpz_t out) {
    NsStair* st = (NsStair*)ud;
    for (int i = 0; i < NS_STAIR_CACHE; i++)
        if (st->cu[i] && mpz_cmp(st->ck[i], k) == 0) { mpz_set(out, st->cv[i]); return true; }
    /* the candidate from the inverse */
    Expr* kk = ns_mpz_expr(k);
    Expr* arg = st->head == SYM_Ceiling ? ns_mk2("Plus", kk, expr_new_integer(-1))
              : st->head == SYM_Round
                  ? ns_mk2("Plus", kk, ns_mk2("Rational", expr_new_integer(-1), expr_new_integer(2)))
                  : kk;
    arg = eval_and_free(arg);
    Expr* x = ns_subst_sym(st->inv, st->K, arg);
    expr_free(arg);
    Expr* cand = st->head == SYM_Ceiling
               ? ns_mk2("Plus", ns_mk1("Floor", x), expr_new_integer(1))
               : ns_mk1("Ceiling", x);
    cand = ns_quiet_eval(cand);
    bool ok = cand && expr_is_integer_like(cand);
    if (ok) expr_to_mpz(cand, out);
    expr_free(cand);
    if (!ok) return false;
    /* exact correction: s(out - 1) < k <= s(out) */
    mpz_t t, v;
    mpz_inits(t, v, (mpz_ptr)0);
    int steps = 0;
    for (; ok && steps < 4; steps++) {
        mpz_sub_ui(t, out, 1);
        if (mpz_cmp(t, st->lo) < 0) break;
        if (!ns_stair_atom_at(st, t, v)) { ok = false; break; }
        if (mpz_cmp(v, k) < 0) break;
        mpz_set(out, t);
    }
    if (steps == 4) ok = false;
    for (steps = 0; ok && steps < 4; steps++) {
        if (!ns_stair_atom_at(st, out, v)) { ok = false; break; }
        if (mpz_cmp(v, k) >= 0) break;
        mpz_add_ui(out, out, 1);
    }
    if (steps == 4) ok = false;
    mpz_clears(t, v, (mpz_ptr)0);
    if (ok) {
        int i = st->cnext;
        st->cnext = (st->cnext + 1) % NS_STAIR_CACHE;
        mpz_set(st->ck[i], k);
        mpz_set(st->cv[i], out);
        st->cu[i] = true;
    }
    return ok;
}

static void ns_stair_clear(NsStair* st) {
    expr_free(st->atom);
    expr_free(st->inv);
    mpz_clear(st->lo);
    for (int i = 0; i < NS_STAIR_CACHE; i++) { mpz_clear(st->ck[i]); mpz_clear(st->cv[i]); }
}

/* Does e hold a head of var that is not smooth off the integers (a sawtooth,
 * a digit or arithmetic function), so that f(n, k) is not smooth in n? */
static bool ns_rough_head_of(const Expr* e, const char* var) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    if (e->data.function.head->type == EXPR_SYMBOL && ns_mentions_name(e, var)) {
        const char* h = e->data.function.head->data.symbol.name;
        if (h == SYM_Mod || h == SYM_Quotient || h == SYM_FractionalPart || h == SYM_DigitCount
            || h == SYM_IntegerLength || h == SYM_BitLength || ns_is_stair_head(e) || ns_ar_head(e))
            return true;
    }
    if (ns_rough_head_of(e->data.function.head, var)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (ns_rough_head_of(e->data.function.args[i], var)) return true;
    return false;
}

/* Set up the breakpoints of a summand with exactly one staircase atom of an
 * increasing argument whose inverse Solve finds; false (nothing to clear)
 * otherwise. */
static bool ns_staircase_setup(NsCtx* c, NsStair* st, bool* jitter) {
    if (!c->bind || !c->bind->name || !expr_is_integer_like(c->imin)) return false;
    const char* var = c->bind->name;
    Expr* atoms[2] = { NULL, NULL };
    int na = 0;
    ns_stair_collect(c->body, var, atoms, &na, 2);
    if (na != 1) {
        for (int i = 0; i < na && i < 2; i++) expr_free(atoms[i]);
        return false;
    }
    Expr* atom = atoms[0];
    Expr* g = atom->data.function.args[0];
    /* f(n, k): the atom frozen to a constant must leave a smooth summand */
    const char* ksym = intern_symbol("NSum`Private`stairK$");
    {
        Expr* kv = expr_new_symbol(ksym);
        Expr* f = ns_subst_atom(c->body, atom, kv);
        bool rough = ns_rough_head_of(f, var) || ns_ar_mentions(f, var);
        expr_free(f);
        expr_free(kv);
        if (rough || ns_rough_head_of(g, var)) { expr_free(atom); return false; }
    }
    ns_bind_clear_temp(symtab_get_def(var));             /* the index symbolic */
    eval_clock_bump();
    bool ok = false;
    Expr* inv = NULL;
    /* g increasing on the range: Simplify[D[g, n] > 0, n >= imin] is True */
    Expr* dpos = ns_quiet_eval_tc(ns_mk2("Simplify",
        ns_mk2("Greater", ns_mk2("D", expr_copy(g), expr_new_symbol(var)), expr_new_integer(0)),
        ns_mk2("GreaterEqual", expr_new_symbol(var), expr_copy(c->imin))), 2);
    bool incr = dpos && dpos->type == EXPR_SYMBOL && dpos->data.symbol.name == SYM_True;
    expr_free(dpos);
    Expr* sol = incr ? ns_quiet_eval_tc(ns_mk2("Solve",
        ns_mk2("Equal", expr_copy(g), expr_new_symbol(ksym)), expr_new_symbol(var)), 2) : NULL;
    if (sol && sol->type == EXPR_FUNCTION && sol->data.function.head->type == EXPR_SYMBOL &&
        sol->data.function.head->data.symbol.name == SYM_List) {
        for (size_t i = 0; i < sol->data.function.arg_count && !ok; i++) {
            Expr* r = sol->data.function.args[i];
            if (r->type == EXPR_FUNCTION && r->data.function.arg_count == 1)
                r = r->data.function.args[0];                     /* {n -> s} */
            if (r->type != EXPR_FUNCTION || r->data.function.arg_count != 2 ||
                r->data.function.head->type != EXPR_SYMBOL ||
                r->data.function.head->data.symbol.name != SYM_Rule)
                continue;
            Expr* s = r->data.function.args[1];
            if (s->type == EXPR_FUNCTION && s->data.function.head->type == EXPR_SYMBOL &&
                s->data.function.head->data.symbol.name == SYM_ConditionalExpression &&
                s->data.function.arg_count >= 1)
                s = s->data.function.args[0];
            if (ns_mentions_name(s, var)) continue;
            /* the inverse checked at K = 50: a real point where g is 50 */
            Expr* k50 = expr_new_integer(50);
            Expr* xs = ns_quiet_eval(ns_mk1("N", ns_subst_sym(s, ksym, k50)));
            double xd = 0.0, gd = 0.0;
            bool good = xs && ns_to_double_real(xs, &xd);
            if (good) {
                Expr* gx = ns_quiet_eval(ns_mk1("N", ns_subst_sym(g, var, xs)));
                good = gx && ns_to_double_real(gx, &gd) && fabs(gd - 50.0) < 1e-8 * 50.0;
                expr_free(gx);
            }
            expr_free(xs);
            expr_free(k50);
            if (good) { inv = expr_copy(s); ok = true; }
        }
    }
    expr_free(sol);
    if (!ok) { expr_free(atom); return false; }
    /* exact breakpoints (no rounding transient) when the inverse is an
     * integer at the integers: k^2, k^3, 3 k */
    *jitter = false;
    for (int64_t k = 2; k <= 9 && !*jitter; k++) {
        Expr* kv = expr_new_integer(k);
        Expr* v = ns_quiet_eval(ns_subst_sym(inv, ksym, kv));
        if (!v || !expr_is_integer_like(v)) *jitter = true;
        expr_free(v);
        expr_free(kv);
    }
    st->c = c;
    st->atom = atom;
    st->head = atom->data.function.head->data.symbol.name;
    st->inv = inv;
    st->K = ksym;
    mpz_init(st->lo);
    expr_to_mpz(c->imin, st->lo);
    for (int i = 0; i < NS_STAIR_CACHE; i++) { mpz_init(st->ck[i]); mpz_init(st->cv[i]); st->cu[i] = false; }
    st->cnext = 0;
    return true;
}
#endif

/* Sum an integer-only summand (no smooth extension off the integers: 1/Prime[n]
 * or a step function t(Round[n])) from its integer samples.  The integer-series
 * engine (nsum_blocks.c) handles a head that follows one smooth law (Levin u)
 * or is smooth on geometric blocks b^(k-1) <= n < b^k (digit/bit-length
 * summands, summed block by block); anything rougher it declines and the
 * two-length Wynn estimate (ns_wynn_nonsmooth) stands.  When both run, the one
 * with the smaller honest error is returned, with NSum::accgl if it still
 * misses the goal.  Before this route, Sum 1/(n IntegerLength[n]^2) came back
 * as 3.32572 (true 4.32597) and 1/Round[n]^2 as 1.62533 (Pi^2/6 = 1.64493). */
static bool ns_arith_tail_estimate(NsCtx* c, double _Complex* est, double* delta);
static double ns_arith_tail_spread(Expr* value, double _Complex est, double delta);

static Expr* ns_integer_only(NsCtx* c, const NsOpts* o, bool step, bool* declined) {
    *declined = false;
    Expr* ob = NULL;
    double eb = INFINITY;
    int levels = 0;
    /* an arithmetic summand's tail model checks every estimate below */
    double _Complex t_est = 0;
    double t_delta = 0.0;
    bool t_model = ns_arith_tail_estimate(c, &t_est, &t_delta);
#ifdef USE_MPFR
    double di;
    if (c->imin->type == EXPR_INTEGER && c->imin->data.integer >= 1
        && ns_to_double_real(c->di, &di) && di == 1.0) {
        NsIntSeq s;
        s.ctx = *c;
        s.ctx.ac = NULL; s.ctx.ac_prec = NULL; s.ctx.ac_prec_z = NULL;
        NsbParams prm;
        prm.target_bits = o->prec_mpfr ? (o->target_bits > 0 ? o->target_bits : o->bits) : 53;
        prm.work_bits = o->prec_mpfr ? o->bits : 160;
        prm.budget_s = o->prec_mpfr ? 8.0 : 3.0;
        s.ctx.spec.mode = NUMERIC_MODE_MPFR;
        s.ctx.spec.bits = prm.work_bits;
        mpz_t n0;
        mth_mpz_init_set_i64(n0, c->imin->data.integer);
        mpfr_t v, zero;
        mpfr_init2(v, (mpfr_prec_t)prm.work_bits);
        mpfr_init2(zero, (mpfr_prec_t)prm.work_bits);
        mpfr_set_ui(zero, 0, MPFR_RNDN);
        double e = INFINITY;
        prm.breaks = NULL;
        bool got = nsb_sum(ns_intseq_term, &s, n0, &prm, v, &e, &levels)
                && (isfinite(e) || levels > 0);
        /* No geometric structure: a staircase atom's own breakpoints. */
        NsStair st;
        bool jitter = false;
        if (!got && step && ns_staircase_setup(&s.ctx, &st, &jitter)) {
            NsbBreaks brk;
            brk.start = ns_stair_start;
            brk.index = ns_stair_index;
            brk.ud = &st;
            brk.jitter = jitter;
            prm.breaks = &brk;
            e = INFINITY;
            levels = 0;
            got = nsb_sum(ns_intseq_term, &s, n0, &prm, v, &e, &levels)
               && (isfinite(e) || levels > 0);
            prm.breaks = NULL;
            ns_stair_clear(&st);
        }
        if (got) {
            ob = o->prec_mpfr ? ns_from_complex_mpfr(v, zero)
                              : expr_new_real(mpfr_get_d(v, MPFR_RNDN));
            /* A block series whose remainder the reachable terms cannot bound
             * (it decays like 1/k or slower that far out): the value stands,
             * claiming no digits. */
            eb = isfinite(e) ? e : ns_expr_mag(ob);
            if (t_model) eb = fmax(eb, ns_arith_tail_spread(ob, t_est, t_delta));
        }
        mpfr_clears(v, zero, (mpfr_ptr)0);
        mpz_clear(n0);
    }
#endif
    double tol = 0.0;
    if (ob) {
        tol = nc_combined_tol(o->acc_goal, o->prec_goal, ns_expr_mag(ob), ns_wp_digits(o));
        if (!ns_goal_active(o) || eb <= tol) return ob;
        /* A verified block structure is exactly what Wynn has no model for: its
         * estimate (and its error) would be a guess against a measurement. */
        if (levels > 0) {
            nc_warn_goal(ns_head(), eb, tol);
            return ob;
        }
    }
    /* A staircase the engine could not follow (its steps are not on geometric
     * blocks b^(k-1) + c <= n < b^k + c, or it vanishes between steps) has no
     * partial-sum model either: Wynn reads the plateaus of its partial sums as
     * convergence (the paired -1/IntegerLength[2m - 1] + 1/IntegerLength[2m],
     * zero but at m = 5 10^(d-1), came back -0.666667 for -1).  Declined --
     * unless the arithmetic tail model (PrimePi[k]: a staircase too) gives the
     * estimate an independent check. */
    if (!ob && step && !t_model) {
        ns_warn("conv", "the summand is a step function of the index whose steps do not "
                "follow a geometric block structure, so its sum cannot be extrapolated");
        *declined = true;
        return NULL;
    }
    /* The Wynn estimate: the only one when the engine declined, otherwise a
     * second opinion that wins only with a smaller error. */
    double ew = INFINITY;
    if (ob) g_ns_quiet++;
    Expr* ow = ns_wynn_nonsmooth(c, o, &ew);
    if (ob) g_ns_quiet--;
    if (ow && t_model) ew = fmax(ew, ns_arith_tail_spread(ow, t_est, t_delta));
    Expr* out;
    double err;
    if (ow && (!ob || ew < eb)) { out = ow; err = ew; expr_free(ob); }
    else if (ob)                { out = ob; err = eb; expr_free(ow); }
    else return NULL;
    if (ns_goal_active(o)) {
        tol = nc_combined_tol(o->acc_goal, o->prec_goal, ns_expr_mag(out), ns_wp_digits(o));
        if (err > tol) nc_warn_goal(ns_head(), err, tol);
    }
    return out;
}

/* The result of a divergent sum.  NSum: NSum::div and ComplexInfinity, for
 * any direction.  NProduct's log-sum (Exp[NSum[Log[f]]]): the direction is the
 * product's limit -- a log-sum tending to -Infinity is a product tending to 0
 * (returned as -Infinity, silently, for NProduct to exponentiate), to
 * +Infinity a product without a finite limit (NProduct::div, ComplexInfinity);
 * a divergence of unknown direction (oscillating, or not read) has no answer
 * at all: NProduct::div and NULL, the call stays unevaluated. */
static Expr* ns_divergent(int dir) {
    if (!g_ns_as_nprod) {
        ns_warn("div", "the sum does not appear to converge");
        return expr_new_symbol(SYM_ComplexInfinity);
    }
    if (dir < 0)
        return expr_new_function(expr_new_symbol(SYM_DirectedInfinity),
                                 (Expr*[]){ expr_new_integer(-1) }, 1);
    ns_warn("div", "the product does not converge");
    return dir > 0 ? expr_new_symbol(SYM_ComplexInfinity) : NULL;
}

/* Sum the infinite series Σ_{k≥0} f(imin + k·di) by method dispatch.  When
 * `do_verify`, a clearly divergent series returns the ComplexInfinity symbol. */
static Expr* ns_sum_infinite(NsCtx* c, const char* var, NsOpts* o, bool do_verify) {
    const char* method = o->method;
    bool is_auto = (o->method == SYM_Automatic);
    bool continuous = true, step = false;
    long settle = -1;
    if (do_verify || method == SYM_Automatic) {
        NsProfile prof;
        ns_build_profile(c, -1, &prof);
        if (do_verify && (ns_diverges(&prof) || o->div_known))
            /* the far terms' sign stands for the direction only where the
             * profile itself sees them growing */
            return ns_divergent(ns_diverges(&prof) ? prof.far_dir : 0);
        if (method == SYM_Automatic) method = ns_choose_method(&prof);
        settle = prof.settle;
        continuous = prof.continuous;
        step = prof.step;
        /* Cohen–Villegas–Zagier models |a_k| as a moment sequence, a law
         * smooth in k.  An alternating summand with no smooth extension has no
         * such law to check: a staircase ((-1)^n/IntegerLength[n], -0.75 for
         * -1) or a kink at every digit length ((-1)^n/(n IntegerLength[n]),
         * -0.719391 for -0.720273) is not one.  The integer-series engine
         * classifies the terms themselves -- a smooth alternating law (Levin),
         * or blocks summed by Boole's formula -- and otherwise the two-length
         * Wynn estimate carries an honest error. */
        if (is_auto && !continuous && method == SYM_AlternatingSigns) method = SYM_WynnEpsilon;
        /* An integer-only summand cannot use Euler–Maclaurin, so its whole
         * accuracy rests on partial-sum extrapolation.  The prime-indexed tails
         * (1/Prime[n]^s) converge slowly and their partial sums are irregular, so
         * the default 15 head terms leave the extrapolator a large, bumpy tail
         * (P(2) came out 0.4485 vs 0.4522).  Summing more head terms first shrinks
         * that tail; the extra evaluations are cheap and a fast-converging integer
         * summand simply reaches full accuracy sooner.  (A longer extrapolation
         * *sequence* helps only slightly, and only the machine path is short
         * enough to matter — the MPFR sequence length already scales with the
         * bit budget and must not be clamped here.) */
        if (!prof.continuous) {
            if (!o->nsum_terms_user && o->nsum_terms < 100) o->nsum_terms = 100;
            if (!o->prec_mpfr && o->extra_terms < 24) o->extra_terms = 24;
        }
    }

    Expr* out = NULL;
    bool used = false;
    if (method == SYM_AlternatingSigns) {
        int n = ns_cvz_terms(o);
#ifdef USE_MPFR
        out = o->prec_mpfr ? ns_cvz_mpfr(c, n, o->bits) : ns_cvz_machine(c, n);
#else
        out = ns_cvz_machine(c, n);
#endif
        used = (out != NULL);
    } else if (method == SYM_EulerMaclaurin) {
#ifdef USE_MPFR
        out = o->prec_mpfr ? ns_em_mpfr(c, var, o, settle) : ns_em_machine(c, var, o, settle);
#else
        out = ns_em_machine(c, var, o, settle);
#endif
        used = (out != NULL);                           /* else fall back to Wynn */
    } else if (method == SYM_Levin) {
#ifdef USE_MPFR
        out = o->prec_mpfr ? ns_levin_mpfr(c, -1, o) : ns_levin_machine(c, -1, o);
#else
        out = ns_levin_machine(c, -1, o);
#endif
        used = (out != NULL);                           /* else fall back to Wynn */
    }
    if (!used && is_auto && !continuous) {
        bool declined = false;
        out = ns_integer_only(c, o, step, &declined);
        used = (out != NULL);
        if (declined) return NULL;
    }
    if (!used) {
#ifdef USE_MPFR
        out = o->prec_mpfr ? ns_wynn_mpfr(c, -1, o, NULL) : ns_wynn_machine(c, -1, o, NULL);
#else
        out = ns_wynn_machine(c, -1, o, NULL);
#endif
        /* Automatic last resort: when Wynn does not converge, give Levin's
         * u-transform a shot.  Purely additive — an existing Wynn result is
         * never replaced, so previously-converging Automatic sums are
         * unaffected. */
        if (!out && is_auto) {
#ifdef USE_MPFR
            out = o->prec_mpfr ? ns_levin_mpfr(c, -1, o) : ns_levin_machine(c, -1, o);
#else
            out = ns_levin_machine(c, -1, o);
#endif
        }
    }
    return out;
}

/* Does `e` mention the symbol `name` (interned)? */
static bool ns_mentions(const Expr* e, const char* name) {
    if (!e) return false;
    if (e->type == EXPR_SYMBOL) return e->data.symbol.name == name;
    if (e->type != EXPR_FUNCTION) return false;
    if (ns_mentions(e->data.function.head, name)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (ns_mentions(e->data.function.args[i], name)) return true;
    return false;
}

/* Compile the summand for the context's precision: machine (`ac`) or MPFR
 * (`ac_prec`, and with `with_z` the complex-input `ac_prec_z`).  Parameters:
 * the index `var`, then every active outer NSum index the body mentions — the
 * inner summand of NSum[f, {j, ...}, {k, ...}] depends on j, which is fixed
 * for the whole inner sum but is only a symbol at compile time, and without
 * it as a parameter the whole body went to the interpreter (25 ms per inner
 * sum at WorkingPrecision 60 against 5 ms compiled).  A failed compile leaves
 * the program NULL and the interpreter serves every term, as before. */
static void ns_ctx_compile(NsCtx* c, Expr* body, const char* var, const NsOpts* o,
                           bool with_z) {
    c->nouter = 0;
    for (int i = g_ns_nactive - 1; i >= 0 && c->nouter < NS_MAX_OUTER; i--) {
        const char* nm = g_ns_active[i];
        if (nm == var) continue;
        bool dup = false;
        for (int j = 0; j < c->nouter; j++) if (c->outer[j] == nm) dup = true;
        if (dup || !ns_mentions(body, nm) || !ns_outer_value(nm)) continue;
        c->outer[c->nouter++] = nm;
    }
    Expr* syms[1 + NS_MAX_OUTER];
    const Expr* vs[1 + NS_MAX_OUTER];
    syms[0] = expr_new_symbol(var);
    for (int i = 0; i < c->nouter; i++) syms[i + 1] = expr_new_symbol(c->outer[i]);
    size_t nv = (size_t)(1 + c->nouter);
    for (size_t i = 0; i < nv; i++) vs[i] = syms[i];
    if (!o->prec_mpfr) {
        c->ac = autocompile_new(body, vs, nv);
    }
#ifdef USE_MPFR
    else if (o->bits > 0) {
        c->ac_prec = autocompile_new_prec(body, vs, nv, (long)o->bits);
        if (with_z) c->ac_prec_z = autocompile_new_prec_z(body, vs, nv, (long)o->bits);
    }
#endif
    for (size_t i = 0; i < nv; i++) expr_free(syms[i]);
}

/* ------------------------------------------------------------------ *
 *  Finite sums                                                        *
 *                                                                     *
 *  A finite sum has an exact answer, so nothing here extrapolates.    *
 *  (Through v0.6511 a span above ~30 terms whose head terms looked    *
 *  non-increasing was taken as the difference of two infinite tails,  *
 *  Σ_{imin}^∞ − Σ_{imax+di}^∞.  For 1/k both tails diverge, and the   *
 *  extrapolated "values" of the two divergent series cancelled to     *
 *  3.8159 for HarmonicNumber[10^6] = 14.3927; a constant summand also *
 *  counted as non-increasing, and failed with ncvg.)                  *
 *                                                                     *
 *    1. Direct compensated summation while it is affordable: up to    *
 *       NS_FIN_DIRECT_COMPILED terms when the summand compiled, else  *
 *       NS_FIN_DIRECT_INTERP (an interpreted term costs ~1.5 us, a    *
 *       compiled one ~30-70 ns).                                      *
 *    2. Beyond that, at machine precision and for a summand that      *
 *       extends smoothly off the integers, Euler–Maclaurin over the   *
 *       finite range with the boundary corrections at BOTH ends,      *
 *       computed twice over different splits (different head and      *
 *       tail blocks, and an interior window summed directly), and     *
 *       accepted only when the two agree to the tolerance.            *
 *    3. When that check fails, direct summation up to the hard cap    *
 *       (NS_FIN_HARD_*: seconds, not minutes).                        *
 *    4. Past the hard cap, the best value is returned with            *
 *       NSum::accgl when the two Euler–Maclaurin estimates agree      *
 *       loosely; otherwise the call stays unevaluated with NSum::nsum.*
 *       Never a silently unverified value.                            *
 * ------------------------------------------------------------------ */

#define NS_FIN_DIRECT_COMPILED  4000000L    /* ~0.2 s compiled            */
#define NS_FIN_DIRECT_INTERP     100000L    /* ~0.2 s interpreted         */
#define NS_FIN_HARD_COMPILED  100000000L    /* ~5 s compiled              */
#define NS_FIN_HARD_INTERP      2000000L    /* ~3 s interpreted           */
#define NS_FIN_LADDER                40     /* log-spaced smoothness probes */
#define NS_FIN_LINEAR                 8     /* linear-spaced probes         */

/* g(u) = f(-e^u)·e^u: the integrand of ∫_a^b f dx (a < b < 0) on the
 * logarithmic abscissa of |x|. */
static bool ns_sample_neglogx_machine(void* vc, double u, double _Complex* out) {
    double x = exp(u);
    double _Complex f;
    if (!isfinite(x) || !ns_sample_x_machine(vc, -x, &f)) return false;
    *out = f * x;
    return true;
}

/* ∫_xa^xb f(x) dx (xa < xb) by adaptive Gauss–Kronrod, on the logarithmic
 * abscissa when the interval keeps one sign (a long range of a power-law or
 * logarithmic summand is then short and smooth), else on x itself.  False
 * when the rule does not converge (an oscillatory or nonsmooth summand). */
static bool ns_fin_integral_machine(NsCtx* c, double xa, double xb,
                                    double _Complex* out, double* abserr) {
    GkResult q;
    if (xa > 0.0)
        q = gk_integrate_machine(ns_sample_logx_machine, c, log(xa), log(xb),
                                 1e-300, 1e-14, 400, 0, false);
    else if (xb < 0.0)
        q = gk_integrate_machine(ns_sample_neglogx_machine, c, log(-xb), log(-xa),
                                 1e-300, 1e-14, 400, 0, false);
    else
        q = gk_integrate_machine(ns_sample_x_machine, c, xa, xb,
                                 1e-300, 1e-14, 400, 0, false);
    /* A roundoff-limited rule stops short of 1e-14 without having failed. */
    if (q.status == GK_NONNUMERIC) return false;
    if (q.status != GK_OK && !(q.abs_err <= 1e-13 * cabs(q.value))) return false;
    *out = q.value;
    /* A converged rule met 1e-14 relative and the caller's cross-check of two
     * independent splits measures what is left; only a roundoff-stopped rule
     * carries its (pessimistic, roundoff-floor) estimate into the error. */
    *abserr = (q.status == GK_OK) ? 0.0 : q.abs_err;
    return isfinite(creal(q.value)) && isfinite(cimag(q.value));
}

/* Euler–Maclaurin for the inclusive block Σ_{k=kA}^{kB} f(lo + k h), h > 0:
 *     (1/h)∫_{xa}^{xb} f + (f(xa) + f(xb))/2
 *       + Σ_j B_{2j}/(2j)! h^{2j-1} (f^{(2j-1)}(xb) − f^{(2j-1)}(xa)),
 * the derivatives from circle-DFT Taylor coefficients at both ends
 * (a_m = f^(m)/m!, so the j-th term is B_{2j}/(2j) h^{2j-1} (a_{2j-1}(xb) −
 * a_{2j-1}(xa))), truncated at the asymptotic minimum.  `err` is the
 * quadrature estimate plus the last correction when the series did not reach
 * `tol`.  False when the integral or either Taylor expansion fails. */
static bool ns_fin_em_block_machine(NsCtx* c, long kA, long kB, double lo, double h,
                                    const double* bc, int J, double tol,
                                    double _Complex* val, double* err) {
    double xa = lo + (double)kA * h, xb = lo + (double)kB * h;
    double _Complex I_ab, fa, fb;
    double qerr;
    if (!ns_fin_integral_machine(c, xa, xb, &I_ab, &qerr)) return false;
    if (!ns_term_machine(c, kA, &fa) || !ns_term_machine(c, kB, &fb)) return false;
    int M = 2 * J - 1;
    double _Complex* aA = malloc(sizeof(double _Complex) * (size_t)(M + 1));
    double _Complex* aB = malloc(sizeof(double _Complex) * (size_t)(M + 1));
    bool ok = aA && aB && ns_taylor_machine_auto(c, xa, M, aA)
              && ns_taylor_machine_auto(c, xb, M, aB);
    if (ok) {
        double _Complex s = I_ab / h + 0.5 * (fa + fb);
        double hp = h, prev = INFINITY, last = 0.0;
        bool met = false;
        for (int j = 1; j <= J; j++) {
            int ord = 2 * j - 1;
            double _Complex corr = bc[j] * hp * (aB[ord] - aA[ord]);
            double mag = cabs(corr);
            if (!isfinite(mag)) { ok = false; break; }
            if (j > 1 && mag > prev) break;          /* asymptotic minimum */
            s += corr;
            prev = mag; last = mag;
            if (mag <= 1e-3 * tol) { met = true; break; }
            hp *= h * h;
        }
        if (ok) {
            *val = s;
            *err = qerr / h + (met ? 0.0 : last);
        }
    }
    free(aA); free(aB);
    return ok;
}

/* Smoothness on the scale of the step, on a ladder over [kA, kB): at each
 * probe k the off-grid midpoint must match the mean of its two neighbours,
 *     |f(x_k + h/2) − (f(x_k) + f(x_{k+1}))/2| <= 5% of max(|f(x_k)|, |f(x_{k+1})|),
 * which a summand that is smooth between the integers meets with room to
 * spare and an aliased one (Cos[2 Pi k], (-1)^k), a sawtooth (Mod,
 * FractionalPart) or a peak of unit width does not.  Sets *peak to the probe
 * of largest magnitude (the interior window of the second Euler–Maclaurin
 * estimate is placed there) and returns false on the first failing or
 * non-numeric probe. */
static bool ns_fin_smooth_machine(NsCtx* c, long kA, long kB, double lo, double h,
                                  long* peak) {
    long span = kB - kA;
    if (span < 4) return false;
    long ks[NS_FIN_LADDER + NS_FIN_LINEAR];
    int n = 0;
    for (int i = 0; i < NS_FIN_LADDER; i++) {
        double t = (double)i / (double)(NS_FIN_LADDER - 1);
        long k = kA + (long)floor(pow((double)span, t)) - 1;
        if (k < kA) k = kA;
        if (k > kB - 1) k = kB - 1;
        ks[n++] = k;
    }
    for (int i = 1; i <= NS_FIN_LINEAR; i++)
        ks[n++] = kA + (long)((double)span * (double)i / (double)(NS_FIN_LINEAR + 1));
    double best = -1.0;
    *peak = kA + span / 2;
    for (int i = 0; i < n; i++) {
        long k = ks[i];
        double _Complex f0, f1, fm;
        if (!ns_term_machine(c, k, &f0) || !ns_term_machine(c, k + 1, &f1)) return false;
        if (!ns_sample_x_machine(c, lo + ((double)k + 0.5) * h, &fm)) return false;
        double scale = fmax(cabs(f0), cabs(f1));
        if (!isfinite(scale) || !isfinite(cabs(fm))) return false;
        if (cabs(fm - 0.5 * (f0 + f1)) > 0.05 * scale + 1e-300) return false;
        if (scale > best) { best = scale; *peak = k; }
    }
    return true;
}

/* One Euler–Maclaurin estimate of Σ_{k<count}: head [0,H) and tail
 * [count-T, count) summed directly, the middle by ns_fin_em_block_machine —
 * split into two blocks around a directly summed window [P, P+W) when W > 0. */
static bool ns_fin_em_estimate(NsCtx* c, long count, long H, long T, long P, long W,
                               double lo, double h, const double* bc, int J, double tol,
                               double _Complex* val, double* err) {
    NsCSum acc;
    ns_csum_init(&acc);
    double e = 0.0, e2 = 0.0;
    double _Complex b;
    if (!ns_direct_range_machine(c, 0, H, &acc)) return false;
    if (W > 0) {
        if (!ns_fin_em_block_machine(c, H, P - 1, lo, h, bc, J, tol, &b, &e)) return false;
        ns_csum_add(&acc, b);
        if (!ns_direct_range_machine(c, P, P + W, &acc)) return false;
        if (!ns_fin_em_block_machine(c, P + W, count - T - 1, lo, h, bc, J, tol, &b, &e2))
            return false;
        ns_csum_add(&acc, b);
    } else {
        if (!ns_fin_em_block_machine(c, H, count - T - 1, lo, h, bc, J, tol, &b, &e))
            return false;
        ns_csum_add(&acc, b);
    }
    if (!ns_direct_range_machine(c, count - T, count, &acc)) return false;
    *val = ns_csum_value(&acc);
    *err = e + e2;
    return true;
}

/* Verified finite Euler–Maclaurin (machine precision, h > 0).  Returns 1 with
 * *val when two independent estimates agree to the tolerance, 0 with *val
 * and the combined error in *err when they do not, -1 when the summand is
 * not smooth enough to try or a step fails. */
static int ns_fin_em_machine(NsCtx* c, long count, const NsOpts* o, double lo, double h,
                             double _Complex* val, double* err) {
    const long H1 = 64, T1 = 16, H2 = 160, T2 = 48, W = 64;
    if (count < 8 * (H2 + T2 + W)) return -1;
    long peak;
    if (!ns_fin_smooth_machine(c, H1, count - T1 - 1, lo, h, &peak)) return -1;
    /* The interior window: centred on the largest probed term, kept clear of
     * the second estimate's head and tail blocks. */
    long P = peak - W / 2;
    if (P < 2 * H2) P = 2 * H2;
    if (P + W > count - 2 * T2) P = count - 2 * T2 - W;

    int J = ns_em_maxj(o);
    if (J > 64) J = 64;
    double bc[65];
    for (int j = 1; j <= J; j++) bc[j] = ns_em_bcoeff_machine(j);

    double _Complex s1, s2;
    double e1, e2;
    /* The first estimate runs its correction series to the asymptotic minimum
     * (tolerance 0); its magnitude fixes the tolerance for the second. */
    if (!ns_fin_em_estimate(c, count, H1, T1, 0, 0, lo, h, bc, J, 0.0, &s1, &e1)) return -1;
    double tol = nc_combined_tol(o->acc_goal, o->prec_goal, cabs(s1),
                                 NUMERIC_MACHINE_PRECISION_DIGITS);
    if (!ns_fin_em_estimate(c, count, H2, T2, P, W, lo, h, bc, J, tol, &s2, &e2)) return -1;
    double diff = cabs(s1 - s2);
    *val = s2;
    *err = diff + fmax(e1, e2);
    if (!isfinite(*err)) return -1;
    /* Two estimates of a summand that is smooth on the step scale agree to
     * the quadrature's ~1e-13; a disagreement far above that (yet inside a
     * loose PrecisionGoal) says the model does not fit, and direct summation
     * is never wrong — so the acceptance is held to 1e-10 relative whatever
     * the goal. */
    bool agree = diff <= 1e-10 * cabs(s2) + nc_combined_tol(o->acc_goal, NC_GOAL_OFF, 0.0,
                                                            NUMERIC_MACHINE_PRECISION_DIGITS);
    /* The goal is met to the cross-check's own resolution: each block's
     * quadrature converges to 1e-14 relative, so two splits agree to ~1e-13
     * of the sum at best, and a machine goal tighter than that is not a
     * reason to fall back to 10^8 terms of direct summation. */
    return (agree && *err <= fmax(tol, 1e-12 * cabs(s2))) ? 1 : 0;
}

/* The finite sum Σ_{k=0}^{count-1} f(imin + k·di). */
static Expr* ns_finite(NsCtx* c, long count, const NsOpts* o) {
    if (count <= 0) return ns_direct(c, 0, o);
    bool compiled = !o->prec_mpfr && c->ac;
    long direct_max = compiled ? NS_FIN_DIRECT_COMPILED : NS_FIN_DIRECT_INTERP;
    long hard_max   = compiled ? NS_FIN_HARD_COMPILED   : NS_FIN_HARD_INTERP;
    if (count <= direct_max) return ns_direct(c, count, o);

    /* Euler–Maclaurin over the finite range (machine precision, a summand
     * that extends off the integers).  A negative step sums the same points
     * from the far end. */
    double lo, h;
    double _Complex v = 0.0;
    double err = INFINITY;
    int em = -1;
    if (!o->prec_mpfr && !ns_body_is_blackbox(c->body)
        && ns_to_double_real(c->imin, &lo) && ns_to_double_real(c->di, &h) && h != 0.0
        && ns_summand_is_continuous(c) && !ns_summand_is_step(c)) {
        NsCtx c2 = *c;
        Expr* lo2 = NULL;
        Expr* h2 = NULL;
        if (h < 0.0) {
            lo2 = ns_index_value(c, count - 1);
            h2 = eval_and_free(ns_mk2("Times", expr_new_integer(-1), expr_copy(c->di)));
            c2.imin = lo2; c2.di = h2;
            lo = lo + (double)(count - 1) * h;
            h = -h;
        }
        g_ns_quiet++;                 /* trial samples: not the user's messages */
        em = ns_fin_em_machine(&c2, count, o, lo, h, &v, &err);
        g_ns_quiet--;
        expr_free(lo2);
        expr_free(h2);
        if (em == 1) {
            if (fabs(cimag(v)) <= 1e-15 * fabs(creal(v))) v = creal(v);
            return ns_from_complex_d(v);
        }
    }
    if (count <= hard_max) return ns_direct(c, count, o);
    if (em == 0 && err <= 1e-8 * (cabs(v) + 1e-300)) {
        double tol = nc_combined_tol(o->acc_goal, o->prec_goal, cabs(v),
                                     NUMERIC_MACHINE_PRECISION_DIGITS);
        nc_warn_goal(ns_head(), err, tol);
        if (fabs(cimag(v)) <= 1e-15 * fabs(creal(v))) v = creal(v);
        return ns_from_complex_d(v);
    }
    ns_warn("nsum", "the finite sum of %ld terms is too long to sum term by term and its "
                    "summand is not smooth enough for a verified Euler-Maclaurin estimate; "
                    "use Sum for a closed form or split the range", count);
    return NULL;
}

/* Run NSum over one iterator spec already split into (var, imin, di), with
 * imin/di evaluated to numbers and `infinite`/`count` describing the range.
 * A finite range is summed by ns_finite (never extrapolated). */
static Expr* ns_run_single(Expr* body, const char* var, Expr* imin,
                           Expr* di, bool infinite, long count, NsOpts* o) {
    NsBind bind; ns_bind_snapshot(&bind, var);
    NsCtx ctx;
    ctx.body = body; ctx.imin = imin; ctx.di = di; ctx.bind = &bind;
    ctx.ac = NULL; ctx.ac_prec = NULL; ctx.ac_prec_z = NULL; ctx.nouter = 0;
#ifdef USE_MPFR
    if (o->prec_mpfr) { ctx.spec.mode = NUMERIC_MODE_MPFR; ctx.spec.bits = o->bits; }
    else ctx.spec = numeric_machine_spec();
#else
    ctx.spec = numeric_machine_spec();
#endif

    /* Compile the summand once, as a function of the index (and of the outer
     * indices of an enclosing NSum, see ns_ctx_compile), with the
     * complex-input variant the Euler–Maclaurin contour derivative needs. */
    ns_ctx_compile(&ctx, body, var, o, true);

    Expr* out = NULL;
    if (infinite) {
        out = ns_sum_infinite(&ctx, var, o, o->verify);
    } else {
        out = ns_finite(&ctx, count, o);
    }

    autocompiled_free(ctx.ac);
    autocompiled_free(ctx.ac_prec);
    autocompiled_free(ctx.ac_prec_z);
    ns_bind_restore(&bind);
    return out;
}

/* ------------------------------------------------------------------ *
 *  Phase splitting: trigonometric and sign-alternating summands       *
 *                                                                     *
 *  A summand carrying a linear phase — Sin[a n], Cos[a n], (-1)^n,     *
 *  E^(I a n) — times a slowly decaying amplitude (Sin[n]/n,            *
 *  Cos[n]/Sqrt[n], (-1)^n Log[n]/n) defeats every method above: its    *
 *  continuous extension oscillates, so the Euler–Maclaurin tail        *
 *  integral and contour derivatives are wrong (an aliased frequency    *
 *  a > 2 Pi makes the correction series diverge outright), while a      *
 *  real summand mixes the two frequencies e^(+-i a n), which no single  *
 *  partial-sum model (Wynn, Levin) fits.  The numeric alternation       *
 *  detector also misses (-1)^n Log[n]/n, whose first term is 0.         *
 *                                                                     *
 *  The summand is therefore split symbolically,                         *
 *      f(n) = sum_j F_j(n) e^(lam_j n),   F_j free of any phase,        *
 *  by TrigToExp + Expand and stripping the factors b^(c n + d)          *
 *  (b free of n) from each term; terms are grouped by lam_j.  With the  *
 *  index n_k = n0 + k di and Lam = lam di, each group is                 *
 *      e^(lam n0) sum_k e^(Lam k) f(k),   f(x) = F(n0 + x di),           *
 *  where f is smooth (analytic for Re x >= 0 once n0 is past the head).  *
 *  e^(Lam k) depends on Lam only modulo 2 Pi i, so mu = Lam - 2 Pi i m   *
 *  is taken with Im mu in [0, 2 Pi), and:                                *
 *    - Im mu = 0 (no oscillation): the original terms join a "rest"     *
 *      summand summed by the ordinary methods above;                    *
 *    - mu = i Pi (alternating): Cohen–Villegas–Zagier on the group;     *
 *    - otherwise the Abel–Plana formula with the contour rotated onto    *
 *      the imaginary axis (g(x) = e^(mu x) f(x)):                        *
 *        sum_k g(k) = f(0)/2 + i int_0^oo [e^(i mu y) f(iy)              *
 *                     - e^(-i mu y - 2 Pi y) f(-iy)] / (1 - e^(-2 Pi y)) dy,*
 *      valid for 0 < Im mu < 2 Pi, Re mu <= 0 and f analytic and of      *
 *      sub-exponential growth in Re x >= 0.  Both kernels decay           *
 *      exponentially, at rates Im mu and 2 Pi - Im mu, so no slow         *
 *      amplitude (1/Sqrt[n], 1/Log[n]) matters.                           *
 *  The oscillatory part is computed from two base points n0 (head of     *
 *  m1 and of m2 terms summed directly); both are exact identities, so    *
 *  their difference is an honest error estimate that also exposes a     *
 *  summand that is not analytic where the formula needs it.             *
 * ------------------------------------------------------------------ */

static bool ns_has_head(const Expr* e, const char* h) {
    return e && e->type == EXPR_FUNCTION && e->data.function.head->type == EXPR_SYMBOL
        && e->data.function.head->data.symbol.name == h;
}

typedef struct {
    Expr*          lam;      /* exact phase per unit of the index           */
    double _Complex lamd;
    Expr*          smooth;   /* F: sum of the phase-stripped terms           */
    Expr*          orig;     /* the group's original terms                   */
    Expr*          mu;       /* lam·di - 2 Pi i m, Im mu in [0, 2 Pi)         */
    bool           alternating;
    /* Conjugate pairing: a real summand's e^(+i a n) and e^(-i a n) groups
     * have F_k(x) = conj(F_j(conj x)), so group k sums to conj(group j) and
     * is not computed (it halves the work for Sin/Cos summands). */
    int            mirror_of;   /* j when this group is j's conjugate, else -1 */
    bool           has_mirror;
} NsPhaseGroup;

static Expr* ns_add_expr(Expr* acc, Expr* t) {
    if (!acc) return t;
    return ns_mk2("Plus", acc, t);
}

/* Context helper: a summation context for `body` from base `n0`. */
static void ns_ctx_setup(NsCtx* c, Expr* body, Expr* n0, Expr* di, NsBind* bind,
                         const NsOpts* o, const char* var, bool compile) {
    c->body = body; c->imin = n0; c->di = di; c->bind = bind;
    c->ac = NULL; c->ac_prec = NULL; c->ac_prec_z = NULL; c->nouter = 0;
#ifdef USE_MPFR
    if (o->prec_mpfr) { c->spec.mode = NUMERIC_MODE_MPFR; c->spec.bits = o->bits; }
    else c->spec = numeric_machine_spec();
#else
    c->spec = numeric_machine_spec();
#endif
    if (compile) ns_ctx_compile(c, body, var, o, false);
}

static void ns_ctx_teardown(NsCtx* c) {
    autocompiled_free(c->ac);
    autocompiled_free(c->ac_prec);
    c->ac = NULL; c->ac_prec = NULL;
}

/* Numericalise a var-free expression (consumed) at the context precision. */
static Expr* ns_numeric_const(Expr* e, const NsCtx* c) {
    Expr* raw = eval_and_free(e);
    Expr* num = raw ? numericalize(raw, c->spec) : NULL;
    expr_free(raw);
    return num;
}

/* L1 magnitude of a numeric Expr as a double (INFINITY if not numeric). */
static double ns_expr_mag(const Expr* e) {
    if (!e) return INFINITY;
#ifdef USE_MPFR
    {
        Expr *re, *im;
        if (e->type == EXPR_MPFR) return fabs(mpfr_get_d(e->data.mpfr, MPFR_RNDN));
        if (is_complex((Expr*)e, &re, &im)) {
            double r, i;
            if (ns_to_double_real(re, &r) && ns_to_double_real(im, &i)) return fabs(r) + fabs(i);
        }
    }
#endif
    double _Complex v;
    if (ns_to_complex((Expr*)e, &v)) return fabs(creal(v)) + fabs(cimag(v));
    return INFINITY;
}

/* One oscillatory group summed from base n0 by Abel–Plana:
 *   e^(lam n0) [ f(0)/2 + int_0^oo H(y) dy ],
 *   H(y) = I (e^(I mu y) F(n0 + I di y) - e^(-I mu y - 2 Pi y) F(n0 - I di y))
 *          / (1 - e^(-2 Pi y)).
 * *qerr receives the quadrature error estimate. */
/* F(n0 + sgn·I·di·var), evaluated (var stays symbolic: it is the new variable). */
static Expr* ns_shift_imag(const Expr* F, const char* var, Expr* n0, Expr* di, int sgn) {
    Expr* step = ns_mk2("Times", expr_new_integer(sgn),
                        ns_mk2("Times", expr_new_symbol(SYM_I),
                               ns_mk2("Times", expr_copy(di), expr_new_symbol(var))));
    return eval_and_free(ns_mk2("ReplaceAll", expr_copy((Expr*)F),
                                ns_mk2("Rule", expr_new_symbol(var),
                                       ns_mk2("Plus", expr_copy(n0), step))));
}

static Expr* ns_abel_plana_group(const NsPhaseGroup* g, const char* var, Expr* n0,
                                 Expr* di, NsBind* bind, const NsOpts* o, double* qerr) {
    *qerr = INFINITY;
    ns_bind_clear_temp(symtab_get_def(var));       /* symbolic: index unbound */
    Expr* shp = ns_shift_imag(g->smooth, var, n0, di, +1);
    Expr* shm = ns_shift_imag(g->smooth, var, n0, di, -1);
    if (!shp || !shm) { expr_free(shp); expr_free(shm); return NULL; }
    /* H(y), with y spelled as var. */
    Expr* imu_y = ns_mk2("Times", expr_new_symbol(SYM_I),
                         ns_mk2("Times", expr_copy(g->mu), expr_new_symbol(var)));
    Expr* e1 = ns_mk2("Power", expr_new_symbol(SYM_E), imu_y);
    Expr* e2 = ns_mk2("Power", expr_new_symbol(SYM_E),
                      ns_mk2("Plus",
                             ns_mk2("Times", expr_new_integer(-1), expr_copy(imu_y)),
                             ns_mk2("Times", ns_mk2("Times", expr_new_integer(-2),
                                                    expr_new_symbol(SYM_Pi)),
                                    expr_new_symbol(var))));
    Expr* num = ns_mk2("Plus", ns_mk2("Times", e1, shp),
                       ns_mk2("Times", expr_new_integer(-1), ns_mk2("Times", e2, shm)));
    Expr* den = ns_mk2("Plus", expr_new_integer(1),
                       ns_mk2("Times", expr_new_integer(-1),
                              ns_mk2("Power", expr_new_symbol(SYM_E),
                                     ns_mk2("Times", ns_mk2("Times", expr_new_integer(-2),
                                                            expr_new_symbol(SYM_Pi)),
                                            expr_new_symbol(var)))));
    Expr* H = eval_and_free(ns_mk2("Times", expr_new_symbol(SYM_I),
                                   ns_mk2("Times", num,
                                          ns_mk2("Power", den, expr_new_integer(-1)))));
    if (!H) return NULL;

    /* H needs only modest guard bits: its O(y) cancellation near y = 0 costs
     * a few bits, and the DE weights there are tiny (the factor-2 guard of the
     * Euler–Maclaurin path is for a different, larger cancellation). */
    NsOpts ho = *o;
    if (ho.prec_mpfr && ho.target_bits > 0) ho.bits = ho.target_bits + 48;
    NsCtx hc;
    ns_ctx_setup(&hc, H, n0, di, bind, &ho, var, true);
    Expr* integral = NULL;
#ifdef USE_MPFR
    if (o->prec_mpfr) {
        mpfr_prec_t p = (mpfr_prec_t)ho.bits;
        mpfr_t a, rr, ri;
        mpfr_inits2(p, a, rr, ri, (mpfr_ptr)0);
        mpfr_set_ui(a, 0, MPFR_RNDN);
        double digits = numeric_bits_to_digits(o->target_bits);
        double reltol = pow(10.0, -(0.6 * digits + 4.0));   /* DE: next level squares it */
        int mlev = 14 + (int)(digits / 8.0);
        if (mlev > 22) mlev = 22;
        double ae = INFINITY;
        dequad_halfline_mpfr(ns_sample_x_mpfr, &hc, a, ho.bits, reltol, mlev, rr, ri, &ae);
        if (isfinite(ae)) { integral = ns_from_complex_mpfr(rr, ri); *qerr = ae; }
        mpfr_clears(a, rr, ri, (mpfr_ptr)0);
    } else
#endif
    {
        /* Gauss–Kronrod near y = 0, where the two terms of H cancel to O(y)
         * against the O(y) denominator (its nodes stay clear of the endpoint),
         * then the exp-sinh half-line rule. */
        GkResult q1 = gk_integrate_machine(ns_sample_x_machine, &hc, 0.0, 2.0,
                                           1e-300, 1e-15, 200, 0, false);
        double _Complex v2 = 0.0; double e2r = 0.0;
        bool ok2 = (q1.status != GK_NONNUMERIC);
        if (ok2) {
            dequad_halfline_machine(ns_sample_x_machine, &hc, 2.0, 1e-14, 14, &v2, &e2r);
            ok2 = isfinite(creal(v2)) && isfinite(cimag(v2)) && isfinite(e2r);
        }
        if (ok2) {
            integral = ns_from_complex_d(q1.value + v2);
            *qerr = q1.abs_err + e2r;
        }
    }
    ns_ctx_teardown(&hc);
    expr_free(H);
    if (!integral) return NULL;

    /* e^(lam n0) (F(n0)/2 + integral) at the context precision. */
    NsCtx fc;
    ns_ctx_setup(&fc, g->smooth, n0, di, bind, o, var, false);
    Expr* f0 = ns_eval_at(&fc, expr_copy(n0));
    if (!f0) { expr_free(integral); return NULL; }
    Expr* r = ns_mk2("Times",
                     ns_mk2("Power", expr_new_symbol(SYM_E),
                            ns_mk2("Times", expr_copy(g->lam), expr_copy(n0))),
                     ns_mk2("Plus", ns_mk2("Times", ns_mk2("Power", expr_new_integer(2),
                                                           expr_new_integer(-1)), f0),
                            integral));
    Expr* out = ns_numeric_const(r, &fc);
    {
        /* Scale the quadrature error by |e^(lam n0)|. */
        double _Complex ln0;
        Expr* t = ns_mk2("Times", expr_copy(g->lam), expr_copy(n0));
        if (ns_const_machine(t, &ln0)) *qerr *= exp(creal(ln0));
    }
    return out;
}

/* One alternating group (mu = i Pi) from base n0 by Cohen–Villegas–Zagier. */
static Expr* ns_cvz_group(const NsPhaseGroup* g, const char* var, Expr* n0, Expr* di,
                          NsBind* bind, const NsOpts* o) {
    NsCtx cc;
    ns_ctx_setup(&cc, g->orig, n0, di, bind, o, var, true);
    int n = ns_cvz_terms(o);
    Expr* out;
#ifdef USE_MPFR
    out = o->prec_mpfr ? ns_cvz_mpfr(&cc, n, o->bits) : ns_cvz_machine(&cc, n);
#else
    out = ns_cvz_machine(&cc, n);
#endif
    ns_ctx_teardown(&cc);
    return out;
}

static Expr* ns_index_at(Expr* imin, Expr* di, long k) {
    return eval_and_free(ns_mk2("Plus", expr_copy(imin),
                                ns_mk2("Times", expr_new_integer(k), expr_copy(di))));
}

/* Sum of every oscillatory group from base index imin + m·di; NULL on failure. */
static Expr* ns_osc_groups_from(NsPhaseGroup* G, int ng, const char* var, Expr* imin,
                                Expr* di, long m, NsBind* bind, const NsOpts* o,
                                double* qerr) {
    Expr* n0 = ns_index_at(imin, di, m);
    Expr* acc = NULL;
    *qerr = 0.0;
    for (int j = 0; j < ng; j++) {
        if (!G[j].mu || G[j].mirror_of >= 0) continue;   /* rest / mirrored */
        ns_bind_clear_temp(symtab_get_def(var));
        double e = 0.0;
        Expr* v = G[j].alternating ? ns_cvz_group(&G[j], var, n0, di, bind, o)
                                   : ns_abel_plana_group(&G[j], var, n0, di, bind, o, &e);
        if (!v) { expr_free(acc); expr_free(n0); return NULL; }
        if (G[j].has_mirror) {
            v = eval_and_free(ns_mk2("Plus", v, ns_mk1("Conjugate", expr_copy(v))));
            e *= 2.0;
        }
        *qerr += e;
        acc = ns_add_expr(acc, v);
    }
    expr_free(n0);
    return acc ? eval_and_free(acc) : expr_new_integer(0);
}

static void ns_phase_groups_free(NsPhaseGroup* G, int ng) {
    for (int j = 0; j < ng; j++) {
        expr_free(G[j].lam); expr_free(G[j].smooth); expr_free(G[j].orig); expr_free(G[j].mu);
    }
    free(G);
}

/* Attempt the phase split for an infinite Automatic sum.  Returns the sum, or
 * NULL when the summand has no oscillatory linear phase (or cannot be split),
 * in which case the caller proceeds with the ordinary method dispatch. */
static Expr* ns_phase_split(Expr* body, const char* var, Expr* imin,
                            Expr* di, const NsOpts* o) {
    double dlo, ddi;
    if (!ns_to_double_real(imin, &dlo) || !ns_to_double_real(di, &ddi) || !(ddi > 0.0))
        return NULL;
    if (!nc_has_phase(body, var) || ns_body_is_blackbox(body)) return NULL;

    /* Bessel factors carry their phase implicitly: make it explicit first. */
    bool hk_bad = false;
    Expr* hk = nc_bessel_to_hankel(body, var, dlo + 16.0 * ddi, &hk_bad);
    if (hk_bad) return NULL;

    NsBind bind; ns_bind_snapshot(&bind, var);
    Expr* ex = eval_and_free(ns_mk1("Expand", ns_mk1("TrigToExp", hk)));
    NsPhaseGroup* G = NULL;
    int ng = 0, cap = 0, nosc = 0;
    bool ok = ex != NULL;
    Expr* rest = NULL;
    Expr* out = NULL;
    if (ok) {
        Expr* const* ts; Expr* one[1]; size_t nt;
        if (ns_has_head(ex, SYM_Plus)) { ts = ex->data.function.args; nt = ex->data.function.arg_count; }
        else { one[0] = ex; ts = one; nt = 1; }
        for (size_t i = 0; i < nt && ok; i++) {
            Expr* lam = NULL;
            Expr* s = nc_strip_phase(ts[i], var, &lam);
            double _Complex ld;
            if (!s || !ns_const_machine(expr_copy(lam), &ld)) {
                expr_free(s); expr_free(lam); ok = false; break;
            }
            int j = 0;
            for (; j < ng; j++)
                if (cabs(G[j].lamd - ld) <= 1e-12 * (1.0 + cabs(ld))) break;
            if (j == ng) {
                if (ng == cap) {
                    cap = cap ? 2 * cap : 4;
                    NsPhaseGroup* nG = realloc(G, sizeof(NsPhaseGroup) * (size_t)cap);
                    if (!nG) { expr_free(s); expr_free(lam); ok = false; break; }
                    G = nG;
                }
                G[ng].lam = lam; G[ng].lamd = ld; G[ng].smooth = s;
                G[ng].orig = expr_copy(ts[i]); G[ng].mu = NULL; G[ng].alternating = false;
                G[ng].mirror_of = -1; G[ng].has_mirror = false;
                ng++;
            } else {
                expr_free(lam);
                G[j].smooth = ns_mk2("Plus", G[j].smooth, s);
                G[j].orig = ns_mk2("Plus", G[j].orig, expr_copy(ts[i]));
            }
        }
    }
    for (int j = 0; ok && j < ng; j++) {
        if (nc_has_hankel(G[j].smooth) || nc_has_hankel(G[j].orig)) {
            Expr* s2 = nc_hankel_expand(G[j].smooth);
            Expr* o2 = nc_hankel_expand(G[j].orig);
            expr_free(G[j].smooth); expr_free(G[j].orig);
            G[j].smooth = s2; G[j].orig = o2;
        }
        G[j].smooth = eval_and_free(G[j].smooth);
        G[j].orig = eval_and_free(G[j].orig);
        if (!G[j].smooth || !G[j].orig) ok = false;
    }
    /* Classify each group by its per-step phase Lam = lam·di. */
    for (int j = 0; ok && j < ng; j++) {
        double _Complex L = G[j].lamd * ddi;
        if (creal(L) > 1e-12) { ok = false; break; }      /* growing: not ours */
        if (fabs(cimag(L)) < 1e-12) {                       /* no oscillation */
            rest = ns_add_expr(rest, expr_copy(G[j].orig));
            continue;
        }
        double twopi = 2.0 * M_PI;
        double m = floor(cimag(L) / twopi);
        double th = cimag(L) - m * twopi;
        if (th < 1e-9 || th > twopi - 1e-9) { ok = false; break; }   /* aliased 1 */
        G[j].mu = eval_and_free(ns_mk2("Plus", ns_mk2("Times", expr_copy(G[j].lam), expr_copy(di)),
                     ns_mk2("Times", expr_new_integer(-(int64_t)(2.0 * m)),
                            ns_mk2("Times", expr_new_symbol(SYM_Pi), expr_new_symbol(SYM_I)))));
        G[j].alternating = fabs(creal(L)) < 1e-12 && fabs(th - M_PI) < 1e-12;
        /* An undamped phase needs a decaying amplitude, else the series
         * diverges (Sin[n]); leave that to the ordinary dispatch. */
        if (fabs(creal(L)) < 1e-12) {
            NsCtx fc;
            ns_ctx_setup(&fc, G[j].smooth, imin, di, &bind, o, var, false);
            fc.spec = numeric_machine_spec();
            double _Complex a1, a2;
            bool d1 = ns_eval_complex_machine(&fc, G[j].smooth, expr_new_real(dlo + 1e4 * ddi), &a1);
            bool d2 = ns_eval_complex_machine(&fc, G[j].smooth, expr_new_real(dlo + 1e8 * ddi), &a2);
            if (!d1 || !d2 || !(cabs(a2) < cabs(a1))) { ok = false; break; }
        }
        nosc++;
    }
    if (ok && nosc == 0) ok = false;
    /* A plain alternating summand that the sign probe already recognises
     * (strictly alternating, magnitude decreasing from the first term) is
     * summed by the ordinary dispatch's single CVZ pass at a fraction of the
     * cost; the split is for the cases that probe misses. */
    if (ok && nosc == 1 && !rest) {
        bool only_alt = false;
        for (int j = 0; j < ng; j++) if (G[j].mu) only_alt = G[j].alternating;
        if (only_alt) {
            NsCtx pc;
            ns_ctx_setup(&pc, body, imin, di, &bind, o, var, false);
            pc.spec = numeric_machine_spec();
            NsProbe pr = ns_probe(&pc, -1);
            if (pr.ok && ns_is_alternating(&pr) && ns_mag_decreasing(&pr, 0)) ok = false;
        }
    }
    /* Pair conjugate groups (checked numerically at a generic complex point). */
    for (int j = 0; ok && j < ng; j++) {
        if (!G[j].mu || G[j].alternating || G[j].mirror_of >= 0 || G[j].has_mirror) continue;
        for (int k = j + 1; k < ng; k++) {
            if (!G[k].mu || G[k].alternating || G[k].mirror_of >= 0 || G[k].has_mirror) continue;
            if (!(cabs(G[k].lamd - conj(G[j].lamd)) <= 1e-12 * (1.0 + cabs(G[j].lamd)))) continue;
            NsCtx fc;
            ns_ctx_setup(&fc, G[j].smooth, imin, di, &bind, o, var, false);
            fc.spec = numeric_machine_spec();
            double zr = dlo + 2.371, zi = 0.613;
            double _Complex fj, fk;
            bool a1 = ns_eval_complex_machine(&fc, G[j].smooth,
                          make_complex(expr_new_real(zr), expr_new_real(zi)), &fj);
            bool a2 = ns_eval_complex_machine(&fc, G[k].smooth,
                          make_complex(expr_new_real(zr), expr_new_real(-zi)), &fk);
            if (a1 && a2 && cabs(fk - conj(fj)) <= 1e-12 * (cabs(fj) + 1e-300)) {
                G[k].mirror_of = j; G[j].has_mirror = true;
                break;
            }
        }
    }

    if (ok) {
        /* Head summed directly, then the oscillatory part from two bases. */
        const long m1 = 16, m2 = 32;
        NsCtx hc;
        ns_ctx_setup(&hc, body, imin, di, &bind, o, var, true);
        Expr* head = ns_direct(&hc, m1, o);
        ns_ctx_teardown(&hc);
        double qa = 0.0, qb = 0.0;
        Expr* oscA = head ? ns_osc_groups_from(G, ng, var, imin, di, m1, &bind, o, &qa) : NULL;
        Expr* oscB = NULL;
        if (oscA) {
            /* Base m2: the oscillatory terms m1..m2-1 directly, then the groups. */
            Expr* osc_orig = NULL;
            for (int j = 0; j < ng; j++)
                if (G[j].mu) osc_orig = ns_add_expr(osc_orig, expr_copy(G[j].orig));
            ns_bind_clear_temp(symtab_get_def(var));   /* symbolic: index unbound */
            osc_orig = eval_and_free(osc_orig);
            Expr* n1 = ns_index_at(imin, di, m1);
            NsCtx mc;
            ns_ctx_setup(&mc, osc_orig, n1, di, &bind, o, var, false);
            Expr* mid = ns_direct(&mc, m2 - m1, o);
            ns_ctx_teardown(&mc);
            expr_free(n1);
            Expr* tailB = mid ? ns_osc_groups_from(G, ng, var, imin, di, m2, &bind, o, &qb) : NULL;
            if (mid && tailB) oscB = eval_and_free(ns_mk2("Plus", mid, tailB));
            else { expr_free(mid); expr_free(tailB); }
            expr_free(osc_orig);
        }
        ns_bind_restore(&bind);

        Expr* restv = NULL;
        bool rest_ok = true;
        if (oscA && oscB && rest) {
            rest = eval_and_free(rest);
            Expr* n1 = ns_index_at(imin, di, m1);
            NsOpts ro = *o;
            restv = ns_run_single(rest, var, n1, di, true, -1, &ro);
            expr_free(n1);
            rest_ok = restv != NULL;
        }
        if (head && oscA && oscB && rest_ok) {
            NsCtx sc;
            ns_ctx_setup(&sc, body, imin, di, NULL, o, var, false);
            Expr* dAB = ns_numeric_const(
                ns_mk2("Plus", expr_copy(oscA), ns_mk2("Times", expr_new_integer(-1),
                                                       expr_copy(oscB))), &sc);
            double err = ns_expr_mag(dAB);
            expr_free(dAB);
            Expr* tot = ns_mk2("Plus", head, oscA);
            if (restv) tot = ns_mk2("Plus", tot, restv);
            head = NULL; oscA = NULL; restv = NULL;
            out = ns_numeric_const(tot, &sc);
            /* A real summand gives a real sum: drop the roundoff imaginary part
             * left by the conjugate frequency pairs. */
            if (out) {
                bool real_summand = true;
                NsBind rb; ns_bind_snapshot(&rb, var);
                NsCtx pc;
                ns_ctx_setup(&pc, body, imin, di, &rb, o, var, false);
                pc.spec = numeric_machine_spec();
                for (long k = 0; k < 3 && real_summand; k++) {
                    double _Complex t;
                    Expr* num = ns_eval_expr_at(&pc, body, ns_index_value(&pc, k));
                    if (!num || !ns_to_complex(num, &t) || cimag(t) != 0.0) real_summand = false;
                    expr_free(num);
                }
                ns_bind_restore(&rb);
                if (real_summand) out = ns_numeric_const(ns_mk1("Re", out), &sc);
            }
            if (out) {
                err += qa;
                if (ns_goal_active(o)) {
                    double tol = nc_combined_tol(o->acc_goal, o->prec_goal, ns_expr_mag(out),
                                                 ns_wp_digits(o));
                    if (err > tol) nc_warn_goal(ns_head(), err, tol);
                }
            }
        }
        (void)qb;
        expr_free(head); expr_free(oscA); expr_free(oscB); expr_free(restv);
    } else {
        ns_bind_restore(&bind);
    }
    expr_free(rest);
    expr_free(ex);
    ns_phase_groups_free(G, ng);
    return out;
}

/* ------------------------------------------------------------------ *
 *  Dirichlet series of arithmetic functions                           *
 * ------------------------------------------------------------------ *
 *
 * A summand g(n)/n^s with g an arithmetic function (DivisorSigma, EulerPhi,
 * MoebiusMu, LiouvilleLambda, MangoldtLambda) is not a smooth function of n: d(n) is 2 at
 * every prime and large at highly composite n, phi(n)/n swings between 0 and 1.
 * Nothing that models the tail as smooth (Euler-Maclaurin's integral, the
 * partial-sum transforms) applies, and the tail of such a sum decays only like
 * a power of 1/N with an irregular remainder, so no affordable amount of direct
 * summation reaches machine accuracy either (Sum d(n)/n^2 truncated at 10^6
 * is still off by ~1e-5).  These series are exactly the Dirichlet generating
 * functions of the multiplicative functions, which Sum`Dirichlet closes in
 * zeta values -- d -> Zeta[s]^2, phi -> Zeta[s - 1]/Zeta[s], sigma_a ->
 * Zeta[s] Zeta[s - a], mu -> 1/Zeta[s], lambda -> Zeta[2 s]/Zeta[s],
 * Lambda -> -Zeta'[s]/Zeta[s], ... --
 * declining outside the half-plane of convergence.  The identity is exact, so
 * the sum is that closed form at the working precision, less the head terms
 * below the lower bound. */
static bool ns_has_arith_head(const Expr* e) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    if (e->data.function.head->type == EXPR_SYMBOL) {
        const char* h = e->data.function.head->data.symbol.name;
        if (h == SYM_DivisorSigma || h == SYM_EulerPhi || h == SYM_MoebiusMu
            || h == SYM_LiouvilleLambda || h == SYM_MangoldtLambda)
            return true;
    }
    if (ns_has_arith_head(e->data.function.head)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (ns_has_arith_head(e->data.function.args[i])) return true;
    return false;
}

#define NS_DIRICHLET_MAX_HEAD 100000   /* head terms below imin summed exactly */

static Expr* ns_dirichlet(Expr* body, const char* var, Expr* imin, Expr* di,
                          const NsOpts* o) {
    if (!(di->type == EXPR_INTEGER && di->data.integer == 1)) return NULL;
    if (imin->type != EXPR_INTEGER || imin->data.integer < 1
        || imin->data.integer > NS_DIRICHLET_MAX_HEAD)
        return NULL;
    if (!ns_has_arith_head(body)) return NULL;

    NsBind bind; ns_bind_snapshot(&bind, var);        /* the index stays symbolic */
    Expr* args[4] = { expr_copy(body), expr_new_symbol(var),
                      expr_new_integer(1), expr_new_symbol(SYM_Infinity) };
    Expr* cf = eval_and_free(expr_new_function(expr_new_symbol("Sum`Dirichlet"), args, 4));
    NumericSpec spec = numeric_machine_spec();
#ifdef USE_MPFR
    if (o->prec_mpfr) { spec.mode = NUMERIC_MODE_MPFR; spec.bits = o->bits; }
#else
    (void)o;
#endif
    Expr* out = NULL;
    Expr* num = cf ? numericalize(cf, spec) : NULL;
    expr_free(cf);
    if (num && ns_expr_mag(num) < INFINITY) {
        /* Subtract the terms below the lower bound, exactly. */
        Expr* head = expr_new_integer(0);
        for (int64_t k = 1; head && k < imin->data.integer; k++) {
            ns_bind_set(&bind, expr_new_integer(k));
            Expr* t = eval_and_free(expr_copy(body));
            if (!t) { expr_free(head); head = NULL; break; }
            head = eval_and_free(ns_mk2("Plus", head, t));
        }
        if (head) {
            Expr* diff = eval_and_free(ns_mk2("Plus", num,
                                              ns_mk2("Times", expr_new_integer(-1), head)));
            num = NULL;
            out = diff ? numericalize(diff, spec) : NULL;
            expr_free(diff);
        }
    }
    expr_free(num);
    ns_bind_restore(&bind);
    return out;
}

/* ------------------------------------------------------------------ *
 *  Generalised p-series: the Hurwitz zeta function                    *
 * ------------------------------------------------------------------ *
 *
 * A summand that is a finite sum of terms c (a k + b)^-s -- c free of k, a, b
 * real numbers, Re s > 1 -- is a combination of Hurwitz zeta values:
 *
 *     sum_(m >= 0) c (a (k0 + m d) + b)^-s = c (a d)^-s HurwitzZeta[s, q],
 *     q = (a k0 + b)/(a d),
 *
 * valid when a d > 0 and q > 0 (every base positive, so the principal powers
 * split).  Nothing models such a tail better than its closed form, and the
 * models that do run can be arbitrarily wrong near s = 1: NSum[1/k^(1 +
 * 10^-13)] extrapolated 4.8 for Zeta[1 + 10^-13] = 10^13 + 0.577..., whose
 * tail decays like k^(-10^-13) -- indistinguishable from a constant over any
 * range a sum can sample.  The closed form is evaluated with log2(1/|s - 1|)
 * extra bits, the digits the pole 1/(s - 1) cancels, then rounded to the
 * working precision.  Declines (NULL) on any other shape. */
static bool ns_is_true(Expr* e) {            /* consumes e */
    Expr* r = eval_and_free(e);
    bool t = r && r->type == EXPR_SYMBOL && r->data.symbol.name == SYM_True;
    expr_free(r);
    return t;
}

/* One term c L^e (L linear in k): the closed form of its sum and the extra
 * bits its exponent needs, or NULL. */
static Expr* ns_hurwitz_term(Expr* t, Expr* k, Expr* imin, Expr* di, double* extra) {
    /* The shape c (a k + b)^-s is read by the same matcher as Sum`Hurwitz. */
    Expr *c = NULL, *a = NULL, *b = NULL, *e = NULL;
    if (!sum_power_of_linear(t, k, &c, &a, &b, &e)) return NULL;
    Expr* s = eval_and_free(ns_mk2("Times", expr_new_integer(-1), e));
    Expr* out = NULL;
    /* a d > 0, q > 0, Re s > 1 */
    Expr* ad = eval_and_free(ns_mk2("Times", expr_copy(a), expr_copy(di)));
    Expr* q = eval_and_free(ns_mk2("Times",
                  ns_mk2("Plus", ns_mk2("Times", expr_copy(a), expr_copy(imin)), expr_copy(b)),
                  ns_mk2("Power", expr_copy(ad), expr_new_integer(-1))));
    if (ns_is_true(ns_mk2("Greater", expr_copy(ad), expr_new_integer(0))) &&
        ns_is_true(ns_mk2("Greater", expr_copy(q), expr_new_integer(0))) &&
        ns_is_true(ns_mk2("Greater", expr_new_function(expr_new_symbol(SYM_Re),
                                         (Expr*[]){ expr_copy(s) }, 1), expr_new_integer(1)))) {
        double _Complex sm1;
        if (ns_const_machine(ns_mk2("Plus", expr_copy(s), expr_new_integer(-1)), &sm1) &&
            cabs(sm1) > 0.0)
            *extra = fmax(0.0, -log2(cabs(sm1)));
        out = eval_and_free(ns_mk2("Times", ns_mk2("Times", c,
                                ns_mk2("Power", expr_copy(ad), ns_mk2("Times", expr_new_integer(-1), expr_copy(s)))),
                            ns_mk2("HurwitzZeta", expr_copy(s), expr_copy(q))));
        c = NULL;
    }
    if (c) expr_free(c);
    expr_free(a); expr_free(b); expr_free(ad); expr_free(q); expr_free(s);
    return out;
}

/* ------------------------------------------------------------------ *
 *  Pairing a sign of period 2                                         *
 * ------------------------------------------------------------------ *
 *
 * A (-1)^k inside a nonlinear function of the term -- Log[1 + (-1)^k/k], the
 * logarithm of NProduct's 1 + (-1)^k/k -- makes the terms alternate without
 * being (-1)^k times a smooth magnitude: here |t_2m| = |t_(2m+1)| exactly, a
 * staircase, and the alternating-series accelerator (which models the
 * magnitudes as a smooth, totally monotone sequence) returned 0.0246 for a sum
 * that is exactly 0.  Grouping the terms in consecutive pairs leaves the value
 * of a convergent series unchanged (its partial sums are a subsequence), and
 * the pair, with k = k0 + (2 m + j) d, has every sign c^(a k + b) fixed:
 * c^(2 a m) = 1, so it is a smooth function of m (sum_drop_unit_geometric).
 * The pair is combine[t(k0 + 2 m d), t(k0 + (2 m + 1) d)], evaluated, in the
 * symbol m; NULL when a period-2 sign survives. */
Expr* nsum_pair_terms(Expr* body, const char* var, Expr* imin, Expr* di, const char* m,
                      const char* combine) {
    Expr* ms = expr_new_symbol(m);
    NsBind bind; ns_bind_snapshot(&bind, var);
    Expr* part[2];
    for (int j = 0; j < 2; j++) {
        /* k0 + (2 m + j) d */
        Expr* idx = eval_and_free(ns_mk2("Plus", expr_copy(imin),
                        ns_mk2("Times", expr_copy(di),
                               ns_mk2("Plus", ns_mk2("Times", expr_new_integer(2), expr_copy(ms)),
                                      expr_new_integer(j)))));
        ns_bind_set(&bind, idx);
        expr_free(idx);
        eval_clock_bump();
        part[j] = eval_and_free(expr_copy(body));
    }
    ns_bind_restore(&bind);
    Expr* out = NULL;
    if (part[0] && part[1]) {
        Expr* pr = eval_and_free(ns_mk2(combine, part[0], part[1]));
        out = sum_drop_unit_geometric(pr, ms);
        expr_free(pr);
        if (out && (sum_has_period2_sign(out, ms, false) || ns_mentions_name(out, var))) {
            expr_free(out);
            out = NULL;
        }
    } else {
        expr_free(part[0]); expr_free(part[1]);
    }
    expr_free(ms);
    return out;
}

/* ------------------------------------------------------------------ *
 *  Summands that vanish at every integer                              *
 * ------------------------------------------------------------------ *
 *
 * Sin[Pi k] is exactly 0 at every integer k, but its machine value there is
 * the rounding of Pi k, |Sin[Pi k]| ~ k eps: the terms GROW, and the profile's
 * growth test called NSum[Sin[Pi k], {k, 1, Infinity}] divergent
 * (ComplexInfinity).  A summand whose sampled terms all sit at that noise
 * level -- |f(k)| below 1e-10 of the summand's size off the integers,
 * |f(k + 1/2)| -- is asked symbolically whether it is identically 0 on the
 * integers: Simplify[f, k in Integers] (CPU-time bounded, silent).  A proof is
 * the exact answer 0; anything else falls through to the numeric routes, whose
 * growth test also discounts rounding noise (ns_term_is_noise).  The gate
 * keeps the symbolic question off every ordinary sum, whose terms are not
 * noise. */
#define NS_ZERO_SIMPLIFY_SECONDS 2
static bool ns_vanishes_on_integers(Expr* body, const char* var, Expr* imin, Expr* di) {
    if (imin->type != EXPR_INTEGER || di->type != EXPR_INTEGER || ns_body_is_blackbox(body))
        return false;
    static const int ks[5] = { 0, 1, 2, 5, 11 };
    NsBind bind; ns_bind_snapshot(&bind, var);
    unsigned long fired = mth_msg_fired_count();
    mth_msg_suppress_push();
    bool noise = true;
    for (int i = 0; i < 5 && noise; i++) {
        int64_t kk = imin->data.integer + ks[i] * di->data.integer;
        double _Complex v, h;
        Expr* iv = expr_new_integer(kk);
        ns_bind_set(&bind, iv);
        expr_free(iv);
        bool okv = ns_const_machine(expr_copy(body), &v);
        Expr* hv = expr_new_real((double)kk + 0.5);
        ns_bind_set(&bind, hv);
        expr_free(hv);
        bool okh = ns_const_machine(expr_copy(body), &h);
        noise = okv && okh && isfinite(cabs(v)) && isfinite(cabs(h)) &&
                cabs(h) > 0.0 && cabs(v) <= 1e-10 * cabs(h);
    }
    ns_bind_clear_temp(symtab_get_def(var));             /* the index symbolic again */
    eval_clock_bump();
    bool zero = false;
    if (noise) {
        const char* failed = intern_symbol("$Failed");
        Expr* dom = ns_mk2("Element", expr_new_symbol(var), expr_new_symbol(SYM_Integers));
        Expr* simp = ns_mk2("Simplify", expr_copy(body), dom);
        Expr* r = eval_and_free(expr_new_function(expr_new_symbol(SYM_CPUTimeConstrained), (Expr*[]){
            simp, expr_new_integer(NS_ZERO_SIMPLIFY_SECONDS), expr_new_symbol(failed) }, 3));
        zero = r && r->type == EXPR_INTEGER && r->data.integer == 0;
        expr_free(r);
    }
    mth_msg_suppress_pop();
    mth_msg_fired_restore(fired);
    ns_bind_restore(&bind);
    return zero;
}

/* The numeric value of an exact closed form cf (consumed) at the requested
 * precision: evaluated with `extra` + 32 guard bits (a cancelling combination
 * of zeta values loses digits), then rounded.  NULL unless a finite number. */
static Expr* ns_closed_value(Expr* cf, const NsOpts* o, double extra) {
    Expr* out = NULL;
    cf = eval_and_free(cf);
    long bits = (o->prec_mpfr ? o->bits : 53) + 32 + (long)ceil(extra);
    NumericSpec hi = numeric_machine_spec();
#ifdef USE_MPFR
    hi.mode = NUMERIC_MODE_MPFR; hi.bits = bits;
#else
    (void)bits;
#endif
    Expr* v = cf ? numericalize(cf, hi) : NULL;
    NumericSpec spec = numeric_machine_spec();
#ifdef USE_MPFR
    if (o->prec_mpfr) { spec.mode = NUMERIC_MODE_MPFR; spec.bits = o->bits; }
#endif
    Expr* r = v ? numericalize(v, spec) : NULL;
    if (r && expr_is_numeric_quantity(r) && ns_expr_mag(r) < INFINITY) out = r;
    else expr_free(r);
    expr_free(v);
    expr_free(cf);
    return out;
}

static Expr* ns_hurwitz(Expr* body, const char* var, Expr* imin, Expr* di, const NsOpts* o) {
    if (ns_has_arith_head(body) || ns_body_is_blackbox(body)) return NULL;
    NsBind bind; ns_bind_snapshot(&bind, var);        /* the index stays symbolic */
    Expr* k = expr_new_symbol(var);
    Expr* ex = eval_and_free(expr_new_function(expr_new_symbol(SYM_Expand),
                                               (Expr*[]){ expr_copy(body) }, 1));
    Expr* out = NULL;
    if (ex && ns_mentions_name(ex, var)) {
        Expr* const* ta = &ex;
        size_t nt = 1;
        if (ex->type == EXPR_FUNCTION && ex->data.function.head->type == EXPR_SYMBOL &&
            ex->data.function.head->data.symbol.name == SYM_Plus) {
            ta = ex->data.function.args; nt = ex->data.function.arg_count;
        }
        Expr* cf = expr_new_integer(0);
        double extra = 0.0;
        for (size_t i = 0; i < nt && cf; i++) {
            double ex_i = 0.0;
            Expr* ti = ns_hurwitz_term(ta[i], k, imin, di, &ex_i);
            if (!ti) { expr_free(cf); cf = NULL; break; }
            if (ex_i > extra) extra = ex_i;
            cf = ns_mk2("Plus", cf, ti);
        }
        if (cf) out = ns_closed_value(cf, o, extra);
    }
    expr_free(ex);
    expr_free(k);
    ns_bind_restore(&bind);
    return out;
}

/* ------------------------------------------------------------------ *
 *  Convergence of an arithmetic summand, by comparison                *
 * ------------------------------------------------------------------ *
 *
 * A summand built from Prime[k], PrimePi[k], EulerPhi[k], DivisorSigma[a, k],
 * MoebiusMu[k], ... has no smooth extension in k, so the numeric profile that
 * guards a smooth series (ns_diverges: terms still growing far out) cannot see
 * a slow divergence, and the integer-only route extrapolates whatever partial
 * sums it is given: NSum[1/Prime[k]] (the sum of 1/p, which diverges like
 * log log x) came back as 2.41 with only NSum::accgl.  Convergence is decided
 * here instead, symbolically, by comparison with a smooth model whose series
 * the growth test of sum_converge.c decides (sum_comparison_convergence:
 * absolute convergence, the term test, or the divergence of an eventually
 * one-signed series):
 *
 *   - Prime[k] ~ k Log[k] and PrimePi[k] ~ k/Log[k] (the prime number
 *     theorem) are pointwise asymptotic, so f(Prime[k]) and f(k Log[k]) are
 *     limit-comparable for every f the growth test reads (a power-log
 *     C p^a Log[p]^b):  1/Prime[k] ~ 1/(k Log[k]) diverges,
 *     1/(Prime[k] Log[Prime[k]]) ~ 1/(k Log[k]^2) converges.
 *   - A nonnegative A(k) whose summatory function is ~ c x^alpha Log[x]^beta
 *     enters as ONE factor A(k) h(k), h smooth and power-log, and is
 *     replaced by its mean value x^(alpha-1) Log[x]^beta: by partial
 *     summation sum A h converges iff sum mean h does.  EulerPhi -> k,
 *     DivisorSigma[a, .] -> k^a (a > 0), Log[k] (a = 0), 1 (a < 0),
 *     MangoldtLambda -> 1.  Each has limsup A/mean > 0, so the term test
 *     transfers too.
 *   - PrimeOmega and PrimeNu lie between 1 and Log[k]/Log[2] (k >= 2): the
 *     upper bound proves convergence, the lower one divergence.
 *   - MoebiusMu and LiouvilleLambda, times a one-signed power-log h ~
 *     k^a Log[k]^b: absolutely convergent for a < -1; convergent for a = -1
 *     (M(x), L(x) = O(x exp(-c Sqrt[Log[x]])), the prime number theorem with
 *     its error term, by partial summation); divergent when the terms do not
 *     tend to 0 (|mu(p)| = 1), for a > -1/2, and for a = -1/2 with b >= 0
 *     (M(x) and L(x) are not o(Sqrt[x]), which a convergent sum would force,
 *     by Kronecker's lemma).  For -1 < a < -1/2 the question is the Riemann
 *     hypothesis: undecided.
 * A Plus is decided term by term.  Anything else -- an arithmetic head with
 * another argument, two of them in one term, a weight the growth test cannot
 * read -- is undecided, and NSum declines it rather than extrapolate. */

typedef enum {
    NS_AR_ASYM,      /* pointwise asymptotic model, substituted            */
    NS_AR_MEAN,      /* nonnegative, replaced by its mean value             */
    NS_AR_BOUND,     /* 1 <= A <= C Log[k]                                  */
    NS_AR_SIGNED,    /* MoebiusMu / LiouvilleLambda                         */
    NS_AR_OTHER      /* an arithmetic head this comparison cannot read      */
} NsArKind;

static bool ns_ar_head(const Expr* e) {
    if (!e || e->type != EXPR_FUNCTION || e->data.function.head->type != EXPR_SYMBOL)
        return false;
    const char* h = e->data.function.head->data.symbol.name;
    return h == SYM_Prime || h == SYM_PrimePi || h == SYM_EulerPhi || h == SYM_DivisorSigma
        || h == SYM_MoebiusMu || h == SYM_LiouvilleLambda || h == SYM_MangoldtLambda
        || h == SYM_PrimeOmega || h == SYM_PrimeNu;
}

/* Does e contain an arithmetic head applied to something mentioning var? */
static bool ns_ar_mentions(const Expr* e, const char* var) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    if (ns_ar_head(e) && ns_mentions_name(e, var)) return true;
    if (ns_ar_mentions(e->data.function.head, var)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (ns_ar_mentions(e->data.function.args[i], var)) return true;
    return false;
}

/* The kind of an arithmetic atom A[..., var] and, for ASYM / MEAN / BOUND,
 * its comparison model in var (owned by the caller). */
static NsArKind ns_ar_kind(const Expr* e, const char* var, Expr** model) {
    *model = NULL;
    const char* h = e->data.function.head->data.symbol.name;
    size_t n = e->data.function.arg_count;
    const Expr* last = n ? e->data.function.args[n - 1] : NULL;
    if (!last || last->type != EXPR_SYMBOL || last->data.symbol.name != var)
        return NS_AR_OTHER;
    if (h == SYM_DivisorSigma) {
        double a;
        if (n != 2 || ns_mentions_name(e->data.function.args[0], var) ||
            !ns_to_double_real(e->data.function.args[0], &a))
            return NS_AR_OTHER;
        if (a > 0) *model = ns_mk2("Power", expr_new_symbol(var),
                                   expr_copy(e->data.function.args[0]));
        else if (a == 0) *model = ns_mk1("Log", expr_new_symbol(var));
        else *model = expr_new_integer(1);
        return NS_AR_MEAN;
    }
    if (n != 1) return NS_AR_OTHER;
    if (h == SYM_Prime) {
        *model = ns_mk2("Times", expr_new_symbol(var), ns_mk1("Log", expr_new_symbol(var)));
        return NS_AR_ASYM;
    }
    if (h == SYM_PrimePi) {
        *model = ns_mk2("Times", expr_new_symbol(var),
                        ns_mk2("Power", ns_mk1("Log", expr_new_symbol(var)),
                               expr_new_integer(-1)));
        return NS_AR_ASYM;
    }
    if (h == SYM_EulerPhi) { *model = expr_new_symbol(var); return NS_AR_MEAN; }
    if (h == SYM_MangoldtLambda) { *model = expr_new_integer(1); return NS_AR_MEAN; }
    if (h == SYM_PrimeOmega || h == SYM_PrimeNu) {
        *model = ns_mk1("Log", expr_new_symbol(var));
        return NS_AR_BOUND;
    }
    return NS_AR_SIGNED;                          /* MoebiusMu, LiouvilleLambda */
}

/* Copy of e (evaluated) with every ASYM atom replaced by its model; NULL if e
 * holds any other arithmetic atom of var. */
static Expr* ns_ar_subst_asym(const Expr* e, const char* var) {
    if (e->type != EXPR_FUNCTION) return expr_copy((Expr*)e);
    if (ns_ar_head(e) && ns_mentions_name(e, var)) {
        Expr* model = NULL;
        NsArKind kind = ns_ar_kind(e, var, &model);
        if (kind == NS_AR_ASYM) return model;
        expr_free(model);
        return NULL;
    }
    Expr* nh = ns_ar_subst_asym(e->data.function.head, var);
    if (!nh) return NULL;
    size_t n = e->data.function.arg_count;
    Expr** a = malloc(sizeof(Expr*) * (n ? n : 1));
    for (size_t i = 0; i < n; i++) {
        a[i] = ns_ar_subst_asym(e->data.function.args[i], var);
        if (!a[i]) {
            for (size_t j = 0; j < i; j++) expr_free(a[j]);
            free(a);
            expr_free(nh);
            return NULL;
        }
    }
    Expr* out = expr_new_function(nh, a, n);
    free(a);
    return eval_and_free(out);
}

/* MoebiusMu / LiouvilleLambda times the smooth weight h (see above). */
static SumConvergence ns_ar_signed(Expr* h, Expr* k) {
    SumGrowth g;
    if (!sum_term_growth(h, k, &g)) return SUM_CONV_UNKNOWN;
    const double eps = 1e-12;
    if (g.geo < 1.0 - eps) return SUM_CONV_YES;
    if (g.geo > 1.0 + eps) return SUM_CONV_NO;          /* |mu(p) h(p)| = |h(p)| */
    if (g.ad > eps || (fabs(g.ad) <= eps && g.lg >= -eps)) return SUM_CONV_NO;
    if (g.ad < -1.0 - eps) return SUM_CONV_YES;         /* absolutely */
    if (g.alt || g.osc) return SUM_CONV_UNKNOWN;
    if (fabs(g.ad + 1.0) <= eps) return SUM_CONV_YES;   /* PNT, any Log power */
    if (g.ad > -0.5 + eps || (fabs(g.ad + 0.5) <= eps && g.lg >= -eps)) return SUM_CONV_NO;
    return SUM_CONV_UNKNOWN;                            /* the Riemann-hypothesis strip */
}

/* One term of the (expanded) summand.  *dir: for a divergent term, the
 * direction of its partial sums (sum_divergence_direction of the comparison
 * model, which has the term's eventual sign: an ASYM model is asymptotic to
 * it, a MEAN or BOUND factor is positive), 0 when unknown. */
static SumConvergence ns_ar_term(Expr* t, const char* var, Expr* k, int* dir) {
    *dir = 0;
    /* the single linear arithmetic factor, if any */
    Expr* const* fs = &t;
    size_t nf = 1;
    if (t->type == EXPR_FUNCTION && t->data.function.head->type == EXPR_SYMBOL &&
        t->data.function.head->data.symbol.name == SYM_Times) {
        fs = t->data.function.args;
        nf = t->data.function.arg_count;
    }
    long lin = -1;
    for (size_t i = 0; i < nf; i++) {
        if (!ns_ar_head(fs[i]) || !ns_mentions_name(fs[i], var)) continue;
        Expr* m = NULL;
        NsArKind kind = ns_ar_kind(fs[i], var, &m);
        expr_free(m);
        if (kind == NS_AR_ASYM) continue;
        if (kind == NS_AR_OTHER || lin >= 0) return SUM_CONV_UNKNOWN;
        lin = (long)i;
    }
    if (lin < 0) {                            /* only Prime / PrimePi */
        Expr* c = ns_ar_subst_asym(t, var);
        SumConvergence v = c ? sum_comparison_convergence(c, k) : SUM_CONV_UNKNOWN;
        if (v == SUM_CONV_NO && g_ns_as_nprod) *dir = sum_divergence_direction(c, k);
        expr_free(c);
        return v;
    }
    /* h: the other factors, which must be smooth (no arithmetic head) */
    Expr* h = expr_new_integer(1);
    for (size_t i = 0; i < nf; i++)
        if ((long)i != lin) h = ns_mk2("Times", h, expr_copy(fs[i]));
    h = eval_and_free(h);
    SumConvergence v = SUM_CONV_UNKNOWN;
    Expr* model = NULL;
    NsArKind kind = ns_ar_kind(fs[lin], var, &model);
    if (h && !ns_ar_mentions(h, var)) {
        if (kind == NS_AR_SIGNED) {
            v = ns_ar_signed(h, k);
        } else if (kind == NS_AR_MEAN) {
            Expr* c = eval_and_free(ns_mk2("Times", expr_copy(model), expr_copy(h)));
            v = sum_comparison_convergence(c, k);
            if (v == SUM_CONV_NO && g_ns_as_nprod) *dir = sum_divergence_direction(c, k);
            expr_free(c);
        } else if (kind == NS_AR_BOUND) {
            Expr* c = eval_and_free(ns_mk2("Times", expr_copy(model), expr_copy(h)));
            SumConvergence up = sum_comparison_convergence(c, k);
            expr_free(c);
            SumConvergence lo = sum_comparison_convergence(h, k);
            v = up == SUM_CONV_YES ? SUM_CONV_YES
              : lo == SUM_CONV_NO  ? SUM_CONV_NO : SUM_CONV_UNKNOWN;
            if (v == SUM_CONV_NO && g_ns_as_nprod) *dir = sum_divergence_direction(h, k);
        }
    }
    expr_free(model);
    expr_free(h);
    return v;
}

/* The verdict on sum_k body(k), k -> Infinity.  *found: the summand has an
 * arithmetic head of var (otherwise the verdict is UNKNOWN and irrelevant).
 * *dir: the direction of a divergent sum, for NProduct (ns_divergent). */
static SumConvergence ns_arith_convergence(Expr* body, const char* var, bool* found,
                                           int* dir) {
    *dir = 0;
    *found = ns_ar_mentions(body, var);
    if (!*found) return SUM_CONV_UNKNOWN;
    NsBind bind; ns_bind_snapshot(&bind, var);
    /* A summand that is not numeric at an index (a symbolic coefficient a,
     * which might be 0) is not this test's to judge: NSum reports it later. */
    double _Complex z0;
    ns_bind_set(&bind, expr_new_integer(7));
    bool numeric = ns_const_machine(expr_copy(body), &z0);
    ns_bind_clear_temp(symtab_get_def(var));             /* the index symbolic again */
    eval_clock_bump();
    if (!numeric) {
        *found = false;
        ns_bind_restore(&bind);
        return SUM_CONV_UNKNOWN;
    }
    Expr* k = expr_new_symbol(var);
    Expr* f = eval_and_free(ns_mk1("Expand", expr_copy(body)));
    SumConvergence v = SUM_CONV_UNKNOWN;
    if (f && ns_ar_mentions(f, var)) {
        Expr* const* ts = &f;
        size_t nt = 1;
        if (f->type == EXPR_FUNCTION && f->data.function.head->type == EXPR_SYMBOL &&
            f->data.function.head->data.symbol.name == SYM_Plus) {
            ts = f->data.function.args;
            nt = f->data.function.arg_count;
        }
        size_t ndiv = 0;
        bool unknown = false;
        for (size_t i = 0; i < nt && !unknown; i++) {
            int dt = 0;
            SumConvergence vt = ns_ar_term(ts[i], var, k, &dt);
            if (vt == SUM_CONV_UNKNOWN) unknown = true;
            else if (vt == SUM_CONV_NO) { ndiv++; *dir = dt; }
        }
        v = unknown ? SUM_CONV_UNKNOWN : ndiv == 0 ? SUM_CONV_YES
          : ndiv == 1 ? SUM_CONV_NO : SUM_CONV_UNKNOWN;
    } else {
        *found = false;                     /* the arithmetic head evaluated away */
    }
    expr_free(f);
    expr_free(k);
    ns_bind_restore(&bind);
    return v;
}

/* ------------------------------------------------------------------ *
 *  The term test along witness subsequences                           *
 * ------------------------------------------------------------------ *
 *
 * A series whose terms do not tend to 0 diverges.  For a smooth summand the
 * far-tail ladder (n = 4, 8, 16, ...) and Sum's own tests see a term that
 * stays large; for a digit or arithmetic function of n they need not: the
 * ladder samples powers of 2, where 1/IntegerLength[n] is small and
 * (-1)^n/DigitCount[n, 2, 1] happens to be 1 -- but only there, and NSum
 * summed (-1)^n/DigitCount[n, 2, 1], which is +-1 at every power of 2, to
 * 3.24 with an accuracy warning.  Each such head has subsequences on which it
 * takes a known value, and on which the term is then a smooth function of the
 * subsequence parameter t:
 *     DigitCount[n, b, e], IntegerLength[n, b]   n = d b^t (digit d, t zeros):
 *                                  DigitCount = 1 (e = d), t (e = 0), else 0,
 *                                  IntegerLength = t + 1
 *     BitLength[n]                 n = 2^t: t + 1
 *     Mod[n, m]                    n = m t + r: r
 *     PrimeOmega, PrimeNu, DivisorSigma[k, .], EulerPhi, MoebiusMu,
 *     LiouvilleLambda, MangoldtLambda       n = p prime: 1, 1, 1 + p^k, p - 1,
 *                                  -1, -1, Log[p]
 * (IntegerLength[n, b] = Floor[Log[b, n]] + 1 and BitLength[n] =
 * Floor[Log[2, n]] + 1 on every subsequence).  With the sign factors (-1)^e
 * dropped, |a| along the subsequence is that smooth function, and a nonzero
 * Limit as t -> Infinity PROVES the divergence: NSum::div.  When no such
 * limit is found, the term is sampled on the same subsequences, far out
 * (n to 2^100, primes to 10^16): a term that is not seen to decay on one of
 * them is not summed (NSum::conv), since no extrapolation of a divergent
 * series is an approximation of anything. */

typedef enum { NS_TT_BASE, NS_TT_MOD, NS_TT_PRIME } NsTtKind;
typedef struct { NsTtKind kind; int64_t b, d; } NsTtFam;   /* BASE (b, d); MOD (m, r) */
#define NS_TT_MAXFAM 32

static bool ns_tt_int_arg(const Expr* e, int64_t lo, int64_t hi, int64_t* out) {
    if (!e || e->type != EXPR_INTEGER || e->data.integer < lo || e->data.integer > hi) return false;
    *out = e->data.integer;
    return true;
}

static void ns_tt_add(NsTtFam* F, int* nf, NsTtKind k, int64_t b, int64_t d) {
    for (int i = 0; i < *nf; i++)
        if (F[i].kind == k && F[i].b == b && F[i].d == d) return;
    if (*nf < NS_TT_MAXFAM) { F[*nf].kind = k; F[*nf].b = b; F[*nf].d = d; (*nf)++; }
}

/* Is e a witness head of var (its index argument exactly var)?  Collects the
 * subsequence families it defines. */
static bool ns_tt_atom(const Expr* e, const char* var, NsTtFam* F, int* nf) {
    if (!e || e->type != EXPR_FUNCTION || e->data.function.head->type != EXPR_SYMBOL) return false;
    const char* h = e->data.function.head->data.symbol.name;
    size_t na = e->data.function.arg_count;
    Expr* const* a = e->data.function.args;
    int64_t b = 10, d = 1;
    if (ns_ar_head(e)) {
        if (h == SYM_Prime || h == SYM_PrimePi) return false;   /* index heads */
        if (na < 1 || a[na - 1]->type != EXPR_SYMBOL || a[na - 1]->data.symbol.name != var) return false;
        if (h == SYM_DivisorSigma && (na != 2 || ns_mentions_name(a[0], var))) return false;
        if (h != SYM_DivisorSigma && na != 1) return false;
        if (F) ns_tt_add(F, nf, NS_TT_PRIME, 0, 0);
        return true;
    }
    if (na < 1 || a[0]->type != EXPR_SYMBOL || a[0]->data.symbol.name != var) return false;
    if (h == SYM_BitLength && na == 1) { if (F) ns_tt_add(F, nf, NS_TT_BASE, 2, 1); return true; }
    if (h == SYM_IntegerLength && (na == 1 || (na == 2 && ns_tt_int_arg(a[1], 2, 36, &b)))) {
        if (F) ns_tt_add(F, nf, NS_TT_BASE, b, 1);
        return true;
    }
    if (h == SYM_DigitCount && na == 3 && ns_tt_int_arg(a[1], 2, 36, &b) &&
        ns_tt_int_arg(a[2], 0, b - 1, &d)) {
        if (F) ns_tt_add(F, nf, NS_TT_BASE, b, d == 0 ? 1 : d);
        return true;
    }
    if (h == SYM_Mod && na == 2 && ns_tt_int_arg(a[1], 2, 12, &b)) {
        if (F) for (int64_t r = 0; r < b; r++) ns_tt_add(F, nf, NS_TT_MOD, b, r);
        return true;
    }
    return false;
}

static void ns_tt_collect(const Expr* e, const char* var, NsTtFam* F, int* nf, int* natoms) {
    if (!e || e->type != EXPR_FUNCTION) return;
    if (ns_tt_atom(e, var, F, nf)) (*natoms)++;
    ns_tt_collect(e->data.function.head, var, F, nf, natoms);
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        ns_tt_collect(e->data.function.args[i], var, F, nf, natoms);
}

/* The index on family f at parameter t (an Expr, consumed). */
static Expr* ns_tt_index(const NsTtFam* f, Expr* t) {
    if (f->kind == NS_TT_BASE)
        return ns_mk2("Times", expr_new_integer(f->d), ns_mk2("Power", expr_new_integer(f->b), t));
    if (f->kind == NS_TT_MOD)
        return ns_mk2("Plus", ns_mk2("Times", expr_new_integer(f->b), t), expr_new_integer(f->d));
    return t;                                             /* the prime p itself */
}

/* The value of witness atom e on family f, in the parameter symbol t; NULL
 * when it is not known there. */
static Expr* ns_tt_value(const Expr* e, const NsTtFam* f, const char* t) {
    const char* h = e->data.function.head->data.symbol.name;
    size_t na = e->data.function.arg_count;
    Expr* const* a = e->data.function.args;
    Expr* T = expr_new_symbol(t);
    if (h == SYM_IntegerLength || h == SYM_BitLength) {
        int64_t b = h == SYM_BitLength ? 2 : 10;
        if (h == SYM_IntegerLength && na == 2) b = a[1]->data.integer;
        if (f->kind == NS_TT_BASE && f->b == b)
            return ns_mk2("Plus", T, expr_new_integer(1));
        /* Floor[Log[b, n]] + 1 holds for every n >= 1 */
        return ns_mk2("Plus", ns_mk1("Floor", ns_mk2("Log", expr_new_integer(b), ns_tt_index(f, T))),
                      expr_new_integer(1));
    }
    if (h == SYM_DigitCount) {
        if (f->kind != NS_TT_BASE || f->b != a[1]->data.integer) { expr_free(T); return NULL; }
        int64_t dig = a[2]->data.integer;
        if (dig == 0) return T;
        expr_free(T);
        return expr_new_integer(dig == f->d ? 1 : 0);
    }
    if (h == SYM_Mod) {
        int64_t m = a[1]->data.integer;
        expr_free(T);
        if (f->kind == NS_TT_MOD && f->b % m == 0) return expr_new_integer(f->d % m);
        if (f->kind == NS_TT_BASE) {                     /* m | b^t eventually */
            int64_t r = m;
            for (int i = 0; i < 64 && r > 1; i++) {
                int64_t g = r, x = f->b;
                while (x) { int64_t y = g % x; g = x; x = y; }
                if (g == 1) break;
                r /= g;
            }
            return r == 1 ? expr_new_integer(0) : NULL;
        }
        return NULL;
    }
    if (f->kind != NS_TT_PRIME) { expr_free(T); return NULL; }
    if (h == SYM_PrimeOmega || h == SYM_PrimeNu) { expr_free(T); return expr_new_integer(1); }
    if (h == SYM_MoebiusMu || h == SYM_LiouvilleLambda) { expr_free(T); return expr_new_integer(-1); }
    if (h == SYM_EulerPhi) return ns_mk2("Plus", T, expr_new_integer(-1));
    if (h == SYM_MangoldtLambda) return ns_mk1("Log", T);
    if (h == SYM_DivisorSigma && na == 2)
        return ns_mk2("Plus", expr_new_integer(1), ns_mk2("Power", T, expr_copy(a[0])));
    expr_free(T);
    return NULL;
}

/* Copy of e with every witness atom of var replaced by its value on f;
 * NULL when one is unknown there. */
static Expr* ns_tt_subst(const Expr* e, const char* var, const NsTtFam* f, const char* t) {
    if (e->type != EXPR_FUNCTION) return expr_copy((Expr*)e);
    if (ns_tt_atom(e, var, NULL, NULL)) return ns_tt_value(e, f, t);
    size_t n = e->data.function.arg_count;
    Expr* nh = ns_tt_subst(e->data.function.head, var, f, t);
    if (!nh) return NULL;
    Expr** a = malloc(sizeof(Expr*) * (n ? n : 1));
    for (size_t i = 0; i < n; i++) {
        a[i] = ns_tt_subst(e->data.function.args[i], var, f, t);
        if (!a[i]) {
            for (size_t j = 0; j < i; j++) expr_free(a[j]);
            free(a);
            expr_free(nh);
            return NULL;
        }
    }
    Expr* out = expr_new_function(nh, a, n);
    free(a);
    return out;
}

/* e without its top-level sign factors (-1)^x, which have modulus 1 at the
 * real x the index gives them. */
static Expr* ns_tt_unsign(const Expr* e) {
    bool times = e->type == EXPR_FUNCTION && e->data.function.head->type == EXPR_SYMBOL &&
                 e->data.function.head->data.symbol.name == SYM_Times;
    size_t n = times ? e->data.function.arg_count : 1;
    Expr* const* fs = times ? e->data.function.args : (Expr* const*)&e;
    Expr** keep = malloc(sizeof(Expr*) * (n + 1));
    size_t k = 0;
    for (size_t i = 0; i < n; i++) {
        const Expr* x = fs[i];
        bool sign = x->type == EXPR_FUNCTION && x->data.function.head->type == EXPR_SYMBOL &&
                    x->data.function.head->data.symbol.name == SYM_Power &&
                    x->data.function.arg_count == 2 &&
                    x->data.function.args[0]->type == EXPR_INTEGER &&
                    x->data.function.args[0]->data.integer == -1;
        if (!sign) keep[k++] = expr_copy((Expr*)x);
    }
    if (k == 0) keep[k++] = expr_new_integer(1);
    Expr* out = k == 1 ? keep[0] : expr_new_function(expr_new_symbol(SYM_Times), keep, k);
    free(keep);
    return out;
}

/* The symbolic test on family f: 1 when |a| along it provably tends to a
 * nonzero limit (or to Infinity), else 0. */
static int ns_tt_symbolic(const Expr* body, const char* var, const NsTtFam* f) {
    const char* t = intern_symbol("NSum`Private`tt$");
    Expr* us = ns_tt_unsign(body);
    Expr* v = ns_tt_subst(us, var, f, t);
    expr_free(us);
    if (!v) return 0;
    Expr* T = expr_new_symbol(t);
    Expr* idx = ns_tt_index(f, T);
    Expr* E = ns_subst_sym(v, var, idx);
    expr_free(idx);
    expr_free(v);
    Expr* L = ns_quiet_eval_tc(ns_mk2("Limit", ns_mk1("Abs", E),
        ns_mk2("Rule", expr_new_symbol(t), expr_new_symbol(SYM_Infinity))), 3);
    int verdict = 0;
    if (L && !ns_mentions_name(L, t) && !ns_has_head(L, SYM_Limit) && !ns_has_head(L, SYM_Interval)) {
        if ((L->type == EXPR_SYMBOL && (L->data.symbol.name == SYM_Infinity ||
                                        L->data.symbol.name == SYM_ComplexInfinity)) ||
            (L->type == EXPR_FUNCTION && L->data.function.head->type == EXPR_SYMBOL &&
             L->data.function.head->data.symbol.name == SYM_DirectedInfinity)) {
            verdict = 1;
        } else {
            double _Complex z;
            if (ns_const_machine(expr_copy(L), &z) && cimag(z) == 0.0 && creal(z) > 0.0 &&
                isfinite(creal(z)))
                verdict = 1;
        }
    }
    expr_free(L);
    return verdict;
}

/* |a_n| at an exact index n (consumed), machine, quietly; < 0 if not a number. */
static double ns_tt_abs_at(const Expr* body, const char* var, Expr* n) {
    Expr* e = ns_subst_sym(body, var, n);
    expr_free(n);
    unsigned long fired = mth_msg_fired_count();
    mth_msg_suppress_push();
    arith_warnings_mute_push();
    double _Complex z;
    bool ok = ns_const_machine(e, &z);
    arith_warnings_mute_pop();
    mth_msg_suppress_pop();
    mth_msg_fired_restore(fired);
    return ok && isfinite(cabs(z)) ? cabs(z) : -1.0;
}

/* The numeric test on family f: true when |a| is seen to decay along it --
 * the last of eight far samples at most half the largest, and no larger than
 * the one before. */
#define NS_TT_SAMPLES 8
static bool ns_tt_decays(const Expr* body, const char* var, const NsTtFam* f) {
    double m[NS_TT_SAMPLES], mx = 0.0;
    for (int i = 0; i < NS_TT_SAMPLES; i++) {
        Expr* n;
        if (f->kind == NS_TT_BASE) {
            /* t up to ~100 bits of n */
            int64_t t = (int64_t)ceil((double)(i + 1) * 100.0 / (NS_TT_SAMPLES * log2((double)f->b)));
            n = ns_tt_index(f, expr_new_integer(t));
        } else if (f->kind == NS_TT_MOD) {
            Expr* t = ns_mk2("Power", expr_new_integer(10), expr_new_integer(2 * i + 2));
            n = ns_tt_index(f, t);
        } else {
            n = ns_mk1("NextPrime", ns_mk2("Power", expr_new_integer(10), expr_new_integer(2 * i + 2)));
        }
        n = ns_quiet_eval(n);
        if (!n || !expr_is_integer_like(n)) { expr_free(n); return false; }
        m[i] = ns_tt_abs_at(body, var, n);
        if (m[i] < 0.0) return false;
        if (m[i] > mx) mx = m[i];
    }
    double last = m[NS_TT_SAMPLES - 1];
    return last <= 0.5 * mx && last <= m[NS_TT_SAMPLES - 2] * (1.0 + 1e-12);
}

/* The term test of a summand with witness heads of var: 1 when the terms
 * provably do not tend to 0 (*fam: the subsequence), -1 when they are not
 * seen to decay on one of the witness subsequences, 0 otherwise (no witness
 * head, or decay on every subsequence). */
static int ns_term_test(Expr* body, const char* var, char* fam, size_t famlen) {
    NsTtFam F[NS_TT_MAXFAM];
    int nf = 0, natoms = 0;
    ns_tt_collect(body, var, F, &nf, &natoms);
    if (natoms == 0 || nf == 0) return 0;
    NsBind bind; ns_bind_snapshot(&bind, var);           /* var symbolic */
    ns_bind_clear_temp(symtab_get_def(var));
    eval_clock_bump();
    int verdict = 0;
    for (int i = 0; i < nf && verdict == 0; i++)
        if (ns_tt_symbolic(body, var, &F[i]) > 0) verdict = 1, F[0] = F[i];
    for (int i = 0; i < nf && verdict == 0; i++)
        if (!ns_tt_decays(body, var, &F[i])) verdict = -1, F[0] = F[i];
    ns_bind_restore(&bind);
    if (verdict != 0) {
        if (F[0].kind == NS_TT_BASE)
            snprintf(fam, famlen, "n = %lld*%lld^t", (long long)F[0].d, (long long)F[0].b);
        else if (F[0].kind == NS_TT_MOD)
            snprintf(fam, famlen, "n = %lld t + %lld", (long long)F[0].b, (long long)F[0].d);
        else
            snprintf(fam, famlen, "the primes");
    }
    return verdict;
}

/* ------------------------------------------------------------------ *
 *  A tail model for the error of an extrapolated arithmetic sum       *
 * ------------------------------------------------------------------ *
 *
 * The integer-only route's error is the disagreement of two extrapolations
 * (or the block engine's own estimate), and both describe the transform, not
 * the sum: on a tail decaying like a power of 1/Log[k] -- the slowest a
 * convergent prime sum can -- every extrapolation is biased the same way, and
 * 1/(Prime[k] Log[Prime[k]]) was 1.519 "with error 0.013" for 1.6366.  An
 * independent estimate is S_n + M_n: the first n terms summed and the rest
 * from a smooth model of the summand, integrated,
 *     M_n = Int_(n + 1/2)^Infinity model(x) dx,
 * with the prime number theorem's second-order forms Prime[k] ~ k (Log[k] +
 * Log[Log[k]] - 1) (Cipolla) and PrimePi[k] ~ k/(Log[k] - 1).  The model is
 * not exact, and the size of its uncertainty is measured by the first-order
 * forms k Log[k] and k/Log[k]: delta = |M_n - M'_n| (the second-order error
 * is smaller by about a factor Log[k]).  When the two estimates of the sum
 * differ by more than delta, the difference is the honest error. */
#define NS_TAIL_HEAD 2000

/* e with Prime[var], PrimePi[var] -> their model in the symbol x and var ->
 * x; NULL if any other arithmetic head of var occurs.  Unevaluated. */
static Expr* ns_ar_tail_model(const Expr* e, const char* var, const char* x, bool crude) {
    if (e->type == EXPR_SYMBOL) {
        if (e->data.symbol.name == var) return expr_new_symbol(x);
        return expr_copy((Expr*)e);
    }
    if (e->type != EXPR_FUNCTION) return expr_copy((Expr*)e);
    if (ns_ar_head(e) && ns_mentions_name(e, var)) {
        Expr* m = NULL;
        NsArKind kind = ns_ar_kind(e, var, &m);
        expr_free(m);
        if (kind != NS_AR_ASYM) return NULL;
        Expr* lx = ns_mk1("Log", expr_new_symbol(x));
        if (e->data.function.head->data.symbol.name == SYM_Prime)
            return ns_mk2("Times", expr_new_symbol(x),
                          crude ? lx : ns_mk2("Plus", lx, ns_mk2("Plus",
                                       ns_mk1("Log", ns_mk1("Log", expr_new_symbol(x))),
                                       expr_new_integer(-1))));
        return ns_mk2("Times", expr_new_symbol(x),
                      ns_mk2("Power", crude ? lx : ns_mk2("Plus", lx, expr_new_integer(-1)),
                             expr_new_integer(-1)));
    }
    Expr* nh = ns_ar_tail_model(e->data.function.head, var, x, crude);
    if (!nh) return NULL;
    size_t n = e->data.function.arg_count;
    Expr** a = malloc(sizeof(Expr*) * (n ? n : 1));
    for (size_t i = 0; i < n; i++) {
        a[i] = ns_ar_tail_model(e->data.function.args[i], var, x, crude);
        if (!a[i]) {
            for (size_t j = 0; j < i; j++) expr_free(a[j]);
            free(a);
            expr_free(nh);
            return NULL;
        }
    }
    Expr* out = expr_new_function(nh, a, n);
    free(a);
    return out;
}

/* Int_lo^Infinity of the model (quiet, CPU-bounded), or false. */
static bool ns_ar_tail_integral(const Expr* body, const char* var, double lo, bool crude,
                                double* out) {
    const char* x = intern_symbol("NSum`Private`x$");
    Expr* m = ns_ar_tail_model(body, var, x, crude);
    if (!m) return false;
    Expr* it[3] = { expr_new_symbol(x), expr_new_real(lo), expr_new_symbol(SYM_Infinity) };
    Expr* ni = ns_mk2("NIntegrate", m, expr_new_function(expr_new_symbol(SYM_List), it, 3));
    Expr* tc = expr_new_function(expr_new_symbol(SYM_CPUTimeConstrained), (Expr*[]){
        ni, expr_new_integer(2), expr_new_symbol(intern_symbol("$Failed")) }, 3);
    double _Complex z;
    bool ok = ns_const_machine(tc, &z) && isfinite(creal(z)) && fabs(cimag(z)) <= 1e-12 * fabs(creal(z));
    if (ok) *out = creal(z);
    return ok;
}

/* The independent estimate S_n + M_n of the sum, and the model's uncertainty
 * delta; false when the summand has no such model. */
static bool ns_arith_tail_estimate(NsCtx* c, double _Complex* est, double* delta) {
    double di, lo;
    if (!c->bind || !c->bind->name || !ns_ar_mentions(c->body, c->bind->name) ||
        !ns_to_double_real(c->di, &di) || di != 1.0 || !ns_to_double_real(c->imin, &lo))
        return false;
    const char* var = c->bind->name;
    long J = NS_TAIL_HEAD;
    if (lo < 1000.0) J += (long)(1000.0 - lo);
    unsigned long fired = mth_msg_fired_count();
    mth_msg_suppress_push();
    NsCSum acc;
    ns_csum_init(&acc);
    bool ok = true;
    for (long j = 0; ok && j < J; j++) {
        double _Complex t;
        ok = ns_term_machine(c, j, &t) && isfinite(creal(t)) && isfinite(cimag(t));
        if (ok) ns_csum_add(&acc, t);
    }
    double M = 0.0, Mc = 0.0;
    ok = ok && ns_ar_tail_integral(c->body, var, lo + (double)J - 0.5, false, &M) &&
         ns_ar_tail_integral(c->body, var, lo + (double)J - 0.5, true, &Mc);
    mth_msg_suppress_pop();
    mth_msg_fired_restore(fired);
    if (!ok) return false;
    *est = ns_csum_value(&acc) + M;
    *delta = fabs(M - Mc);
    return true;
}

/* The error a value of the sum must at least carry: its distance from the
 * independent estimate when that exceeds the model's uncertainty, else 0. */
static double ns_arith_tail_spread(Expr* value, double _Complex est, double delta) {
    double _Complex v;
    if (!value || !ns_to_complex(value, &v)) return 0.0;
    double d = cabs(v - est);
    return d > delta ? d : 0.0;
}

/* ------------------------------------------------------------------ *
 *  Convergence of a smooth summand, decided symbolically              *
 * ------------------------------------------------------------------ *
 *
 * The numeric profile (ns_diverges) sees only terms that are still growing
 * far out; at the convergence boundary -- terms tending to 0 with
 * a_(k+1)/a_k -> 1 -- finitely many samples cannot tell a divergent series
 * from a convergent one (the condensed terms of 1/(k Log[k]) and of
 * 1/k^1.1 are numerically alike), so NSum[1/k] was extrapolated to 4.82 with
 * only NSum::accgl.  The summand at a SYMBOLIC index has no such limit: the
 * tests Sum itself uses (sum_series_convergence: the ratio test with Raabe,
 * the p-test / Bertrand on the growth k^ad Log[k]^lg, the term test,
 * Leibniz for a monotone (-1)^k term, a sum by its terms) decide 1/k,
 * 1/(k Log[k]), 1/Sqrt[k] (divergent), (-1)^k/k and 1/k^1.0001 (convergent)
 * from the expression, for the cost of one evaluation and a growth walk.
 * Anything they cannot read (an unknown head, an oscillation in the boundary
 * band, a symbolic coefficient) is UNKNOWN and NSum proceeds as before.
 *
 * The index is shadowed (Block-like) and the summand evaluated under a CPU
 * budget with every message muted and kept out of Check[]: a summand that
 * is not meant for a symbolic index (an NIntegrate in k, a recursion on
 * integers) must neither talk nor stall.  *dir: the direction of a divergent
 * sum, read only for NProduct (ns_divergent). */
#define NS_SMOOTH_CONV_SECONDS 1
#define NS_SERIES_ORDER 4

/* The leading term c k^-e of the asymptotic expansion of f at k -> Infinity
 * (Series in 1/k, under a CPU budget), owned; NULL when Series does not give
 * one or every coefficient to NS_SERIES_ORDER vanishes.  The coefficient may
 * carry Log[k] (a log-type expansion). */
/* The largest denominator of a Rational in e (0: none). */
static int64_t ns_max_rational_den(const Expr* e) {
    if (!e || e->type != EXPR_FUNCTION) return 0;
    const Expr* h = e->data.function.head;
    if (h->type == EXPR_SYMBOL && h->data.symbol.name == SYM_Rational &&
        e->data.function.arg_count == 2) {
        const Expr* d = e->data.function.args[1];
        return d->type == EXPR_INTEGER ? d->data.integer : INT64_MAX;
    }
    int64_t m = ns_max_rational_den(h);
    for (size_t i = 0; i < e->data.function.arg_count; i++) {
        int64_t d = ns_max_rational_den(e->data.function.args[i]);
        if (d > m) m = d;
    }
    return m;
}

#define NS_SERIES_MAX_DEN 64

static Expr* ns_series_leading(Expr* f, Expr* k) {
    /* A SeriesData is dense in steps of 1/den, so an exponent 1 + 10^-13
     * would ask for 10^13 coefficients: not asked. */
    if (ns_max_rational_den(f) > NS_SERIES_MAX_DEN) return NULL;
    const char* failed = intern_symbol("$Failed");
    Expr* it[3] = { expr_copy(k), expr_new_symbol(SYM_Infinity), expr_new_integer(NS_SERIES_ORDER) };
    Expr* ser = ns_mk2("Series", expr_copy(f), expr_new_function(expr_new_symbol(SYM_List), it, 3));
    Expr* r = eval_and_free(expr_new_function(expr_new_symbol(SYM_CPUTimeConstrained), (Expr*[]){
        ser, expr_new_integer(NS_SMOOTH_CONV_SECONDS), expr_new_symbol(failed) }, 3));
    Expr* L = NULL;
    if (r && r->type == EXPR_FUNCTION && r->data.function.head->type == EXPR_SYMBOL &&
        r->data.function.head->data.symbol.name == SYM_SeriesData &&
        r->data.function.arg_count == 6) {
        Expr** A = r->data.function.args;
        Expr* inv = eval_and_free(ns_mk2("Power", expr_copy(k), expr_new_integer(-1)));
        bool ok = expr_eq(A[0], inv) && A[1]->type == EXPR_INTEGER && A[1]->data.integer == 0 &&
                  A[3]->type == EXPR_INTEGER && A[5]->type == EXPR_INTEGER &&
                  A[5]->data.integer >= 1 && A[2]->type == EXPR_FUNCTION &&
                  A[2]->data.function.head->type == EXPR_SYMBOL &&
                  A[2]->data.function.head->data.symbol.name == SYM_List;
        expr_free(inv);
        for (size_t i = 0; ok && i < A[2]->data.function.arg_count; i++) {
            Expr* c = A[2]->data.function.args[i];
            if (c->type == EXPR_INTEGER && c->data.integer == 0) continue;
            int64_t e = A[3]->data.integer + (int64_t)i;
            /* c (1/k)^(e/den) */
            L = eval_and_free(ns_mk2("Times", expr_copy(c),
                    ns_mk2("Power", expr_copy(k),
                           ns_mk2("Rational", expr_new_integer(-e),
                                  expr_new_integer(A[5]->data.integer)))));
            break;
        }
    }
    if (r) expr_free(r);
    return L;
}

static SumConvergence ns_smooth_convergence(Expr* body, const char* var, int* dir) {
    *dir = 0;
    if (ns_body_is_blackbox(body)) return SUM_CONV_UNKNOWN;
    NsBind bind; ns_bind_snapshot(&bind, var);
    /* not numeric at an index (a symbolic coefficient, which might be 0):
     * NSum reports it later */
    double _Complex z0;
    ns_bind_set(&bind, expr_new_integer(7));
    unsigned long fired = mth_msg_fired_count();
    mth_msg_suppress_push();
    bool numeric = ns_const_machine(expr_copy(body), &z0);
    ns_bind_clear_temp(symtab_get_def(var));             /* the index symbolic again */
    eval_clock_bump();
    SumConvergence v = SUM_CONV_UNKNOWN;
    if (numeric) {
        const char* failed = intern_symbol("$Failed");
        Expr* tc = expr_new_function(expr_new_symbol(SYM_CPUTimeConstrained), (Expr*[]){
            expr_copy(body), expr_new_integer(NS_SMOOTH_CONV_SECONDS),
            expr_new_symbol(failed) }, 3);
        Expr* f = eval_and_free(tc);
        Expr* k = expr_new_symbol(var);
        if (f && !ns_mentions_name(f, failed) && !ns_body_is_blackbox(f)) {
            v = sum_series_convergence(f, k);
            if (v == SUM_CONV_NO && g_ns_as_nprod) *dir = sum_divergence_direction(f, k);
            if (v == SUM_CONV_UNKNOWN) {
                /* A summand the tests cannot read as written -- a difference
                 * whose leading orders cancel (Sqrt[k + 1] - Sqrt[k]) -- by
                 * its leading asymptotic term L, f/L -> 1: the comparison
                 * verdict on L (absolute convergence, the term test, or the
                 * divergence of a one-signed series) transfers to f. */
                Expr* L = ns_series_leading(f, k);
                if (L) {
                    v = sum_comparison_convergence(L, k);
                    if (v == SUM_CONV_NO && g_ns_as_nprod) *dir = sum_divergence_direction(L, k);
                    expr_free(L);
                }
            }
        }
        expr_free(k);
        if (f) expr_free(f);
    }
    mth_msg_suppress_pop();
    mth_msg_fired_restore(fired);
    ns_bind_restore(&bind);
    return v;
}

/* ------------------------------------------------------------------ *
 *  Prime-indexed summands: the prime zeta function                    *
 * ------------------------------------------------------------------ *
 *
 * A summand g(Prime[k]) is a function of the k-th prime, which has no smooth
 * extension in k: Prime[k + 1/2] is not a number, the gaps p_(k+1) - p_k are
 * irregular, and the tail sum_(p > N) p^-s decays like N^(1-s)/log N with an
 * arithmetic remainder that no partial-sum transform models.  The integer-only
 * route (ns_integer_only) can then only extrapolate, and stops at a few digits
 * with NSum::accgl (NSum[1/Prime[k]^2, ...] was 0.452219 for P(2) =
 * 0.4522474200...).  But the tail has an exact, fast-converging representation
 * through the Euler product: for real s > 1 and the primes above p_K,
 *
 *     P_K(s) = sum_(p > p_K) p^-s = sum_(n >= 1) mu(n)/n log zeta_K(n s),
 *     zeta_K(s) = zeta(s) prod_(p <= p_K) (1 - p^-s),
 *
 * (Moebius inversion of log zeta_K(s) = sum_m P_K(m s)/m), whose n-th term is
 * ~ p_(K+1)^(-n s): with p_K >= 997 every term gains ~10 s bits.  So
 *
 *     sum_(k >= imin) g(p_k) = sum_(k = imin)^K g(p_k)  +  sum_(k > K) g(p_k),
 *
 * the head summed exactly, and the tail written through P_K:
 *   - g(p) = sum_j c_j p^(-s_j) (after Expand, numeric c_j, real s_j > 1): the
 *     tail is sum_j c_j P_K(s_j) -- exact, for any real exponents; a factor
 *     Log[p]^m (integer m >= 1) takes the m-th derivative,
 *     sum_(p > p_K) Log[p]^m p^-s = (-1)^m P_K^(m)(s), from the same Moebius
 *     series differentiated term by term (see ns_pz_tail_log):
 *     Log[Prime[k]]/Prime[k]^2 sums to -P'(2);
 *   - otherwise g analytic in t = 1/p at t = 0: Series[g(1/t), {t, 0, M}] =
 *     sum_i c_i t^(e_i) with every e_i > 1, so the tail is sum_i c_i P_K(e_i)
 *     (1/(p^2 - 1), Log[1 - 1/p^2], ...).  The truncation is MEASURED, not
 *     assumed: the truncated series must reproduce g(p_(K+1)) -- the largest
 *     t any tail term sees -- to the working precision, else decline.
 * A summand with Prime[k] and k elsewhere (k/Prime[k]^3), or a term that
 * diverges (s_j <= 1), is left to the other routes. */

#ifdef USE_MPFR
#define NS_PZ_HEAD      168       /* primes <= 997 summed in the head        */
#define NS_PZ_MAX_K     200000    /* lower bound cap (sieve to ~2.8e6)       */
#define NS_PZ_MAX_TERMS 160       /* power terms / series coefficients       */

/* Copy of e with every Prime[var] replaced by the symbol p; NULL when var
 * occurs anywhere else.  *hit counts the replacements. */
static Expr* ns_pz_subst(const Expr* e, const char* var, const char* p, int* hit) {
    if (e->type == EXPR_SYMBOL) {
        if (e->data.symbol.name == var) return NULL;
        return expr_copy((Expr*)e);
    }
    if (e->type != EXPR_FUNCTION) return expr_copy((Expr*)e);
    const Expr* h = e->data.function.head;
    if (h->type == EXPR_SYMBOL && h->data.symbol.name == SYM_Prime &&
        e->data.function.arg_count == 1 && e->data.function.args[0]->type == EXPR_SYMBOL &&
        e->data.function.args[0]->data.symbol.name == var) {
        (*hit)++;
        return expr_new_symbol(p);
    }
    Expr* nh = ns_pz_subst(h, var, p, hit);
    if (!nh) return NULL;
    size_t n = e->data.function.arg_count;
    Expr** a = malloc(sizeof(Expr*) * (n ? n : 1));
    for (size_t i = 0; i < n; i++) {
        a[i] = ns_pz_subst(e->data.function.args[i], var, p, hit);
        if (!a[i]) {
            for (size_t j = 0; j < i; j++) expr_free(a[j]);
            free(a);
            expr_free(nh);
            return NULL;
        }
    }
    Expr* out = expr_new_function(nh, a, n);
    free(a);
    return out;
}

/* mu(n) by trial division (n is small: at most a few hundred). */
static int ns_pz_moebius(long n) {
    int mu = 1;
    for (long d = 2; d * d <= n; d++) {
        if (n % d) continue;
        n /= d;
        if (n % d == 0) return 0;
        mu = -mu;
    }
    if (n > 1) mu = -mu;
    return mu;
}

/* The first `count` primes (a sieve to the Rosser-Schoenfeld bound). */
static long* ns_pz_primes(long count) {
    double n = (double)(count < 6 ? 6 : count);
    long lim = (long)(n * (log(n) + log(log(n)))) + 16;
    unsigned char* comp = calloc((size_t)lim + 1, 1);
    long* pr = malloc(sizeof(long) * (size_t)count);
    if (!comp || !pr) { free(comp); free(pr); return NULL; }
    long got = 0;
    for (long i = 2; i <= lim && got < count; i++) {
        if (comp[i]) continue;
        pr[got++] = i;
        for (long j = i * i; j <= lim; j += i) comp[j] = 1;
    }
    free(comp);
    if (got < count) { free(pr); return NULL; }
    return pr;
}

/* P_K(s) = sum over the primes above pr[K-1] of p^-s, real s > 1, into out
 * (absolute error ~2^-(wp - 8)). */
static void ns_pz_tail(mpfr_t out, const mpfr_t s, const long* pr, long K, long wp) {
    mpfr_prec_t P = (mpfr_prec_t)wp;
    mpfr_t ns, z, f, L;
    mpfr_inits2(P, ns, z, f, L, (mpfr_ptr)0);
    mpfr_set_ui(out, 0, MPFR_RNDN);
    double lq = log2((double)pr[K]);              /* first prime of the tail */
    double sd = mpfr_get_d(s, MPFR_RNDN);
    for (long n = 1; n < 4096; n++) {
        /* |term| ~ q^(-n s)/n against the absolute budget 2^-(wp - 8) */
        if (n > 1 && (double)n * sd * lq > (double)wp + 8.0) break;
        int mu = ns_pz_moebius(n);
        if (mu == 0) continue;
        mpfr_mul_ui(ns, s, (unsigned long)n, MPFR_RNDN);
        mpfr_zeta(z, ns, MPFR_RNDN);
        mpfr_neg(L, ns, MPFR_RNDN);
        for (long i = 0; i < K; i++) {
            /* a factor 1 - p^-ns below 2^-(wp + 24) moves log zeta_K by less
             * than the budget even summed over every remaining prime */
            if ((double)n * sd * log2((double)pr[i]) > (double)wp + 24.0) break;
            mpfr_set_ui(f, (unsigned long)pr[i], MPFR_RNDN);
            mpfr_pow(f, f, L, MPFR_RNDN);          /* p^-ns */
            mpfr_ui_sub(f, 1, f, MPFR_RNDN);
            mpfr_mul(z, z, f, MPFR_RNDN);
        }
        mpfr_log(f, z, MPFR_RNDN);
        mpfr_div_si(f, f, n * (long)mu, MPFR_RNDN);
        mpfr_add(out, out, f, MPFR_RNDN);
    }
    mpfr_clears(ns, z, f, L, (mpfr_ptr)0);
}

/* sum over the primes above pr[K-1] of Log[p]^m p^-s, real s > 1, m >= 0,
 * into out (absolute error ~2^-(wp - 8)); false when it cannot be computed.
 *
 * It is (-1)^m times the m-th derivative of P_K(s) = sum_n mu(n)/n F(n s),
 * F = log zeta_K, so
 *     sum_(p > p_K) Log[p]^m p^-s = (-1)^m sum_n mu(n) n^(m-1) F^(m)(n s),
 * with the n-th term ~ n^(m-1) Log[q]^m q^(-n s) for the first tail prime q.
 * F^(m)(x) is m! times the t^m coefficient of log Z(x + t), Z the Taylor
 * series of zeta_K(x + t) = zeta(x + t) prod_(p <= p_K) (1 - p^-x e^(-t Log p)):
 * zeta's jet comes from arb (flint_zeta_jet_mpfr), each Euler factor's from
 * its exponential, and the logarithm from the recurrence
 *     j b_j z_0 = j z_j - sum_(i=1)^(j-1) i b_i z_(j-i). */
#define NS_PZ_MAX_LOGPOW 16
static bool ns_pz_tail_invlog(mpfr_t out, const mpfr_t s0, int m, const long* pr, long K,
                              long wp);
static bool ns_pz_tail_log(mpfr_t out, const mpfr_t s, int m, const long* pr, long K,
                           long wp) {
    if (m == 0) { ns_pz_tail(out, s, pr, K, wp); return true; }
    if (m < 0) return ns_pz_tail_invlog(out, s, -m, pr, K, wp);
    if (m > NS_PZ_MAX_LOGPOW) return false;
    mpfr_prec_t P = (mpfr_prec_t)(wp + 8 * m);
    int len = m + 1;
    mpfr_t z[NS_PZ_MAX_LOGPOW + 1], b[NS_PZ_MAX_LOGPOW + 1], fc[NS_PZ_MAX_LOGPOW + 1],
           w[NS_PZ_MAX_LOGPOW + 1];
    for (int j = 0; j < len; j++) {
        mpfr_init2(z[j], P); mpfr_init2(b[j], P); mpfr_init2(fc[j], P); mpfr_init2(w[j], P);
    }
    mpfr_t x, q, lp, tmp, acc;
    mpfr_inits2(P, x, q, lp, tmp, acc, (mpfr_ptr)0);
    mpfr_set_ui(acc, 0, MPFR_RNDN);
    double lq = log2((double)pr[K]);
    double lnq = log((double)pr[K]);
    double sd = mpfr_get_d(s, MPFR_RNDN);
    bool ok = true;
    for (long n = 1; n < 4096 && ok; n++) {
        /* |term| ~ n^(m-1) Log[q]^m q^(-n s) against 2^-(wp - 8) */
        if (n > 1 && (double)n * sd * lq - (double)(m - 1) * log2((double)n)
                         - (double)m * log2(lnq) > (double)wp + 8.0)
            break;
        int mu = ns_pz_moebius(n);
        if (mu == 0) continue;
        mpfr_mul_ui(x, s, (unsigned long)n, MPFR_RNDN);
        if (!flint_zeta_jet_mpfr(z, len, x)) { ok = false; break; }
        for (long i = 0; i < K; i++) {
            /* the factor's t-terms are ~ p^-x Log[p]^j: once below the budget
             * they are for every larger prime too */
            double lpd = log((double)pr[i]);
            if ((double)n * sd * log2((double)pr[i]) - (double)m * log2(lpd + 1.0)
                    > (double)wp + 24.0)
                break;
            /* fc_j = [t^j] (1 - q e^(-t lp)): 1 - q, then -q (-lp)^j / j! */
            mpfr_set_ui(lp, (unsigned long)pr[i], MPFR_RNDN);
            mpfr_log(lp, lp, MPFR_RNDN);
            mpfr_set_ui(q, (unsigned long)pr[i], MPFR_RNDN);
            mpfr_neg(tmp, x, MPFR_RNDN);
            mpfr_pow(q, q, tmp, MPFR_RNDN);              /* p^-x */
            mpfr_ui_sub(fc[0], 1, q, MPFR_RNDN);
            mpfr_neg(tmp, q, MPFR_RNDN);
            for (int j = 1; j < len; j++) {
                mpfr_mul(tmp, tmp, lp, MPFR_RNDN);
                mpfr_neg(tmp, tmp, MPFR_RNDN);
                mpfr_div_ui(tmp, tmp, (unsigned long)j, MPFR_RNDN);
                mpfr_set(fc[j], tmp, MPFR_RNDN);
            }
            /* z <- z fc, truncated after t^m */
            for (int j = 0; j < len; j++) {
                mpfr_set_ui(w[j], 0, MPFR_RNDN);
                for (int a = 0; a <= j; a++) {
                    mpfr_mul(tmp, z[a], fc[j - a], MPFR_RNDN);
                    mpfr_add(w[j], w[j], tmp, MPFR_RNDN);
                }
            }
            for (int j = 0; j < len; j++) mpfr_set(z[j], w[j], MPFR_RNDN);
        }
        /* b = log z: the recurrence fills b_1 .. b_m */
        for (int j = 1; j < len; j++) {
            mpfr_mul_ui(b[j], z[j], (unsigned long)j, MPFR_RNDN);
            for (int i = 1; i < j; i++) {
                mpfr_mul(tmp, b[i], z[j - i], MPFR_RNDN);
                mpfr_mul_ui(tmp, tmp, (unsigned long)i, MPFR_RNDN);
                mpfr_sub(b[j], b[j], tmp, MPFR_RNDN);
            }
            mpfr_div(b[j], b[j], z[0], MPFR_RNDN);
            mpfr_div_ui(b[j], b[j], (unsigned long)j, MPFR_RNDN);
        }
        /* mu(n) n^(m-1) F^(m)(n s) = mu(n) n^(m-1) m! b_m */
        mpfr_set(tmp, b[m], MPFR_RNDN);
        for (int j = 2; j <= m; j++) mpfr_mul_ui(tmp, tmp, (unsigned long)j, MPFR_RNDN);
        for (int j = 1; j < m; j++) mpfr_mul_ui(tmp, tmp, (unsigned long)n, MPFR_RNDN);
        if (mu < 0) mpfr_neg(tmp, tmp, MPFR_RNDN);
        mpfr_add(acc, acc, tmp, MPFR_RNDN);
    }
    if (ok) {
        if (m & 1) mpfr_neg(acc, acc, MPFR_RNDN);
        mpfr_set(out, acc, MPFR_RNDN);
        ok = mpfr_number_p(out);
    }
    for (int j = 0; j < len; j++) {
        mpfr_clear(z[j]); mpfr_clear(b[j]); mpfr_clear(fc[j]); mpfr_clear(w[j]);
    }
    mpfr_clears(x, q, lp, tmp, acc, (mpfr_ptr)0);
    return ok;
}

/* sum over the primes above pr[K-1] of p^-s0 Log[p]^-m, real s0 >= 1, integer
 * m >= 1 (s0 = 1 included: sum 1/(p Log[p]) converges), into out (absolute
 * error ~2^-(wp - 8)); false when it cannot be computed.
 *
 * The extrapolation of partial sums has no model for such a tail -- it decays
 * like 1/Log[p_K]^m, the slowest a convergent prime sum can, and its partial
 * sums are irregular -- so NSum[1/(Prime[k] Log[Prime[k]])] came back 1.519
 * with a stated error of 0.013 (the sum is 1.63661632335126...).  The tail is
 * an integral of the prime zeta tail instead: from
 *     Int_s0^Infinity (t - s0)^(m-1) e^(-t L) dt = (m-1)! L^-m e^(-s0 L),
 * L = Log[p], summed over p > p_K (Tonelli: every term is positive),
 *     sum_(p > p_K) p^-s0 Log[p]^-m
 *         = 1/(m-1)! Int_s0^Infinity (t - s0)^(m-1) P_K(t) dt,
 * and with P_K(t) = sum_n mu(n)/n F(n t), F = log zeta_K, x = n t,
 *     = 1/(m-1)! sum_n mu(n) n^(-1-m) J_n,
 *     J_n = Int_(a_n)^Infinity (x - a_n)^(m-1) F(x) dx,   a_n = n s0.
 * J_n ~ q^(-a_n) (q = pr[K], the first tail prime), so the n-sum stops where
 * that clears the budget.  F = log zeta + sum_(p <= p_K) log(1 - p^-x), and
 * the Euler factors integrate in closed form,
 *     Int_a^Infinity (x - a)^(m-1) log(1 - p^-x) dx
 *         = -(m-1)! sum_(j >= 1) p^(-j a) / (j (j Log[p])^m),
 * a series in p^-a; so the only quadrature is of log zeta(x), one zeta value
 * per node.  The parts are each O(1) while J_n is ~q^(-a_n): the cancellation
 * is of absolute size only and costs nothing at an absolute budget.  One
 * sweep of log zeta over the segments [j s0, (j + 1) s0] (j <= N) and then in
 * chunks of NS_PZ_IL_CHUNK out to where log zeta(x) ~ 2^-x clears the budget
 * gives every Z_n = Int_(a_n)^Infinity (x - a_n)^(m-1) log zeta, through the
 * moments Int x^i log zeta of each piece ((x - a)^(m-1) expanded, with guard
 * bits for the expansion's cancellation).  At x = 1 (s0 = 1) log zeta has
 * the pole's -Log[x - 1], integrable: that segment integrates the analytic
 * Log[(x - 1) zeta(x)] and adds Int_1^2 x^i (-Log[x - 1]) dx
 * = sum_r Binomial[i, r]/(r + 1)^2 exactly.  Clenshaw-Curtis on each piece,
 * tanh-sinh where it does not settle. */
#define NS_PZ_MAX_INVLOG 4
#define NS_PZ_IL_CHUNK   16

typedef struct { int pw; bool reg; } NsPzZ;

/* x^pw log zeta(x), or x^pw log((x - 1) zeta(x)) when reg (= 0 at x = 1). */
static bool ns_pz_logzeta(void* vc, const mpfr_t x, mpfr_t out_re, mpfr_t out_im) {
    const NsPzZ* c = (const NsPzZ*)vc;
    mpfr_set_ui(out_im, 0, MPFR_RNDN);
    int c1 = mpfr_cmp_ui(x, 1);
    if (c1 < 0 || (c1 == 0 && !c->reg)) return false;
    mpfr_prec_t P = mpfr_get_prec(out_re);
    if (c1 == 0) {
        mpfr_set_ui(out_re, 0, MPFR_RNDN);               /* (x - 1) zeta(x) -> 1 */
        return true;
    }
    mpfr_t z, u;
    mpfr_inits2(P, z, u, (mpfr_ptr)0);
    if (!flint_zeta_jet_mpfr(&z, 1, x))        /* arb's zeta, several times MPFR's speed */
        mpfr_zeta(z, x, MPFR_RNDN);
    if (c->reg) {
        mpfr_sub_ui(u, x, 1, MPFR_RNDN);
        mpfr_mul(z, z, u, MPFR_RNDN);
    }
    mpfr_log(out_re, z, MPFR_RNDN);
    for (int i = 0; i < c->pw; i++) mpfr_mul(out_re, out_re, x, MPFR_RNDN);
    bool ok = mpfr_number_p(out_re);
    mpfr_clears(z, u, (mpfr_ptr)0);
    return ok;
}

/* Int_a^b x^i log zeta(x) (or its regularised form) into out, to an absolute
 * tol. */
static bool ns_pz_il_piece(mpfr_t out, const mpfr_t a, const mpfr_t b, int i, bool reg,
                           long bits, mpfr_srcptr tol, CcCache* cache) {
    NsPzZ ctx = { i, reg };
    mpfr_t im;
    mpfr_init2(im, (mpfr_prec_t)bits);
    double err;
    bool got = ccquad_mpfr(ns_pz_logzeta, &ctx, a, b, bits, 0.0, tol, cache, out, im, &err);
    if (!got)
        got = denint_tanhsinh_mpfr_abs(ns_pz_logzeta, &ctx, a, b, bits, 0.0, tol, 12,
                                       out, im, &err);
    mpfr_clear(im);
    return got && mpfr_number_p(out);
}

static bool ns_pz_tail_invlog(mpfr_t out, const mpfr_t s0, int m, const long* pr, long K,
                              long wp) {
    if (m < 1 || m > NS_PZ_MAX_INVLOG || mpfr_cmp_ui(s0, 1) < 0) return false;
    double sd = mpfr_get_d(s0, MPFR_RNDN);
    double lq = log2((double)pr[K]);
    long N = (long)ceil(((double)wp + 16.0) / (sd * lq));   /* J_n ~ q^(-n s0) */
    if (N < 1) N = 1;
    double X = (double)wp + 24.0;                            /* log zeta(X) ~ 2^-X */
    if (X < (double)(N + 1) * sd) X = (double)(N + 1) * sd;
    long nchunk = (long)ceil((X - (double)(N + 1) * sd) / NS_PZ_IL_CHUNK);
    if (N > 4096 || nchunk > 4096) return false;
    long npiece = N + nchunk;                                /* pieces 1 .. npiece */
    long bits = wp + 16 + (long)((m - 1) * log2(X + 1.0)) + 8;
    mpfr_prec_t P = (mpfr_prec_t)bits;
    /* M[j][i] = Int over piece j of x^i log zeta(x) */
    mpfr_t* M = malloc(sizeof(mpfr_t) * (size_t)(npiece + 1) * (size_t)m);
    if (!M) return false;
    for (long q = 0; q < (npiece + 1) * m; q++) mpfr_init2(M[q], P);
    mpfr_t a, b, tol, acc, J, t, an, w, lp, pa, pj;
    mpfr_inits2(P, a, b, tol, acc, J, t, an, w, lp, pa, pj, (mpfr_ptr)0);
    mpfr_set_ui(tol, 1, MPFR_RNDN);
    mpfr_div_2si(tol, tol, (long)wp + 12, MPFR_RNDN);
    CcCache* cache = ccquad_cache_new(bits);
    bool ok = cache != NULL;
    for (long j = 1; ok && j <= npiece; j++) {
        if (j <= N) {
            mpfr_mul_ui(a, s0, (unsigned long)j, MPFR_RNDN);
            mpfr_mul_ui(b, s0, (unsigned long)(j + 1), MPFR_RNDN);
        } else {
            mpfr_mul_ui(a, s0, (unsigned long)(N + 1), MPFR_RNDN);
            mpfr_add_ui(a, a, (unsigned long)((j - N - 1) * NS_PZ_IL_CHUNK), MPFR_RNDN);
            mpfr_add_ui(b, a, NS_PZ_IL_CHUNK, MPFR_RNDN);
        }
        bool singular = mpfr_cmp_ui(a, 1) == 0;
        for (int i = 0; ok && i < m; i++) {
            mpfr_ptr Mi = M[j * m + i];
            ok = ns_pz_il_piece(Mi, a, b, i, singular, bits, tol, cache);
            if (ok && singular) {
                /* + Int_1^2 x^i (-Log[x - 1]) dx = sum_r Binomial[i, r]/(r + 1)^2 */
                long binom = 1;
                for (int r = 0; r <= i; r++) {
                    if (r > 0) binom = binom * (i - r + 1) / r;
                    mpfr_set_si(t, binom, MPFR_RNDN);
                    mpfr_div_ui(t, t, (unsigned long)((r + 1) * (r + 1)), MPFR_RNDN);
                    mpfr_add(Mi, Mi, t, MPFR_RNDN);
                }
            }
        }
    }
    /* tail = 1/(m-1)! sum_n mu(n) n^(-1-m) (Z_n + E_n) */
    mpfr_set_ui(acc, 0, MPFR_RNDN);
    for (long n = 1; ok && n <= N; n++) {
        int mu = ns_pz_moebius(n);
        if (mu == 0) continue;
        mpfr_mul_ui(an, s0, (unsigned long)n, MPFR_RNDN);          /* a_n */
        /* Z_n = sum_i C(m-1, i) (-a_n)^(m-1-i) sum_(j >= n) M[j][i] */
        mpfr_set_ui(J, 0, MPFR_RNDN);
        for (int i = 0; i < m; i++) {
            mpfr_set_ui(t, 1, MPFR_RNDN);
            for (int r = 0; r < m - 1 - i; r++) mpfr_mul(t, t, an, MPFR_RNDN);
            if ((m - 1 - i) & 1) mpfr_neg(t, t, MPFR_RNDN);
            long binom = 1;
            for (int r = 1; r <= i; r++) binom = binom * (m - 1 - i + r) / r;
            mpfr_mul_si(t, t, binom, MPFR_RNDN);
            mpfr_set_ui(w, 0, MPFR_RNDN);
            for (long j = n; j <= npiece; j++) mpfr_add(w, w, M[j * m + i], MPFR_RNDN);
            mpfr_mul(t, t, w, MPFR_RNDN);
            mpfr_add(J, J, t, MPFR_RNDN);
        }
        /* E_n = -(m-1)! sum_(p <= p_K) sum_j p^(-j a_n) / (j (j Log[p])^m) */
        mpfr_set_ui(w, 0, MPFR_RNDN);
        for (long i = 0; i < K; i++) {
            double l2p = log2((double)pr[i]);
            if ((double)n * sd * l2p > (double)bits + 8.0) break;
            mpfr_set_ui(lp, (unsigned long)pr[i], MPFR_RNDN);
            mpfr_log(lp, lp, MPFR_RNDN);
            mpfr_set_ui(pa, (unsigned long)pr[i], MPFR_RNDN);
            mpfr_neg(t, an, MPFR_RNDN);
            mpfr_pow(pa, pa, t, MPFR_RNDN);                         /* p^-a_n */
            mpfr_set(pj, pa, MPFR_RNDN);
            for (long jj = 1; (double)jj * (double)n * sd * l2p <= (double)bits + 8.0; jj++) {
                mpfr_set(t, pj, MPFR_RNDN);
                for (int r = 0; r < m; r++) {
                    mpfr_div(t, t, lp, MPFR_RNDN);
                    mpfr_div_ui(t, t, (unsigned long)jj, MPFR_RNDN);
                }
                mpfr_div_ui(t, t, (unsigned long)jj, MPFR_RNDN);
                mpfr_add(w, w, t, MPFR_RNDN);
                mpfr_mul(pj, pj, pa, MPFR_RNDN);
            }
        }
        for (int r = 2; r < m; r++) mpfr_mul_ui(w, w, (unsigned long)r, MPFR_RNDN);
        mpfr_sub(J, J, w, MPFR_RNDN);
        for (int r = 0; r < m + 1; r++) mpfr_div_ui(J, J, (unsigned long)n, MPFR_RNDN);
        if (mu < 0) mpfr_neg(J, J, MPFR_RNDN);
        mpfr_add(acc, acc, J, MPFR_RNDN);
    }
    if (ok) {
        for (int r = 2; r < m; r++) mpfr_div_ui(acc, acc, (unsigned long)r, MPFR_RNDN);
        mpfr_set(out, acc, MPFR_RNDN);
        ok = mpfr_number_p(out);
    }
    if (cache) ccquad_cache_free(cache);
    mpfr_clears(a, b, tol, acc, J, t, an, w, lp, pa, pj, (mpfr_ptr)0);
    for (long q = 0; q < (npiece + 1) * m; q++) mpfr_clear(M[q]);
    free(M);
    return ok;
}

/* A numeric Expr's parts at wp bits (numericalized first). */
static bool ns_pz_value(const Expr* e, long wp, mpfr_t re, mpfr_t im) {
    NumericSpec sp; sp.mode = NUMERIC_MODE_MPFR; sp.bits = wp;
    Expr* v = numericalize(e, sp);
    if (!v) return false;
    bool inexact;
    bool ok = get_approx_mpfr(v, re, im, &inexact) && mpfr_number_p(re) && mpfr_number_p(im);
    expr_free(v);
    return ok;
}

static void ns_pz_free_terms(Expr** c, mpfr_t* s, int n) {
    for (int k = 0; k < n; k++) { expr_free(c[k]); mpfr_clear(s[k]); }
}

/* Log[p]^m (m a nonzero machine integer, -NS_PZ_MAX_INVLOG <= m <=
 * NS_PZ_MAX_LOGPOW; Log[p] itself is m = 1): m, else 0. */
static int ns_pz_logpow(const Expr* f, const char* p) {
    const Expr* base = f;
    int m = 1;
    if (f->type == EXPR_FUNCTION && f->data.function.head->type == EXPR_SYMBOL &&
        f->data.function.head->data.symbol.name == SYM_Power && f->data.function.arg_count == 2) {
        const Expr* e = f->data.function.args[1];
        if (e->type != EXPR_INTEGER || e->data.integer == 0 ||
            e->data.integer < -NS_PZ_MAX_INVLOG || e->data.integer > NS_PZ_MAX_LOGPOW)
            return 0;
        m = (int)e->data.integer;
        base = f->data.function.args[0];
    }
    if (base->type == EXPR_FUNCTION && base->data.function.head->type == EXPR_SYMBOL &&
        base->data.function.head->data.symbol.name == SYM_Log &&
        base->data.function.arg_count == 1 && base->data.function.args[0]->type == EXPR_SYMBOL &&
        base->data.function.args[0]->data.symbol.name == p)
        return m;
    return 0;
}

/* g as sum_j c_j Log[p]^(m_j) p^(-s_j), real s_j > 1, integer m_j >= 0: fills
 * c (Exprs), s and lm and returns the count, or -1. */
static int ns_pz_powers(const Expr* g, const char* p, Expr** c, mpfr_t* s, int* lm, long wp) {
    const Expr* const* terms = (const Expr* const*)&g;
    size_t nt = 1;
    if (g->type == EXPR_FUNCTION && g->data.function.head->type == EXPR_SYMBOL &&
        g->data.function.head->data.symbol.name == SYM_Plus) {
        terms = (const Expr* const*)g->data.function.args;
        nt = g->data.function.arg_count;
    }
    if (nt > NS_PZ_MAX_TERMS) return -1;
    int n = 0;
    for (size_t i = 0; i < nt; i++) {
        const Expr* t = terms[i];
        const Expr* const* fs = (const Expr* const*)&t;
        size_t nf = 1;
        if (t->type == EXPR_FUNCTION && t->data.function.head->type == EXPR_SYMBOL &&
            t->data.function.head->data.symbol.name == SYM_Times) {
            fs = (const Expr* const*)t->data.function.args;
            nf = t->data.function.arg_count;
        }
        const Expr* ex = NULL;
        Expr* coef = expr_new_integer(1);
        bool ok = true;
        int mlog = 0;
        for (size_t j = 0; j < nf && ok; j++) {
            const Expr* f = fs[j];
            int ml = mlog == 0 ? ns_pz_logpow(f, p) : 0;
            if (ml != 0) {
                mlog = ml;
            } else if (!ex && f->type == EXPR_FUNCTION && f->data.function.head->type == EXPR_SYMBOL &&
                f->data.function.head->data.symbol.name == SYM_Power &&
                f->data.function.arg_count == 2 && f->data.function.args[0]->type == EXPR_SYMBOL &&
                f->data.function.args[0]->data.symbol.name == p) {
                ex = f->data.function.args[1];
            } else if (ns_mentions_name(f, p) || !expr_is_numeric_quantity(f)) {
                ok = false;
            } else {
                coef = eval_and_free(ns_mk2("Times", coef, expr_copy((Expr*)f)));
            }
        }
        mpfr_t im;
        mpfr_init2(im, (mpfr_prec_t)wp);
        mpfr_init2(s[n], (mpfr_prec_t)wp);
        ok = ok && ex && !ns_mentions_name(ex, p) && ns_pz_value(ex, wp, s[n], im) &&
             mpfr_zero_p(im);
        if (ok) {
            mpfr_neg(s[n], s[n], MPFR_RNDN);
            /* a convergent term only: s > 1, or s = 1 with a Log[p]^-m factor */
            ok = mpfr_cmp_ui(s[n], 1) > 0 || (mlog < 0 && mpfr_cmp_ui(s[n], 1) == 0);
        }
        mpfr_clear(im);
        if (!ok) {
            mpfr_clear(s[n]);
            expr_free(coef);
            ns_pz_free_terms(c, s, n);
            return -1;
        }
        lm[n] = mlog;
        c[n++] = coef;
    }
    return n;
}

/* g analytic in t = 1/p at 0: its Series to t^order, as sum_i c_i p^(-e_i)
 * with every e_i > 1; the count, or -1. */
static int ns_pz_series(const Expr* g, const char* p, int order, Expr** c, mpfr_t* s, int* lm,
                        long wp) {
    const char* t = intern_symbol("NSum`Private`t$");
    Expr* sub = ns_mk2("ReplaceAll", expr_copy((Expr*)g),
                       ns_mk2("Rule", expr_new_symbol(p),
                              ns_mk2("Power", expr_new_symbol(t), expr_new_integer(-1))));
    Expr* it[3] = { expr_new_symbol(t), expr_new_integer(0), expr_new_integer(order) };
    Expr* ser = ns_mk2("Series", sub, expr_new_function(expr_new_symbol(SYM_List), it, 3));
    Expr* tca[3] = { ser, expr_new_integer(5), expr_new_symbol(intern_symbol("$Failed")) };
    Expr* tc = expr_new_function(expr_new_symbol(SYM_CPUTimeConstrained), tca, 3);
    Expr* r = eval_and_free(ns_mk1("Quiet", tc));
    int n = -1;
    if (r && r->type == EXPR_FUNCTION && r->data.function.head->type == EXPR_SYMBOL &&
        r->data.function.head->data.symbol.name == SYM_SeriesData &&
        r->data.function.arg_count == 6) {
        Expr** A = r->data.function.args;
        const Expr* cl = A[2];
        bool ok = A[3]->type == EXPR_INTEGER && A[5]->type == EXPR_INTEGER &&
                  cl->type == EXPR_FUNCTION && cl->data.function.head->type == EXPR_SYMBOL &&
                  cl->data.function.head->data.symbol.name == SYM_List &&
                  cl->data.function.arg_count <= NS_PZ_MAX_TERMS;
        int64_t nmin = ok ? A[3]->data.integer : 0, den = ok ? A[5]->data.integer : 1;
        ok = ok && den >= 1;
        n = 0;
        for (size_t i = 0; ok && i < cl->data.function.arg_count; i++) {
            const Expr* ci = cl->data.function.args[i];
            if (ci->type == EXPR_INTEGER && ci->data.integer == 0) continue;
            /* every exponent (nmin + i)/den present must exceed 1 */
            if (nmin + (int64_t)i <= den || ns_mentions_name(ci, t) ||
                !expr_is_numeric_quantity(ci)) { ok = false; break; }
            c[n] = expr_copy((Expr*)ci);
            mpfr_init2(s[n], (mpfr_prec_t)wp);
            mpfr_set_si(s[n], (long)(nmin + (int64_t)i), MPFR_RNDN);
            mpfr_div_si(s[n], s[n], (long)den, MPFR_RNDN);
            lm[n] = 0;
            n++;
        }
        if (!ok || n == 0) {
            ns_pz_free_terms(c, s, n);
            n = -1;
        }
    }
    if (r) expr_free(r);
    return n;
}

/* The summand at the integer index k, at wp bits; false if not numeric. */
static bool ns_pz_term(NsBind* bind, Expr* body, long k, long wp, mpfr_t re, mpfr_t im) {
    ns_bind_set(bind, expr_new_integer(k));
    Expr* t = eval_and_free(expr_copy(body));
    bool ok = t && ns_pz_value(t, wp, re, im);
    if (t) expr_free(t);
    return ok;
}

/* Does the truncated series sum_i c_i q^(-s_i) reproduce g(q) = term K+1 to
 * 2^-(target + 8) relative? */
static bool ns_pz_series_holds(NsBind* bind, Expr* body, const long* pr, long K,
                               Expr** c, mpfr_t* s, int n, long wp, long target) {
    mpfr_prec_t P = (mpfr_prec_t)wp;
    mpfr_t vr, vi, er, ei, tr, ti, q;
    mpfr_inits2(P, vr, vi, er, ei, tr, ti, q, (mpfr_ptr)0);
    bool ok = ns_pz_term(bind, body, K + 1, wp, vr, vi);
    mpfr_set_ui(er, 0, MPFR_RNDN);
    mpfr_set_ui(ei, 0, MPFR_RNDN);
    for (int i = 0; i < n && ok; i++) {
        ok = ns_pz_value(c[i], wp, tr, ti);
        mpfr_neg(q, s[i], MPFR_RNDN);
        mpfr_ui_pow(q, (unsigned long)pr[K], q, MPFR_RNDN);
        mpfr_mul(tr, tr, q, MPFR_RNDN);
        mpfr_mul(ti, ti, q, MPFR_RNDN);
        mpfr_add(er, er, tr, MPFR_RNDN);
        mpfr_add(ei, ei, ti, MPFR_RNDN);
    }
    if (ok) {
        mpfr_sub(er, er, vr, MPFR_RNDN);
        mpfr_sub(ei, ei, vi, MPFR_RNDN);
        double d = fabs(mpfr_get_d(er, MPFR_RNDN)) + fabs(mpfr_get_d(ei, MPFR_RNDN));
        double m = fabs(mpfr_get_d(vr, MPFR_RNDN)) + fabs(mpfr_get_d(vi, MPFR_RNDN));
        ok = m > 0.0 && d <= ldexp(m, -(int)(target + 8));
    }
    mpfr_clears(vr, vi, er, ei, tr, ti, q, (mpfr_ptr)0);
    return ok;
}

static Expr* ns_prime_zeta(Expr* body, const char* var, Expr* imin, Expr* di, const NsOpts* o) {
    if (!(di->type == EXPR_INTEGER && di->data.integer == 1)) return NULL;
    if (imin->type != EXPR_INTEGER || imin->data.integer < 1 ||
        imin->data.integer > NS_PZ_MAX_K)
        return NULL;
    const char* p = intern_symbol("NSum`Private`p$");
    int hit = 0;
    Expr* g0 = ns_pz_subst(body, var, p, &hit);
    if (!g0 || hit == 0) { expr_free(g0); return NULL; }

    long target = o->prec_mpfr ? (o->target_bits > 0 ? o->target_bits : o->bits) : 53;
    long wp = (o->prec_mpfr ? o->bits : 2 * target) + 40;
    long K = imin->data.integer - 1 > NS_PZ_HEAD ? (long)imin->data.integer - 1 : NS_PZ_HEAD;
    long* pr = ns_pz_primes(K + 1);
    if (!pr) { expr_free(g0); return NULL; }

    NsBind bind; ns_bind_snapshot(&bind, var);      /* the index stays symbolic */
    Expr* g = eval_and_free(ns_mk1("Expand", g0));
    Expr* out = NULL;
    Expr* c[NS_PZ_MAX_TERMS];
    mpfr_t s[NS_PZ_MAX_TERMS];
    int lm[NS_PZ_MAX_TERMS];                       /* Log[p] powers */

    int nterm = g ? ns_pz_powers(g, p, c, s, lm, wp) : -1;
    /* the series in t = 1/p, to the order at which q^-order clears the target
     * (every tail prime is >= q = pr[K] > 997).  A g whose singularities in p
     * lie near the head (1/(p^2 - 1000^2)) converges too slowly at q = 1009;
     * a longer head (K x 8, x 64) moves q out until the measured truncation
     * holds, or the route declines. */
    for (int tries = 0; g && nterm < 0 && tries < 3; tries++) {
        if (tries > 0) {
            if (K * 8 > NS_PZ_MAX_K) break;
            K *= 8;
            free(pr);
            pr = ns_pz_primes(K + 1);
            if (!pr) break;
        }
        /* at this K, the order doubles (a radius below 1 in t^... slows it)
         * while the series still fits the term table */
        bool no_series = false;
        for (int order = (int)ceil((double)(target + 16) / log2((double)pr[K])) + 4;
             nterm < 0 && order < NS_PZ_MAX_TERMS; order *= 2) {
            nterm = ns_pz_series(g, p, order, c, s, lm, wp);
            if (nterm < 0) { no_series = true; break; }   /* no series in 1/p */
            if (!ns_pz_series_holds(&bind, body, pr, K, c, s, nterm, wp, target)) {
                ns_pz_free_terms(c, s, nterm);
                nterm = -1;
            }
        }
        if (no_series) break;
    }
    if (!pr) nterm = -1;
    if (nterm > 0) {
        mpfr_prec_t P = (mpfr_prec_t)wp;
        mpfr_t accr, acci, tr, ti, T;
        mpfr_inits2(P, accr, acci, tr, ti, T, (mpfr_ptr)0);
        mpfr_set_ui(accr, 0, MPFR_RNDN);
        mpfr_set_ui(acci, 0, MPFR_RNDN);
        /* the tail: sum_j c_j P_K(s_j).  P_K is computed to an ABSOLUTE
         * 2^-(bits - 8), so each term's bits cover its coefficient's size and
         * the size of the tail itself (~|g(q)|, the first tail term): a series
         * coefficient 10^(6 m) (1/(p^2 - 10^6)) or a tail of 10^-8 (a lower
         * bound of 1000) would otherwise swamp the answer in rounding. */
        bool ok = ns_pz_term(&bind, body, K + 1, wp, tr, ti);
        long scale_bits = 0;
        if (ok) {
            mpfr_abs(tr, tr, MPFR_RNDN);
            mpfr_abs(ti, ti, MPFR_RNDN);
            mpfr_max(tr, tr, ti, MPFR_RNDN);
            if (!mpfr_zero_p(tr) && mpfr_get_exp(tr) < 0) scale_bits = -(long)mpfr_get_exp(tr);
        }
        for (int i = 0; i < nterm && ok; i++) {
            ok = ns_pz_value(c[i], wp, tr, ti);
            if (!ok) break;
            long cb = 0;
            if (!mpfr_zero_p(tr) && mpfr_get_exp(tr) > cb) cb = (long)mpfr_get_exp(tr);
            if (!mpfr_zero_p(ti) && mpfr_get_exp(ti) > cb) cb = (long)mpfr_get_exp(ti);
            ok = ns_pz_tail_log(T, s[i], lm[i], pr, K, wp + cb + scale_bits + 8);
            if (!ok) break;
            mpfr_mul(tr, tr, T, MPFR_RNDN);
            mpfr_mul(ti, ti, T, MPFR_RNDN);
            mpfr_add(accr, accr, tr, MPFR_RNDN);
            mpfr_add(acci, acci, ti, MPFR_RNDN);
        }
        /* the head: the summand itself at k = imin .. K */
        for (long k = (long)imin->data.integer; ok && k <= K; k++) {
            ok = ns_pz_term(&bind, body, k, wp, tr, ti);
            if (ok) {
                mpfr_add(accr, accr, tr, MPFR_RNDN);
                mpfr_add(acci, acci, ti, MPFR_RNDN);
            }
        }
        if (ok && mpfr_number_p(accr) && mpfr_number_p(acci)) {
            if (o->prec_mpfr) {
                out = ns_from_complex_mpfr(accr, acci);
            } else {
                double re = mpfr_get_d(accr, MPFR_RNDN), im = mpfr_get_d(acci, MPFR_RNDN);
                out = mpfr_zero_p(acci) ? expr_new_real(re)
                                        : make_complex(expr_new_real(re), expr_new_real(im));
            }
        }
        mpfr_clears(accr, acci, tr, ti, T, (mpfr_ptr)0);
        ns_pz_free_terms(c, s, nterm);
    }
    if (g) expr_free(g);
    ns_bind_restore(&bind);
    free(pr);
    return out;
}
#endif /* USE_MPFR */

/* ------------------------------------------------------------------ *
 *  Iterator-spec parsing                                              *
 * ------------------------------------------------------------------ */

/* ------------------------------------------------------------------ *
 *  Rapidly decaying summands: direct summation, no acceleration       *
 *                                                                     *
 *  A summand whose terms fall at least geometrically — a Fourier      *
 *  eigen-series Exp[-(2k+1)^2 Pi^2 t], a Sech[(2k+1) Pi a] series,     *
 *  x^k/k! once past its peak — needs no series model at all: the sum   *
 *  is the partial sum once the terms drop below the precision goal,    *
 *  and the tail is bounded by the geometric series of the observed      *
 *  decay rate.  Every model-based method is both slower here (CVZ       *
 *  spends 2.54 bits per term where the terms themselves give 10-30;     *
 *  the phase split of a (-1)^k summand runs TrigToExp/Expand and two    *
 *  CVZ passes) and, for Euler–Maclaurin, needlessly fragile.            *
 *                                                                     *
 *  The route is a trial, not a classifier: the terms are summed at the  *
 *  working precision while the decay rate is watched on a two-term       *
 *  envelope (so an isolated zero term, Sin[(2j+1) Pi/2]-style, does not  *
 *  read as infinite decay).  A summand may rise to a peak first (at most *
 *  NS_FD_RISE_MAX terms) and then settle (2 peak + 16 terms) before its  *
 *  decay must reach NS_FD_MIN_RATE bits per term (a ratio <= 2^-1/2,     *
 *  so the tail is reached in at most 2 (B + 8) terms at B bits); once    *
 *  reached, the rate must hold, so a fast head hiding a slow tail        *
 *  (2^-k + c/k^2) is abandoned the moment the slow part surfaces.  On any abandonment —    *
 *  slow decay, a non-numeric term, a run of zeros, the term cap — the    *
 *  route returns NULL silently and the ordinary dispatch runs.           *
 * ------------------------------------------------------------------ */

#define NS_FD_RISE_MAX   64     /* terms a summand may rise before its peak   */
#define NS_FD_MIN_RATE   0.5    /* bits of decay per term (ratio <= 0.71)     */
#define NS_FD_WIN        4      /* terms over which the decay rate is taken    */

/* log2 of a magnitude; -INFINITY for zero. */
static double ns_fd_log2_d(double _Complex t) {
    double a = cabs(t);
    return a > 0.0 ? log2(a) : -INFINITY;
}

#ifdef USE_MPFR
static double ns_fd_log2_mpfr1(const mpfr_t x) {
    if (mpfr_zero_p(x)) return -INFINITY;
    long e;
    double d = mpfr_get_d_2exp(&e, x, MPFR_RNDN);
    return (double)e + log2(fabs(d));
}

static double ns_fd_log2_mpfr(const mpfr_t re, const mpfr_t im) {
    double a = ns_fd_log2_mpfr1(re), b = ns_fd_log2_mpfr1(im);
    return a > b ? a : b;               /* within half a bit of log2|z| */
}
#endif

/* The trial state shared by the machine and MPFR loops.  `lm` holds log2|t_k|. */
typedef struct {
    double* lm;
    long    cap;
    long    peak_k;
    double  peak_lm;
    bool    locked;        /* decay has reached NS_FD_MIN_RATE */
    double  need;          /* bits the tail must sit below |S| */
} NsFd;

/* Feed term k's log-magnitude; with the current log2|S|.
 * Returns 1 = converged (stop), 0 = continue, -1 = abandon. */
static int ns_fd_step(NsFd* f, long k, double lmk, double lS) {
    f->lm[k] = lmk;
    if (k >= 1 && isinf(lmk) && isinf(f->lm[k - 1])) return -1;   /* zero run */
    if (lmk > f->peak_lm) {
        f->peak_lm = lmk; f->peak_k = k;
        f->locked = false;
        return (k >= NS_FD_RISE_MAX) ? -1 : 0;
    }
    if (k - f->peak_k < NS_FD_WIN + 1) return 0;
    double e_now  = fmax(f->lm[k], f->lm[k - 1]);
    double e_then = fmax(f->lm[k - NS_FD_WIN], f->lm[k - NS_FD_WIN - 1]);
    double rate = (e_then - e_now) / (double)NS_FD_WIN;
    if (!(rate >= NS_FD_MIN_RATE)) {
        if (f->locked) return -1;                    /* decay slowed: abandon */
        long settle = 2 * f->peak_k + 16;
        return (k - f->peak_k > settle) ? -1 : 0;
    }
    f->locked = true;
    if (isinf(lS)) return 0;                         /* S == 0 so far */
    /* tail <= 2·2^e_now · r/(1-r), r = 2^-rate (two-term envelope). */
    double r = exp2(-rate);
    double tail = e_now + 1.0 + log2(r / (1.0 - r));
    return (tail < lS - f->need) ? 1 : 0;
}

/* Try the direct route on Σ_{k>=0} body(imin + k di).  NULL: not applicable. */
static Expr* ns_fast_decay(Expr* body, const char* var, Expr* imin, Expr* di,
                           const NsOpts* o) {
    double dlo, ddi;
    if (!ns_to_double_real(imin, &dlo) || !ns_to_double_real(di, &ddi)) return NULL;
    long B = 53;
#ifdef USE_MPFR
    if (o->prec_mpfr) B = numeric_width_precision_bits(o->target_bits > 0 ? o->target_bits
                                                                          : o->bits);
#endif
    NsFd f;
    f.need = (double)B + 8.0;
    f.cap = NS_FD_RISE_MAX + (long)ceil(2.0 * (double)(B + 8) / NS_FD_MIN_RATE) + 128;
    f.lm = malloc(sizeof(double) * (size_t)f.cap);
    if (!f.lm) return NULL;
    f.peak_k = -1; f.peak_lm = -INFINITY; f.locked = false;

    NsBind bind; ns_bind_snapshot(&bind, var);
    Expr* out = NULL;
    g_ns_quiet++;                        /* a trial: its failures are not the user's */
#ifdef USE_MPFR
    if (o->prec_mpfr) {
        /* The terms are evaluated at the target plus a 48-bit guard, not at
         * the doubled working precision the extrapolators need: a plain sum
         * loses only what its cancellation costs, log2(max|t_k| / |S|), and
         * that is measured — when it exceeds half the guard the sum is redone
         * at the full working precision.  (The exponentials of an
         * eigen-series cost twice as much at 432 bits as at 248.) */
        long tries[2] = { (long)B + 48, o->bits };
        int ntry = (tries[0] < tries[1]) ? 2 : 1;
        if (ntry == 1) tries[0] = o->bits;
        for (int a = 0; a < ntry && !out; a++) {
            NsOpts oa = *o;
            oa.bits = tries[a];
            NsCtx c;
            ns_ctx_setup(&c, body, imin, di, &bind, &oa, var, true);
            f.peak_k = -1; f.peak_lm = -INFINITY; f.locked = false;
            mpfr_prec_t p = (mpfr_prec_t)oa.bits;
            mpfr_t sr, si, tr, ti;
            mpfr_inits2(p, sr, si, tr, ti, (mpfr_ptr)0);
            mpfr_set_ui(sr, 0, MPFR_RNDN); mpfr_set_ui(si, 0, MPFR_RNDN);
            int st = 0;
            for (long k = 0; k < f.cap && st == 0; k++) {
                if (!ns_term_mpfr(&c, k, tr, ti)) { st = -1; break; }
                mpfr_add(sr, sr, tr, MPFR_RNDN); mpfr_add(si, si, ti, MPFR_RNDN);
                st = ns_fd_step(&f, k, ns_fd_log2_mpfr(tr, ti), ns_fd_log2_mpfr(sr, si));
            }
            bool cancelled = st == 1 && a + 1 < ntry
                && f.peak_lm - ns_fd_log2_mpfr(sr, si) > 24.0;
            if (st == 1 && !cancelled) out = ns_from_complex_mpfr(sr, si);
            mpfr_clears(sr, si, tr, ti, (mpfr_ptr)0);
            ns_ctx_teardown(&c);
            if (st != 1) break;                      /* not this route at all */
        }
    } else
#endif
    {
        NsCtx c;
        ns_ctx_setup(&c, body, imin, di, &bind, o, var, true);
        double _Complex s = 0.0;
        int st = 0;
        for (long k = 0; k < f.cap && st == 0; k++) {
            double _Complex t;
            if (!ns_term_machine(&c, k, &t)) { st = -1; break; }
            s += t;
            st = ns_fd_step(&f, k, ns_fd_log2_d(t), ns_fd_log2_d(s));
        }
        if (st == 1) out = ns_from_complex_d(s);
        ns_ctx_teardown(&c);
    }
    g_ns_quiet--;
    ns_bind_restore(&bind);
    free(f.lm);
    return out;
}

/* A spec is a List {var, imax} | {var, imin, imax} | {var, imin, imax, di}. */
static bool ns_is_spec(Expr* e) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    if (e->data.function.head->type != EXPR_SYMBOL
        || e->data.function.head->data.symbol.name != SYM_List) return false;
    size_t n = e->data.function.arg_count;
    return n >= 2 && n <= 4 && e->data.function.args[0]->type == EXPR_SYMBOL;
}

/* ------------------------------------------------------------------ *
 *  Entry point                                                        *
 * ------------------------------------------------------------------ */

static Expr* ns_builtin(Expr* res);

Expr* builtin_nsum(Expr* res) {
    int saved = g_ns_as_nprod;
    Expr* saved_deriv = g_ns_cur_deriv;
    g_ns_as_nprod = g_ns_pending_nprod;
    g_ns_cur_deriv = g_ns_pending_nprod ? g_ns_pending_deriv : NULL;
    g_ns_pending_nprod = 0;
    g_ns_pending_deriv = NULL;
    Expr* r = ns_builtin(res);
    g_ns_as_nprod = saved;
    g_ns_cur_deriv = saved_deriv;
    return r;
}

static Expr* ns_builtin(Expr* res) {
    if (!res || res->type != EXPR_FUNCTION) return NULL;
    size_t argc = res->data.function.arg_count;
    if (argc < 2) return NULL;

    /* Peel trailing options. */
    size_t pos_end = argc;
    while (pos_end > 0 && ns_is_option_arg(res->data.function.args[pos_end - 1])) pos_end--;
    if (pos_end < 2) return NULL;                       /* need f + >=1 spec */

    /* Single-element iterators {c}, by the Sum convention: a real c is
     * c terms, {dummy, 1, c}; anything else is NSum::itraw (see
     * iter_numeric_count_specs). */
    {
        bool declined = false;
        Expr* rw = iter_numeric_count_specs(res, pos_end, "NSum", "NSum`Private`count$", &declined);
        if (declined) return NULL;
        if (rw) {
            Expr* r = ns_builtin(rw);
            expr_free(rw);
            return r;
        }
    }
    Expr* body = res->data.function.args[0];
    /* NSum#4: the inner NSum of a multidimensional sum is also evaluated with
     * an outer index still symbolic (the outer sum's symbolic pre-passes); that
     * is not a sum of numbers and not the user's call, so it stays unevaluated
     * without NSum::nnum.  At a term the index is bound to a number. */
    for (int a = 0; a < g_ns_nactive && a < NS_MAX_ACTIVE; a++) {
        if (!ns_mentions_name(body, g_ns_active[a])) continue;
        Expr* v = eval_and_free(expr_new_symbol(g_ns_active[a]));
        bool num = v && expr_is_numeric_quantity(v);
        if (v) expr_free(v);
        if (!num) return NULL;
    }
    /* positional args [1 .. pos_end) must all be iterator specs. */
    for (size_t i = 1; i < pos_end; i++)
        if (!ns_is_spec(res->data.function.args[i])) return NULL;

    /* NSum#1: an infinite lower bound.  Every engine below walks upward from
     * imin, so {n, -Infinity, b} was summed from "-Infinity" as if it were a
     * number and returned 0.0.  Reflect it onto the upper half-line instead:
     *     Sum_{n <= b} f(n)       = Sum_{m >= -b} f(-m),
     *     Sum_{n in Z} f(n)       = Sum_{n >= 0} f(n) + Sum_{m >= 1} f(-m),
     * with f(-m) spelled Function[{n}, f][-m] so the substitution is made by
     * the evaluator at each point (scoping-safe; the body stays held).  A step
     * other than 1 from -Infinity has no first term: stay unevaluated. */
    if (res->data.function.args[1]->data.function.arg_count >= 3) {
        Expr* spec0 = res->data.function.args[1];
        Expr* lo = eval_and_free(expr_copy(spec0->data.function.args[1]));
        bool lo_inf = ns_is_infinite(lo);
        bool lo_neg = false;
        if (lo_inf) {
            /* -Infinity in its canonical spelling (Times[-1, Infinity]) */
            Expr* mi[2] = { expr_new_integer(-1), expr_new_symbol(SYM_Infinity) };
            Expr* minf = eval_and_free(expr_new_function(expr_new_symbol(SYM_Times), mi, 2));
            Expr* di1[1] = { expr_new_integer(-1) };
            Expr* dinf = expr_new_function(expr_new_symbol(SYM_DirectedInfinity), di1, 1);
            lo_neg = expr_eq(lo, minf) || expr_eq(lo, dinf);
            expr_free(minf);
            expr_free(dinf);
        }
        expr_free(lo);
        if (lo_inf && !lo_neg) return NULL;     /* no first term to start from */
        if (lo_inf) {
            size_t sn0 = spec0->data.function.arg_count;
            if (sn0 == 4) {
                Expr* st = eval_and_free(expr_copy(spec0->data.function.args[3]));
                bool unit = st->type == EXPR_INTEGER && st->data.integer == 1;
                expr_free(st);
                if (!unit) return NULL;
            }
            Expr* var_e = spec0->data.function.args[0];
            Expr* hi = eval_and_free(expr_copy(spec0->data.function.args[2]));
            bool hi_inf = ns_is_infinite(hi);
            if (hi_inf && !(hi->type == EXPR_SYMBOL && hi->data.symbol.name == SYM_Infinity)) {
                expr_free(hi);              /* {n, -Infinity, -Infinity}, ... */
                return NULL;
            }
            /* Function[{n}, f][-n] */
            Expr* fv[1] = { expr_copy(var_e) };
            Expr* fa[2] = { expr_new_function(expr_new_symbol(SYM_List), fv, 1),
                            expr_copy(res->data.function.args[0]) };
            Expr* fn = expr_new_function(expr_new_symbol(SYM_Function), fa, 2);
            Expr* neg[2] = { expr_new_integer(-1), expr_copy(var_e) };
            Expr* call_arg[1] = { expr_new_function(expr_new_symbol(SYM_Times), neg, 2) };
            Expr* reflected = expr_new_function(fn, call_arg, 1);
            /* Two (or one) NSum calls sharing the trailing specs and options. */
            Expr* parts[2] = { NULL, NULL };
            size_t nparts = hi_inf ? 2 : 1;
            for (size_t p = 0; p < nparts; p++) {
                Expr** v = malloc(sizeof(Expr*) * argc);
                v[0] = (p == 0) ? reflected : expr_copy(res->data.function.args[0]);
                Expr* it[3];
                it[0] = expr_copy(var_e);
                if (p == 0) {
                    /* reflected half: m from 1 (hi = Infinity) or from -b */
                    if (hi_inf) it[1] = expr_new_integer(1);
                    else {
                        Expr* nb[2] = { expr_new_integer(-1), expr_copy(hi) };
                        it[1] = eval_and_free(expr_new_function(expr_new_symbol(SYM_Times), nb, 2));
                    }
                    it[2] = expr_new_symbol(SYM_Infinity);
                } else {
                    it[1] = expr_new_integer(0);
                    it[2] = expr_new_symbol(SYM_Infinity);
                }
                v[1] = expr_new_function(expr_new_symbol(SYM_List), it, 3);
                for (size_t i = 2; i < argc; i++) v[i] = expr_copy(res->data.function.args[i]);
                Expr* call = expr_new_function(expr_new_symbol(SYM_NSum), v, argc);
                free(v);
                g_ns_cur_deriv = NULL;      /* the twin belongs to the unsplit body */
                parts[p] = ns_builtin(call);
                expr_free(call);
                if (!parts[p]) break;
            }
            expr_free(hi);
            if (!parts[0] || (nparts == 2 && !parts[1])) {
                expr_free(parts[0]);
                expr_free(parts[1]);
                return NULL;
            }
            if (nparts == 1) return parts[0];
            return eval_and_free(expr_new_function(expr_new_symbol(SYM_Plus), parts, 2));
        }
    }

    NsOpts o;
    o.method = SYM_Automatic;
    o.nsum_terms = NS_DEF_NSUM_TERMS;
    o.nsum_terms_user = false;
    o.extra_terms = -1;
    o.wynn = NS_DEF_WYNN;
    o.levin_variant = SEQACCEL_LEVIN_U;
    o.verify = true;
    o.prec_mpfr = false;
    o.bits = 0;
    o.target_bits = 0;
    o.acc_goal = NC_GOAL_MACHINE; /* AccuracyGoal -> MachinePrecision */
    o.prec_goal = NC_GOAL_AUTO;                    /* PrecisionGoal -> Automatic */
    o.deriv_of = body;
    o.deriv_body = g_ns_cur_deriv;
    o.div_known = false;
    g_ns_cur_deriv = NULL;          /* this call's alone, not a nested NSum's */
    for (size_t i = pos_end; i < argc; i++)
        if (!ns_apply_option(res->data.function.args[i], &o)) return NULL;

    /* Guard precision: the Euler–Maclaurin tail integral and contour derivatives
     * sample the summand at float arguments where a near-1 form (e.g.
     * Log[1+1/x^2]) cancels at fixed precision, and the exp-sinh weight then
     * amplifies that loss.  Run the internal MPFR work at ~2x the target so the
     * cancellation is absorbed, then round the result back to the target.  (At
     * the integer head points the summand stays exact, so this only matters off
     * the integers.)  Reaching the target needs ~2x bits of headroom. */
    if (o.prec_mpfr && o.bits > 0) {
        o.target_bits = o.bits;
        o.bits = 2 * o.target_bits + 32;
    }

    /* For now Automatic / EulerMaclaurin / AlternatingSigns all route through
     * WynnEpsilon (the dedicated methods are layered on next). */

    size_t nspecs = pos_end - 1;
    Expr* spec0 = res->data.function.args[1];

    /* Multidimensional: the summand of the outer sum is an inner NSum over the
     * remaining specs (HoldAll + index localisation makes dependent inner
     * bounds work). Build it once and treat as the single-variable body. */
    Expr* inner_body = NULL;   /* owned when built */
    Expr* eff_body = body;     /* borrowed unless inner_body is built */
    /* Inner ranges that are finite but depend on the outer index ({j, 1, i}):
     * the inner sum is then a function of the integer i only, with no
     * continuous extension for Euler-Maclaurin, and partial-sum extrapolation
     * of its slowly (algebraically) converging outer sum was 0.004 off
     * (audit NSum#3: NSum[1/(i j)^2, {i, 1, Infinity}, {j, 1, i}] gave
     * 1.89037 for (Zeta[2]^2 + Zeta[4])/2 = 1.89407). When the symbolic Sum
     * closes the inner sum (HarmonicNumber[i, 2]/i^2 here), that closed form
     * is the summand: it is smooth in i and takes the ordinary path. */
    if (nspecs >= 2 && spec0->data.function.arg_count >= 2 &&
        spec0->data.function.args[0]->type == EXPR_SYMBOL) {
        Expr* ovar = spec0->data.function.args[0];
        bool dependent = false, finite = true;
        for (size_t i = 2; i < pos_end; i++) {
            const Expr* sp = res->data.function.args[i];
            for (size_t k = 1; k < sp->data.function.arg_count; k++) {
                if (ns_mentions_name(sp->data.function.args[k], ovar->data.symbol.name))
                    dependent = true;
                if (ns_mentions_name(sp->data.function.args[k], SYM_Infinity)) finite = false;
            }
        }
        if (dependent && finite) {
            const char* g_ns_failed = intern_symbol("$Failed");
            const char* g_ns_quiet_sym = intern_symbol("Quiet");
            size_t ns = 1 + (pos_end - 2);
            Expr** v = malloc(sizeof(Expr*) * ns);
            v[0] = expr_copy(body);
            for (size_t i = 2; i < pos_end; i++) v[i - 1] = expr_copy(res->data.function.args[i]);
            Expr* sum = expr_new_function(expr_new_symbol(SYM_Sum), v, ns);
            free(v);
            Expr* blk = expr_new_function(expr_new_symbol(SYM_Block), (Expr*[]){
                expr_new_function(expr_new_symbol(SYM_List), (Expr*[]){ expr_copy(ovar) }, 1),
                sum }, 2);
            /* CPU-time budget: whether the inner Sum closes decides the summand. */
            Expr* tc = expr_new_function(expr_new_symbol(SYM_CPUTimeConstrained), (Expr*[]){
                blk, expr_new_integer(5), expr_new_symbol(g_ns_failed) }, 3);
            Expr* closed = eval_and_free(expr_new_function(expr_new_symbol(g_ns_quiet_sym),
                                                           (Expr*[]){ tc }, 1));
            if (closed && !ns_mentions_name(closed, SYM_Sum) &&
                !ns_mentions_name(closed, SYM_NSum) && !ns_mentions_name(closed, g_ns_failed)) {
                bool free_inner = true;
                for (size_t i = 2; i < pos_end && free_inner; i++) {
                    const Expr* sp = res->data.function.args[i];
                    if (sp->data.function.arg_count >= 1 &&
                        sp->data.function.args[0]->type == EXPR_SYMBOL &&
                        ns_mentions_name(closed, sp->data.function.args[0]->data.symbol.name))
                        free_inner = false;
                }
                if (free_inner) {
                    Expr** v2 = malloc(sizeof(Expr*) * (argc - pos_end + 2));
                    size_t w = 0;
                    v2[w++] = closed;
                    v2[w++] = expr_copy(spec0);
                    for (size_t i = pos_end; i < argc; i++) v2[w++] = expr_copy(res->data.function.args[i]);
                    Expr* call = expr_new_function(expr_new_symbol(SYM_NSum), v2, w);
                    free(v2);
                    Expr* r = eval_and_free(call);
                    if (r && !(r->type == EXPR_FUNCTION && r->data.function.head->type == EXPR_SYMBOL &&
                               r->data.function.head->data.symbol.name == SYM_NSum)) {
                        /* (the caller's cleanup below has nothing to release yet) */
                        return r;
                    }
                    if (r) expr_free(r);
                    closed = NULL;
                }
            }
            if (closed) expr_free(closed);
        }
    }
    if (nspecs >= 2) {
        size_t ninner = (argc - pos_end) + 1 /*body*/ + (nspecs - 1) /*specs[1..]*/;
        Expr** v = malloc(sizeof(Expr*) * ninner);
        size_t w = 0;
        v[w++] = expr_copy(body);
        for (size_t i = 2; i < pos_end; i++) v[w++] = expr_copy(res->data.function.args[i]);
        for (size_t i = pos_end; i < argc; i++) v[w++] = expr_copy(res->data.function.args[i]);
        inner_body = expr_new_function(expr_new_symbol(SYM_NSum), v, w);
        free(v);
        eff_body = inner_body;
    }

    /* Parse spec0 into (var, imin, imax, di). */
    const char* var = spec0->data.function.args[0]->data.symbol.name;
    size_t sn = spec0->data.function.arg_count;
    Expr *imin_raw, *imax_raw, *di_raw;
    if (sn == 2) { imin_raw = NULL; imax_raw = spec0->data.function.args[1]; di_raw = NULL; }
    else if (sn == 3) { imin_raw = spec0->data.function.args[1]; imax_raw = spec0->data.function.args[2]; di_raw = NULL; }
    else { imin_raw = spec0->data.function.args[1]; imax_raw = spec0->data.function.args[2]; di_raw = spec0->data.function.args[3]; }

    Expr* imin = imin_raw ? eval_and_free(expr_copy(imin_raw)) : expr_new_integer(1);
    Expr* di   = di_raw   ? eval_and_free(expr_copy(di_raw))   : expr_new_integer(1);
    Expr* imax_e = eval_and_free(expr_copy(imax_raw));

    bool infinite = ns_is_infinite(imax_e);
    long count = -1;
    bool bad = false;
    if (!infinite) {
        /* count = floor((imax - imin)/di) + 1 */
        double dmin, dmax, ddi;
        if (ns_to_double_real(imin, &dmin) && ns_to_double_real(imax_e, &dmax)
            && ns_to_double_real(di, &ddi) && ddi != 0.0) {
            double n = floor((dmax - dmin) / ddi + 1e-9) + 1.0;
            if (n < 0) n = 0;
            if (n > 9.0e18) bad = true; else count = (long)n;
        } else {
            bad = true;     /* non-numeric finite bound: stay unevaluated */
        }
    }

    Expr* out = NULL;
    /* Dirichlet series of arithmetic functions have exact zeta closed forms and
     * no smooth tail model (see ns_dirichlet). */
    if (!bad && infinite && o.method == SYM_Automatic && nspecs == 1)
        out = ns_dirichlet(eff_body, var, imin, di, &o);
    /* A sum of terms some of which vanish at every integer: those are dropped
     * before anything samples the summand off the integers (Euler-Maclaurin
     * integrates its continuous extension, where Sin[Pi k] is no zero:
     * NSum[Sin[Pi k] + 1/k^2] was 1.6253 for Pi^2/6). */
    if (!out && !bad && infinite && nspecs == 1 && imin->type == EXPR_INTEGER && di->type == EXPR_INTEGER) {
        NsBind bind; ns_bind_snapshot(&bind, var);
        Expr* fs = eval_and_free(expr_copy(eff_body));
        ns_bind_restore(&bind);
        if (fs && fs->type == EXPR_FUNCTION && fs->data.function.head->type == EXPR_SYMBOL &&
            fs->data.function.head->data.symbol.name == SYM_Plus) {
            size_t n = fs->data.function.arg_count, kept = 0;
            Expr** keep = malloc(sizeof(Expr*) * n);
            for (size_t i = 0; i < n; i++) {
                Expr* ti = fs->data.function.args[i];
                if (ns_mentions_name(ti, var) && ns_vanishes_on_integers(ti, var, imin, di)) continue;
                keep[kept++] = expr_copy(ti);
            }
            if (kept < n && kept > 0) {
                Expr* nb = kept == 1 ? keep[0]
                         : expr_new_function(expr_new_symbol(SYM_Plus), keep, kept);
                Expr** v = malloc(sizeof(Expr*) * argc);
                v[0] = nb;
                for (size_t i = 1; i < argc; i++) v[i] = expr_copy(res->data.function.args[i]);
                Expr* call = expr_new_function(expr_new_symbol(SYM_NSum), v, argc);
                free(v);
                free(keep);
                expr_free(fs);
                Expr* r = ns_builtin(call);
                expr_free(call);
                expr_free(imin); expr_free(di); expr_free(imax_e); expr_free(inner_body);
                return r;
            }
            for (size_t i = 0; i < kept; i++) expr_free(keep[i]);
            free(keep);
        }
        expr_free(fs);
    }
    /* A summand identically 0 at the integers sums to 0. */
    if (!out && !bad && infinite && nspecs == 1 && ns_vanishes_on_integers(eff_body, var, imin, di)) {
#ifdef USE_MPFR
        if (o.prec_mpfr) {
            NumericSpec zs; zs.mode = NUMERIC_MODE_MPFR; zs.bits = o.target_bits > 0 ? o.target_bits : o.bits;
            Expr* z0 = expr_new_integer(0);
            out = numericalize(z0, zs);
            expr_free(z0);
        }
#endif
        if (!out) out = expr_new_real(0.0);
        expr_free(imin); expr_free(di); expr_free(imax_e); expr_free(inner_body);
        return out;
    }
    /* Sums of c (a k + b)^-s, Re s > 1: Hurwitz zeta values (see ns_hurwitz). */
    if (!out && !bad && infinite && o.method == SYM_Automatic && nspecs == 1)
        out = ns_hurwitz(eff_body, var, imin, di, &o);
    /* Prime-indexed summands g(Prime[k]): the head summed, the tail through the
     * prime zeta function (see ns_prime_zeta). */
#ifdef USE_MPFR
    if (!out && !bad && infinite && o.method == SYM_Automatic && nspecs == 1)
        out = ns_prime_zeta(eff_body, var, imin, di, &o);
#endif
    /* A summand decaying at least geometrically is summed directly, no
     * acceleration and no phase split (see ns_fast_decay). */
    if (!out && !bad && infinite && o.method == SYM_Automatic)
        out = ns_fast_decay(eff_body, var, imin, di, &o);
    /* An arithmetic summand (Prime[k], EulerPhi[k], MoebiusMu[k], ...) that no
     * closed form took: its convergence is decided by comparison before any
     * extrapolation (see ns_arith_convergence).  Divergent: NSum::div, as for a
     * growing summand.  Undecided: declined with NSum::conv -- the integer-only
     * route would extrapolate partial sums it has no model for, and a value
     * from a divergent series is a wrong answer, not an inaccurate one.
     * A smooth summand is decided by Sum's own tests at a symbolic index
     * (ns_smooth_convergence); undecided, it is summed as before.
     * VerifyConvergence -> False skips the test. */
    bool declined = false;
    /* The term test first, on the subsequences where a digit or arithmetic
     * head of the index is known (see ns_term_test). */
    if (!out && !bad && infinite && nspecs == 1 && o.verify && !g_ns_as_nprod &&
        imin->type == EXPR_INTEGER && di->type == EXPR_INTEGER && di->data.integer == 1) {
        char fam[64];
        int tt = ns_term_test(eff_body, var, fam, sizeof fam);
        if (tt > 0) {
            out = ns_divergent(0);
        } else if (tt < 0) {
            ns_warn("conv", "the terms are not seen to tend to zero along %s, so the sum is "
                    "not extrapolated; VerifyConvergence -> False sums it anyway", fam);
            declined = true;
        }
    }
    if (!out && !bad && !declined && infinite && nspecs == 1 && o.verify) {
        bool found = false;
        int dir = 0;
        SumConvergence cv = ns_arith_convergence(eff_body, var, &found, &dir);
        if (!found) cv = ns_smooth_convergence(eff_body, var, &dir);
        if (cv == SUM_CONV_NO) {
            if (g_ns_as_nprod && dir == 0) {
                o.div_known = true;     /* the profile may still read the sign */
            } else {
                out = ns_divergent(dir);
                declined = (out == NULL);
            }
        } else if (found && cv == SUM_CONV_UNKNOWN) {
            ns_warn("conv", "the convergence of a sum of an arithmetic function could not be "
                    "established, so it is not extrapolated; VerifyConvergence -> False "
                    "sums it anyway");
            declined = true;
        }
    }
    /* A sign of period 2 inside a nonlinear function of the term: summed over
     * consecutive pairs (see nsum_pair_terms).  Only once the series is known
     * not to diverge: grouping cannot change a convergent sum, but it can
     * hide a divergent one's oscillation. */
    if (!out && !bad && !declined && !o.div_known && infinite && o.method == SYM_Automatic &&
        nspecs == 1 && !g_ns_as_nprod && imin->type == EXPR_INTEGER &&
        di->type == EXPR_INTEGER && di->data.integer > 0) {
        NsBind bind; ns_bind_snapshot(&bind, var);
        Expr* fs = eval_and_free(expr_copy(eff_body));
        ns_bind_restore(&bind);
        Expr* k = expr_new_symbol(var);
        bool sign = fs && sum_has_period2_sign(fs, k, true);
        expr_free(k);
        expr_free(fs);
        const char* m = intern_symbol("NSum`Private`pair$");
        Expr* paired = sign ? nsum_pair_terms(eff_body, var, imin, di, m, "Plus") : NULL;
        if (paired) {
            Expr** v = malloc(sizeof(Expr*) * (argc - pos_end + 2));
            size_t w = 0;
            v[w++] = paired;
            Expr* it[3] = { expr_new_symbol(m), expr_new_integer(0), expr_new_symbol(SYM_Infinity) };
            v[w++] = expr_new_function(expr_new_symbol(SYM_List), it, 3);
            for (size_t i = pos_end; i < argc; i++) v[w++] = expr_copy(res->data.function.args[i]);
            Expr* call = expr_new_function(expr_new_symbol(SYM_NSum), v, w);
            free(v);
            out = ns_builtin(call);
            expr_free(call);
        }
    }
    /* A periodic coefficient (Mod[k, 3], JacobiSymbol[k, 5], a sign inside
     * another function): summed by residue class modulo its least period m,
     * as the smooth series of H(j) = Sum_r f(k0 + (m j + r) d) with every
     * periodic atom fixed at its value on the class (sum_periodic_group).
     * The accelerators model the terms as one smooth (or alternating)
     * sequence, which a period-6 staircase is not: (-1)^k Mod[k, 3]/k was
     * -0.0889 with NSum::accgl for -0.0885474.  Grouping is exact when the
     * terms tend to 0, which the group is only built after proving class by
     * class; the series is not divergent (the convergence test above reads
     * the same decomposition). */
    if (!out && !bad && !declined && !o.div_known && infinite && o.method == SYM_Automatic &&
        nspecs == 1 && !g_ns_as_nprod && imin->type == EXPR_INTEGER &&
        di->type == EXPR_INTEGER && di->data.integer > 0) {
        NsBind bind; ns_bind_snapshot(&bind, var);
        Expr* fs = eval_and_free(expr_copy(eff_body));
        Expr* k = expr_new_symbol(var);
        Expr* j = expr_new_symbol(intern_symbol("NSum`Private`period$"));
        int64_t m = 0;
        /* The Hurwitz closed form when the classes are powers of linear
         * forms (exact for Re s > 0 with the leading terms cancelled, where
         * the grouped terms themselves cancel to a few digits); else the
         * grouped smooth series. */
        Expr* closed = fs ? sum_periodic_hurwitz(fs, k, imin, di) : NULL;
        if (closed) out = ns_closed_value(closed, &o, 0.0);
        Expr* grouped = (fs && !out) ? sum_periodic_group(fs, k, imin, di, j, &m) : NULL;
        ns_bind_restore(&bind);
        expr_free(k);
        if (fs) expr_free(fs);
        if (grouped && ns_mentions_name(grouped, var)) { expr_free(grouped); grouped = NULL; }
        if (grouped) {
            Expr** v = malloc(sizeof(Expr*) * (argc - pos_end + 2));
            size_t w = 0;
            v[w++] = grouped;
            Expr* it[3] = { expr_copy(j), expr_new_integer(0), expr_new_symbol(SYM_Infinity) };
            v[w++] = expr_new_function(expr_new_symbol(SYM_List), it, 3);
            for (size_t i = pos_end; i < argc; i++) v[w++] = expr_copy(res->data.function.args[i]);
            Expr* call = expr_new_function(expr_new_symbol(SYM_NSum), v, w);
            free(v);
            out = ns_builtin(call);
            expr_free(call);
        }
        expr_free(j);
    }
    /* Linear-phase summands (Sin[n]/n, (-1)^n Log[n]/n) are split by frequency
     * before the ordinary dispatch, which cannot sum them (see ns_phase_split). */
    if (!out && !bad && !declined && !o.div_known && infinite && o.method == SYM_Automatic &&
        nspecs == 1)
        out = ns_phase_split(eff_body, var, imin, di, &o);
    if (!bad && !out && !declined)
        out = ns_run_single(eff_body, var, imin, di, infinite, count, &o);

    /* Round the guarded internal result back to the requested precision. */
#ifdef USE_MPFR
    if (out && o.prec_mpfr && o.target_bits > 0) {
        NumericSpec ts; ts.mode = NUMERIC_MODE_MPFR; ts.bits = o.target_bits;
        Expr* rounded = numericalize(out, ts);
        if (rounded) { expr_free(out); out = rounded; }
    }
#endif

    expr_free(imin);
    expr_free(di);
    expr_free(imax_e);
    expr_free(inner_body);
    return out;
}

/* ------------------------------------------------------------------ *
 *  Registration                                                       *
 * ------------------------------------------------------------------ */

void nsum_init(void) {
    symtab_add_builtin("NSum", builtin_nsum);
    /* HoldAll: the summand and the iterator specs must not be pre-evaluated;
     * the index is Block-localised internally. Not Listable. */
    symtab_get_def("NSum")->attributes |= ATTR_HOLDALL | ATTR_PROTECTED;
    /* a timeout inside the muted second estimate must not leave NSum silent */
    tc_register_unwind_counter(&g_ns_quiet);
    tc_register_unwind_counter(&g_ns_nactive);
    tc_register_unwind_counter(&g_ns_pending_nprod);
    tc_register_unwind_counter(&g_ns_as_nprod);
}
