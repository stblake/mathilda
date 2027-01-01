/* plotrange.c -- automatic plot windows.
 *
 *   Plot`EstimatePlotRange[f, x]      -> {xmin, xmax}
 *   Plot3D`EstimatePlotRange[f, x, y] -> {{xmin, xmax}, {ymin, ymax}}
 *
 * and the iterator-less Plot[f], Plot[f, x], Plot3D[f], Plot3D[f, x, y]
 * forms, which are rewritten to explicit iterators from these estimates.
 *
 * The design (feature taxonomy, budgets, safeguards, the probes of the reused
 * routines) is docs/design/plot_range_estimation.md.  In short:
 *
 *   1. periodicity (a structural, internal FunctionPeriod): two periods;
 *   2. a symbolic stage: Solve over the Reals (NSolve on a box when Solve
 *      declines) of f == 0, f' == 0, f'' == 0, the denominator of Together[f],
 *      the jump/pole arguments of Plot's Exclusions collector and the
 *      domain-boundary arguments (radicands, Log arguments, ArcSin's +-1, ...),
 *      each under TimeConstrained, quietly, with a $RecursionLimit overflow
 *      contained; Plot3D adds the critical points of the gradient, the bounding
 *      points of every curve h == 0 and 1-D sections;
 *   3. a numeric stage (fallback and complement): multi-scale sampling of f, f',
 *      f'' with bisection of sign changes, domain transitions and jumps;
 *   4. window selection: unbounded feature sets, far outliers, hull + padding;
 *   5. safeguards: finite / ordered / magnitude cap / minimum width / domain
 *      trim / defined fraction / nice rounding, with a fallback chain ending in
 *      [-10, 10].
 *
 * Every probe runs inside a quiet region, so nothing leaks to the user nor
 * reaches an enclosing Check[].  The estimator never fails: the fallback chain
 * always yields a usable window. */

#include "plotrange.h"
#include "plotrange_internal.h"
#include "plot.h"
#include "plot_common.h"
#include "iter.h"
#include "common.h"
#include "sym_intern.h"
#include "eval.h"
#include "core.h"
#include "attr.h"
#include "symtab.h"
#include "sym_names.h"
#include "message.h"
#include "mtime.h"
#include "print.h"
#include "compile/autocompile.h"
#include <gmp.h>
#ifdef USE_MPFR
#include <mpfr.h>
#endif
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif


/* ------------------------------------------------------------------ */
/* Small utilities                                                     */
/* ------------------------------------------------------------------ */

/* MATHILDA_PLOTRANGE_DEBUG=1 traces where each feature comes from. */
bool pr_debug(void) {
    static int on = -1;
    if (on < 0) on = getenv("MATHILDA_PLOTRANGE_DEBUG") != NULL;
    return on;
}

void pr_trace(const char* what, int k, double x) {
    if (pr_debug()) fprintf(stderr, "[plotrange]   %s(f%d) %.9g\n", what, k, x);
}

/* Node count of `e`, stopping at `cap`. */
size_t pr_leaf_count(const Expr* e, size_t cap) {
    if (!e) return 0;
    if (e->type != EXPR_FUNCTION) return 1;
    size_t n = 1 + pr_leaf_count(e->data.function.head, cap);
    for (size_t i = 0; i < e->data.function.arg_count && n < cap; i++)
        n += pr_leaf_count(e->data.function.args[i], cap - n);
    return n;
}

/* ------------------------------------------------------------------ */
/* Scope: the shadowed variables, the clock, guarded evaluation        */
/* ------------------------------------------------------------------ */

/* Drop any sample value bound to the variables (they stay shadowed). */
void pr_unbind(PrScope* s) {
    for (size_t i = s->nvar; i-- > 0;) iter_spec_restore(s->vars[i], s->tok[i]);
    for (size_t i = 0; i < s->nvar; i++) s->tok[i] = iter_spec_shadow(s->vars[i]);
}

/* evaluate(call) with the variables unbound; consumes `call`. */
Expr* pr_eval(PrScope* s, Expr* call) {
    pr_unbind(s);
    Expr* r = evaluate(call);
    expr_free(call);
    return r;
}

/* TimeConstrained[call, secs] with the variables unbound, the budget clamped
 * to what is left, and a $RecursionLimit overflow contained (the sticky
 * evaluator flag would otherwise degrade the rest of the statement).  Consumes
 * `call`; NULL on timeout, overflow or a spent budget. */
Expr* pr_guarded(PrScope* s, Expr* call, double secs) {
    double left = s->deadline - pr_now();
    secs *= s->scale;
    if (secs > left) secs = left;
    if (secs <= 0.005 || eval_abort_raised()) { expr_free(call); return NULL; }
    pr_unbind(s);
    Expr* tc = mk2(SYM_TimeConstrained, call, expr_new_real(secs));
    bool had = eval_overflow_fired();
    Expr* r = evaluate(tc);
    expr_free(tc);
    if (!had && eval_overflow_fired()) {
        eval_overflow_clear();
        expr_free(r);
        return NULL;
    }
    if (r && (sym_is(r, SYM_DollarAborted) || eval_is_inflight_unwind(r))) {
        expr_free(r);
        return NULL;
    }
    return r;
}

/* ------------------------------------------------------------------ */
/* Samplers                                                            */
/* ------------------------------------------------------------------ */

/* A real-valued function of the scope's variables: compiled when possible,
 * else evaluated by the interpreter with the variables bound. */
void prfn_init(PrFn* f, PrScope* s, Expr* body) {
    f->body = body;
    f->ac = body ? autocompile_new(body, (const Expr* const*)s->vars, s->nvar) : NULL;
}

void prfn_free(PrFn* f) {
    if (f->ac) autocompiled_free(f->ac);
    f->ac = NULL;
    f->body = NULL;
}

/* f at xs[0 .. nvar): true and *out set iff the value is a finite real. */
bool prfn_eval(PrScope* s, const PrFn* f, const double* xs, double* out) {
    if (!f->body) return false;
    if (f->ac) {
        double y;
        if (plot_sample_compiled(f->ac, xs, &y) && isfinite(y)) { *out = y; return true; }
        return false;
    }
    for (size_t i = 0; i < s->nvar; i++) {
        Expr* v = expr_new_real(xs[i]);
        iter_bind(s->vars[i], v);
        expr_free(v);
    }
    Expr* r = evaluate(f->body);
    double y;
    bool ok = plot_sample_real(r, &y) && isfinite(y);
    expr_free(r);
    if (ok) *out = y;
    return ok;
}

/* 1-D convenience: f(x) for the scope's first variable (the second, if any,
 * held at `other`). */
bool prfn_at(PrScope* s, const PrFn* f, double x, double* out) {
    double xs[PR_MAX_VARS] = { x, 0.0, 0.0 };
    return prfn_eval(s, f, xs, out);
}

/* An arbitrary expression at a point: vars[vi] = t, the other variables (if
 * any) = other.  NAN when not a finite real. */
double pr_value_at(PrScope* s, const Expr* e, size_t vi, double t, double other) {
    double xs[PR_MAX_VARS] = { other, other, other };
    xs[vi] = t;
    PrFn f = { (Expr*)e, NULL };
    double y;
    return prfn_eval(s, &f, xs, &y) ? y : NAN;
}

/* ------------------------------------------------------------------ */
/* InterpolatingFunction domains (issue #345)                          */
/* ------------------------------------------------------------------ */

/* The InterpolatingFunction object a call's head applies: the object itself
 * (InterpolatingFunction[dom, ...][u]), or the one under a Derivative
 * (Derivative[1][InterpolatingFunction[...]][u]); NULL otherwise. */
static const Expr* pr_interp_object(const Expr* head) {
    if (!head || head->type != EXPR_FUNCTION) return NULL;
    if (head_name(head) == SYM_InterpolatingFunction) return head;
    const Expr* hh = head->data.function.head;
    if (hh && hh->type == EXPR_FUNCTION && head_name(hh) == SYM_Derivative
        && head->data.function.arg_count == 1
        && head_name(head->data.function.args[0]) == SYM_InterpolatingFunction)
        return head->data.function.args[0];
    return NULL;
}

/* The interval {a, b} of dimension j of the object's domain (its first
 * argument, {{xmin, xmax}, {ymin, ymax}, ...}); false when it is not one. */
static bool pr_interp_dim(const Expr* ifun, size_t j, double* a, double* b) {
    if (ifun->data.function.arg_count < 1) return false;
    const Expr* dom = ifun->data.function.args[0];
    if (head_name(dom) != SYM_List || j >= dom->data.function.arg_count) return false;
    const Expr* p = dom->data.function.args[j];
    if (head_name(p) != SYM_List || p->data.function.arg_count != 2) return false;
    return expr_to_real_double(p->data.function.args[0], a) && expr_to_real_double(p->data.function.args[1], b)
        && isfinite(*a) && isfinite(*b) && *a < *b;
}

typedef struct { double lo, hi, ulo, uhi; int n; } PrIDom;

static void pr_interp_walk(PrScope* s, const Expr* e, size_t vi, PrIDom* d, int depth) {
    if (!e || e->type != EXPR_FUNCTION || depth > 64) return;
    Expr* var = s->vars[vi];
    const Expr* ifun = pr_interp_object(e->data.function.head);
    if (ifun) {
        for (size_t j = 0; j < e->data.function.arg_count; j++) {
            const Expr* u = e->data.function.args[j];
            double a, b;
            if (!mentions(u, var) || !pr_interp_dim(ifun, j, &a, &b)) continue;
            /* the argument as a function of var: var itself, else an affine
             * c var + k (read from four values, the other variable at 0), whose
             * preimage of [a, b] is mapped back; any other argument is skipped */
            double lo = a, hi = b;
            if (!sym_is(u, var->data.symbol.name)) {
                bool others = false;
                for (size_t k = 0; k < s->nvar; k++)
                    if (k != vi && mentions(u, s->vars[k])) others = true;
                if (others) continue;
                double u0 = pr_value_at(s, u, vi, 0.0, 0.0), u1 = pr_value_at(s, u, vi, 1.0, 0.0);
                double u2 = pr_value_at(s, u, vi, -2.37, 0.0), u3 = pr_value_at(s, u, vi, 7.13, 0.0);
                double c = u1 - u0;
                if (!isfinite(u0) || !isfinite(c) || !isfinite(u2) || !isfinite(u3) || c == 0) continue;
                double sc = 1e-9 * (fabs(u0) + fabs(c) + 1);
                if (fabs(u2 - (u0 - 2.37 * c)) > 10 * sc || fabs(u3 - (u0 + 7.13 * c)) > 10 * sc) continue;
                lo = (a - u0) / c;
                hi = (b - u0) / c;
                if (lo > hi) { double t = lo; lo = hi; hi = t; }
            }
            if (d->n == 0) { d->lo = d->ulo = lo; d->hi = d->uhi = hi; }
            else {
                d->lo = fmax(d->lo, lo); d->hi = fmin(d->hi, hi);
                d->ulo = fmin(d->ulo, lo); d->uhi = fmax(d->uhi, hi);
            }
            d->n++;
        }
        return;
    }
    pr_interp_walk(s, e->data.function.head, vi, d, depth + 1);
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        pr_interp_walk(s, e->data.function.args[i], vi, d, depth + 1);
}

/* The window of g along the scope's variable vi when g applies an
 * InterpolatingFunction to it (an NDSolve solution, an Interpolation): the
 * object's domain, read from its first argument, mapped back through an
 * affine argument (y[2 x] on {0, 10} is {0, 5}), the intersection of the
 * domains when several apply (their hull when that is empty); exact, no
 * padding.  False when g applies none to vi. */
bool pr_interp_window(PrScope* s, const Expr* g, size_t vi, double* lo, double* hi) {
    PrIDom d = { 0, 0, 0, 0, 0 };
    pr_interp_walk(s, g, vi, &d, 0);
    if (d.n == 0) return false;
    /* disjoint domains: their hull */
    double a = d.lo < d.hi ? d.lo : d.ulo, b = d.lo < d.hi ? d.hi : d.uhi;
    if (!pr_sane(&a, &b)) return false;
    *lo = a;
    *hi = b;
    return true;
}

/* ------------------------------------------------------------------ */
/* High-precision probes: telling machine artefacts from features      */
/* ------------------------------------------------------------------ */

/* A machine sample can lie in two ways that look like features: rounding
 * noise in a derivative that cancels to (nearly) zero (the f'' of the
 * unsimplified line (x^2 - 1)/(x + 1) changes sign everywhere), and an
 * intermediate that overflows or underflows while the value itself is
 * moderate (7 (3/7)^x = 3^x 7^(1 - x) past x = -364, Log[E^x] past 709),
 * which reads as a domain end.  Both are settled by evaluating the same
 * expression with the variables bound to 40-digit numbers: Mathilda's
 * arbitrary-precision reals have a wide exponent range and carry 40 digits
 * through the cancellation. */

int pr_hp_budget;               /* probes left in this estimate */

/* Sign of a real number expression; false when e is not one. */
static bool pr_real_sign(const Expr* e, int* sg, double* mag) {
    double d;
    switch (e->type) {
    case EXPR_INTEGER:
        *sg = (e->data.integer > 0) - (e->data.integer < 0);
        *mag = fabs((double)e->data.integer);
        return true;
    case EXPR_REAL:
        if (!isfinite(e->data.real)) return false;
        *sg = (e->data.real > 0) - (e->data.real < 0);
        *mag = fabs(e->data.real);
        return true;
    case EXPR_BIGINT:
        *sg = mpz_sgn(e->data.bigint);
        *mag = fabs(mpz_get_d(e->data.bigint));
        return true;
#ifdef USE_MPFR
    case EXPR_MPFR:
        if (!mpfr_number_p(e->data.mpfr)) return false;
        *sg = mpfr_sgn(e->data.mpfr);
        *mag = fabs(mpfr_get_d(e->data.mpfr, MPFR_RNDN));
        return true;
#endif
    default:
        break;
    }
    if (head_name(e) == SYM_Rational && e->data.function.arg_count == 2
        && pr_real_sign(e->data.function.args[0], sg, mag)) {
        if (expr_to_real_double(e, &d)) *mag = fabs(d);
        return true;
    }
    return false;
}

/* e at the point xs[0 .. nvar), evaluated with 40-digit arguments.  Returns
 * PR_HP_REAL (and *sg, *mag), PR_HP_NONREAL for a genuinely complex value,
 * or PR_HP_UNKNOWN (no numeric value, or the probe budget is spent): the
 * callers then keep the machine verdict. */
/* Set by every high-precision evaluation: the value was a 0 that is not
 * exact -- an approximate number whose digits all cancelled (0``acc), as
 * Cosh[x] - E^(-x)/2 at x = -700 is even at 150 digits.  Such a 0 says
 * nothing about the sign; an exact 0 (Max[0, x] at x < 0) is a real zero. */
static bool pr_hp_cancelled = false;

static int pr_hp_eval_digits(PrScope* s, const Expr* e, const double* xs, int digits, int* sg, double* mag) {
    pr_hp_cancelled = false;
    if (!e || pr_hp_budget <= 0 || pr_expired(s)) return PR_HP_UNKNOWN;
    pr_hp_budget--;
    /* A machine number in the body caps the whole evaluation at machine
     * precision, however many digits x carries: E^x/(E^x - 0.5) and its
     * derivatives were read at 16 digits, so the 40-digit placement of a
     * derivative's sign change beside the pole (issue #343) saw only rounding
     * noise and four "features" within 10^-5 of log(1/2) collapsed the window
     * onto the pole (issue #350).  The body's own numbers are raised to the
     * same precision first (SetPrecision keeps each binary value exactly). */
    Expr* raised = NULL;
    if (common_has_machine_real(e)) {
        /* with the variables unbound: a caller may have left one bound */
        raised = pr_eval(s, mk2(SYM_SetPrecision, expr_copy((Expr*)e), expr_new_integer(digits)));
        e = raised;
    }
    for (size_t i = 0; i < s->nvar; i++) {
        Expr* c = mk2(SYM_SetPrecision, expr_new_real(xs[i]), expr_new_integer(digits));
        Expr* v = evaluate(c);
        expr_free(c);
        iter_bind(s->vars[i], v);
        expr_free(v);
    }
    Expr* r = evaluate((Expr*)e);
    int cls = PR_HP_UNKNOWN;
    if (pr_real_sign(r, sg, mag)) {
        cls = PR_HP_REAL;
        pr_hp_cancelled = *sg == 0 && !expr_is_integer_like(r);
    } else if (head_name(r) == SYM_Complex && r->data.function.arg_count == 2) {
        int sr, si;
        double mr, mi;
        if (pr_real_sign(r->data.function.args[0], &sr, &mr)
            && pr_real_sign(r->data.function.args[1], &si, &mi)) {
            if (mi <= 1e-30 * mr) { cls = PR_HP_REAL; *sg = sr; *mag = mr; }
            else cls = PR_HP_NONREAL;
        }
    }
    expr_free(r);
    expr_free(raised);
    pr_unbind(s);
    return cls;
}

/* e at `digits`, confirmed at digits + PR_HP_CONFIRM: true when both are reals
 * of one strict sign and agree to 1e-6.  The arithmetic is fixed-precision, so
 * a value whose digits cancelled is not 0 but rounding noise of any sign and
 * size -- Cosh[x] - E^(-x)/2 (Together: (-1 + 2 E^x Cosh[x])/(2 E^x)) at
 * x = -61.5 is E^x/2 = 1e-27, and 40 digits read it as -3.6*10^-19.  Noise
 * does not survive 20 more digits; a value does.  The confirming evaluation
 * is not charged to the probe budget: it is part of the same probe. */
#define PR_HP_CONFIRM 20
static bool pr_hp_stable(PrScope* s, const Expr* e, const double* xs, int digits, int sg, double mag) {
    int sg2;
    double mag2;
    int c2 = pr_hp_eval_digits(s, e, xs, digits + PR_HP_CONFIRM, &sg2, &mag2);
    if (c2 != PR_HP_UNKNOWN) pr_hp_budget++;
    if (c2 != PR_HP_REAL || sg2 != sg) return false;
    /* past the double range (E^(1/x) beside 0) both read as infinite */
    if (isinf(mag) || isinf(mag2)) return isinf(mag) && isinf(mag2);
    return fabs(mag2 - mag) <= 1e-6 * mag2;
}

/* At 40 digits; a value that cancels there -- to 0 (f'' of Log[1 + E^(2 x)] at
 * x = 60 is 1e-52 beside terms of 4), or to noise that 60 digits do not
 * reproduce -- is retried at 150 digits.  Still unconfirmed there, it is
 * reported as a cancelled 0 (pr_hp_cancelled): no evidence of any sign. */
int pr_hp_eval(PrScope* s, const Expr* e, const double* xs, int* sg, double* mag) {
    int c = pr_hp_eval_digits(s, e, xs, PR_HP_DIGITS, sg, mag);
    if (c != PR_HP_REAL || (*sg != 0 && pr_hp_stable(s, e, xs, PR_HP_DIGITS, *sg, *mag))) return c;
    c = pr_hp_eval_digits(s, e, xs, 150, sg, mag);
    if (c == PR_HP_REAL && *sg != 0 && !pr_hp_stable(s, e, xs, 150, *sg, *mag)) {
        *sg = 0;
        *mag = 0;
        pr_hp_cancelled = true;
    }
    return c;
}

/* 1-D convenience. */
int pr_hp_at(PrScope* s, const Expr* e, double x, int* sg, double* mag) {
    double xs[2] = { x, 0.0 };
    return pr_hp_eval(s, e, xs, sg, mag);
}

/* Is the machine sign change of e on [a, b] real?  False only when both ends
 * evaluate, at 40 digits, to reals of the same strict sign (rounding noise). */
static bool pr_hp_sign_change(PrScope* s, const Expr* e, double a, double b) {
    int sa, sb;
    double ma, mb;
    if (pr_hp_at(s, e, a, &sa, &ma) != PR_HP_REAL) return true;
    if (pr_hp_at(s, e, b, &sb, &mb) != PR_HP_REAL) return true;
    /* an end that cancels to 0 even at 150 digits is noise for the machine */
    if (sa == 0 || sb == 0) return false;
    return sa != sb;
}

/* The sign change of e on [a, b] that the machine bisection placed at xz,
 * checked at 40 digits (issue #343).  A derivative sampled in a cancelling
 * form loses its digits beside a pole: f'' of x/(x - 3) is
 * 6/(-27 + 27 x - 9 x^2 + x^3), whose expanded cubic is rounding noise within
 * (27 eps)^(1/3) ~ 2e-5 of 3, so the machine bisection stopped at 3.000009 --
 * a second "feature" beside the pole, which outnumbered the zero at 0 and
 * collapsed the window onto the pole.  When the 40-digit signs at
 * xz -+ h (h = 1e-9 max(1, |xz|)) do not differ, the change is bisected again
 * at 40 digits on [a, b] (about 35 probes); xz unchanged when the probes are
 * spent or a value is not real. */
static double pr_hp_refine_sign(PrScope* s, const Expr* e, double a, double b, double xz) {
    double h = 1e-9 * fmax(1.0, fabs(xz)), m;
    int sl, sr, sa, sm;
    if (pr_hp_at(s, e, xz - h, &sl, &m) != PR_HP_REAL || pr_hp_at(s, e, xz + h, &sr, &m) != PR_HP_REAL)
        return xz;
    if (sl != 0 && sr != 0 && sl != sr) return xz;
    if (pr_hp_at(s, e, a, &sa, &m) != PR_HP_REAL || sa == 0) return xz;
    double lo = a, hi = b;
    for (int it = 0; it < 64 && hi - lo > h; it++) {
        double mid = 0.5 * (lo + hi);
        int c = pr_hp_at(s, e, mid, &sm, &m);
        if (c == PR_HP_UNKNOWN && pr_hp_budget <= 0) return xz;
        if (c != PR_HP_REAL || sm == 0) return mid;      /* the pole (ComplexInfinity) or zero itself */
        if (sm == sa) lo = mid; else hi = mid;
    }
    return 0.5 * (lo + hi);
}

/* Is an exact zero sample of e at x (grid neighbours xl, xr) a zero?  True
 * unless the 40-digit value is real and not small beside the neighbours'
 * (cancellation to an exact machine 0) and they share its sign. */
bool pr_hp_zero(PrScope* s, const Expr* e, double xl, double x, double xr) {
    int s0, sl, sr;
    double m0, ml, mr;
    if (pr_hp_at(s, e, x, &s0, &m0) != PR_HP_REAL) return true;
    if (s0 == 0) {
        /* Every digit cancelled, at x and on both sides, even at 150 digits:
         * the difference of two curves that agree to more than 150 digits
         * (Cosh[x] and E^(-x)/2 below x = -173, apart by E^x/2), whose machine
         * samples are rounding noise with sign changes and exact 0s.  Nothing
         * there is evidence of a zero (issue #352). */
        if (!pr_hp_cancelled) return true;
        if (pr_hp_at(s, e, xl, &sl, &ml) != PR_HP_REAL || sl != 0 || !pr_hp_cancelled) return true;
        if (pr_hp_at(s, e, xr, &sr, &mr) != PR_HP_REAL || sr != 0 || !pr_hp_cancelled) return true;
        return false;
    }
    if (pr_hp_at(s, e, xl, &sl, &ml) != PR_HP_REAL) return true;
    if (pr_hp_at(s, e, xr, &sr, &mr) != PR_HP_REAL) return true;
    if (sl != s0 || sr != s0) return true;
    return m0 <= 1e-6 * fmax(ml, mr);
}

/* Is e, undefined in machine arithmetic at x, really undefined there?  False
 * when it has a real 40-digit value: the machine evaluation overflowed or
 * underflowed in an intermediate. */
bool pr_hp_undefined(PrScope* s, const Expr* e, const double* xs) {
    int sg;
    double mag;
    return pr_hp_eval(s, e, xs, &sg, &mag) != PR_HP_REAL;
}

/* ------------------------------------------------------------------ */
/* Periodicity: an internal, structural FunctionPeriod                 */
/* ------------------------------------------------------------------ */

typedef struct {
    double p[64];
    int n;
    bool fail;
    bool lenient;   /* collect the waves only: other occurrences do not fail */
} PeriodAcc;

/* Is u linear in vars[vi] with a numeric, non-zero slope that does not
 * depend on the other variable?  Sets *slope. */
static bool pr_linear_slope(PrScope* s, const Expr* u, size_t vi, double* slope) {
    double others[2] = { 0.37, 1.91 };
    int no = s->nvar == 2 ? 2 : 1;
    double a0 = 0;
    for (int k = 0; k < no; k++) {
        double u0 = pr_value_at(s, u, vi, 0.0, others[k]);
        double u1 = pr_value_at(s, u, vi, 1.0, others[k]);
        double u2 = pr_value_at(s, u, vi, 2.5, others[k]);
        if (!isfinite(u0) || !isfinite(u1) || !isfinite(u2)) return false;
        double a = u1 - u0;
        double mag = fabs(u0) + fabs(u1) + fabs(u2);
        if (a == 0 || fabs(u2 - u0 - 2.5 * a) > 1e-9 * mag) return false;
        if (k == 0) a0 = a;
        else if (fabs(a - a0) > 1e-9 * fabs(a0)) return false;
    }
    *slope = a0;
    return true;
}

static void pr_period_walk(PrScope* s, const Expr* e, size_t vi, PeriodAcc* acc) {
    const Expr* var = s->vars[vi];
    if (acc->fail || !e) return;
    if (e->type == EXPR_SYMBOL) {
        if (e->data.symbol.name == var->data.symbol.name && !acc->lenient) acc->fail = true;
        return;
    }
    if (e->type != EXPR_FUNCTION || !mentions(e, var)) return;
    const char* hn = head_name(e);
    size_t argc = e->data.function.arg_count;
    double base = 0;
    const Expr* arg = NULL;
    if (hn && argc == 1) {
        if (hn == SYM_Sin || hn == SYM_Cos || hn == SYM_Sec || hn == SYM_Csc) base = 2 * M_PI;
        else if (hn == SYM_Tan || hn == SYM_Cot) base = M_PI;
        else if (hn == SYM_SawtoothWave || hn == SYM_SquareWave || hn == SYM_TriangleWave) base = 1;
        arg = e->data.function.args[0];
    } else if (hn == SYM_Mod && argc == 2 && !mentions(e->data.function.args[1], var)) {
        double m = pr_value_at(s, e->data.function.args[1], vi, 0.0, 0.0);
        if (isfinite(m) && m != 0) base = fabs(m);
        arg = e->data.function.args[0];
    }
    if (base > 0) {
        double a;
        if (!pr_linear_slope(s, arg, vi, &a) || acc->n >= 64) {
            if (!acc->lenient) { acc->fail = true; return; }
        } else {
            acc->p[acc->n++] = base / fabs(a);
            return;
        }
    }
    pr_period_walk(s, e->data.function.head, vi, acc);
    for (size_t i = 0; i < argc; i++) pr_period_walk(s, e->data.function.args[i], vi, acc);
}

/* The period of g in vars[vi] (the LCM of its occurrences' periods), or 0
 * when g is not (usefully) periodic in it.  When every occurrence is
 * periodic but the periods have no (useful) common multiple, g is
 * quasi-periodic (Sin[x] + Sin[Sqrt[2] x]): *quasi is set (if not NULL) and
 * the longest period is returned, whose two periods show the slower wave
 * against the faster. */
double pr_period_q(PrScope* s, const Expr* g, size_t vi, bool* quasi) {
    PeriodAcc acc;
    acc.n = 0;
    acc.fail = acc.lenient = false;
    if (quasi) *quasi = false;
    pr_period_walk(s, g, vi, &acc);
    if (acc.fail || acc.n == 0) return 0;
    double P = acc.p[0], pmin = acc.p[0], pmax = acc.p[0];
    bool lcm = true;
    for (int i = 1; i < acc.n; i++) {
        if (acc.p[i] < pmin) pmin = acc.p[i];
        if (acc.p[i] > pmax) pmax = acc.p[i];
        if (!lcm) continue;
        double r = acc.p[i] / P;
        int b;
        double a = 0;
        for (b = 1; b <= 24; b++) {
            a = floor(r * b + 0.5);
            if (a >= 1 && fabs(r * b - a) <= 1e-9 * r * b) break;
        }
        if (b > 24) lcm = false;
        else P *= a;
    }
    if (lcm && P / pmin <= 40.0 && P > 1e-12 && P < 1e12) return P;
    if (!quasi || !(pmax > 1e-12 && pmax < 1e12)) return 0;
    *quasi = true;
    return pmax;
}

double pr_period(PrScope* s, const Expr* g, size_t vi) {
    return pr_period_q(s, g, vi, NULL);
}

/* The longest period among the waves of g in vars[vi] (the occurrences of
 * Sin, Cos, ... with a linear argument), whatever else g contains; 0 when it
 * has none.  For a non-periodic oscillation (x Sin[x], an enveloped wave
 * Sin[x] Cos[3 x - y] E^(-x^2/20)) two of these periods show the slowest
 * wave. */
double pr_wave_scale(PrScope* s, const Expr* g, size_t vi) {
    PeriodAcc acc;
    acc.n = 0;
    acc.fail = false;
    acc.lenient = true;
    pr_period_walk(s, g, vi, &acc);
    double pmax = 0;
    for (int i = 0; i < acc.n; i++) if (acc.p[i] > pmax) pmax = acc.p[i];
    return pmax > 1e-12 && pmax < 1e4 ? pmax : 0;
}

/* ------------------------------------------------------------------ */
/* Equations for the symbolic stage                                    */
/* ------------------------------------------------------------------ */

/* The equations, each with the source tag that was current when it was
 * added (`cur`). */
typedef struct {
    Expr* e[PR_MAX_EQUATIONS];
    unsigned char t[PR_MAX_EQUATIONS];
    size_t n;
    unsigned char cur;
} EqList;

/* Adds h (owned) unless it is free of every variable or already listed. */
static void eq_add(EqList* L, PrScope* s, Expr* h) {
    bool any = false;
    for (size_t i = 0; i < s->nvar; i++) if (mentions(h, s->vars[i])) any = true;
    if (!any || L->n >= PR_MAX_EQUATIONS) { expr_free(h); return; }
    for (size_t i = 0; i < L->n; i++)
        if (expr_eq(L->e[i], h)) { expr_free(h); return; }
    L->t[L->n] = L->cur;
    L->e[L->n++] = h;
}

static void eq_free(EqList* L) {
    for (size_t i = 0; i < L->n; i++) expr_free(L->e[i]);
    L->n = 0;
}

bool pr_mentions_any(PrScope* s, const Expr* e) {
    for (size_t i = 0; i < s->nvar; i++) if (mentions(e, s->vars[i])) return true;
    return false;
}

/* The switching points of a condition (Piecewise, If, Which, Boole): each
 * comparison a < b, a == b, ... contributes a - b; And / Or / Not recurse. */
static void pr_collect_condition(PrScope* s, const Expr* c, EqList* L) {
    if (!c || c->type != EXPR_FUNCTION || !pr_mentions_any(s, c)) return;
    const char* hn = head_name(c);
    size_t argc = c->data.function.arg_count;
    Expr* const* a = c->data.function.args;
    if (hn == SYM_And || hn == SYM_Or || hn == SYM_Not) {
        for (size_t i = 0; i < argc; i++) pr_collect_condition(s, a[i], L);
    } else if (hn == SYM_Less || hn == SYM_LessEqual || hn == SYM_Greater || hn == SYM_GreaterEqual
               || hn == SYM_Equal || hn == SYM_Unequal) {
        for (size_t i = 0; i + 1 < argc; i++)          /* chained: a < b < c */
            eq_add(L, s, pr_eval(s, mk2(SYM_Plus, expr_copy(a[i]),
                                        mk2(SYM_Times, expr_new_integer(-1), expr_copy(a[i + 1])))));
    } else if (hn == SYM_Inequality) {               /* Inequality[a, Less, b, ...] */
        for (size_t i = 0; i + 2 < argc; i += 2)
            eq_add(L, s, pr_eval(s, mk2(SYM_Plus, expr_copy(a[i]),
                                        mk2(SYM_Times, expr_new_integer(-1), expr_copy(a[i + 2])))));
    }
}

static void pr_collect_boundaries(PrScope* s, const Expr* e, EqList* L);

/* ---- conditions of user definitions ------------------------------------ *
 * f[x] left unevaluated by rules whose patterns carry conditions
 * (f[x_ /; x < 370] := 1; f[x_] := 2) hides its switching points from the
 * structural walk: with a symbolic x no condition decides.  So the rules of
 * f are read directly: each argument pattern is bound to the call's actual
 * argument, and every condition -- on an argument (x_ /; c), on the whole
 * left side (f[x_] /; c), on the right side (f[x_] := r /; c), or a sign
 * test (x_?Positive) -- has the bindings substituted and contributes its
 * switching points like a Piecewise condition.  The right sides, with the
 * same bindings, are walked too (their radicands, logarithms, nested
 * definitions), to a depth of PR_RULE_DEPTH. */

#define PR_RULE_DEPTH 3
#define PR_RULE_MAX   16      /* rules read per head */
#define PR_RULE_ITEMS 16      /* bindings / conditions per rule */

typedef struct {
    Expr* bind[PR_RULE_ITEMS];   /* Rule[v, actual] (owned) */
    size_t nb;
    const Expr* raw[PR_RULE_ITEMS];   /* conditions in the pattern's names (borrowed) */
    size_t nr;
    Expr* done[PR_RULE_ITEMS];   /* conditions already in the call's terms (owned) */
    size_t nd;
    bool fail;                   /* a shape this reader does not handle */
} PrRuleRead;

static void prr_free(PrRuleRead* r) {
    for (size_t i = 0; i < r->nb; i++) expr_free(r->bind[i]);
    for (size_t i = 0; i < r->nd; i++) expr_free(r->done[i]);
    r->nb = r->nd = r->nr = 0;
}

static void prr_raw(PrRuleRead* r, const Expr* c) {
    if (r->nr < PR_RULE_ITEMS) r->raw[r->nr++] = c; else r->fail = true;
}

/* Bind the argument pattern `pat` to the actual argument `act`. */
static void prr_bind(PrRuleRead* r, const Expr* pat, const Expr* act) {
    if (r->fail || pat->type != EXPR_FUNCTION) return;   /* a literal: no binding */
    const char* hn = head_name(pat);
    size_t n = pat->data.function.arg_count;
    Expr* const* a = pat->data.function.args;
    if (hn == SYM_Pattern && n == 2 && a[0]->type == EXPR_SYMBOL) {
        if (r->nb < PR_RULE_ITEMS)
            r->bind[r->nb++] = mk2(SYM_Rule, expr_copy(a[0]), expr_copy((Expr*)act));
        else r->fail = true;
        prr_bind(r, a[1], act);
    } else if (hn == SYM_Condition && n == 2) {
        prr_raw(r, a[1]);
        prr_bind(r, a[0], act);
    } else if (hn == SYM_PatternTest && n == 2) {
        /* the sign tests: the matched value against 0 */
        const char* t = a[1]->type == EXPR_SYMBOL ? a[1]->data.symbol.name : NULL;
        const char* cmp = t == SYM_Positive ? SYM_Greater : t == SYM_Negative ? SYM_Less
                        : t == SYM_NonNegative ? SYM_GreaterEqual
                        : t == SYM_NonPositive ? SYM_LessEqual : NULL;
        if (cmp && r->nd < PR_RULE_ITEMS)
            r->done[r->nd++] = mk2(cmp, expr_copy((Expr*)act), expr_new_integer(0));
        prr_bind(r, a[0], act);
    } else if (SYM_IS_HOLDPATTERN(hn) && n == 1) {
        prr_bind(r, a[0], act);
    } else if (hn == SYM_BlankSequence || hn == SYM_BlankNullSequence || hn == SYM_Optional
               || hn == SYM_Repeated || hn == SYM_RepeatedNull || hn == SYM_Alternatives) {
        r->fail = true;   /* argument positions no longer line up */
    }
}

/* `x` with the rule's bindings substituted, unevaluated (caller owns). */
static Expr* prr_subst(PrScope* s, const PrRuleRead* r, const Expr* x) {
    Expr** rs = malloc((r->nb ? r->nb : 1) * sizeof(Expr*));
    if (!rs) return NULL;
    for (size_t i = 0; i < r->nb; i++) rs[i] = expr_copy(r->bind[i]);
    Expr* held = pr_eval(s, mk2(SYM_ReplaceAll, mk1(SYM_Hold, expr_copy((Expr*)x)),
                                expr_new_function(expr_new_symbol(SYM_List), rs, r->nb)));
    free(rs);
    Expr* out = NULL;
    if (head_name(held) == SYM_Hold && held->data.function.arg_count == 1) {
        out = held->data.function.args[0];
        held->data.function.args[0] = NULL;
    }
    expr_free(held);
    return out;
}

/* True when e calls a user definition one of whose rules carries a
 * condition (a Condition or PatternTest in its pattern, or a right side
 * r /; c).  Such a call evaluated with a symbolic variable takes whichever
 * rule needs no condition: g[x_ /; x < 370] := 1; g[x_] := 2 makes g[x]
 * the constant 2, and the estimator would see no feature at all. */
static bool pr_pattern_conditional(const Expr* p) {
    if (!p || p->type != EXPR_FUNCTION) return false;
    const char* hn = head_name(p);
    if (hn == SYM_Condition || hn == SYM_PatternTest) return true;
    for (size_t i = 0; i < p->data.function.arg_count; i++)
        if (pr_pattern_conditional(p->data.function.args[i])) return true;
    return false;
}

bool pr_has_conditional_defs(const Expr* e, int depth) {
    if (!e || e->type != EXPR_FUNCTION || depth > 64) return false;
    const Expr* h = e->data.function.head;
    if (h && h->type == EXPR_SYMBOL) {
        SymbolDef* def = symtab_lookup(h->data.symbol.name);
        if (def && def->down_values && !def->builtin_func) {
            int k = 0;
            for (const Rule* ru = def->down_values; ru && k < PR_RULE_MAX; ru = ru->next, k++)
                if (pr_pattern_conditional(ru->pattern)
                    || (ru->replacement && head_name(ru->replacement) == SYM_Condition))
                    return true;
        }
    } else if (pr_has_conditional_defs(h, depth + 1)) {
        return true;
    }
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (pr_has_conditional_defs(e->data.function.args[i], depth + 1)) return true;
    return false;
}

/* The body as the estimator reads it: evaluated, unless it calls a
 * conditional user definition -- then held as written, so the samples
 * evaluate it at numbers (where the conditions decide) and the rule reader
 * (pr_collect_rule_conditions) sees the calls. */
Expr* pr_eval_body(PrScope* s, const Expr* body) {
    if (pr_has_conditional_defs(body, 0)) return expr_copy((Expr*)body);
    return pr_eval(s, expr_copy((Expr*)body));
}

/* g /. rule (both owned), evaluated -- or, when g calls a conditional user
 * definition, substituted under Hold so the call is not collapsed onto its
 * unconditional rule (pr_eval_body). */
Expr* pr_replace_body(PrScope* s, Expr* g, Expr* rule) {
    if (!pr_has_conditional_defs(g, 0)) return pr_eval(s, mk2(SYM_ReplaceAll, g, rule));
    Expr* held = pr_eval(s, mk2(SYM_ReplaceAll, mk1(SYM_Hold, g), rule));
    Expr* out = NULL;
    if (head_name(held) == SYM_Hold && held->data.function.arg_count == 1) {
        out = held->data.function.args[0];
        held->data.function.args[0] = NULL;
    }
    expr_free(held);
    return out;
}

/* g - h (borrowed), evaluated -- or left unevaluated when either calls a
 * conditional user definition (pr_eval_body): prCj[x] - x would otherwise
 * collapse to 2 - x and report a spurious intersection at 2. */
Expr* pr_difference(PrScope* s, const Expr* g, const Expr* h) {
    Expr* d = mk2(SYM_Plus, expr_copy((Expr*)g), mk2(SYM_Times, expr_new_integer(-1), expr_copy((Expr*)h)));
    if (pr_has_conditional_defs(d, 0)) return d;
    return pr_eval(s, d);
}

static bool pr_has_machine_real(const Expr* e) {
    if (!e) return false;
    if (e->type == EXPR_REAL) return true;
    if (e->type != EXPR_FUNCTION) return false;
    if (pr_has_machine_real(e->data.function.head)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (pr_has_machine_real(e->data.function.args[i])) return true;
    return false;
}

/* g - h as its zeros are sought (issue #344): exact where the inputs are
 * approximate (Rationalize[_, 0]: 0.1 is 1/10), then Together when that is
 * at most twice the size.  Two curves that stay close cancel in g - h as
 * written -- 2 x against ((x + 0.1)^2 - x^2)/0.1 differ by the constant 1/10,
 * x against (x^3 + 1)/(x^2 + 1) by (x - 1)/(x^2 + 1) -- and far out the
 * machine samples of the written difference are rounding noise whose sign
 * changes read as intersections near 10^8.  Held like pr_difference when
 * either calls a conditional definition. */
Expr* pr_difference_exact(PrScope* s, const Expr* g, const Expr* h) {
    Expr* d = pr_difference(s, g, h);
    if (!d || pr_has_conditional_defs(d, 0) || !pr_solvable(d)) return d;
    if (pr_has_machine_real(d)) {
        Expr* r = pr_guarded(s, mk2(SYM_Rationalize, expr_copy(d), expr_new_integer(0)), 0.05);
        if (r && !pr_has_machine_real(r) && head_name(r) != SYM_Rationalize) { expr_free(d); d = r; }
        else expr_free(r);
    }
    Expr* t = pr_guarded(s, mk1(SYM_Together, expr_copy(d)), 0.05);
    if (t && head_name(t) != SYM_Together
        && pr_leaf_count(t, PR_MAX_LEAVES + 1) <= 2 * pr_leaf_count(d, PR_MAX_LEAVES + 1)) {
        expr_free(d);
        return t;
    }
    expr_free(t);
    return d;
}

static int pr_rule_depth = 0;

static void pr_collect_rule_conditions(PrScope* s, const Expr* e, EqList* L) {
    const Expr* h = e->data.function.head;
    if (!h || h->type != EXPR_SYMBOL || pr_rule_depth >= PR_RULE_DEPTH) return;
    SymbolDef* def = symtab_lookup(h->data.symbol.name);
    if (!def || !def->down_values || def->builtin_func) return;
    size_t argc = e->data.function.arg_count;
    pr_rule_depth++;
    int nrule = 0;
    for (const Rule* ru = def->down_values; ru && nrule < PR_RULE_MAX && !pr_expired(s);
         ru = ru->next, nrule++) {
        PrRuleRead r;
        memset(&r, 0, sizeof r);
        const Expr* lhs = ru->pattern;
        while (lhs && lhs->type == EXPR_FUNCTION && lhs->data.function.arg_count >= 1
               && (SYM_IS_HOLDPATTERN(head_name(lhs)) || head_name(lhs) == SYM_Condition)) {
            if (head_name(lhs) == SYM_Condition && lhs->data.function.arg_count == 2)
                prr_raw(&r, lhs->data.function.args[1]);
            lhs = lhs->data.function.args[0];
        }
        if (!lhs || lhs->type != EXPR_FUNCTION || lhs->data.function.arg_count != argc
            || !expr_eq(lhs->data.function.head, (Expr*)h)) { prr_free(&r); continue; }
        for (size_t i = 0; i < argc && !r.fail; i++)
            prr_bind(&r, lhs->data.function.args[i], e->data.function.args[i]);
        const Expr* rhs = ru->replacement;
        if (rhs && head_name(rhs) == SYM_Condition && rhs->data.function.arg_count == 2) {
            prr_raw(&r, rhs->data.function.args[1]);
            rhs = rhs->data.function.args[0];
        }
        if (r.fail) { prr_free(&r); continue; }
        for (size_t i = 0; i < r.nr; i++) {
            Expr* c = prr_subst(s, &r, r.raw[i]);
            L->cur = PR_SRC_STEP;
            pr_collect_condition(s, c, L);
            expr_free(c);
        }
        for (size_t i = 0; i < r.nd; i++) {
            L->cur = PR_SRC_STEP;
            pr_collect_condition(s, r.done[i], L);
        }
        /* the right side's own boundaries, for a rule without conditions only:
         * a conditional rule's right side holds only on its region, and its
         * radicands and logarithms elsewhere are spurious (Log[x + 1] for
         * x_?Positive has no boundary at -1); its switching points are its
         * conditions, collected above */
        bool conditional = r.nr > 0 || r.nd > 0 || rhs != ru->replacement;
        if (rhs && !conditional) {
            Expr* body = prr_subst(s, &r, rhs);
            pr_collect_boundaries(s, body, L);
            expr_free(body);
        }
        prr_free(&r);
    }
    pr_rule_depth--;
}

/* Domain boundaries, kinks and step points of g: radicands (the base of a
 * non-integer power), Log arguments, ArcSin/ArcCos arguments -+ 1, ArcCosh's
 * argument - 1, ArcTanh/ArcCoth arguments -+ 1, Abs / Max / Min kinks. */
static void pr_collect_boundaries(PrScope* s, const Expr* e, EqList* L) {
    if (!e || e->type != EXPR_FUNCTION || !pr_mentions_any(s, e)) return;
    const char* hn = head_name(e);
    size_t argc = e->data.function.arg_count;
    Expr* const* a = e->data.function.args;
    if (hn == SYM_Power && argc == 2 && !pr_mentions_any(s, a[1])
        && a[1]->type != EXPR_INTEGER && a[1]->type != EXPR_BIGINT) {
        L->cur = PR_SRC_DOMAIN;
        eq_add(L, s, expr_copy(a[0]));
    } else if (hn == SYM_Log && (argc == 1 || argc == 2)) {
        L->cur = PR_SRC_DOMAIN;
        eq_add(L, s, expr_copy(a[argc - 1]));
    } else if ((hn == SYM_ArcSin || hn == SYM_ArcCos || hn == SYM_ArcTanh || hn == SYM_ArcCoth)
               && argc == 1) {
        L->cur = PR_SRC_DOMAIN;
        eq_add(L, s, pr_eval(s, mk2(SYM_Plus, expr_copy(a[0]), expr_new_integer(-1))));
        eq_add(L, s, pr_eval(s, mk2(SYM_Plus, expr_copy(a[0]), expr_new_integer(1))));
    } else if (hn == SYM_ArcCosh && argc == 1) {
        L->cur = PR_SRC_DOMAIN;
        eq_add(L, s, pr_eval(s, mk2(SYM_Plus, expr_copy(a[0]), expr_new_integer(-1))));
    } else if (hn == SYM_Abs && argc == 1) {
        L->cur = PR_SRC_KINK;
        eq_add(L, s, expr_copy(a[0]));
    } else if (hn == SYM_Clip && argc >= 1) {
        /* Clip[u] clips at -+1, Clip[u, {a, b}] at a and b */
        Expr* lim[2] = { NULL, NULL };
        L->cur = PR_SRC_KINK;
        if (argc == 1) { lim[0] = expr_new_integer(-1); lim[1] = expr_new_integer(1); }
        else if (head_name(a[1]) == SYM_List && a[1]->data.function.arg_count == 2) {
            lim[0] = expr_copy(a[1]->data.function.args[0]);
            lim[1] = expr_copy(a[1]->data.function.args[1]);
        }
        for (int i = 0; i < 2; i++)
            if (lim[i])
                eq_add(L, s, pr_eval(s, mk2(SYM_Plus, expr_copy(a[0]),
                                            mk2(SYM_Times, expr_new_integer(-1), lim[i]))));
    } else if (hn == SYM_Piecewise && argc >= 1 && head_name(a[0]) == SYM_List) {
        /* Piecewise[{{v1, c1}, ...}, d]: the conditions switch */
        L->cur = PR_SRC_STEP;
        for (size_t i = 0; i < a[0]->data.function.arg_count; i++) {
            const Expr* pc = a[0]->data.function.args[i];
            if (head_name(pc) == SYM_List && pc->data.function.arg_count == 2)
                pr_collect_condition(s, pc->data.function.args[1], L);
        }
    } else if ((hn == SYM_If || hn == SYM_Boole) && argc >= 1) {
        L->cur = PR_SRC_STEP;
        pr_collect_condition(s, a[0], L);
    } else if (hn == SYM_Which) {
        L->cur = PR_SRC_STEP;
        for (size_t i = 0; i + 1 < argc; i += 2) pr_collect_condition(s, a[i], L);
    } else if ((hn == SYM_Max || hn == SYM_Min) && argc == 2) {
        L->cur = PR_SRC_KINK;
        eq_add(L, s, pr_eval(s, mk2(SYM_Plus, expr_copy(a[0]),
                                   mk2(SYM_Times, expr_new_integer(-1), expr_copy(a[1])))));
    }
    else if (e->data.function.head && e->data.function.head->type == EXPR_SYMBOL)
        pr_collect_rule_conditions(s, e, L);   /* a user definition left unevaluated */
    for (size_t i = 0; i < argc; i++) pr_collect_boundaries(s, a[i], L);
}

/* Jump and pole equations from Plot's Exclusions collector.  Sets *floorlike
 * for a Floor-type step (infinitely many jumps when its argument is
 * unbounded). */
static void pr_collect_jumps(PrScope* s, const Expr* g, const Expr* var, EqList* L, bool* floorlike) {
    PlotJumpArg ja[32];
    size_t n = 0;
    plot_collect_jump_args(g, var->data.symbol.name, false, ja, &n, 16);
    plot_collect_jump_args(g, var->data.symbol.name, true, ja, &n, 32);
    for (size_t i = 0; i < n; i++) {
        Expr* u = expr_copy((Expr*)ja[i].g);
        switch (ja[i].kind) {
        case 4: case 5: L->cur = PR_SRC_STEP; eq_add(L, s, u); break;
        case 8: L->cur = PR_SRC_POLE; eq_add(L, s, u); break;
        case 6: L->cur = PR_SRC_POLE; eq_add(L, s, mk1(SYM_Cos, u)); break;
        case 7: L->cur = PR_SRC_POLE; eq_add(L, s, mk1(SYM_Sin, u)); break;
        default:
            /* A Floor-type step jumps wherever its argument g crosses an
             * integer (Round: a half-integer); the steps nearest the origin
             * (g = -1, 0, 1) are features, which put the width of a step on
             * the window's scale.  The numeric grids alone found only the
             * jump at 0 of Floor[x/100] -- the others lie at the ends of
             * [-100, 100] or beyond -- and a lone feature at 0, bisected to
             * -2*10^-13, gave a window of 10^-10 (issue #351). */
            *floorlike = true;
            L->cur = PR_SRC_STEP;
            if (ja[i].kind == 2) {
                eq_add(L, s, pr_eval(s, mk2(SYM_Plus, expr_copy(u), mk2(SYM_Rational, expr_new_integer(-1), expr_new_integer(2)))));
                eq_add(L, s, pr_eval(s, mk2(SYM_Plus, expr_copy(u), mk2(SYM_Rational, expr_new_integer(1), expr_new_integer(2)))));
            } else {
                if (ja[i].kind != 3) eq_add(L, s, expr_copy(u));
                eq_add(L, s, pr_eval(s, mk2(SYM_Plus, expr_copy(u), expr_new_integer(-1))));
                eq_add(L, s, pr_eval(s, mk2(SYM_Plus, expr_copy(u), expr_new_integer(1))));
            }
            expr_free(u);
            break;
        }
    }
}

/* Heads Solve must not be handed (Solve[D[Floor[x], x] == 0] overflows the
 * recursion limit; piecewise heads are not solved over the Reals anyway). */
static bool pr_unsafe_head(const Expr* e) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    const Expr* h = e->data.function.head;
    if (h->type == EXPR_FUNCTION) {
        if (head_name(h) == SYM_Derivative) return true;
        if (pr_unsafe_head(h)) return true;
    }
    const char* hn = head_name(e);
    if (hn == SYM_Piecewise || hn == SYM_Floor || hn == SYM_Ceiling || hn == SYM_Round
        || hn == SYM_IntegerPart || hn == SYM_FractionalPart || hn == SYM_Mod
        || hn == SYM_Max || hn == SYM_Min || hn == SYM_UnitStep || hn == SYM_HeavisideTheta
        || hn == SYM_Sign || hn == SYM_DiracDelta || hn == SYM_If || hn == SYM_Which
        || hn == SYM_Clip || hn == SYM_Derivative)
        return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (pr_unsafe_head(e->data.function.args[i])) return true;
    return false;
}

bool pr_solvable(const Expr* h) {
    return pr_leaf_count(h, PR_MAX_LEAVES + 1) <= PR_MAX_LEAVES && !pr_unsafe_head(h);
}

/* ------------------------------------------------------------------ */
/* Reading Solve / NSolve answers                                      */
/* ------------------------------------------------------------------ */

bool pr_has_C(const Expr* e) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    if (head_name(e) == SYM_C) return true;
    if (pr_has_C(e->data.function.head)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (pr_has_C(e->data.function.args[i])) return true;
    return false;
}

/* The members C[_] = -5..5 of a 1-D solution family `val` (a
 * ConditionalExpression[v, cond] or a bare v with C[k]) that satisfy the
 * condition.  Pushes them to `feat`; sets *unbounded when the members move
 * outward with |k| (Pi k) rather than accumulating (1/(2 Pi k)). */
static void pr_family(PrScope* s, const Expr* val, DVec* feat, bool* unbounded) {
    const Expr* v = val;
    const Expr* cond = NULL;
    if (head_name(val) == SYM_ConditionalExpression && val->data.function.arg_count == 2) {
        v = val->data.function.args[0];
        cond = val->data.function.args[1];
    }
    if (s->fams && s->fams->n < PR_MAX_FAMILIES) {
        /* kept for the feature routines (spacing, accumulation point) */
        s->fams->e[s->fams->n] = expr_copy((Expr*)val);
        s->fams->tag[s->fams->n++] = feat->cur;
    }
    double lo2 = INFINITY, hi2 = -INFINITY, lo5 = INFINITY, hi5 = -INFINITY;
    double xk[11];
    bool okk[11] = { false };
    int count = 0;
    for (int k = -5; k <= 5; k++) {
        Expr* rule = mk2(SYM_Rule, mk1(SYM_C, expr_new_function(expr_new_symbol(SYM_Blank), NULL, 0)),
                         expr_new_integer(k));
        Expr* pair = mk2(SYM_List, expr_copy((Expr*)v),
                         cond ? expr_copy((Expr*)cond) : expr_new_symbol(SYM_True));
        Expr* r = pr_eval(s, mk2(SYM_ReplaceAll, pair, rule));
        double x;
        if (head_name(r) == SYM_List && r->data.function.arg_count == 2
            && sym_is(r->data.function.args[1], SYM_True)
            && numericize_bound(r->data.function.args[0], &x)) {
            dv_push(feat, x);
            pr_trace("family", 0, x);
            xk[k + 5] = x;
            okk[k + 5] = true;
            count++;
            if (x < lo5) lo5 = x;
            if (x > hi5) hi5 = x;
            if (k >= -2 && k <= 2) { if (x < lo2) lo2 = x; if (x > hi2) hi2 = x; }
        }
        expr_free(r);
    }
    if (count >= 3 && !(hi2 >= lo2)) {
        /* only |k| > 2 are members: outward when they grow in magnitude with
         * |k| (Sqrt[Pi k]), not when they accumulate (1/Sqrt[Pi k] of
         * Sin[1/x^2]) */
        for (int sd = 1; sd >= -1; sd -= 2) {
            int k0 = 0, k1 = 0;
            for (int k = 3; k <= 5; k++)
                if (okk[sd * k + 5]) { if (!k0) k0 = k; k1 = k; }
            if (k0 && k1 > k0) {
                if (fabs(xk[sd * k1 + 5]) > fabs(xk[sd * k0 + 5])) *unbounded = true;
                break;
            }
            if (k0 && k1 == k0) break;
        }
    } else if (count >= 3 && (hi5 - lo5) > 1.5 * (hi2 - lo2) + 1e-300) {
        /* the spread grows; outward only if the members far in k are also
         * the largest (the one-sided 1/Sqrt[...] families of Sin[1/x^2]
         * spread as they accumulate at 0) */
        double msmall = 0, mbig = 0;
        for (int k = -5; k <= 5; k++) {
            if (!okk[k + 5]) continue;
            if (abs(k) <= 2) msmall = fmax(msmall, fabs(xk[k + 5]));
            else mbig = fmax(mbig, fabs(xk[k + 5]));
        }
        if (mbig > msmall) *unbounded = true;
    }
    if (*unbounded) pr_trace("unbounded family", count, hi5 - lo5);
}

/* Reads a Solve / NSolve answer `r` (a List of Lists of Rules).  The value of
 * vars[k] in each solution goes to feat[k] (feat[1] may be NULL in 1-D).
 * Families are expanded when `families` (1-D solves) is set.  Returns false when `r` is not an
 * answer (Solve returned unevaluated). */
bool pr_read_solutions(PrScope* s, const Expr* r, DVec* feat[PR_MAX_VARS], bool* unbounded, bool families) {
    if (head_name(r) != SYM_List) return false;
    size_t nsol = r->data.function.arg_count;
    if (nsol > PR_MAX_SOLUTIONS) nsol = PR_MAX_SOLUTIONS;
    for (size_t i = 0; i < nsol; i++) {
        const Expr* sol = r->data.function.args[i];
        if (head_name(sol) != SYM_List) continue;
        for (size_t j = 0; j < sol->data.function.arg_count; j++) {
            const Expr* rule = sol->data.function.args[j];
            if (head_name(rule) != SYM_Rule || rule->data.function.arg_count != 2) continue;
            const Expr* lhs = rule->data.function.args[0];
            const Expr* val = rule->data.function.args[1];
            for (size_t k = 0; k < s->nvar; k++) {
                if (!sym_is(lhs, s->vars[k]->data.symbol.name) || !feat[k]) continue;
                if (pr_has_C(val)) {
                    if (families) pr_family(s, val, feat[k], unbounded);
                    continue;
                }
                const Expr* v = val;
                if (head_name(v) == SYM_ConditionalExpression && v->data.function.arg_count == 2)
                    v = v->data.function.args[0];
                if (pr_mentions_any(s, v)) continue;
                double x;
                if (numericize_bound((Expr*)v, &x)) { dv_push(feat[k], x); pr_trace("solve", (int)k, x); }
            }
        }
    }
    return true;
}

/* Solve[h == 0, var, Reals], then NSolve on the box |var| < 100 when Solve
 * declines.  1-D. */
void pr_solve_1d(PrScope* s, const Expr* h, const Expr* var, DVec* feat, bool* unbounded) {
    if (!mentions(h, var) || !pr_solvable(h) || pr_expired(s)) return;
    DVec* fv[PR_MAX_VARS] = { NULL, NULL, NULL };
    for (size_t k = 0; k < s->nvar; k++) if (s->vars[k] == var) fv[k] = feat;
    Expr* eq = mk2(SYM_Equal, expr_copy((Expr*)h), expr_new_integer(0));
    Expr* r = pr_guarded(s, mk3(SYM_Solve, eq, expr_copy((Expr*)var), expr_new_symbol(SYM_Reals)),
                         PR_SOLVE_SECS);
    bool ok = r && pr_read_solutions(s, r, fv, unbounded, true);
    expr_free(r);
    if (ok || pr_expired(s)) return;
    Expr* box = mk3(SYM_Less, expr_new_integer(-100), expr_copy((Expr*)var), expr_new_integer(100));
    Expr* sys = mk2(SYM_And, mk2(SYM_Equal, expr_copy((Expr*)h), expr_new_integer(0)), box);
    r = pr_guarded(s, mk3(SYM_NSolve, sys, expr_copy((Expr*)var), expr_new_symbol(SYM_Reals)),
                   PR_NSOLVE_SECS);
    if (r) pr_read_solutions(s, r, fv, unbounded, true);
    expr_free(r);
}

/* D[g, var] with the real-variable derivative of Abs (Abs'[u] -> Sign[u]),
 * so that a cusp shows up as a sign change of g'.  NULL when the derivative
 * is too large to be useful. */
Expr* pr_derivative(PrScope* s, const Expr* g, const Expr* var) {
    Expr* d = pr_eval(s, mk2(SYM_D, expr_copy((Expr*)g), expr_copy((Expr*)var)));
    if (!d) return NULL;
    Expr* dabs = mk1(SYM_Derivative, expr_new_integer(1));
    Expr* args[1] = { expr_new_symbol(SYM_Abs) };
    Expr* dabs_f = expr_new_function(dabs, args, 1);
    d = pr_eval(s, mk2(SYM_ReplaceAll, d, mk2(SYM_Rule, dabs_f, expr_new_symbol(SYM_Sign))));
    if (!d || pr_leaf_count(d, PR_MAX_LEAVES + 1) > PR_MAX_LEAVES || head_name(d) == SYM_D) {
        expr_free(d);
        return NULL;
    }
    /* Together when that is no larger: the quotient rule leaves terms that
     * cancel ((Log[1 + E^(2 x)])'' is a difference of two terms near 4 whose
     * value is 4 E^(-2 x)), and every cancelled term is rounding noise in the
     * samples */
    Expr* t = pr_guarded(s, mk1(SYM_Together, expr_copy(d)), 0.05);
    if (t && head_name(t) != SYM_Together
        && pr_leaf_count(t, PR_MAX_LEAVES + 1) <= pr_leaf_count(d, PR_MAX_LEAVES + 1)) {
        expr_free(d);
        d = t;
    } else {
        expr_free(t);
    }
    return d;
}

/* The symbolic stage of the 1-D estimator for g in var (the scope's variable
 * vi), under the scope's clock up to `until`.  Each solution is pushed with
 * its equation's source tag; `unb` (may be NULL) receives, per source,
 * whether it has infinitely many. */
static void pr_symbolic_1d(PrScope* s, const Expr* g, const Expr* g1, const Expr* g2,
                           const Expr* var, double until, DVec* feat, bool* unbounded, bool* unb) {
    double saved = s->deadline;
    if (until < s->deadline) s->deadline = until;
    EqList L;
    L.n = 0;
    L.cur = PR_SRC_NONE;
    bool floorlike = false;
    L.cur = PR_SRC_F;
    eq_add(&L, s, expr_copy((Expr*)g));
    L.cur = PR_SRC_F1;
    if (g1) eq_add(&L, s, expr_copy((Expr*)g1));
    L.cur = PR_SRC_F2;
    if (g2) eq_add(&L, s, expr_copy((Expr*)g2));
    L.cur = PR_SRC_DEN;
    Expr* den = pr_eval(s, mk1(SYM_Denominator, mk1(SYM_Together, expr_copy((Expr*)g))));
    if (den) eq_add(&L, s, den);
    /* the denominator as written keeps a removable singularity, which
     * Together cancels: the hole of (x^2 - 1)/(x + 1) at -1 is a feature */
    L.cur = PR_SRC_HOLE;
    den = pr_eval(s, mk1(SYM_Denominator, expr_copy((Expr*)g)));
    if (den) eq_add(&L, s, den);
    pr_collect_jumps(s, g, var, &L, &floorlike);
    pr_collect_boundaries(s, g, &L);
    if (floorlike) {
        *unbounded = true;
        if (unb) unb[PR_SRC_STEP] = true;
    }
    for (size_t i = 0; i < L.n && !pr_expired(s); i++) {
        double t0 = pr_now();
        bool u = false;
        feat->cur = L.t[i];
        pr_solve_1d(s, L.e[i], var, feat, &u);
        if (u) {
            *unbounded = true;
            if (unb) unb[L.t[i]] = true;
        }
        if (pr_debug()) {
            char* es = expr_to_string(L.e[i]);
            fprintf(stderr, "[plotrange] solve %.1f ms: %.120s\n", 1e3 * (pr_now() - t0), es ? es : "?");
            free(es);
        }
    }
    eq_free(&L);
    s->deadline = saved;
}

/* ------------------------------------------------------------------ */
/* Numeric stage (1-D)                                                 */
/* ------------------------------------------------------------------ */

/* Bisect a strict sign change of f on [a, b] (fa, fb defined, opposite signs).
 * Converges to a zero, or to a pole across which f changes sign. */
static double pr_bisect_sign(PrScope* s, const PrFn* f, double a, double fa, double b, double tol) {
    for (int it = 0; it < 64 && b - a > tol && !pr_expired(s); it++) {
        double m = 0.5 * (a + b), fm;
        if (!prfn_at(s, f, m, &fm)) return m;
        if (fm == 0) return m;
        if (sgn(fm) == sgn(fa)) { a = m; fa = fm; } else b = m;
    }
    return 0.5 * (a + b);
}

/* Bisect the boundary between a defined point `a` and an undefined `b`;
 * returns the defined side. */
static double pr_bisect_domain2(PrScope* s, const PrFn* f, double a, double b, double tol, double* bout) {
    for (int it = 0; it < 64 && fabs(b - a) > tol; it++) {
        double m = 0.5 * (a + b), fm;
        if (prfn_at(s, f, m, &fm)) a = m; else b = m;
    }
    if (bout) *bout = b;
    return a;
}

static double pr_bisect_domain(PrScope* s, const PrFn* f, double a, double b, double tol) {
    return pr_bisect_domain2(s, f, a, b, tol, NULL);
}

/* Is the large difference f(b) - f(a) a jump (or pole)?  Keeps the half with
 * the larger difference; a steep but smooth rise shrinks away, a jump does
 * not.  On success *at is the location. */
static bool pr_bisect_jump(PrScope* s, const PrFn* f, double a, double fa, double b, double fb,
                           double tol, double* at) {
    double d0 = fabs(fb - fa);
    for (int it = 0; it < 64 && b - a > tol && !pr_expired(s); it++) {
        double m = 0.5 * (a + b), fm;
        if (!prfn_at(s, f, m, &fm)) { *at = m; return true; }
        if (fabs(fm - fa) >= fabs(fb - fm)) { b = m; fb = fm; } else { a = m; fa = fm; }
    }
    *at = 0.5 * (a + b);
    return fabs(fb - fa) >= 0.25 * d0;
}

/* Does the sign change of v on [i, i + 1] sit in a run of three or more
 * consecutive sign changes?  The samples alternate in sign, so they do not
 * resolve the function there: rounding noise (a derivative that cancels to
 * nearly 0), or aliasing of an oscillation faster than the grid.  Either way
 * the crossings are not features this grid can place. */
static bool pr_flip_run(const double* v, const unsigned char* d, int i, int got) {
#define FLIP(j) ((j) >= 0 && (j) + 1 < got && d[j] && d[(j) + 1] && v[j] != 0 && v[(j) + 1] != 0 \
                 && sgn(v[j]) != sgn(v[(j) + 1]))
    int left = FLIP(i - 1) + (FLIP(i - 1) && FLIP(i - 2));
    int right = FLIP(i + 1) + (FLIP(i + 1) && FLIP(i + 2));
#undef FLIP
    return left + right >= 2;
}

/* Scan the grid xs[0 .. n) (ascending): f's domain transitions and jumps,
 * and the sign changes of f, f', f'' (fns[0..nf)), bisected to features.
 * Zeros and sign changes of fns[k] are tagged ktag[k]; domain transitions
 * PR_SRC_DOMAIN, jumps PR_SRC_NUMJUMP. */
static void pr_scan_1d(PrScope* s, const PrFn* fns, const unsigned char* ktag, int nf,
                       const double* xs, int n, bool uniform, DVec* feat) {
    double* val = malloc(sizeof(double) * (size_t)n * (size_t)nf);
    unsigned char* def = malloc((size_t)n * (size_t)nf);
    int got = 0;
    for (int i = 0; i < n; i++) {
        if ((i & 31) == 0 && pr_expired(s)) break;
        for (int k = 0; k < nf; k++)
            def[k * n + i] = prfn_at(s, &fns[k], xs[i], &val[k * n + i]);
        got = i + 1;
    }
    /* an isolated defined sample in a run of undefined ones (x^x at a
     * negative integer) is not a piece of the domain.  An alternation of
     * single defined and undefined samples is not that: it is a grid hitting
     * poles (Gamma on the half-integers of the S = 100 grid). */
    for (int k = 0; k < nf; k++) {
        unsigned char* d = def + (size_t)k * n;
        for (int i = 1; i + 1 < got; i++)
            if (d[i] && !d[i - 1] && !d[i + 1]
                && ((i >= 2 && !d[i - 2]) || (i + 2 < got && !d[i + 2])))
                d[i] = 0;
    }
    double vmax = 0;
    for (int i = 0; i < got; i++) if (def[i] && fabs(val[i]) > vmax) vmax = fabs(val[i]);
    for (int k = 0; k < nf; k++) {
        const double* v = val + (size_t)k * n;
        const unsigned char* d = def + (size_t)k * n;
        for (int i = 0; i < got; i++) {
            if (pr_expired(s)) break;
            /* an exact zero sample is a feature when isolated: a run of zeros
             * is an identically zero stretch or an underflow, not a root */
            if (d[i] && v[i] == 0 && !(i > 0 && d[i - 1] && v[i - 1] == 0)
                && !(i + 1 < got && d[i + 1] && v[i + 1] == 0)) {
                /* a derivative's exact zero far out on the log grid, or one
                 * that is a cancellation to machine 0 (f' of x Sin[1/x] at
                 * 10^8), is not a feature */
                bool far = k > 0 && !uniform && fabs(xs[i]) > 100;
                bool real0 = k == 0 || i == 0 || i + 1 >= got
                    || pr_hp_zero(s, fns[k].body, xs[i - 1], xs[i], xs[i + 1]);
                if (!far && real0) { feat->cur = ktag[k]; dv_push(feat, xs[i]); pr_trace("zero", k, xs[i]); }
            }
            if (i + 1 >= got) break;
            double a = xs[i], b = xs[i + 1];
            double tol = 1e-12 * fmax(fabs(a), fabs(b)) + 1e-300;
            /* a definedness change next to a huge value is an overflow of
             * machine arithmetic (Exp[x] past 709), not a domain boundary */
            if (k == 0 && d[i] != d[i + 1]) {
                double dv = fabs(d[i] ? v[i] : v[i + 1]);
                if (dv > 1e250 || dv == 0) continue;     /* overflow / underflow */
            }
            if (k == 0 && d[i] != d[i + 1]) {
                /* undefined in machine arithmetic only: an intermediate
                 * overflowed (3^x 7^(1 - x) past x = -364, Log[E^x]) */
                /* (the sample past the undefined one is probed too: the
                 * undefined sample can be the boundary itself, x^x at 0) */
                /* a defined sample that is an isolated point of the domain
                 * (x^x at a negative integer) has nothing defined right
                 * beside it, unlike the defined side of a boundary or of a
                 * pole (Gamma at -99.5 beside the pole at -99) */
                double yb, xb = d[i] ? a + 1e-3 * (b - a) : b - 1e-3 * (b - a);
                if (!prfn_at(s, &fns[0], xb, &yb)) continue;
                int u = d[i] ? i + 1 : i, u2 = d[i] ? i + 2 : i - 1;
                double xu[2] = { xs[u], 0.0 }, xu2[2] = { u2 >= 0 && u2 < got ? xs[u2] : xs[u], 0.0 };
                if (!pr_hp_undefined(s, fns[0].body, xu) && !pr_hp_undefined(s, fns[0].body, xu2))
                    continue;
                double xu_end[2] = { 0, 0 };
                double xd = d[i] ? pr_bisect_domain2(s, &fns[0], a, b, tol, &xu_end[0])
                                 : pr_bisect_domain2(s, &fns[0], b, a, tol, &xu_end[0]);
                /* the bisection can stop at an overflow short of a real
                 * singularity (E^(1/x) toward 0+ overflows at 0.0014): the
                 * point past the end must be undefined at 40 digits too */
                double xu_far[2] = { xu_end[0] + 4 * (xu_end[0] - xd) + (d[i] ? tol : -tol), 0 };
                if (!pr_hp_undefined(s, fns[0].body, xu_end) && !pr_hp_undefined(s, fns[0].body, xu_far))
                    continue;
                feat->cur = PR_SRC_DOMAIN;
                dv_push(feat, xd);
                pr_trace("domain", 0, xd);
                continue;
            }
            if (!d[i] || !d[i + 1]) continue;
            /* far out on the log grid a derivative is dominated by overflow
             * and cancellation in its terms: only f is read there */
            if (k > 0 && !uniform && fmax(fabs(a), fabs(b)) > 100) continue;
            /* a derivative's sign change must survive 40 digits: rounding
             * noise in a cancelling derivative changes sign at random */
            if (v[i] != 0 && v[i + 1] != 0 && sgn(v[i]) != sgn(v[i + 1])
                && !(k > 0 && pr_flip_run(v, d, i, got))
                && (k == 0 || pr_hp_sign_change(s, fns[k].body, a, b)))
            {
                double xz = pr_bisect_sign(s, &fns[k], a, v[i], b, tol);
                /* a derivative's change across a pole (|f_k| beside xz
                 * undefined, or above the smaller bracket value; at a zero it
                 * is below both) is placed
                 * again at 40 digits: the machine form may cancel there */
                double yl, yr, hz = 1e-9 * fmax(1.0, fabs(xz));
                if (k > 0 && (!prfn_at(s, &fns[k], xz - hz, &yl) || !prfn_at(s, &fns[k], xz + hz, &yr)
                              || fmin(fabs(yl), fabs(yr)) > fmin(fabs(v[i]), fabs(v[i + 1]))))
                    xz = pr_hp_refine_sign(s, fns[k].body, a, b, xz);
                feat->cur = ktag[k];
                dv_push(feat, xz);
                pr_trace("sign", k, xz);
            }
            if (k == 0 && uniform && i >= 1 && i + 2 < got && d[i - 1] && d[i + 2]) {
                double dj = fabs(v[i + 1] - v[i]);
                double dl = fabs(v[i] - v[i - 1]), dr = fabs(v[i + 2] - v[i + 1]);
                double big = dl > dr ? dl : dr;
                double at;
                if (dj > 20 * big && dj > 1e-12 * (fabs(v[i]) + fabs(v[i + 1])) && dj > 1e-9 * vmax
                    && pr_bisect_jump(s, &fns[0], a, v[i], b, v[i + 1], tol, &at))
                { feat->cur = PR_SRC_NUMJUMP; dv_push(feat, at); pr_trace("jump", 0, at); }
            }
        }
    }
    free(val);
    free(def);
}

/* The numeric stage: a log grid +-10^t, t in [-4, 8], and uniform grids on
 * [-S, S], S = 1, 10, 100.  Sets *unbounded when features crowd the outer
 * decades. */
void pr_numeric_1d(PrScope* s, const PrFn* fns, const unsigned char* ktag, int nf, DVec* feat) {
    enum { NLOG = 241 };
    double* xs = malloc(sizeof(double) * (2 * NLOG + 1));
    int n = 0;
    for (int i = 0; i < NLOG; i++) {
        double t = pow(10.0, -4.0 + 0.05 * i);
        xs[n++] = -t;
        xs[n++] = t;
    }
    xs[n++] = 0.0;
    qsort(xs, (size_t)n, sizeof(double), dbl_cmp);
    pr_scan_1d(s, fns, ktag, nf, xs, n, false, feat);
    free(xs);
    static const double scales[3] = { 1.0, 10.0, 100.0 };
    double* u = malloc(sizeof(double) * PR_GRID);
    for (int k = 0; k < 3 && !pr_expired(s); k++) {
        for (int i = 0; i < PR_GRID; i++) u[i] = -scales[k] + 2 * scales[k] * i / (PR_GRID - 1);
        pr_scan_1d(s, fns, ktag, nf, u, PR_GRID, true, feat);
    }
    free(u);
}

/* ------------------------------------------------------------------ */
/* Window selection                                                    */
/* ------------------------------------------------------------------ */

/* Sort and drop exact / near duplicates. */
void pr_sort_unique(DVec* f) {
    if (f->n == 0) return;
    qsort(f->v, f->n, sizeof(double), dbl_cmp);
    size_t m = 1;
    for (size_t i = 1; i < f->n; i++) {
        double prev = f->v[m - 1];
        double tol = 1e-8 * fmax(1.0, fmax(fabs(prev), fabs(f->v[i])));
        if (f->v[i] - prev > tol) f->v[m++] = f->v[i];
    }
    f->n = m;
}

/* Numeric unboundedness: on one side, at least 24 features beyond |x| = 10
 * spread over two or more decades [10^d, 10^(d+1)), d >= 1, of three or more
 * features each (the poles of Gamma, the zeros of x Sin[x]). */
bool pr_crowded_outer_decades(const DVec* f) {
    for (int side = -1; side <= 1; side += 2) {
        int full = 0, far = 0;
        for (size_t i = 0; i < f->n; i++) if (side * f->v[i] >= 10) far++;
        if (far < 24) continue;
        for (int d = 1; d <= 8; d++) {
            int c = 0;
            double lo = pow(10.0, d), hi = pow(10.0, d + 1);
            for (size_t i = 0; i < f->n; i++) {
                double x = side * f->v[i];
                if (x >= lo && x < hi) c++;
            }
            if (c >= 3) full++;
        }
        if (full >= 2) return true;
        /* or a single decade, but crowded up to the end of the uniform
         * grids: the trivial zeros of Zeta at every negative even integer
         * (beyond -100 its values overflow and only sign changes remain) */
        int near = 0, outer = 0;
        for (size_t i = 0; i < f->n; i++) {
            double x = side * f->v[i];
            if (x >= 10 && x < 50) near++;
            else if (x >= 50 && x <= 100) outer++;
        }
        if (near >= 8 && outer >= 8) return true;
    }
    return false;
}

/* Distinct points among sorted features: a feature within 1e-4 max(1, |x|)
 * of the previous one is the same point found to another tolerance (a pole
 * located by Solve and by a derivative's sign change that lost its digits
 * beside it), and must not outvote a feature elsewhere when clusters are
 * weighed (issue #343).  cum[i] counts the new points in f[1 .. i], so
 * f[a .. b] holds cum[b] - cum[a] + 1 distinct points. */
static size_t* pr_distinct_prefix(const DVec* f) {
    size_t* cum = malloc(sizeof(size_t) * f->n);
    cum[0] = 0;
    for (size_t i = 1; i < f->n; i++)
        cum[i] = cum[i - 1] + (f->v[i] - f->v[i - 1] > 1e-4 * fmax(1.0, fabs(f->v[i])));
    return cum;
}

/* Choose a window from the features (sorted, unique).  False when there are
 * none.  `hull` (may be NULL) receives the feature hull the window pads. */
bool pr_select(DVec* f, bool unbounded, size_t need, double wave, double* lo, double* hi,
                      PrHull* hull) {
    if (hull) hull->bounded = hull->none = false;
    if (f->n == 0) return false;
    if (unbounded || pr_crowded_outer_decades(f)) {
        /* infinitely many features: the smallest symmetric [-S, S] on the
         * 1-2-5 ladder holding `need` of them (6 for a curve, 12 for a
         * surface, whose grid resolves more), at most 1e4 */
        static const double m125[3] = { 1, 2, 5 };
        double S = 0, maxin = 0;
        for (size_t i = 0; i < f->n; i++)
            if (fabs(f->v[i]) <= 1e4 && fabs(f->v[i]) > maxin) maxin = fabs(f->v[i]);
        for (int d = -6; d <= 4 && S == 0; d++)
            for (int j = 0; j < 3 && S == 0; j++) {
                double c = m125[j] * pow(10.0, d);
                if (c > 1e4) break;
                size_t cnt = 0;
                for (size_t i = 0; i < f->n; i++) if (fabs(f->v[i]) <= c) cnt++;
                if (cnt >= need) S = c;
            }
        if (S == 0) S = maxin > 0 ? maxin : PR_DEFAULT_HALF;
        /* at least two periods of the slowest wave, if there is one */
        if (wave > S) S = wave;
        *lo = -S;
        *hi = S;
        return true;
    }
    /* far outliers: drop a smaller cluster separated by a gap more than 20
     * times the width of the larger one */
    size_t a = 0, b = f->n - 1;
    double maxabs = fmax(fabs(f->v[0]), fabs(f->v[f->n - 1]));
    size_t* cum = pr_distinct_prefix(f);
    for (int round = 0; round < 32 && b > a; round++) {
        /* the widest gap whose split drops a side */
        double best = -1;
        size_t na = a, nb = b;
        for (size_t g = a; g < b; g++) {
            double gap = f->v[g + 1] - f->v[g];
            if (gap <= best) continue;
            size_t nl = cum[g] - cum[a] + 1, nr = cum[b] - cum[g + 1] + 1;
            double wl = f->v[g] - f->v[a], wr = f->v[b] - f->v[g + 1];
            double floorw = 1e-6 * maxabs;
            /* the kept side: more features; on a tie the one nearer the origin */
            bool keep_left = nl > nr
                || (nl == nr && fmin(fabs(f->v[a]), fabs(f->v[g])) <= fmin(fabs(f->v[g + 1]), fabs(f->v[b])));
            size_t nk = keep_left ? nl : nr, nd = keep_left ? nr : nl;
            double wk = keep_left ? wl : wr;
            /* drop the other side when it would squash the kept one: fewer
             * features, or as many but 1000 times the kept cluster's width away */
            if (gap > 20 * fmax(wk, floorw) && (nd < nk || (wk > 0 && gap > 1000 * wk))) {
                best = gap;
                if (keep_left) { na = a; nb = g; } else { na = g + 1; nb = b; }
            }
        }
        if (best < 0) break;
        a = na;
        b = nb;
    }
    free(cum);
    double x0 = f->v[a], x1 = f->v[b];
    /* the origin, when the features sit close beside it (within three hull
     * widths): the zero and inflection of Sum[x^k/k!, {k, 0, 5}] at -2.2 and
     * -1.6 are seen against the axis */
    if (x1 > x0 && (x0 > 0 || x1 < 0) && fmin(fabs(x0), fabs(x1)) <= 3 * (x1 - x0)) {
        if (x0 > 0) x0 = 0;
        else x1 = 0;
    }
    double W = x1 - x0, c = 0.5 * (x0 + x1);
    if (hull) { hull->a = x0; hull->b = x1; hull->bounded = true; hull->n = b - a + 1; }
    if (W <= 1e-9 * fmax(1.0, fabs(c))) {
        double h = fmax(PR_DEFAULT_HALF, fabs(c) / 10);
        *lo = c - h;
        *hi = c + h;
    } else {
        *lo = x0 - W / 2;
        *hi = x1 + W / 2;
    }
    return true;
}

/* ------------------------------------------------------------------ */
/* Safeguards (1-D)                                                    */
/* ------------------------------------------------------------------ */

/* Finite, ordered, capped, at least the minimum width. */
bool pr_sane(double* lo, double* hi) {
    if (!isfinite(*lo) || !isfinite(*hi) || !(*lo < *hi)) return false;
    if (fabs(*lo) > PR_MAG_CAP || fabs(*hi) > PR_MAG_CAP) return false;
    double c = 0.5 * (*lo + *hi);
    double minw = fmax(1e-10, 1e-6 * fabs(c));
    if (*hi - *lo < minw) { *lo = c - minw / 2; *hi = c + minw / 2; }
    return true;
}

/* Snap a trimmed end onto a nearby round value (0 for Log[x], Sqrt[x]). */
static double pr_snap(double x, double W) {
    if (fabs(x) < 1e-7 * W) return 0.0;
    double step = gfx_nice_step(W, 1000);
    double r = floor(x / step + 0.5) * step;
    return fabs(r - x) < 1e-6 * W ? r : x;
}

/* Apply the safeguards to [*lo, *hi] for f: domain trim (unless periodic),
 * defined fraction, nice rounding of untrimmed ends.  False when the window
 * cannot be made acceptable. */
bool pr_finalize_1d(PrScope* s, const PrFn* f, double* lo, double* hi, bool periodic) {
    if (!pr_sane(lo, hi)) return false;
    double xs[PR_GRID];
    unsigned char d[PR_GRID];
    /* past the budget (a slow body) the checks run on a coarser grid */
    const int G = pr_expired(s) ? 41 : PR_GRID;
    double W = *hi - *lo;
    int first = -1, last = -1;
    for (int i = 0; i < G; i++) {
        double y;
        xs[i] = *lo + W * i / (G - 1);
        d[i] = prfn_at(s, f, xs[i], &y);
        if (d[i]) { if (first < 0) first = i; last = i; }
    }
    if (first < 0) return false;
    bool tlo = false, thi = false;
    /* an end undefined only in machine arithmetic (E^(100 x) overflowing) is
     * not trimmed */
    if (first > 0 && !pr_hp_undefined(s, f->body, &xs[first - 1])
        && (first < 2 || !pr_hp_undefined(s, f->body, &xs[first - 2])))
        first = 0;
    if (last >= 0 && last < G - 1 && !pr_hp_undefined(s, f->body, &xs[last + 1])
        && (last + 2 >= G || !pr_hp_undefined(s, f->body, &xs[last + 2])))
        last = G - 1;
    if (!periodic && first > 0) {
        *lo = pr_snap(pr_bisect_domain(s, f, xs[first], xs[first - 1], 1e-10 * W), W);
        tlo = true;
    }
    if (!periodic && last < G - 1) {
        *hi = pr_snap(pr_bisect_domain(s, f, xs[last], xs[last + 1], 1e-10 * W), W);
        thi = true;
    }
    if (!pr_sane(lo, hi)) return false;
    if (tlo || thi) {
        W = *hi - *lo;
        for (int i = 0; i < G; i++) {
            double y;
            xs[i] = *lo + W * i / (G - 1);
            d[i] = prfn_at(s, f, xs[i], &y);
        }
    }
    int nd = 0;
    for (int i = 0; i < G; i++) nd += d[i];
    if (nd < PR_MIN_DEFINED * G) return false;
    if (!periodic) {
        double step = gfx_nice_step(*hi - *lo, 20);
        if (!tlo) *lo = floor(*lo / step + 1e-9) * step;
        if (!thi) *hi = ceil(*hi / step - 1e-9) * step;
    }
    return pr_sane(lo, hi);
}

/* The fallback chain: [-10, 10] domain-trimmed, else [-10, 10]. */
void pr_fallback_1d(PrScope* s, const PrFn* f, double* lo, double* hi) {
    *lo = -PR_DEFAULT_HALF;
    *hi = PR_DEFAULT_HALF;
    if (f && f->body && pr_finalize_1d(s, f, lo, hi, false)) return;
    *lo = -PR_DEFAULT_HALF;
    *hi = PR_DEFAULT_HALF;
}

/* ------------------------------------------------------------------ */
/* The 1-D estimator                                                   */
/* ------------------------------------------------------------------ */

/* The features of g in the scope's single variable (symbolic + numeric).
 * With a pool, the derivatives are kept in it (instead of freed) and the
 * per-source unboundedness recorded. */
static void pr_features_1d(PrScope* s, Expr* g, DVec* feat, bool* unbounded, double sym_until,
                           PrPool1* pool) {
    Expr* var = s->vars[0];
    /* the derivatives of Together[g] when that is no larger: a removable
     * singularity cancels ((x^2 - 1)/(x + 1) is x - 1, whose f'' is 0 and not
     * rounding noise), and fewer terms cancel in the samples */
    Expr* tg = pr_guarded(s, mk1(SYM_Together, expr_copy(g)), 0.05);
    if (tg && pr_leaf_count(tg, PR_MAX_LEAVES + 1) > pr_leaf_count(g, PR_MAX_LEAVES + 1)) {
        expr_free(tg);
        tg = NULL;
    }
    Expr* g1 = pr_derivative(s, tg ? tg : g, var);
    expr_free(tg);
    Expr* g2 = g1 ? pr_derivative(s, g1, var) : NULL;
    /* a derivative free of x (a line's g'' = 0) carries no feature, and
     * sampling it would read every sample as an exact zero */
    if (g2 && !mentions(g2, var)) { expr_free(g2); g2 = NULL; }
    if (g1 && !mentions(g1, var)) { expr_free(g1); g1 = NULL; expr_free(g2); g2 = NULL; }
    double t0 = pr_now();
    pr_symbolic_1d(s, g, g1, g2, var, sym_until, feat, unbounded, pool ? pool->unb : NULL);
    double t1 = pr_now();
    PrFn fns[3];
    prfn_init(&fns[0], s, g);
    prfn_init(&fns[1], s, g1);
    prfn_init(&fns[2], s, g2);
    /* a derivative that neither compiles nor evaluates quickly (Zeta' is
     * numerical differentiation at every sample) is not sampled: its features
     * are refinements, and it would spend the whole budget */
    for (int k = 1; k < 3; k++) {
        if (!fns[k].body || fns[k].ac) continue;
        double tk = pr_now(), y;
        for (int r = 0; r < 3; r++) prfn_at(s, &fns[k], 0.37 + 1.3 * r, &y);
        if (pr_now() - tk > 3 * 50e-6) prfn_free(&fns[k]);
    }
    unsigned char ktag[3] = { PR_SRC_F, PR_SRC_F1, PR_SRC_F2 };
    if (!fns[1].body && fns[2].body) {
        fns[1] = fns[2]; fns[2].body = NULL; fns[2].ac = NULL;
        ktag[1] = PR_SRC_F2;
    }
    pr_numeric_1d(s, fns, ktag, fns[2].body ? 3 : fns[1].body ? 2 : 1, feat);
    if (pr_debug())
        fprintf(stderr, "[plotrange] symbolic %.1f ms, numeric %.1f ms (compiled: %d%d%d), hp probes left %d\n",
                1e3 * (t1 - t0), 1e3 * (pr_now() - t1), fns[0].ac != NULL, fns[1].ac != NULL,
                fns[2].ac != NULL, pr_hp_budget);
    for (int k = 0; k < 3; k++) prfn_free(&fns[k]);
    if (pool) {
        pool->g1 = g1;
        pool->g2 = g2;
    } else {
        expr_free(g1);
        expr_free(g2);
    }
}

void pr_pool1_build(PrScope* s, Expr* g, PrPool1* pool, double sym_until) {
    memset(pool, 0, sizeof *pool);
    pool->g = g;
    pool->feat.track = true;
    PrFamilies* saved = s->fams;
    s->fams = &pool->fams;
    pr_features_1d(s, g, &pool->feat, &pool->unbounded, sym_until, pool);
    s->fams = saved;
}

void pr_pool1_free(PrPool1* pool) {
    expr_free(pool->g1);
    expr_free(pool->g2);
    dv_free(&pool->feat);
    for (int i = 0; i < pool->fams.n; i++) expr_free(pool->fams.e[i]);
    memset(pool, 0, sizeof *pool);
}

bool pr_pool1_collect(const PrPool1* pool, unsigned mask, DVec* out) {
    for (size_t i = 0; i < pool->feat.n; i++)
        if (mask & PR_SRC_BIT(pool->feat.t[i])) dv_push(out, pool->feat.v[i]);
    bool unb = false;
    for (int t = 0; t < PR_SRC_N; t++)
        if ((mask & PR_SRC_BIT(t)) && pool->unb[t]) unb = true;
    return unb;
}

/* ------------------------------------------------------------------ */
/* The scale of a curve beyond its features (growth, decay, limits)    */
/* ------------------------------------------------------------------ */

#define PR_LIMIT_BAND 0.02   /* a side ends where f is within 2% of its limit */

/* The limit of f at side * infinity, read off f at side * 10^k, k = 6, 8, 10,
 * 12: converged when the last step is under 5% of the whole drift (Log[x]
 * drifts by equal steps and has none; 1/Sqrt[x] has 0).  False when f is
 * undefined out there (overflow) or does not settle. */
bool pr_limit(PrScope* s, const PrFn* f, int side, double* L) {
    double v[4];
    for (int k = 0; k < 4; k++)
        if (!prfn_at(s, f, side * pow(10.0, 6 + 2 * k), &v[k])) return false;
    double drift = fabs(v[0] - v[3]), step = fabs(v[2] - v[3]);
    if (step > 0.05 * drift && step > 1e-12 * fabs(v[3])) return false;
    *L = v[3];
    return true;
}

/* f on [a, b] moves monotonically (within rounding) from f(a) toward f(b):
 * no feature lies in the extension being added. */
static bool pr_monotone(PrScope* s, const PrFn* f, double a, double b) {
    enum { M = 24 };
    double prev = 0, dir = 0, span = 0, y[M + 1];
    for (int i = 0; i <= M; i++) {
        if (!prfn_at(s, f, a + (b - a) * i / M, &y[i])) return false;
    }
    span = fabs(y[M] - y[0]);
    dir = y[M] >= y[0] ? 1 : -1;
    prev = y[0];
    for (int i = 1; i <= M; i++) {
        if (dir * (y[i] - prev) < -1e-9 * span) return false;
        prev = y[i];
    }
    return true;
}

/* Range of f over 101 samples of [lo, hi] (defined samples only). */
bool pr_range(PrScope* s, const PrFn* f, double lo, double hi, double* fmin, double* fmax) {
    *fmin = INFINITY;
    *fmax = -INFINITY;
    for (int i = 0; i <= 100; i++) {
        double y;
        if (!prfn_at(s, f, lo + (hi - lo) * i / 100, &y)) continue;
        if (y < *fmin) *fmin = y;
        if (y > *fmax) *fmax = y;
    }
    return *fmax >= *fmin;
}

/* Extend one end of [*lo, *hi] (side -1: lo, +1: hi) until f is within the
 * band of its finite limit L there, relative to the range of f over that
 * side's half of the window: cooling 20 + 70 E^(-0.05 t) gets its approach to 20, the half-life
 * 100 (1/2)^(t/5730) its decay instead of a straight line from 100.1 to 99.9.
 * `cap` bounds the new end's distance from the old (INFINITY: none). */
void pr_extend_to_limit(PrScope* s, const PrFn* f, int side, double L, double cap,
                               double* lo, double* hi) {
    double end = side > 0 ? *hi : *lo, fe;
    double ymin, ymax, mid = 0.5 * (*lo + *hi);
    /* the range over this side's half of the window: a blow-up on the other
     * side (E^(1/x) toward 0+) says nothing about the approach here */
    if (!prfn_at(s, f, end, &fe)
        || !pr_range(s, f, side > 0 ? mid : *lo, side > 0 ? *hi : mid, &ymin, &ymax)) return;
#define PR_NEAR(y) (fabs((y) - L) <= PR_LIMIT_BAND * (fmax_(y) - fmin_(y)))
#define fmax_(y) fmax(fmax(ymax, (y)), L)
#define fmin_(y) fmin(fmin(ymin, (y)), L)
    if (PR_NEAR(fe)) return;
    double D = *hi - *lo, inner = end, outer = end, fo = fe;
    bool found = false;
    for (int j = 0; j < 48 && !pr_expired(s); j++) {
        outer = end + side * D * ldexp(1.0, j);
        if (fabs(outer - end) > cap) {                      /* the cap: as far as allowed */
            outer = end + side * cap;
            if (!prfn_at(s, f, outer, &fo)) return;
            found = true;
            if (!PR_NEAR(fo)) inner = outer;                /* not reached even there */
            break;
        }
        if (fabs(outer) > PR_MAG_CAP) return;
        if (!prfn_at(s, f, outer, &fo)) return;            /* overflow, a domain end */
        if (PR_NEAR(fo)) { found = true; break; }
        inner = outer;
    }
    if (!found) return;
    for (int it = 0; it < 30; it++) {                       /* the nearest such end */
        double m = 0.5 * (inner + outer), fm;
        if (!prfn_at(s, f, m, &fm)) break;
        if (PR_NEAR(fm)) outer = m; else inner = m;
    }
#undef PR_NEAR
#undef fmax_
#undef fmin_
    if (fabs(outer - end) > cap) outer = end + side * cap;
    if (!pr_monotone(s, f, side > 0 ? end : outer, side > 0 ? outer : end)) return;
    if (side > 0) *hi = outer; else *lo = outer;
}

/* Is the hull end on `side` a domain end of f (undefined just outside, at
 * two distances, so not an isolated pole; defined just inside)? */
static bool pr_domain_end(PrScope* s, const PrFn* f, const PrHull* h, int side) {
    double e = side > 0 ? h->b : h->a, W = h->b - h->a, y;
    return !prfn_at(s, f, e + side * 1e-6 * W, &y) && !prfn_at(s, f, e + side * 1e-2 * W, &y)
        && prfn_at(s, f, e - side * 1e-6 * W, &y);
}

/* Extend the free end of the window of a curve on a half-line (the other
 * hull end is a domain end) that grows without limit there, until f has
 * moved, beyond the hull, by as much as it varies inside it (on 41 samples):
 * Log[x] gets more than its zero at 1, x^x reaches x = 1.
 * At most `cap` from the old end. */
static void pr_extend_growth(PrScope* s, const PrFn* f, const PrHull* h, int side, double cap,
                             double* lo, double* hi) {
    enum { Q = 41 };
    double ys[Q];
    int n = 0;
    for (int i = 0; i < Q; i++) {
        double y;
        if (prfn_at(s, f, h->a + (h->b - h->a) * i / (Q - 1), &y)) ys[n++] = y;
    }
    if (n < 10) return;
    qsort(ys, (size_t)n, sizeof(double), dbl_cmp);
    double Ry = ys[n - 1] - ys[0];
    double hb = side > 0 ? h->b : h->a, fb;
    double W = h->b - h->a;
    /* the curve's value at the hull end, from just inside if the end itself
     * is not defined (a domain end) */
    if (!prfn_at(s, f, hb, &fb) && !prfn_at(s, f, hb - side * 1e-6 * W, &fb)) return;
    if (!(Ry > 0) || fabs(fb) > 1e3 * (fabs(ys[0]) + fabs(ys[n - 1]) + Ry)) return;
    double end = side > 0 ? *hi : *lo, fe, fc;
    if (!prfn_at(s, f, end, &fe) || fabs(fe - fb) >= Ry) return;
    double outer = end + side * cap;
    if (fabs(outer) > PR_MAG_CAP || !prfn_at(s, f, outer, &fc)) return;
    if (fabs(fc - fb) > Ry) {
        double inner = end;
        for (int it = 0; it < 30; it++) {
            double m = 0.5 * (inner + outer), fm;
            if (!prfn_at(s, f, m, &fm)) break;
            if (fabs(fm - fb) >= Ry) outer = m; else inner = m;
        }
    }
    if (!pr_monotone(s, f, side > 0 ? end : outer, side > 0 ? outer : end)) return;
    if (side > 0) *hi = outer; else *lo = outer;
}

/* Widen the window [*lo, *hi] chosen from the feature hull `h` so that the
 * curve's scale beyond the features shows: toward a finite limit, until f is
 * within 2% of it; toward unbounded growth, until f has moved by as much as
 * across the hull.  A window padded from a hull of some width grows by at most
 * that width per side (x/(1 + x^2) keeps its extrema readable); a window from
 * a single feature or from none has no such scale and is extended freely. */
void pr_widen_1d(PrScope* s, const PrFn* f, const PrHull* h, double* lo, double* hi) {
    bool wide = h->bounded && h->b - h->a > 1e-9 * fmax(1.0, fabs(h->a) + fabs(h->b));
    /* Many features (Sin[1/x] accumulating at 0) are the picture themselves --
     * unless, at a window end, the curve is still farther from its finite limit
     * than the features' own amplitude: x Sin[1/x] ended at 0.65, mid-way up
     * its rise to 1, with oscillations of amplitude 0.22.  Then that side
     * widens toward the limit by at most half the window, so the approach
     * shows and the oscillation stays readable (+/-1.3); Sin[1/x], whose
     * tail is no larger than its oscillation, keeps its window. */
    if (h->bounded && h->n > 10) {
        double ymin, ymax;
        if (!pr_range(s, f, h->a, h->b, &ymin, &ymax)) return;
        double amp = 0.5 * (ymax - ymin), w2[2] = { *lo, *hi };
        for (int side = -1; side <= 1; side += 2) {
            double a = *lo, b = *hi, L, fe;
            double end = side > 0 ? b : a;
            if (!pr_limit(s, f, side, &L) || !prfn_at(s, f, end, &fe)) continue;
            if (!(fabs(fe - L) > amp)) continue;
            pr_extend_to_limit(s, f, side, L, 0.5 * (b - a), &a, &b);
            if (side < 0) w2[0] = a; else w2[1] = b;
        }
        *lo = w2[0];
        *hi = w2[1];
        return;
    }
    double w[2] = { *lo, *hi };     /* each side is judged on the window as chosen */
    for (int side = -1; side <= 1; side += 2) {
        double a = *lo, b = *hi, L;
        double cap = wide ? 0.5 * (b - a) : INFINITY;
        if (pr_limit(s, f, side, &L)) pr_extend_to_limit(s, f, side, L, cap, &a, &b);
        else if (wide && pr_domain_end(s, f, h, -side))   /* a half-line: one free side */
            pr_extend_growth(s, f, h, side, 2 * cap, &a, &b);
        if (side < 0) w[0] = a; else w[1] = b;
    }
    *lo = w[0];
    *hi = w[1];
}

/* Range (max - min) over n + 1 samples of [a, b] of f less its chord (the
 * oscillation, not a trend: x + Sin[x] oscillates by 2 in every band); NAN
 * unless every sample is defined. */
static double pr_band_range(PrScope* s, const PrFn* f, double a, double b, int n) {
    double lo = INFINITY, hi = -INFINITY, ya, yb;
    if (!prfn_at(s, f, a, &ya) || !prfn_at(s, f, b, &yb)) return NAN;
    for (int i = 0; i <= n; i++) {
        double y, t = (double)i / n;
        if (!prfn_at(s, f, a + (b - a) * t, &y)) return NAN;
        y -= ya + (yb - ya) * t;
        if (y < lo) lo = y;
        if (y > hi) hi = y;
    }
    return hi - lo;
}

/* A window [-S, S] chosen for infinitely many features is set by how densely
 * they lie, which says nothing about an envelope: Exp[-x^2] Sin[10 x] gets
 * S = 0.65 from its zeros while its amplitude lasts to 2.  Each side grows by
 * bands of width S (at most three) while the oscillation's range in the next
 * band is still at least 20% of the window's and decaying (by 20% a band, at
 * least, against the window's outer half: an oscillation that keeps its
 * amplitude, x + Sin[x], or grows,
 * E^-x Cos[5 x] to the left, is shown well enough by the window). */
static void pr_envelope_1d(PrScope* s, const PrFn* f, double* lo, double* hi) {
    double S = 0.5 * (*hi - *lo);
    double A = pr_band_range(s, f, *lo, *hi, 100);
    if (!(A > 0) || !isfinite(A)) return;
    double w[2] = { *lo, *hi };
    for (int side = -1; side <= 1; side += 2) {
        double end = side > 0 ? *hi : *lo;
        double prev = pr_band_range(s, f, side > 0 ? end - S : end, side > 0 ? end : end + S, 50);
        if (!isfinite(prev)) continue;
        for (int k = 0; k < 3 && !pr_expired(s); k++) {
            double next = end + side * S;
            double B = pr_band_range(s, f, side > 0 ? end : next, side > 0 ? next : end, 50);
            if (!(B >= 0.2 * A && B <= 0.8 * prev)) break;
            end = next;
            prev = B;
        }
        if (side < 0) w[0] = end; else w[1] = end;
    }
    *lo = w[0];
    *hi = w[1];
}

/* Keep only the features where f is real right beside the point: a
 * zero, an extremum, a pole (Gamma at -5) or a domain endpoint all have a
 * defined side; the "transitions" of a function real only at isolated points
 * (x^x at the negative integers, sampled on a coarse grid) do not. */
void pr_verify_features(PrScope* s, const PrFn* f, DVec* feat) {
    size_t m = 0;
    for (size_t i = 0; i < feat->n; i++) {
        double x = feat->v[i], y;
        double dx = 1e-7 * fmax(1e-6, fabs(x));
        if (prfn_at(s, f, x - dx, &y) || prfn_at(s, f, x + dx, &y))
            feat->v[m++] = x;
    }
    feat->n = m;
}

/* g is the evaluated body (borrowed). */
/* Is f a bounded transition: finite limits at both ends, and no larger on
 * the window [lo, hi] than ten times the scale of those limits?  Only for
 * such a curve are the bends of its picture properties of f (the knees of
 * Tanh, Erf, the logistic curve); the bend of an exponential, or of Sqrt[x]
 * at its end, is where the window happens to cut a growth, and following it
 * moves the window away from the curve. */
static bool pr_bounded_transition(PrScope* s, const PrFn* f, double lo, double hi) {
    double L0, L1, ymin, ymax;
    if (!pr_limit(s, f, -1, &L0) || !pr_limit(s, f, 1, &L1)) return false;
    if (!pr_range(s, f, lo, hi, &ymin, &ymax)) return false;
    double scale = fmax(fabs(L1 - L0), fmax(fabs(L0), fabs(L1)));
    return scale > 0 && fmax(fabs(ymin), fabs(ymax)) <= 10 * scale;
}

/* The window from the (sorted, verified) features: selection, then widening
 * to the curve's scale (a bounded hull or none) or along its envelope
 * (infinitely many features), then the safeguards and the fallback chain. */
/* An oblique asymptote is shown the way a curve plot shows the branch near
 * its asymptote (ContourPlot[x y == 1], design §14.3): each side of a window
 * chosen from a hull (or none) whose curve grows linearly toward a line
 * a x + b, a != 0, widens until the curve is within 5% of the window's
 * vertical extent of the line (Plot`EstimatePlotRange`AsymptoticBehavior,
 * plotrange_asymptotic.c).  A cheap machine test comes first: f/x at 10^6
 * and 10^8 must agree on a non-zero slope. */
static void pr_oblique_widen(PrScope* s, const PrFn* f, const Expr* g, double* lo, double* hi) {
    if (!g) return;
    double w[2] = { *lo, *hi }, W = *hi - *lo;
    for (int side = -1; side <= 1; side += 2) {
        double y6, y8;
        if (!prfn_at(s, f, side * 1e6, &y6) || !prfn_at(s, f, side * 1e8, &y8)) continue;
        double r6 = y6 / (side * 1e6), r8 = y8 / (side * 1e8);
        if (!(fabs(r8) > 1e-9) || !(fabs(r6 - r8) <= 1e-2 * fabs(r8))) continue;
        PrAsym a;
        pr_asymptotic(s, g, f, side, &a);
        if (a.kind == PA_LINEAR && a.has_line && a.a != 0) {
            double l2 = *lo, h2 = *hi;
            pr_extend_to_line(s, f, side, a.a, a.b, 4 * W, &l2, &h2);
            if (pr_debug()) fprintf(stderr, "[plotrange] oblique asymptote %g x + %g toward %d: {%g, %g}\n",
                                    a.a, a.b, side, l2, h2);
            if (side < 0) w[0] = l2; else w[1] = h2;
        }
        pr_asym_free(&a);
    }
    *lo = w[0];
    *hi = w[1];
}

static void pr_window_from_features(PrScope* s, const PrFn* f, const Expr* g, DVec* feat, bool unbounded,
                                    double wave, double* lo, double* hi, PrHull* hull) {
    bool ok = pr_select(feat, unbounded, 6, wave, lo, hi, hull);
    if (!ok && !unbounded) {
        /* no feature: the default window, widened to the curve's scale */
        *lo = -PR_DEFAULT_HALF;
        *hi = PR_DEFAULT_HALF;
        hull->a = hull->b = 0;
        hull->n = 0;
        hull->bounded = false;
        hull->none = ok = true;
    }
    if (ok && (hull->bounded || hull->none)) {
        pr_widen_1d(s, f, hull, lo, hi);
        pr_oblique_widen(s, f, g, lo, hi);
    } else if (ok) pr_envelope_1d(s, f, lo, hi);     /* infinitely many features */
    ok = ok && pr_finalize_1d(s, f, lo, hi, false);
    if (!ok) pr_fallback_1d(s, f, lo, hi);
}

/* The 1-D estimate of g (borrowed).  `given` (may be NULL) is a candidate
 * pool already built for g, read instead of building one. */
static void pr_estimate_1d_pool(PrScope* s, Expr* g, const PrPool1* given, double* lo, double* hi) {
    Expr* var = s->vars[0];
    pr_hp_budget = PR_HP_MAX_PROBES;
    PrFn f;
    prfn_init(&f, s, g);
    if (!mentions(g, var)) { pr_fallback_1d(s, &f, lo, hi); prfn_free(&f); return; }
    bool quasi;
    double P = pr_period_q(s, g, 0, &quasi);
    if (P > 0) {
        *lo = -P;
        *hi = P;
        if (pr_finalize_1d(s, &f, lo, hi, true)) { prfn_free(&f); return; }
    }
    /* the features: every feature routine's candidates, from one pool */
    PrPool1 own;
    if (!given) pr_pool1_build(s, g, &own, pr_now() + PR_BUDGET_SYM_1D * s->scale);
    DVec feat = DV_INIT;
    const PrPool1* pool = given ? given : &own;
    bool unbounded = pr_estimator_candidates_1d(pool, &feat);
    pr_sort_unique(&feat);
    pr_verify_features(s, &f, &feat);
    if (pr_debug()) {
        fprintf(stderr, "[plotrange] %zu features%s:", feat.n, unbounded ? " (unbounded)" : "");
        for (size_t i = 0; i < feat.n; i++) fprintf(stderr, " %.6g", feat.v[i]);
        fprintf(stderr, "\n");
    }
    PrHull hull;
    double wave = pr_wave_scale(s, g, 0);
    pr_window_from_features(s, &f, g, &feat, unbounded, wave, lo, hi, &hull);
    /* The curvature source (PR_SRC_CURV): the bends of a bounded transition
     * as drawn in that window, outside the feature hull, join the features
     * and the window is chosen again.  Tanh[10 x] gets its two bends at
     * +-0.29 instead of {-10, 10}. */
    if ((hull.bounded || hull.none) && pr_bounded_transition(s, &f, *lo, *hi)) {
        DVec pk = DV_INIT;
        pr_curvature_peaks_1d(s, pool, g, *lo, *hi, 3.0, &pk);
        size_t added = 0;
        for (size_t i = 0; i < pk.n; i++)
            if (hull.none || pk.v[i] < hull.a || pk.v[i] > hull.b) {
                dv_push(&feat, pk.v[i]);
                added++;
            }
        if (pr_debug()) {
            fprintf(stderr, "[plotrange] curvature peaks:");
            for (size_t i = 0; i < pk.n; i++) fprintf(stderr, " %.6g", pk.v[i]);
            fprintf(stderr, " (%zu added)\n", added);
        }
        free(pk.v);
        if (added) {
            pr_sort_unique(&feat);
            pr_window_from_features(s, &f, g, &feat, unbounded, wave, lo, hi, &hull);
        }
    }
    /* a damped or growing oscillation: the window follows its envelope */
    pr_damped_window(s, g, &f, lo, hi);
    if (!given) pr_pool1_free(&own);
    free(feat.v);
    prfn_free(&f);
}

static void pr_estimate_1d_body(PrScope* s, Expr* g, double* lo, double* hi) {
    pr_estimate_1d_pool(s, g, NULL, lo, hi);
}

void pr_window_1d(PrScope* s, Expr* g, const PrPool1* pool, double* lo, double* hi) {
    pr_estimate_1d_pool(s, g, pool, lo, hi);
}

void pr_scope_open(PrScope* s, Expr** vars, size_t nvar, double budget) {
    s->nvar = nvar;
    s->fams = NULL;
    s->scale = mth_tc_scale();
    if (!(s->scale > 0)) s->scale = 1;
    s->deadline = pr_now() + budget * s->scale;
    for (size_t i = 0; i < nvar; i++) {
        s->vars[i] = vars[i];
        s->tok[i] = iter_spec_shadow(vars[i]);
    }
}

void pr_scope_close(PrScope* s) {
    for (size_t i = s->nvar; i-- > 0;) iter_spec_restore(s->vars[i], s->tok[i]);
}

/* The window of the intersections of two curves g and h (borrowed): the
 * zeros of g - h, from Solve and from the numeric scan of the difference.
 * False when there are none, or infinitely many (two waves, whose own
 * windows already show their periods), or the difference is periodic. */
static bool pr_intersections_1d(PrScope* s, const Expr* g, const Expr* h, double* lo, double* hi) {
    Expr* var = s->vars[0];
    Expr* d = pr_difference_exact(s, g, h);
    bool ok = false;
    if (d && mentions(d, var) && pr_period(s, d, 0) == 0) {
        DVec feat = DV_INIT;
        bool unbounded = false;
        pr_hp_budget = PR_HP_MAX_PROBES;
        pr_solve_1d(s, d, var, &feat, &unbounded);
        PrFn fd;
        prfn_init(&fd, s, d);
        static const unsigned char ftag[1] = { PR_SRC_F };
        pr_numeric_1d(s, &fd, ftag, 1, &feat);
        pr_sort_unique(&feat);
        pr_verify_features(s, &fd, &feat);
        /* every crossing confirmed at 40 digits: a sign change of g - h that
         * vanishes there (same strict sign beside it, the value not small) is
         * rounding noise in the machine samples, not an intersection */
        size_t m = 0;
        for (size_t i = 0; i < feat.n; i++) {
            double x0 = feat.v[i], H = 1e-6 * fmax(1.0, fabs(x0));
            if (pr_hp_zero(s, d, x0 - H, x0, x0 + H)) feat.v[m++] = x0;
            else if (pr_debug()) fprintf(stderr, "[plotrange] intersection %g is rounding noise\n", x0);
        }
        feat.n = m;
        if (pr_debug()) {
            fprintf(stderr, "[plotrange] %zu intersections%s:", feat.n, unbounded ? " (unbounded)" : "");
            for (size_t i = 0; i < feat.n; i++) fprintf(stderr, " %.6g", feat.v[i]);
            fprintf(stderr, "\n");
        }
        ok = !unbounded && !pr_crowded_outer_decades(&feat)
            && pr_select(&feat, false, 6, 0, lo, hi, NULL) && pr_finalize_1d(s, &fd, lo, hi, false);
        prfn_free(&fd);
        free(feat.v);
    }
    expr_free(d);
    return ok;
}

#define PR_MAX_PAIRS 10    /* intersections are sought for at most this many pairs */

void plot_estimate_range_1d(Expr* body, Expr* var, double* lo, double* hi) {
    mth_msg_suppress_push();
    PrScope s;
    pr_scope_open(&s, &var, 1, PR_BUDGET_1D);
    Expr* g = pr_eval_body(&s, body);
    if (pr_interp_window(&s, g, 0, lo, hi)) {
        /* an interpolated function is shown on its domain */
    } else if (head_name(g) == SYM_List && g->data.function.arg_count > 0) {
        size_t n = g->data.function.arg_count;
        double per = PR_BUDGET_1D / (double)n;
        if (per < 0.3) per = 0.3;
        *lo = INFINITY;
        *hi = -INFINITY;
        for (size_t i = 0; i < n; i++) {
            double a, b;
            s.deadline = pr_now() + per * s.scale;
            pr_estimate_1d_body(&s, g->data.function.args[i], &a, &b);
            if (a < *lo) *lo = a;
            if (b > *hi) *hi = b;
        }
        /* where the curves meet is usually why they are plotted together */
        int pairs = 0;
        for (size_t i = 0; i < n && pairs < PR_MAX_PAIRS; i++)
            for (size_t j = i + 1; j < n && pairs < PR_MAX_PAIRS; j++, pairs++) {
                double a, b;
                s.deadline = pr_now() + 0.5 * per * s.scale;
                if (!pr_intersections_1d(&s, g->data.function.args[i], g->data.function.args[j], &a, &b))
                    continue;
                if (a < *lo) *lo = a;
                if (b > *hi) *hi = b;
            }
        if (!pr_sane(lo, hi)) { *lo = -PR_DEFAULT_HALF; *hi = PR_DEFAULT_HALF; }
    } else {
        pr_estimate_1d_body(&s, g, lo, hi);
    }
    expr_free(g);
    pr_scope_close(&s);
    mth_msg_suppress_pop();
}

/* ------------------------------------------------------------------ */
/* The 2-D estimator                                                   */
/* ------------------------------------------------------------------ */

/* Solve / NSolve a 2-D system (a List of expressions, each == 0), pushing the
 * solutions' coordinates (with fx->cur's tag).  NSolve, when Solve declines
 * and `nsolve_too`, runs on the box |x|, |y| < 100.  With `pool`, the
 * solutions are also recorded as points, and a Solve answer with a solution
 * family (C[k]) marks the tag unbounded. */
void pr_solve_2d(PrScope* s, Expr* eqs /* owned List of h */, DVec* fx, DVec* fy,
                        double secs, bool nsolve_too, CritPts* crit, PrPool2* pool) {
    size_t n = eqs->data.function.arg_count;
    bool ok = true;
    for (size_t i = 0; i < n; i++) if (!pr_solvable(eqs->data.function.args[i])) ok = false;
    if (!ok || pr_expired(s)) { expr_free(eqs); return; }
    Expr** es = malloc(sizeof(Expr*) * (n + 2));
    for (size_t i = 0; i < n; i++)
        es[i] = mk2(SYM_Equal, expr_copy(eqs->data.function.args[i]), expr_new_integer(0));
    Expr* sys = expr_new_function(expr_new_symbol(SYM_List), es, n);
    Expr* vl = mk2(SYM_List, expr_copy(s->vars[0]), expr_copy(s->vars[1]));
    DVec tx = DV_INIT, ty = DV_INIT;
    DVec* fv[PR_MAX_VARS] = { &tx, &ty, NULL };
    bool unb = false;
    Expr* r = pr_guarded(s, mk3(SYM_Solve, expr_copy(sys), expr_copy(vl), expr_new_symbol(SYM_Reals)), secs);
    bool got = r && pr_read_solutions(s, r, fv, &unb, false);
    if (got && pool && pr_has_C(r)) pool->unb_src[fx->cur] = true;
    expr_free(r);
    if (!got && nsolve_too && !pr_expired(s)) {
        for (size_t i = 0; i < n; i++)
            es[i] = mk2(SYM_Equal, expr_copy(eqs->data.function.args[i]), expr_new_integer(0));
        es[n] = mk3(SYM_Less, expr_new_integer(-100), expr_copy(s->vars[0]), expr_new_integer(100));
        es[n + 1] = mk3(SYM_Less, expr_new_integer(-100), expr_copy(s->vars[1]), expr_new_integer(100));
        Expr* sys2 = expr_new_function(expr_new_symbol(SYM_List), es, n + 2);
        r = pr_guarded(s, mk3(SYM_NSolve, sys2, expr_copy(vl), expr_new_symbol(SYM_Reals)), secs * 0.6);
        if (r) pr_read_solutions(s, r, fv, &unb, false);
        expr_free(r);
    }
    free(es);
    expr_free(sys);
    expr_free(vl);
    expr_free(eqs);
    /* a solution with both coordinates is a point; read_solutions pushes the
     * coordinates per variable, so pair them only when the counts agree */
    for (size_t i = 0; i < tx.n; i++) dv_push(fx, tx.v[i]);
    for (size_t i = 0; i < ty.n; i++) dv_push(fy, ty.v[i]);
    if (pool && tx.n == ty.n)
        for (size_t i = 0; i < tx.n; i++) pts_push(&pool->pts, tx.v[i], ty.v[i], fx->cur, 0.0);
    if (crit && tx.n == ty.n)
        for (size_t i = 0; i < tx.n && crit->n < 4; i++) {
            crit->x[crit->n] = tx.v[i];
            crit->y[crit->n] = ty.v[i];
            crit->n++;
        }
    free(tx.v);
    free(ty.v);
}

/* A 1-D section of g: g with the variable other = value, its features in the
 * variable vi pushed to feat; *unb is set when the section has infinitely many
 * (Sin[x^2 + y^2] along y = 0 is Sin[x^2]).  The symbolic stage always; with
 * `numeric`, the 1-D numeric stage too (sampled in the scope's first
 * variable, the section being renamed into it). */
static void pr_section(PrScope* s, const Expr* g, size_t vi, double value, DVec* feat, bool* unb,
                       bool numeric) {
    if (pr_expired(s)) return;
    Expr* other = s->vars[1 - vi];
    Expr* var = s->vars[vi];
    Expr* val = (value == 0) ? expr_new_integer(0) : expr_new_real(value);
    Expr* sec = pr_replace_body(s, expr_copy((Expr*)g), mk2(SYM_Rule, expr_copy(other), val));
    if (value == 0 && sec && !mentions(sec, var)) {
        /* the section through the origin is degenerate (Sin[x] E^(-y^2) is 0
         * along x = 0): one through other = 1 instead */
        expr_free(sec);
        sec = pr_replace_body(s, expr_copy((Expr*)g), mk2(SYM_Rule, expr_copy(other), expr_new_integer(1)));
    }
    if (sec && vi == 1)
        sec = pr_replace_body(s, sec, mk2(SYM_Rule, expr_copy(var), expr_copy(s->vars[0])));
    Expr* v0 = s->vars[0];
    if (sec && mentions(sec, v0)) {
        bool u = false;
        if (numeric) {
            DVec sf = DV_INIT;
            pr_features_1d(s, sec, &sf, &u, pr_now() + 0.25 * s->scale, NULL);
            pr_sort_unique(&sf);
            if (pr_crowded_outer_decades(&sf)) u = true;
            feat->cur = PR_SRC_SECTION;
            for (size_t i = 0; i < sf.n; i++) dv_push(feat, sf.v[i]);
            free(sf.v);
        } else {
            Expr* g1 = pr_derivative(s, sec, v0);
            Expr* g2 = g1 ? pr_derivative(s, g1, v0) : NULL;
            DVec sf = DV_INIT;      /* the section's own tags are not the surface's */
            pr_symbolic_1d(s, sec, g1, g2, v0, pr_now() + 0.25 * s->scale, &sf, &u, NULL);
            feat->cur = PR_SRC_SECTION;
            for (size_t i = 0; i < sf.n; i++) dv_push(feat, sf.v[i]);
            free(sf.v);
            expr_free(g1);
            expr_free(g2);
        }
        if (u) *unb = true;
    }
    expr_free(sec);
}

/* Feature classes of the 2-D grid scan, and the source tag of each. */
enum { GC_ZERO, GC_DOMAIN, GC_JUMP, GC_RIDGE_X, GC_RIDGE_Y, GC_CRIT, GC_N };
static const unsigned char gc_tag[GC_N] = {
    PR_SRC_F, PR_SRC_DOMAIN, PR_SRC_NUMJUMP, PR_SRC_RIDGE, PR_SRC_RIDGE, PR_SRC_CRIT
};

/* The hulls of the marked cells per class, with the other coordinate of each
 * extreme cell (the bounding points of the class, for the routines). */
typedef struct {
    double hx0[GC_N], hx1[GC_N], hy0[GC_N], hy1[GC_N];
    double px0[GC_N], px1[GC_N], py0[GC_N], py1[GC_N];   /* Y at hx0/hx1, X at hy0/hy1 */
    int cnt[GC_N];
    double cx[256], cy[256];                              /* critical cells */
    int ncrit;
} PrHulls;

static void pr_hull_mark(PrHulls* H, int c, double X, double Y) {
    H->cnt[c]++;
    if (X < H->hx0[c]) { H->hx0[c] = X; H->px0[c] = Y; }
    if (X > H->hx1[c]) { H->hx1[c] = X; H->px1[c] = Y; }
    if (Y < H->hy0[c]) { H->hy0[c] = Y; H->py0[c] = X; }
    if (Y > H->hy1[c]) { H->hy1[c] = Y; H->py1[c] = X; }
    if (c == GC_CRIT && H->ncrit < 256) { H->cx[H->ncrit] = X; H->cy[H->ncrit] = Y; H->ncrit++; }
}
#define MARK(c, X, Y) pr_hull_mark(&HU, (c), (X), (Y))

/* The 2-D grid scan on [-S, S]^2 (an (N x N) grid, spacing h).  Per feature
 * class (zero curve, domain boundary, jump, the ridges/valleys where f_x or f_y
 * changes sign, critical cells where both do), the hull of the marked cells.
 * A class contributes only when it is localized (stays clear of every edge
 * of the grid, so it is not an unbounded curve), and then its x-hull to fx
 * when that is resolved (reaches beyond 4 h, or this is the finest grid: near
 * the origin a finer grid places it better); likewise for y. */
static void pr_scan_2d(PrScope* s, const PrFn* f, const PrFn* fx_, const PrFn* fy_, double S,
                       bool finest, bool coarsest, DVec* fx, DVec* fy, DVec* tolx, DVec* toly,
                       PrPool2* pool) {
    enum { N = PR_GRID2 };
    double* v[3];
    unsigned char* d[3];
    const PrFn* fs[3] = { f, fx_, fy_ };
    for (int k = 0; k < 3; k++) { v[k] = malloc(sizeof(double) * N * N); d[k] = calloc(N * N, 1); }
    double h = 2 * S / (N - 1);
    bool done = true;
    for (int i = 0; i < N && done; i++) {
        if (pr_expired(s)) { done = false; break; }
        for (int j = 0; j < N; j++) {
            double xs[2] = { -S + h * i, -S + h * j };
            for (int k = 0; k < 3; k++)
                d[k][i * N + j] = fs[k]->body ? prfn_eval(s, fs[k], xs, &v[k][i * N + j]) : 0;
        }
    }
    if (done) {
        /* a jump must matter on the scale of the whole grid: an underflow to
         * an exact 0 is not one */
        double vmax = 0;
        for (int p = 0; p < N * N; p++) if (d[0][p] && fabs(v[0][p]) > vmax) vmax = fabs(v[0][p]);
        /* a partial derivative that is exactly 0 on part of the grid has
         * underflowed there (x Exp[-x^2 - y^2] beyond r = 27): its sign
         * changes then stop at the underflow, so its classes would look
         * bounded when they are not */
        bool deriv_ok = true;
        for (int k = 1; k < 3; k++) {
            int nz = 0, nd = 0;
            for (int p = 0; p < N * N; p++) if (d[k][p]) { nd++; if (v[k][p] == 0) nz++; }
            if (nd && nz * 20 > nd) deriv_ok = false;
        }
        PrHulls HU;
        double* hx0 = HU.hx0, *hx1 = HU.hx1, *hy0 = HU.hy0, *hy1 = HU.hy1;
        int* cnt = HU.cnt;
        HU.ncrit = 0;
        for (int c = 0; c < GC_N; c++) {
            hx0[c] = hy0[c] = INFINITY;
            hx1[c] = hy1[c] = -INFINITY;
            cnt[c] = 0;
        }
        for (int i = 0; i < N; i++)
            for (int j = 0; j < N; j++) {
                double X = -S + h * i, Y = -S + h * j;
                int p = i * N + j;
                if (d[0][p] && v[0][p] == 0) MARK(GC_ZERO, X, Y);
                for (int dir = 0; dir < 2; dir++) {
                    int i2 = i + (dir == 0), j2 = j + (dir == 1);
                    if (i2 >= N || j2 >= N) continue;
                    int q = i2 * N + j2;
                    double mx = X + 0.5 * h * (dir == 0), my = Y + 0.5 * h * (dir == 1);
                    if (d[0][p] != d[0][q]) {
                        double dv = fabs(d[0][p] ? v[0][p] : v[0][q]);
                        if (dv < 1e250 && dv > 0) MARK(GC_DOMAIN, mx, my);
                        continue;
                    }
                    if (!d[0][p]) continue;
                    if (sgn(v[0][p]) * sgn(v[0][q]) < 0) MARK(GC_ZERO, mx, my);
                    /* jump: the step dwarfs both neighbouring steps on its line */
                    int i0 = i - (dir == 0), j0 = j - (dir == 1);
                    int i3 = i2 + (dir == 0), j3 = j2 + (dir == 1);
                    if (i0 >= 0 && j0 >= 0 && i3 < N && j3 < N) {
                        int o = i0 * N + j0, r = i3 * N + j3;
                        if (d[0][o] && d[0][r]) {
                            double dj = fabs(v[0][q] - v[0][p]);
                            double big = fmax(fabs(v[0][p] - v[0][o]), fabs(v[0][r] - v[0][q]));
                            if (dj > 20 * big && dj > 1e-12 * (fabs(v[0][p]) + fabs(v[0][q]))
                                && dj > 1e-9 * vmax)
                                MARK(GC_JUMP, mx, my);
                        }
                    }
                    int k = dir == 0 ? 1 : 2;     /* f_x along x, f_y along y */
                    if (d[k][p] && d[k][q] && sgn(v[k][p]) * sgn(v[k][q]) < 0)
                        MARK(dir == 0 ? GC_RIDGE_X : GC_RIDGE_Y, mx, my);
                }
                /* a cell where both partials change sign: a critical candidate */
                if (i + 1 < N && j + 1 < N && d[1][p] && d[2][p]) {
                    int idx[4] = { p, (i + 1) * N + j, i * N + j + 1, (i + 1) * N + j + 1 };
                    bool sx = false, sy = false;
                    for (int u = 1; u < 4; u++) {
                        if (d[1][idx[u]] && sgn(v[1][idx[u]]) * sgn(v[1][p]) < 0) sx = true;
                        if (d[2][idx[u]] && sgn(v[2][idx[u]]) * sgn(v[2][p]) < 0) sy = true;
                    }
                    if (sx && sy) MARK(GC_CRIT, X + h / 2, Y + h / 2);
                }
            }
        double edge = S - 1.5 * h, res = 4 * h;
        if (pool) {
            /* for the routines: per class, its bounding points on the finest
             * grid that localizes it, or that it reaches the edge; and every
             * critical cell */
            for (int c = 0; c < GC_N; c++) {
                if (!(hx1[c] >= hx0[c])) continue;
                unsigned char t = gc_tag[c];
                bool chain = c == GC_CRIT || cnt[c] >= 0.5 * ((hx1[c] - hx0[c]) + (hy1[c] - hy0[c])) / h;
                bool inside = hx0[c] > -edge && hx1[c] < edge && hy0[c] > -edge && hy1[c] < edge;
                if (!chain) continue;
                if (!inside) { pool->unloc_src[t] = true; continue; }
                if (c == GC_CRIT || pool->loc_src[t]) { pool->loc_src[t] = true; continue; }
                pool->loc_src[t] = true;
                pts_push(&pool->pts, hx0[c], HU.px0[c], t, h);
                pts_push(&pool->pts, hx1[c], HU.px1[c], t, h);
                pts_push(&pool->pts, HU.py0[c], hy0[c], t, h);
                pts_push(&pool->pts, HU.py1[c], hy1[c], t, h);
            }
            for (int i = 0; i < HU.ncrit; i++) pts_push(&pool->pts, HU.cx[i], HU.cy[i], PR_SRC_CRIT, h);
        }
        for (int c = 0; c < GC_N; c++) {
            if (!(hx1[c] >= hx0[c])) continue;
            fx->cur = fy->cur = gc_tag[c];
            if (!deriv_ok && (c == GC_RIDGE_X || c == GC_RIDGE_Y || c == GC_CRIT)) continue;
            /* jumps and critical cells are fine-scale features; on the coarsest
             * grid (a step of 5) they are mostly aliasing */
            if (coarsest && (c == GC_JUMP || c == GC_CRIT)) continue;
            /* a curve marks a connected chain of cells, at least about half its
             * hull's perimeter; a few scattered marks over a wide hull are
             * aliasing (Sin[x y] at a step of 0.5) */
            if (c != GC_CRIT && cnt[c] < 0.5 * ((hx1[c] - hx0[c]) + (hy1[c] - hy0[c])) / h) continue;
            /* a class reaching any edge is an unbounded curve: its extent here
             * is the grid's, not the function's */
            if (!(hx0[c] > -edge && hx1[c] < edge && hy0[c] > -edge && hy1[c] < edge)) continue;
            /* a class within two grid steps is a point at this resolution
             * (the cells around the singular point of x^2/(x^2 + y^2)): its
             * centre, not a hull the size of the grid step */
            bool pt = hx1[c] - hx0[c] <= 2 * h && hy1[c] - hy0[c] <= 2 * h;
            if (finest || fmax(fabs(hx0[c]), fabs(hx1[c])) >= res) {
                if (pt) { dv_push(fx, 0.5 * (hx0[c] + hx1[c])); dv_push(tolx, h); }
                else { dv_push(fx, hx0[c]); dv_push(fx, hx1[c]); dv_push(tolx, h); dv_push(tolx, h); }
            }
            if (finest || fmax(fabs(hy0[c]), fabs(hy1[c])) >= res) {
                if (pt) { dv_push(fy, 0.5 * (hy0[c] + hy1[c])); dv_push(toly, h); }
                else { dv_push(fy, hy0[c]); dv_push(fy, hy1[c]); dv_push(toly, h); dv_push(toly, h); }
            }
        }
    }
    for (int k = 0; k < 3; k++) { free(v[k]); free(d[k]); }
}
#undef MARK

/* Bisect along a grid line from the defined point p to the undefined q
 * (2-D), returning the defined side. */
static void pr_bisect_domain_2d(PrScope* s, const PrFn* f, double p[2], const double q0[2]) {
    double q[2] = { q0[0], q0[1] };
    for (int it = 0; it < 50; it++) {
        double m[2] = { 0.5 * (p[0] + q[0]), 0.5 * (p[1] + q[1]) }, y;
        if (prfn_eval(s, f, m, &y)) { p[0] = m[0]; p[1] = m[1]; }
        else { q[0] = m[0]; q[1] = m[1]; }
    }
}

/* Defined samples of f on a 41 x 41 grid over r; returns the count and the
 * bounding box of the defined region: the extreme defined samples, pushed out
 * to the domain boundary by bisection toward their undefined neighbours. */
static int pr_defined_2d(PrScope* s, const PrFn* f, const double r[4], double box[4]) {
    enum { N = PR_GRID2 };
    unsigned char def[N][N];
    int nd = 0;
    double hx = (r[1] - r[0]) / (N - 1), hy = (r[3] - r[2]) / (N - 1);
    int ext[4] = { N, -1, N, -1 };     /* min i, max i, min j, max j */
    for (int i = 0; i < N; i++)
        for (int j = 0; j < N; j++) {
            double xs[2] = { r[0] + hx * i, r[2] + hy * j }, y;
            def[i][j] = prfn_eval(s, f, xs, &y);
            if (!def[i][j]) continue;
            nd++;
            if (i < ext[0]) ext[0] = i;
            if (i > ext[1]) ext[1] = i;
            if (j < ext[2]) ext[2] = j;
            if (j > ext[3]) ext[3] = j;
        }
    box[0] = ext[0] == 0 ? r[0] : r[0] + hx * ext[0];
    box[1] = ext[1] == N - 1 ? r[1] : r[0] + hx * ext[1];
    box[2] = ext[2] == 0 ? r[2] : r[2] + hy * ext[2];
    box[3] = ext[3] == N - 1 ? r[3] : r[2] + hy * ext[3];
    if (!nd) return 0;
    /* push each extreme side out to the boundary, from every defined sample
     * on that extreme line */
    for (int side = 0; side < 4; side++) {
        int axis = side / 2, dirn = (side % 2) ? 1 : -1;
        int line = ext[side];
        int nb = line + dirn;
        if (nb < 0 || nb >= N) continue;      /* already at the window's edge */
        for (int t = 0; t < N; t++) {
            int i = axis == 0 ? line : t, j = axis == 0 ? t : line;
            int i2 = axis == 0 ? nb : t, j2 = axis == 0 ? t : nb;
            if (!def[i][j] || def[i2][j2]) continue;
            double p[2] = { r[0] + hx * i, r[2] + hy * j };
            double q[2] = { r[0] + hx * i2, r[2] + hy * j2 };
            pr_bisect_domain_2d(s, f, p, q);
            if (dirn < 0 && p[axis] < box[side]) box[side] = p[axis];
            if (dirn > 0 && p[axis] > box[side]) box[side] = p[axis];
        }
    }
    return nd;
}

/* The 2-D safeguards: per-axis sanity, domain trim to the defined bounding
 * box (non-periodic axes), defined fraction, nice rounding. */
bool pr_finalize_2d(PrScope* s, const PrFn* f, double r[4], const bool periodic[2]) {
    if (!pr_sane(&r[0], &r[1]) || !pr_sane(&r[2], &r[3])) return false;
    double box[4];
    int nd = pr_defined_2d(s, f, r, box);
    if (nd == 0) return false;
    bool trimmed[2] = { false, false };
    for (int a = 0; a < 2; a++) {
        if (periodic[a]) continue;
        double W = r[2 * a + 1] - r[2 * a];
        if (box[2 * a] > r[2 * a]) { r[2 * a] = pr_snap(box[2 * a], W); trimmed[a] = true; }
        if (box[2 * a + 1] < r[2 * a + 1]) { r[2 * a + 1] = pr_snap(box[2 * a + 1], W); trimmed[a] = true; }
    }
    if (!pr_sane(&r[0], &r[1]) || !pr_sane(&r[2], &r[3])) return false;
    if (trimmed[0] || trimmed[1]) nd = pr_defined_2d(s, f, r, box);
    if (nd < PR_MIN_DEFINED * PR_GRID2 * PR_GRID2) return false;
    for (int a = 0; a < 2; a++) {
        if (periodic[a] || trimmed[a]) continue;
        double step = gfx_nice_step(r[2 * a + 1] - r[2 * a], 20);
        r[2 * a] = floor(r[2 * a] / step + 1e-9) * step;
        r[2 * a + 1] = ceil(r[2 * a + 1] / step - 1e-9) * step;
    }
    return pr_sane(&r[0], &r[1]) && pr_sane(&r[2], &r[3]);
}

static void pr_fallback_2d(PrScope* s, const PrFn* f, double r[4]) {
    static const bool np[2] = { false, false };
    r[0] = r[2] = -PR_DEFAULT_HALF;
    r[1] = r[3] = PR_DEFAULT_HALF;
    if (f && f->body && pr_finalize_2d(s, f, r, np)) return;
    r[0] = r[2] = -PR_DEFAULT_HALF;
    r[1] = r[3] = PR_DEFAULT_HALF;
}

/* Is f(x, y) = f(y, x) (checked at six scattered points)? */
bool pr_swap_symmetric(PrScope* s, const PrFn* f) {
    static const double pts[6][2] = { { 0.37, 1.13 }, { 1.71, -0.52 }, { 2.9, 3.3 },
                                      { 0.11, -2.4 }, { 4.7, 0.83 }, { -7.3, 5.1 } };
    int n = 0;
    for (int i = 0; i < 6; i++) {
        double p[2] = { pts[i][0], pts[i][1] }, q[2] = { pts[i][1], pts[i][0] }, u, v;
        bool du = prfn_eval(s, f, p, &u), dq = prfn_eval(s, f, q, &v);
        if (du != dq) return false;
        if (!du) continue;
        if (fabs(u - v) > 1e-9 * (fabs(u) + fabs(v)) + 1e-300) return false;
        n++;
    }
    return n >= 4;
}

/* Is f even or odd in vars[a] (checked at eight scattered points)? */
int pr_parity_kind(PrScope* s, const PrFn* f, int a) {
    static const double pts[8][2] = { { 0.37, 1.13 }, { 1.71, -0.52 }, { 2.9, 3.3 }, { 0.11, -2.4 },
                                      { 4.7, 0.83 }, { 0.62, 0.29 }, { 7.3, -5.1 }, { 1.05, 9.7 } };
    bool even = true, odd = true;
    int n = 0;
    for (int i = 0; i < 8 && (even || odd); i++) {
        double p[2] = { pts[i][0], pts[i][1] }, q[2] = { p[0], p[1] }, u, v;
        q[a] = -q[a];
        if (!prfn_eval(s, f, p, &u) || !prfn_eval(s, f, q, &v)) continue;
        double tol = 1e-9 * (fabs(u) + fabs(v)) + 1e-300;
        if (fabs(u - v) > tol) even = false;
        if (fabs(u + v) > tol) odd = false;
        n++;
    }
    if (n < 4) return 0;
    return even ? 1 : odd ? 2 : 0;
}

/* The candidates of g (a function of the scope's two variables): critical
 * points, bounding points of the curves h == 0, sections, grid classes --
 * everything the 2-D estimator selects from, tagged by source. */
void pr_pool2_build(PrScope* s, Expr* g, const PrFn* f, PrPool2* pool) {
    memset(pool, 0, sizeof *pool);
    pool->g = g;
    pool->feat[0].track = pool->feat[1].track = true;
    DVec* feat = pool->feat;
    bool* unb = pool->unb;
    Expr* gx = pr_derivative(s, g, s->vars[0]);
    Expr* gy = pr_derivative(s, g, s->vars[1]);
    double sym_until = pr_now() + 0.6 * PR_BUDGET_2D * s->scale;
    double saved = s->deadline;
    s->deadline = sym_until;

    double tst[5];
    tst[0] = pr_now();
    /* critical points: maxima, minima, saddles */
    CritPts crit;
    crit.n = 0;
    feat[0].cur = feat[1].cur = PR_SRC_CRIT;
    if (gx && gy)
        pr_solve_2d(s, mk2(SYM_List, expr_copy(gx), expr_copy(gy)), &feat[0], &feat[1], 0.04, true, &crit, pool);

    tst[1] = pr_now();
    /* curves h == 0: their bounding points */
    EqList L;
    L.n = 0;
    L.cur = PR_SRC_F;
    eq_add(&L, s, expr_copy(g));
    L.cur = PR_SRC_DEN;
    Expr* den = pr_eval(s, mk1(SYM_Denominator, mk1(SYM_Together, expr_copy(g))));
    if (den) eq_add(&L, s, den);
    bool floorlike = false;
    pr_collect_jumps(s, g, s->vars[0], &L, &floorlike);
    pr_collect_jumps(s, g, s->vars[1], &L, &floorlike);
    pr_collect_boundaries(s, g, &L);
    for (size_t i = 0; i < L.n && !pr_expired(s); i++) {
        for (size_t a = 0; a < 2; a++) {
            Expr* other = s->vars[1 - a];
            /* the extremes of vars[a] on the curve: h == 0 and dh/d(other) == 0 */
            Expr* dh = pr_eval(s, mk2(SYM_D, expr_copy(L.e[i]), expr_copy(other)));
            if (!dh) continue;
            feat[0].cur = feat[1].cur = L.t[i];
            pr_solve_2d(s, mk2(SYM_List, expr_copy(L.e[i]), dh), &feat[0], &feat[1], 0.02, false, NULL, pool);
        }
    }
    eq_free(&L);

    tst[2] = pr_now();
    /* sections through the origin (sampled too) and the critical points
     * (each distinct coordinate once) */
    feat[0].cur = feat[1].cur = PR_SRC_SECTION;
    size_t before = feat[0].n;
    pr_section(s, g, 0, 0.0, &feat[0], &unb[0], true);
    if (pr_swap_symmetric(s, f)) {
        /* f(x, y) = f(y, x) (a radial surface): the y-section is the x-section */
        for (size_t i = before; i < feat[0].n; i++) dv_push(&feat[1], feat[0].v[i]);
        if (unb[0]) unb[1] = true;
    } else {
        pr_section(s, g, 1, 0.0, &feat[1], &unb[1], true);
    }
    for (int i = 0; i < crit.n; i++) {
        bool seen_y = crit.y[i] == 0, seen_x = crit.x[i] == 0;
        for (int j = 0; j < i; j++) {
            if (crit.y[j] == crit.y[i]) seen_y = true;
            if (crit.x[j] == crit.x[i]) seen_x = true;
        }
        if (!seen_y) pr_section(s, g, 0, crit.y[i], &feat[0], &unb[0], false);
        if (!seen_x) pr_section(s, g, 1, crit.x[i], &feat[1], &unb[1], false);
    }
    s->deadline = saved;
    tst[3] = pr_now();

    /* the numeric grid scans */
    PrFn fgx, fgy;
    prfn_init(&fgx, s, gx);
    prfn_init(&fgy, s, gy);
    static const double scales[3] = { 1.0, 10.0, 100.0 };
    DVec gv[2] = { DV_INIT, DV_INIT }, gt[2] = { DV_INIT, DV_INIT };
    gv[0].track = gv[1].track = true;
    for (int k = 0; k < 3 && !pr_expired(s); k++)
        pr_scan_2d(s, f, &fgx, &fgy, scales[k], k == 0, k == 2, &gv[0], &gv[1], &gt[0], &gt[1], pool);
    /* a grid feature is placed to within its grid step: one that close to an
     * exact feature (Solve's critical point at the origin) is that feature */
    for (int a = 0; a < 2; a++) {
        size_t nexact = feat[a].n;
        for (size_t i = 0; i < gv[a].n && i < gt[a].n; i++) {
            bool near = false;
            for (size_t j = 0; j < nexact && !near; j++)
                if (fabs(feat[a].v[j] - gv[a].v[i]) <= gt[a].v[i]) near = true;
            if (!near) { feat[a].cur = gv[a].t[i]; dv_push(&feat[a], gv[a].v[i]); }
        }
        dv_free(&gv[a]);
        free(gt[a].v);
    }
    prfn_free(&fgx);
    prfn_free(&fgy);
    pool->gx = gx;
    pool->gy = gy;
    if (floorlike) {
        unb[0] = unb[1] = true;
        pool->unb_src[PR_SRC_STEP] = true;
    }
    tst[4] = pr_now();
    if (pr_debug())
        fprintf(stderr, "[plotrange] 2-D: critical %.1f ms, curves %.1f ms, sections %.1f ms, grids %.1f ms\n",
                1e3 * (tst[1] - tst[0]), 1e3 * (tst[2] - tst[1]), 1e3 * (tst[3] - tst[2]),
                1e3 * (tst[4] - tst[3]));
}

void pr_pool2_free(PrPool2* pool) {
    expr_free(pool->gx);
    expr_free(pool->gy);
    dv_free(&pool->feat[0]);
    dv_free(&pool->feat[1]);
    free(pool->pts.p);
    memset(pool, 0, sizeof *pool);
}

bool pr_pool2_collect(const PrPool2* pool, int axis, unsigned mask, DVec* out) {
    const DVec* f = &pool->feat[axis];
    for (size_t i = 0; i < f->n; i++)
        if (mask & PR_SRC_BIT(f->t[i])) dv_push(out, f->v[i]);
    return pool->unb[axis];
}

bool pr_pool2_unbounded(const PrPool2* pool, int tag) {
    return pool->unb_src[tag] || (pool->unloc_src[tag] && !pool->loc_src[tag]);
}

/* The 2-D estimate of g (borrowed); `given` (may be NULL) is a pool already
 * built for g. */
static void pr_estimate_2d_pool(PrScope* s, Expr* g, const PrPool2* given, double r[4]) {
    PrFn f;
    pr_hp_budget = PR_HP_MAX_PROBES;
    prfn_init(&f, s, g);
    if (!mentions(g, s->vars[0]) && !mentions(g, s->vars[1])) {
        pr_fallback_2d(s, &f, r);
        prfn_free(&f);
        return;
    }
    bool quasi[2];
    double P[2] = { pr_period_q(s, g, 0, &quasi[0]), pr_period_q(s, g, 1, &quasi[1]) };
    if (P[0] > 0 && P[1] > 0) {
        /* periodic (or quasi-periodic) in both: two periods each, nothing to search */
        static const bool both[2] = { true, true };
        r[0] = -P[0]; r[1] = P[0]; r[2] = -P[1]; r[3] = P[1];
        if (pr_finalize_2d(s, &f, r, both)) { prfn_free(&f); return; }
    }
    PrPool2 own;
    if (!given) pr_pool2_build(s, g, &f, &own);
    const PrPool2* pool = given ? given : &own;
    DVec feat[2] = { DV_INIT, DV_INIT };
    bool unb[2];
    for (int a = 0; a < 2; a++) unb[a] = pr_estimator_candidates_2d(pool, a, &feat[a]);
    if (!given) pr_pool2_free(&own);

    if (pr_debug())
        for (int a = 0; a < 2; a++) {
            fprintf(stderr, "[plotrange] axis %d: %zu features:", a, feat[a].n);
            for (size_t i = 0; i < feat[a].n; i++) fprintf(stderr, " %.6g", feat[a].v[i]);
            fprintf(stderr, "\n");
        }
    /* per-axis selection */
    double w[4];
    bool have[2], periodic[2], single[2] = { false, false };
    for (int a = 0; a < 2; a++) {
        periodic[a] = P[a] > 0;
        if (periodic[a]) { w[2 * a] = -P[a]; w[2 * a + 1] = P[a]; have[a] = true; continue; }
        pr_sort_unique(&feat[a]);
        PrHull hl;
        have[a] = pr_select(&feat[a], unb[a], 12, pr_wave_scale(s, g, (size_t)a), &w[2 * a], &w[2 * a + 1], &hl);
        single[a] = have[a] && hl.bounded && hl.b - hl.a <= 1e-9 * fmax(1.0, fabs(hl.a) + fabs(hl.b));
    }
    /* a single feature has no scale of its own (1-D gives it +-10); on a
     * surface the other axis's scale, if it has one, is the better guess:
     * the monkey saddle x^3 - 3 x y^2 is seen on a square.  (Not a period:
     * Sin[100 x] + y^2 is a valley along y at any scale.) */
    for (int a = 0; a < 2; a++)
        if (single[a] && have[1 - a] && !single[1 - a] && !periodic[1 - a]) {
            double half = 0.5 * (w[2 * (1 - a) + 1] - w[2 * (1 - a)]);
            double c = 0.5 * (w[2 * a] + w[2 * a + 1]);
            w[2 * a] = c - half;
            w[2 * a + 1] = c + half;
        }
    /* an axis with no localized feature takes the other's width, centred at 0 */
    for (int a = 0; a < 2; a++)
        if (!have[a] && have[1 - a]) {
            double half = 0.5 * (w[2 * (1 - a) + 1] - w[2 * (1 - a)]);
            w[2 * a] = -half;
            w[2 * a + 1] = half;
            have[a] = true;
        }
    /* an axis in which f is even or odd gets a window symmetric about 0 */
    for (int a = 0; a < 2; a++)
        if (have[a] && !periodic[a] && pr_parity_kind(s, &f, a) != 0) {
            double m = fmax(fabs(w[2 * a]), fabs(w[2 * a + 1]));
            w[2 * a] = -m;
            w[2 * a + 1] = m;
        }
    free(feat[0].v);
    free(feat[1].v);
    bool ok = have[0] && have[1];
    if (ok) {
        memcpy(r, w, sizeof w);
        ok = pr_finalize_2d(s, &f, r, periodic);
    }
    if (!ok) pr_fallback_2d(s, &f, r);
    prfn_free(&f);
}

static void pr_estimate_2d_body(PrScope* s, Expr* g, double r[4]) {
    pr_estimate_2d_pool(s, g, NULL, r);
}

void pr_window_2d(PrScope* s, Expr* g, const PrPool2* pool, double r[4]) {
    pr_estimate_2d_pool(s, g, pool, r);
}

void plot_estimate_range_2d(Expr* body, Expr* xv, Expr* yv, double r[4]) {
    mth_msg_suppress_push();
    PrScope s;
    Expr* vars[2] = { xv, yv };
    pr_scope_open(&s, vars, 2, PR_BUDGET_2D);
    Expr* g = pr_eval_body(&s, body);
    double dom[4];
    bool has_dom[2] = { pr_interp_window(&s, g, 0, &dom[0], &dom[1]), pr_interp_window(&s, g, 1, &dom[2], &dom[3]) };
    if (has_dom[0] && has_dom[1]) {
        /* an interpolated surface is shown on its domain rectangle */
        for (int a = 0; a < 4; a++) r[a] = dom[a];
    } else if (head_name(g) == SYM_List && g->data.function.arg_count > 0) {
        size_t n = g->data.function.arg_count;
        double per = PR_BUDGET_2D / (double)n;
        if (per < 0.5) per = 0.5;
        r[0] = r[2] = INFINITY;
        r[1] = r[3] = -INFINITY;
        for (size_t i = 0; i < n; i++) {
            double q[4];
            s.deadline = pr_now() + per * s.scale;
            pr_estimate_2d_body(&s, g->data.function.args[i], q);
            for (int a = 0; a < 2; a++) {
                if (q[2 * a] < r[2 * a]) r[2 * a] = q[2 * a];
                if (q[2 * a + 1] > r[2 * a + 1]) r[2 * a + 1] = q[2 * a + 1];
            }
        }
        for (int a = 0; a < 2; a++)
            if (!pr_sane(&r[2 * a], &r[2 * a + 1])) { r[2 * a] = -PR_DEFAULT_HALF; r[2 * a + 1] = PR_DEFAULT_HALF; }
    } else {
        pr_estimate_2d_body(&s, g, r);
    }
    /* one axis interpolated, the other not: that axis is its domain */
    for (int a = 0; a < 2; a++)
        if (has_dom[a] && !(has_dom[0] && has_dom[1])) { r[2 * a] = dom[2 * a]; r[2 * a + 1] = dom[2 * a + 1]; }
    expr_free(g);
    pr_scope_close(&s);
    mth_msg_suppress_pop();
}

/* ------------------------------------------------------------------ */
/* Free variables, builtins, the Plot / Plot3D rewrite                 */
/* ------------------------------------------------------------------ */

/* Bound names (iterator variables, scoping locals) in force during the walk. */
typedef struct { const char* name[32]; size_t n; } PrBound;

static bool pr_is_bound(const PrBound* b, const char* name) {
    for (size_t i = 0; i < b->n; i++) if (b->name[i] == name) return true;
    return false;
}

/* The variable an iterator spec binds: `v` or `{v, ...}`. */
static const char* pr_iter_var(const Expr* spec) {
    if (spec->type == EXPR_SYMBOL) return spec->data.symbol.name;
    if (head_name(spec) == SYM_List && spec->data.function.arg_count >= 1
        && spec->data.function.args[0]->type == EXPR_SYMBOL)
        return spec->data.function.args[0]->data.symbol.name;
    return NULL;
}

static void pr_collect_free_b(const Expr* e, Expr** out, size_t* n, size_t cap, PrBound* b);

/* Heads whose 2nd.. arguments are iterator specs binding a variable in the
 * first (Sum, NIntegrate, Table, ...): the iterator variable is not free; the
 * bounds of the iterators are read as usual. */
static bool pr_iterator_head(const char* hn) {
    return hn == SYM_Sum || hn == SYM_Product || hn == SYM_NSum || hn == SYM_NProduct
        || hn == SYM_Integrate || hn == SYM_NIntegrate || hn == SYM_Table || hn == SYM_Do;
}

static void pr_collect_free_b(const Expr* e, Expr** out, size_t* n, size_t cap, PrBound* b) {
    if (!e) return;
    if (e->type == EXPR_SYMBOL) {
        if (pr_is_bound(b, e->data.symbol.name)) return;
        SymbolDef* d = symtab_lookup(e->data.symbol.name);
        if (d && (d->attributes & (ATTR_PROTECTED | ATTR_CONSTANT))) return;
        for (size_t i = 0; i < *n; i++) if (out[i]->data.symbol.name == e->data.symbol.name) return;
        if (*n < cap) out[(*n)++] = (Expr*)e;
        else (*n)++;
        return;
    }
    if (e->type != EXPR_FUNCTION) return;
    if (e->data.function.head->type == EXPR_FUNCTION) pr_collect_free_b(e->data.function.head, out, n, cap, b);
    const char* hn = head_name(e);
    size_t argc = e->data.function.arg_count;
    Expr* const* a = e->data.function.args;
    size_t saved = b->n;
    if (pr_iterator_head(hn) && argc >= 2) {
        /* the iterator bounds are read outside the scope of their variables */
        for (size_t i = 1; i < argc; i++) {
            const Expr* sp = a[i];
            if (head_name(sp) == SYM_List)
                for (size_t j = 1; j < sp->data.function.arg_count; j++)
                    pr_collect_free_b(sp->data.function.args[j], out, n, cap, b);
            else if (sp->type != EXPR_SYMBOL && !is_rule_arg((Expr*)sp))
                pr_collect_free_b(sp, out, n, cap, b);
        }
        for (size_t i = 1; i < argc; i++) {
            const char* v = pr_iter_var(a[i]);
            if (v && b->n < 32) b->name[b->n++] = v;
        }
        pr_collect_free_b(a[0], out, n, cap, b);
        b->n = saved;
        return;
    }
    if ((hn == SYM_Module || hn == SYM_Block || hn == SYM_With || hn == SYM_Function) && argc >= 2) {
        /* scoping locals: Module[{a, b = 1}, ...], Function[{x}, ...], Function[x, ...] */
        const Expr* loc = a[0];
        size_t nl = head_name(loc) == SYM_List ? loc->data.function.arg_count : 1;
        for (size_t i = 0; i < nl; i++) {
            const Expr* l = head_name(loc) == SYM_List ? loc->data.function.args[i] : loc;
            if (head_name(l) == SYM_Set || head_name(l) == SYM_SetDelayed) {
                if (l->data.function.arg_count == 2) pr_collect_free_b(l->data.function.args[1], out, n, cap, b);
                l = l->data.function.args[0];
            }
            if (l->type == EXPR_SYMBOL && b->n < 32) b->name[b->n++] = l->data.symbol.name;
        }
        for (size_t i = 1; i < argc; i++) pr_collect_free_b(a[i], out, n, cap, b);
        b->n = saved;
        return;
    }
    for (size_t i = 0; i < argc; i++) pr_collect_free_b(a[i], out, n, cap, b);
}

/* Collect the free variables of e: symbols outside head position that are not
 * Protected (Pi, E, every System symbol are), nor bound by an iterator or a
 * scoping construct inside e.  Unique. */
static void pr_collect_free(const Expr* e, Expr** out, size_t* n, size_t cap) {
    PrBound b;
    b.n = 0;
    pr_collect_free_b(e, out, n, cap, &b);
}

/* Sort tmp[0 .. m) canonically and copy the first `cap` to out. */
static void pr_vars_out(Expr** tmp, size_t m, Expr** out, size_t cap) {
    for (size_t i = 1; i < m; i++)
        for (size_t j = i; j > 0 && expr_compare(tmp[j - 1], tmp[j]) > 0; j--) {
            Expr* t = tmp[j]; tmp[j] = tmp[j - 1]; tmp[j - 1] = t;
        }
    for (size_t i = 0; i < m && i < cap; i++) out[i] = expr_copy(tmp[i]);
}

/* The free variables of the held body: copies of the symbols in
 * out[0 .. min(count, cap)); returns the count.  Read from the body evaluated
 * once (quietly), so that g = Sin[w]; Plot[g] finds w; when that does not
 * give `want` variables, from the held body instead, so that x = 3; Plot[x^2]
 * plots in x, as Plot[x^2, {x, -1, 1}] does (the iterator shadows x). */
size_t pr_free_vars(Expr* body, Expr** out, size_t cap, size_t want) {
    mth_msg_suppress_push();
    Expr* g = evaluate(body);
    mth_msg_suppress_pop();
    Expr* tmp[8];
    size_t n = 0;
    pr_collect_free(g, tmp, &n, 8);
    if (n != want) {
        Expr* held[8];
        size_t nh = 0;
        pr_collect_free(body, held, &nh, 8);
        if (nh == want) {
            pr_vars_out(held, nh, out, cap);
            expr_free(g);
            return nh;
        }
    }
    pr_vars_out(tmp, n < 8 ? n : 8, out, cap);
    expr_free(g);
    return n;
}

void pr_novar(const char* head, Expr* body, size_t want, size_t got) {
    char* bs = expr_to_string(body);
    mth_message(head, "novar",
                "%s has %zu free variable%s; %zu %s needed to choose the plot range automatically.",
                bs ? bs : "?", got, got == 1 ? "" : "s", want, want == 1 ? "is" : "are");
    free(bs);
}

static Expr* pr_range_list(double lo, double hi) {
    return mk2(SYM_List, expr_new_real(lo), expr_new_real(hi));
}

/* Resolve the variables of an EstimatePlotRange call: given explicitly in
 * args[1 .. nvars], or the free variables of the body.  Fills vars (owned
 * copies); false (with a message) when they cannot be determined. */
bool pr_call_vars(const char* head, Expr* res, size_t nvars, Expr** vars) {
    size_t argc = res->data.function.arg_count;
    Expr* body = res->data.function.args[0];
    if (argc == 1 + nvars) {
        for (size_t i = 0; i < nvars; i++) {
            Expr* v = res->data.function.args[1 + i];
            if (v->type != EXPR_SYMBOL) {
                char* vs = expr_to_string(v);
                mth_message(head, "ivar", "%s is not a valid variable.", vs ? vs : "?");
                free(vs);
                for (size_t j = 0; j < i; j++) expr_free(vars[j]);
                return false;
            }
            vars[i] = expr_copy(v);
        }
        for (size_t i = 0; i < nvars; i++)
            for (size_t j = i + 1; j < nvars; j++)
                if (vars[i]->data.symbol.name == vars[j]->data.symbol.name) {
                    mth_message(head, "ivar", "The %s variables must be distinct.",
                                nvars == 2 ? "two" : "three");
                    for (size_t k = 0; k < nvars; k++) expr_free(vars[k]);
                    return false;
                }
        return true;
    }
    if (argc != 1) return false;
    Expr* got[PR_MAX_VARS] = { NULL, NULL, NULL };
    size_t n = pr_free_vars(body, got, PR_MAX_VARS, nvars);
    if (n != nvars) {
        for (size_t i = 0; i < PR_MAX_VARS; i++) expr_free(got[i]);
        pr_novar(head, body, nvars, n);
        return false;
    }
    for (size_t i = 0; i < nvars; i++) vars[i] = got[i];
    return true;
}

Expr* builtin_plot_estimate_range(Expr* res) {
    size_t argc = res->data.function.arg_count;
    if (argc < 1 || argc > 2) return NULL;
    Expr* var;
    if (!pr_call_vars("Plot`EstimatePlotRange", res, 1, &var)) return NULL;
    double lo, hi;
    plot_estimate_range_1d(res->data.function.args[0], var, &lo, &hi);
    expr_free(var);
    return pr_range_list(lo, hi);
}

Expr* builtin_plot3d_estimate_range(Expr* res) {
    size_t argc = res->data.function.arg_count;
    if (argc != 1 && argc != 3) return NULL;
    Expr* vars[2];
    if (!pr_call_vars("Plot3D`EstimatePlotRange", res, 2, vars)) return NULL;
    double r[4];
    plot_estimate_range_2d(res->data.function.args[0], vars[0], vars[1], r);
    expr_free(vars[0]);
    expr_free(vars[1]);
    return mk2(SYM_List, pr_range_list(r[0], r[1]), pr_range_list(r[2], r[3]));
}

/* An option argument: a Rule / RuleDelayed, or a List of them. */
static bool pr_is_option(Expr* e) {
    if (is_rule_arg(e)) return true;
    if (head_name(e) != SYM_List || e->data.function.arg_count == 0) return false;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (!is_rule_arg(e->data.function.args[i])) return false;
    return true;
}

/* The number of variables a kind's iterator-less call names explicitly in
 * res (args[1 ..]), or 0 when the variables are left out; ParametricPlot
 * takes one (a curve) or two (a region).  -1: not the explicit form. */
static int pr_explicit_vars(const Expr* res, PrPlotKind kind) {
    size_t argc = res->data.function.arg_count;
    Expr* const* a = res->data.function.args;
    if (argc < 2 || a[1]->type != EXPR_SYMBOL) return -1;
    switch (kind) {
    case PR_KIND_PLOT:
    case PR_KIND_POLAR:
    case PR_KIND_DISCRETE:
    case PR_KIND_REVOLUTION:
    case PR_KIND_COMPLEX:
        return 1;
    case PR_KIND_PARAMETRIC:
    case PR_KIND_SPHERICAL:
    case PR_KIND_PARAMETRIC3D:
        return (argc >= 3 && a[2]->type == EXPR_SYMBOL) ? 2 : 1;
    case PR_KIND_CONTOUR3D:
    case PR_KIND_REGION3D:
        return (argc >= 4 && a[2]->type == EXPR_SYMBOL && a[3]->type == EXPR_SYMBOL) ? 3 : -1;
    default:
        return (argc >= 3 && a[2]->type == EXPR_SYMBOL) ? 2 : -1;
    }
}

bool plot_auto_range_form(const Expr* res, PrPlotKind kind) {
    size_t argc = res->data.function.arg_count;
    if (argc == 1) return true;
    if (argc >= 2 && pr_is_option(res->data.function.args[1])) return true;
    return pr_explicit_vars(res, kind) > 0;
}

/* A ParametricPlot body of two free variables is a region; of one, a curve. */
static size_t pr_kind_nvars(PrPlotKind kind) {
    if (kind == PR_KIND_CONTOUR3D || kind == PR_KIND_REGION3D) return 3;
    return (kind == PR_KIND_PLOT || kind == PR_KIND_POLAR || kind == PR_KIND_PARAMETRIC
            || kind == PR_KIND_PARAMETRIC3D || kind == PR_KIND_DISCRETE
            || kind == PR_KIND_REVOLUTION || kind == PR_KIND_COMPLEX) ? 1 : 2;
}

Expr* plot_auto_range_rewrite_kind(const Expr* res, PrPlotKind kind, const char* head) {
    size_t argc = res->data.function.arg_count;
    if (argc < 1) return NULL;
    Expr* body = res->data.function.args[0];
    Expr* vars[PR_MAX_VARS] = { NULL, NULL, NULL };
    size_t opt_from, nvars = pr_kind_nvars(kind);
    /* explicit variables: Plot[f, x, opts...] / Plot3D[f, x, y, opts...] */
    int ex = pr_explicit_vars(res, kind);
    if (ex > 0) {
        nvars = (size_t)ex;
        for (size_t i = 0; i < nvars; i++) vars[i] = expr_copy(res->data.function.args[1 + i]);
        opt_from = 1 + nvars;
        /* SphericalPlot3D[r, theta]: an azimuth r does not mention */
        if (kind == PR_KIND_SPHERICAL && nvars == 1) {
            vars[1] = expr_new_symbol(intern_symbol("Plot`Private`phi"));
            nvars = 2;
        }
        bool distinct = true;
        for (size_t i = 0; i < nvars; i++)
            for (size_t j = i + 1; j < nvars; j++)
                if (vars[i]->data.symbol.name == vars[j]->data.symbol.name) distinct = false;
        if (!distinct) {
            for (size_t i = 0; i < nvars; i++) expr_free(vars[i]);
            return NULL;
        }
    } else {
        /* no iterator at all: Plot[f] / Plot[f, opts...] */
        if (argc >= 2 && !pr_is_option(res->data.function.args[1])) return NULL;
        Expr* got[PR_MAX_VARS] = { NULL, NULL, NULL };
        size_t n = pr_free_vars(body, got, PR_MAX_VARS, nvars);
        /* ParametricPlot[{x(u, v), y(u, v)}] is a region (ParametricPlot3D:
         * a surface) */
        if ((kind == PR_KIND_PARAMETRIC || kind == PR_KIND_PARAMETRIC3D) && n == 2) nvars = 2;
        /* PolarPlot[2]: a constant radius is a circle, drawn in one turn of
         * an angle it does not mention (issue #353; was PolarPlot::novar) */
        if (kind == PR_KIND_POLAR && n == 0) {
            got[0] = expr_new_symbol(intern_symbol("Plot`Private`theta"));
            n = 1;
        }
        /* SphericalPlot3D[r(theta)] is axially symmetric and SphericalPlot3D[1]
         * a sphere: the missing angles are angles r does not mention */
        if (kind == PR_KIND_SPHERICAL && n < 2) {
            if (n == 0) got[0] = expr_new_symbol(intern_symbol("Plot`Private`theta"));
            got[1] = expr_new_symbol(intern_symbol("Plot`Private`phi"));
            n = 2;
        }
        if (n != nvars) {
            for (size_t i = 0; i < PR_MAX_VARS; i++) expr_free(got[i]);
            pr_novar(head, body, nvars, n);
            return NULL;
        }
        for (size_t i = 0; i < nvars; i++) vars[i] = got[i];
        opt_from = 1;
    }
    for (size_t i = opt_from; i < argc; i++)
        if (!pr_is_option(res->data.function.args[i])) {
            for (size_t j = 0; j < nvars; j++) expr_free(vars[j]);
            return NULL;
        }
    double r[2 * PR_MAX_VARS];
    switch (kind) {
    case PR_KIND_PLOT:       plot_estimate_range_1d(body, vars[0], &r[0], &r[1]); break;
    case PR_KIND_PLOT3D:     plot_estimate_range_2d(body, vars[0], vars[1], r); break;
    case PR_KIND_CONTOUR:    plot_estimate_range_contour(body, vars[0], vars[1], r); break;
    case PR_KIND_REGION:     plot_estimate_range_region(body, vars[0], vars[1], r); break;
    case PR_KIND_POLAR:      plot_estimate_range_polar(body, vars[0], &r[0], &r[1]); break;
    case PR_KIND_DENSITY:    plot_estimate_range_2d(body, vars[0], vars[1], r); break;
    case PR_KIND_VECTOR:     plot_estimate_range_vector(body, vars[0], vars[1], r); break;
    case PR_KIND_DISCRETE:   plot_estimate_range_discrete(body, vars[0], &r[0], &r[1]); break;
    case PR_KIND_REVOLUTION: plot_estimate_range_revolution(body, vars[0], &r[0], &r[1]); break;
    case PR_KIND_SPHERICAL:  plot_estimate_range_spherical(body, vars[0], vars[1], r); break;
    case PR_KIND_PARAMETRIC:
        if (nvars == 1) plot_estimate_range_parametric(body, vars[0], &r[0], &r[1]);
        else plot_estimate_range_parametric2(body, vars[0], vars[1], r);
        break;
    case PR_KIND_COMPLEX:    plot_estimate_range_complex(body, vars[0], r); break;
    case PR_KIND_CONTOUR3D:  plot_estimate_range_contour3d(body, vars[0], vars[1], vars[2], r); break;
    case PR_KIND_REGION3D:   plot_estimate_range_region3d(body, vars[0], vars[1], vars[2], r); break;
    case PR_KIND_PARAMETRIC3D:
        if (nvars == 1) plot_estimate_range_parametric3d(body, vars[0], &r[0], &r[1]);
        else plot_estimate_range_parametric3d_surface(body, vars[0], vars[1], r);
        break;
    }
    size_t nargs = 1 + nvars + (argc - opt_from);
    Expr** args = malloc(sizeof(Expr*) * nargs);
    args[0] = expr_copy(body);
    if (kind == PR_KIND_COMPLEX)
        /* {z, xmin + I ymin, xmax + I ymax} */
        args[1] = mk3(SYM_List, vars[0], mk2(SYM_Complex, expr_new_real(r[0]), expr_new_real(r[2])),
                      mk2(SYM_Complex, expr_new_real(r[1]), expr_new_real(r[3])));
    else
        for (size_t i = 0; i < nvars; i++) {
            /* DiscretePlot steps through integers: integer bounds; the canonical
             * angles of SphericalPlot3D are exact (0, Pi, 2 Pi) */
            Expr* b0, *b1;
            if (kind == PR_KIND_DISCRETE) {
                b0 = expr_new_integer((int64_t)r[2 * i]);
                b1 = expr_new_integer((int64_t)r[2 * i + 1]);
            } else if (kind == PR_KIND_SPHERICAL) {
                b0 = expr_new_integer(0);
                b1 = i == 0 ? expr_new_symbol(SYM_Pi) : mk2(SYM_Times, expr_new_integer(2), expr_new_symbol(SYM_Pi));
            } else {
                b0 = expr_new_real(r[2 * i]);
                b1 = expr_new_real(r[2 * i + 1]);
            }
            args[1 + i] = mk3(SYM_List, vars[i], b0, b1);
        }
    for (size_t i = opt_from; i < argc; i++)
        args[1 + nvars + (i - opt_from)] = expr_copy(res->data.function.args[i]);
    Expr* out = expr_new_function(expr_copy(res->data.function.head), args, nargs);
    free(args);
    return out;
}

Expr* plot_auto_range_rewrite(const Expr* res, size_t nvars, const char* head) {
    return plot_auto_range_rewrite_kind(res, nvars == 1 ? PR_KIND_PLOT : PR_KIND_PLOT3D, head);
}
