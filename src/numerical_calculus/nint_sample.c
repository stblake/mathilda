/*
 * nint_sample.c -- NIntegrate: integrand sampling: binding, compiled/interpreted/MPFR samplers, the endpoint cancellation guard.
 *
 * Part of the NIntegrate implementation (see nint.c and nint_internal.h).
 */

#include "nint_internal.h"

/* The EvaluationMonitor's holder symbol (see ni_monitor_push). */
static SymbolDef* g_ni_monitor_def = NULL;


/* ------------------------------------------------------------------ *
 *  Numeric leaf <-> C value helpers                                   *
 * ------------------------------------------------------------------ */

bool ni_to_double_real(Expr* e, double* out) {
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

bool ni_to_complex(Expr* e, double _Complex* out) {
    if (!e) return false;
    double rv;
    if (ni_to_double_real(e, &rv)) { *out = rv + 0.0 * I; return true; }
    Expr *re, *im;
    if (is_complex(e, &re, &im)) {
        double r, i;
        if (ni_to_double_real(re, &r) && ni_to_double_real(im, &i)) {
            *out = r + i * I;
            return true;
        }
    }
    return false;
}

/* ------------------------------------------------------------------ *
 *  Escalation past the double range                                  *
 * ------------------------------------------------------------------ *
 *
 * A machine-precision integrand can leave the double range: x^x^x reaches
 * 6^46656 = 2.7e36305 on [1, 6], and a Laurent polynomial of degree 7000 on
 * the unit circle reaches 1e1428.  Machine arithmetic then hands back either an
 * arbitrary-precision Real beyond 1.8e308 or, for complex arithmetic,
 * Overflow[].  Neither converts to a double, so the sampler declined the
 * point; a quadrature rule that drops its largest samples returns whatever the
 * rest add up to (0. for the circle integral) or nothing at all (x^x^x stayed
 * unevaluated).
 *
 * The machine sampler instead records that a sample left the double range, the
 * machine pass is discarded with its diagnostics, and the integral is re-run on
 * the MPFR path at machine-equivalent precision (53 bits plus the usual guard),
 * whose numbers have MPFR's exponent range.  The result is a 53-bit Real, the
 * same representation machine arithmetic itself uses beyond the double range.
 *
 * NiContext.beyond is set by any machine sample that left the range; while
 * NiContext.escalated is false the goal diagnostics of such a pass are
 * withheld.  Each NIntegrate call has its own context (nint_internal.h), so
 * nested (iterated) integrals keep their own verdicts. */
void ni_context_init(NiContext* cx) {
    cx->beyond = false;
    cx->escalated = false;
    cx->stopped = false;
    cx->sample_bits = 0;
    cx->endpoint_bits = 0;
    cx->guard_noise_l2 = -INFINITY;
    cx->no_compile = false;
    cx->ndim = 1;
    cx->fail_kind = NI_FAIL_NONE;
    cx->fail_count = 0;
    cx->fail_near = NAN;
    cx->fail_var = NULL;
    cx->budget_spent = false;
    cx->osc_divergent = false;
    cx->wp = false;
    cx->probe = false;
}

int g_ni_probe_depth = 0;

/* The samplers' stop poll (NiContext.stopped): AUTOCOMPILE_STOP_DUE's
 * countdown, a decrement per sample.  The timeout is recorded
 * (tc_note_deadline, no jump) so the evaluator aborts once NIntegrate
 * returns and the cascade's messages are dropped. */
static bool ni_sample_stop(NiContext* cx) {
    if (cx->stopped) return true;
    if (!AUTOCOMPILE_STOP_DUE()) return false;
    tc_note_deadline();
    cx->stopped = true;
    return true;
}

/* True when the numericalised sample `e` is a number outside the double range
 * (an MPFR value beyond 2^1024) or carries Overflow[] anywhere. */
bool ni_beyond_double(const Expr* e) {
    if (!e) return false;
    switch (e->type) {
#ifdef USE_MPFR
        case EXPR_MPFR:
            return mpfr_number_p(e->data.mpfr) && !mpfr_zero_p(e->data.mpfr)
                && mpfr_get_exp(e->data.mpfr) > DBL_MAX_EXP;
#endif
        case EXPR_FUNCTION: {
            const Expr* h = e->data.function.head;
            if (h->type == EXPR_SYMBOL && h->data.symbol.name == SYM_Overflow)
                return true;
            for (size_t i = 0; i < e->data.function.arg_count; i++)
                if (ni_beyond_double(e->data.function.args[i])) return true;
            return false;
        }
        default: return false;
    }
}

/* ------------------------------------------------------------------ *
 *  Block-style variable binding (mirrors nsum.c)                      *
 * ------------------------------------------------------------------ */


void ni_bind_snapshot(NiBind* b, const char* name) {
    b->name = name;
    /* Unwind-safe: a TimeConstrained timeout drains the frame. */
    b->token = mth_bind_push_name(name, MTH_BIND_ATTRS);
    b->valid = true;
}

void ni_bind_clear_temp(SymbolDef* def) {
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

void ni_bind_set(NiBind* b, Expr* value) {
    SymbolDef* def = symtab_get_def(b->name);
    ni_bind_clear_temp(def);
    Expr* sym = expr_new_symbol(b->name);
    symtab_add_own_value(b->name, sym, value);   /* copies value internally */
    expr_free(sym);
}

void ni_bind_restore(NiBind* b) {
    if (!b->valid) return;
    mth_bind_pop(b->token);   /* frees the temporary value */
    b->valid = false;
    eval_clock_bump();
}

/* ------------------------------------------------------------------ *
 *  Integrand evaluation context                                       *
 * ------------------------------------------------------------------ */

void ni_ctx_init(NiCtx* c, Expr* body, NiBind* bind, NumericSpec spec,
                 NiContext* cx) {
    c->body = body; c->bind = bind; c->spec = spec; c->cx = cx;
    c->osc_free = -1;
    c->x_scale = 1.0; c->x_shift = 0.0;
    c->map_mode = NI_MAP_AFFINE; c->end_a = 0.0; c->span = 0.0;
    c->ac_enabled = false; c->ac_tried = false; c->ac = NULL; c->ac_prec = NULL;
    c->ep_lo = -INFINITY; c->ep_hi = INFINITY;
    c->zero_run = false;
#ifdef USE_MPFR
    c->gd_on = false; c->gd_a = NULL; c->gd_b = NULL; c->gd_exact = NULL;
    c->gd_state[0] = c->gd_state[1] = 0;
    c->gd_rate[0] = c->gd_rate[1] = 0.0;
    c->gd_L1[0] = c->gd_L1[1] = c->gd_lost1[0] = c->gd_lost1[1] = 0.0;
#endif
}

/* Point a (value-copied) context at a different body.  The lazily-compiled `ac`
 * belongs to the OLD body, so it must be dropped — otherwise a copy made after
 * the parent already compiled would evaluate the new body with the wrong
 * program.  The derived sub-body keeps the interpreter path (ac stays off), so
 * there is nothing to free on the copy. */
void ni_ctx_rebody(NiCtx* c, Expr* body) {
    c->body = body;
    c->osc_free = -1;
    c->ac_enabled = false; c->ac_tried = false; c->ac = NULL; c->ac_prec = NULL;
}

/* Whether the context's integrand provably cannot oscillate in its variable
 * (ni_body_nonoscillatory), asked once per body. */
bool ni_ctx_osc_free(NiCtx* c) {
    if (c->osc_free < 0)
        c->osc_free = ni_body_nonoscillatory(c->body, c->bind->name) ? 1 : 0;
    return c->osc_free > 0;
}

/* Build the numeric leaf the variable is bound to from an affine-mapped
 * abscissa (real axis, reflection, or a complex contour segment). */
static Expr* ni_abscissa_expr(const NiCtx* c, double _Complex z) {
    double _Complex w = c->x_scale * z + c->x_shift;
    if (cimag(w) == 0.0) return expr_new_real(creal(w));
    return make_complex(expr_new_real(creal(w)), expr_new_real(cimag(w)));
}

/* Real abscissa of the exponential-endpoint map at half-line parameter z >= 0. */
static double ni_exp_abscissa(const NiCtx* c, double z) {
    double off = c->span * exp(-z);
    return (c->map_mode == NI_MAP_EXP_LO) ? c->end_a + off : c->end_a - off;
}

/* Evaluate the integrand with the variable bound to `value` (consumed).
 * Returns the numericalised result (caller frees) or NULL. */
static void ni_ac_prepare(NiCtx* c) {
    /* Compiled -> False / EvaluationMonitor: interpreter samples only */
    if (c->cx && c->cx->no_compile) c->ac_tried = true;
    if (c->ac_enabled && !c->ac_tried) {
        c->ac_tried = true;
        Expr* vsym = expr_new_symbol(c->bind->name);
        const Expr* vs[1] = { vsym };
        if (c->spec.mode == NUMERIC_MODE_MACHINE) {
            c->ac = autocompile_new(c->body, vs, 1);
        }
#ifdef USE_MPFR
        else if (c->spec.mode == NUMERIC_MODE_MPFR && c->spec.bits > 0) {
            c->ac_prec = autocompile_new_prec(c->body, vs, 1, (long)c->spec.bits);
            /* a complex-valued integrand of a real variable (a contour
             * parametrised by its angle) compiles in the complex domain */
            if (!c->ac_prec)
                c->ac_prec = autocompile_new_prec_z(c->body, vs, 1, (long)c->spec.bits);
        }
#endif
        expr_free(vsym);
    }
}

/* Evaluate the integrand once at the abscissa already bound.  Arithmetic
 * diagnostics (Power::infy 1/0 at or near a singular abscissa) are muted:
 * such samples are found non-finite and discarded, so the message is noise.
 * An Abort[] or Throw raised by the integrand is parked so it unwinds the
 * NIntegrate call -- dropped as a non-numeric sample it was swallowed and a
 * wrong number came back (audit Abort#1) -- and NULL is returned. */
/* Park an Abort[] / Throw raised by the integrand or the EvaluationMonitor.
 * Those are user code NIntegrate runs on purpose, so the unwind is parked
 * even under NIntegrate's own sampling mute (eval_park_unwind does nothing
 * while arithmetic warnings are muted, and the half-line and oscillatory
 * rules sample under one: Catch[NIntegrate[Exp[-x^2], {x, 0, Infinity},
 * EvaluationMonitor :> Throw[2]]] lost the Throw, returned 0. and reported
 * NIntegrate::izero). */
static void ni_park_user_unwind(const Expr* r) {
    int saved = g_arith_warnings_muted;
    g_arith_warnings_muted = 0;
    eval_park_unwind(r);
    g_arith_warnings_muted = saved;
}

Expr* ni_sample_eval_aux(Expr* body) {
    /* Once an unwind is parked the call is over: no further sample (and no
     * further run of the user's code). */
    if (eval_unwind_pending()) return NULL;
    /* A sample's own diagnostics are sampling noise, hidden from Quiet and
     * Check alike (the fired count is restored): General::unfl from
     * Exp[-x^2] far out on a half line, say.  The compiled samplers never
     * raise them, so the interpreter path (Compiled -> False, an
     * EvaluationMonitor, an integrand that does not compile) must not
     * either. */
    unsigned long fired = mth_msg_fired_count();
    mth_msg_suppress_push();
    arith_warnings_mute_push();
    Expr* raw = eval_and_free(expr_copy(body));
    arith_warnings_mute_pop();
    mth_msg_suppress_pop();
    mth_msg_fired_restore(fired);
    if (raw && eval_is_inflight_unwind(raw)) {
        ni_park_user_unwind(raw);
        expr_free(raw);
        return NULL;
    }
    return raw;
}

/* ni_sample_eval_aux for an integrand sample: then the EvaluationMonitor
 * (ni_monitor_push) runs once, with the variables still bound. */
Expr* ni_sample_eval(Expr* body) {
    Expr* raw = ni_sample_eval_aux(body);
    /* EvaluationMonitor: evaluated once per sample, with the variables still
     * bound to the sample point.  An Abort[] or Throw it raises unwinds the
     * NIntegrate call, as one raised by the integrand does. */
    if (raw && g_ni_monitor_def && g_ni_monitor_def->own_values) {
        Expr* m = eval_and_free(expr_copy(g_ni_monitor_def->own_values->replacement));
        if (m && eval_is_inflight_unwind(m)) {
            ni_park_user_unwind(m);
            expr_free(m);
            expr_free(raw);
            return NULL;
        }
        expr_free(m);
    }
    return raw;
}

/* ------------------------------------------------------------------ *
 *  EvaluationMonitor                                                  *
 * ------------------------------------------------------------------ *
 *
 * The monitor is held as the OwnValue of an internal symbol, installed by a
 * binding frame (mth_bind_push_name) for the duration of the NIntegrate call
 * that set the option: every sampler evaluates the integrand through
 * ni_sample_eval, which reads it there, so no rule has to thread it through,
 * and a TimeConstrained timeout drains the frame with the call's other
 * bindings.  A call without the option that runs inside one with it (an
 * NIntegrate in the integrand, or the outer axis of an iterated integral,
 * whose inner NIntegrate installs the monitor again) pushes an empty frame,
 * which shadows the enclosing monitor. */

void ni_monitor_init(void) {
    g_ni_monitor_def = symtab_get_def(SYM_InternalNIntegrateMonitor);
}

bool ni_monitor_active(void) {
    return g_ni_monitor_def && g_ni_monitor_def->own_values;
}

int ni_monitor_push(Expr* monitor) {
    if (!g_ni_monitor_def) return -1;
    int tok = mth_bind_push_name(SYM_InternalNIntegrateMonitor, 0);
    if (monitor) {
        Expr* sym = expr_new_symbol(SYM_InternalNIntegrateMonitor);
        symtab_add_own_value(SYM_InternalNIntegrateMonitor, sym, monitor);
        expr_free(sym);
    }
    return tok;
}

void ni_monitor_pop(int token) {
    if (token < 0) return;
    mth_bind_pop(token);
    eval_clock_bump();
}

static Expr* ni_eval_at(NiCtx* c, Expr* value) {
    /* Compiled fast path (opt-in, machine precision only — the MPFR sampler also
     * routes through here and must keep full precision).  Compiled lazily so the
     * spec.mode is already settled.  Only a REAL abscissa uses it; a complex
     * (contour) abscissa or a non-finite compiled result — e.g. the interpreter
     * would produce a complex value from Sqrt of a negative — falls through to
     * the interpreter, which supplies that contribution. */
    ni_ac_prepare(c);
#ifdef USE_MPFR
    /* Compiled MPFR fast path: the abscissa `value` is already an EXPR_MPFR, and
     * the compiled body returns f[value] at the working precision — or NULL to
     * interpret this point (non-finite, or the interpreter would go complex where
     * a real was expected), exactly the machine path's contract below. */
    /* The compiled program loads its argument at the working precision; an
     * abscissa carrying more bits (the power map next to a non-zero endpoint)
     * would lose exactly the bits that hold its distance to the endpoint, so
     * it is interpreted. */
    if (c->ac_prec && !(value->type == EXPR_MPFR
                        && (long)mpfr_get_prec(value->data.mpfr) > (long)c->spec.bits)) {
        Expr* r = autocompiled_eval_mpfr(c->ac_prec, (const Expr* const*)&value);
        if (r) { expr_free(value); return r; }
    }
#endif
    if (c->ac) {
        double xin;
        if (ni_to_double_real(value, &xin)) {
            double _Complex z;
            if (autocompiled_eval_complex(c->ac, &xin, &z)
                && isfinite(creal(z)) && isfinite(cimag(z))) {
                expr_free(value);
                return (cimag(z) == 0.0)
                    ? expr_new_real(creal(z))
                    : make_complex(expr_new_real(creal(z)), expr_new_real(cimag(z)));
            }
        }
    }
    /* A machine-precision abscissa in a WorkingPrecision run is a probe
     * (g_ni_probe_depth): the detectors sample the MPFR context at doubles
     * (ni_probe_machine), the scans and screens at a machine context. */
    Expr *pre, *pim;
    bool probe = c->cx && c->cx->wp
              && (value->type == EXPR_REAL
                  || (is_complex(value, &pre, &pim) && pre->type == EXPR_REAL));
    ni_bind_set(c->bind, value);
    expr_free(value);
    eval_clock_bump();
    if (probe) g_ni_probe_depth++;
    Expr* raw = ni_sample_eval(c->body);
    if (probe) g_ni_probe_depth--;
    if (!raw) return NULL;
#ifdef USE_MPFR
    /* The precision the integrand itself delivered, before numericalize
     * dresses a machine number up at the working precision. */
    if (c->spec.mode == NUMERIC_MODE_MPFR) {
        long nb = 0;
        Expr *nre, *nim;
        const Expr* parts[2] = { raw, NULL };
        if (is_complex(raw, &nre, &nim)) { parts[0] = nre; parts[1] = nim; }
        for (int i = 0; i < 2 && parts[i]; i++) {
            /* a machine 0. (a power of a complex exponent at the endpoint,
             * an underflow) is 0 at every precision: it says nothing of the
             * precision the integrand delivers (x^(1/3 + I/5) on [0, 1/2] at
             * WorkingPrecision -> 40 was cut to 16 places by one 0.) */
            if (parts[i]->type == EXPR_REAL && parts[i]->data.real == 0.0) continue;
            long pb = parts[i]->type == EXPR_REAL ? 53
                    : parts[i]->type == EXPR_MPFR ? (long)mpfr_get_prec(parts[i]->data.mpfr) : 0;
            if (pb && (!nb || pb < nb)) nb = pb;
        }
        if (nb && (!c->cx->sample_bits || nb < c->cx->sample_bits)) c->cx->sample_bits = nb;
    }
#endif
    Expr* num = numericalize(raw, c->spec);
    expr_free(raw);
    return num;
}

/* The compiled machine path WITHOUT the Expr round-trip.
 *
 * The general path builds an Expr for the abscissa, and ni_eval_at unboxes it
 * straight back to a double for the compiled body, boxes the result, and the
 * caller unboxes that again -- two allocations and two frees per sample point,
 * spent only to pass doubles through an Expr-shaped interface. On an
 * oscillatory integrand, which samples thousands of points per call, that
 * churn is most of the cost: expr_new_real, expr_free and _free dominate the
 * profile of NIntegrate[Sin[200 x], {x, 0, Pi}].
 *
 * Declining (false) leaves the caller on the general path, so every fallback
 * the interpreter provides is preserved unchanged -- in particular a non-finite
 * compiled result still routes to the interpreter, which supplies that
 * contribution (e.g. where the compiled body would go complex).
 *
 * c->ac is NULL until ni_eval_at has lazily built it, so the first sample of a
 * call takes the general path (building it) and the rest are fast. */
static bool ni_sample_compiled(NiCtx* c, double w, double _Complex* out) {
    if (!c->ac) return false;
    double _Complex z;
    if (!autocompiled_eval_complex(c->ac, &w, &z)) return false;
    if (!isfinite(creal(z)) || !isfinite(cimag(z))) return false;
    *out = z;
    return true;
}

/* Record a machine sample at parameter x that left the double range (see
 * NiContext.beyond).  A sample within 1e-10 of the span from an endpoint does not
 * count: that is an endpoint singularity (Cos[Log[x]/x]/x reaches 1e308 only
 * for x < 1e-308), whose samples the rules drop by design and whose weight is
 * negligible; the exponential endpoint map exists for exactly that case. */
static void ni_note_beyond(const NiCtx* c, const Expr* num, double x) {
    if (c->spec.mode != NUMERIC_MODE_MACHINE || c->map_mode != NI_MAP_AFFINE)
        return;
    if (isfinite(c->ep_lo) && isfinite(c->ep_hi)) {
        double tol = 1e-10 * (c->ep_hi - c->ep_lo);
        if (x - c->ep_lo <= tol || c->ep_hi - x <= tol) return;
    }
    if (ni_beyond_double(num)) c->cx->beyond = true;
}

/* Machine sample callback: f at a (possibly mapped) real abscissa x. */
bool ni_sample_machine(void* vctx, double x, double _Complex* out) {
    NiCtx* c = (NiCtx*)vctx;
    if (ni_sample_stop(c->cx)) return false;
    /* Once a sample has left the double range the machine pass will be
     * discarded (see NiContext.beyond): decline every further sample so the rule
     * cascade unwinds at once instead of running each rule to completion
     * (x^x^x spent 11000 machine samples before the MPFR pass began). */
    if (c->cx->beyond && !c->cx->escalated && c->spec.mode == NUMERIC_MODE_MACHINE)
        return false;
    /* Exponential-endpoint map: the Jacobian d x/d z = span·e^{-z} vanishes at
     * the singular end, taming the integrand there.  Past the underflow horizon
     * (e^{-z} = 0) the abscissa would collapse exactly onto the singular endpoint
     * — evaluating the integrand there raises a spurious 1/0; the contribution is
     * negligible, so truncate the tail instead. */
    if (c->map_mode != NI_MAP_AFFINE) {
        double jac = c->span * exp(-x);
        double w = ni_exp_abscissa(c, x);
        /* Once the offset span·e^{-z} falls below the endpoint's rounding unit,
         * the abscissa collapses onto the singular endpoint itself — by
         * underflow when the endpoint is 0, or by catastrophic cancellation
         * (1 − tiny == 1) otherwise.  Evaluating the integrand there raises a
         * spurious 1/0; the tail past this horizon is negligible, so truncate. */
        if (w == c->end_a || !(jac > 0.0)) return false;
        if (ni_sample_compiled(c, w, out)) {
            *out *= jac;
            return isfinite(creal(*out)) && isfinite(cimag(*out));
        }
        Expr* num = ni_eval_at(c, expr_new_real(w));
        if (!num) return false;
        bool ok = ni_to_complex(num, out);
        if (!ok || !isfinite(creal(*out)) || !isfinite(cimag(*out)))
            ni_note_beyond(c, num, x);
        expr_free(num);
        if (!ok) return false;
        *out *= jac;
        if (!isfinite(creal(*out)) || !isfinite(cimag(*out))) return false;
        return true;
    }
    /* Same affine map ni_abscissa_expr applies; a real abscissa is the only one
     * the compiled body accepts, and a complex contour point falls through. */
    double _Complex wz = c->x_scale * x + c->x_shift;
    if (cimag(wz) == 0.0 && ni_sample_compiled(c, creal(wz), out)) return true;

    Expr* num = ni_eval_at(c, ni_abscissa_expr(c, x));
    if (!num) return false;
    bool ok = ni_to_complex(num, out);
    if (!ok || !isfinite(creal(*out)) || !isfinite(cimag(*out)))
        ni_note_beyond(c, num, x);
    expr_free(num);
    if (!ok) return false;
    if (!isfinite(creal(*out)) || !isfinite(cimag(*out))) return false;
    return true;
}

#ifdef USE_MPFR
/* `e` with every arbitrary-precision number widened exactly to `bits` (a new
 * reference; NULL when `e` holds none, so the caller keeps `e`).  The value
 * of each number is unchanged: only the precision it caps the arithmetic at.
 * Nothing under a holding head is touched. */
Expr* ni_widen_numbers(const Expr* e, long bits) {
    if (!e) return NULL;
    if (e->type == EXPR_MPFR) {
        if ((long)mpfr_get_prec(e->data.mpfr) >= bits) return NULL;
        mpfr_t w;
        mpfr_init2(w, (mpfr_prec_t)bits);
        mpfr_set(w, e->data.mpfr, MPFR_RNDN);          /* exact: more bits */
        return expr_new_mpfr_move(w);
    }
    if (e->type != EXPR_FUNCTION) return NULL;
    Expr* h = e->data.function.head;
    if (h->type == EXPR_SYMBOL) {
        uint32_t at = symtab_get_def(h->data.symbol.name)->attributes;
        if (at & (ATTR_HOLDALL | ATTR_HOLDFIRST | ATTR_HOLDREST | ATTR_HOLDALLCOMPLETE))
            return NULL;
    }
    size_t n = e->data.function.arg_count;
    Expr** a = NULL;
    for (size_t i = 0; i < n; i++) {
        Expr* y = ni_widen_numbers(e->data.function.args[i], bits);
        if (!y) continue;
        if (!a) {
            a = malloc(sizeof(Expr*) * n);
            for (size_t j = 0; j < n; j++) a[j] = NULL;
        }
        a[i] = y;
    }
    if (!a) return NULL;
    for (size_t i = 0; i < n; i++)
        if (!a[i]) a[i] = expr_copy(e->data.function.args[i]);
    Expr* out = expr_new_function(expr_copy(h), a, n);
    free(a);
    return out;
}

/* MPFR sample callback: f at the real abscissa x (mapped by the real part of
 * the affine map — MPFR is used for real integration ranges).  (out_re,out_im)
 * are pre-initialised at the working precision by the DE kernel. */
/* f at the abscissa xm with every number in the evaluation carried at `prec`
 * bits (the abscissa is widened exactly; the interpreter computes at the
 * precision of its operands).  The compiled program, built for the working
 * precision, is bypassed.  (re, im) are initialised by the caller. */
static bool ni_eval_mpfr_at_prec(NiCtx* c, const mpfr_t xm, long prec, mpfr_t re, mpfr_t im,
                                 long* delivered) {
    if ((long)mpfr_get_prec(xm) > prec) prec = (long)mpfr_get_prec(xm);
    mpfr_t xw;
    mpfr_init2(xw, (mpfr_prec_t)prec);
    mpfr_set(xw, xm, MPFR_RNDN);                      /* exact: prec >= prec(xm) */
    Expr* xe = expr_new_mpfr_copy(xw);
    mpfr_clear(xw);
    NumericSpec saved = c->spec;
    AutoCompiled* saved_ac = c->ac_prec;
    bool saved_en = c->ac_enabled;
    Expr* saved_body = c->body;
    c->spec.bits = prec;
    c->ac_prec = NULL;
    c->ac_enabled = false;
    if (c->gd_exact) c->body = c->gd_exact;
    long sbits = c->cx->sample_bits;
    c->cx->sample_bits = 0;
    /* A raised-precision re-evaluation is an internal probe: the user asked for
     * f at the working precision, not at p + 16384 bits, so what it reports is
     * sampling noise -- neither printed nor seen by Check[]. A node a tanh-sinh
     * rule placed 2^-200 inside an endpoint known only to the working
     * precision (a FindRoot root) can lie OUTSIDE the integrand's domain once
     * the abscissa is carried exactly: Surd[-y + Sqrt[-Log[g[y]]], 3] then
     * meets a complex argument and said Surd::preal, with a 160-digit number,
     * on every probe -- thousands of lines, half the run time. */
    unsigned long fired0 = mth_msg_fired_count();
    mth_msg_suppress_push();
    Expr* num = ni_eval_at(c, xe);
    mth_msg_suppress_pop();
    mth_msg_fired_restore(fired0);
    if (delivered) *delivered = c->cx->sample_bits;   /* 0: not an MPFR value */
    if (c->cx->sample_bits == 0 || (sbits && sbits < c->cx->sample_bits))
        c->cx->sample_bits = sbits;
    c->spec = saved;
    c->ac_prec = saved_ac;
    c->ac_enabled = saved_en;
    c->body = saved_body;
    if (!num) return false;
    bool inexact;
    bool ok = get_approx_mpfr(num, re, im, &inexact);
    if (ok && (!mpfr_number_p(re) || !mpfr_number_p(im))) ok = false;
    expr_free(num);
    return ok;
}

/* log2 of the relative difference |u - v|/|v| of two complex MPFR values
 * (-INFINITY when equal; 0 when v is zero and u is not). */
static double ni_mpfr_rel_log2(const mpfr_t ur, const mpfr_t ui, const mpfr_t vr, const mpfr_t vi) {
    mpfr_prec_t p = mpfr_get_prec(vr);
    if (mpfr_get_prec(ur) > p) p = mpfr_get_prec(ur);
    mpfr_t dr, di;
    mpfr_inits2(p + 8, dr, di, (mpfr_ptr)0);
    mpfr_sub(dr, ur, vr, MPFR_RNDN);
    mpfr_sub(di, ui, vi, MPFR_RNDN);
    double ld = de_mpfr_log2_l1(dr, di);
    double lv = de_mpfr_log2_l1(vr, vi);
    mpfr_clears(dr, di, (mpfr_ptr)0);
    if (!isfinite(ld) && ld < 0) return -INFINITY;
    if (!isfinite(lv)) return 0.0;
    return ld - lv;
}

/* Endpoint cancellation guard.
 *
 * The interpreter evaluates at the precision of its operands and does not track
 * the digits a subtraction cancels.  tanh-sinh puts its last nodes at relative
 * distance 2^-L from an endpoint with L in the hundreds, and an integrand with a
 * removable singularity there loses about m L bits at such a node, m the order
 * of the cancellation: (E^x - 1 - x)/x^2 at x = 10^-40 and 30 digits evaluates
 * to -1e40, not 1/2, and NIntegrate returned -188.49 for 0.59962.  The node's
 * weight (~2^-L) does not save it, since the noise grows like 2^(mL).
 *
 * So a sample within 2^-20 of the span of an endpoint is checked by evaluating
 * it again with the abscissa widened by L + 32 bits (doubling the extra bits
 * until two evaluations agree to the target precision).  The bits the
 * working-precision value lost tell the endpoint's kind.  An endpoint whose
 * first deep sample lost nothing is marked clean and never checked again (a
 * genuine x^-1/2 singularity, or a regular integrand, pays one extra
 * evaluation).  Otherwise a second sample at least 16 bits deeper or shallower
 * decides: a loss that grows with the depth is a cancellation (lost bits per
 * bit of distance, the rate, then predicts the precision of every later deep
 * sample, evaluated directly at it plus a check); a loss that does not is the
 * integrand's own conditioning (E^E^E^x near x = 2 loses ~14 bits at any
 * depth), harmless within the guard bits and otherwise covered by a constant
 * extra precision. */
#define NI_GD_MIN_L     20.0
/* NI_GD_MAX_EXTRA: in nint_internal.h */
static bool ni_sample_mpfr_guarded(NiCtx* c, const mpfr_t xm, mpfr_t out_re, mpfr_t out_im,
                                   bool* handled) {
    *handled = false;
    if (!c->gd_on || !c->gd_a || !c->gd_b || c->spec.mode != NUMERIC_MODE_MPFR) return false;
    /* cheap screen in doubles: the bulk of the nodes is far from both ends
     * (and both ends clean is the common case) */
    if (c->gd_state[0] == 1 && c->gd_state[1] == 1) return false;
    {
        double xd = mpfr_get_d(xm, MPFR_RNDN);
        double ad = mpfr_get_d(c->gd_a, MPFR_RNDN), bd = mpfr_get_d(c->gd_b, MPFR_RNDN);
        double near = ldexp(fabs(bd - ad), -(int)NI_GD_MIN_L + 1);
        if (fabs(xd - ad) > near && fabs(bd - xd) > near) return false;
    }
    long p = c->spec.bits;
    mpfr_t t;
    mpfr_init2(t, mpfr_get_prec(xm) + 8);
    mpfr_sub(t, xm, c->gd_a, MPFR_RNDN);
    double la = de_mpfr_log2_abs(t);
    mpfr_sub(t, c->gd_b, xm, MPFR_RNDN);
    double lb = de_mpfr_log2_abs(t);
    mpfr_sub(t, c->gd_b, c->gd_a, MPFR_RNDN);
    double ls = de_mpfr_log2_abs(t);
    mpfr_clear(t);
    int side = (la <= lb) ? 0 : 1;
    double L = ls - (side == 0 ? la : lb);
    if (!(L >= NI_GD_MIN_L) || !isfinite(L) || c->gd_state[side] == 1) return false;
    /* Once a loss has been measured, a sample whose loss is predicted to stay
     * well inside the guard bits (64) under the worse of the two readings --
     * growing with the depth at the measured rate, or constant -- needs no
     * second evaluation. */
    {
        double guard_bits = 64.0;
        int st = c->gd_state[side];
        double pred = st == 2 ? c->gd_rate[side] * L
                    : st == 3 ? (c->gd_lost1[side] * L / c->gd_L1[side] > c->gd_lost1[side]
                                 ? c->gd_lost1[side] * L / c->gd_L1[side] : c->gd_lost1[side])
                    : st == 4 ? c->gd_rate[side] - 32.0 : INFINITY;
        if (pred < guard_bits - 16.0) return false;
    }
    *handled = true;
    /* The probe evaluations' own precision is not the integrand's: a value that
     * cancelled to a 1-bit zero at the working precision is replaced by the
     * agreed one, so none of them may lower the delivered-precision record. */
    long sbits_saved = c->cx->sample_bits;

    long tb = p - 64 > 53 ? p - 64 : 53;              /* the target precision */
    double agree_l2 = -(double)tb - 8.0;
    mpfr_t pr, pi, cr, ci;
    mpfr_inits2((mpfr_prec_t)p, pr, pi, (mpfr_ptr)0);
    long extra;
    bool have_prev;
    if (c->gd_state[side] == 2 || c->gd_state[side] == 4) {
        extra = c->gd_state[side] == 2 ? (long)ceil(c->gd_rate[side] * L) + 32
                                       : (long)c->gd_rate[side];
        if (extra > NI_GD_MAX_EXTRA) extra = NI_GD_MAX_EXTRA;
        mpfr_set_prec(pr, (mpfr_prec_t)(p + extra));
        mpfr_set_prec(pi, (mpfr_prec_t)(p + extra));
        have_prev = ni_eval_mpfr_at_prec(c, xm, p + extra, pr, pi, NULL);
        extra *= 2;
    } else {
        /* the working-precision value through the ordinary (compiled) path */
        Expr* num = ni_eval_at(c, expr_new_mpfr_copy(xm));
        bool inexact;
        have_prev = num && get_approx_mpfr(num, pr, pi, &inexact)
                    && mpfr_number_p(pr) && mpfr_number_p(pi);
        expr_free(num);
        extra = (long)ceil(L) + 32;
    }
    mpfr_t v0r, v0i;                                  /* the first value, for the rate */
    mpfr_inits2(mpfr_get_prec(pr), v0r, v0i, (mpfr_ptr)0);
    if (have_prev) { mpfr_set(v0r, pr, MPFR_RNDN); mpfr_set(v0i, pi, MPFR_RNDN); }
    mpfr_inits2((mpfr_prec_t)p, cr, ci, (mpfr_ptr)0);
    bool ok = false;
    long db = 0, asked = 0;                           /* delivered / requested bits */
    bool capped = false;
    for (int it = 0; it < 8; it++) {
        mpfr_set_prec(cr, (mpfr_prec_t)(p + extra));
        mpfr_set_prec(ci, (mpfr_prec_t)(p + extra));
        long dbi = 0;
        bool got = ni_eval_mpfr_at_prec(c, xm, p + extra, cr, ci, &dbi);
        /* No number at a raised precision: the carried-exactly abscissa is
         * outside the integrand's domain (or past what it can evaluate), and
         * doubling the precision again -- up to NI_GD_MAX_EXTRA bits, eight
         * times -- resolves nothing; it only re-confirms the same non-number.
         * Decline the node now, as the loop would after its last doubling
         * (the rules truncate that side's tail at an unevaluable endpoint
         * node). */
        if (!got) break;
        db = dbi; asked = p + extra;
        /* held below the asked precision: raising it further cannot help */
        if (got && db > 0 && db < asked - 8) { capped = true; break; }
        if (got && have_prev && ni_mpfr_rel_log2(pr, pi, cr, ci) <= agree_l2) { ok = true; break; }
        if (got) {
            mpfr_set_prec(pr, mpfr_get_prec(cr)); mpfr_set_prec(pi, mpfr_get_prec(ci));
            mpfr_set(pr, cr, MPFR_RNDN); mpfr_set(pi, ci, MPFR_RNDN);
            have_prev = true;
        }
        if (extra >= NI_GD_MAX_EXTRA) { ok = got; break; }
        extra *= 2;
        if (extra > NI_GD_MAX_EXTRA) extra = NI_GD_MAX_EXTRA;
    }
    /* Capped: part of the integrand delivers fewer bits than asked whatever
     * the abscissa carries -- a machine number (its inexact arbitrary-precision
     * numbers are widened, see gd_exact) -- so raising the precision resolves
     * nothing: two such evaluations agree because they carry the same
     * rounding, and the agreed value went into the rule as if it were exact.
     * Its noise is measured instead by evaluating once more with the abscissa
     * rounded to xb = db - 12 bits: every operation then runs at xb bits, and
     * a cancellation's noise grows by the 2^12 the precision shrank, so
     * |f(db) - f(xb)| 2^-12 is the noise of the capped value -- while that
     * difference stays below the value; one of 1/16 of the value or more says
     * the sample has next to no digit left, and it is declined like an
     * unevaluable endpoint node (the rules truncate that side's tail there).
     * A kept sample's noise, times 2 L its distance (a tanh-sinh node 2^-L
     * from the endpoint weighs about 0.7 L h its distance), is the error it
     * leaves, recorded in NiContext.guard_noise_l2.  The abscissa must keep its
     * distance to the endpoint (L + 40 bits when that endpoint is not 0);
     * a node too deep for that is kept unmeasured, as before the guard. */
    if (capped) {
        ok = true;
        mpfr_srcptr ep = side == 0 ? c->gd_a : c->gd_b;
        double need = mpfr_zero_p(ep) ? 40.0 : L + 40.0;
        double v_l2 = de_mpfr_log2_l1(cr, ci);
        long xb = db - 12;
        if ((double)xb >= need && isfinite(v_l2)) {
            mpfr_t xl, qr, qi, d;
            mpfr_init2(xl, (mpfr_prec_t)xb);
            mpfr_set(xl, xm, MPFR_RNDN);
            mpfr_inits2((mpfr_prec_t)xb, qr, qi, (mpfr_ptr)0);
            if (ni_eval_mpfr_at_prec(c, xl, xb, qr, qi, NULL)) {
                mpfr_init2(d, (mpfr_prec_t)asked + 8);
                mpfr_sub(d, qr, cr, MPFR_RNDN);
                double n_l2 = de_mpfr_log2_abs(d);
                mpfr_sub(d, qi, ci, MPFR_RNDN);
                double ni_l2 = de_mpfr_log2_abs(d);
                mpfr_clear(d);
                if (ni_l2 > n_l2) n_l2 = ni_l2;
                if (isfinite(n_l2) && n_l2 > v_l2 - 4.0) {
                    ok = false;
                } else if (isfinite(n_l2) && n_l2 - 12.0 > v_l2 - (double)db + 16.0) {
                    double e_l2 = n_l2 - 12.0 + log2(L) + 1.0 + ls - L;
                    double g = c->cx->guard_noise_l2;
                    c->cx->guard_noise_l2 = !isfinite(g) ? e_l2
                        : (g > e_l2 ? g + log2(1.0 + exp2(e_l2 - g))
                                    : e_l2 + log2(1.0 + exp2(g - e_l2)));
                }
            }
            mpfr_clears(xl, qr, qi, (mpfr_ptr)0);
        }
        if (ok) {
            mpfr_set(out_re, cr, MPFR_RNDN);
            mpfr_set(out_im, ci, MPFR_RNDN);
        }
    } else if (ok) {
        /* bits the first evaluation lost, against the agreed value */
        double lost = 0.0;
        if (mpfr_number_p(v0r) && mpfr_number_p(v0i)) {
            double rl = ni_mpfr_rel_log2(v0r, v0i, cr, ci);
            double v0p = (double)mpfr_get_prec(v0r);
            lost = isfinite(rl) ? v0p + rl : 0.0;
            if (lost < 0.0) lost = 0.0;
        }
        double guard = (double)(p - tb);
        if (c->gd_state[side] == 0) {
            if (lost < 8.0) c->gd_state[side] = 1;
            else { c->gd_state[side] = 3; c->gd_L1[side] = L; c->gd_lost1[side] = lost; }
        } else if (c->gd_state[side] == 3 && fabs(L - c->gd_L1[side]) >= 16.0) {
            double growth = (lost - c->gd_lost1[side]) / (L - c->gd_L1[side]);
            double worst = lost > c->gd_lost1[side] ? lost : c->gd_lost1[side];
            if (growth < 0.25) {
                if (worst < guard - 16.0) c->gd_state[side] = 1;
                else { c->gd_state[side] = 4; c->gd_rate[side] = worst + 32.0; }
            } else {
                double r1 = c->gd_lost1[side] / c->gd_L1[side], r2 = lost / L;
                c->gd_state[side] = 2;
                c->gd_rate[side] = r1 > r2 ? r1 : r2;
            }
        }
        mpfr_set(out_re, cr, MPFR_RNDN);
        mpfr_set(out_im, ci, MPFR_RNDN);
    }
    mpfr_clears(pr, pi, cr, ci, v0r, v0i, (mpfr_ptr)0);
    c->cx->sample_bits = sbits_saved;
    return ok;
}

bool ni_sample_mpfr(void* vctx, const mpfr_t x, mpfr_t out_re, mpfr_t out_im) {
    NiCtx* c = (NiCtx*)vctx;
    if (ni_sample_stop(c->cx)) return false;
    mpfr_t xm;
    mpfr_init2(xm, mpfr_get_prec(x));
    mpfr_mul_d(xm, x, creal(c->x_scale), MPFR_RNDN);
    mpfr_add_d(xm, xm, creal(c->x_shift), MPFR_RNDN);
    if (c->gd_on) {
        bool handled;
        bool ok = ni_sample_mpfr_guarded(c, xm, out_re, out_im, &handled);
        if (handled) { mpfr_clear(xm); return ok; }
    }
    Expr* xe = expr_new_mpfr_copy(xm);
    mpfr_clear(xm);
    Expr* num = ni_eval_at(c, xe);
    if (!num) return false;
    bool inexact;
    bool ok = get_approx_mpfr(num, out_re, out_im, &inexact);
    if (ok && (!mpfr_number_p(out_re) || !mpfr_number_p(out_im))) ok = false;
    expr_free(num);
    return ok;
}

#endif /* USE_MPFR */
/* ------------------------------------------------------------------ *
 *  One-dimensional driver (machine, finite real interval)             *
 * ------------------------------------------------------------------ */

/* Best-of-attempts accumulator: prefer a converged estimate, else the one with
 * the smaller error estimate. */
/* A probe sample (the endpoint probes: oscillation, power law below the
 * double range).  The probes sample ever nearer an endpoint, where the
 * interpreter's fallback can cost without bound: Cos[Exp[1/x^2]] at 2^-12 has
 * a compiled value of NaN (e^(1.7e7) overflows), and the interpreter, which
 * carries the overflow on as an arbitrary-precision number, then needs a
 * 2^24-bit argument reduction for the cosine -- 15 s for one sample, and
 * minutes for the next.  So when the integrand compiled and its compiled value
 * is not finite because an intermediate overflowed (FE_OVERFLOW; a value that
 * merely goes complex -- the real program's Sqrt of a negative -- raises only
 * FE_INVALID and is still asked of the interpreter), the probe is told the
 * sample left the double range (-1) without evaluating it.  1: *v written;
 * 0: no numeric value there. */
int ni_probe_machine(NiCtx* c, double x, double _Complex* v) {
    if (c->spec.mode == NUMERIC_MODE_MACHINE && c->map_mode == NI_MAP_AFFINE
        && creal(c->x_scale) == 1.0 && cimag(c->x_scale) == 0.0 && c->x_shift == 0.0) {
        ni_ac_prepare(c);
        if (c->ac) {
            feclearexcept(FE_OVERFLOW);
            double _Complex z;
            bool ok = autocompiled_eval_complex(c->ac, &x, &z)
                      && isfinite(creal(z)) && isfinite(cimag(z));
            bool over = fetestexcept(FE_OVERFLOW) != 0;
            if (ok) { *v = z; return 1; }
            if (over) return -1;
        }
    }
    return ni_sample_machine(c, x, v) ? 1 : 0;
}

/* False, with NIntegrate::inumr, when the integrand has no numeric value at
 * two interior points of [a, b] (an unknown function, a broken interpolant). */
bool ni_check_numeric(Expr* body, const char* var, double a, double b,
                      NiContext* cx) {
    NiBind bind;
    ni_bind_snapshot(&bind, var);
    NiCtx ctx;
    ni_ctx_init(&ctx, body, &bind, numeric_machine_spec(), cx);
    const double fr[2] = { 0.3819660112501051, 0.6180339887498949 };
    bool numeric = false;
    for (int i = 0; i < 2 && !numeric; i++) {
        Expr* num = ni_eval_at(&ctx, expr_new_real(a + fr[i] * (b - a)));
        double _Complex v;
        if (num && (ni_to_complex(num, &v) || ni_beyond_double(num))) numeric = true;
        expr_free(num);
    }
    ni_bind_restore(&bind);
    if (!numeric)
        ni_warn("inumr", "the integrand has evaluated to non-numerical values "
                "for all sampling points in the region with boundaries {{%.17g, %.17g}}.",
                a, b);
    return numeric;
}
