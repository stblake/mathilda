/*
 * nint_finite_mp.c -- NIntegrate: finite real ranges at WorkingPrecision (MPFR rules, endpoint layers and singularities).
 *
 * Part of the NIntegrate implementation (see nint.c and nint_internal.h).
 */

#include "nint_internal.h"
#include <math.h>
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#ifdef USE_MPFR
/* The working-precision value of the real endpoint whose double is d: the
 * spec node that rounds to d, numericalised at o->bits, else d itself (an
 * endpoint the driver made, such as an Exclusions split point).  Taking 2 Pi
 * as its double cut ~2.4e-16 off the period, a 5e-15 relative error in a
 * periodic integral at any WorkingPrecision.
 *
 * A node matches d when EITHER of its doubles does: the correctly rounded one
 * (mpfr_get_d of the working-precision value; the convention of the exact
 * interior singular points, ni_interior_singular_points) or its machine
 * numericalisation, which is how the driver made d from the spec in the first
 * place (ni_num_endpoint).  The two differ whenever the machine evaluation of
 * a nested exact constant is not correctly rounded -- Log[2 + Sqrt[3]] rounds
 * 2 + Sqrt[3] before the Log and lands one ulp off -- and matching on the
 * correctly rounded double alone then fell through to d itself: the range was
 * integrated over a machine endpoint (16 digits) while the result carried the
 * working precision. */
void ni_endpoint_mpfr(const NiOpts* o, double d, mpfr_t out) {
    mpfr_set_d(out, d, MPFR_RNDN);
    if (!o->spec_nodes) return;
    NumericSpec sp; sp.mode = NUMERIC_MODE_MPFR; sp.bits = o->bits;
    mpfr_t re, im;
    mpfr_inits2(o->bits, re, im, (mpfr_ptr)0);
    for (size_t i = 0; i < o->spec_nnodes; i++) {
        Expr* ev = eval_and_free(expr_copy(o->spec_nodes[i]));
        Expr* num = ev ? numericalize(ev, sp) : NULL;
        bool inexact, hit = false;
        if (num && get_approx_mpfr(num, re, im, &inexact) && mpfr_zero_p(im)
            && mpfr_number_p(re)) {
            double cr = mpfr_get_d(re, MPFR_RNDN), md = NAN;
            Expr* mn = numericalize(ev, numeric_machine_spec());
            if (mn && !ni_to_double_real(mn, &md)) md = NAN;
            expr_free(mn);
            if (cr == d || md == d) {
                mpfr_set(out, re, MPFR_RNDN); hit = true;
            } else if (cr == -d || md == -d) {              /* reflected range */
                mpfr_neg(out, re, MPFR_RNDN); hit = true;
            }
            /* An exact endpoint that came back short of the working precision
             * must not let the result claim it.  Short either visibly (fewer
             * bits) or as a machine double padded to the working precision
             * (a head whose N rule only has a machine value): an exact
             * irrational never has a working-precision value that is exactly
             * a double, so a non-rational exact node whose value fits in 53
             * bits was rounded to one on the way. */
            if (hit && !internal_contains_inexact(ev)) {
                long nb = numeric_min_inexact_bits(num);
                if (!is_rational_like(ev) && !mpfr_zero_p(re)
                    && mpfr_min_prec(re) <= 53)
                    nb = 53;
                if (nb > 0 && nb < o->target_bits
                    && (o->cx->endpoint_bits == 0 || nb < o->cx->endpoint_bits))
                    o->cx->endpoint_bits = nb;
            }
        }
        expr_free(num);
        expr_free(ev);
        if (hit) break;
    }
    mpfr_clears(re, im, (mpfr_ptr)0);
}

/* ------------------------------------------------------------------ *
 *  Endpoint boundary layers at WorkingPrecision                       *
 * ------------------------------------------------------------------ *
 *
 * An integrand that climbs by many orders of magnitude into one endpoint
 * (x^x^x on [1, 6] gains 36000 decades, almost all within 1e-5 of x = 6) puts
 * its whole mass in a layer far thinner than the interval.  tanh-sinh does
 * cluster nodes at the endpoint, but in its t variable the layer becomes a
 * double-exponentially sharp step, and resolving that step to 100 digits took
 * step h = 1/512: 10575 samples.
 *
 * The layer is graded instead.  From the midpoint the distance to the endpoint
 * is divided by 16 while log2|f| keeps rising by more than 4 per step (faster
 * than any integrable power singularity, whose rise is < 4 per step); each
 * such point is a breakpoint, the last one sitting where the integrand has
 * become flat on its own scale.  Every piece then holds an integrand that is
 * analytic and changes smoothly on the piece's own length: Clenshaw-Curtis
 * resolves it in 33-257 nested Chebyshev points (tanh-sinh, which needs ~350
 * at 120 digits even for Exp[-u] on [0, 1], is the fallback for a piece still
 * too steep).  The pieces are integrated from the endpoint inwards and each
 * later piece stops once it is below reltol of the running total (an absolute
 * tolerance), so the far pieces, negligible by hundreds of digits, settle at
 * the coarsest level.  100 digits of x^x^x on [1, 6]: 1150 samples, was
 * 10575.  Returns false (nothing written) when no layer is detected. */
#define NI_LAYER_MAX_STEPS 60
#define NI_LAYER_SHIFT 4   /* distance ratio 2^4 per step; rise threshold 4 bits */

static double ni_mpfr_log2f(NiCtx* ctx, const mpfr_t x, mpfr_t vr, mpfr_t vi) {
    if (!ni_sample_mpfr(ctx, x, vr, vi)) return NAN;
    return de_mpfr_log2_l1(vr, vi);
}

static bool ni_mpfr_graded(NiCtx* ctx, const mpfr_t am, const mpfr_t bm,
                           const NiOpts* o, mpfr_t re, mpfr_t im,
                           double* abserr, bool* conv) {
    long bits = o->bits;
    mpfr_t span, half, mid, vr, vi;
    mpfr_inits2(bits, span, half, mid, vr, vi, (mpfr_ptr)0);
    mpfr_sub(span, bm, am, MPFR_RNDN);
    mpfr_div_2ui(half, span, 1, MPFR_RNDN);
    mpfr_add(mid, am, half, MPFR_RNDN);

    /* Breakpoints toward the steeper endpoint, nearest the midpoint first. */
    mpfr_t pts[NI_LAYER_MAX_STEPS];
    int npts = 0, side = 0;
    double lpeak = -INFINITY;
    double lmid = ni_mpfr_log2f(ctx, mid, vr, vi);
    for (int sd = 1; sd >= -1 && !isnan(lmid); sd -= 2) {
        mpfr_t d, x, cand[NI_LAYER_MAX_STEPS];
        mpfr_inits2(bits, d, x, (mpfr_ptr)0);
        mpfr_set(d, half, MPFR_RNDN);
        double lprev = lmid;
        int k = 0;
        /* sum of log2(rise_i / rise_{i+1}) over the steps: a layer's rise
         * c d (15/16) shrinks 16-fold per step, a power law's is constant */
        double rise_prev = 0.0, lratio = 0.0;
        while (k < NI_LAYER_MAX_STEPS) {
            mpfr_div_2ui(d, d, NI_LAYER_SHIFT, MPFR_RNDN);
            if (sd > 0) mpfr_sub(x, bm, d, MPFR_RNDN);
            else        mpfr_add(x, am, d, MPFR_RNDN);
            if (mpfr_equal_p(x, sd > 0 ? bm : am)) break;
            double l = ni_mpfr_log2f(ctx, x, vr, vi);
            if (isnan(l) || !(l - lprev > (NI_LAYER_SHIFT))) break;
            if (k > 0) lratio += log2(rise_prev / (l - lprev));
            rise_prev = l - lprev;
            mpfr_init2(cand[k], bits);
            mpfr_set(cand[k], x, MPFR_RNDN);
            k++;
            lprev = l;
        }
        /* A rise that stays (about) constant step after step is a power law
         * |x - c|^p, p <= -1, cut off at a small distance eps: the near-pole
         * 1/(eps^2 + x^2).  That is a scale feature of width ~1 in the log of
         * the distance, which the recentred rule (ni_mpfr_rc) takes
         * in ~250 samples, where these pieces need up to 257 Chebyshev points
         * each across log16(1/eps) of them.  Only a rise that keeps shrinking
         * (mean ratio >= 4 a step) is a layer. */
        if (k >= 2 && lratio / (k - 1) < 2.0) {
            for (int i = 0; i < k; i++) mpfr_clear(cand[i]);
            k = 0;
        }
        if (k >= 2 && lprev > lpeak) {
            for (int i = 0; i < npts; i++) mpfr_clear(pts[i]);
            for (int i = 0; i < k; i++) {
                mpfr_init2(pts[i], bits);
                mpfr_set(pts[i], cand[i], MPFR_RNDN);
            }
            npts = k; side = sd; lpeak = lprev;
        }
        for (int i = 0; i < k; i++) mpfr_clear(cand[i]);
        mpfr_clears(d, x, (mpfr_ptr)0);
    }
    if (npts == 0) {
        mpfr_clears(span, half, mid, vr, vi, (mpfr_ptr)0);
        return false;
    }

    /* Pieces from the layered endpoint inwards: [pts[K-1], end], [pts[K-2],
     * pts[K-1]], ..., [mid, pts[0]], [far end, mid] (mirrored for side < 0). */
    double reltol = ni_mpfr_reltol(o);
    int levels = ni_mpfr_levels(o);
    mpfr_t lo, hi, pr, pi, tol;
    mpfr_inits2(bits, lo, hi, pr, pi, tol, (mpfr_ptr)0);
    mpfr_set_zero(re, 1); mpfr_set_zero(im, 1);
    bool all = true;
    double err = 0.0;
    CcCache* cc = ccquad_cache_new(bits);
    for (int i = npts; i >= -1; i--) {
        /* inner point of the piece, toward the far end (i = -1: the far end) */
        mpfr_srcptr far_end = (side > 0) ? am : bm, near_end = (side > 0) ? bm : am;
        mpfr_srcptr inner = (i >= 1) ? pts[i - 1] : (i == 0 ? mid : far_end);
        mpfr_srcptr outer = (i == npts) ? near_end : (i >= 0 ? pts[i] : mid);
        if (side > 0) { mpfr_set(lo, inner, MPFR_RNDN); mpfr_set(hi, outer, MPFR_RNDN); }
        else          { mpfr_set(lo, outer, MPFR_RNDN); mpfr_set(hi, inner, MPFR_RNDN); }
        mpfr_srcptr at = NULL;
        if (i < npts) {
            mpfr_hypot(tol, re, im, MPFR_RNDN);
            mpfr_mul_d(tol, tol, reltol / 16.0, MPFR_RNDN);
            if (!mpfr_zero_p(tol)) at = tol;
        }
        double perr;
        /* Clenshaw-Curtis for the smooth piece; tanh-sinh where the piece is
         * still too steep for 256 Chebyshev points */
        if (!ccquad_mpfr(ni_sample_mpfr, ctx, lo, hi, bits, reltol, at, cc,
                         pr, pi, &perr)
            && !denint_tanhsinh_mpfr_abs(ni_sample_mpfr, ctx, lo, hi, bits, reltol,
                                         at, levels, pr, pi, &perr))
            all = false;
        if (!mpfr_number_p(pr) || !mpfr_number_p(pi)) { all = false; break; }
        mpfr_add(re, re, pr, MPFR_RNDN);
        mpfr_add(im, im, pi, MPFR_RNDN);
        err += perr;
    }
    ccquad_cache_free(cc);
    for (int i = 0; i < npts; i++) mpfr_clear(pts[i]);
    mpfr_clears(span, half, mid, vr, vi, lo, hi, pr, pi, tol, (mpfr_ptr)0);
    *abserr = err;
    *conv = all;
    return true;
}

/* ------------------------------------------------------------------ *
 *  Strong algebraic endpoint singularities at WorkingPrecision         *
 * ------------------------------------------------------------------ *
 *
 * f ~ C |x - a|^p with -1 < p << 0 keeps a share ~ d^(1+p) of its integral
 * within distance d of the endpoint: for x^(-999/1000) E^-x on [0, 1] half of
 * the integral lies below x = 10^-301 and a tenth below 10^-1000.  No rule
 * that samples x can reach that (tanh-sinh's nodes stop near 10^-150 at 40
 * digits, a double stops at 10^-308), so the singular power is mapped away:
 * x = a + span u^(1/q), q = 1 + p, turns f dx into a function of u that is
 * regular at u = 0 (f(x) span u^(1/q - 1)/q -> C span^q/q), and tanh-sinh
 * integrates that.  p is read off log2|f| at three distances 2^-k1 span >
 * 2^-k2 span > 2^-k3 span from the endpoint (consistent slopes required), so
 * only a clean power law qualifies; an inexact p leaves a mild u^(p - p')
 * remainder, which tanh-sinh absorbs. */
typedef struct {
    NiCtx*      c;
    mpfr_srcptr end;    /* the singular endpoint                         */
    mpfr_srcptr span;   /* b - a                                         */
    int         side;   /* +1: endpoint a (x = a + ...), -1: endpoint b  */
    mpfr_t      invq;   /* 1/q                                           */
    mpfr_t      jac;    /* span/q                                        */
    mpfr_t      x, w;   /* scratch                                       */
} NiPowMap;

static bool ni_sample_powmap(void* vctx, const mpfr_t u, mpfr_t out_re, mpfr_t out_im) {
    NiPowMap* m = (NiPowMap*)vctx;
    if (mpfr_sgn(u) <= 0) return false;
    mpfr_pow(m->w, u, m->invq, MPFR_RNDN);               /* u^(1/q) */
    /* Next to a non-zero endpoint the abscissa carries the extra bits that
     * keep its distance from the endpoint exact (1 - u^10 at 164 bits would
     * leave 1 - x with only 164 - 33 log2(1/u) good bits, and the singular
     * factor (1 - x)^p turns that into noise); the integrand then sees the
     * true distance whatever precision it computes at. */
    mpfr_prec_t xp = mpfr_get_prec(m->w);
    if (!mpfr_zero_p(m->end) && mpfr_regular_p(m->w)) {
        long gap = (long)mpfr_get_exp(m->end)
                 - ((long)mpfr_get_exp(m->w) + (long)mpfr_get_exp(m->span));
        if (gap > 0) xp += (mpfr_prec_t)gap + 8;
        /* Capped at 8x the working precision: a node closer than that to the
         * endpoint is dropped (tail truncation), as every sampled rule drops
         * the abscissae that round onto a singular endpoint. */
        if (xp > 8 * mpfr_get_prec(m->w)) xp = 8 * mpfr_get_prec(m->w);
    }
    mpfr_set_prec(m->x, xp);
    mpfr_mul(m->x, m->w, m->span, MPFR_RNDN);
    if (m->side > 0) mpfr_add(m->x, m->end, m->x, MPFR_RNDN);
    else             mpfr_sub(m->x, m->end, m->x, MPFR_RNDN);
    if (mpfr_equal_p(m->x, m->end)) return false;         /* below the precision */
    if (!ni_sample_mpfr(m->c, m->x, out_re, out_im)) return false;
    mpfr_div(m->w, m->w, u, MPFR_RNDN);                   /* u^(1/q - 1) */
    mpfr_mul(m->w, m->w, m->jac, MPFR_RNDN);
    mpfr_mul(out_re, out_re, m->w, MPFR_RNDN);
    mpfr_mul(out_im, out_im, m->w, MPFR_RNDN);
    return true;
}

/* The power p of a clean |x - end|^p law at an endpoint, read off log|f| at
 * three distances (in MPFR: the slope must be good to the working precision,
 * since an error e in q = 1 + p leaves a factor u^(e/q) in the mapped
 * integrand); false when the two slopes disagree (not a power law there) or a
 * probe fails. */
static bool ni_mpfr_endpoint_power(NiCtx* ctx, mpfr_srcptr end, mpfr_srcptr span,
                                   int side, long bits, mpfr_t p_out) {
    /* the probes must stay representable next to a non-zero endpoint */
    long room = bits - 8;
    if (!mpfr_zero_p(end))
        room = bits - 8 - ((long)mpfr_get_exp(end) - (long)mpfr_get_exp(span));
    long k3 = room < 240 ? room : 240;
    if (k3 < 48) return false;
    long ks[3] = { k3 / 4, k3 / 2, k3 };
    mpfr_t x, vr, vi, l[3], s1, s2;
    mpfr_inits2(bits, x, vr, vi, l[0], l[1], l[2], s1, s2, (mpfr_ptr)0);
    bool ok = true;
    for (int i = 0; i < 3 && ok; i++) {
        mpfr_div_2si(x, span, ks[i], MPFR_RNDN);
        if (side > 0) mpfr_add(x, end, x, MPFR_RNDN); else mpfr_sub(x, end, x, MPFR_RNDN);
        if (!ni_sample_mpfr(ctx, x, vr, vi)) { ok = false; break; }
        mpfr_hypot(vr, vr, vi, MPFR_RNDN);
        if (!mpfr_regular_p(vr)) { ok = false; break; }
        mpfr_log2(l[i], vr, MPFR_RNDN);
    }
    if (ok) {
        mpfr_sub(s1, l[1], l[0], MPFR_RNDN);
        mpfr_div_si(s1, s1, -(ks[1] - ks[0]), MPFR_RNDN);   /* p from probes 0, 1 */
        mpfr_sub(s2, l[2], l[1], MPFR_RNDN);
        mpfr_div_si(s2, s2, -(ks[2] - ks[1]), MPFR_RNDN);   /* p from probes 1, 2 */
        double p1 = mpfr_get_d(s1, MPFR_RNDN), p2 = mpfr_get_d(s2, MPFR_RNDN);
        ok = fabs(p1 - p2) <= 1e-3 * (1.0 + fabs(p2));
        if (ok) mpfr_set(p_out, s2, MPFR_RNDN);
    }
    mpfr_clears(x, vr, vi, l[0], l[1], l[2], s1, s2, (mpfr_ptr)0);
    return ok;
}

static bool ni_mpfr_powsing(NiCtx* ctx, const mpfr_t am, const mpfr_t bm,
                            const NiOpts* o, mpfr_t re, mpfr_t im,
                            double* abserr, bool* conv) {
    long bits = o->bits;
    mpfr_t span;
    mpfr_init2(span, bits);
    mpfr_sub(span, bm, am, MPFR_RNDN);
    bool done = false;
    for (int side = 1; side >= -1 && !done; side -= 2) {
        mpfr_t pm;
        mpfr_init2(pm, bits);
        if (!ni_mpfr_endpoint_power(ctx, side > 0 ? am : bm, span, side, bits, pm)) {
            mpfr_clear(pm);
            continue;
        }
        double p = mpfr_get_d(pm, MPFR_RNDN);
        if (!(p < -0.5 && p > -1.0)) { mpfr_clear(pm); continue; }
        NiPowMap m;
        m.c = ctx; m.end = side > 0 ? am : bm; m.span = span; m.side = side;
        mpfr_inits2(bits, m.invq, m.jac, m.x, m.w, (mpfr_ptr)0);
        mpfr_add_ui(m.invq, pm, 1, MPFR_RNDN);               /* q */
        mpfr_clear(pm);
        mpfr_div(m.jac, span, m.invq, MPFR_RNDN);            /* span/q */
        mpfr_ui_div(m.invq, 1, m.invq, MPFR_RNDN);           /* 1/q */
        mpfr_t u0, u1;
        mpfr_inits2(bits, u0, u1, (mpfr_ptr)0);
        mpfr_set_ui(u0, 0, MPFR_RNDN);
        mpfr_set_ui(u1, 1, MPFR_RNDN);
        *conv = denint_tanhsinh_mpfr(ni_sample_powmap, &m, u0, u1, bits,
                                     ni_mpfr_reltol(o), ni_mpfr_levels(o),
                                     re, im, abserr);
        /* side < 0: x = b - span u^(1/q) runs from b to a as u goes 0 -> 1,
         * and dx = -(span/q) u^(1/q-1) du, so the orientation cancels */
        mpfr_clears(u0, u1, m.invq, m.jac, m.x, m.w, (mpfr_ptr)0);
        done = mpfr_number_p(re) && mpfr_number_p(im);
    }
    mpfr_clear(span);
    return done;
}

/* The integrand as the machine-precision geometry samplers of the MPFR
 * rules see it: every arbitrary-precision number replaced by its double (a
 * new tree; NULL when there is none, and `e` itself serves).  The zero
 * finder and the endpoint probe need a few digits, but a 60-digit parameter
 * (a = SetPrecision[0.64, 60] in x^a Sin[a/(2 - x)], an optimiser's
 * iterate) made each of their samples an MPFR evaluation through the
 * interpreter, and the 50-digit integral 70 times slower than with a = 16/25.
 * Nothing under a holding head is touched. */
static Expr* ni_machine_twin(const Expr* e) {
    if (!e) return NULL;
    if (e->type == EXPR_MPFR) return expr_new_real(mpfr_get_d(e->data.mpfr, MPFR_RNDN));
    if (e->type != EXPR_FUNCTION) return NULL;
    const Expr* h = e->data.function.head;
    /* The inner integral of an iterated integral at WorkingPrecision: its
     * machine twin is the same integral at machine precision (the precision
     * options dropped).  A geometry sample needs only a few digits, and each
     * one used to be a whole inner integral at the working precision: the
     * outer rule's oscillation and feature probes alone cost hundreds of
     * 60-digit inner integrals of a 2-D lattice Green's function. */
    if (h->type == EXPR_SYMBOL && h->data.symbol.name == SYM_NIntegrate) {
        size_t n = e->data.function.arg_count, m = 0;
        Expr** a = malloc(sizeof(Expr*) * (n ? n : 1));
        if (!a) return NULL;
        for (size_t i = 0; i < n; i++) {
            const Expr* r = e->data.function.args[i];
            bool prec_opt = i > 0 && r->type == EXPR_FUNCTION && r->data.function.arg_count == 2
                && r->data.function.head->type == EXPR_SYMBOL
                && (r->data.function.head->data.symbol.name == SYM_Rule
                    || r->data.function.head->data.symbol.name == SYM_RuleDelayed)
                && r->data.function.args[0]->type == EXPR_SYMBOL
                && (r->data.function.args[0]->data.symbol.name == SYM_WorkingPrecision
                    || r->data.function.args[0]->data.symbol.name == SYM_PrecisionGoal
                    || r->data.function.args[0]->data.symbol.name == SYM_AccuracyGoal);
            if (!prec_opt) a[m++] = expr_copy((Expr*)r);
        }
        if (m == n) {
            for (size_t i = 0; i < m; i++) expr_free(a[i]);
            free(a);
            return NULL;
        }
        Expr* out = expr_new_function(expr_copy((Expr*)h), a, m);
        free(a);
        return out;
    }
    if (h->type == EXPR_SYMBOL) {
        uint32_t at = symtab_get_def(h->data.symbol.name)->attributes;
        if (at & (ATTR_HOLDALL | ATTR_HOLDFIRST | ATTR_HOLDREST | ATTR_HOLDALLCOMPLETE))
            return NULL;
    }
    size_t n = e->data.function.arg_count;
    Expr** a = NULL;
    for (size_t i = 0; i < n; i++) {
        Expr* y = ni_machine_twin(e->data.function.args[i]);
        if (y && !a) {
            a = malloc(sizeof(Expr*) * n);
            for (size_t k = 0; k < i; k++) a[k] = expr_copy((Expr*)e->data.function.args[k]);
        }
        if (a) a[i] = y ? y : expr_copy((Expr*)e->data.function.args[i]);
    }
    if (!a) return NULL;
    Expr* out = expr_new_function(expr_copy((Expr*)h), a, n);
    free(a);
    return out;
}

/* A machine geometry context for an MPFR rule: the machine spec, no endpoint
 * guard, the machine twin of the body (held in *twin, freed by the caller
 * with ni_geom_done) and the compiled fast path. */
static void ni_geom_ctx(NiCtx* g, const NiCtx* ctx, Expr** twin) {
    *g = *ctx;
    *twin = ni_machine_twin(ctx->body);
    ni_ctx_rebody(g, *twin ? *twin : ctx->body);
    g->spec = numeric_machine_spec();
    g->gd_on = false;
    g->ac_enabled = true;
}

static void ni_geom_done(NiCtx* g, Expr* twin) {
    autocompiled_free(g->ac);
    autocompiled_free(g->ac_prec);
    g->ac = NULL; g->ac_prec = NULL;
    expr_free(twin);
}

/* ------------------------------------------------------------------ *
 *  Oscillatory endpoint singularities at WorkingPrecision              *
 * ------------------------------------------------------------------ *
 *
 * x^-1 Cos[Log[x]/x] on [0, 1] oscillates infinitely often as x -> 0 (with a
 * growing amplitude; the integral converges only conditionally).  No rule
 * that samples x resolves that: tanh-sinh, Clenshaw-Curtis and the graded
 * pieces each see an under-sampled oscillation, and the cascade returned
 * -0.1186 for the true 0.3234 at WorkingPrecision -> 60.  The machine path
 * has the right rule (ni_try_endpoint_sing): the exponential map
 * x = a + span e^-t spreads the singular endpoint over a half line, where the
 * oscillation becomes a sequence of lobes between successive zeros, each
 * integrated on its own and the partial sums extrapolated by Wynn's epsilon.
 * This is its MPFR counterpart (osc_integrate_mpfr): the zeros are located
 * with the machine sampler (a lobe boundary needs only a few digits, and
 * consecutive lobes share it, so the lobes tile the half line exactly), each
 * lobe is integrated at the working precision, and the extrapolated sum
 * decides convergence.  Once such an endpoint is detected this rule's result
 * is the answer: a rule that cannot see the oscillation cannot certify a
 * value either, so an extrapolation that does not settle is returned
 * unconverged (NIntegrate::accgl), never replaced by one of theirs.
 *
 * Detection (ni_osc_endpoint_probe) samples the guarded MPFR integrand, so
 * cancellation noise next to a removable singularity is not mistaken for an
 * oscillation. */
#define NI_OSE_PANELS   2000

typedef struct {
    NiCtx*      c;
    mpfr_srcptr end, span;
    int         side;
    mpfr_t      x, vr, vi;
} NiOseMpfrProbe;

static int ni_ose_mpfr_sign(void* vp, double d, int* sr, int* si) {
    NiOseMpfrProbe* q = (NiOseMpfrProbe*)vp;
    mpfr_set_d(q->x, d, MPFR_RNDN);
    mpfr_mul(q->x, q->x, q->span, MPFR_RNDN);
    if (q->side > 0) mpfr_add(q->x, q->end, q->x, MPFR_RNDN);
    else             mpfr_sub(q->x, q->end, q->x, MPFR_RNDN);
    if (!ni_sample_mpfr(q->c, q->x, q->vr, q->vi)) return 0;
    *sr = mpfr_sgn(q->vr); *si = mpfr_sgn(q->vi);
    return 1;
}

/* *gaveup: the verdict-less give-up of the probe that decided (the machine
 * probe when it found nothing, else the MPFR one); see ni_osc_endpoint_machine. */
static bool ni_mpfr_osc_endpoint(NiCtx* ctx, mpfr_srcptr end, mpfr_srcptr span,
                                 int side, long bits, bool* gaveup) {
    *gaveup = false;
    /* the deep shell must stay representable next to a non-zero endpoint */
    if (!mpfr_zero_p(end)
        && (long)mpfr_get_exp(end) - (long)mpfr_get_exp(span) > bits - 48)
        return false;
    /* Machine samples first, MPFR to confirm: an MPFR sample next to the
     * endpoint can cost without bound (Cos[Exp[1/x]] at x = 10^-11 asks for
     * the cosine of a number with 10^11 integer bits), where the double
     * overflows at once and declines. */
    NiCtx gm; Expr* twin;
    ni_geom_ctx(&gm, ctx, &twin);
    double ed = mpfr_get_d(end, MPFR_RNDN), sd = mpfr_get_d(span, MPFR_RNDN);
    bool mhit = side > 0 ? ni_osc_endpoint_machine(&gm, ed, ed + sd, +1, gaveup)
                         : ni_osc_endpoint_machine(&gm, ed - sd, ed, -1, gaveup);
    ni_geom_done(&gm, twin);
    if (!mhit) return false;
    NiOseMpfrProbe q;
    q.c = ctx; q.end = end; q.span = span; q.side = side;
    mpfr_inits2(bits, q.x, q.vr, q.vi, (mpfr_ptr)0);
    bool hit = ni_osc_endpoint_probe(ni_ose_mpfr_sign, &q, gaveup);
    mpfr_clears(q.x, q.vr, q.vi, (mpfr_ptr)0);
    return hit;
}

/* The exponential endpoint map in MPFR: t >= 0 -> x = end + side span e^-t,
 * dx = span e^-t dt in both orientations (see ni_try_endpoint_sing). */
typedef struct {
    NiCtx*      c;
    mpfr_srcptr end, span;
    int         side;
    mpfr_t      off, x;   /* scratch */
} NiExpMap;

static bool ni_sample_expmap(void* vctx, const mpfr_t t, mpfr_t out_re, mpfr_t out_im) {
    NiExpMap* m = (NiExpMap*)vctx;
    if (mpfr_sgn(t) < 0) return false;
    mpfr_neg(m->off, t, MPFR_RNDN);
    mpfr_exp(m->off, m->off, MPFR_RNDN);
    mpfr_mul(m->off, m->off, m->span, MPFR_RNDN);          /* span e^-t */
    if (!mpfr_regular_p(m->off)) return false;
    /* as ni_sample_powmap: extra bits keep the distance to a non-zero
     * endpoint exact, capped at 8x the working precision */
    mpfr_prec_t wp = mpfr_get_prec(m->off), xp = wp;
    if (!mpfr_zero_p(m->end)) {
        long gap = (long)mpfr_get_exp(m->end) - (long)mpfr_get_exp(m->off);
        if (gap > 0) xp += (mpfr_prec_t)gap + 8;
        if (xp > 8 * wp) xp = 8 * wp;
    }
    mpfr_set_prec(m->x, xp);
    if (m->side > 0) mpfr_add(m->x, m->end, m->off, MPFR_RNDN);
    else             mpfr_sub(m->x, m->end, m->off, MPFR_RNDN);
    if (mpfr_equal_p(m->x, m->end)) return false;
    if (!ni_sample_mpfr(m->c, m->x, out_re, out_im)) return false;
    mpfr_mul(out_re, out_re, m->off, MPFR_RNDN);
    mpfr_mul(out_im, out_im, m->off, MPFR_RNDN);
    return true;
}

/* One piece [end, end + span] (side > 0) or [end - span, end] (side < 0)
 * whose endpoint `end` is the oscillatory singularity, added to (re, im).
 * Returns whether the extrapolation settled; *any whether a lobe was
 * integrated at all (no oscillation geometry found: nothing is added). */
static bool ni_mpfr_oscsing_piece(NiCtx* ctx, mpfr_srcptr end, mpfr_srcptr span,
                                  int side, const NiOpts* o, mpfr_t re, mpfr_t im,
                                  double* abserr, bool* any) {
    long bits = o->bits;
    NiCtx g; Expr* twin;                /* geometry: machine samples, same map */
    ni_geom_ctx(&g, ctx, &twin);
    g.map_mode = side > 0 ? NI_MAP_EXP_LO : NI_MAP_EXP_HI;
    g.end_a = mpfr_get_d(end, MPFR_RNDN);
    g.span = mpfr_get_d(span, MPFR_RNDN);
    NiExpMap m;
    /* The lobe samples bypass the endpoint cancellation guard: the map keeps
     * the distance to the endpoint exact by construction (the abscissa
     * carries the extra bits), and the guard, built for the affine nodes,
     * declined samples of an integrand with an inexact parameter there
     * (x^a Sin[a/(2 - x)] with a 60-digit a), leaving their zeros at double
     * precision and the extrapolation floored at 1e-33 for all 2000 lobes. */
    NiCtx cl = *ctx;
    cl.gd_on = false;
    m.c = &cl; m.end = end; m.span = span; m.side = side;
    mpfr_inits2(bits, m.off, m.x, (mpfr_ptr)0);
    mpfr_t pr, pi;
    mpfr_inits2(bits, pr, pi, (mpfr_ptr)0);
    double perr = INFINITY;
    bool conv = osc_integrate_mpfr(ni_sample_machine, &g, ni_sample_expmap, &m,
                                   0.0, bits, ni_mpfr_reltol(o), NI_OSE_PANELS,
                                   ni_mpfr_levels(o), pr, pi, &perr);
    *any = (isfinite(perr) || !mpfr_zero_p(pr) || !mpfr_zero_p(pi))
        && mpfr_number_p(pr) && mpfr_number_p(pi);
    if (*any) {
        mpfr_add(re, re, pr, MPFR_RNDN);
        mpfr_add(im, im, pi, MPFR_RNDN);
        *abserr += perr;
    } else {
        conv = false;
    }
    mpfr_clears(pr, pi, m.off, m.x, (mpfr_ptr)0);
    ni_geom_done(&g, twin);
    return conv;
}

/* The phase-coordinate rule at WorkingPrecision (see ni_try_phase_coord).
 * The half line runs in w = v - v0 >= 0, v0 = s g(x0) taken at the working
 * precision, so w = 0 is the split point x0 (a double) exactly and the rest
 * [x0, other end] is an ordinary finite piece.  The lobe geometry is the
 * machine phase map's, on the integrand's machine twin; a lobe sample inverts
 * the phase at the working precision by Newton's method from the machine
 * inverse (16 digits, doubling per step). */
typedef struct {
    NiPhaseMap* pm;          /* machine phase map (geometry, start points)  */
    double v0d;              /* v0 as a double, for the geometry samples    */
    NiCtx cg, cgp, camp;     /* MPFR contexts: phase, derivative, amplitude */
    mpfr_srcptr v0;
    long bits;
    mpfr_t v, x, step, gr, gi, dr, di, ar, ai, k;
} NiPhaseMapMp;

static bool ni_pmm_geo(void* vp, double w, double _Complex* out) {
    NiPhaseMapMp* q = (NiPhaseMapMp*)vp;
    return ni_pm_sample(q->pm, q->v0d + w, out);
}

static bool ni_pmm_sample(void* vp, const mpfr_t w, mpfr_t out_re, mpfr_t out_im) {
    NiPhaseMapMp* q = (NiPhaseMapMp*)vp;
    NiPhaseMap* pm = q->pm;
    if (mpfr_sgn(w) < 0) return false;
    mpfr_add(q->v, q->v0, w, MPFR_RNDN);
    double d;
    if (!ni_pm_invert(pm, mpfr_get_d(q->v, MPFR_RNDN), &d)) return false;
    mpfr_set_d(q->x, pm->end + pm->side * d, MPFR_RNDN);
    /* Newton on s g(x) = v: x -= (s g - v) / (s g') */
    bool done = false;
    for (int it = 0; it < 12 && !done; it++) {
        if (!ni_sample_mpfr(&q->cg, q->x, q->gr, q->gi)
            || !ni_sample_mpfr(&q->cgp, q->x, q->dr, q->di)
            || mpfr_zero_p(q->dr)) return false;
        if (pm->s < 0) { mpfr_neg(q->gr, q->gr, MPFR_RNDN); mpfr_neg(q->dr, q->dr, MPFR_RNDN); }
        mpfr_sub(q->step, q->gr, q->v, MPFR_RNDN);
        mpfr_div(q->step, q->step, q->dr, MPFR_RNDN);
        mpfr_sub(q->x, q->x, q->step, MPFR_RNDN);
        done = mpfr_zero_p(q->step) || mpfr_zero_p(q->x)
            || (long)mpfr_get_exp(q->x) - (long)mpfr_get_exp(q->step) > q->bits - 4;
    }
    if (!done) return false;
    if (!ni_sample_mpfr(&q->cgp, q->x, q->dr, q->di) || mpfr_zero_p(q->dr)
        || !ni_sample_mpfr(&q->camp, q->x, q->ar, q->ai)) return false;
    mpfr_abs(q->dr, q->dr, MPFR_RNDN);
    /* K(u), u = s v */
    if (pm->kind == LEVIN_KERNEL_COS) mpfr_cos(q->k, q->v, MPFR_RNDN);
    else {
        mpfr_sin(q->k, q->v, MPFR_RNDN);
        if (pm->s < 0) mpfr_neg(q->k, q->k, MPFR_RNDN);
    }
    mpfr_mul(out_re, q->ar, q->k, MPFR_RNDN);
    mpfr_mul(out_im, q->ai, q->k, MPFR_RNDN);
    mpfr_div(out_re, out_re, q->dr, MPFR_RNDN);
    mpfr_div(out_im, out_im, q->dr, MPFR_RNDN);
    return mpfr_number_p(out_re) && mpfr_number_p(out_im);
}


/* Returns 1 with the result in (re, im) (*conv the verdict), else 0 (the
 * rule does not apply; nothing written).  `side` as ni_try_phase_coord; a, b
 * the doubles of the range. */
static int ni_mpfr_phase_coord(NiCtx* ctx, double a, double b, int side,
                               const NiOpts* o, mpfr_t re, mpfr_t im,
                               double* abserr, bool* conv) {
    if (o->method != NI_AUTO || !(b > a) || ctx->map_mode != NI_MAP_AFFINE
        || creal(ctx->x_scale) != 1.0 || cimag(ctx->x_scale) != 0.0
        || ctx->x_shift != 0.0) return 0;
    long bits = o->bits;
    NiCtx gm; Expr* twin;
    ni_geom_ctx(&gm, ctx, &twin);
    NiPhaseMap pm;
    int out = 0;
    if (!ni_pm_setup(&gm, a, b, side, &pm)) { ni_geom_done(&gm, twin); return 0; }
    LevinKernel kmp; Expr *gmp = NULL, *gpmp = NULL, *ampmp = NULL;
    if ((pm.kind == LEVIN_KERNEL_COS || pm.kind == LEVIN_KERNEL_SIN)
        && ni_pm_detect(ctx->body, ctx->bind->name, &kmp, &gmp, &gpmp, &ampmp)) {
        if (kmp == pm.kind) {
            NiPhaseMapMp q;
            q.pm = &pm; q.bits = bits;
            q.cg = *ctx;   ni_ctx_rebody(&q.cg, gmp);
            q.cgp = *ctx;  ni_ctx_rebody(&q.cgp, gpmp);
            q.camp = *ctx; ni_ctx_rebody(&q.camp, ampmp);
            q.cg.gd_on = q.cgp.gd_on = q.camp.gd_on = false;
            q.cg.ac_enabled = q.cgp.ac_enabled = q.camp.ac_enabled = true;
            mpfr_inits2(bits, q.v, q.x, q.step, q.gr, q.gi, q.dr, q.di, q.ar, q.ai,
                        q.k, (mpfr_ptr)0);
            mpfr_t v0;
            mpfr_init2(v0, bits);
            double x0 = pm.end + side * pm.d0;
            mpfr_set_d(q.x, x0, MPFR_RNDN);
            if (ni_sample_mpfr(&q.cg, q.x, v0, q.gi) && mpfr_number_p(v0)) {
                if (pm.s < 0) mpfr_neg(v0, v0, MPFR_RNDN);
                q.v0 = v0;
                q.v0d = mpfr_get_d(v0, MPFR_RNDN);
                mpfr_t pr, pi;
                mpfr_inits2(bits, pr, pi, (mpfr_ptr)0);
                double perr = INFINITY;
                pm.dlast = pm.d0;
                bool c1 = osc_integrate_mpfr(ni_pmm_geo, &q, ni_pmm_sample, &q, 0.0,
                                             bits, ni_mpfr_reltol(o), NI_OSE_PANELS,
                                             ni_mpfr_levels(o), pr, pi, &perr);
                if (isfinite(perr) && mpfr_number_p(pr) && mpfr_number_p(pi)) {
                    mpfr_t rr, ri;
                    mpfr_inits2(bits, rr, ri, (mpfr_ptr)0);
                    double rerr = 0.0;
                    bool c2 = side > 0 ? ni_mpfr_finite(ctx, x0, b, o, rr, ri, &rerr)
                                       : ni_mpfr_finite(ctx, a, x0, o, rr, ri, &rerr);
                    if (mpfr_number_p(rr) && mpfr_number_p(ri)) {
                        mpfr_add(re, pr, rr, MPFR_RNDN);
                        mpfr_add(im, pi, ri, MPFR_RNDN);
                        *abserr = perr + rerr;
                        *conv = c1 && c2;
                        out = 1;
                    }
                    mpfr_clears(rr, ri, (mpfr_ptr)0);
                }
                mpfr_clears(pr, pi, (mpfr_ptr)0);
            }
            mpfr_clear(v0);
            mpfr_clears(q.v, q.x, q.step, q.gr, q.gi, q.dr, q.di, q.ar, q.ai, q.k,
                        (mpfr_ptr)0);
            NiCtx* cs[3] = { &q.cg, &q.cgp, &q.camp };
            for (int i = 0; i < 3; i++) {
                autocompiled_free(cs[i]->ac);
                autocompiled_free(cs[i]->ac_prec);
            }
        }
        expr_free(gmp); expr_free(gpmp); expr_free(ampmp);
    }
    ni_pm_teardown(&pm);
    ni_geom_done(&gm, twin);
    return out;
}

/* Returns -1 when neither endpoint is an oscillatory singularity (nothing
 * written), 0 when one is but no lobe could be integrated (nothing written;
 * the caller runs its cascade but must not trust its verdict), else 1 with
 * the result in (re, im) and the extrapolation's verdict in *conv.  With both
 * endpoints singular the range is split at its midpoint. */
static int ni_mpfr_oscsing(NiCtx* ctx, mpfr_srcptr am, mpfr_srcptr bm,
                           const NiOpts* o, mpfr_t re, mpfr_t im,
                           double* abserr, bool* conv) {
    long bits = o->bits;
    mpfr_t span, half;
    mpfr_inits2(bits, span, half, (mpfr_ptr)0);
    mpfr_sub(span, bm, am, MPFR_RNDN);
    /* an integrand that cannot oscillate has no oscillatory endpoint */
    if (ni_ctx_osc_free(ctx)) { mpfr_clears(span, half, (mpfr_ptr)0); return -1; }
    bool glo, ghi;
    bool lo = ni_mpfr_osc_endpoint(ctx, am, span, +1, bits, &glo);
    bool hi = ni_mpfr_osc_endpoint(ctx, bm, span, -1, bits, &ghi);
    int out = -1;
    /* the machine probe gave up at an end (its samples left the double
     * range): the phase-coordinate rule, when the phase is unbounded there */
    if (!lo && !hi && (glo || ghi)
        && ni_mpfr_phase_coord(ctx, mpfr_get_d(am, MPFR_RNDN), mpfr_get_d(bm, MPFR_RNDN),
                               glo ? +1 : -1, o, re, im, abserr, conv)) {
        mpfr_clears(span, half, (mpfr_ptr)0);
        return 1;
    }
    if (lo || hi) {
        mpfr_t sr, si;
        mpfr_inits2(bits, sr, si, (mpfr_ptr)0);
        mpfr_set_zero(sr, 1); mpfr_set_zero(si, 1);
        double err = 0.0;
        bool ok, any;
        if (lo && hi) {
            mpfr_div_2ui(half, span, 1, MPFR_RNDN);
            bool a2 = false;
            ok = ni_mpfr_oscsing_piece(ctx, am, half, +1, o, sr, si, &err, &any);
            if (any) ok = ni_mpfr_oscsing_piece(ctx, bm, half, -1, o, sr, si, &err, &a2) && ok;
            any = any && a2;
        } else if (lo) {
            ok = ni_mpfr_oscsing_piece(ctx, am, span, +1, o, sr, si, &err, &any);
        } else {
            ok = ni_mpfr_oscsing_piece(ctx, bm, span, -1, o, sr, si, &err, &any);
        }
        if (any) {
            mpfr_set(re, sr, MPFR_RNDN); mpfr_set(im, si, MPFR_RNDN);
            *abserr = err; *conv = ok;
            out = 1;
        } else {
            out = 0;
        }
        mpfr_clears(sr, si, (mpfr_ptr)0);
    }
    mpfr_clears(span, half, (mpfr_ptr)0);
    return out;
}

/* ------------------------------------------------------------------ *
 *  Narrow features at WorkingPrecision: the recentred DE rule          *
 * ------------------------------------------------------------------ *
 *
 * A narrow interior peak (exp(-x^2 - b/x^2), x^n e^-x), a near-pole
 * (a Lorentzian 1/((x - x0)^2 + eps^2)), or a scale feature next to an
 * endpoint (1/(eps^2 + x^2)) holds its mass where the standard DE rules are
 * coarse; the rule recentred on it (denint.h) resolves it in a few hundred
 * samples.  When one recentring does not settle -- a second feature the
 * centred map under-resolves (two Lorentzians) -- the range is split at the
 * located feature and each piece is done the same way: the feature is then a
 * scale feature at a piece's endpoint and the other one the piece's own
 * dominant feature.  A piece with no feature takes the standard rule.  Depth
 * NI_RC_SPLIT_DEPTH bounds the pieces at 2^depth.
 *
 * Returns -1 when no feature was located on the whole range (nothing written:
 * the caller's cascade runs), else whether the pieces converged. */
#define NI_RC_SPLIT_DEPTH 3

/* The abscissa of the map variable y: a + e^y, or a + (b - a)/(1 + e^-y). */
static void ni_rc_abscissa(DenRecentreKind kind, mpfr_srcptr a, mpfr_srcptr b,
                           double y, mpfr_t xs) {
    mpfr_t t;
    mpfr_init2(t, mpfr_get_prec(xs));
    if (kind == DEN_RC_HALFLINE) {
        mpfr_set_d(t, y, MPFR_RNDN);
        mpfr_exp(t, t, MPFR_RNDN);
        mpfr_add(xs, a, t, MPFR_RNDN);
    } else {
        mpfr_set_d(t, -y, MPFR_RNDN);
        mpfr_exp(t, t, MPFR_RNDN);
        mpfr_add_ui(t, t, 1, MPFR_RNDN);
        mpfr_sub(xs, b, a, MPFR_RNDN);
        mpfr_div(xs, xs, t, MPFR_RNDN);
        mpfr_add(xs, a, xs, MPFR_RNDN);
    }
    mpfr_clear(t);
}

/* The standard rule on a piece: tanh-sinh, or exp-sinh on a half line. */
static bool ni_mpfr_rc_standard(NiCtx* ctx, DenRecentreKind kind, mpfr_srcptr a,
                                mpfr_srcptr b, const NiOpts* o,
                                mpfr_t re, mpfr_t im, double* abserr) {
    if (kind == DEN_RC_FINITE)
        return denint_tanhsinh_mpfr(ni_sample_mpfr, ctx, a, b, o->bits,
                                    ni_mpfr_reltol(o), ni_mpfr_levels(o),
                                    re, im, abserr);
    return dequad_halfline_mpfr(ni_sample_mpfr, ctx, a, o->bits, ni_mpfr_reltol(o),
                                ni_mpfr_levels(o), re, im, abserr);
}

int ni_mpfr_rc(NiCtx* ctx, DenRecentreKind kind, mpfr_srcptr a, mpfr_srcptr b,
                      const NiOpts* o, int depth, mpfr_t re, mpfr_t im, double* abserr) {
    long bits = o->bits;
    double y0, w;
    if (!denint_recentre_locate_mpfr(ni_sample_mpfr, ctx, kind, a, b, bits, &y0, &w)) {
        if (depth == 0) return -1;
        return ni_mpfr_rc_standard(ctx, kind, a, b, o, re, im, abserr);
    }
    /* A broad feature (width >= 1/2 in y) hugging an endpoint (within e^-4
     * of the length, or of the half line's origin) is a scale feature there:
     * the near-pole 1/(eps^2 + x^2), or the half of a peak a split left at
     * the cut.  Alone it settles under the full level budget; when it does
     * not, the piece is cut e^4 further in, which leaves the feature its own
     * piece and the rest only its e^-4 remnant (splitting at its centre would
     * just move the cut).  Any other feature is split at its centre when one
     * recentring has not settled by h = 1/32 -- a single well-centred
     * feature settles by h = 1/16, so it shares the piece with another. */
    bool hugs = w >= 0.5 && (kind == DEN_RC_FINITE ? fabs(y0) >= 4.0 : y0 <= -4.0);
    bool split = depth < NI_RC_SPLIT_DEPTH;
    if (denint_recentre_mpfr(ni_sample_mpfr, ctx, kind, a, b, bits, y0, w,
                             ni_mpfr_reltol(o), split && !hugs ? 5 : 7, re, im, abserr))
        return 1;
    if (!split)
        return depth == 0 ? 0 : ni_mpfr_rc_standard(ctx, kind, a, b, o, re, im, abserr);
    double ys = !hugs ? y0 : (y0 > 0.0 ? y0 - 4.0 : y0 + 4.0);
    mpfr_t xs, r2, i2;
    mpfr_inits2(bits, xs, r2, i2, (mpfr_ptr)0);
    ni_rc_abscissa(kind, a, b, ys, xs);
    int ok = 0;
    if (mpfr_number_p(xs) && mpfr_greater_p(xs, a) && (!b || mpfr_less_p(xs, b))) {
        double e1 = 0.0, e2 = 0.0;
        int c1 = ni_mpfr_rc(ctx, DEN_RC_FINITE, a, xs, o, depth + 1, re, im, &e1);
        int c2 = ni_mpfr_rc(ctx, kind, xs, b, o, depth + 1, r2, i2, &e2);
        mpfr_add(re, re, r2, MPFR_RNDN);
        mpfr_add(im, im, i2, MPFR_RNDN);
        *abserr = e1 + e2;
        ok = (c1 == 1 && c2 == 1);
    }
    mpfr_clears(xs, r2, i2, (mpfr_ptr)0);
    return ok;
}

/* ∫_a^b f at the MPFR working precision, ctx already in MPFR mode: an explicit
 * fixed rule, Levin collocation for a detected oscillatory kernel, else the
 * endpoint-robust tanh-sinh rule.  (re, im) are initialised by the caller at
 * o->bits; returns whether the rule converged, with its level difference in
 * *abserr. */
/* ------------------------------------------------------------------ *
 *  Algebraic endpoint singularities in the offset (WorkingPrecision)  *
 * ------------------------------------------------------------------ *
 *
 * The MPFR twin of ni_try_endpoint_shift (nint_finite.c).  A node next to
 * an algebraic endpoint c != 0 is x = c - d with d known to the working bits,
 * but x itself holds only the working bits of c, so 1 - x^2 at the last
 * nodes of 1/Sqrt[1 - x^2] keeps about half of them: at WorkingPrecision ->
 * 40 the result had 32 correct places (labelled 40).  Integrated in the
 * offset t = |x - c|, with every polynomial base re-expanded about c exactly
 * (1 - (1 - t)^2 = 2 t - t^2), the nodes reach the singular point at t = 0 to
 * every bit.  Taken only when the endpoint's working-precision value is the
 * double itself (an integer or a dyadic rational, or a machine number given
 * as the limit), so the shifted expression is exact; both ends singular:
 * split at the midpoint. */

/* The exact number equal to the endpoint double d (NULL when its exact value
 * is not that double: an irrational or a non-dyadic limit). */
static Expr* ni_mp_exact_end(const NiOpts* o, double d) {
    mpfr_t v;
    mpfr_init2(v, o->bits);
    ni_endpoint_mpfr(o, d, v);
    bool same = mpfr_cmp_d(v, d) == 0;
    mpfr_clear(v);
    if (!same || !isfinite(d)) return NULL;
    if (d == floor(d) && fabs(d) < 9e15) return expr_new_integer((int64_t)d);
    /* a dyadic d = m 2^e: Rationalize[d, 0] is exact for it */
    Expr* call = expr_new_function(expr_new_symbol("Rationalize"),
                                   (Expr*[]){ expr_new_real(d), expr_new_integer(0) }, 2);
    return eval_and_free(call);
}

/* The exact value of the range end d (not shifted): the spec node it is
 * the double of, or the dyadic d itself (a split point, or a limit given
 * as that double). */
static Expr* ni_mp_far_end(const NiOpts* o, double d) {
    Expr* e = ni_mp_exact_end(o, d);
    if (e) return e;
    for (size_t i = 0; o->spec_nodes && i < o->spec_nnodes; i++) {
        Expr* ev = eval_and_free(expr_copy(o->spec_nodes[i]));
        Expr* mn = ev ? numericalize(ev, numeric_machine_spec()) : NULL;
        double md;
        bool hit = mn && ni_to_double_real(mn, &md) && md == d;
        expr_free(mn);
        if (hit) return ev;
        expr_free(ev);
    }
    return NULL;
}

/* The exact value of a singular end d for the offset: the double itself,
 * or a rational spec node d is the double of (NULL otherwise). */
static Expr* ni_mp_singular_end(const NiOpts* o, double d) {
    Expr* e = ni_mp_far_end(o, d);
    if (e && !is_rational_like(e)) { expr_free(e); e = NULL; }
    return e;
}

/* The piece from the singular end c (exact `cx`) towards `far` (s = +1:
 * c is the lower end), integrated in the offset t = s (x - c) over
 * [0, len].  The far end must stay where it is: with len a double, c + s
 * len is not the exact far end when that is not a double (the limit 10/37
 * of an integral split at a branch point, or the far end of a split at a
 * double midpoint, whose difference to c rounds), and the integrand's value
 * there times the rounding of len -- ~1e-17 relative -- was the error of a
 * result labelled 40 digits.  So len is carried exactly, as the spec node
 * the rule's endpoint resolves to (ni_endpoint_mpfr). */
static bool ni_mp_shift_piece(NiCtx* ctx, double c, const Expr* cx, double s, double far,
                              const NiOpts* o, mpfr_t re, mpfr_t im, double* err) {
    const char* var = ctx->bind->name;
    /* a piece that cannot be set up is no number: the caller falls back */
    mpfr_set_nan(re); mpfr_set_nan(im);
    Expr* fe = ni_mp_far_end(o, far);
    if (!fe) return false;
    Expr* lexp = eval_and_free(expr_new_function(expr_new_symbol(SYM_Times),
        (Expr*[]){ expr_new_integer(s > 0 ? 1 : -1),
                   expr_new_function(expr_new_symbol(SYM_Plus),
                       (Expr*[]){ fe, expr_new_function(expr_new_symbol(SYM_Times),
                           (Expr*[]){ expr_new_integer(-1), expr_copy((Expr*)cx) }, 2) }, 2) }, 2));
    Expr* lm = lexp ? numericalize(lexp, numeric_machine_spec()) : NULL;
    double len;
    bool lok = lm && ni_to_double_real(lm, &len) && len > 0.0;
    expr_free(lm);
    if (!lok) { expr_free(lexp); return false; }
    Expr* nb = ni_shift_about_exact(ctx->body, var, c, s, len, cx);
    if (!nb || !ni_mentions(nb, var)) { expr_free(nb); expr_free(lexp); return false; }
    NiCtx nc;
    ni_ctx_init(&nc, nb, ctx->bind, ctx->spec, ctx->cx);
    nc.ac_enabled = ctx->ac_enabled;
    nc.ep_lo = 0.0; nc.ep_hi = len;
    Expr* nodes[2] = { expr_new_integer(0), lexp };
    NiOpts po = *o;
    po.spec_nodes = nodes; po.spec_nnodes = 2;
    po.pre_body = NULL; po.exact_body = NULL;
    bool conv = ni_mpfr_finite(&nc, 0.0, len, &po, re, im, err);
    autocompiled_free(nc.ac);
    autocompiled_free(nc.ac_prec);
    expr_free(nb);
    expr_free(nodes[0]);
    expr_free(lexp);
    return conv && mpfr_number_p(re) && mpfr_number_p(im);
}

/* 1: done (re, im, *abserr, *conv set); 0: does not apply */
static int ni_mpfr_endpoint_shift(NiCtx* ctx, double a, double b, const NiOpts* o,
                                  mpfr_t re, mpfr_t im, double* abserr, bool* conv) {
    if (!(b > a) || ctx->map_mode != NI_MAP_AFFINE || creal(ctx->x_scale) != 1.0
        || cimag(ctx->x_scale) != 0.0 || ctx->x_shift != 0.0)
        return 0;
    const char* var = ctx->bind->name;
    double span = b - a;
    bool sa = ni_singular_at(ctx->body, var, a, span);
    bool sb = ni_singular_at(ctx->body, var, b, span);
    /* the singular end exactly: its double, or an exact rational limit
     * (1/7, whose double is not it: x - 1/7 at the deep nodes of
     * 1/Sqrt[x - 1/7] kept the working bits of 1/7 only, 29 correct places
     * under a 40-digit label) */
    Expr* ca = (sa && a != 0.0) ? ni_mp_singular_end(o, a) : NULL;
    Expr* cb = (sb && b != 0.0) ? ni_mp_singular_end(o, b) : NULL;
    if (!ca && !cb) return 0;
    long bits = o->bits;
    mpfr_t r1, i1;
    mpfr_inits2(bits, r1, i1, (mpfr_ptr)0);
    bool ok = true, cv = true;
    double e = 0.0, e1 = 0.0;
    mpfr_set_zero(re, 1); mpfr_set_zero(im, 1);
    if (sa && sb) {
        double m = a + 0.5 * span;
        if (ca) cv = ni_mp_shift_piece(ctx, a, ca, 1.0, m, o, r1, i1, &e1) && cv;
        else cv = ni_mpfr_finite(ctx, a, m, o, r1, i1, &e1) && cv;
        ok = mpfr_number_p(r1) && mpfr_number_p(i1);
        mpfr_add(re, re, r1, MPFR_RNDN); mpfr_add(im, im, i1, MPFR_RNDN); e += e1;
        if (ok) {
            if (cb) cv = ni_mp_shift_piece(ctx, b, cb, -1.0, m, o, r1, i1, &e1) && cv;
            else cv = ni_mpfr_finite(ctx, m, b, o, r1, i1, &e1) && cv;
            ok = mpfr_number_p(r1) && mpfr_number_p(i1);
            mpfr_add(re, re, r1, MPFR_RNDN); mpfr_add(im, im, i1, MPFR_RNDN); e += e1;
        }
    } else if (ca) {
        cv = ni_mp_shift_piece(ctx, a, ca, 1.0, b, o, re, im, &e);
        ok = mpfr_number_p(re) && mpfr_number_p(im);
    } else {
        cv = ni_mp_shift_piece(ctx, b, cb, -1.0, a, o, re, im, &e);
        ok = mpfr_number_p(re) && mpfr_number_p(im);
    }
    mpfr_clears(r1, i1, (mpfr_ptr)0);
    expr_free(ca); expr_free(cb);
    if (!ok) return 0;
    *abserr = e; *conv = cv;
    return 1;
}

/* The sample budget of the Automatic cascade's bisection stage (above it,
 * the integral is left to tanh-sinh).  A jump costs about one panel pair (42
 * samples) per bit of the goal, a kink one per two bits: Abs[Sin[10 x]] on
 * [0, 3] (nine kinks) needs about 18 000 samples for 28 digits, and a smaller
 * budget cut it off into tanh-sinh's 4 s and NIntegrate::slwcon.  The stage
 * runs only on an integrand smooth at both ends (ni_mpfr_ends_smooth), so a
 * budget spent without converging is a rare interior feature, not every
 * singular or divergent integral. */
#define NI_MPFR_AUTO_GA_SAMPLES 40000

/* The L1 norm of the integrand over [a, b], estimated at machine precision
 * by a 16-point Gauss-Legendre rule (0 when a sample has no finite double
 * value): the magnitude that turns an AccuracyGoal into the MPFR rules'
 * relative tolerance (NiOpts.mp_abs_mag). */
double ni_mpfr_l1_probe(NiCtx* ctx, double a, double b) {
    static const double xg[8] = { 0.0950125098376374, 0.2816035507792589, 0.4580167776572274,
        0.6178762444026438, 0.7554044083550030, 0.8656312023878318, 0.9445750230732326,
        0.9894009349916499 };
    static const double wg[8] = { 0.1894506104550685, 0.1826034150449236, 0.1691565193950025,
        0.1495959888165767, 0.1246289712555339, 0.0951585116824928, 0.0622535239386479,
        0.0271524594117541 };
    if (!isfinite(a) || !isfinite(b) || a == b) return 0.0;
    /* the probe's machine samples are not the integrand's delivered
     * precision (NiContext.sample_bits; as in ni_sample_mpfr_guarded) */
    long sbits_saved = ctx->cx->sample_bits;
    double c = 0.5 * (a + b), h = 0.5 * (b - a), s = 0.0;
    bool ok = true;
    for (int i = 0; i < 8 && ok; i++)
        for (int sg = -1; sg <= 1 && ok; sg += 2) {
            double _Complex v;
            if (ni_probe_machine(ctx, c + sg * h * xg[i], &v) <= 0) { ok = false; break; }
            double m = cabs(v);
            if (!isfinite(m)) { ok = false; break; }
            s += wg[i] * m;
        }
    ctx->cx->sample_bits = sbits_saved;
    return ok ? fabs(h) * s : 0.0;
}

/* Is the integrand smooth up to both ends of [a, b], at machine precision?
 * The values and the difference quotients |f(e + 2d) - f(e + d)| / d at
 * d = (b - a) 10^-k, k = 1..8, from each end e: an end is taken as singular
 * when either grows by more than 10^2 over the eight decades (1/Sqrt[1 - x],
 * Log[x]/Sqrt[x], and also the bounded x^(1/3 + I/5) and Sqrt[x], whose
 * derivative is unbounded), or when a sample has no finite double value.
 * Also when the second difference quotient c_k = |f(e + 3d) - 2 f(e + 2d) +
 * f(e + d)| / d^2 more than doubles at each of the decades k = 2..5 (above
 * its rounding noise; a smooth end's c_k settles to |f''(e)|, and the first
 * decade, whose points may straddle the integrand's own features, is not
 * compared): x^(3/2) has a bounded derivative, but bisection towards it gains
 * under a digit a level, and an iterated integral's outer integrand has
 * exactly that behaviour where an inner breakpoint leaves the range
 * (Integrate[Abs[x - y^2], {y, 0, 1}] ~ (4/3) x^(3/2) at x = 0): 1500
 * samples, every one an inner integral, where tanh-sinh takes 160.  The
 * gate of the Automatic cascade's bisection stage: an end singularity is
 * tanh-sinh's case, and bisection towards one only reaches the strategy's goal
 * with digits short of the result's label.  The probe leaves the context's
 * record of delivered precision as it was. */
static bool ni_mpfr_ends_smooth(NiCtx* ctx, double a, double b) {
    if (!isfinite(a) || !isfinite(b) || a == b) return false;
    long sbits_saved = ctx->cx->sample_bits;
    bool beyond_saved = ctx->cx->beyond;
    double span = b - a;
    bool smooth = true;
    for (int side = -1; side <= 1 && smooth; side += 2) {
        double e = side > 0 ? a : b;
        double v0 = 0.0, s0 = 0.0, vmax = 0.0, smax = 0.0, cprev = 0.0;
        int cgrow = 0;
        for (int k = 1; k <= 8 && smooth; k++) {
            double d = span * pow(10.0, -(double)k) * (side > 0 ? 1.0 : -1.0);
            double _Complex f1, f2, f3 = 0.0;
            if (ni_probe_machine(ctx, e + d, &f1) <= 0 || ni_probe_machine(ctx, e + 2.0 * d, &f2) <= 0
                || (k >= 2 && k <= 5 && ni_probe_machine(ctx, e + 3.0 * d, &f3) <= 0)) {
                smooth = false; break;
            }
            double m = cabs(f1), sl = cabs(f2 - f1) / fabs(d);
            if (!isfinite(m) || !isfinite(sl)) { smooth = false; break; }
            if (k == 1) { v0 = m; s0 = sl; }
            if (m > vmax) vmax = m;
            if (sl > smax) smax = sl;
            if (k >= 2 && k <= 5) {
                /* the second difference, counted above its rounding noise
                 * only: the values' own and the abscissae's (e + 3 d rounded
                 * at the scale of e, times the slope) */
                double cu = cabs(f3 - 2.0 * f2 + f1) / (d * d);
                double noise = 64.0 * DBL_EPSILON
                             * (fmax(fmax(m, cabs(f2)), cabs(f3)) + sl * (fabs(e) + 3.0 * fabs(d)))
                             / (d * d);
                if (!isfinite(cu)) { smooth = false; break; }
                if (!(cu > noise)) cu = 0.0;
                if (k > 2 && cu > 0.0 && cu > 2.0 * cprev && cprev > 0.0) cgrow++;
                cprev = cu;
            }
        }
        /* relative growth only (scale-free); a zero first sample makes any
         * later nonzero one count as growth, which only declines the stage */
        if (smooth && vmax > 1e2 * fmax(v0, 1e-300)) smooth = false;
        if (smooth && smax > 1e2 * fmax(s0, 1e-300)) smooth = false;
        if (smooth && cgrow == 3) smooth = false;
    }
    ctx->cx->sample_bits = sbits_saved;
    ctx->cx->beyond = beyond_saved;
    return smooth;
}

bool ni_mpfr_finite(NiCtx* ctx, double a, double b, const NiOpts* o_in,
                           mpfr_t re, mpfr_t im, double* abserr) {
    /* an explicit AccuracyGoal reaches the rules through the magnitude of the
     * integral (ni_mpfr_reltol) */
    NiOpts oo = *o_in;
    const NiOpts* o = &oo;
    if (((oo.acc_goal_user && oo.acc_goal > 0.0 && isfinite(oo.acc_goal)) || oo.mp_abs_floor > 0.0)
        && !(oo.mp_abs_mag > 0.0) && ctx->map_mode == NI_MAP_AFFINE) {
        oo.mp_abs_mag = ni_mpfr_l1_probe(ctx, a, b);
        /* a piece the probe sees as nothing gets the whole floor (its
         * caller re-runs it if its error then exceeds the floor) */
        if (oo.mp_abs_floor > 0.0 && !(oo.mp_abs_mag > 0.0)) oo.mp_abs_mag = DBL_MIN;
    }
    if (o->method == NI_AUTO && !ni_rules_engaged(o)) {
        bool sconv = false;
        if (ni_mpfr_endpoint_shift(ctx, a, b, o, re, im, abserr, &sconv) == 1)
            return sconv;
    }
    long bits = o->bits;
    mpfr_t am, bm;
    mpfr_init2(am, bits); mpfr_init2(bm, bits);
    ni_endpoint_mpfr(o, a, am);
    ni_endpoint_mpfr(o, b, bm);
    bool conv;
    *abserr = 0.0;
    /* Endpoint cancellation guard for every rule below (ni_sample_mpfr_guarded);
     * only for the plain real abscissa map, whose x is the integration variable. */
    bool gd_saved = ctx->gd_on;
    mpfr_srcptr gda_saved = ctx->gd_a, gdb_saved = ctx->gd_b;
    Expr* gde_saved = ctx->gd_exact;
    Expr* gd_widened = NULL;
    int gs0 = ctx->gd_state[0], gs1 = ctx->gd_state[1];
    double gr0 = ctx->gd_rate[0], gr1 = ctx->gd_rate[1];
    double gl0 = ctx->gd_L1[0], gl1 = ctx->gd_L1[1];
    double gx0 = ctx->gd_lost1[0], gx1 = ctx->gd_lost1[1];
    /* Not for the inner integral of an iterated integral: it is computed at
     * its own WorkingPrecision whatever the precision of the outer abscissa,
     * so the guard's widened re-evaluations never agree past it and each deep
     * node paid a ladder of inner integrals at up to 190 digits. */
    bool inner_integral = ctx->body && ctx->body->type == EXPR_FUNCTION
        && ctx->body->data.function.head->type == EXPR_SYMBOL
        && ctx->body->data.function.head->data.symbol.name == SYM_NIntegrate;
    if (ctx->map_mode == NI_MAP_AFFINE && creal(ctx->x_scale) == 1.0
        && creal(ctx->x_shift) == 0.0 && !inner_integral) {
        ctx->gd_on = true; ctx->gd_a = am; ctx->gd_b = bm;
        /* The guard's raised-precision evaluations take the integrand as
         * given, not its prenumericalized copy (whose constants carry only
         * the working precision), with every inexact number of it widened
         * exactly: a number holds the arithmetic it enters to its own
         * precision, and a 45-digit 1/2 in (E^x - 1 - x - x^2/2)/x^3 at
         * WorkingPrecision -> 40 left the deep nodes 10^127 for 1/6. */
        Expr* base = (o->pre_body && ctx->body == o->pre_body) ? o->exact_body : ctx->body;
        gd_widened = ni_widen_numbers(base, bits + NI_GD_MAX_EXTRA + 64);
        ctx->gd_exact = gd_widened ? gd_widened : (base != ctx->body ? base : NULL);
        ctx->gd_state[0] = ctx->gd_state[1] = 0;
        ctx->gd_rate[0] = ctx->gd_rate[1] = 0.0;
    }
    if (ni_rules_engaged(o)) {
        /* a named rule or strategy (nint_rules.c) */
        conv = ni_rules_mpfr_finite(ctx, am, bm, o, re, im, abserr);
    } else if (o->method == NI_TRAP || o->method == NI_RIEMANN
        || o->method == NI_NEWTONCOTES) {
        NcrRuleKind kind = ni_ncr_kind(o);
        int max_levels; long max_eval;
        ni_ncr_budget(o, &max_levels, &max_eval);
        conv = ncr_integrate_mpfr(ni_sample_mpfr, ctx, am, bm, kind,
                                  o->nc_points, o->romberg, bits,
                                  ni_mpfr_reltol(o), 0.0, max_levels, max_eval,
                                  re, im, abserr);
    } else {
        bool got = false; conv = false;
        /* Automatic: Levin first only over many periods (>= 4); a weakly
         * oscillatory integrand goes to the quadrature rules first and to Levin
         * only if they do not converge. */
        const double strong = 8.0 * M_PI;
        bool weak = false;
        /* An oscillatory endpoint singularity first: once one is found, no
         * later rule's convergence verdict can be trusted (see
         * ni_mpfr_oscsing). */
        bool untrusted = false;
        if (NI_AUTO_OSC(o) || o->method == NI_OSCSING) {
            int os = ni_mpfr_oscsing(ctx, am, bm, o, re, im, abserr, &conv);
            if (os == 1) got = true;
            else if (os == 0) untrusted = true;
        }
        if (!got && (o->method == NI_LEVIN || NI_AUTO_OSC(o))) {
            bool lconv = false;
            if (ni_try_levin_collocation_mpfr(ctx, a, b, o,
                                              o->method == NI_AUTO ? strong : 0.0,
                                              &weak, re, im, &lconv)
                && (o->method == NI_LEVIN || lconv)) {
                conv = lconv; got = true;
            }
        }
        if (!got && (o->method == NI_AUTO || o->method == NI_DE))
            got = ni_mpfr_powsing(ctx, am, bm, o, re, im, abserr, &conv);
        if (!got && (o->method == NI_AUTO || o->method == NI_DE))
            got = ni_mpfr_graded(ctx, am, bm, o, re, im, abserr, &conv);
        /* An integrand analytic on the interval's own scale (x PolyLog[3, -x]
         * on [0, 1], the first lobe of Sin[x^3]) converges geometrically under
         * Clenshaw-Curtis: 33-129 nested Chebyshev samples where tanh-sinh,
         * built for endpoint singularities, pays 150-350 at 30-40 digits.  A
         * bounded probe (N <= 128, kept only when it converged) runs once the
         * cheap detectors of a power-law endpoint and of a boundary layer
         * (x^x^x) have found neither; it stops as soon as a doubling gains
         * under 8 bits, so on anything steeper it declines within 33 samples
         * and tanh-sinh runs as before. */
        if (!got && o->method == NI_AUTO) {
            CcCache* cc = ccquad_cache_new(bits);
            double cerr;
            /* asked for every target digit, not just PrecisionGoal: the rule
             * it replaces overshoots the goal to about full precision, and a
             * converging Chebyshev sum gets there within its last doubling */
            long tb = o->target_bits > 0 ? o->target_bits : bits;
            double prt = pow(2.0, -(double)tb);
            if (prt > ni_mpfr_reltol(o) || !(prt > 0.0)) prt = ni_mpfr_reltol(o);
            if (ccquad_mpfr_upto(ni_sample_mpfr, ctx, am, bm, bits, prt,
                                 NULL, cc, 4, re, im, &cerr)) {
                got = true; conv = true; *abserr = cerr;
            }
            ccquad_cache_free(cc);
        }
        /* a narrow peak, near-pole or endpoint scale feature: the DE rule
         * recentred on it */
        if (!got && o->method == NI_AUTO
            && ni_mpfr_rc(ctx, DEN_RC_FINITE, am, bm, o, 0, re, im, abserr) == 1) {
            got = true; conv = true;
        }
        /* The globally adaptive Gauss-Kronrod strategy (nint_rules.c, with
         * its double-exponential singularity handler on the end panels) before
         * the plain tanh-sinh rule.  Tanh-sinh refines the whole range at once
         * and so converges only algebraically across an interior kink or jump
         * it was not told of -- an inner NIntegrate of an iterated integral,
         * a black-box f[x_?NumericQ]: Min[1, 1/(2x)] at 20 digits took 585 000
         * samples and ended with NIntegrate::slwcon, where bisection towards
         * the kink converges in about a hundred (issue #271).  Kept only when
         * it converged; tanh-sinh then runs as before.
         *
         * Bisection only (SingularityHandler -> None), within a bounded number
         * of samples, stopped once it stalls (an inner NIntegrate's noise
         * above the goal: ni_rules_mpfr_auto_bisect), and only when the
         * integrand is smooth at both ends (ni_mpfr_ends_smooth).  An end singularity is the tanh-sinh rule's case, and
         * the cascade's detectors above have already sent the integrable ones
         * (powers, boundary layers) to their rules.  The strategy's
         * double-exponential end-panel handler is fooled by a non-integrable one,
         * returning a "converged" 6.5*10^570 for x^(-3/2) on [0, 1] at 30 digits.
         * Without it, the panels at such an end never converge, the budget runs
         * out, and the integral goes on to tanh-sinh and its slwcon diagnosis. */
        if (!got && o->method == NI_AUTO && ctx->map_mode == NI_MAP_AFFINE
            && creal(ctx->x_scale) == 1.0 && cimag(ctx->x_scale) == 0.0
            && creal(ctx->x_shift) == 0.0 && cimag(ctx->x_shift) == 0.0
            && ni_mpfr_ends_smooth(ctx, a, b)) {
            mpfr_t gre, gim;
            mpfr_init2(gre, bits); mpfr_init2(gim, bits);
            double gerr = 0.0;
            if (ni_rules_mpfr_auto_bisect(ctx, am, bm, o, NI_MPFR_AUTO_GA_SAMPLES, gre, gim, &gerr)
                && mpfr_number_p(gre) && mpfr_number_p(gim)) {
                mpfr_set(re, gre, MPFR_RNDN); mpfr_set(im, gim, MPFR_RNDN);
                *abserr = gerr;
                got = true; conv = true;
            }
            mpfr_clears(gre, gim, (mpfr_ptr)0);
        }
        if (!got) {
            /* A piece of a split range is run to the floor of the whole
             * (NiOpts.mp_abs_floor) as an ABSOLUTE tolerance here too, not
             * only as the relative one it becomes over the piece's L1
             * estimate: next to a jump at the piece's end, the samples one
             * rounding unit inside take the other side's value
             * (If[x + y > 3/2, 0, 1] with x = 1/2 + 2^-40, at y one ulp past
             * 1 - 2^-40, where x + y rounds back to 3/2), so the estimate of
             * a piece worth nothing is that rounding junk, 10^-44, whose level
             * differences are never a fraction of itself: tanh-sinh ran every
             * level, 8 s for the piece, at WorkingPrecision -> 26 (not 24 or
             * 30, where the rounding fell the other way). */
            mpfr_t atol;
            mpfr_init2(atol, 64);
            if (o->mp_abs_floor > 0.0) mpfr_set_d(atol, o->mp_abs_floor, MPFR_RNDN);
            conv = denint_tanhsinh_mpfr_abs(ni_sample_mpfr, ctx, am, bm, bits,
                                            ni_mpfr_reltol(o),
                                            o->mp_abs_floor > 0.0 ? atol : NULL,
                                            ni_mpfr_levels(o), re, im, abserr);
            mpfr_clear(atol);
        }
        if (!conv && weak) {
            mpfr_t lre, lim;
            mpfr_init2(lre, bits); mpfr_init2(lim, bits);
            bool lconv = false, w2 = false;
            if (ni_try_levin_collocation_mpfr(ctx, a, b, o, 0.0, &w2, lre, lim, &lconv)
                && lconv) {
                mpfr_set(re, lre, MPFR_RNDN); mpfr_set(im, lim, MPFR_RNDN);
                conv = true;
            }
            mpfr_clears(lre, lim, (mpfr_ptr)0);
        }
        if (untrusted) conv = false;
    }
    ctx->gd_on = gd_saved; ctx->gd_a = gda_saved; ctx->gd_b = gdb_saved;
    ctx->gd_exact = gde_saved;
    expr_free(gd_widened);
    ctx->gd_state[0] = gs0; ctx->gd_state[1] = gs1;
    ctx->gd_rate[0] = gr0; ctx->gd_rate[1] = gr1;
    ctx->gd_L1[0] = gl0; ctx->gd_L1[1] = gl1;
    ctx->gd_lost1[0] = gx0; ctx->gd_lost1[1] = gx1;
    mpfr_clears(am, bm, (mpfr_ptr)0);
    return conv;
}
#endif
