/*
 * nint_finite.c -- NIntegrate: finite real ranges at machine precision (the rule cascade, oscillatory endpoints).
 *
 * Part of the NIntegrate implementation (see nint.c and nint_internal.h).
 */

#include "nint_internal.h"
#include <math.h>
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* Whether the cascade tries its next rule: the best estimate so far has not
 * converged, and no explicit MaxPoints / MaxRecursion budget has run out (a
 * fallback rule would spend past it; the run then ends with the estimate it
 * has and NIntegrate::maxp / ::ncvb). */
static bool ni_cascade_more(const NiCtx* ctx, const NiAtt* best) {
    return !best->conv && !(ctx->cx && ctx->cx->budget_spent && best->have);
}

static void ni_consider(NiAtt* best, NiAtt a) {
    if (!a.have) return;
    if (!best->have
        || (a.conv && !best->conv)
        || (a.conv == best->conv && a.err < best->err))
        *best = a;
}

/* NIntegrate::izero: the value and error estimate are 0 on every panel, so
 * the rules cannot tell a vanishing integral from one whose support they never
 * sampled.  Not emitted when an explicit finite AccuracyGoal says a 0 to that
 * absolute accuracy is an acceptable answer. */
void ni_warn_izero(const NiOpts* o) {
    if (o->acc_goal_user && isfinite(o->acc_goal)) return;
    ni_warn("izero", "Integral and error estimates are 0 on all integration subregions. "
            "Try increasing the value of the MinRecursion option. If value of integral "
            "may be 0, specify a finite value for the AccuracyGoal option.");
}

#define NI_GK_SING_DEPTH 4   /* halvings at an endpoint before tanh-sinh */

/* MinRecursion -> m starts the rules from 2^m equal panels (Gauss-Kronrod) or
 * step 2^-m (double exponential); capped so the first partition stays below
 * the subdivision ceiling. */
#define NI_MIN_RECURSION_CAP 16
/* Breakpoints seeded around a narrow peak read off the integrand
 * (ni_peak_features): the peak's centre and a geometric ladder of offsets
 * NI_PEAK_LADDER0 * w * NI_PEAK_RATIO^k on either side (w its width), so every
 * panel next to the peak is a few widths wide and the rule's nodes resolve
 * it.  Taken only for a peak narrower than span / NI_PEAK_NARROW. */
#define NI_PEAK_MAX      8
#define NI_PEAK_NARROW   32.0
#define NI_PEAK_LADDER0  2.0
#define NI_PEAK_RATIO    8.0
#define NI_PEAK_BOUNDS   96

/* The breakpoints [a, ..., b] the narrow peaks of ctx's integrand call for on
 * [a, b] (plain real axis only); 0 when there are none. */
static int ni_peak_bounds(NiCtx* ctx, double a, double b, double* bd, int maxb) {
    if (ctx->map_mode != NI_MAP_AFFINE || creal(ctx->x_scale) != 1.0
        || cimag(ctx->x_scale) != 0.0 || ctx->x_shift != 0.0 || !(b > a))
        return 0;
    double cs[NI_PEAK_MAX], ws[NI_PEAK_MAX];
    int np = ni_peak_features(ctx->body, ctx->bind->name, cs, ws, NI_PEAK_MAX);
    if (np == 0) return 0;
    double span = b - a;
    int n = 0;
    bd[n++] = a;
    for (int i = 0; i < np; i++) {
        double c = cs[i], w = ws[i];
        if (!(w < span / NI_PEAK_NARROW)) continue;
        if (c < a - 16.0 * w || c > b + 16.0 * w) continue;
        if (c > a && c < b && n < maxb - 1) bd[n++] = c;
        for (double d = NI_PEAK_LADDER0 * w; d < span && n < maxb - 2; d *= NI_PEAK_RATIO) {
            if (c - d > a && c - d < b) bd[n++] = c - d;
            if (c + d > a && c + d < b) bd[n++] = c + d;
        }
    }
    if (n == 1) return 0;
    bd[n++] = b;
    qsort(bd, (size_t)n, sizeof(double), ni_dbl_cmp);
    int w = 0;
    for (int i = 0; i < n; i++)
        if (w == 0 || bd[i] - bd[w - 1] > 1e-13 * span) bd[w++] = bd[i];
    bd[w - 1] = b;
    return w >= 3 ? w : 0;
}

/* Gauss-Kronrod over [a, b]; `init_panels` > 1 forces that many equal
 * starting panels (MinRecursion, or the zero-run escalation of
 * ni_run_1d_finite_real).  Sets ctx->zero_run. */
static NiAtt ni_try_gk_n(NiCtx* ctx, double a, double b, const NiOpts* o,
                         double reltol, double abstol, int init_panels) {
    int max_subdiv; long max_eval;
    ni_gk_budget(o, &max_subdiv, &max_eval);
    GkConfig cfg;
    gk_config_init(&cfg);
    cfg.max_subdiv = max_subdiv;
    cfg.max_eval = max_eval;
    cfg.extrapolate = true;
    /* Endpoint singularity handler after NI_GK_SING_DEPTH halvings at an end
     * (gkadapt.h): an integrable x^alpha / Log endpoint is then settled by one
     * tanh-sinh panel, where bisecting it to the goal left ~3 digits beyond
     * PrecisionGoal (11 of 15 on (1-x^4)^(1/4)). */
    cfg.sing_depth = NI_GK_SING_DEPTH;
    int mr = o->min_recursion > NI_MIN_RECURSION_CAP ? NI_MIN_RECURSION_CAP : o->min_recursion;
    int ip = mr > 0 ? (1 << mr) : 1;
    if (init_panels > ip) ip = init_panels;
    cfg.init_panels = ip;
    /* The 7-15 pair stays the rule.  The 10-21 pair took ~20% fewer samples on
     * the smooth battery cases at equal accuracy, but its single first panel
     * "converged" on Cos[10^4 x^2] over [0, 1] (3183 periods, 21 nodes) to
     * 0.0375 for 0.00625, silently, where the 7-15 pair's estimate does not
     * settle and the cascade goes on to the oscillatory rules. */
    cfg.rule = 15;
    if (cfg.max_eval > 0 && cfg.max_eval < 15L * ip + 30L) cfg.max_eval = 15L * ip + 30L;
    double bd[NI_PEAK_BOUNDS];
    int nb = ni_peak_bounds(ctx, a, b, bd, NI_PEAK_BOUNDS);
    if (nb >= 3) { cfg.bounds = bd; cfg.nbounds = nb; }
    GkResult R = gk_integrate_machine_cfg(ni_sample_machine, ctx, a, b,
                                          abstol, reltol, &cfg);
    ctx->zero_run = (R.status != GK_NONNUMERIC) && cfg.all_zero;
    /* the run's verdict for the goal message (ncvb / maxp / eincr / slwcon),
     * with the worst panel mapped back to the user's variable when the map
     * is a real affine one */
    bool real_map = ctx->map_mode == NI_MAP_AFFINE && cimag(ctx->x_scale) == 0.0
                 && cimag(ctx->x_shift) == 0.0;
    ni_note_gk(o, &R, max_subdiv, max_eval, ctx->bind->name,
               real_map ? creal(ctx->x_scale) : NAN,
               real_map ? creal(ctx->x_shift) : 0.0);
    NiAtt out;
    out.have = (R.status != GK_NONNUMERIC);
    out.conv = (R.status == GK_OK);
    out.val = R.value;
    out.err = R.abs_err;
    return out;
}

static NiAtt ni_try_gk(NiCtx* ctx, double a, double b, const NiOpts* o,
                       double reltol, double abstol) {
    return ni_try_gk_n(ctx, a, b, o, reltol, abstol, 1);
}

static NiAtt ni_try_de(NiCtx* ctx, double a, double b, const NiOpts* o, double reltol) {
    double _Complex v; double err;
    bool zero = false;
    int mr = o->min_recursion > NI_MIN_RECURSION_CAP ? NI_MIN_RECURSION_CAP : o->min_recursion;
    bool conv = denint_tanhsinh_machine_ex(ni_sample_machine, ctx, a, b, reltol,
                                           ni_de_levels(o), mr, &v, &err, &zero);
    ctx->zero_run = zero;
    NiAtt out;
    out.have = isfinite(creal(v)) && isfinite(cimag(v));
    out.conv = conv;
    out.val = v;
    out.err = err;
    return out;
}

#define NI_OSC_MAX_PANELS 200000

/* Oscillatory panel quadrature over a finite interval (half-period panels). */
static NiAtt ni_try_osc(NiCtx* ctx, double a, double b, double reltol) {
    double _Complex v; double err;
    bool conv = osc_integrate_machine(ni_sample_machine, ctx, a, b, false,
                                      reltol, NI_OSC_MAX_PANELS, &v, &err);
    NiAtt out;
    out.have = conv && isfinite(creal(v)) && isfinite(cimag(v));
    out.conv = conv;
    out.val = v;
    out.err = err;
    return out;
}

/* Levin collocation on a finite real interval.  Detects the oscillatory kernel
 * in ctx->body, differentiates the phase symbolically, and runs the collocation
 * engine through the existing numeric sampler.  Restricted to the plain real
 * axis; returns have=false (caller falls back) on any non-Levin input, a
 * singular phase endpoint, or weak oscillation. */
static NiAtt ni_try_levin_collocation(NiCtx* ctx, double a, double b,
                                      const NiOpts* o, double reltol) {
    (void)o;
    NiAtt none = { false, false, 0.0, INFINITY };
    if (ctx->map_mode != NI_MAP_AFFINE
        || creal(ctx->x_scale) != 1.0 || cimag(ctx->x_scale) != 0.0
        || ctx->x_shift != 0.0) return none;

    const char* var = ctx->bind->name;
    LevinKernel kind; Expr* g = NULL; Expr* amp = NULL;
    if (!levin_detect_kernel(ctx->body, var, &kind, &g, &amp)) return none;

    Expr* gp = levin_phase_derivative(g, var);
    if (!gp) { expr_free(g); expr_free(amp); return none; }

    /* Three sampler contexts sharing the binding/precision but evaluating the
     * amplitude, the phase, and its derivative respectively. */
    NiCtx camp = *ctx; ni_ctx_rebody(&camp, amp);
    NiCtx cg   = *ctx; ni_ctx_rebody(&cg,   g);
    NiCtx cgp  = *ctx; ni_ctx_rebody(&cgp,  gp);

    /* Spot-check the symbolic g' against a central difference of g at the
     * midpoint — a cheap guard against a mis-evaluated derivative. */
    double xm = 0.5 * (a + b), hh = 1e-6 * fmax(1.0, fabs(b - a));
    double _Complex gpm, gphi, gplo;
    if (ni_sample_machine(&cgp, xm, &gpm)
        && ni_sample_machine(&cg, xm + hh, &gphi)
        && ni_sample_machine(&cg, xm - hh, &gplo)) {
        double _Complex fd = (gphi - gplo) / (2.0 * hh);
        if (cabs(fd - gpm) > 1e-3 * (1.0 + cabs(gpm))) {
            expr_free(g); expr_free(amp); expr_free(gp); return none;
        }
    }

    LevinResult r = levin_collocation_machine(
        a, b, ni_sample_machine, &camp, ni_sample_machine, &cgp,
        ni_sample_machine, &cg, kind, reltol, NI_LEVIN_MAX_ORDER);

    expr_free(g); expr_free(amp); expr_free(gp);
    NiAtt out;
    out.have = r.have; out.conv = r.conv; out.val = r.val; out.err = r.err;
    return out;
}

#ifdef USE_MPFR
/* Arbitrary-precision Levin collocation on a finite real interval.  `ctx` must
 * already carry the MPFR numeric spec.  Writes the result into (re,im) and the
 * convergence verdict into *conv; returns true if an estimate was produced. */
bool ni_try_levin_collocation_mpfr(NiCtx* ctx, double a, double b,
                                          const NiOpts* o, double min_phase,
                                          bool* weak, mpfr_t re, mpfr_t im,
                                          bool* conv) {
    if (ctx->map_mode != NI_MAP_AFFINE
        || creal(ctx->x_scale) != 1.0 || cimag(ctx->x_scale) != 0.0
        || ctx->x_shift != 0.0) return false;
    const char* var = ctx->bind->name;
    LevinKernel kind; Expr* g = NULL; Expr* amp = NULL;
    if (!levin_detect_kernel(ctx->body, var, &kind, &g, &amp)) return false;
    Expr* gp = levin_phase_derivative(g, var);
    if (!gp) { expr_free(g); expr_free(amp); return false; }

    NiCtx camp = *ctx; ni_ctx_rebody(&camp, amp);
    NiCtx cg   = *ctx; ni_ctx_rebody(&cg,   g);
    NiCtx cgp  = *ctx; ni_ctx_rebody(&cgp,  gp);
    if (min_phase > 0.0) {
        /* Levin pays a dense complex MPFR solve per order (n up to 64): it is
         * the rule for MANY oscillations, where a quadrature rule needs nodes
         * in proportion to them.  Over a few periods -- the first lobe of
         * Sin[x^3], phase 0 .. Pi -- the endpoint-robust rules are far cheaper
         * (and Levin, with g' = 0 at an end, needed its top order), so the
         * caller tries them first and keeps Levin as the fallback.  The phase
         * variation is read at machine precision on a 16-panel grid. */
        NiCtx gm = cg;
        gm.spec = numeric_machine_spec();
        double tv = 0.0, prev = 0.0;
        for (int i = 0; i <= 16 && isfinite(tv); i++) {
            double _Complex v;
            if (!ni_sample_machine(&gm, a + (b - a) * i / 16.0, &v)) tv = INFINITY;
            else {
                if (i > 0) tv += fabs(creal(v) - prev);
                prev = creal(v);
            }
        }
        if (tv < min_phase) {
            *weak = true;
            expr_free(g); expr_free(amp); expr_free(gp); return false;
        }
    }
    bool ok = levin_collocation_mpfr(
        a, b, o->bits, ni_sample_mpfr, &camp, ni_sample_mpfr, &cgp,
        ni_sample_mpfr, &cg, kind, ni_mpfr_reltol(o), 64, re, im, conv);
    expr_free(g); expr_free(amp); expr_free(gp);
    return ok;
}
#endif

/* Map MaxRecursion / MaxPoints to a fixed-rule level and evaluation budget.
 * Romberg-accelerated rules (Trapezoidal / Newton–Cotes) converge in a handful
 * of levels; the un-extrapolated Riemann sums need far more panels, so they get
 * more levels but a bounded evaluation count to stop an over-tight PrecisionGoal
 * from grinding indefinitely. */
/* Level budget of the equally-spaced rules.  ncrule starts from 4 panels and
 * compares it with 8; MaxRecursion -> r allows 2^(r+3) panels, i.e. r + 1
 * doublings past the first rule (8193 nodes at r = 10, enough to integrate a
 * trigonometric polynomial of degree up to 8192 exactly by the trapezoidal
 * rule).  Automatic keeps the former caps of 2^24 (Riemann) and 2^20 panels. */
void ni_ncr_budget(const NiOpts* o, int* max_levels, long* max_eval) {
    int r = o->max_recursion;
    if (o->method == NI_RIEMANN) {
        *max_levels = (r < 0) ? NI_NCR_RIEMANN_LEVELS_AUTO
                    : (r >= NI_NCR_MAX_LEVELS ? NI_NCR_MAX_LEVELS : (r < 5 ? 6 : r + 1));
        *max_eval   = (o->max_points > 0) ? o->max_points : NI_NCR_RIEMANN_MAX_EVAL;
    } else {
        *max_levels = (r < 0) ? NI_NCR_LEVELS_AUTO
                    : (r >= NI_NCR_MAX_LEVELS ? NI_NCR_MAX_LEVELS : (r < 3 ? 4 : r + 1));
        *max_eval   = (o->max_points > 0) ? o->max_points : 0;
    }
}

/* Equally-spaced composite rule (RiemannRule / TrapezoidalRule /
 * NewtonCotesRule) over a finite interval. */
static NiAtt ni_try_ncr(NiCtx* ctx, double a, double b, const NiOpts* o,
                        double reltol, double abstol) {
    NcrRuleKind kind = ni_ncr_kind(o);
    int max_levels; long max_eval;
    ni_ncr_budget(o, &max_levels, &max_eval);
    double _Complex v; double err;
    bool conv = ncr_integrate_machine(ni_sample_machine, ctx, a, b, kind,
                                      o->nc_points, o->romberg, reltol, abstol,
                                      max_levels, max_eval, &v, &err);
    /* under an explicit MaxPoints the doubling stops at that budget */
    if (!conv && o->max_points > 0) {
        ni_note_fail(o->cx, NI_FAIL_MAXP, o->max_points, NAN, NULL);
        o->cx->budget_spent = true;
    }
    NiAtt out;
    out.have = isfinite(creal(v)) && isfinite(cimag(v));
    out.conv = conv;
    out.val = v;
    out.err = err;
    return out;
}

/* Probe the integrand approaching one endpoint (`side` +1 → a, −1 → b) over a
 * geometric ladder of distances.  An endpoint is treated as singular when a
 * probe is non-numeric there, or the integrand's magnitude both becomes large
 * in absolute terms and grows far beyond its value a tenth of the way in — the
 * envelope of an algebraic / one-over-x or oscillatory singularity.  Requiring a
 * large absolute magnitude keeps a merely large relative swing of a bounded
 * oscillation (whose outer probe happened to land near a zero) from registering. */
/* An oscillatory endpoint singularity -- a phase that grows without bound at
 * the endpoint (Cos[Log[x]/x], Sin[1/(x (1 - x))]) -- detected numerically,
 * so no particular form of the integrand is needed: the real or imaginary
 * part changes sign many times on a log-uniform grid of distances in two
 * shells next to the endpoint, 10^-11..10^-9 and 10^-6..10^-4 of the span.
 * An oscillation of fixed frequency, however fast (Sin[10^6 x]), is smooth
 * on the deep shell; only an unbounded phase still changes sign there.  The
 * shallow shell rejects rounding noise: a cancelling expression
 * ((E^x - 1 - x)/x^2 at machine precision) has random signs at 10^-10 but
 * none at 10^-5.  `probe` reports the signs of Re and Im of f at distance
 * d span from the endpoint; a shell stops early once it can no longer reach
 * the threshold, so a smooth integrand costs ~23 samples an endpoint. */
#define NI_OSE_POINTS   32
#define NI_OSE_MIN_SC   10
/* An unbounded phase sampled on a log grid gives effectively RANDOM signs
 * (successive phases differ by thousands of radians), so the count of sign
 * changes over the 31 transitions of a shell is ~Binomial(31, 1/2): below
 * NI_OSE_MIN_SC with probability ~1.5% per shell, ~3% per endpoint.  That
 * miss is a silent wrong answer, not a slow one: the endpoint falls through to
 * Gauss-Kronrod, which settles on an under-sampled value (x^a Sin[a/(2 - x)]
 * on [0, 2] was wrong by up to 10% at 3.7% of the parameters a in [0, 5],
 * with no message, and NMaximize over a picked exactly those spurious
 * peaks).  A shell that ends with at least NI_OSE_AMBIG changes -- a smooth
 * integrand has 0-2 -- is therefore re-sampled on a grid NI_OSE_REFINE times
 * finer and accepted at a quarter of its transitions: ~124 transitions with
 * mean 62 against a threshold of 31, a miss far below 1e-8.  Only the
 * ambiguous ~3% of genuine oscillations pay for it. */
#define NI_OSE_AMBIG    3
#define NI_OSE_REFINE   4

/* Sample cost that keeps growing toward the endpoint stops the probe: an
 * integrand whose evaluation cost grows without bound there (Cos[Exp[1/x]],
 * whose huge phase is still a valid double cosine, computed through an MPFR
 * argument reduction of 10^4 .. 10^11 bits) is not one the lobe rule can
 * follow anyway, and the deep shell would cost hours.  The test is the TREND
 * -- a sample over NI_OSE_COST_MIN seconds costing NI_OSE_COST_RATIO times
 * the one NI_OSE_COST_LAG samples further out -- not the level: an
 * MPFR-valued parameter (a 60-digit a in x^a Sin[a/(2 - x)]) makes every
 * sample cost milliseconds, flatly, and must still be probed.  Cost is CPU
 * time: a sample preempted by another process is not a costlier sample.
 *
 * Reading the process CPU clock costs about a microsecond (a system call),
 * two per sample, which was most of the cost of a trivial integral (46 probe
 * samples of a compiled integrand at ~0.1 us each).  So each sample is timed
 * by the monotonic clock (tens of nanoseconds), and the CPU clock is read
 * only from the first sample whose elapsed time exceeds NI_OSE_CPU_FROM (the
 * CPU reads are then under 2% of a sample).  The trend test compares only
 * CPU-timed samples -- the trigger sample itself is elapsed time, which a
 * preemption can inflate, so it can never trip the test; the next sample is
 * CPU-timed, and a cost that really grows trips it there. */
#define NI_OSE_COST_RATIO 6.0
#define NI_OSE_COST_MIN   2e-3
#define NI_OSE_COST_LAG   8
#define NI_OSE_CPU_FROM   5e-5

/* One log-uniform scan of npts distances over [10^lo, 10^hi] (outer edge
 * first), stopping once `need` sign changes are seen (return 1) or can no
 * longer be reached (0); -1 when the probe gave up or the cost trend tripped
 * (then *gaveup is set).  *best receives the larger of the Re / Im
 * sign-change counts. */
static int ni_osc_scan(NiOseSign probe, void* pc, double lo, double hi,
                       int npts, int need, int* best, double* growth,
                       bool* gaveup) {
    int scr = 0, sci = 0, pr = 0, pi = 0;
    double cost[NI_OSE_POINTS * NI_OSE_REFINE];
    bool cpu_timed[NI_OSE_POINTS * NI_OSE_REFINE];
    bool cpu_on = false;        /* CPU clock read from the next sample on */
    double c0 = 0.0;            /* cost of the first CPU-timed sample      */
    int lag = NI_OSE_COST_LAG * (npts / NI_OSE_POINTS);
    *best = 0;
    for (int i = 0; i < npts; i++) {
        int left = npts - i;
        if (*best + left < need) return 0;
        double e = hi - (hi - lo) * ((double)i + 0.5) / (double)npts;
        int sr, si;
        bool timed = cpu_on;
        double w0 = mth_mono_seconds();
        double t0 = timed ? mth_cpu_seconds() : 0.0;
        int st = probe(pc, pow(10.0, e), &sr, &si);
        double dt = timed ? mth_cpu_seconds() - t0 : mth_mono_seconds() - w0;
        cost[i] = dt;
        cpu_timed[i] = timed;
        if (!cpu_on && dt > NI_OSE_CPU_FROM) cpu_on = true;
        if (timed && c0 == 0.0) c0 = dt;
        if (timed && i >= lag && cpu_timed[i - lag] && dt > NI_OSE_COST_MIN
            && dt > NI_OSE_COST_RATIO * cost[i - lag]) { *gaveup = true; return -1; }
        if (st < 0) { *gaveup = true; return -1; }   /* the probe gave up */
        if (st == 0) continue;
        if (sr != 0) { if (pr != 0 && sr != pr) scr++; pr = sr; }
        if (si != 0) { if (pi != 0 && si != pi) sci++; pi = si; }
        *best = scr > sci ? scr : sci;
        if (*best >= need) {
            /* how much dearer the samples got across the shell */
            if (timed && dt > NI_OSE_COST_MIN && c0 > 0.0) *growth = dt / c0;
            return 1;
        }
    }
    return 0;
}

static bool ni_osc_shell(NiOseSign probe, void* pc, double lo, double hi,
                         double* growth, bool* gaveup) {
    *growth = 1.0;
    int best = 0;
    /* the coarse scan, run to its end only while it can still be ambiguous */
    int st = ni_osc_scan(probe, pc, lo, hi, NI_OSE_POINTS, NI_OSE_MIN_SC,
                         &best, growth, gaveup);
    if (st != 0) return st > 0;
    if (best < NI_OSE_AMBIG) return false;
    int fine = NI_OSE_POINTS * NI_OSE_REFINE;
    return ni_osc_scan(probe, pc, lo, hi, fine, (fine - 1) / 4, &best, growth,
                       gaveup) > 0;
}

bool ni_osc_endpoint_probe(NiOseSign probe, void* pc, bool* gaveup) {
    /* the deep shell is 10^5 times nearer: not entered when the samples of
     * the shallow one already grew dearer toward the endpoint */
    double g1, g2;
    bool gu = false;
    bool hit = ni_osc_shell(probe, pc, -6.0, -4.0, &g1, &gu)
            && !(g1 > NI_OSE_COST_RATIO)
            && ni_osc_shell(probe, pc, -11.0, -9.0, &g2, &gu);
    if (gaveup) *gaveup = gu;
    return hit;
}

typedef struct { NiCtx* c; double a, b; int side; } NiOseMachProbe;

/* A sample that leaves the double range stops the probe: the samples are
 * taken from the outside in, and one nearer the endpoint can cost without
 * bound (Cos[Exp[1/x]] at x = 10^-11 is the cosine of a number with 10^11
 * integer bits).  The flag stays set, so a machine pass is still re-run in
 * MPFR as any other out-of-range sample asks. */
static int ni_ose_machine_sign(void* vp, double d, int* sr, int* si) {
    NiOseMachProbe* q = (NiOseMachProbe*)vp;
    double span = q->b - q->a;
    double x = (q->side > 0) ? q->a + span * d : q->b - span * d;
    if (x == q->a || x == q->b) return 0;
    NiContext* cx = q->c->cx;
    bool saved = cx->beyond;
    if (saved && !cx->escalated) return -1;   /* the pass is already void */
    cx->beyond = false;
    double _Complex v;
    int st = ni_probe_machine(q->c, x, &v);
    bool beyond = cx->beyond;
    cx->beyond = saved || beyond;
    if (beyond || st < 0) return -1;
    if (st == 0) return 0;
    *sr = (creal(v) > 0) - (creal(v) < 0);
    *si = (cimag(v) > 0) - (cimag(v) < 0);
    return 1;
}

/* The machine-precision test of one endpoint (side +1: a, -1: b).  *gaveup
 * (may be NULL) is set when the probe gave up (a sample left the double range,
 * or the cost trend tripped) rather than reaching a verdict: the endpoint may
 * then still oscillate, beyond what can be sampled there (ni_try_phase_coord). */
bool ni_osc_endpoint_machine(NiCtx* c, double a, double b, int side, bool* gaveup) {
    NiOseMachProbe q = { c, a, b, side };
    return ni_osc_endpoint_probe(ni_ose_machine_sign, &q, gaveup);
}

static bool ni_endpoint_singular(NiCtx* c, double a, double b, int side) {
    double span = b - a;
    double mref = 0.0, mmax = 0.0;
    for (int k = 1; k <= 8; k++) {
        double d = span * pow(10.0, -(double)k);
        double x = (side > 0) ? a + d : b - d;
        double _Complex v;
        if (!ni_sample_machine(c, x, &v)) return true;   /* non-numeric at endpoint */
        double m = cabs(v);
        if (k == 1) mref = m;
        if (m > mmax) mmax = m;
    }
    return mmax > 1.0e3 && mmax > 1.0e2 * fmax(1.0, mref);
}

/* Handle a singular endpoint of the real interval [a,b] by the exponential
 * coordinate map  x = a + (b−a)e^{-t}  (or its mirror for a singular b), which
 * carries the singularity to t → ∞ where the map Jacobian (b−a)e^{-t} damps it,
 * then integrates the resulting half line.  An oscillatory singularity yields a
 * non-decaying oscillation on the half line, which the exp-sinh rule cannot
 * resolve but the integrate-between-the-zeros + Wynn extrapolation can.  This is
 * the engine behind Method -> "OscillatorySingularity".  When `force` is false
 * only endpoints detected singular are transformed; when true (explicit method)
 * both endpoints are tried and the better-converged result kept. */
/* One exponential-endpoint piece: x = end_a +- span e^-z on z in [0, oo),
 * exp-sinh first, then between the zeros + Wynn. */
static NiAtt ni_endpoint_piece(NiCtx* ctx, NiMapMode mode, double end, double span,
                               const NiOpts* o, double reltol, bool osc) {
    ctx->span = span; ctx->map_mode = mode; ctx->end_a = end;
    double _Complex v = NAN; double err = INFINITY;
    /* exp-sinh only when the endpoint is not known to oscillate: on the
     * non-decaying oscillation the map makes of an oscillatory singularity
     * it spends every level and declines (two thirds of the cost of an
     * x^a Sin[a/(2 - x)] inside an optimiser) */
    bool conv = !osc && dequad_halfline_machine(ni_sample_machine, ctx, 0.0, reltol,
                                                ni_de_levels(o), &v, &err);
    if (!conv) {
        double _Complex ov; double oerr;
        /* the lobe extrapolation is asked for three digits beyond the goal
         * (to at most 1e-13): it converges geometrically, so this costs a few
         * lobes, and it met an Automatic 1e-8 with 8 digits where the rules
         * of the other paths overshoot to 11-12 */
        double ort = fmax(reltol * 1e-3, 1e-13);
        if (ort > reltol) ort = reltol;
        if (osc_integrate_machine(ni_sample_machine, ctx, 0.0, 0.0, true,
                                  ort, NI_OSC_HALFLINE_LOBES, &ov, &oerr)) {
            v = ov; err = oerr; conv = true;
        } else if (isfinite(oerr) && isfinite(creal(ov)) && isfinite(cimag(ov))) {
            v = ov; err = oerr;     /* the extrapolation, unconverged */
        }
    }
    ctx->map_mode = NI_MAP_AFFINE;
    NiAtt at;
    at.have = isfinite(creal(v)) && isfinite(cimag(v));
    at.conv = conv; at.val = v; at.err = err;
    return at;
}

static NiAtt ni_try_endpoint_sing(NiCtx* ctx, double a, double b,
                                  const NiOpts* o, bool force, int osc_lo, int osc_hi) {
    NiAtt best = { false, false, 0.0, INFINITY };
    /* Only meaningful on the plain real axis (not an affine contour segment). */
    if (!(b > a) || ctx->map_mode != NI_MAP_AFFINE
        || creal(ctx->x_scale) != 1.0 || cimag(ctx->x_scale) != 0.0
        || ctx->x_shift != 0.0) return best;

    double reltol, abstol;
    ni_machine_tols(o, &reltol, &abstol);
    /* Transform only an endpoint detected singular -- by magnitude, or as an
     * oscillatory singularity of bounded amplitude (Cos[Log[x]/x]): the
     * exponential map damps a singularity at the z -> oo end only, so applying
     * it to a regular endpoint (the wrong mirror) would instead sample the
     * *other*, singular end at z = 0 and converge to the wrong value.  Both
     * ends singular (Sin[1/(x (1 - x))]): the range is split at its midpoint
     * and each half mapped at its own end.  With an explicit method (`force`)
     * and no endpoint detected singular, fall back to trying both mirrors. */
    /* osc_lo / osc_hi: the caller's oscillation verdict (1/0), or -1 */
    bool olo = osc_lo >= 0 ? osc_lo > 0 : ni_osc_endpoint_machine(ctx, a, b, +1, NULL);
    bool ohi = osc_hi >= 0 ? osc_hi > 0 : ni_osc_endpoint_machine(ctx, a, b, -1, NULL);
    bool lo = olo || ni_endpoint_singular(ctx, a, b, +1);
    bool hi = ohi || ni_endpoint_singular(ctx, a, b, -1);
    if (lo && hi) {
        double m = a + 0.5 * (b - a);
        NiAtt p1 = ni_endpoint_piece(ctx, NI_MAP_EXP_LO, a, m - a, o, reltol, olo);
        NiAtt p2 = ni_endpoint_piece(ctx, NI_MAP_EXP_HI, b, b - m, o, reltol, ohi);
        best.have = p1.have && p2.have;
        best.conv = p1.conv && p2.conv;
        best.val = p1.val + p2.val;
        best.err = p1.err + p2.err;
        return best;
    }
    if (lo) return ni_endpoint_piece(ctx, NI_MAP_EXP_LO, a, b - a, o, reltol, olo);
    if (hi) return ni_endpoint_piece(ctx, NI_MAP_EXP_HI, b, b - a, o, reltol, ohi);
    if (force) {
        ni_consider(&best, ni_endpoint_piece(ctx, NI_MAP_EXP_LO, a, b - a, o, reltol, false));
        ni_consider(&best, ni_endpoint_piece(ctx, NI_MAP_EXP_HI, b, b - a, o, reltol, false));
    }
    return best;
}

/* ------------------------------------------------------------------ *
 *  Phase coordinate at an oscillatory endpoint                        *
 * ------------------------------------------------------------------ */

/* An integrand amp(x) K(g(x)) -- K one of cos, sin, e^{i .} -- whose phase g
 * is monotone near an endpoint and unbounded there is, in the phase itself as
 * the coordinate, a Fourier integral on a half line:
 *
 *     Int_end^{x0} amp K(g) dx  =  Int_{v0}^{oo} amp(x(v)) K(s v) / |g'(x(v))| dv,
 *
 * s = +-1 the sign that sends v = s g to +oo at the endpoint and x(v) the
 * inverse of the phase.  The zeros of K are then equally spaced, and the
 * between-the-zeros + Wynn rule (oscint.c) needs a few dozen lobes.  It is the
 * rule for a phase that grows faster than any power of 1/distance --
 * Cos[Exp[1/x]] on [0, 1], whose phase overflows a double inside x < 1/709:
 * the exponential endpoint map turns that phase into e^(e^z), whose lobes the
 * zero finder cannot follow, and the integrand cannot even be sampled near the
 * endpoint (the oscillation probe gives up there).  In the phase coordinate the
 * same integral is cos(v)/(v Log[v]^2) on [e^2, oo): every sample stays in the
 * double range.  The inverse x(v) is computed numerically, by Newton's method
 * on the distance to the endpoint safeguarded by a bracket, so no particular
 * form of the phase is needed beyond a closed-form derivative. */
/* v(d) = s g(end + side d); false when not a finite real.  *over is set
 * when the phase left the double range (it is then larger than any finite v:
 * the endpoint side of the bracket). */
static bool ni_pm_v(NiPhaseMap* pm, double d, double* v, bool* over) {
    *over = false;
    double x = pm->end + pm->side * d;
    NiContext* cx = pm->cg.cx;
    bool saved = cx->beyond;
    cx->beyond = false;
    double _Complex z;
    bool ok = ni_sample_machine(&pm->cg, x, &z);
    bool beyond = cx->beyond;
    cx->beyond = saved;
    if (!ok) { *over = beyond; return false; }
    if (fabs(cimag(z)) > 1e-12 * (1.0 + fabs(creal(z)))) return false;
    *v = pm->s * creal(z);
    return isfinite(*v);
}

/* dv/dd at distance d (finite real), else false (*over as in ni_pm_v). */
static bool ni_pm_dv2(NiPhaseMap* pm, double d, double* dv, bool* over) {
    double _Complex z;
    NiContext* cx = pm->cgp.cx;
    bool saved = cx->beyond;
    cx->beyond = false;
    bool ok = ni_sample_machine(&pm->cgp, pm->end + pm->side * d, &z);
    *over = cx->beyond;
    cx->beyond = saved;
    if (!ok) return false;
    if (fabs(cimag(z)) > 1e-12 * (1.0 + fabs(creal(z)))) return false;
    *dv = pm->s * pm->side * creal(z);
    return isfinite(*dv) && *dv != 0.0;
}
static bool ni_pm_dv(NiPhaseMap* pm, double d, double* dv) {
    bool over;
    return ni_pm_dv2(pm, d, dv, &over);
}

/* The distance d in (0, d0] with v(d) = v (v >= v(d0)): Newton on d inside a
 * bracket [dlo, dhi] with v(dlo) >= v >= v(dhi), bisection (geometric, the
 * distances span many decades) whenever a step leaves it. */
bool ni_pm_invert(NiPhaseMap* pm, double v, double* dout) {
    double dhi = pm->d0, dlo = pm->dlast;
    double vlo; bool over;
    /* walk the near side of the bracket toward the endpoint */
    for (int k = 0; ; k++) {
        if (k > 2100 || !(dlo > 0.0)) return false;
        if (ni_pm_v(pm, dlo, &vlo, &over)) {
            if (vlo >= v) break;
            dhi = dlo;
        } else if (!over) return false;
        else break;
        dlo *= 0.5;
    }
    double d = sqrt(dlo * dhi);
    for (int it = 0; it < 200; it++) {
        double vd, dv;
        if (!ni_pm_v(pm, d, &vd, &over)) {
            if (!over) return false;
            dlo = d;
        } else {
            if (vd == v) break;
            if (vd > v) dlo = d; else dhi = d;
            if (ni_pm_dv(pm, d, &dv)) {
                double dn = d - (vd - v) / dv;
                if (dn > dlo && dn < dhi) {
                    bool done = fabs(dn - d) <= 4e-16 * d;
                    d = dn;
                    if (done) break;
                    continue;
                }
            }
        }
        if (dhi - dlo <= 4e-16 * dhi) break;
        d = sqrt(dlo * dhi);
        if (!(d > dlo && d < dhi)) d = 0.5 * (dlo + dhi);
    }
    pm->dlast = d;
    *dout = d;
    return true;
}

/* The integrand in the phase coordinate. */
bool ni_pm_sample(void* vp, double v, double _Complex* out) {
    NiPhaseMap* pm = (NiPhaseMap*)vp;
    double d, dv;
    if (!ni_pm_invert(pm, v, &d) || !ni_pm_dv(pm, d, &dv)) return false;
    double _Complex amp;
    if (!ni_sample_machine(&pm->camp, pm->end + pm->side * d, &amp)) return false;
    double u = pm->s * v;
    /* e^{iu} is integrated as its cosine and sine parts (pm->kind is COS or
     * SIN by then), so each half-line integrand has a real lobe structure */
    double _Complex k = (pm->kind == LEVIN_KERNEL_COS) ? cos(u) : sin(u);
    *out = amp * k / fabs(dv);
    return isfinite(creal(*out)) && isfinite(cimag(*out));
}


/* amp K(g) with K = cos | sin | e^{i .}: the kernel, the phase g, its closed
 * form derivative g' and the amplitude (all owned on success).  An amplitude
 * that oscillates on its own would leave a second phase: no. */
bool ni_pm_detect(const Expr* body, const char* var, LevinKernel* kind,
                         Expr** g, Expr** gp, Expr** amp) {
    Expr* fb = expr_copy((Expr*)body);
    if (levin_is_head(fb, SYM_Times)) {
        fb = expr_unshare(fb);
        eval_flatten_args(fb, SYM_Times);
    }
    bool ok = levin_detect_kernel(fb, var, kind, g, amp);
    expr_free(fb);
    if (!ok) return false;
    if (nc_has_phase(*amp, var)) { expr_free(*g); expr_free(*amp); return false; }
    *gp = levin_phase_derivative(*g, var);
    if (!*gp) { expr_free(*g); expr_free(*amp); return false; }
    return true;
}

void ni_pm_teardown(NiPhaseMap* pm) {
    NiCtx* cs[3] = { &pm->cg, &pm->cgp, &pm->camp };
    for (int i = 0; i < 3; i++) {
        autocompiled_free(cs[i]->ac);
        autocompiled_free(cs[i]->ac_prec);
        cs[i]->ac = NULL; cs[i]->ac_prec = NULL;
    }
    expr_free(pm->g); expr_free(pm->gp); expr_free(pm->amp);
    pm->g = pm->gp = pm->amp = NULL;
}

/* The machine phase map of the integrand of `ctx` (machine precision, plain
 * real axis) at endpoint `side` of [a, b]: false (nothing to tear down) when
 * the integrand is not amp K(g) with a phase monotone and unbounded there.
 * The split point x0 = end + side d0 is where the phase is monotone on
 * (end, x0] -- dv/dd of one sign at 48 distances, halving from x0 -- and
 * unbounded at the end (it leaves the double range, or grows past 10^4
 * lobes); tried at half, an eighth and a sixty-fourth of the span. */
bool ni_pm_setup(NiCtx* ctx, double a, double b, int side, NiPhaseMap* pm) {
    if (!(b > a) || ctx->map_mode != NI_MAP_AFFINE
        || creal(ctx->x_scale) != 1.0 || cimag(ctx->x_scale) != 0.0
        || ctx->x_shift != 0.0) return false;
    if (!ni_pm_detect(ctx->body, ctx->bind->name, &pm->kind, &pm->g, &pm->gp, &pm->amp))
        return false;
    /* each derived body compiles on its own (freed by ni_pm_teardown) */
    pm->cg = *ctx;   ni_ctx_rebody(&pm->cg, pm->g);
    pm->cgp = *ctx;  ni_ctx_rebody(&pm->cgp, pm->gp);
    pm->camp = *ctx; ni_ctx_rebody(&pm->camp, pm->amp);
    pm->cg.ac_enabled = pm->cgp.ac_enabled = pm->camp.ac_enabled = true;
    pm->end = side > 0 ? a : b;
    pm->side = side;
    pm->s = 1.0;
    double span = b - a;
    static const double fr[3] = { 0.5, 0.125, 1.0 / 64.0 };
    for (int t = 0; t < 3; t++) {
        double d0 = fr[t] * span, v0, dv;
        bool over;
        pm->s = 1.0;
        if (!ni_pm_v(pm, d0, &v0, &over) || !ni_pm_dv(pm, d0, &dv)) continue;
        /* v must grow toward the endpoint: dv/dd < 0 */
        if (dv > 0.0) { pm->s = -1.0; v0 = -v0; }
        bool mono = true, unbounded = false;
        double vprev = v0, dd = d0;
        for (int j = 1; j <= 48 && mono; j++) {
            dd *= 0.5;
            double vj, dvj;
            if (!ni_pm_v(pm, dd, &vj, &over)) {
                if (over) unbounded = true;
                else mono = false;
                break;
            }
            if (!ni_pm_dv2(pm, dd, &dvj, &over)) {
                if (over) unbounded = true;
                else mono = false;
                break;
            }
            if (!(dvj < 0.0) || !(vj > vprev)) mono = false;
            vprev = vj;
            if (vj - v0 > 2e4 * M_PI) { unbounded = true; break; }
        }
        if (mono && unbounded) {
            pm->d0 = d0;
            pm->dlast = d0;
            return true;
        }
    }
    ni_pm_teardown(pm);
    return false;
}

/* The phase-coordinate rule at endpoint `side` of [a, b]; have=false when the
 * integrand is not amp K(g) with a phase monotone and unbounded there. */
static NiAtt ni_try_phase_coord(NiCtx* ctx, double a, double b, const NiOpts* o,
                                int side) {
    NiAtt out = { false, false, 0.0, INFINITY };
    NiPhaseMap pm;
    if (!ni_pm_setup(ctx, a, b, side, &pm)) return out;
    double v0; bool over;
    if (ni_pm_v(&pm, pm.d0, &v0, &over)) {
        double reltol, abstol;
        ni_machine_tols(o, &reltol, &abstol);
        /* as the exponential-map lobes (ni_endpoint_piece): three digits
         * beyond the goal, to at most 1e-13 */
        double ort = fmax(reltol * 1e-3, 1e-13);
        if (ort > reltol) ort = reltol;
        double _Complex ov; double oerr;
        bool conv;
        if (pm.kind == LEVIN_KERNEL_EXP) {
            /* amp e^{iu} = amp cos u + i amp sin u */
            double _Complex oc, os; double ec, es;
            pm.kind = LEVIN_KERNEL_COS;
            bool cc = osc_integrate_machine(ni_pm_sample, &pm, v0, 0.0, true,
                                            ort, NI_PHASE_COORD_LOBES, &oc, &ec);
            pm.kind = LEVIN_KERNEL_SIN;
            pm.dlast = pm.d0;
            bool cs = osc_integrate_machine(ni_pm_sample, &pm, v0, 0.0, true,
                                            ort, NI_PHASE_COORD_LOBES, &os, &es);
            conv = cc && cs;
            ov = oc + I * os;
            oerr = ec + es;
        } else {
            conv = osc_integrate_machine(ni_pm_sample, &pm, v0, 0.0, true,
                                         ort, NI_PHASE_COORD_LOBES, &ov, &oerr);
        }
        if (isfinite(creal(ov)) && isfinite(cimag(ov)) && isfinite(oerr)) {
            double x0 = pm.end + side * pm.d0;
            NiAtt rest = side > 0 ? ni_core_finite(ctx, x0, b, o)
                                  : ni_core_finite(ctx, a, x0, o);
            if (rest.have) {
                out.have = true;
                out.conv = conv && rest.conv;
                out.val = ov + rest.val;
                out.err = oerr + rest.err;
            }
        }
    }
    ni_pm_teardown(&pm);
    return out;
}

/* An algebraic or logarithmic singularity at an endpoint c != 0 (see
 * ni_singular_at, nint_preproc.c): the integral is taken in the offset
 * t = |x - c| with the integrand re-expanded about c, so that the rules can
 * reach the singular point itself (at t = 0) instead of stopping an ulp of c
 * short of it.  Both ends singular: split at the midpoint, each half in its
 * own offset.  false (nothing to do) when neither end qualifies. */
static NiAtt ni_piece(NiCtx* ctx, double c, double s, double len, const NiOpts* o,
                      bool* ok) {
    NiAtt none = { false, false, 0.0, INFINITY };
    const char* var = ctx->bind->name;
    Expr* nb = ni_shift_about(ctx->body, var, c, s, len);
    if (!nb || !ni_mentions(nb, var)) { expr_free(nb); *ok = false; return none; }
    NiCtx nc;
    ni_ctx_init(&nc, nb, ctx->bind, ctx->spec, ctx->cx);
    nc.ac_enabled = ctx->ac_enabled;
    nc.ep_lo = 0.0; nc.ep_hi = len;
    NiAtt r = ni_core_finite(&nc, 0.0, len, o);
    autocompiled_free(nc.ac);
    autocompiled_free(nc.ac_prec);
    expr_free(nb);
    *ok = r.have;
    return r;
}

static bool ni_try_endpoint_shift(NiCtx* ctx, double a, double b, const NiOpts* o,
                                  NiAtt* out) {
    if (!(b > a) || ctx->map_mode != NI_MAP_AFFINE || creal(ctx->x_scale) != 1.0
        || cimag(ctx->x_scale) != 0.0 || ctx->x_shift != 0.0
        || ctx->spec.mode != NUMERIC_MODE_MACHINE)
        return false;
    const char* var = ctx->bind->name;
    double span = b - a;
    bool sa = ni_singular_at(ctx->body, var, a, span);
    bool sb = ni_singular_at(ctx->body, var, b, span);
    bool lo = sa && a != 0.0, hi = sb && b != 0.0;
    if (!lo && !hi) return false;
    bool ok = true;
    NiAtt r = { false, false, 0.0, INFINITY };
    if (sa && sb) {
        double m = a + 0.5 * span;
        NiAtt p1 = lo ? ni_piece(ctx, a, 1.0, m - a, o, &ok) : ni_core_finite(ctx, a, m, o);
        if (!p1.have) return false;
        NiAtt p2 = hi ? ni_piece(ctx, b, -1.0, b - m, o, &ok) : ni_core_finite(ctx, m, b, o);
        if (!p2.have || !ok) return false;
        r.have = true; r.conv = p1.conv && p2.conv;
        r.val = p1.val + p2.val; r.err = p1.err + p2.err;
    } else {
        r = lo ? ni_piece(ctx, a, 1.0, span, o, &ok) : ni_piece(ctx, b, -1.0, span, o, &ok);
        if (!ok) return false;
    }
    *out = r;
    return true;
}

/* Integrate over the finite real parameter interval [a,b] with the variable
 * already configured in `ctx` (directly, or through an affine abscissa map for
 * a complex segment).  Gauss-Kronrod samples strictly interior abscissae, so it
 * never evaluates a singular endpoint (no spurious 1/0 messages); for Automatic
 * it falls back to the endpoint-robust tanh-sinh rule, then — at a detected
 * oscillatory endpoint singularity — to the exponential-endpoint transform, and
 * finally to between-the-zeros panel quadrature for a many-period integrand. */
NiAtt ni_core_finite(NiCtx* ctx, double a, double b, const NiOpts* o) {
    double reltol, abstol;
    ni_machine_tols(o, &reltol, &abstol);
    NiAtt best = { false, false, 0.0, INFINITY };
    /* a named rule or strategy (nint_rules.c) */
    if (ni_rules_engaged(o)) return ni_rules_core_finite(ctx, a, b, o);
    if (o->method == NI_LEVIN) {
        /* Genuine Levin collocation for a detected f·{cos g|sin g|e^{ig}}
         * kernel.  When collocation does not apply or does not converge (a
         * phase singular at an endpoint, e.g. Sin[1/x] at 0; weak oscillation;
         * a non-Levin kernel) fall back through the same cascade Automatic
         * uses: adaptive Gauss-Kronrod, the endpoint-robust tanh-sinh rule, the
         * exponential endpoint-singularity transform (only for a *detected*
         * singular end — forcing the wrong mirror would converge to a wrong
         * value), and finally between-the-zeros panel quadrature. */
        ni_consider(&best, ni_try_levin_collocation(ctx, a, b, o, reltol));
        if (!best.conv) ni_consider(&best, ni_try_gk(ctx, a, b, o, reltol, abstol));
        if (ni_cascade_more(ctx, &best)) ni_consider(&best, ni_try_de(ctx, a, b, o, reltol));
        if (ni_cascade_more(ctx, &best)) ni_consider(&best, ni_try_endpoint_sing(ctx, a, b, o, false, -1, -1));
        if (ni_cascade_more(ctx, &best)) ni_consider(&best, ni_try_osc(ctx, a, b, reltol));
    } else if (o->method == NI_DE) {
        ni_consider(&best, ni_try_de(ctx, a, b, o, reltol));
    } else if (o->method == NI_OSCSING) {
        ni_consider(&best, ni_try_endpoint_sing(ctx, a, b, o, true, -1, -1));
    } else if (o->method == NI_TRAP || o->method == NI_RIEMANN
               || o->method == NI_NEWTONCOTES) {
        ni_consider(&best, ni_try_ncr(ctx, a, b, o, reltol, abstol));
    } else {
        NiAtt es;
        if (o->method == NI_AUTO && ni_try_endpoint_shift(ctx, a, b, o, &es)) return es;
        /* An oscillatory endpoint singularity first, and its rule's verdict
         * is final: Gauss-Kronrod and tanh-sinh under-sample the ever-faster
         * oscillation and can settle on a wrong value (Cos[Log[x]/x] on
         * [0, 1]: 0.32397 for 0.32473, with no warning). */
        if (o->method == NI_AUTO && ctx->map_mode == NI_MAP_AFFINE
            && creal(ctx->x_scale) == 1.0 && cimag(ctx->x_scale) == 0.0
            && ctx->x_shift == 0.0 && b > a
            /* an integrand that cannot oscillate (ni_body_nonoscillatory)
             * has no oscillatory endpoint: no probe */
            && !ni_ctx_osc_free(ctx)) {
            /* A probe that gave up at an endpoint the phase-coordinate rule
             * can take (a phase unbounded there, of closed-form derivative)
             * settles that end; the probe's out-of-range samples are then no
             * reason to discard the machine pass. */
            NiContext* cx = ctx->cx;
            bool gaveup = false;
            bool beyond0 = cx->beyond;
            int olo = ni_osc_endpoint_machine(ctx, a, b, +1, &gaveup);
            if (gaveup && !beyond0) {
                bool b1 = cx->beyond;
                cx->beyond = false;
                NiAtt pc = ni_try_phase_coord(ctx, a, b, o, +1);
                if (pc.have && !cx->beyond) return pc;
                cx->beyond = b1 || cx->beyond;
            }
            beyond0 = cx->beyond;
            int ohi = ni_osc_endpoint_machine(ctx, a, b, -1, &gaveup);
            if (gaveup && !beyond0) {
                bool b1 = cx->beyond;
                cx->beyond = false;
                NiAtt pc = ni_try_phase_coord(ctx, a, b, o, -1);
                if (pc.have && !cx->beyond) return pc;
                cx->beyond = b1 || cx->beyond;
            }
            if (olo || ohi) {
                NiAtt os = ni_try_endpoint_sing(ctx, a, b, o, false, olo, ohi);
                if (os.have) return os;
            }
        }
        ni_consider(&best, ni_try_gk(ctx, a, b, o, reltol, abstol));
        if (ni_cascade_more(ctx, &best) && (o->method == NI_AUTO || !best.have))
            ni_consider(&best, ni_try_de(ctx, a, b, o, reltol));
        /* Levin collocation: when the smooth/tanh-sinh rules fail, a detected
         * f·{cos|sin|e^{i}} kernel oscillating too fast for Gauss-Kronrod is
         * resolved exactly by collocation (self-gated; returns nothing if the
         * integrand is not of Levin form or the oscillation is too weak). */
        if (ni_cascade_more(ctx, &best) && o->method == NI_AUTO)
            ni_consider(&best, ni_try_levin_collocation(ctx, a, b, o, reltol));
        /* Oscillatory endpoint singularity: spread the singular endpoint onto a
         * half line by the exponential map and integrate between the zeros. */
        if (ni_cascade_more(ctx, &best) && o->method == NI_AUTO)
            ni_consider(&best, ni_try_endpoint_sing(ctx, a, b, o, false, -1, -1));
        /* Oscillatory fallback: neither GK (a subdivision per half-period) nor
         * tanh-sinh (assumes endpoint decay) converges on a many-period
         * integrand; integrate between the zeros instead. */
        if (ni_cascade_more(ctx, &best) && o->method == NI_AUTO)
            ni_consider(&best, ni_try_osc(ctx, a, b, reltol));
    }
    return best;
}

#ifdef USE_MPFR
/* Machine precision cannot integrate a power singularity |x - a|^p whose
 * mass lies below the double range: a share ~2^(-1022 q), q = 1 + p, sits
 * closer to the endpoint than the smallest normal double, which is half of
 * the integral for x^(-999/1000) E^-x on [0, 1] (the rules returned 131 and
 * 538 for 999.2).  Detected like the MPFR path does (consistent log-log slopes
 * at three distances), such an integral is handed to the MPFR pass, whose
 * power substitution takes the singular factor exactly. */
static bool ni_machine_power_below_range(NiCtx* c, double a, double b) {
    double span = b - a;
    /* A probe sample that leaves the double range is no verdict on the
     * integral: the rules that sample there themselves raise NiContext.beyond, but
     * the probe must not -- 2^-12 from 0 is already past the double range of
     * Cos[Exp[1/x]], which the phase-coordinate rule integrates at machine
     * precision without sampling there (the flag sent it to an MPFR pass that
     * took the cosine of 10^1000-sized phases, 8 s for 1 digit). */
    bool beyond0 = c->cx->beyond;
    bool hit = false;
    for (int side = 1; side >= -1 && !hit; side -= 2) {
        double end = side > 0 ? a : b;
        double l[3];
        const int ks[3] = { 12, 24, 36 };
        bool ok = true;
        for (int i = 0; i < 3 && ok; i++) {
            double x = end + side * ldexp(span, -ks[i]);
            double _Complex v;
            /* an intermediate past the double range (ni_probe_machine) is no
             * power law, and the deeper samples would only cost more */
            if (x == end || ni_probe_machine(c, x, &v) <= 0 || !(cabs(v) > 0.0)) ok = false;
            else l[i] = log2(cabs(v));
        }
        if (!ok) continue;
        double p1 = -(l[1] - l[0]) / 12.0, p2 = -(l[2] - l[1]) / 12.0;
        if (!(fabs(p1 - p2) <= 1e-3 * (1.0 + fabs(p2)))) continue;
        double q = 1.0 + p2;
        if (q > 0.0 && 1022.0 * q < 60.0) hit = true;
    }
    c->cx->beyond = beyond0;
    return hit;
}
#endif

/* The default AccuracyGoal is a ~16-digit ABSOLUTE floor, 10^-15.95: the
 * combined tolerance 10^-a + |I| 10^-p is met as soon as the error is below it.
 * That is a statement about the integrand's units, not about the integral: for
 * an integrand of size 1e-54 (Gamma[z]^3 on a circle about z = -20, a residue
 * of 3.19e-54) the floor is met by any estimate at all, and the rules stopped
 * after their first panel, three digits off.  When the user has not set
 * AccuracyGoal, the floor is therefore taken relative to the integrand's own
 * scale -- max |f| over seven interior points (sampled through the integral's own,
 * compiled, sampler) times the length of the range --
 * whenever that scale is below 1 (a larger integrand keeps the absolute floor,
 * which its relative goal dominates anyway).  The scaled floor plays the same
 * role at every magnitude: it lets an integral that cancels to ~0 against an
 * O(1) integrand stop, without letting a tiny integrand stop early. */
static void ni_scale_accuracy_floor(NiCtx* ctx, double a, double b, NiOpts* o) {
    if (o->acc_goal_user || o->prec_mpfr || !(o->acc_goal > 0.0) || !isfinite(o->acc_goal))
        return;
    double span = fabs(b - a);
    if (!(span > 0.0) || !isfinite(span)) return;
    /* middle first: a sample already of size >= 1/span settles it */
    static const double fr[7] = { 0.5, 0.2113, 0.7887, 0.0731, 0.9269, 0.3473, 0.6527 };
    double mag = 0.0;
    bool any = false;
    arith_warnings_mute_push();
    for (int i = 0; i < 7 && !(mag * span >= 1.0); i++) {
        double _Complex v;
        if (ni_sample_machine(ctx, a + fr[i] * (b - a), &v)) {
            double m = cabs(v);
            if (m > mag) mag = m;
            any = true;
        }
    }
    arith_warnings_mute_pop();
    double scale = mag * span;
    if (!any || !(scale > 0.0) || scale >= 1.0) return;
    o->acc_goal += -log10(scale);
}

Expr* ni_run_1d_finite_real(Expr* body, const char* var,
                                   double a, double b, const NiOpts* o) {
    NiBind bind;
    ni_bind_snapshot(&bind, var);
    NiCtx ctx;
    ni_ctx_init(&ctx, body, &bind, numeric_machine_spec(), o->cx);
    ctx.ac_enabled = true;

    double sign = 1.0;
    if (a > b) { double t = a; a = b; b = t; sign = -1.0; }
    ctx.ep_lo = a; ctx.ep_hi = b;

#ifdef USE_MPFR
    if (o->prec_mpfr) {
        ctx.spec.mode = NUMERIC_MODE_MPFR;
        ctx.spec.bits = o->bits;
        long bits = o->bits;
        mpfr_t re, im;
        mpfr_init2(re, bits); mpfr_init2(im, bits);
        double abserr;
        bool conv = ni_mpfr_finite(&ctx, a, b, o, re, im, &abserr);
        ni_bind_restore(&bind);
        Expr* out = ni_mpfr_result(re, im, sign, conv, abserr, o);
        mpfr_clears(re, im, (mpfr_ptr)0);
        autocompiled_free(ctx.ac);        /* MPFR branch returns here, before the */
        autocompiled_free(ctx.ac_prec);   /* machine-path free at the function end */
        return out;
    }
#endif

#ifdef USE_MPFR
    if (o->method == NI_AUTO && !o->cx->escalated
        && ni_machine_power_below_range(&ctx, a, b)) {
        o->cx->beyond = true;             /* re-run on the MPFR path */
        ni_bind_restore(&bind);
        autocompiled_free(ctx.ac);
        autocompiled_free(ctx.ac_prec);
        return NULL;
    }
#endif
    NiOpts so = *o;
    ni_scale_accuracy_floor(&ctx, a, b, &so);
    ctx.zero_run = false;
    /* A symmetric range and an exactly even or odd integrand: the half
     * [0, b] (ni_parity).  Even: twice the half.  Odd: 0 once the half
     * converges (a divergent odd integrand keeps the full range and its
     * warning). */
    int par = (so.method == NI_AUTO && a == -b && b > 0.0 && ni_parity_possible(&ctx, b))
            ? ni_parity(body, var) : 0;
    NiAtt best;
    best.have = false;
    if (par != 0) {
        ctx.ep_lo = 0.0;
        NiAtt h = ni_core_finite(&ctx, 0.0, b, &so);
        ctx.ep_lo = a;
        if (h.have && par > 0) {
            best = h;
            best.val *= 2.0; best.err *= 2.0;
        } else if (h.have && h.conv) {
            best = h;
            best.val = 0.0;
        }
    }
    if (!best.have) best = ni_core_finite(&ctx, a, b, &so);
    /* Every sample exactly 0: a vanishing integrand, or a feature (a narrow
     * peak the symbolic scan could not see) that no node reached.  The
     * starting partition is refined, 2^6, 2^9 and 2^12 equal panels, until a
     * sample is not 0; then that adaptive run is the answer.  Still 0:
     * NIntegrate::izero, as the integral may or may not be 0. */
    /* an integrand free of the variable (NIntegrate[0, ...]) is 0, no doubt */
    if (!ni_mentions(body, var)) ctx.zero_run = false;
    if (best.have && ctx.zero_run && best.val == 0.0
        && (so.method == NI_AUTO || so.method == NI_GK)) {
        double reltol, abstol;
        ni_machine_tols(&so, &reltol, &abstol);
        for (int k = 6; k <= 12 && ctx.zero_run; k += 3) {
            NiAtt r = ni_try_gk_n(&ctx, a, b, &so, reltol, abstol, 1 << k);
            if (!ctx.zero_run && r.have) best = r;
        }
    }
    if (best.have && ctx.zero_run && best.val == 0.0) ni_warn_izero(&so);
    ni_bind_restore(&bind);
    autocompiled_free(ctx.ac);
    autocompiled_free(ctx.ac_prec);

    if (!best.have) return NULL;        /* no numeric estimate at all */
    if (!best.conv) ni_warn_goal(&so, best.err, cabs(best.val));
    return ni_from_complex_d(best.val * sign);
}
