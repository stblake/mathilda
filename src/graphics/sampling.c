/* sampling.c — see sampling.h. */

#include "sampling.h"
#include <float.h>
#include <math.h>
#include <stdlib.h>

typedef struct {
    PlotPoint* pts;
    size_t     len;
    size_t     cap;
    long       max_points;     /* <= 0 means unbounded */
    bool       pending_break;  /* a gap is open; next pushed point gets break_before */
    bool       break_poles;    /* open a break inside a leaf cell that hides a pole */
} SampleBuf;

static void buf_init(SampleBuf* buf, long max_points) {
    buf->cap = 64;
    buf->pts = malloc(sizeof(PlotPoint) * buf->cap);
    buf->len = 0;
    buf->max_points = max_points;
    buf->pending_break = false;
    buf->break_poles = true;
}

static void buf_push(SampleBuf* buf, double x, double y) {
    if (buf->len == buf->cap) {
        buf->cap *= 2;
        buf->pts = realloc(buf->pts, sizeof(PlotPoint) * buf->cap);
    }
    buf->pts[buf->len].x = x;
    buf->pts[buf->len].y = y;
    buf->pts[buf->len].valid = true;
    buf->pts[buf->len].break_before = buf->pending_break;
    buf->pending_break = false;
    buf->len++;
}

static bool buf_over_budget(const SampleBuf* buf) {
    return buf->max_points > 0 && (long)buf->len >= buf->max_points;
}

/* Maximum vertical deviation of the curve from the straight chord a->b that
 * the renderer would draw, as a fraction of the displayed y-extent. Below this
 * the segment is accepted as visually flat. This is the PRIMARY refinement
 * driver: because deviation grows with the segment's curvature (the sagitta of
 * a chord is ~|f''|*h^2/8), a threshold this small makes the sample density
 * track curvature -- dense where the curve bends (the peaks of Sin, the ends of
 * x^3, the body of a Runge spike), sparse where it is straight (the steep but
 * locally linear zero-crossings of Sin, a sloped line). At ~1/1666 of the
 * y-range it sits comfortably under a pixel on a normal window, so accepted
 * segments read as smooth while the density stays curvature-proportional.
 * (A looser value lets ordinary smooth curves pass as "flat" at the initial
 * grid scale, leaving the chord cap below as the only refiner -- which keys on
 * slope, not curvature, and inverts the density.) */
#define FLAT_TOL 0.0006

/* Upper bound on the screen-space length of any accepted leaf segment, as a
 * fraction of the displayed frame (Euclidean over the x- and y-normalized
 * axes). This is a LOOSE BACKSTOP, not the primary driver: the deviation test
 * above keys on curvature, but it is blind to *steepness*, so where a curve is
 * steep but locally straight (e.g. Log[x] near 0, or any near-vertical approach
 * to an asymptote) the chord can be sub-pixel-accurate yet the sample points --
 * and the Mesh dots drawn at them -- spread far apart, thinning abruptly at a
 * grid boundary. Capping the chord length bounds that gap in BOTH axes at once.
 * It must stay generous (a large fraction of the frame): tightening it makes the
 * cap out-compete the curvature test on ordinary moderately-sloped curves and
 * pour samples into steep-but-straight stretches (Sin's zero-crossings) instead
 * of the curvy parts (Sin's peaks), inverting the intended density. At ~1/12 of
 * the frame it only ever binds where a single segment would otherwise leave a
 * conspicuous on-screen gap. */
#define MAX_CHORD_FRAC 0.08

static bool sample_one(PlotSampleFn fn, void* ctx, double x, double* y) {
    return fn(x, ctx, y) && isfinite(*y);
}

/* Clamp a sampled y into the displayed band [lo, hi] before the flatness test.
 * A degenerate band (lo >= hi) means "no clip" and returns y unchanged. */
static double clamp_band(double y, double lo, double hi) {
    if (!(lo < hi)) return y;
    if (y < lo) return lo;
    if (y > hi) return hi;
    return y;
}

/* Resolution of the singularity test (cell_singular).
 *
 * At floating-point resolution the difference between two neighbouring
 * samples of a CONTINUOUS f is not zero: it is the slope times the spacing,
 * plus the error of each evaluation.  Neither has anything to do with the
 * displayed height, which is tiny when most samples lie in a tail
 * (E^(-x^2) on {-20, 20}: 4*10^-45), so the floor a one-ulp difference must
 * clear to be a discontinuity is set by the cell itself:
 *
 *     SING_REL * |f|  +  SING_SLOPE_MARGIN * L * h
 *
 *   - slope: h is the cell's width and L a slope bound read off the descent
 *     at the last cell still SING_SLOPE_ULPS spacings wide.  There a
 *     continuous f is locally linear, so L * h is its difference at
 *     resolution (E^(-x^2) at x = 8: 3*10^-14 of the value between
 *     neighbouring doubles).  Across a jump of height J the same estimate is
 *     J / SING_SLOPE_ULPS per spacing, so the margin of 16 leaves J / 256 and
 *     the jump stands out.  It is what keeps a steep stretch close to, but
 *     not across, a pole joined: 10^-10 from it, one ulp changes 1/x by
 *     ~10^-6 of its value, far above the relative term below.
 *   - evaluation error: |f| is the values' largest magnitude.  The error of
 *     evaluating f is eps times a condition number the sampler cannot see:
 *     at an extremum of E^(-x^2) Sin[50 x] near x = -8 the slope is zero,
 *     yet the rounding of x^2 and 50 x scatters neighbouring values by ~45
 *     ulps.  SING_REL = 10^-9 allows condition numbers up to ~4*10^6.  A
 *     pole at resolution differs from its neighbours by a factor of order
 *     1, a jump by J / |f|; a jump below 10^-9 of the values either side of
 *     it is not seen by this test (it is by the symbolic Exclusions when the
 *     body names a step function), and on a display that shows those values
 *     it is far below a pixel.  A step of 10^-12 on a background of 0 is
 *     seen (taller than the displayed band), on a background of 1 it is not. */
#define SING_SLOPE_ULPS   4096.0
#define SING_SLOPE_MARGIN 16.0
#define SING_REL          1e-9

/* A continuous f may still be steeper at resolution than any slope bound: an
 * algebraic singularity of high order, (x - 1)^(1/9), moves by 2% of its
 * height between two neighbouring doubles at 1.  It keeps shrinking with the
 * cell, though (by 4096^(1/9) = 2.5 over the last SING_SLOPE_ULPS), while a
 * jump keeps its height and a pole grows: below SING_HOLD of the difference
 * at SING_SLOPE_ULPS spacings, the difference at resolution is no jump. */
#define SING_HOLD         0.5

/* The smallest jump worth a break, as a fraction of the displayed height: the
 * flatness tolerance.  A smaller one is less than a pixel, and the recursion
 * accepts its cell as flat anyway.  (Asking for the whole displayed height
 * joined the small jumps of a curve whose large ones were open: issue #360.) */
#define SING_MIN_JUMP     FLAT_TOL

/* The largest spacing of the doubles in [a, b]: at the end of larger
 * magnitude (a cell straddling 0 has its coarsest spacing at one end). */
static double cell_ulp(double a, double b) {
    double m = fmax(fabs(a), fabs(b));
    return nextafter(m, INFINITY) - m;
}

/* The width a descent from a leaf cell of width w0 stops at: the spacing of
 * the doubles, but no finer than w0 * eps.  Next to 0 the doubles go on for a
 * thousand more halvings, so a jump at x = 0 used up the budget unseen. */
static double cell_res(double a, double b, double w0) {
    return fmax(cell_ulp(a, b), w0 * DBL_EPSILON);
}

/* Is the difference d between two samples h apart, values up to ymag in
 * magnitude, what a continuous f could show in floating point?  `slope` is
 * its slope bound and `dref` the difference, both at the last cell still
 * SING_SLOPE_ULPS spacings wide. */
static bool within_rounding(double d, double ymag, double h, double slope, double dref) {
    return d <= SING_REL * ymag + SING_SLOPE_MARGIN * slope * h || d < SING_HOLD * dref;
}

/* Does the small difference between the neighbours p < q (values yp, yq) stand
 * out from the values beside it?  A body evaluated with much cancellation (an
 * interpolating function extrapolated far from its last, narrow interval)
 * scatters by more than a pixel between neighbouring doubles, at every x: no
 * slope or condition bound seen by the descent covers that, but the samples on
 * ONE side of p|q scatter as much as the two sides differ.  Across a jump each
 * side is smooth.  Reads up to SING_SIDE samples per side, at 1, 2, 4, ...
 * spacings `res`, inside the leaf cell [lo, hi]. */
#define SING_SIDE       8
#define SING_SIDE_RATIO 4.0
static bool stands_out(PlotSampleFn fn, void* ctx, double p, double yp, double q, double yq,
                       double res, double lo, double hi) {
    double scatter = 0.0, y;
    for (int k = 0; k < SING_SIDE; k++) {
        double off = ldexp(res, k);
        if (p - off >= lo && sample_one(fn, ctx, p - off, &y)) scatter = fmax(scatter, fabs(y - yp));
        if (q + off <= hi && sample_one(fn, ctx, q + off, &y)) scatter = fmax(scatter, fabs(y - yq));
    }
    return fabs(yq - yp) > SING_SIDE_RATIO * scatter;
}

/* Is there a singularity or a jump inside the cell [a, b] (both ends finite)?
 * Asked of a leaf cell the recursion could not flatten, whose two samples
 * differ by more than `ythresh`, the smallest jump that shows (SING_MIN_JUMP
 * of the displayed height `yspan`).
 *
 * A pole is only seen as a gap when a sample lands EXACTLY on it (the body
 * returns ComplexInfinity / Indeterminate).  A sample that lands within a few
 * ulps -- Gamma at -0.9999999999999999, the floating-point image of -1, is
 * -9.0*10^15 -- is a finite value, and a pole no sample hits (PolyGamma,
 * Beta, a pole of an uncompiled denominator) leaves only a huge finite step
 * between two neighbours.  Without a break the curve is drawn straight
 * through the pole and the band trim, which acts only at breaks, never sees
 * it: the spike set the vertical range.
 *
 * The test is persistence under bisection, which needs no knowledge of the
 * function: on a continuous stretch the difference across a cell shrinks
 * with the cell, across a jump or a pole it does not.  Two single-path
 * descents, both stopping at floating-point resolution:
 *
 *   - jump: follow the half with the larger difference.  A continuous steep
 *     stretch (1/x close to, but not across, its pole) settles below
 *     `ythresh` within a few levels.
 *   - peak: run when the jump descent found nothing and met a midpoint more
 *     extreme than both ends: the cell holds a turning point or a pole (a
 *     monotone blow-up on each side, as Gamma either side of -1, puts the
 *     largest sample next to the pole).  Bracket the extreme like a golden-section search -- sample both quarter points,
 *     keep the most extreme sample with its two neighbours, so the bracket
 *     halves and always holds the pole.  An even-order pole (Gamma[x]^2) has
 *     a small difference between its two ends, so the jump rule alone would
 *     lose it; the peak rule does not.  (The peak rule alone loses a jump
 *     beside a smooth extremum: Cos[Mod[t, 2]] is exactly 1. over the last
 *     26 halvings right of 2, and the bracket settles on that plateau.)
 *
 * At resolution, a difference between neighbouring samples that is above
 * `ythresh` AND not explained by the slope and evaluation error
 * (within_rounding, see SING_REL), or a sample that is not a finite real, is a
 * discontinuity -- a difference below the displayed height only if it also
 * stands out from the values beside it (stands_out); a finite peak
 * (1/(x^2 + 10^-12)) has neighbours that agree, and a steep continuous stretch differs by its slope times the spacing.
 * (Against `ythresh` alone, every steep one-ulp cell of E^(-x^2) on
 * {-20, 20} was a "jump", and the peak was cut away: issue #357.)  The
 * descent is bounded by `*budget` evaluations; running out answers
 * "continuous" (no break), the old behaviour.  Cost: about a hundred
 * evaluations per pole or jump, a few for a steep cell (its difference halves
 * with it), nothing for a cell whose ends differ by less than `ythresh`. */
static bool cell_singular(PlotSampleFn fn, void* ctx, double ax, double ay,
                          double bx, double by, double yspan, int* budget) {
    const double ythresh = SING_MIN_JUMP * yspan, a0 = ax, b0 = bx;
    double mx, my;
    /* slope bound: the chord of the last cell at least SING_SLOPE_ULPS wide */
    double w0 = bx - ax, dref = fabs(by - ay), slope = dref / w0;
    /* the first cell whose midpoint is beyond both ends: the peak descent's start */
    bool peak = false;
    double pax = 0, pay = 0, pmx = 0, pmy = 0, pbx = 0, pby = 0;
    /* jump descent */
    for (;;) {
        double d = fabs(by - ay);
        if (!(d > ythresh)) break;
        double res = cell_res(ax, bx, w0);
        if (bx - ax >= SING_SLOPE_ULPS * res) { slope = d / (bx - ax); dref = d; }
        mx = 0.5 * (ax + bx);
        if (bx - ax <= res || !(mx > ax && mx < bx)) {   /* at resolution */
            if (!within_rounding(d, fmax(fabs(ay), fabs(by)), bx - ax, slope, dref)
                && (d > yspan || stands_out(fn, ctx, ax, ay, bx, by, res, a0, b0)))
                return true;
            break;
        }
        if (--(*budget) < 0) return false;
        if (!sample_one(fn, ctx, mx, &my)) return true;
        if (!peak && (my - ay) * (by - my) < 0.0) {
            peak = true;
            pax = ax; pay = ay; pmx = mx; pmy = my; pbx = bx; pby = by;
        }
        if (fabs(my - ay) >= fabs(by - my)) { bx = mx; by = my; }
        else                                { ax = mx; ay = my; }
    }
    /* peak descent: a < m < b, f(m) beyond both f(a) and f(b) in direction s */
    if (!peak) return false;
    ax = pax; ay = pay; mx = pmx; my = pmy; bx = pbx; by = pby;
    double s = (my > ay) ? 1.0 : -1.0;
    slope = fmax(fabs(my - ay), fabs(my - by)) / (0.5 * (bx - ax));
    dref = slope * (0.5 * (bx - ax));
    for (;;) {
        double d = fmax(fabs(my - ay), fabs(my - by));
        double res = cell_res(ax, bx, w0);
        if (bx - ax >= SING_SLOPE_ULPS * res) { slope = d / (0.5 * (bx - ax)); dref = d; }
        double qx1 = 0.5 * (ax + mx), qx3 = 0.5 * (mx + bx), qy1, qy3;
        if (bx - ax <= 2 * res || !(qx1 > ax && qx1 < mx && qx3 > mx && qx3 < bx)) {
            double ymag = fmax(fabs(my), fmax(fabs(ay), fabs(by)));
            if (!(d > ythresh) || within_rounding(d, ymag, fmax(mx - ax, bx - mx), slope, dref))
                return false;
            if (d > yspan) return true;
            return fabs(my - ay) >= fabs(my - by)
                 ? stands_out(fn, ctx, ax, ay, mx, my, res, a0, b0)
                 : stands_out(fn, ctx, mx, my, bx, by, res, a0, b0);
        }
        if ((*budget -= 2) < 0) return false;
        if (!sample_one(fn, ctx, qx1, &qy1) || !sample_one(fn, ctx, qx3, &qy3)) return true;
        double xs[5] = { ax, qx1, mx, qx3, bx }, ys[5] = { ay, qy1, my, qy3, by };
        int k = 2;
        if (s * (ys[1] - ys[k]) > 0) k = 1;
        if (s * (ys[3] - ys[k]) > 0) k = 3;
        ax = xs[k-1]; ay = ys[k-1];
        mx = xs[k];   my = ys[k];
        bx = xs[k+1]; by = ys[k+1];
    }
}

/* A leaf cell [a, b] the recursion stops at: push b, opening a break before
 * it when the cell hides a singularity (see cell_singular). */
static void push_leaf(PlotSampleFn fn, void* ctx, SampleBuf* buf,
                      double ax, double ay, bool a_valid,
                      double bx, double by, double yspan) {
    if (buf->break_poles && a_valid && buf->len > 0) {
        int budget = 300;
        if (cell_singular(fn, ctx, ax, ay, bx, by, yspan, &budget))
            buf->pending_break = true;
    }
    buf_push(buf, bx, by);
}

/* Recursively refine the interval [a, b] (endpoints already classified as
 * valid/invalid by the caller) and append every point on the *right* side
 * of each accepted leaf segment to `buf` (the left endpoint of the very
 * first interval is pushed once by the top-level driver below).
 *
 * Flatness is judged by the *vertical* gap between the curve and the chord at
 * three interior probes (the 1/4, 1/2 and 3/4 points), normalized by the
 * displayed y-extent `yspan`. Probing more than the midpoint alone is what
 * makes the sampler robust to oscillation: a single-midpoint test resonates
 * with periodic functions (e.g. Sin[22 x] on a coarse grid) -- three samples
 * land collinear while the curve wiggles between them, so the interval looks
 * flat and refinement never starts, no matter how high MaxRecursion is. With
 * three probes that false "flat" requires four aligned samples, which the
 * off-period grid does not provide, so the wiggle is caught and refined.
 * Vertical (not perpendicular) deviation is exactly the on-screen error for a
 * y = f(x) curve, and normalizing by the spike-clamped yspan keeps the test in
 * the coordinates the curve is actually displayed in.
 *
 * `yclip_lo`/`yclip_hi` are the displayed y-band (from an explicit PlotRange,
 * or the current zoom's visible band). Every probe is clamped into it before
 * the deviation is measured, so the test judges only the part of the curve the
 * window actually shows. The payoff is for functions that dive far outside the
 * frame -- a truncated Taylor series, a steep asymptote -- where the unclamped
 * test would pour refinement into the off-screen plunge (both chord and probes
 * agree it is "curved") and starve the visible crossing. Clamped, the off-band
 * stretch collapses onto the clip line and reads as flat, redirecting the
 * recursion budget to the on-screen body. A degenerate band (lo >= hi) is the
 * no-clip default and leaves the original behaviour untouched. */
static void subdivide(PlotSampleFn fn, void* ctx, SampleBuf* buf,
                       double ax, double ay, bool a_valid,
                       double bx, double by, bool b_valid,
                       int depth, int max_recursion, double yspan, double xspan,
                       double yclip_lo, double yclip_hi) {
    if (buf_over_budget(buf) || depth >= max_recursion) {
        if (b_valid) push_leaf(fn, ctx, buf, ax, ay, a_valid, bx, by, yspan);
        else buf->pending_break = true;
        return;
    }

    double mx = (ax + bx) / 2.0, my = 0.0;
    bool m_valid = sample_one(fn, ctx, mx, &my);

    if (a_valid && b_valid && m_valid) {
        /* Probe the two quarter points as well; reject (refine) if any of the
         * three interior samples strays from the chord, or if a probe falls in
         * a gap (a singularity hides between the grid points). Deviation is
         * measured in the clamped (displayed) frame; see the header comment. */
        double q1x = (ax + mx) / 2.0, q3x = (mx + bx) / 2.0, q1y = 0.0, q3y = 0.0;
        bool q1_valid = sample_one(fn, ctx, q1x, &q1y);
        bool q3_valid = sample_one(fn, ctx, q3x, &q3y);
        if (q1_valid && q3_valid) {
            double cay = clamp_band(ay, yclip_lo, yclip_hi);
            double cby = clamp_band(by, yclip_lo, yclip_hi);
            double d1 = fabs(clamp_band(q1y, yclip_lo, yclip_hi) - (cay + 0.25 * (cby - cay)));
            double d2 = fabs(clamp_band(my,  yclip_lo, yclip_hi) - (cay + 0.50 * (cby - cay)));
            double d3 = fabs(clamp_band(q3y, yclip_lo, yclip_hi) - (cay + 0.75 * (cby - cay)));
            double dev = d1 > d2 ? d1 : d2;
            if (d3 > dev) dev = d3;
            /* Screen-space length of the chord the renderer would draw, with
             * each axis normalized by its displayed extent and y measured in
             * the clamped frame (so an off-band plunge collapses to zero length
             * and is not chased). See MAX_CHORD_FRAC. */
            double cdx = (bx - ax) / xspan;
            double cdy = (cby - cay) / yspan;
            double chord = sqrt(cdx * cdx + cdy * cdy);
            if (dev < FLAT_TOL * yspan && chord < MAX_CHORD_FRAC) {
                buf_push(buf, bx, by);
                return;
            }
        }
        /* else: a probe is invalid -- fall through and bisect to localize the
         * singularity, exactly as the invalid-endpoint case below does. */
    }

    subdivide(fn, ctx, buf, ax, ay, a_valid, mx, my, m_valid, depth + 1, max_recursion, yspan, xspan, yclip_lo, yclip_hi);
    subdivide(fn, ctx, buf, mx, my, m_valid, bx, by, b_valid, depth + 1, max_recursion, yspan, xspan, yclip_lo, yclip_hi);
}

PlotPoint* plot_sample_adaptive(PlotSampleFn fn, void* ctx,
                                 double xmin, double xmax,
                                 long plot_points, int max_recursion,
                                 long max_plot_points,
                                 double yclip_lo, double yclip_hi,
                                 size_t* out_count) {
    return plot_sample_adaptive_ex(fn, ctx, xmin, xmax, plot_points, max_recursion,
                                   max_plot_points, yclip_lo, yclip_hi, true, out_count);
}

PlotPoint* plot_sample_adaptive_ex(PlotSampleFn fn, void* ctx,
                                    double xmin, double xmax,
                                    long plot_points, int max_recursion,
                                    long max_plot_points,
                                    double yclip_lo, double yclip_hi,
                                    bool break_poles, size_t* out_count) {
    if (out_count) *out_count = 0;
    if (!fn || xmin >= xmax || plot_points < 2) return NULL;
    if (max_recursion < 0) max_recursion = 0;

    /* Pass 1: the uniform grid. We sample it up front (rather than streaming
     * one point per iteration) so we can estimate the vertical extent the
     * curve will be *displayed* over before refining. The curvature test in
     * subdivide() judges flatness in that normalized frame; see
     * segment_is_flat(). */
    double* gx = malloc(sizeof(double) * (size_t)plot_points);
    double* gy = malloc(sizeof(double) * (size_t)plot_points);
    bool*   gv = malloc(sizeof(bool)   * (size_t)plot_points);
    double* yvals = malloc(sizeof(double) * (size_t)plot_points);
    if (!gx || !gy || !gv || !yvals) {
        free(gx); free(gy); free(gv); free(yvals);
        return NULL;
    }

    size_t nvalid = 0;
    for (long i = 0; i < plot_points; i++) {
        double t = (double)i / (double)(plot_points - 1);
        double x = xmin + t * (xmax - xmin);
        if (i == plot_points - 1) x = xmax; /* avoid float drift off the edge */
        double y = 0.0;
        bool valid = sample_one(fn, ctx, x, &y);
        gx[i] = x; gy[i] = y; gv[i] = valid;
        /* Clamp into the displayed band so an off-screen excursion can't
         * inflate the robust y-extent and loosen the flatness tolerance. */
        if (valid) yvals[nvalid++] = clamp_band(y, yclip_lo, yclip_hi);
    }

    /* The flatness test normalizes the curve-to-chord gap by the *robust*
     * y-extent -- the same spike-clamped band render uses for the visible axis
     * -- so refinement tracks the displayed curve, and a lone asymptote spike
     * cannot inflate the scale and re-flatten everything else. */
    double yspan = xmax - xmin; /* square-ish fallback when nothing to estimate */
    if (nvalid > 0) {
        double ylo, yhi;
        plot_robust_yrange(yvals, nvalid, &ylo, &yhi);
        if (yhi > ylo) yspan = yhi - ylo;
    }
    free(yvals);
    if (!(yspan > 0.0)) yspan = 1.0;

    /* Y scale that normalizes both the flatness gap and the chord length. When
     * an explicit PlotRange band is in force this is the *displayed* height --
     * the curve is drawn over exactly that span, so a fraction of it is the
     * honest on-screen fraction. (The robust `yspan` above is the right scale
     * only for the auto-range case, where it both feeds the visible axis and
     * keeps a lone asymptote spike from loosening the test.) Using the robust
     * extent when the band is wider over-weights Δy and over-subdivides steep
     * stretches; using the band keeps screen-space spacing uniform -- and is the
     * frame ParametricPlot will need, where the curve is not a graph of x. */
    double ynorm = (yclip_hi > yclip_lo) ? (yclip_hi - yclip_lo) : yspan;
    if (!(ynorm > 0.0)) ynorm = 1.0;

    SampleBuf buf;
    buf_init(&buf, max_plot_points);
    buf.break_poles = break_poles;

    if (gv[0]) buf_push(&buf, gx[0], gy[0]);
    else buf.pending_break = true;

    for (long i = 1; i < plot_points; i++) {
        subdivide(fn, ctx, &buf, gx[i - 1], gy[i - 1], gv[i - 1],
                  gx[i], gy[i], gv[i], 0, max_recursion, ynorm, (xmax - xmin), yclip_lo, yclip_hi);
    }

    free(gx); free(gy); free(gv);

    if (out_count) *out_count = buf.len;
    if (buf.len == 0) {
        free(buf.pts);
        return NULL;
    }
    return buf.pts;
}

void plot_points_free(PlotPoint* pts) {
    free(pts);
}

static int cmp_double(const void* a, const void* b) {
    double x = *(const double*)a, y = *(const double*)b;
    return (x < y) ? -1 : (x > y) ? 1 : 0;
}

/* Median of an already-sorted ascending array (n >= 1). */
static double sorted_median(const double* s, size_t n) {
    return (n & 1) ? s[n / 2] : 0.5 * (s[n / 2 - 1] + s[n / 2]);
}

void plot_robust_yrange(const double* ys, size_t n, double* out_lo, double* out_hi) {
    if (n == 0) { *out_lo = 1.0; *out_hi = -1.0; return; }

    double* s = malloc(sizeof(double) * n);
    if (!s) { /* degrade to a linear min/max scan */
        double lo = ys[0], hi = ys[0];
        for (size_t i = 1; i < n; i++) { if (ys[i] < lo) lo = ys[i]; if (ys[i] > hi) hi = ys[i]; }
        *out_lo = lo; *out_hi = hi; return;
    }
    for (size_t i = 0; i < n; i++) s[i] = ys[i];
    qsort(s, n, sizeof(double), cmp_double);

    double data_min = s[0], data_max = s[n - 1];

    /* Too few points to estimate a robust spread -- show everything. */
    if (n < 8) { *out_lo = data_min; *out_hi = data_max; free(s); return; }

    double m = sorted_median(s, n);

    /* MAD = median(|y - m|). Reuse `s` for the deviations, then re-sort. */
    for (size_t i = 0; i < n; i++) s[i] = fabs(s[i] - m);
    qsort(s, n, sizeof(double), cmp_double);
    double mad = sorted_median(s, n);
    free(s);

    /* Flat bulk: no robust scale to clip against -- show everything. */
    if (mad <= 0.0) { *out_lo = data_min; *out_hi = data_max; return; }

    /* 1.4826 makes the scale match a standard deviation for normal data; K is
     * generous so smooth curves (Sin, polynomials, Exp growth) stay inside the
     * fence and only sparse asymptote spikes get clamped. */
    const double K = 4.0;
    double scale = 1.4826 * mad;
    double fence_lo = m - K * scale;
    double fence_hi = m + K * scale;

    /* Intersect with the true extent: this IS the spike guard. A genuine
     * extreme that lies within the fence survives (min/max kept); one that
     * shoots far past is clamped to the fence. */
    *out_lo = (data_min > fence_lo) ? data_min : fence_lo;
    *out_hi = (data_max < fence_hi) ? data_max : fence_hi;
}
