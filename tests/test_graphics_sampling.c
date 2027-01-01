/* Pure-numeric tests for src/graphics/sampling.c -- no Expr/symtab/Raylib
 * involved, so these run headless on any build (USE_GRAPHICS on or off). */
#include "sampling.h"
#include "test_utils.h"
#include <float.h>
#include <math.h>
#include <stdio.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

static bool sin_fn(double x, void* ctx, double* y) { (void)ctx; *y = sin(x); return true; }
static bool inv_fn(double x, void* ctx, double* y) {
    (void)ctx;
    if (fabs(x) < 1e-9) return false;
    *y = 1.0 / x;
    return true;
}
static bool sharp_fn(double x, void* ctx, double* y) { (void)ctx; *y = (x < 0) ? -1.0 : 1.0; return true; }
/* Gentle in [0,1], then dives steeply (a high-curvature quartic, growing ever
 * steeper) far below any sane window for x>1 -- the shape of a truncated Taylor
 * series past its radius of convergence. The quartic's rising curvature is what
 * the unclipped sampler chases into the off-screen tail. */
static bool dive_fn(double x, void* ctx, double* y) {
    (void)ctx;
    double d = x - 1.0;
    *y = (x <= 1.0) ? x : 1.0 - 60.0 * d * d * d * d;
    return true;
}

static bool log_fn(double x, void* ctx, double* y) {
    (void)ctx;
    if (x <= 0.0) return false;
    *y = log(x);
    return true;
}
/* Poles no sample lands on: 1/(x - p) (odd) and 1/(x - p)^2 (even) with p
 * off every dyadic grid point, and a pole whose nearest sample is one ulp
 * away (Gamma at -0.9999999999999999). */
static double g_pole = 0.3001234567;
static bool odd_pole_fn(double x, void* ctx, double* y) {
    (void)ctx; double d = x - g_pole; if (d == 0) return false; *y = 1.0 / d; return true;
}
static bool even_pole_fn(double x, void* ctx, double* y) {
    (void)ctx; double d = x - g_pole; if (d == 0) return false; *y = 1.0 / (d * d); return true;
}
/* a narrow but finite peak: no break */
static bool peak_fn(double x, void* ctx, double* y) {
    (void)ctx; double d = x - g_pole; *y = 1.0 / (d * d + 1e-8); return true;
}
/* steep and continuous up to the closed end: no break */
static bool exp_fn(double x, void* ctx, double* y) { (void)ctx; *y = exp(x); return true; }

/* Issue #357: smooth curves whose range is mostly a tiny tail.  The robust
 * displayed height is then about the size of the tail (4*10^-45 for
 * E^(-x^2) on {-20, 20}), far below the difference two neighbouring doubles
 * near the peak show from the slope alone; no break may open. */
static bool gauss_fn(double x, void* ctx, double* y) { (void)ctx; *y = exp(-x * x); return true; }
static bool decay_fn(double x, void* ctx, double* y) { (void)ctx; *y = exp(-x); return true; }
static bool cube_decay_fn(double x, void* ctx, double* y) { (void)ctx; *y = x * x * x * exp(-x); return true; }
static bool wave_fn(double x, void* ctx, double* y) { (void)ctx; *y = exp(-x * x) * sin(50 * x); return true; }
static bool normal_fn(double x, void* ctx, double* y) {
    (void)ctx; double d = x - 10.0; *y = exp(-d * d / (2 * 0.25)) / (sqrt(2 * M_PI) * 0.5); return true;
}
/* ... and a pole alongside the tail: the pole keeps its break */
static double g_tail_pole = 15.0001234567;
static bool tail_pole_fn(double x, void* ctx, double* y) {
    (void)ctx; double d = x - g_tail_pole; if (d == 0) return false;
    *y = exp(-x * x) + 1e-40 / d; return true;
}
static double g_near_pole = 1.0001234567;
static bool near_pole_fn(double x, void* ctx, double* y) {
    (void)ctx; double d = x - g_near_pole; if (d == 0) return false;
    *y = exp(-x * x) + 1.0 / d; return true;
}
/* a step of height g_step on a background of g_base */
static double g_step = 1e-12, g_base = 1.0;
static bool step_fn(double x, void* ctx, double* y) { (void)ctx; *y = g_base + (x > g_pole ? g_step : 0.0); return true; }

static size_t count_breaks_near(const PlotPoint* pts, size_t n, double x0, double w) {
    size_t c = 0;
    for (size_t i = 1; i < n; i++)
        if (pts[i].break_before && fabs(pts[i].x - x0) < w) c++;
    return c;
}

static size_t count_in(const PlotPoint* pts, size_t n, double lo, double hi) {
    size_t c = 0;
    for (size_t i = 0; i < n; i++) if (pts[i].x >= lo && pts[i].x <= hi) c++;
    return c;
}

void test_sampling_no_recursion_returns_exact_grid(void) {
    size_t n;
    PlotPoint* pts = plot_sample_adaptive(sin_fn, NULL, 0.0, 1.0, 5, 0, -1, 0.0, 0.0, &n);
    ASSERT(pts != NULL);
    ASSERT_MSG(n == 5, "expected exactly 5 points with MaxRecursion=0, got %zu", n);
    plot_points_free(pts);
}

void test_sampling_refines_curved_function(void) {
    size_t n;
    PlotPoint* pts = plot_sample_adaptive(sin_fn, NULL, 0.0, 2 * M_PI, 10, 6, -1, 0.0, 0.0, &n);
    ASSERT(pts != NULL);
    ASSERT_MSG(n > 10, "expected adaptive refinement beyond the initial PlotPoints grid, got %zu", n);
    for (size_t i = 0; i < n; i++) ASSERT(pts[i].valid);
    plot_points_free(pts);
}

void test_sampling_detects_singularity(void) {
    size_t n;
    PlotPoint* pts = plot_sample_adaptive(inv_fn, NULL, -1.0, 1.0, 9, 6, -1, 0.0, 0.0, &n);
    ASSERT(pts != NULL);
    bool found_break = false;
    for (size_t i = 0; i < n; i++) if (pts[i].break_before) found_break = true;
    ASSERT_MSG(found_break, "expected a break_before around the 1/x singularity at x=0");
    plot_points_free(pts);
}

void test_sampling_respects_max_plot_points(void) {
    size_t n;
    PlotPoint* pts = plot_sample_adaptive(sharp_fn, NULL, -1.0, 1.0, 5, 12, 20, 0.0, 0.0, &n);
    ASSERT(pts != NULL);
    ASSERT_MSG(n <= 30, "expected point count to stay near the MaxPlotPoints budget (20), got %zu", n);
    plot_points_free(pts);
}

void test_sampling_rejects_degenerate_range(void) {
    size_t n;
    PlotPoint* pts = plot_sample_adaptive(sin_fn, NULL, 1.0, 1.0, 10, 6, -1, 0.0, 0.0, &n);
    ASSERT(pts == NULL);
    ASSERT(n == 0);
}

void test_sampling_rejects_too_few_plot_points(void) {
    size_t n;
    PlotPoint* pts = plot_sample_adaptive(sin_fn, NULL, 0.0, 1.0, 1, 6, -1, 0.0, 0.0, &n);
    ASSERT(pts == NULL);
    ASSERT(n == 0);
}

void test_sampling_clip_band_focuses_on_screen(void) {
    /* dive_fn is gentle on [0,1] and plummets to ~ -800 by x=3. With no clip,
     * the adaptive sampler pours refinement into the off-screen plunge; clipped
     * to the visible band [-2, 2], that plunge collapses onto the clip line and
     * the recursion budget shifts to the on-screen body instead. */
    size_t n_noclip, n_clip;
    PlotPoint* p0 = plot_sample_adaptive(dive_fn, NULL, 0.0, 3.0, 50, 8, -1, 0.0, 0.0, &n_noclip);
    PlotPoint* p1 = plot_sample_adaptive(dive_fn, NULL, 0.0, 3.0, 50, 8, -1, -2.0, 2.0, &n_clip);
    ASSERT(p0 != NULL && p1 != NULL);

    /* The visible crossing is x in [1, ~1.45] (where y falls from 1 through
     * -2). Clipping must put more points there, and fewer in the deep off-screen
     * tail x in [1.6, 3], than the unclipped sampler does. */
    size_t cross_noclip = count_in(p0, n_noclip, 1.0, 1.45);
    size_t cross_clip   = count_in(p1, n_clip,   1.0, 1.45);
    size_t tail_noclip  = count_in(p0, n_noclip, 1.6, 3.0);
    size_t tail_clip    = count_in(p1, n_clip,   1.6, 3.0);
    ASSERT_MSG(cross_clip > cross_noclip,
               "clip should refine the on-screen crossing more (clip=%zu, noclip=%zu)",
               cross_clip, cross_noclip);
    ASSERT_MSG(tail_clip < tail_noclip,
               "clip should stop refining the off-screen tail (clip=%zu, noclip=%zu)",
               tail_clip, tail_noclip);
    plot_points_free(p0);
    plot_points_free(p1);
}

void test_sampling_chord_densifies_steep_region(void) {
    /* Log[x] dives toward -inf near 0: steep but locally straight, so the
     * vertical-deviation test alone judges its chords flat and the points (and
     * Mesh dots) thin out abruptly. The chord-length cap keeps them dense. This
     * mirrors Plot[Log[x], {x,0,3}, PlotRange -> {-4,3}]. */
    size_t n;
    PlotPoint* pts = plot_sample_adaptive(log_fn, NULL, 0.0, 3.0, 50, 6, -1, -4.0, 3.0, &n);
    ASSERT(pts != NULL);
    /* The vertical-only sampler produced 21 points in [0, 0.2]; the chord cap
     * densifies the band further. At the depth-6 budget used here the chord cap
     * saturates at 24 points (tightening MAX_CHORD_FRAC does not add more in
     * this band -- the ceiling is the subdivision depth, not the cap), which is
     * still a clear improvement over the vertical-only 21. */
    size_t steep = count_in(pts, n, 0.0, 0.2);
    ASSERT_MSG(steep >= 24, "expected the steep [0,0.2] band densified, got %zu", steep);
    plot_points_free(pts);
}

void test_sampling_chord_density_tracks_steepness(void) {
    /* The chord cap makes sample density follow the curve's on-screen steepness:
     * Log[x] is near-vertical close to 0 and gentle out near x=3, so the steep
     * band must be sampled far more densely (points per unit x) than the gentle
     * band. This invariant holds for any MAX_CHORD_FRAC, unlike a fixed point
     * count. Mirrors Plot[Log[x], {x,0,3}, PlotRange -> {-4,3}]. */
    size_t n;
    PlotPoint* pts = plot_sample_adaptive(log_fn, NULL, 0.0, 3.0, 50, 6, -1, -4.0, 3.0, &n);
    ASSERT(pts != NULL);
    double steep_density  = count_in(pts, n, 0.0, 0.3) / 0.3;  /* per unit x */
    double gentle_density = count_in(pts, n, 2.0, 3.0) / 1.0;
    ASSERT_MSG(steep_density > 2.0 * gentle_density,
               "expected the steep band sampled much denser than the gentle band "
               "(steep=%.1f/unit, gentle=%.1f/unit)", steep_density, gentle_density);
    plot_points_free(pts);
}

/* ---- plot_robust_yrange: spike-resistant vertical auto-range ---- */

/* A pole no sample hits leaves only a huge finite step between neighbours:
 * the sampler must still open a break there (the band trim acts only at
 * breaks), for odd and even order, and must not break a finite peak or a
 * steep continuous curve. */
void test_sampling_breaks_at_unhit_poles(void) {
    size_t n;
    PlotPoint* pts = plot_sample_adaptive(odd_pole_fn, NULL, -1.0, 1.0, 50, 6, -1, 0.0, 0.0, &n);
    ASSERT(pts != NULL);
    ASSERT_MSG(count_breaks_near(pts, n, g_pole, 1e-3) >= 1, "odd pole: no break near %g", g_pole);
    ASSERT_MSG(count_breaks_near(pts, n, 0.0, 0.9) == count_breaks_near(pts, n, g_pole, 1e-3),
               "odd pole: a break away from the pole");
    plot_points_free(pts);
    pts = plot_sample_adaptive(even_pole_fn, NULL, -1.0, 1.0, 50, 6, -1, 0.0, 0.0, &n);
    ASSERT(pts != NULL);
    ASSERT_MSG(count_breaks_near(pts, n, g_pole, 1e-3) >= 1, "even pole: no break near %g", g_pole);
    plot_points_free(pts);
    pts = plot_sample_adaptive(peak_fn, NULL, -1.0, 1.0, 50, 6, -1, 0.0, 0.0, &n);
    ASSERT(pts != NULL);
    ASSERT_MSG(count_breaks_near(pts, n, 0.0, 2.0) == 0, "finite peak: spurious break");
    plot_points_free(pts);
    pts = plot_sample_adaptive(exp_fn, NULL, 0.0, 10.0, 50, 6, -1, 0.0, 0.0, &n);
    ASSERT(pts != NULL);
    ASSERT_MSG(count_breaks_near(pts, n, 5.0, 6.0) == 0, "Exp: spurious break");
    plot_points_free(pts);
}

/* Issue #357: a steep one-ulp cell of a continuous curve is not a jump when
 * the displayed height is tiny; the peak stays in one piece. */
void test_sampling_tiny_tail_no_false_breaks(void) {
    struct { PlotSampleFn fn; double lo, hi; const char* name; } c[] = {
        { gauss_fn, -20.0, 20.0, "E^(-x^2) on {-20, 20}" },
        { gauss_fn, -14.0, 14.0, "E^(-x^2) on {-14, 14}" },
        { decay_fn, 1.0, 100.0, "E^(-x) on {1, 100}" },
        { decay_fn, 1.0, 80.0, "E^(-x) on {1, 80}" },
        { cube_decay_fn, 0.0, 100.0, "x^3 E^(-x) on {0, 100}" },
        { normal_fn, -0.4, 16.4, "normal density on {-0.4, 16.4}" },
        /* extrema at zero slope whose values scatter by ~45 ulps (the
         * rounding of x^2 and 50 x): evaluation error, not a jump */
        { wave_fn, -20.0, 20.0, "E^(-x^2) Sin[50 x] on {-20, 20}" },
    };
    for (size_t k = 0; k < sizeof c / sizeof c[0]; k++) {
        size_t n;
        PlotPoint* pts = plot_sample_adaptive(c[k].fn, NULL, c[k].lo, c[k].hi, 50, 6, -1, 0.0, 0.0, &n);
        ASSERT(pts != NULL);
        size_t nb = count_breaks_near(pts, n, 0.5 * (c[k].lo + c[k].hi), c[k].hi - c[k].lo);
        ASSERT_MSG(nb == 0, "%s: %zu spurious breaks", c[k].name, nb);
        plot_points_free(pts);
    }
    /* a pole next to the tail, odd: exactly its own break(s), none elsewhere.
     * A leaf cell of {-20, 20} at 50 points and 6 levels is 0.0128 wide, and
     * the break is on the sample after the pole. */
    size_t n;
    PlotPoint* pts = plot_sample_adaptive(tail_pole_fn, NULL, -20.0, 20.0, 50, 6, -1, 0.0, 0.0, &n);
    ASSERT(pts != NULL);
    ASSERT_MSG(count_breaks_near(pts, n, g_tail_pole, 0.03) >= 1, "tail + pole: no break at the pole");
    ASSERT_MSG(count_breaks_near(pts, n, 0.0, 21.0) == count_breaks_near(pts, n, g_tail_pole, 0.03),
               "tail + pole: a break away from the pole");
    plot_points_free(pts);
    pts = plot_sample_adaptive(near_pole_fn, NULL, -20.0, 20.0, 50, 6, -1, 0.0, 0.0, &n);
    ASSERT(pts != NULL);
    ASSERT_MSG(count_breaks_near(pts, n, g_near_pole, 0.03) >= 1, "peak + pole: no break at the pole");
    ASSERT_MSG(count_breaks_near(pts, n, 0.0, 21.0) == count_breaks_near(pts, n, g_near_pole, 0.03),
               "peak + pole: a break away from the pole");
    plot_points_free(pts);
}

/* The resolution of the jump test is set by the values, not the displayed
 * height: a step taller than the displayed band is a jump when it is more
 * than 10^-9 of the values beside it (SING_REL in sampling.c): 10^-12 on a
 * background of 0, 10^-6 on a background of 1.  A step of 10^-12 on a
 * background of 1 is below that, within what evaluation error can scatter,
 * and stays joined. */
static size_t step_breaks(double base, double step, double lo, double hi) {
    size_t n;
    g_base = base; g_step = step;
    PlotPoint* pts = plot_sample_adaptive(step_fn, NULL, -1.0, 1.0, 50, 6, -1, lo, hi, &n);
    ASSERT(pts != NULL);
    size_t all = count_breaks_near(pts, n, 0.0, 2.0), at = count_breaks_near(pts, n, g_pole, 1e-3);
    ASSERT_MSG(all == at, "step %g on %g: a break away from the step", step, base);
    plot_points_free(pts);
    g_base = 1.0; g_step = 1e-12;
    return at;
}

void test_sampling_step_resolution(void) {
    ASSERT_MSG(step_breaks(0.0, 1e-12, -1e-13, 1e-13) == 1, "10^-12 step on 0: no break");
    ASSERT_MSG(step_breaks(1.0, 1e-6, 1.0 - 1e-7, 1.0 + 2e-7) == 1, "10^-6 step on 1: no break");
    ASSERT_MSG(step_breaks(1.0, 1e-12, 1.0 - 1e-13, 1.0 + 2e-13) == 0, "10^-12 step on 1: a break");
    ASSERT_MSG(step_breaks(1.0, 2 * DBL_EPSILON, 1.0, 1.0 + DBL_EPSILON) == 0, "2-ulp step on 1: a break");
}

/* Issue #360: a visible jump opens a break at any size, not only when it is
 * taller than the displayed height; what is no jump stays joined. */
static bool sawtooth_fn(double x, void* ctx, double* y) {
    (void)ctx; *y = exp(-x / 5) * (x / 2 - floor(x / 2)); return true;
}
/* exactly 1. on a plateau right of each jump: a flat extremum beside it */
static bool cos_mod_fn(double x, void* ctx, double* y) { (void)ctx; *y = cos(fmod(x, 2.0)); return true; }
/* a small jump at 0, where the doubles do not run out */
static bool jump_at_zero_fn(double x, void* ctx, double* y) { (void)ctx; *y = (x < 0 ? 1.0 : 1.1) + x; return true; }
/* moves by 2% of its height between neighbouring doubles at 1, yet continuous */
static bool ninth_root_fn(double x, void* ctx, double* y) {
    (void)ctx; double d = x - 1.0; *y = d < 0 ? -pow(-d, 1.0 / 9) : pow(d, 1.0 / 9); return true;
}
/* rounding noise of 10^-2 at every x, on a smooth curve */
static bool noisy_fn(double x, void* ctx, double* y) { (void)ctx; *y = x + 1e-2 * sin(1e18 * x); return true; }

static size_t all_breaks(PlotSampleFn fn, double lo, double hi) {
    size_t n;
    PlotPoint* pts = plot_sample_adaptive(fn, NULL, lo, hi, 50, 6, -1, 0.0, 0.0, &n);
    ASSERT(pts != NULL);
    size_t c = count_breaks_near(pts, n, 0.5 * (lo + hi), hi - lo);
    plot_points_free(pts);
    return c;
}

void test_sampling_small_jumps(void) {
    size_t c;
    c = all_breaks(sawtooth_fn, 0.0, 19.9);   ASSERT_MSG(c == 9, "sawtooth: %zu breaks", c);
    c = all_breaks(cos_mod_fn, 0.0, 5.9);     ASSERT_MSG(c == 2, "Cos[Mod]: %zu breaks", c);
    c = all_breaks(jump_at_zero_fn, -1.0, 1.0); ASSERT_MSG(c == 1, "jump at 0: %zu breaks", c);
    c = all_breaks(ninth_root_fn, 0.0, 3.0);  ASSERT_MSG(c == 0, "ninth root: %zu breaks", c);
    c = all_breaks(noisy_fn, 0.0, 3.0);       ASSERT_MSG(c == 0, "noise: %zu breaks", c);
}

void test_yrange_clips_asymptote_spikes(void) {
    /* Tan-like: a dense bulk in [-1, 1] plus a few enormous spikes (the
     * sampler's climb toward an asymptote). The band must ignore the spikes. */
    double ys[40];
    for (int i = 0; i < 36; i++) ys[i] = -1.0 + 2.0 * (i / 35.0);
    ys[36] = 1e6; ys[37] = -1e6; ys[38] = 3e5; ys[39] = -2e5;
    double lo, hi;
    plot_robust_yrange(ys, 40, &lo, &hi);
    ASSERT_MSG(hi < 100.0 && lo > -100.0,
               "expected spikes clipped to a small band, got [%g, %g]", lo, hi);
    ASSERT_MSG(hi > 0.5 && lo < -0.5, "expected the bulk kept, got [%g, %g]", lo, hi);
}

void test_yrange_keeps_legitimate_extrema(void) {
    /* A smooth ramp 0..9 with no spikes -- nothing should be clipped. */
    double ys[30];
    for (int i = 0; i < 30; i++) ys[i] = 9.0 * (i / 29.0);
    double lo, hi;
    plot_robust_yrange(ys, 30, &lo, &hi);
    ASSERT_MSG(lo == 0.0 && hi == 9.0, "expected [0, 9] unchanged, got [%g, %g]", lo, hi);
}

void test_yrange_few_points_uses_full_extent(void) {
    /* Under 8 points: too little to estimate a robust spread, show all. */
    double ys[5] = { -1.0, 0.0, 2.0, 1e6, 3.0 };
    double lo, hi;
    plot_robust_yrange(ys, 5, &lo, &hi);
    ASSERT_MSG(lo == -1.0 && hi == 1e6, "expected exact min/max fallback, got [%g, %g]", lo, hi);
}

void test_yrange_symmetric_spikes_clipped_both_sides(void) {
    /* 1/x-like: bulk near 0, large spikes both directions -- both clamped and
     * the band stays roughly symmetric and small. */
    double ys[40];
    for (int i = 0; i < 32; i++) ys[i] = -0.5 + 1.0 * (i / 31.0);
    ys[32] = 1e6; ys[33] = -1e6; ys[34] = 5e5; ys[35] = -5e5;
    ys[36] = 8e5; ys[37] = -8e5; ys[38] = 2e5; ys[39] = -2e5;
    double lo, hi;
    plot_robust_yrange(ys, 40, &lo, &hi);
    ASSERT_MSG(hi < 100.0 && lo > -100.0,
               "expected both sides clipped, got [%g, %g]", lo, hi);
    ASSERT_MSG(fabs(hi + lo) < 0.5 * (hi - lo),
               "expected a roughly symmetric band, got [%g, %g]", lo, hi);
}

int main(void) {
    TEST(test_sampling_no_recursion_returns_exact_grid);
    TEST(test_sampling_refines_curved_function);
    TEST(test_sampling_detects_singularity);
    TEST(test_sampling_respects_max_plot_points);
    TEST(test_sampling_rejects_degenerate_range);
    TEST(test_sampling_rejects_too_few_plot_points);
    TEST(test_sampling_clip_band_focuses_on_screen);
    TEST(test_sampling_chord_densifies_steep_region);
    TEST(test_sampling_chord_density_tracks_steepness);
    TEST(test_sampling_breaks_at_unhit_poles);
    TEST(test_sampling_tiny_tail_no_false_breaks);
    TEST(test_sampling_step_resolution);
    TEST(test_sampling_small_jumps);
    TEST(test_yrange_clips_asymptote_spikes);
    TEST(test_yrange_keeps_legitimate_extrema);
    TEST(test_yrange_few_points_uses_full_extent);
    TEST(test_yrange_symmetric_spikes_clipped_both_sides);
    printf("All graphics sampling tests passed!\n");
    return 0;
}
