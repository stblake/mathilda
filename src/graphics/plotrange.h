/* plotrange.h -- automatic plot windows: Plot`EstimatePlotRange and
 * Plot3D`EstimatePlotRange, and the Plot[f] / Plot3D[f] iterator-less forms.
 * Design: docs/design/plot_range_estimation.md. */
#ifndef MATHILDA_GRAPHICS_PLOTRANGE_H
#define MATHILDA_GRAPHICS_PLOTRANGE_H

#include "expr.h"
#include <stdbool.h>
#include <stddef.h>

/* Estimate the x-window of the (held, unevaluated) body `body` in the symbol
 * `var`: a List body gives the hull of its elements' windows.  Always succeeds
 * with a finite, ordered, non-degenerate window (the fallback is [-10, 10] or
 * its domain-restricted part).  Runs quietly, under internal time budgets. */
void plot_estimate_range_1d(Expr* body, Expr* var, double* lo, double* hi);

/* Estimate the {x, y} window of `body` in `xv`, `yv`: r = {xmin, xmax, ymin,
 * ymax}.  Same guarantees as the 1-D estimator, per axis. */
void plot_estimate_range_2d(Expr* body, Expr* xv, Expr* yv, double r[4]);

/* The Plot[f] / Plot[f, x] (nvars = 1) and Plot3D[f] / Plot3D[f, x, y]
 * (nvars = 2) forms of `res`, with or without trailing options: returns the
 * call rewritten with explicit {x, xmin, xmax} iterators (caller owns), or
 * NULL when `res` is not such a form, or when the free variables cannot be
 * determined (then `head`::novar has been reported). */
Expr* plot_auto_range_rewrite(const Expr* res, size_t nvars, const char* head);

/* The plots whose iterators can be left out, each with its estimator. */
typedef enum {
    PR_KIND_PLOT,         /* Plot[f, x]: 1 variable                          */
    PR_KIND_PLOT3D,       /* Plot3D[f, x, y]: 2                              */
    PR_KIND_CONTOUR,      /* ContourPlot[f | lhs == rhs | {...}, x, y]: 2    */
    PR_KIND_REGION,       /* RegionPlot[ineq, x, y]: 2                       */
    PR_KIND_PARAMETRIC,   /* ParametricPlot[{x, y}, t] (1) or [.., u, v] (2) */
    PR_KIND_POLAR,        /* PolarPlot[r, theta]: 1                          */
    PR_KIND_DENSITY,      /* DensityPlot[f, x, y]: 2 (the surface window)    */
    PR_KIND_VECTOR,       /* VectorPlot / StreamPlot[{vx, vy}, x, y]: 2      */
    PR_KIND_DISCRETE,     /* DiscretePlot[f, n]: 1 (integer bounds)          */
    PR_KIND_REVOLUTION,   /* RevolutionPlot3D[f | {x, z}, t]: 1              */
    PR_KIND_SPHERICAL,    /* SphericalPlot3D[r, theta, phi]: 2 (canonical)   */
    PR_KIND_COMPLEX,      /* ComplexPlot[f, z] / ComplexPlot3D: 1, iterator
                             {z, zmin, zmax} with complex corners            */
    PR_KIND_CONTOUR3D,    /* ContourPlot3D[f | lhs == rhs | {...}, x, y, z]: 3 */
    PR_KIND_REGION3D,     /* RegionPlot3D[pred, x, y, z]: 3                  */
    PR_KIND_PARAMETRIC3D  /* ParametricPlot3D[{x, y, z}, t] (1) or [.., u, v] (2) */
} PrPlotKind;

/* plot_auto_range_rewrite for any kind: Head[body], Head[body, opts...],
 * Head[body, vars..., opts...] rewritten with explicit iterators from the
 * kind's estimator. */
Expr* plot_auto_range_rewrite_kind(const Expr* res, PrPlotKind kind, const char* head);

/* True when res (arguments past the body) has the shape of an iterator-less
 * call for `kind`: no further argument, an option, or the variables as bare
 * symbols. */
bool plot_auto_range_form(const Expr* res, PrPlotKind kind);

/* The estimators of the curve plots (plotrange_curves.c).  Same guarantees as
 * plot_estimate_range_1d/_2d: always a finite, ordered, non-degenerate
 * window, quietly, under internal budgets. */
void plot_estimate_range_contour(Expr* body, Expr* xv, Expr* yv, double r[4]);
void plot_estimate_range_region(Expr* body, Expr* xv, Expr* yv, double r[4]);
void plot_estimate_range_parametric(Expr* body, Expr* tv, double* lo, double* hi);
void plot_estimate_range_parametric2(Expr* body, Expr* uv, Expr* vv, double r[4]);
void plot_estimate_range_polar(Expr* body, Expr* tv, double* lo, double* hi);

/* ContourPlot`EstimatePlotRange, RegionPlot`EstimatePlotRange,
 * ParametricPlot`EstimatePlotRange, PolarPlot`EstimatePlotRange and their
 * feature routines (plotrange_curves.c). */
Expr* builtin_contour_estimate_range(Expr* res);
Expr* builtin_region_estimate_range(Expr* res);
Expr* builtin_parametric_estimate_range(Expr* res);
Expr* builtin_polar_estimate_range(Expr* res);
Expr* builtin_prc_singular_points(Expr* res);
Expr* builtin_prc_curve_extremes(Expr* res);
Expr* builtin_prc_asymptotes(Expr* res);
Expr* builtin_prc_intersections(Expr* res);
Expr* builtin_prr_bounded(Expr* res);
Expr* builtin_prp_closing_period(Expr* res);
Expr* builtin_prp_cusps(Expr* res);
Expr* builtin_prp_self_intersections(Expr* res);
Expr* builtin_prq_closing_angle(Expr* res);
Expr* builtin_prq_origin_passages(Expr* res);

/* The field plots (plotrange_fields.c): the phase-portrait window of a
 * vector field {vx, vy} (or a list of fields: the hull), with the same
 * guarantees; DensityPlot's window is plot_estimate_range_2d's. */
void plot_estimate_range_vector(Expr* body, Expr* xv, Expr* yv, double r[4]);

/* DensityPlot`EstimatePlotRange, VectorPlot`EstimatePlotRange,
 * StreamPlot`EstimatePlotRange and the vector-field routines
 * VectorPlot`EstimatePlotRange`<Kind> (plotrange_fields.c). */
Expr* builtin_density_estimate_range(Expr* res);
Expr* builtin_vector_estimate_range(Expr* res);
Expr* builtin_stream_estimate_range(Expr* res);
Expr* builtin_prv_equilibria(Expr* res);
Expr* builtin_prv_singularities(Expr* res);
Expr* builtin_prv_nullclines(Expr* res);
Expr* builtin_prv_limit_cycles(Expr* res);
Expr* builtin_prv_separatrices(Expr* res);
/* The estimators of DiscretePlot (integer bounds), RevolutionPlot3D (the
 * profile's parameter) and SphericalPlot3D (the canonical angle ranges), and
 * their heads and routines (plotrange_discrete.c, design §21). */
void plot_estimate_range_discrete(Expr* body, Expr* nv, double* lo, double* hi);
void plot_estimate_range_revolution(Expr* body, Expr* tv, double* lo, double* hi);
void plot_estimate_range_spherical(Expr* body, Expr* tv, Expr* pv, double r[4]);
Expr* builtin_discrete_estimate_range(Expr* res);
Expr* builtin_revolution_estimate_range(Expr* res);
Expr* builtin_spherical_estimate_range(Expr* res);
Expr* builtin_pd_domain(Expr* res);
Expr* builtin_pd_sign_changes(Expr* res);
Expr* builtin_pd_extrema(Expr* res);
Expr* builtin_pd_period(Expr* res);
Expr* builtin_pd_growth(Expr* res);
Expr* builtin_pd_limit(Expr* res);
Expr* builtin_rv_mirror_symmetry(Expr* res);
/* The window of ComplexPlot / ComplexPlot3D (plotrange_complex.c): the
 * rectangle r = {xmin, xmax, ymin, ymax} of the z-plane (corners xmin + I ymin,
 * xmax + I ymax), square, with the same guarantees. */
void plot_estimate_range_complex(Expr* body, Expr* zv, double r[4]);
/* The cost of the last plot_estimate_range_complex: the values of f (and of
 * its pieces) it asked for, how many of them the interpreter computed (the
 * rest ran compiled), and how many of those gave no machine number (an
 * overflow the interpreter computed at arbitrary precision, to be thrown
 * away).  A deterministic proxy for its time; any argument may be NULL. */
void plot_estimate_complex_cost(size_t* evals, size_t* interpreted, size_t* wasted);

/* ComplexPlot`EstimatePlotRange, ComplexPlot3D`EstimatePlotRange and the
 * feature routines ComplexPlot`EstimatePlotRange`<Kind> (plotrange_complex.c). */
Expr* builtin_complex_estimate_range(Expr* res);
Expr* builtin_complex3d_estimate_range(Expr* res);
Expr* builtin_prz_zeros(Expr* res);
Expr* builtin_prz_poles(Expr* res);
Expr* builtin_prz_branch_points(Expr* res);
Expr* builtin_prz_branch_cuts(Expr* res);
Expr* builtin_prz_essential_singularities(Expr* res);
Expr* builtin_prz_period(Expr* res);
/* The estimators of the 3-D plots (plotrange_3d.c), r = {xmin, xmax, ymin,
 * ymax, zmin, zmax} (surface: {umin, umax, vmin, vmax}).  Same guarantees. */
void plot_estimate_range_contour3d(Expr* body, Expr* xv, Expr* yv, Expr* zv, double r[6]);
void plot_estimate_range_region3d(Expr* body, Expr* xv, Expr* yv, Expr* zv, double r[6]);
void plot_estimate_range_parametric3d(Expr* body, Expr* tv, double* lo, double* hi);
void plot_estimate_range_parametric3d_surface(Expr* body, Expr* uv, Expr* vv, double r[4]);
/* Registers ContourPlot3D`EstimatePlotRange, RegionPlot3D`EstimatePlotRange,
 * ParametricPlot3D`EstimatePlotRange and their routines (plotrange_3d.c). */
void plotrange_3d_init(void);

/* Plot`EstimatePlotRange[f, x] / [f] and Plot3D`EstimatePlotRange[f, x, y] / [f]. */
Expr* builtin_plot_estimate_range(Expr* res);
Expr* builtin_plot3d_estimate_range(Expr* res);

/* The feature routines of one variable, Plot`EstimatePlotRange`<Kind>[f, x]
 * and [f] (plotrange_features.c). */
Expr* builtin_pr_zeros(Expr* res);
Expr* builtin_pr_extrema(Expr* res);
Expr* builtin_pr_inflections(Expr* res);
Expr* builtin_pr_cusps(Expr* res);
Expr* builtin_pr_jumps(Expr* res);
Expr* builtin_pr_domain_boundaries(Expr* res);
Expr* builtin_pr_vertical_asymptotes(Expr* res);
Expr* builtin_pr_holes(Expr* res);
Expr* builtin_pr_horizontal_asymptotes(Expr* res);
Expr* builtin_pr_asymptotic_behavior(Expr* res);
Expr* builtin_pr_damped_oscillation(Expr* res);
Expr* builtin_pr_period(Expr* res);
Expr* builtin_pr_intersections(Expr* res);
Expr* builtin_pr_curvature_regions(Expr* res);

/* The feature routines of two variables, Plot3D`EstimatePlotRange`<Kind>[f, {x, y}]
 * and [f] (plotrange_features2d.c). */
Expr* builtin_pr3_critical_points(Expr* res);
Expr* builtin_pr3_zero_curves(Expr* res);
Expr* builtin_pr3_singular_curves(Expr* res);
Expr* builtin_pr3_jumps(Expr* res);
Expr* builtin_pr3_domain_boundaries(Expr* res);
Expr* builtin_pr3_period(Expr* res);
Expr* builtin_pr3_symmetries(Expr* res);
Expr* builtin_pr3_curvature_regions(Expr* res);

#endif /* MATHILDA_GRAPHICS_PLOTRANGE_H */
