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
