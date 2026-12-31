/* plotrange_curves.c -- plot ranges for the curve plots:
 *
 *   ContourPlot`EstimatePlotRange[f | lhs == rhs | {...}, x, y]
 *   RegionPlot`EstimatePlotRange[ineq, x, y]
 *   ParametricPlot`EstimatePlotRange[{x, y}, t] / [{x, y}, u, v]
 *   PolarPlot`EstimatePlotRange[r, theta]
 *
 * and the iterator-less ContourPlot / RegionPlot / ParametricPlot / PolarPlot
 * forms (plot_auto_range_rewrite_kind, plotrange.c).  Built on the Plot and
 * Plot3D estimators: ContourPlot of a function is the 2-D estimator outright.
 * Design: docs/design/plot_range_estimation.md §14. */

#include "plotrange.h"
#include "plotrange_internal.h"
#include "plot.h"
#include "plot_common.h"
#include "assoc.h"
#include "message.h"
#include "print.h"
#include <string.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ------------------------------------------------------------------ */
/* Small helpers                                                       */
/* ------------------------------------------------------------------ */

static Expr* pr_range_list2(double lo, double hi) {
    return mk2(SYM_List, expr_new_real(lo), expr_new_real(hi));
}

static Expr* pr_box_list(const double r[4]) {
    return mk2(SYM_List, pr_range_list2(r[0], r[1]), pr_range_list2(r[2], r[3]));
}

/* ------------------------------------------------------------------ */
/* ContourPlot                                                          */
/* ------------------------------------------------------------------ */

void plot_estimate_range_contour(Expr* body, Expr* xv, Expr* yv, double r[4]) {
    /* the level sets of a surface: the 2-D estimator outright */
    plot_estimate_range_2d(body, xv, yv, r);
}

void plot_estimate_range_region(Expr* body, Expr* xv, Expr* yv, double r[4]) {
    plot_estimate_range_2d(body, xv, yv, r);
}

void plot_estimate_range_parametric(Expr* body, Expr* tv, double* lo, double* hi) {
    plot_estimate_range_1d(body, tv, lo, hi);
}

void plot_estimate_range_parametric2(Expr* body, Expr* uv, Expr* vv, double r[4]) {
    plot_estimate_range_2d(body, uv, vv, r);
}

void plot_estimate_range_polar(Expr* body, Expr* tv, double* lo, double* hi) {
    plot_estimate_range_1d(body, tv, lo, hi);
}

/* ------------------------------------------------------------------ */
/* Builtins                                                            */
/* ------------------------------------------------------------------ */

Expr* builtin_contour_estimate_range(Expr* res) {
    size_t argc = res->data.function.arg_count;
    if (argc != 1 && argc != 3) return NULL;
    Expr* vars[2];
    if (!pr_call_vars("ContourPlot`EstimatePlotRange", res, 2, vars)) return NULL;
    double r[4];
    plot_estimate_range_contour(res->data.function.args[0], vars[0], vars[1], r);
    expr_free(vars[0]);
    expr_free(vars[1]);
    return pr_box_list(r);
}
