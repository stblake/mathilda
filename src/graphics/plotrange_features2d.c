/* plotrange_features2d.c -- the feature routines of two variables,
 * Plot3D`EstimatePlotRange`<Kind>[f, {x, y}], and the 2-D estimator's
 * composition of them.
 *
 * As in one variable (plotrange_features.c), every routine reads the
 * candidate pool of f (plotrange.c: pr_pool2_build) -- the critical points of
 * the gradient, the bounding points of the curves h == 0 (each the extremes
 * of a coordinate on the curve, solved from h == 0 and dh/d(other) == 0), the
 * features of sections, and the classes of the grid scans -- built once by
 * the stages the 2-D estimator runs, each candidate tagged by its source.
 * The estimator selects each axis from the union of the routines' own
 * sources; the routines answer with points {x, y}.  Design:
 * docs/design/plot_range_estimation.md §12. */

#include "plotrange.h"
#include "plotrange_internal.h"
#include <string.h>

#define B(t) PR_SRC_BIT(PR_SRC_##t)

/* The 2-D kinds with point answers, in the order the estimator unions them,
 * and the sources each owns (a partition of the 2-D sources; sections and
 * grid ridges are the estimator's own and owned by none). */
enum { QK_CRIT, QK_ZERO, QK_SINGULAR, QK_JUMPS, QK_DOMAIN, QK_N };

static const unsigned qk_owned[QK_N] = {
    B(CRIT), B(F), B(DEN) | B(POLE), B(STEP) | B(NUMJUMP), B(DOMAIN) | B(KINK)
};

bool pr_estimator_candidates_2d(const PrPool2* pool, int axis, DVec* out) {
    unsigned all = 0;
    for (int k = 0; k < QK_N; k++) {
        pr_pool2_collect(pool, axis, qk_owned[k], out);
        all |= qk_owned[k];
    }
    /* sections, ridges, and anything no routine owns */
    return pr_pool2_collect(pool, axis, ~all, out);
}
