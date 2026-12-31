/* plotrange_features.c -- the feature routines of one variable,
 * Plot`EstimatePlotRange`<Kind>[f, x], and the estimator's composition of
 * them.
 *
 * Every routine reads the candidate pool of f (plotrange.c: pr_pool1_build),
 * built once per call by the same symbolic and numeric stages the estimator
 * runs, with every candidate tagged by its source.  (This first version holds
 * only the estimator's composition; the routines follow.)  A routine OWNS some
 * sources -- the estimator's candidate set is the union of the routines' own
 * sources, so its windows are those of the single list it read before the
 * routines existed -- and DRAWS on a wider mask of them, which a classifier
 * then filters (a denominator zero is a vertical asymptote or a hole, a sign
 * change of f a zero or a pole).  Design: docs/design/plot_range_estimation.md
 * §12. */

#include "plotrange.h"
#include "plotrange_internal.h"
#include <string.h>

/* The point-set kinds, in the order the estimator unions them. */
enum {
    PK_ZEROS, PK_EXTREMA, PK_INFLECTIONS, PK_CUSPS, PK_JUMPS, PK_DOMAIN,
    PK_VASYMPTOTES, PK_HOLES, PK_N
};

#define B(t) PR_SRC_BIT(PR_SRC_##t)

/* The sources each kind owns: a partition of the 1-D sources. */
static const unsigned pk_owned[PK_N] = {
    B(F), B(F1), B(F2), B(KINK), B(STEP) | B(NUMJUMP), B(DOMAIN), B(DEN) | B(POLE), B(HOLE)
};

bool pr_estimator_candidates_1d(const PrPool1* pool, DVec* out) {
    bool unb = false;
    unsigned all = 0;
    for (int k = 0; k < PK_N; k++) {
        if (pr_pool1_collect(pool, pk_owned[k], out)) unb = true;
        all |= pk_owned[k];
    }
    /* a candidate no routine owns (none today) still reaches the window */
    if (pr_pool1_collect(pool, ~all, out)) unb = true;
    return unb;
}
