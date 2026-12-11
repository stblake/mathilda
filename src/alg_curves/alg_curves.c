/*
 * alg_curves.c
 * ------------
 * Registration hub of the algebraic-curves package (src/alg_curves/).  Each
 * wave's module registers its properties (and their top-level heads) through
 * ac_register_property; see ac_internal.h and ALG_CURVES_PLAN.md.
 */
#include "alg_curves.h"
#include "ac_internal.h"

void alg_curves_init(void) {
    ac_object_register();
    ac_singular_register();
    ac_puiseux_register();
    ac_diff_register();
    ac_intbasis_register();
    ac_intersect_register();
    ac_divisor_register();
    ac_forms_register();
    ac_theta_register();
    ac_riemann_register();
    ac_zeta_register();
    ac_kedlaya_register();
    ac_tuitman_register();
    ac_intbasis_nf_register();
}
