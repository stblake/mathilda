/*
 * flint_compat.h -- accessors whose names changed across FLINT releases.
 *
 * gr_poly_coeff_ptr / gr_poly_coeff_srcptr are the current names; older 3.x
 * releases spell them gr_poly_entry_ptr / gr_poly_entry_srcptr (now
 * deprecated aliases).  Calling a name a release lacks compiles as an
 * implicit int-returning declaration on some compilers, and the int cast back
 * to a pointer truncates it on 64-bit Linux ("cast to pointer from integer of
 * different size").  These helpers expand to GR_ENTRY, which every FLINT with
 * the generic-ring API provides, so the code builds on all of them.
 */
#ifndef MTH_FLINT_COMPAT_H
#define MTH_FLINT_COMPAT_H

#ifdef USE_FLINT
#include <flint/gr.h>
#include <flint/gr_poly.h>

static inline gr_ptr mth_gr_poly_coeff_ptr(gr_poly_struct* poly, slong i, gr_ctx_struct* ctx) {
    return GR_ENTRY(poly->coeffs, i, ctx->sizeof_elem);
}
static inline gr_srcptr mth_gr_poly_coeff_srcptr(const gr_poly_struct* poly, slong i, gr_ctx_struct* ctx) {
    return GR_ENTRY(poly->coeffs, i, ctx->sizeof_elem);
}
#endif

#endif /* MTH_FLINT_COMPAT_H */
