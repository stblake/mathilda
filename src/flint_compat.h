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
#include <flint/arb.h>

static inline gr_ptr mth_gr_poly_coeff_ptr(gr_poly_struct* poly, slong i, gr_ctx_struct* ctx) {
    return GR_ENTRY(poly->coeffs, i, ctx->sizeof_elem);
}
static inline gr_srcptr mth_gr_poly_coeff_srcptr(const gr_poly_struct* poly, slong i, gr_ctx_struct* ctx) {
    return GR_ENTRY(poly->coeffs, i, ctx->sizeof_elem);
}

/* Scalar arithmetic on generic-ring polynomials, written on gr_poly_add /
 * gr_poly_mul_scalar / gr_poly_set_scalar, which FLINT 3.0 already has
 * (gr_poly_{add,mul}_{si,ui,fmpz,scalar} arrived later). */
static inline int mth_gr_poly_mul_si(gr_poly_struct* res, const gr_poly_struct* poly, slong c, gr_ctx_struct* ctx) {
    int st; gr_ptr t; GR_TMP_INIT(t, ctx);
    st = gr_set_si(t, c, ctx);
    st |= gr_poly_mul_scalar(res, poly, t, ctx);
    GR_TMP_CLEAR(t, ctx); return st;
}
static inline int mth_gr_poly_mul_ui(gr_poly_struct* res, const gr_poly_struct* poly, ulong c, gr_ctx_struct* ctx) {
    int st; gr_ptr t; GR_TMP_INIT(t, ctx);
    st = gr_set_ui(t, c, ctx);
    st |= gr_poly_mul_scalar(res, poly, t, ctx);
    GR_TMP_CLEAR(t, ctx); return st;
}
static inline int mth_gr_poly_mul_fmpz(gr_poly_struct* res, const gr_poly_struct* poly, const fmpz_t c, gr_ctx_struct* ctx) {
    int st; gr_ptr t; GR_TMP_INIT(t, ctx);
    st = gr_set_fmpz(t, c, ctx);
    st |= gr_poly_mul_scalar(res, poly, t, ctx);
    GR_TMP_CLEAR(t, ctx); return st;
}
static inline int mth_gr_poly_add_scalar(gr_poly_struct* res, const gr_poly_struct* poly, gr_srcptr c, gr_ctx_struct* ctx) {
    int st; gr_poly_t k; gr_poly_init(k, ctx);
    st = gr_poly_set_scalar(k, c, ctx);
    st |= gr_poly_add(res, poly, k, ctx);
    gr_poly_clear(k, ctx); return st;
}
static inline int mth_gr_poly_add_si(gr_poly_struct* res, const gr_poly_struct* poly, slong c, gr_ctx_struct* ctx) {
    int st; gr_ptr t; GR_TMP_INIT(t, ctx);
    st = gr_set_si(t, c, ctx);
    st |= mth_gr_poly_add_scalar(res, poly, t, ctx);
    GR_TMP_CLEAR(t, ctx); return st;
}

/* Finite-field contexts from a word-size prime: the _ui initialisers and a
 * ulong-valued fq_nmod_ctx_prime arrived after FLINT 3.0, whose
 * fq_nmod_ctx_prime is a macro returning a const fmpz *. */
#include <flint/fq_nmod.h>
#include <flint/fq_zech.h>
static inline void mth_fq_nmod_ctx_init_ui(fq_nmod_ctx_t ctx, ulong p, slong d, const char* var) {
    fmpz_t P; fmpz_init_set_ui(P, p);
    fq_nmod_ctx_init(ctx, P, d, var);
    fmpz_clear(P);
}
static inline void mth_fq_zech_ctx_init_ui(fq_zech_ctx_t ctx, ulong p, slong d, const char* var) {
    fmpz_t P; fmpz_init_set_ui(P, p);
    fq_zech_ctx_init(ctx, P, d, var);
    fmpz_clear(P);
}
static inline ulong mth_fq_nmod_ctx_prime(const fq_nmod_ctx_t ctx) { return ctx->mod.n; }

/* Reading a ball's midpoint without tripping GCC's -Wstringop-overread.
 *
 * arb_midref(x) is &x->mid, the FIRST member of the ball, so it has the same
 * address as x itself -- and for an acb, acb_realref(z) is z. GCC (seen with
 * 16) folds the two to one pointer, sizes it by the `const arf_t` parameter
 * it was handed to (arf_get_d, arf_cmp*: one 32-byte arf_struct), and then
 * reports every later whole-ball use of the same pointer -- the inline
 * acb_sub/acb_mul/acb_set decomposing into arb_* calls that read 48 bytes --
 * as "reading 48 bytes from a region of size 32". The read is in bounds (an
 * acb_t parameter is a full 96-byte acb_struct): a false positive, but one
 * that fires in every function that both peeks at a midpoint and then does
 * ball arithmetic on the same argument.
 *
 * mth_arb_mid copies the midpoint shallowly (no allocation; the copy shares
 * x's limbs and must not be cleared or outlive x), so the arf_* call sees a
 * local and x is never passed as an arf_t. Bit-identical to reading
 * arb_midref(x) directly. */
static inline arf_struct mth_arb_mid(const arb_t x) { return *arb_midref(x); }
static inline double mth_arb_mid_d(const arb_t x) {
    arf_struct m = mth_arb_mid(x);
    return arf_get_d(&m, ARF_RND_NEAR);
}
#endif

#endif /* MTH_FLINT_COMPAT_H */
