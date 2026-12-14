/*
 * ac_linalg.c
 * -----------
 * Exact rational linear conditions and number-field series helpers; see
 * ac_linalg.h.
 */
#include "ac_linalg.h"

#ifdef USE_FLINT

#include <stdlib.h>
#include <string.h>

#include <flint/fmpz_mat.h>
#include "checked_alloc.h"   /* mth_x*alloc: internal buffers never NULL */

void acq_init(AcQRows* A, slong ncols) {
    A->ncols = ncols;
    A->nrows = 0;
    A->alloc = 0;
    A->data = NULL;
}

void acq_clear(AcQRows* A) {
    for (slong i = 0; i < A->alloc * A->ncols; i++) fmpq_clear(A->data + i);
    flint_free(A->data);
    A->data = NULL;
    A->nrows = A->alloc = 0;
}

static fmpq* acq_new_row(AcQRows* A) {
    if (A->nrows == A->alloc) {
        slong na = A->alloc ? 2 * A->alloc : 16;
        A->data = flint_realloc(A->data, (size_t)(na * A->ncols) * sizeof(fmpq));
        for (slong i = A->alloc * A->ncols; i < na * A->ncols; i++) fmpq_init(A->data + i);
        A->alloc = na;
    }
    fmpq* r = A->data + A->nrows * A->ncols;
    for (slong j = 0; j < A->ncols; j++) fmpq_zero(r + j);
    A->nrows++;
    return r;
}

void acq_add_field_equation(AcQRows* A, gr_srcptr* coef, AcNF* F) {
    slong D = F->deg;
    fmpq_poly_t p;
    fmpq_poly_init(p);
    fmpq* rows = NULL;
    slong first = A->nrows;
    for (slong t = 0; t < D; t++) (void)acq_new_row(A);
    rows = A->data + first * A->ncols;
    fmpq_t c;
    fmpq_init(c);
    for (slong k = 0; k < A->ncols; k++) {
        if (!coef[k]) continue;
        ac_nf_get_fmpq_poly(p, coef[k], F);
        for (slong t = 0; t < D; t++) {
            fmpq_poly_get_coeff_fmpq(c, p, t);
            fmpq_set(rows + t * A->ncols + k, c);
        }
    }
    fmpq_clear(c);
    fmpq_poly_clear(p);
    /* drop all-zero rows */
    slong w = first;
    for (slong t = first; t < A->nrows; t++) {
        fmpq* r = A->data + t * A->ncols;
        int zero = 1;
        for (slong k = 0; k < A->ncols && zero; k++) zero = fmpq_is_zero(r + k);
        if (zero) continue;
        if (w != t)
            for (slong k = 0; k < A->ncols; k++) fmpq_swap(A->data + w * A->ncols + k, r + k);
        w++;
    }
    A->nrows = w;
    if (A->nrows > 4 * A->ncols + 64) acq_compress(A);
}

static slong acq_rref(fmpq_mat_t R, AcQRows* A) {
    fmpq_mat_init(R, A->nrows > 0 ? A->nrows : 1, A->ncols);
    for (slong i = 0; i < A->nrows; i++)
        for (slong j = 0; j < A->ncols; j++)
            fmpq_set(fmpq_mat_entry(R, i, j), A->data + i * A->ncols + j);
    return A->nrows > 0 ? fmpq_mat_rref(R, R) : 0;
}

void acq_compress(AcQRows* A) {
    fmpq_mat_t R;
    slong rk = acq_rref(R, A);
    for (slong i = 0; i < rk; i++)
        for (slong j = 0; j < A->ncols; j++)
            fmpq_set(A->data + i * A->ncols + j, fmpq_mat_entry(R, i, j));
    A->nrows = rk;
    fmpq_mat_clear(R);
}

slong acq_nullspace(fmpq_mat_t N, AcQRows* A) {
    fmpq_mat_t R;
    slong rk = acq_rref(R, A);
    slong n = A->ncols;
    slong* piv = flint_malloc((size_t)(n > 0 ? n : 1) * sizeof(slong));
    unsigned char* is_piv = mth_xcalloc((size_t)(n > 0 ? n : 1), 1);
    for (slong i = 0; i < rk; i++) {
        slong j = 0;
        while (j < n && fmpq_is_zero(fmpq_mat_entry(R, i, j))) j++;
        piv[i] = j;
        is_piv[j] = 1;
    }
    slong k = n - rk;
    fmpq_mat_init(N, n, k > 0 ? k : 1);
    slong col = 0;
    for (slong f = 0; f < n; f++) {
        if (is_piv[f]) continue;
        fmpq_one(fmpq_mat_entry(N, f, col));
        for (slong i = 0; i < rk; i++)
            fmpq_neg(fmpq_mat_entry(N, piv[i], col), fmpq_mat_entry(R, i, f));
        /* make the column integral and primitive */
        fmpz_t L, g;
        fmpz_init(L);
        fmpz_init(g);
        fmpz_one(L);
        for (slong r = 0; r < n; r++) fmpz_lcm(L, L, fmpq_denref(fmpq_mat_entry(N, r, col)));
        for (slong r = 0; r < n; r++) fmpq_mul_fmpz(fmpq_mat_entry(N, r, col), fmpq_mat_entry(N, r, col), L);
        for (slong r = 0; r < n; r++) fmpz_gcd(g, g, fmpq_numref(fmpq_mat_entry(N, r, col)));
        if (!fmpz_is_zero(g) && !fmpz_is_one(g))
            for (slong r = 0; r < n; r++) fmpq_div_fmpz(fmpq_mat_entry(N, r, col), fmpq_mat_entry(N, r, col), g);
        fmpz_clear(L);
        fmpz_clear(g);
        col++;
    }
    free(is_piv);
    flint_free(piv);
    fmpq_mat_clear(R);
    return k;
}

int ac_series_at_binomial(gr_poly_t out, const gr_poly_t a, gr_srcptr alpha,
                          gr_srcptr gamma, slong e, slong n, AcNF* F) {
    /* Horner on a short series in U = T^e: only kmax = ceil(n / e) terms are
     * kept, acc <- acc (alpha + gamma U) + a_i costs 2 kmax products -- deg a *
     * kmax in all, not the deg a ^ 2 of a full Taylor shift */
    gr_ctx_struct* K = F->K;
    int st = gr_poly_zero(out, K);
    if (n <= 0 || a->length == 0) return st == GR_SUCCESS;
    slong kmax = (n + e - 1) / e;
    slong sz = K->sizeof_elem;
    gr_ptr acc = gr_heap_init_vec(kmax, K), tmp = ac_nf_elem_new(F);
#define ACC(k) ((gr_ptr)((char*)acc + (k) * sz))
    for (slong i = a->length - 1; i >= 0; i--) {
        for (slong k = kmax - 1; k >= 0; k--) {
            st |= gr_mul(ACC(k), ACC(k), alpha, K);
            if (k > 0) {
                st |= gr_mul(tmp, ACC(k - 1), gamma, K);
                st |= gr_add(ACC(k), ACC(k), tmp, K);
            }
        }
        st |= gr_add(ACC(0), ACC(0), mth_gr_poly_coeff_srcptr(a, i, K), K);
    }
    for (slong k = 0; k < kmax; k++)
        if (gr_is_zero(ACC(k), K) != T_TRUE)
            st |= gr_poly_set_coeff_scalar(out, e * k, ACC(k), K);
#undef ACC
    gr_heap_clear_vec(acc, kmax, K);
    ac_nf_elem_free(tmp, F);
    return st == GR_SUCCESS;
}

int ac_series_horner(gr_poly_t out, const gr_poly_struct* A, slong len,
                     const gr_poly_t W, slong n, AcNF* F) {
    gr_ctx_struct* K = F->K;
    int st = gr_poly_zero(out, K);
    for (slong j = len - 1; j >= 0; j--) {
        if (j < len - 1) st |= gr_poly_mullow(out, out, W, n, K);
        st |= gr_poly_add(out, out, A + j, K);
    }
    st |= gr_poly_truncate(out, out, n, K);
    return st == GR_SUCCESS;
}

int ac_series_compose_fmpz(gr_poly_t out, const fmpz_poly_t p, const gr_poly_t s,
                           slong n, AcNF* F) {
    gr_ctx_struct* K = F->K;
    int st = gr_poly_zero(out, K);
    gr_ptr c = ac_nf_elem_new(F);
    fmpz_t z;
    fmpz_init(z);
    for (slong i = fmpz_poly_degree(p); i >= 0; i--) {
        st |= gr_poly_mullow(out, out, s, n, K);
        fmpz_poly_get_coeff_fmpz(z, p, i);
        st |= gr_set_fmpz(c, z, K);
        if (out->length == 0) st |= gr_poly_set_scalar(out, c, K);
        else st |= gr_add(mth_gr_poly_coeff_ptr(out, 0, K), mth_gr_poly_coeff_ptr(out, 0, K), c, K);
        _gr_poly_normalise(out, K);
    }
    st |= gr_poly_truncate(out, out, n, K);
    fmpz_clear(z);
    ac_nf_elem_free(c, F);
    return st == GR_SUCCESS;
}

int ac_series_eval_bpoly(gr_poly_t out, const ac_bpoly_t f, const gr_poly_t U,
                         const gr_poly_t V, slong n, AcNF* F) {
    gr_ctx_struct* K = F->K;
    int ok = 1;
    int st = gr_poly_zero(out, K);
    gr_poly_t cj;
    gr_poly_init(cj, K);
    for (slong j = f->len - 1; j >= 0 && ok; j--) {
        st |= gr_poly_mullow(out, out, V, n, K);
        ok = ac_series_compose_fmpz(cj, f->c + j, U, n, F);
        st |= gr_poly_add(out, out, cj, K);
    }
    gr_poly_clear(cj, K);
    return ok && st == GR_SUCCESS;
}

slong ac_series_val(const gr_poly_t s, AcNF* F) {
    for (slong i = 0; i < s->length; i++)
        if (gr_is_zero(mth_gr_poly_coeff_srcptr(s, i, F->K), F->K) != T_TRUE) return i;
    return -1;
}

#endif /* USE_FLINT */
