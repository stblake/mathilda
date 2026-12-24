/* sig_buf.c — machine-buffer ingest and result emission for the signal heads.
 * See sig_buf.h for the contract and the precision policy. */
#include "sig_buf.h"

#include <math.h>
#include <stdlib.h>
#include <string.h>

#include "arithmetic.h"   /* is_complex, make_complex */
#include "ndarray.h"      /* is_ndarray, ndt_get, ndarray_size */
#include "numeric.h"      /* numeric_machine_value, numericalize_machine_unplanned */
#include "pack.h"         /* pack_enabled, pack_min_elements */
#include "sym_names.h"

static bool is_list(const Expr* e) {
    return e && e->type == EXPR_FUNCTION
        && e->data.function.head->type == EXPR_SYMBOL
        && e->data.function.head->data.symbol.name == SYM_List;
}

/* One leaf as a machine (re, im). Exact and arbitrary-precision numbers are
 * rounded to the nearest double; a closed-form numeric constant (Pi, Sqrt[2])
 * is numericalised. Non-finite values decline: a signal kernel would otherwise
 * propagate a NaN the interpreter never asked for. */
static bool leaf_value(const Expr* e, double* re, double* im, int depth) {
    switch (e->type) {
        case EXPR_INTEGER: *re = (double)e->data.integer; *im = 0.0; return true;
        case EXPR_REAL:    *re = e->data.real; *im = 0.0; return isfinite(*re);
        case EXPR_BIGINT:
            if (!numeric_machine_value(e, re)) return false;
            *im = 0.0; return isfinite(*re);
        case EXPR_MPFR:
            *re = mpfr_get_d(e->data.mpfr, MPFR_RNDN); *im = 0.0;
            return isfinite(*re);
        default: break;
    }
    if (depth > 2) return false;
    Expr *r, *i;
    if (is_complex((Expr*)e, &r, &i)) {
        double a, b, t;
        if (!leaf_value(r, &a, &t, depth + 1) || !leaf_value(i, &b, &t, depth + 1)) return false;
        *re = a; *im = b; return true;
    }
    if (numeric_machine_value(e, re)) { *im = 0.0; return isfinite(*re); }   /* Rational */
    if (!expr_is_numeric_quantity(e)) return false;
    Expr* n = numericalize_machine_unplanned(e);
    if (!n) return false;
    bool ok = (n != e) && leaf_value(n, re, im, depth + 1);
    expr_free(n);
    return ok;
}

bool sig_scalar_real(const Expr* e, double* out) {
    double re, im;
    if (!e || !leaf_value(e, &re, &im, 0) || im != 0.0) return false;
    *out = re;
    return true;
}

bool sig_scalar_int(const Expr* e, int64_t* out) {
    if (!e || e->type != EXPR_INTEGER) return false;
    *out = e->data.integer;
    return true;
}

/* Shape of a nested List of rank <= 2: dims[0] = rows, dims[1] = columns (or 0
 * when rank 1). False for a jagged or deeper structure. */
static bool list_shape(const Expr* e, int* rank, int64_t* d0, int64_t* d1) {
    size_t n = e->data.function.arg_count;
    *d0 = (int64_t)n; *d1 = 0;
    if (n == 0) { *rank = 1; return true; }
    bool first_list = is_list(e->data.function.args[0]);
    if (!first_list) {
        for (size_t i = 0; i < n; i++) if (is_list(e->data.function.args[i])) return false;
        *rank = 1; return true;
    }
    size_t m = e->data.function.args[0]->data.function.arg_count;
    for (size_t i = 0; i < n; i++) {
        const Expr* row = e->data.function.args[i];
        if (!is_list(row) || row->data.function.arg_count != m) return false;
        for (size_t j = 0; j < m; j++) if (is_list(row->data.function.args[j])) return false;
    }
    *rank = 2; *d1 = (int64_t)m;
    return true;
}

bool sig_buf_ingest(const Expr* e, unsigned flags, SigBuf* out) {
    memset(out, 0, sizeof *out);
    if (!e) return false;
    bool want_c = (flags & SIG_FORCE_CPLX) != 0;

    if (is_ndarray(e)) {
        int rank = e->data.ndarray.rank;
        if (!((rank == 1 && (flags & SIG_RANK1)) || (rank == 2 && (flags & SIG_RANK2)))) return false;
        NDType dt = e->data.ndarray.dtype;
        bool src_c = ndt_is_complex(dt);
        if (src_c && !(flags & SIG_COMPLEX)) return false;
        int64_t n = e->data.ndarray.dims[0];
        int64_t nch = (rank == 2) ? e->data.ndarray.dims[1] : 1;
        if ((flags & SIG_NONEMPTY) && (n == 0 || nch == 0)) return false;
        size_t tot = (size_t)n * (size_t)nch;
        bool cplx = src_c || want_c;
        out->n = n; out->nch = nch; out->rank = rank; out->cplx = cplx; out->like = e;
        if ((dt == NDT_FLOAT64 && !cplx) || (dt == NDT_COMPLEX64 && cplx)) {
            out->data = (double*)e->data.ndarray.data;   /* borrowed, zero copy */
            out->owned = false;
        } else {
            double* d = malloc((tot ? tot : 1) * (cplx ? 2 : 1) * sizeof(double));
            if (!d) return false;
            const void* src = e->data.ndarray.data;
            for (size_t k = 0; k < tot; k++) {
                double re, im;
                ndt_get(src, k, dt, &re, &im);
                if (cplx) { d[2*k] = re; d[2*k+1] = im; } else d[k] = re;
            }
            out->data = d; out->owned = true;
        }
        /* A buffer may still hold an inf/NaN (a user-built NDArray); decline it
         * like a List leaf would be declined. */
        size_t cnt = tot * (cplx ? 2 : 1);
        for (size_t k = 0; k < cnt; k++)
            if (!isfinite(out->data[k])) { sig_buf_free(out); return false; }
        return true;
    }

    if (!is_list(e)) return false;
    int rank; int64_t d0, d1;
    if (!list_shape(e, &rank, &d0, &d1)) return false;
    if (!((rank == 1 && (flags & SIG_RANK1)) || (rank == 2 && (flags & SIG_RANK2)))) return false;
    int64_t n = d0, nch = (rank == 2) ? d1 : 1;
    if ((flags & SIG_NONEMPTY) && (n == 0 || nch == 0)) return false;
    size_t tot = (size_t)n * (size_t)nch;

    double* re = malloc((tot ? tot : 1) * sizeof(double));
    double* im = NULL;
    if (!re) return false;
    for (int64_t t = 0; t < n; t++) {
        const Expr* row = e->data.function.args[t];
        for (int64_t c = 0; c < nch; c++) {
            const Expr* leaf = (rank == 2) ? row->data.function.args[c] : row;
            size_t k = (size_t)t * (size_t)nch + (size_t)c;
            double a, b;
            if (!leaf_value(leaf, &a, &b, 0)) { free(re); free(im); return false; }
            re[k] = a;
            if (b != 0.0 || im) {
                if (!(flags & SIG_COMPLEX)) { free(re); free(im); return false; }
                if (!im) {
                    im = calloc(tot ? tot : 1, sizeof(double));
                    if (!im) { free(re); return false; }
                }
                im[k] = b;
            }
        }
    }
    /* A Complex leaf with a zero imaginary part (Complex[1., 0.]) never reaches
     * the evaluator, so `im` is allocated exactly when the data is complex. */
    bool cplx = (im != NULL) || want_c;
    if (cplx) {
        double* d = malloc((tot ? tot : 1) * 2 * sizeof(double));
        if (!d) { free(re); free(im); return false; }
        for (size_t k = 0; k < tot; k++) { d[2*k] = re[k]; d[2*k+1] = im ? im[k] : 0.0; }
        free(re); free(im);
        re = d;
    }
    out->data = re; out->owned = true;
    out->n = n; out->nch = nch; out->rank = rank; out->cplx = cplx; out->like = NULL;
    return true;
}

void sig_buf_free(SigBuf* b) {
    if (b && b->owned) free(b->data);
    if (b) memset(b, 0, sizeof *b);
}

bool sig_vector_real(const Expr* e, double** out, int64_t* n) {
    SigBuf b;
    if (!sig_buf_ingest(e, SIG_RANK1, &b)) return false;
    double* d = b.data;
    if (!b.owned) {
        d = malloc((size_t)(b.n ? b.n : 1) * sizeof(double));
        if (!d) return false;
        memcpy(d, b.data, (size_t)b.n * sizeof(double));
    }
    *out = d; *n = b.n;
    return true;
}

bool sig_vector_cplx(const Expr* e, double** out, int64_t* n, bool* is_cplx) {
    SigBuf b;
    if (!sig_buf_ingest(e, SIG_RANK1 | SIG_COMPLEX | SIG_FORCE_CPLX, &b)) return false;
    double* d = b.data;
    if (!b.owned) {
        d = malloc((size_t)(b.n ? b.n : 1) * 2 * sizeof(double));
        if (!d) return false;
        memcpy(d, b.data, (size_t)b.n * 2 * sizeof(double));
    }
    bool any = false;
    for (int64_t k = 0; k < b.n; k++) if (d[2*k+1] != 0.0) { any = true; break; }
    *out = d; *n = b.n; *is_cplx = any;
    return true;
}

Expr* sig_box(double re, double im, bool cplx) {
    if (!cplx) return expr_new_real(re);
    return make_complex(expr_new_real(re), expr_new_real(im));
}

Expr* sig_emit(const Expr* like, int rank, const int64_t* dims, double* buf, bool cplx) {
    if (!buf) return NULL;
    NDType dt = cplx ? NDT_COMPLEX64 : NDT_FLOAT64;
    if (like && like->type == EXPR_NDARRAY)
        return expr_new_ndarray_like(like, rank, dims, buf, dt);

    size_t tot = 1;
    for (int i = 0; i < rank; i++) tot *= (size_t)dims[i];
    bool empty_axis = false;
    for (int i = 0; i < rank; i++) if (dims[i] == 0) empty_axis = true;
    if (!empty_axis && pack_enabled() && tot >= pack_min_elements()) {
        Expr* e = expr_new_ndarray_raw(rank, dims, buf, dt);
        if (e) e->data.ndarray.present_as = NDA_HEAD_LIST;
        return e;
    }
    /* Below the packing threshold (or with packing off): the ordinary List of
     * boxed numbers that the same values would have been anyway. */
    Expr* L;
    if (rank == 1) {
        L = expr_new_function(expr_new_symbol(SYM_List), NULL, (size_t)dims[0]);
        for (int64_t k = 0; k < dims[0]; k++)
            L->data.function.args[k] = sig_box(buf[cplx ? 2*k : k], cplx ? buf[2*k+1] : 0.0, cplx);
    } else {
        L = expr_new_function(expr_new_symbol(SYM_List), NULL, (size_t)dims[0]);
        for (int64_t t = 0; t < dims[0]; t++) {
            Expr* row = expr_new_function(expr_new_symbol(SYM_List), NULL, (size_t)dims[1]);
            for (int64_t c = 0; c < dims[1]; c++) {
                size_t k = (size_t)t * (size_t)dims[1] + (size_t)c;
                row->data.function.args[c] = sig_box(buf[cplx ? 2*k : k], cplx ? buf[2*k+1] : 0.0, cplx);
            }
            L->data.function.args[t] = row;
        }
    }
    free(buf);
    return L;
}

Expr* sig_emit_vec(const Expr* like, int64_t n, double* buf, bool cplx) {
    int64_t dims[1] = { n };
    return sig_emit(like, 1, dims, buf, cplx);
}
