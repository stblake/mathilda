/* recurrencefilter.c — RecurrenceFilter[{alpha, beta}, x], the linear
 * recurrence filter (scipy.signal.lfilter / MATLAB filter).
 *
 *   alpha0 y[n] + alpha1 y[n-1] + ... + alphap y[n-p]
 *         = beta0 x[n] + beta1 x[n-1] + ... + betaq x[n-q]
 *
 *   RecurrenceFilter[{alpha, beta}, x]           zero history
 *   RecurrenceFilter[{alpha, beta}, x, yinit]    yinit = {y[-1], y[-2], ...}
 *   Padding -> c | "Fixed" | "Periodic" | "Reflected" | "Reversed" | None
 *                 the input history x[-1], x[-2], ... (default 0); None drops
 *                 the first q outputs instead of inventing a history.
 *
 * An array of rank r is filtered along EACH of its levels in turn (a
 * separable r-dimensional filter), as WL does for a matrix. Machine
 * precision; complex coefficients or data give a complex result.
 *
 * Kernels: sig_iir.c (transposed direct form II, scipy's operation order);
 * a pure FIR (alpha of length 1, real coefficients) runs through
 * sig_fir_valid, which takes the overlap-save FFT engine for long kernels.
 */
#include "signal_internal.h"
#include "sig_buf.h"
#include "sig_fir.h"
#include "sig_iir.h"

#include <stdlib.h>
#include <string.h>

#include "message.h"
#include "options.h"
#include "sym_names.h"

static bool is_list(const Expr* e) {
    return e && e->type == EXPR_FUNCTION
        && e->data.function.head->type == EXPR_SYMBOL
        && e->data.function.head->data.symbol.name == SYM_List;
}

static void msg_coeff(const Expr* c) {
    char* s = sig_str(c);
    mth_message("RecurrenceFilter", "coeff",
                "Expecting a pair of non-empty vectors with the first element of the "
                "first vector being nonzero or a discrete TransferFunctionModel object "
                "instead of %s.", s);
    free(s);
}

/* Filter one line of L values (complex when `cplx`) starting at `base` with
 * stride `st` (values), writing its Lout outputs to `dst` (stride `dst_st`).
 * `hist` is scratch for 2*(q+1) doubles; `work` for 2*(L+q) doubles. */
typedef struct {
    SigLFilter f;
    bool       fir;          /* alpha == {alpha0}, real coefficients */
    int64_t    q;            /* beta order: history samples needed */
    double*    hreal;        /* FIR kernel (normalised beta), when fir */
    const double* yinit;     /* {y[-1], ...}, interleaved when cplx */
    int64_t    ny;
    SigPad     pad;
    bool       cplx;
} RFSpec;

static void filter_line(const RFSpec* S, const double* src, int64_t L, ptrdiff_t st,
                        double* dst, ptrdiff_t dst_st, double* work, double* z) {
    int64_t q = S->q, m = S->f.m;
    bool cp = S->cplx;
    size_t w = cp ? 2 : 1;
    if (!S->fir && S->pad.mode != SIG_PAD_NONE && dst_st == st) {
        /* IIR with history: only the q history samples are needed (for the
         * initial state, lfiltic); the line itself is filtered straight from
         * src into dst -- no copy of the line in or out (in place when they
         * coincide: each sample is read before it is written). */
        double* xpast = work;                    /* reversed: {x[-1], x[-2], ...} */
        for (int64_t k = 1; k <= q; k++) {
            double vr, vi;
            if (S->pad.mode == SIG_PAD_CONST) { vr = S->pad.cr; vi = S->pad.ci; }
            else {
                int64_t i = sig_pad_index(S->pad.mode, k, L);
                vr = cp ? src[2 * i * st] : src[i * st];
                vi = cp ? src[2 * i * st + 1] : 0.0;
            }
            if (cp) { xpast[2*(k-1)] = vr; xpast[2*(k-1)+1] = vi; } else xpast[k-1] = vr;
        }
        sig_lfiltic(&S->f, S->yinit, S->ny, xpast, q, cp, z);
        sig_lfilter_run(&S->f, src, dst, L, st, cp, z);
        return;
    }
    /* Extended line: q history samples (x[-q] .. x[-1]) then the data. */
    double* ext = work;
    for (int64_t k = 1; k <= q; k++) {
        double vr, vi;
        if (S->pad.mode == SIG_PAD_CONST || S->pad.mode == SIG_PAD_NONE) {
            vr = (S->pad.mode == SIG_PAD_CONST) ? S->pad.cr : 0.0;
            vi = (S->pad.mode == SIG_PAD_CONST) ? S->pad.ci : 0.0;
        } else {
            int64_t i = sig_pad_index(S->pad.mode, k, L);
            vr = cp ? src[2 * i * st] : src[i * st];
            vi = cp ? src[2 * i * st + 1] : 0.0;
        }
        int64_t pos = q - k;
        if (cp) { ext[2*pos] = vr; ext[2*pos+1] = vi; } else ext[pos] = vr;
    }
    for (int64_t i = 0; i < L; i++) {
        if (cp) { ext[2*(q+i)] = src[2*i*st]; ext[2*(q+i)+1] = src[2*i*st+1]; }
        else ext[q + i] = src[i * st];
    }
    int64_t drop = (S->pad.mode == SIG_PAD_NONE) ? q : 0;
    int64_t Lout = L - drop;
    if (Lout <= 0) return;

    if (S->fir) {
        /* y[n] = sum_k h[k] x[n-k] over the extended line: the valid part. */
        if (cp) {
            double* tmp = ext + 2 * (L + q);       /* L doubles of scratch, re then im */
            for (int part = 0; part < 2; part++) {
                sig_fir_valid(S->hreal, q + 1, ext + part, L + q, 2, tmp, 1);
                for (int64_t n = 0; n < Lout; n++) dst[2 * n * dst_st + part] = tmp[drop + n];
            }
        } else {
            double* tmp = ext + (L + q);
            sig_fir_valid(S->hreal, q + 1, ext, L + q, 1, tmp, 1);
            for (int64_t n = 0; n < Lout; n++) dst[n * dst_st] = tmp[drop + n];
        }
        return;
    }

    /* IIR: the initial state from the history (lfiltic), then the line. */
    double* xpast = NULL;
    if (q > 0) {
        xpast = ext + w * (size_t)(L + q);          /* reversed history: {x[-1], x[-2], ...} */
        for (int64_t k = 1; k <= q; k++) {
            int64_t pos = q - k;
            if (cp) { xpast[2*(k-1)] = ext[2*pos]; xpast[2*(k-1)+1] = ext[2*pos+1]; }
            else xpast[k-1] = ext[pos];
        }
    }
    if (S->pad.mode == SIG_PAD_NONE) {
        /* No history at all: zero state, and the first q outputs are dropped. */
        sig_lfiltic(&S->f, S->yinit, S->ny, NULL, 0, cp, z);
    } else {
        sig_lfiltic(&S->f, S->yinit, S->ny, xpast, q, cp, z);
    }
    (void)m;
    double* line = ext + w * (size_t)q;          /* filter the data part in place */
    sig_lfilter_run(&S->f, line, line, L, 1, cp, z);
    for (int64_t n = 0; n < Lout; n++) {
        if (cp) { dst[2*n*dst_st] = line[2*(drop+n)]; dst[2*n*dst_st+1] = line[2*(drop+n)+1]; }
        else dst[n * dst_st] = line[drop + n];
    }
}

/* A vector argument: a List or a rank-1 array; its length in *n. */
static bool vec_len(const Expr* e, int64_t* n) {
    if (is_list(e)) { *n = (int64_t)e->data.function.arg_count; return true; }
    if (e && e->type == EXPR_NDARRAY && e->data.ndarray.rank == 1) {
        *n = e->data.ndarray.dims[0]; return true;
    }
    return false;
}

static Expr* rf_impl(const Expr* C, Expr* const* A, size_t argc, const Expr* padopt);

Expr* builtin_recurrence_filter(Expr* res) {
    const Expr* padopt = NULL;
    bool padgiven = false;
    const OptEntry ents[1] = { { "Padding", &padopt, &padgiven } };
    size_t argc = res->data.function.arg_count;
    if (!options_extract(res, "RecurrenceFilter", ents, 1, &argc)) return NULL;
    if (argc < 2 || argc > 3) return NULL;
    Expr* const* A = res->data.function.args;
    if (sig_is_sos(A[0])) return padgiven ? NULL : sig_sos_recurrence(res, argc);
    /* The coefficient pair may arrive auto-packed as one 2 x k array. */
    Expr* C_owned = NULL;
    const Expr* C;
    if (A[0]->type == EXPR_FUNCTION && A[0]->data.function.head->type == EXPR_SYMBOL
        && (strcmp(A[0]->data.function.head->data.symbol.name, "TransferFunctionModel") == 0
            || strcmp(A[0]->data.function.head->data.symbol.name, "StateSpaceModel") == 0)) {
        /* a discrete-time model: its coefficient pair in powers of z^-1 */
        C_owned = sig_lti_filter_pair(A[0]);
        if (!C_owned) return NULL;
        C = C_owned;
    } else {
        C = sig_list_view(A[0], &C_owned);
    }
    Expr* r = rf_impl(C, A, argc, padopt);
    expr_free(C_owned);
    return r;
}

static Expr* rf_impl(const Expr* C, Expr* const* A, size_t argc, const Expr* padopt) {
    /* --- coefficients ------------------------------------------------- */
    int64_t la = 0, lb = 0;
    if (!is_list(C) || C->data.function.arg_count != 2
        || !vec_len(C->data.function.args[0], &la) || !vec_len(C->data.function.args[1], &lb)
        || la == 0 || lb == 0) {
        /* A discrete TransferFunctionModel is the other accepted form
         * (signal Phase 4); anything else that is not a pair is an error. */
        if (C->type == EXPR_FUNCTION && C->data.function.head->type == EXPR_SYMBOL
            && strcmp(C->data.function.head->data.symbol.name, "TransferFunctionModel") == 0)
            return NULL;
        msg_coeff(C);
        return NULL;
    }
    double *al = NULL, *be = NULL;
    int64_t na = 0, nb = 0;
    bool ac = false, bc = false;
    if (!sig_vector_cplx(C->data.function.args[0], &al, &na, &ac)
        || !sig_vector_cplx(C->data.function.args[1], &be, &nb, &bc)) {
        free(al); free(be);
        return NULL;                           /* symbolic coefficients: unevaluated */
    }
    if (al[0] == 0.0 && al[1] == 0.0) {
        free(al); free(be);
        msg_coeff(C);
        return NULL;
    }
    bool coef_c = ac || bc;

    /* --- options and initial values ------------------------------------ */
    RFSpec S;
    memset(&S, 0, sizeof S);
    if (!sig_pad_parse(padopt, &S.pad)) {
        char* s = sig_str(padopt);
        mth_message("RecurrenceFilter", "pad",
                    "Padding -> %s is not a number, None, \"Fixed\", \"Periodic\", "
                    "\"Reflected\" or \"Reversed\".", s);
        free(s); free(al); free(be);
        return NULL;
    }
    double* yi = NULL;
    int64_t nyi = 0;
    bool yic = false;
    if (argc == 3) {
        int64_t nl;
        if (!vec_len(A[2], &nl)) {
            char* s = sig_str(A[2]);
            mth_message("RecurrenceFilter", "init",
                        "Expecting a list of initial values instead of %s.", s);
            free(s); free(al); free(be);
            return NULL;
        }
        if (!sig_vector_cplx(A[2], &yi, &nyi, &yic)) { free(al); free(be); return NULL; }
    }

    /* --- data ------------------------------------------------------------ */
    const Expr* X = A[1];
    if (!is_list(X) && X->type != EXPR_NDARRAY) {
        char* s = sig_str(X);
        mth_message("RecurrenceFilter", "data",
                    "Expecting a non-empty array instead of %s.", s);
        free(s); free(al); free(be); free(yi);
        return NULL;
    }
    if (is_list(X) && X->data.function.arg_count == 0) {
        free(al); free(be); free(yi);
        return expr_new_function(expr_new_symbol(SYM_List), NULL, 0);
    }
    SigBuf xb;
    if (!sig_buf_ingest(X, SIG_ANYRANK | SIG_COMPLEX | SIG_NONEMPTY, &xb)) {
        free(al); free(be); free(yi);
        return NULL;                           /* non-numeric data: unevaluated */
    }
    bool pad_c = (S.pad.mode == SIG_PAD_CONST && S.pad.ci != 0.0);
    bool cp = coef_c || xb.cplx || yic || pad_c;
    S.cplx = cp;

    /* --- the filter -------------------------------------------------------- */
    double *bv = be, *av = al;
    double *bre = NULL, *are = NULL;
    if (!coef_c) {
        bre = malloc((size_t)nb * sizeof(double));
        are = malloc((size_t)na * sizeof(double));
        for (int64_t k = 0; k < nb; k++) bre[k] = be[2*k];
        for (int64_t k = 0; k < na; k++) are[k] = al[2*k];
        bv = bre; av = are;
    }
    bool ok = sig_lfilter_init(&S.f, bv, nb, av, na, coef_c);
    S.q = nb - 1;
    S.fir = ok && !coef_c && na == 1;
    if (S.fir) S.hreal = S.f.b;
    /* Initial values: complex-interleaved when the run is complex. */
    double* yinit = NULL;
    if (ok && nyi > 0) {
        yinit = malloc((size_t)nyi * 2 * sizeof(double));
        for (int64_t k = 0; k < nyi; k++) {
            if (cp) { yinit[2*k] = yi[2*k]; yinit[2*k+1] = yi[2*k+1]; }
            else yinit[k] = yi[2*k];
        }
    }
    S.yinit = yinit; S.ny = nyi;

    Expr* result = NULL;
    if (ok) {
        int rank = xb.rank;
        int64_t dims[SIG_MAX_RANK];
        for (int i = 0; i < rank; i++) dims[i] = xb.dims[i];
        size_t w = cp ? 2 : 1;
        /* The working array, complex when the run is. */
        size_t tot = (size_t)xb.total;
        /* `in` is the array the next level reads: the ingested buffer itself
         * for the first level (borrowed or not, never written), unless real data
         * must be widened for a complex run. `cur` is the array we own. */
        double* cur = NULL;
        const double* in = xb.data;
        if (cp && !xb.cplx) {
            cur = malloc((tot ? tot : 1) * 2 * sizeof(double));
            if (cur) for (size_t k = 0; k < tot; k++) { cur[2*k] = xb.data[k]; cur[2*k+1] = 0.0; }
            in = cur;
        }
        int64_t maxL = 0;
        for (int i = 0; i < rank; i++) if (dims[i] > maxL) maxL = dims[i];
        double* work = malloc(((size_t)(2 * (maxL + S.q) + S.q + 2) * w + 4) * sizeof(double));
        double* z = malloc(((size_t)(S.f.m > 0 ? S.f.m : 1)) * 2 * sizeof(double));
        /* One level at a time: lines along axis `ax` have stride = product of
         * the later dims; the output of that level may be shorter (None). */
        bool failed = (cp && !xb.cplx && !cur);
        for (int ax = 0; ax < rank && !failed; ax++) {
            int64_t L = dims[ax];
            int64_t drop = (S.pad.mode == SIG_PAD_NONE) ? S.q : 0;
            int64_t Lout = L - drop;
            if (Lout < 0) Lout = 0;
            int64_t inner = 1, outer = 1;
            for (int i = ax + 1; i < rank; i++) inner *= dims[i];
            for (int i = 0; i < ax; i++) outer *= dims[i];
            size_t ntot = (size_t)(outer * Lout * inner);
            double* nxt = (Lout == L && cur) ? cur : malloc((ntot ? ntot : 1) * w * sizeof(double));
            if (!nxt) { failed = true; break; }
            for (int64_t o = 0; o < outer; o++)
                for (int64_t i = 0; i < inner; i++) {
                    const double* src = in + w * (size_t)(o * L * inner + i);
                    double* dst = nxt + w * (size_t)(o * Lout * inner + i);
                    filter_line(&S, src, L, inner, dst, inner, work, z);
                }
            if (nxt != cur) { free(cur); cur = nxt; }
            in = cur;
            dims[ax] = Lout;
        }
        free(work); free(z);
        if (!failed && cur) result = sig_emit(xb.like, rank, dims, cur, cp);
        else free(cur);
    } else {
        msg_coeff(C);
    }

    sig_lfilter_free(&S.f);
    free(bre); free(are); free(al); free(be); free(yi); free(yinit);
    sig_buf_free(&xb);
    return result;
}
