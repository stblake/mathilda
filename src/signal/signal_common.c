/* signal_common.c — small adapters shared by the signal heads: registration,
 * padding, message formatting. */
#include "signal_internal.h"

#include <limits.h>
#include <stdlib.h>
#include <string.h>
#ifdef USE_LAPACK
#include "lapack.h"   /* cblas_ddot */
#endif

#include "attr.h"
#include "parse.h"
#include "print.h"
#include "sig_buf.h"
#include "symtab.h"
#include "sym_names.h"
#include "message.h"

void sig_setup(const char* name, uint32_t attrs, const char* doc, const char* opts) {
    symtab_get_def(name)->attributes |= (attrs | ATTR_PROTECTED);
    if (doc) symtab_set_docstring(name, doc);
    if (opts) {
        Expr* o = parse_expression(opts);
        if (o) symtab_set_options(name, o);   /* takes ownership */
    }
}

bool sig_is_concrete(const Expr* e) {
    if (!e) return true;
    switch (e->type) {
        case EXPR_SYMBOL: {
            const char* n = e->data.symbol.name;
            return n == SYM_True || n == SYM_False || n == SYM_None || n == SYM_Automatic
                || n == SYM_All || n == SYM_I || n == SYM_Pi || n == SYM_E || n == SYM_Infinity;
        }
        case EXPR_FUNCTION:
            if (!sig_is_concrete(e->data.function.head)) {
                /* a head is fine when it is a builtin symbol (List, Rule, Complex, ...) */
                const Expr* h = e->data.function.head;
                if (h->type != EXPR_SYMBOL) return false;
            }
            for (size_t i = 0; i < e->data.function.arg_count; i++)
                if (!sig_is_concrete(e->data.function.args[i])) return false;
            return true;
        default:
            return true;
    }
}

char* sig_str(const Expr* e) {
    return expr_to_string((Expr*)e);
}

bool sig_pad_parse(const Expr* v, SigPad* out) {
    memset(out, 0, sizeof *out);
    if (!v) { out->mode = SIG_PAD_CONST; return true; }
    if (v->type == EXPR_SYMBOL && v->data.symbol.name == SYM_None) {
        out->mode = SIG_PAD_NONE; return true;
    }
    if (v->type == EXPR_STRING) {
        const char* s = v->data.string;
        if (strcmp(s, "Fixed") == 0)     { out->mode = SIG_PAD_FIXED; return true; }
        if (strcmp(s, "Periodic") == 0)  { out->mode = SIG_PAD_PERIODIC; return true; }
        if (strcmp(s, "Reflected") == 0) { out->mode = SIG_PAD_REFLECTED; return true; }
        if (strcmp(s, "Reversed") == 0)  { out->mode = SIG_PAD_REVERSED; return true; }
        return false;
    }
    double re;
    if (sig_scalar_real(v, &re)) { out->mode = SIG_PAD_CONST; out->cr = re; return true; }
    /* a complex constant */
    double* c; int64_t n; bool isc;
    Expr* wrap = expr_new_function(expr_new_symbol(SYM_List), (Expr*[]){ expr_copy((Expr*)v) }, 1);
    bool ok = sig_vector_cplx(wrap, &c, &n, &isc) && n == 1;
    expr_free(wrap);
    if (!ok) return false;
    out->mode = SIG_PAD_CONST; out->cr = c[0]; out->ci = c[1];
    free(c);
    return true;
}

int64_t sig_pad_index(SigPadMode mode, int64_t k, int64_t L) {
    if (L <= 1) return 0;
    switch (mode) {
        case SIG_PAD_FIXED: return 0;
        case SIG_PAD_PERIODIC: {
            int64_t i = (L - (k % L)) % L;
            return i;
        }
        case SIG_PAD_REFLECTED: {          /* ... x2 x1 | x0 x1 x2 ..., period 2(L-1) */
            int64_t per = 2 * (L - 1);
            int64_t i = k % per;
            return (i <= L - 1) ? i : per - i;
        }
        case SIG_PAD_REVERSED: {           /* ... x1 x0 | x0 x1 ..., period 2L */
            int64_t per = 2 * L;
            int64_t i = (k - 1) % per;
            return (i <= L - 1) ? i : per - 1 - i;
        }
        default: return 0;
    }
}

static bool sc_is_list(const Expr* e) {
    return e && e->type == EXPR_FUNCTION
        && e->data.function.head->type == EXPR_SYMBOL
        && e->data.function.head->data.symbol.name == SYM_List;
}

static bool sc_vec_len(const Expr* e, int64_t* n) {
    if (sc_is_list(e)) { *n = (int64_t)e->data.function.arg_count; return true; }
    if (e && e->type == EXPR_NDARRAY && e->data.ndarray.rank == 1) {
        *n = e->data.ndarray.dims[0]; return true;
    }
    return false;
}

static void msg_coeff(const char* head, const Expr* c) {
    char* s = sig_str(c);
    mth_message(head, "coeff",
                "Expecting a pair of non-empty vectors with the first element of the "
                "first vector being nonzero or a discrete TransferFunctionModel object "
                "instead of %s.", s);
    free(s);
}

int sig_parse_filter(const char* head, const Expr* C0, SigLFilter* f) {
    memset(f, 0, sizeof *f);
    Expr* owned = NULL;
    const Expr* C;
    if (C0->type == EXPR_FUNCTION && C0->data.function.head->type == EXPR_SYMBOL
        && (strcmp(C0->data.function.head->data.symbol.name, "TransferFunctionModel") == 0
            || strcmp(C0->data.function.head->data.symbol.name, "StateSpaceModel") == 0)) {
        /* a discrete-time model: its coefficient pair in powers of z^-1 */
        owned = sig_lti_filter_pair(C0);
        if (!owned) return 0;
        C = owned;
    } else {
        C = sig_list_view(C0, &owned);
    }
    int64_t la = 0, lb = 0;
    if (!sc_is_list(C) || C->data.function.arg_count != 2
        || !sc_vec_len(C->data.function.args[0], &la) || !sc_vec_len(C->data.function.args[1], &lb)
        || la == 0 || lb == 0) {
        bool model = C->type == EXPR_FUNCTION && C->data.function.head->type == EXPR_SYMBOL
            && strcmp(C->data.function.head->data.symbol.name, "TransferFunctionModel") == 0;
        if (!model) msg_coeff(head, C0);
        expr_free(owned);
        return model ? 0 : -1;
    }
    double *al = NULL, *be = NULL;
    int64_t na = 0, nb = 0;
    bool ac = false, bc = false;
    if (!sig_vector_cplx(C->data.function.args[0], &al, &na, &ac)
        || !sig_vector_cplx(C->data.function.args[1], &be, &nb, &bc)) {
        free(al); free(be); expr_free(owned);
        return 0;
    }
    expr_free(owned);
    bool cp = ac || bc;
    int rc = -1;
    if (!(al[0] == 0.0 && al[1] == 0.0)) {
        if (cp) {
            rc = sig_lfilter_init(f, be, nb, al, na, true) ? 1 : -1;
        } else {
            for (int64_t k = 0; k < na; k++) al[k] = al[2*k];
            for (int64_t k = 0; k < nb; k++) be[k] = be[2*k];
            rc = sig_lfilter_init(f, be, nb, al, na, false) ? 1 : -1;
        }
    }
    free(al); free(be);
    if (rc < 0) msg_coeff(head, C0);
    return rc;
}

/* sum a[t] b[t], t < n: BLAS ddot when available (what numpy's dot is),
 * else four accumulators the compiler can vectorise. */
static double sig_dot(const double* a, const double* b, int64_t n) {
#ifdef USE_LAPACK
    if (n > 0 && n <= INT_MAX) return cblas_ddot((int)n, a, 1, b, 1);
#endif
    double s0 = 0.0, s1 = 0.0, s2 = 0.0, s3 = 0.0;
    int64_t t = 0;
    for (; t + 4 <= n; t += 4) {
        s0 += a[t] * b[t]; s1 += a[t + 1] * b[t + 1];
        s2 += a[t + 2] * b[t + 2]; s3 += a[t + 3] * b[t + 3];
    }
    for (; t < n; t++) s0 += a[t] * b[t];
    return (s0 + s1) + (s2 + s3);
}

void sig_autocorr(const double* d, int64_t n, int64_t hmax, double* acc) {
    for (int64_t h = 0; h <= hmax; h++) acc[h] = 0.0;
    /* blocked over the samples so a block and its lag window stay in cache
     * for every lag (one pass over memory, not hmax + 1 of them) */
    const int64_t B = 4096;
    for (int64_t t0 = 0; t0 < n; t0 += B) {
        for (int64_t h = 0; h <= hmax; h++) {
            int64_t t1 = t0 + B;
            if (t1 > n - h) t1 = n - h;
            if (t1 > t0) acc[h] += sig_dot(d + t0 + h, d + t0, t1 - t0);
        }
    }
}
