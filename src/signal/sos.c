/* sos.c — second-order sections.
 *
 *   SecondOrderSections[m, SamplingPeriod -> tau]   (new; scipy 'sos' output)
 *       an inert container: m is n x 6, rows {b0, b1, b2, a0, a1, a2} with
 *       a0 = 1, the cascade prod (b0 z^2 + b1 z + b2)/(a0 z^2 + a1 z + a2).
 *   RecurrenceFilter[sos, x]          scipy sosfilt
 *   ZeroPhaseFilter[sos, x, opts]     scipy sosfiltfilt (Padding, PaddingSize)
 *   TransferFunctionModel[sos]        the cascade as one transfer function
 *
 * A cascade of biquads keeps a high-order design well conditioned where the
 * expanded polynomial loses digits, which is why the design heads hand their
 * results to ToSecondOrderSections. Real sections; complex data is filtered
 * as its real and imaginary parts.
 */
#include "signal_internal.h"
#include "sig_buf.h"
#include "sig_iirdesign.h"

#include <math.h>
#include <stdlib.h>
#include <string.h>

#include "eval.h"
#include "message.h"
#include "parse.h"
#include "sym_names.h"

static bool head_is(const Expr* e, const char* h) {
    return e && e->type == EXPR_FUNCTION && e->data.function.head->type == EXPR_SYMBOL
        && strcmp(e->data.function.head->data.symbol.name, h) == 0;
}

bool sig_is_sos(const Expr* e) {
    return head_is(e, "SecondOrderSections") && e->data.function.arg_count >= 1;
}

/* The section matrix (malloc'd, nsec x 6, normalised so a0 = 1) and the
 * sampling period (0 when not given). False when malformed. */
bool sig_sos_parse(const Expr* e, double** sos, int64_t* nsec, double* tau) {
    *sos = NULL; *nsec = 0; *tau = 0.0;
    if (!sig_is_sos(e)) return false;
    SigBuf b;
    if (!sig_buf_ingest(e->data.function.args[0], SIG_RANK2 | SIG_NONEMPTY, &b)) return false;
    bool ok = b.rank == 2 && b.dims[1] == 6;
    if (ok) {
        *nsec = b.n;
        *sos = malloc((size_t)b.total * sizeof(double));
        memcpy(*sos, b.data, (size_t)b.total * sizeof(double));
        for (int64_t s = 0; s < b.n && ok; s++) {
            double* r = *sos + 6 * s;
            if (r[3] == 0.0) { ok = false; break; }
            if (r[3] != 1.0) { double a0 = r[3]; for (int j = 0; j < 6; j++) r[j] /= a0; }
        }
    }
    sig_buf_free(&b);
    for (size_t i = 1; ok && i < e->data.function.arg_count; i++) {
        const Expr* o = e->data.function.args[i];
        if (head_is(o, SYM_Rule) && o->data.function.args[0]->type == EXPR_SYMBOL
            && strcmp(o->data.function.args[0]->data.symbol.name, "SamplingPeriod") == 0)
            sig_scalar_real(o->data.function.args[1], tau);
    }
    if (!ok) { free(*sos); *sos = NULL; }
    return ok;
}

/* ---- TransferFunctionModel[sos] ---------------------------------------- */

static Expr* poly2(double c0, double c1, double c2, Expr* z) {
    /* c0 z^2 + c1 z + c2 */
    Expr* t2 = expr_new_function(expr_new_symbol(SYM_Times), (Expr*[]){ expr_new_real(c0),
        expr_new_function(expr_new_symbol(SYM_Power), (Expr*[]){ expr_copy(z), expr_new_integer(2) }, 2) }, 2);
    Expr* t1 = expr_new_function(expr_new_symbol(SYM_Times), (Expr*[]){ expr_new_real(c1), expr_copy(z) }, 2);
    return expr_new_function(expr_new_symbol(SYM_Plus), (Expr*[]){ t2, t1, expr_new_real(c2) }, 3);
}

Expr* sig_sos_to_tf(const Expr* e) {
    double* sos;
    int64_t ns;
    double tau;
    if (!sig_sos_parse(e, &sos, &ns, &tau)) return NULL;
    Expr* z = parse_expression("\\[FormalZ]");
    Expr** nf = malloc((size_t)ns * sizeof(Expr*));
    Expr** df = malloc((size_t)ns * sizeof(Expr*));
    for (int64_t s = 0; s < ns; s++) {
        const double* r = sos + 6 * s;
        nf[s] = poly2(r[0], r[1], r[2], z);
        df[s] = poly2(r[3], r[4], r[5], z);
    }
    Expr* num = eval_and_free(expr_new_function(expr_new_symbol(SYM_Times), nf, (size_t)ns));
    Expr* den = eval_and_free(expr_new_function(expr_new_symbol(SYM_Times), df, (size_t)ns));
    free(nf); free(df); free(sos);
    Expr* nm = expr_new_function(expr_new_symbol(SYM_List), (Expr*[]){
        expr_new_function(expr_new_symbol(SYM_List), (Expr*[]){ num }, 1) }, 1);
    Expr* pair = expr_new_function(expr_new_symbol(SYM_List), (Expr*[]){ nm, den }, 2);
    Expr* rule = expr_new_function(expr_new_symbol(SYM_Rule), (Expr*[]){
        expr_new_symbol("SamplingPeriod"), (tau > 0.0 && tau != 1.0) ? expr_new_real(tau) : expr_new_integer(1) }, 2);
    return expr_new_function(expr_new_symbol("TransferFunctionModel"), (Expr*[]){ pair, z, rule }, 3);
}

/* ---- filtering ------------------------------------------------------------- */

/* Filter every channel (and the real and imaginary parts of complex data) of
 * `out` (a copy of the data) in place, with the per-line function `line`. */
typedef bool (*SosLine)(const double* sos, int64_t ns, double* x, int64_t n, ptrdiff_t stride, void* ctx);

static Expr* sos_run(Expr* xarg, const double* sos, int64_t ns, SosLine line, void* ctx) {
    SigBuf xb;
    if (!sig_buf_ingest(xarg, SIG_RANK1 | SIG_RANK2 | SIG_COMPLEX | SIG_NONEMPTY, &xb)) return NULL;
    size_t w = xb.cplx ? 2 : 1;
    size_t tot = (size_t)xb.total * w;
    double* out = malloc(tot * sizeof(double));
    memcpy(out, xb.data, tot * sizeof(double));
    bool ok = true;
    for (int64_t c = 0; ok && c < xb.nch; c++)
        for (size_t part = 0; ok && part < w; part++)
            ok = line(sos, ns, out + (size_t)c * w + part, xb.n, (ptrdiff_t)(xb.nch * (int64_t)w), ctx);
    Expr* r = NULL;
    if (ok) r = sig_emit(xb.like, xb.rank, xb.dims, out, xb.cplx);
    else free(out);
    sig_buf_free(&xb);
    return r;
}

static bool line_sosfilt(const double* sos, int64_t ns, double* x, int64_t n, ptrdiff_t stride, void* ctx) {
    (void)ctx;
    double* zi = calloc((size_t)ns * 2, sizeof(double));
    if (!zi) return false;
    sig_sosfilt(sos, ns, x, n, stride, zi);
    free(zi);
    return true;
}

Expr* sig_sos_recurrence(Expr* res, size_t argc) {
    if (argc != 2) return NULL;
    double* sos;
    int64_t ns;
    double tau;
    if (!sig_sos_parse(res->data.function.args[0], &sos, &ns, &tau)) return NULL;
    Expr* r = sos_run(res->data.function.args[1], sos, ns, line_sosfilt, NULL);
    free(sos);
    return r;
}

typedef struct { int mode; int64_t edge; const double* zi; } FFCtx;   /* mode 0 odd 1 even 2 const 3 none */

static bool line_sosfiltfilt(const double* sos, int64_t ns, double* x, int64_t n, ptrdiff_t stride, void* vctx) {
    FFCtx* c = vctx;
    int64_t e = c->edge, L = n + 2 * e;
    double* ext = malloc((size_t)L * sizeof(double));
    double* z = malloc((size_t)ns * 2 * sizeof(double));
    if (!ext || !z) { free(ext); free(z); return false; }
    double x0 = x[0], xl = x[(n - 1) * stride];
    for (int64_t k = 0; k < n; k++) ext[e + k] = x[k * stride];
    for (int64_t k = 1; k <= e; k++) {
        double lv = x[k * stride], rv = x[(n - 1 - k) * stride];
        switch (c->mode) {
            case 0: ext[e - k] = 2.0 * x0 - lv; ext[e + n - 1 + k] = 2.0 * xl - rv; break;
            case 1: ext[e - k] = lv;            ext[e + n - 1 + k] = rv; break;
            default: ext[e - k] = x0;           ext[e + n - 1 + k] = xl; break;
        }
    }
    for (int64_t j = 0; j < 2 * ns; j++) z[j] = c->zi[j] * ext[0];
    sig_sosfilt(sos, ns, ext, L, 1, z);
    /* the backward pass in place with a negative stride (no reversal copies),
     * stopping before the left pad, whose outputs are discarded */
    double y0 = ext[L - 1];
    for (int64_t j = 0; j < 2 * ns; j++) z[j] = c->zi[j] * y0;
    sig_sosfilt(sos, ns, ext + (L - 1), L - e, -1, z);
    for (int64_t k = 0; k < n; k++) x[k * stride] = ext[e + k];
    free(ext); free(z);
    return true;
}

bool sig_sosfiltfilt_line(const double* sos, int64_t ns, const double* zi, int64_t edge,
                          double* x, int64_t n, ptrdiff_t stride) {
    FFCtx c;
    c.mode = 0; c.edge = edge; c.zi = zi;
    return line_sosfiltfilt(sos, ns, x, n, stride, &c);
}

Expr* sig_sos_zero_phase(Expr* res, size_t argc, const Expr* padopt, const Expr* sizeopt) {
    if (argc != 2) return NULL;
    double* sos;
    int64_t ns;
    double tau;
    if (!sig_sos_parse(res->data.function.args[0], &sos, &ns, &tau)) return NULL;
    FFCtx c;
    c.mode = 0;
    const char* bad = NULL;
    if (padopt) {
        if (padopt->type == EXPR_SYMBOL && padopt->data.symbol.name == SYM_None) c.mode = 3;
        else if (padopt->type == EXPR_STRING && strcmp(padopt->data.string, "Odd") == 0) c.mode = 0;
        else if (padopt->type == EXPR_STRING && strcmp(padopt->data.string, "Reflected") == 0) c.mode = 1;
        else if (padopt->type == EXPR_STRING && strcmp(padopt->data.string, "Fixed") == 0) c.mode = 2;
        else bad = "Padding";
    }
    /* scipy: 3 (2 nsec + 1 - min(# b2 == 0, # a2 == 0)) */
    int64_t zb = 0, za = 0;
    for (int64_t s = 0; s < ns; s++) { zb += sos[6*s + 2] == 0.0; za += sos[6*s + 5] == 0.0; }
    c.edge = 3 * (2 * ns + 1 - (zb < za ? zb : za));
    if (!bad && sizeopt && !(sizeopt->type == EXPR_SYMBOL && sizeopt->data.symbol.name == SYM_Automatic)) {
        if (sizeopt->type == EXPR_INTEGER && sizeopt->data.integer >= 0) c.edge = sizeopt->data.integer;
        else bad = "PaddingSize";
    }
    if (bad) {
        mth_message("ZeroPhaseFilter", "optx", "Invalid setting for the option %s.", bad);
        free(sos);
        return NULL;
    }
    if (c.mode == 3) c.edge = 0;
    int64_t n = 0;
    {
        SigBuf xb;
        if (!sig_buf_ingest(res->data.function.args[1], SIG_RANK1 | SIG_RANK2 | SIG_COMPLEX | SIG_NONEMPTY, &xb)) {
            free(sos);
            return NULL;
        }
        n = xb.n;
        sig_buf_free(&xb);
    }
    if (c.edge >= n && c.mode != 3) {
        mth_message("ZeroPhaseFilter", "len",
                    "The signal must be longer than the padding size %lld.", (long long)c.edge);
        free(sos);
        return NULL;
    }
    double* zi = malloc((size_t)ns * 2 * sizeof(double));
    if (!zi || !sig_sosfilt_zi(sos, ns, zi)) {
        mth_message("ZeroPhaseFilter", "zi",
                    "The filter has no steady state (a pole at z = 1); use Method -> \"Gustafsson\".");
        free(zi); free(sos);
        return NULL;
    }
    c.zi = zi;
    Expr* r = sos_run(res->data.function.args[1], sos, ns, line_sosfiltfilt, &c);
    free(zi); free(sos);
    return r;
}
