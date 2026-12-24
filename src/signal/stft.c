/* stft.c — the short-time Fourier transform (WL).
 *
 *   ShortTimeFourier[x(, n(, d(, w)))]
 *       ShortTimeFourierData[<|"Data" -> m, "PartitionSize" -> n,
 *         "PartitionOffset" -> d, "SmoothingWindow" -> w | Automatic,
 *         "PartitionPadding" -> n, "SampleRate" -> 1,
 *         "FourierParameters" -> {1, -1}, "DataType" -> List,
 *         "Transform" -> ShortTimeFourier|>]
 *     where m is SpectrogramArray[x, n, d, w] -- the same partitions, padding
 *     and defaults (read off WL: the rows agree element for element).
 *   stfd["Data"], stfd["PartitionSize"], ..., stfd["Properties"].
 *   InverseShortTimeFourier[stfd]  the overlap-add of the inverse Fourier
 *     transforms of the rows, (rows - 1) d + n samples, WITHOUT window
 *     normalisation (WL's definition: a windowed transform comes back
 *     windowed).
 *
 * scipy.signal.stft / istft scale by the window and divide the overlap-add
 * by the summed squared window; with a COLA window and that division the
 * pair reconstructs. Here the transform is WL's.
 */
#include "signal_internal.h"
#include "sig_buf.h"
#include "sig_fft.h"

#include <math.h>
#include <stdlib.h>
#include <string.h>

#include "eval.h"
#include "message.h"
#include "parse.h"
#include "sym_names.h"
#include "symtab.h"

static bool is_head(const Expr* e, const char* h) {
    return e && e->type == EXPR_FUNCTION && e->data.function.head->type == EXPR_SYMBOL
        && strcmp(e->data.function.head->data.symbol.name, h) == 0;
}

Expr* builtin_short_time_fourier(Expr* res) {
    size_t argc = res->data.function.arg_count;
    if (argc < 1) return NULL;
    /* The data: SpectrogramArray's, on the same arguments. */
    Expr** a = malloc(argc * sizeof(Expr*));
    for (size_t i = 0; i < argc; i++) a[i] = expr_copy(res->data.function.args[i]);
    Expr* sc = expr_new_function(expr_new_symbol("SpectrogramArray"), a, argc);
    free(a);
    Expr* data = eval_and_free(sc);
    if (is_head(data, "SpectrogramArray") || data->type == EXPR_SYMBOL) { expr_free(data); return NULL; }
    /* The partition parameters SpectrogramArray chose. */
    int64_t L = 0;
    {
        SigBuf xb;
        if (!sig_buf_ingest(res->data.function.args[0], SIG_RANK1 | SIG_COMPLEX | SIG_NONEMPTY, &xb)) {
            expr_free(data);
            return NULL;
        }
        L = xb.n;
        sig_buf_free(&xb);
    }
    int64_t n = (argc >= 2 && res->data.function.args[1]->type == EXPR_INTEGER)
        ? res->data.function.args[1]->data.integer
        : (int64_t)1 << (int64_t)nearbyint(log2((double)L) / 2.0 + 1.0);
    int64_t d = (argc >= 3 && res->data.function.args[2]->type == EXPR_INTEGER)
        ? res->data.function.args[2]->data.integer : (int64_t)nearbyint((double)n / 3.0);
    if (d < 1) d = 1;
    Expr* win = (argc >= 4) ? expr_copy(res->data.function.args[3]) : expr_new_symbol(SYM_Automatic);
    #define RULE(K, V) expr_new_function(expr_new_symbol(SYM_Rule), (Expr*[]){ expr_new_string(K), (V) }, 2)
    Expr* rules[9] = {
        RULE("Data", data),
        RULE("PartitionSize", expr_new_integer(n)),
        RULE("PartitionOffset", expr_new_integer(d)),
        RULE("SmoothingWindow", win),
        RULE("PartitionPadding", expr_new_integer(n)),
        RULE("SampleRate", expr_new_integer(1)),
        RULE("FourierParameters", expr_new_function(expr_new_symbol(SYM_List),
                                      (Expr*[]){ expr_new_integer(1), expr_new_integer(-1) }, 2)),
        RULE("DataType", expr_new_symbol(SYM_List)),
        RULE("Transform", expr_new_symbol("ShortTimeFourier")),
    };
    #undef RULE
    Expr* assoc = eval_and_free(expr_new_function(expr_new_symbol(SYM_Association), rules, 9));
    return expr_new_function(expr_new_symbol("ShortTimeFourierData"), (Expr*[]){ assoc }, 1);
}

/* Look a key up in ShortTimeFourierData[<|...|>]. */
static Expr* stfd_get(const Expr* stfd, const char* key) {
    if (!is_head(stfd, "ShortTimeFourierData") || stfd->data.function.arg_count != 1) return NULL;
    Expr* call = expr_new_function(expr_new_symbol("Lookup"),
        (Expr*[]){ expr_copy(stfd->data.function.args[0]), expr_new_string(key) }, 2);
    Expr* r = eval_and_free(call);
    if (is_head(r, "Missing")) { expr_free(r); return NULL; }
    return r;
}

Expr* builtin_inverse_short_time_fourier(Expr* res) {
    if (res->data.function.arg_count != 1) return NULL;
    const Expr* s = res->data.function.args[0];
    Expr* data = stfd_get(s, "Data");
    Expr* pn = stfd_get(s, "PartitionSize");
    Expr* pd = stfd_get(s, "PartitionOffset");
    Expr* r = NULL;
    SigBuf db;
    memset(&db, 0, sizeof db);
    if (data && pn && pd && pn->type == EXPR_INTEGER && pd->type == EXPR_INTEGER
        && sig_buf_ingest(data, SIG_RANK2 | SIG_COMPLEX | SIG_FORCE_CPLX | SIG_NONEMPTY, &db)) {
        int64_t rows = db.n, n = db.nch, d = pd->data.integer;
        int64_t len = (rows - 1) * d + n;
        double* acc = calloc((size_t)len * 2, sizeof(double));
        double* buf = sig_fft_alloc((size_t)n * 2);
        for (int64_t q = 0; q < rows; q++) {
            memcpy(buf, db.data + 2 * q * n, (size_t)n * 2 * sizeof(double));
            sig_fft_c2c(buf, n, +1);                 /* inverse of the {1, -1} transform */
            for (int64_t k = 0; k < n; k++) {
                acc[2*(q*d + k)] += buf[2*k] / (double)n;
                acc[2*(q*d + k) + 1] += buf[2*k+1] / (double)n;
            }
        }
        sig_fft_free(buf);
        /* a real signal's transform comes back real (to roundoff) */
        double mx = 0.0, mi = 0.0;
        for (int64_t k = 0; k < len; k++) {
            if (fabs(acc[2*k]) > mx) mx = fabs(acc[2*k]);
            if (fabs(acc[2*k+1]) > mi) mi = fabs(acc[2*k+1]);
        }
        if (mi <= 1e3 * 2.220446049250313e-16 * (mx > 1.0 ? mx : 1.0)) {
            double* re = malloc((size_t)len * sizeof(double));
            for (int64_t k = 0; k < len; k++) re[k] = acc[2*k];
            free(acc);
            r = sig_emit_vec(NULL, len, re, false);
        } else {
            r = sig_emit_vec(NULL, len, acc, true);
        }
        sig_buf_free(&db);
    }
    expr_free(data); expr_free(pn); expr_free(pd);
    return r;
}

void sig_stft_init(void) {
    /* The data object holds its spectrogram as a packed matrix inside an
     * Association (nested packing, docs/design/packed_arrays.md D3): the
     * wrapper and the inverse, which reads it back through Lookup, move it
     * whole, so neither materialises 10^6 boxed complex numbers. */
    symtab_set_packed_nested("ShortTimeFourier");
    symtab_set_packed_nested("ShortTimeFourierData");
    symtab_set_packed_nested("InverseShortTimeFourier");
    /* stfd["Key"] and stfd["Properties"]: SubValues on the data head. */
    const char* defs =
        "ShortTimeFourierData[a_Association][\"Properties\"] := "
        "  {\"Data\", \"PartitionSize\", \"PartitionOffset\", \"SmoothingWindow\", "
        "   \"PartitionPadding\", \"FourierParameters\", \"SampleRate\", \"DataType\"};"
        "ShortTimeFourierData[a_Association][k_String] := a[k] /; KeyExistsQ[a, k];"
        "SetAttributes[ShortTimeFourierData, Protected]";
    Expr* e = parse_expression(defs);
    if (e) expr_free(eval_and_free(e));
}
