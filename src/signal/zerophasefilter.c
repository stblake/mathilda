/* zerophasefilter.c — ZeroPhaseFilter[filt, x]: forward-backward filtering
 * (scipy.signal.filtfilt, MATLAB filtfilt).
 *
 * The filter runs forward over the signal and then backward over the result,
 * so the phase responses cancel (zero phase) and the magnitude response is
 * squared. `filt` is RecurrenceFilter's coefficient pair {alpha, beta}
 * (denominator first). Two ways of handling the ends, as scipy:
 *
 *   Method -> "Padding" (default): the signal is extended at both ends by
 *     PaddingSize samples (default 3 Max[Length[alpha], Length[beta]]) of
 *       Padding -> "Odd"       2 x[0] - x[k]     (scipy padtype="odd", default)
 *                  "Reflected" x[k]              ("even")
 *                  "Fixed"     x[0]              ("constant")
 *                  None        no extension
 *     and each pass starts from the filter's steady state (lfilter_zi) scaled
 *     by the first sample it sees.
 *   Method -> "Gustafsson": the initial conditions of both passes are chosen
 *     so that forward-backward and backward-forward filtering agree (F.
 *     Gustafsson, IEEE Trans. Signal Processing 44 (1996) 988-992), by least
 *     squares; "ImpulseResponseLength" -> n truncates the problem to the
 *     signal's ends. Real coefficients.
 *
 * A rank-2 x is time x channels: each column is filtered. Machine precision.
 */
#include "signal_internal.h"
#include "sig_buf.h"
#include "sig_iir.h"

#include <math.h>
#include <stdlib.h>
#include <string.h>

#include "message.h"
#include "options.h"
#include "sym_names.h"

typedef enum { ZP_ODD, ZP_EVEN, ZP_CONST, ZP_NONE } ZPPad;

/* Run the filter over n samples of `x` (contiguous; complex when cp) forward
 * or reversed, from state zi * s0 where s0 is the first sample the pass
 * sees. `y` receives the outputs in the original order. */
static void pass(const SigLFilter* f, bool cp, const double* zi, const double* x,
                 double* y, int64_t n, bool reverse, double* z, double* tmp) {
    int64_t m = f->m;
    size_t w = cp ? 2 : 1;
    const double* src = x;
    if (reverse) {
        for (int64_t k = 0; k < n; k++)
            for (size_t t = 0; t < w; t++) tmp[w*k + t] = x[w*(n-1-k) + t];
        src = tmp;
    }
    double s0r = src[0], s0i = cp ? src[1] : 0.0;
    for (int64_t i = 0; i < m; i++) {
        if (cp) {
            double zr = f->cplx ? zi[2*i] : zi[i], zim = f->cplx ? zi[2*i+1] : 0.0;
            z[2*i] = zr * s0r - zim * s0i;
            z[2*i+1] = zr * s0i + zim * s0r;
        } else {
            z[i] = zi[i] * s0r;
        }
    }
    double* dst = reverse ? tmp : y;
    sig_lfilter_run(f, src, dst, n, 1, cp, z);
    if (reverse)
        for (int64_t k = 0; k < n; k++)
            for (size_t t = 0; t < w; t++) y[w*(n-1-k) + t] = tmp[w*k + t];
}

/* The padding method over one line. */
static bool zp_pad_line(const SigLFilter* f, bool cp, const double* zi, ZPPad mode,
                        int64_t edge, const double* x, int64_t n, double* out) {
    size_t w = cp ? 2 : 1;
    int64_t N = n + 2 * edge;
    double* ext = malloc((size_t)N * w * sizeof(double));
    double* y = malloc((size_t)N * w * sizeof(double));
    double* tmp = malloc((size_t)N * w * sizeof(double));
    double* z = malloc((size_t)(f->m > 0 ? f->m : 1) * 2 * sizeof(double));
    if (!ext || !y || !tmp || !z) { free(ext); free(y); free(tmp); free(z); return false; }
    for (size_t t = 0; t < w; t++) {
        double x0 = x[t], xl = x[w*(n-1) + t];
        for (int64_t i = 0; i < edge; i++) {
            double lv, rv;
            int64_t li = edge - i;               /* left sample i mirrors x[edge - i] */
            int64_t ri = n - 2 - i;              /* right sample i mirrors x[n - 2 - i] */
            switch (mode) {
                case ZP_ODD:   lv = 2.0 * x0 - x[w*li + t]; rv = 2.0 * xl - x[w*ri + t]; break;
                case ZP_EVEN:  lv = x[w*li + t];            rv = x[w*ri + t];            break;
                default:       lv = x0;                     rv = xl;                     break;
            }
            ext[w*i + t] = lv;
            ext[w*(edge + n + i) + t] = rv;
        }
        for (int64_t k = 0; k < n; k++) ext[w*(edge + k) + t] = x[w*k + t];
    }
    pass(f, cp, zi, ext, y, N, false, z, tmp);
    pass(f, cp, zi, y, y, N, true, z, tmp);
    memcpy(out, y + w * (size_t)edge, (size_t)n * w * sizeof(double));
    free(ext); free(y); free(tmp); free(z);
    return true;
}

/* lfilter over a real line from a zero state (or the given state), reversed
 * when asked; out may alias x. */
static void lf(const SigLFilter* f, const double* x, double* out, int64_t n, bool reverse,
               const double* z0, double* z, double* tmp) {
    for (int64_t i = 0; i < f->m; i++) z[i] = z0 ? z0[i] : 0.0;
    if (!reverse) { sig_lfilter_run(f, x, out, n, 1, false, z); return; }
    for (int64_t k = 0; k < n; k++) tmp[k] = x[n-1-k];
    sig_lfilter_run(f, tmp, tmp, n, 1, false, z);
    for (int64_t k = 0; k < n; k++) out[n-1-k] = tmp[k];
}

/* Gustafsson's method over one real line (scipy's _filtfilt_gust). */
static bool zp_gust_line(const SigLFilter* f, const double* x, int64_t n, int64_t irlen,
                         double* out) {
    int64_t order = f->m;
    if (order == 0) {
        double s = f->b[0] * f->b[0];
        for (int64_t k = 0; k < n; k++) out[k] = s * x[k];
        return true;
    }
    int64_t m = (irlen <= 0 || n <= 2 * irlen) ? n : irlen;
    bool full = (m == n);
    double* Obs = calloc((size_t)(m * order), sizeof(double));     /* m x order, row-major */
    double* S = malloc((size_t)(m * order) * sizeof(double));
    double* col = malloc((size_t)(m > n ? m : n) * sizeof(double));
    double* tmp = malloc((size_t)(m > n ? m : n) * sizeof(double));
    double* z = malloc((size_t)order * sizeof(double));
    double* zi = calloc((size_t)order, sizeof(double));
    double* yf = malloc((size_t)n * sizeof(double));
    double* yfb = malloc((size_t)n * sizeof(double));
    double* yb = malloc((size_t)n * sizeof(double));
    int64_t rows = full ? m : 2 * m;
    double* M = calloc((size_t)(rows * 2 * order), sizeof(double));
    double* d = malloc((size_t)rows * sizeof(double));
    bool ok = Obs && S && col && tmp && z && zi && yf && yfb && yb && M && d;
    if (ok) {
        /* Obs[:, 0]: the zero-input response from state e0; column k is it
         * shifted down by k. */
        zi[0] = 1.0;
        for (int64_t k = 0; k < m; k++) col[k] = 0.0;
        lf(f, col, col, m, false, zi, z, tmp);
        for (int64_t k = 0; k < order; k++)
            for (int64_t i = k; i < m; i++) Obs[i*order + k] = col[i - k];
        /* S = lfilter(b, a, Obs[::-1]) column by column. */
        for (int64_t k = 0; k < order; k++) {
            for (int64_t i = 0; i < m; i++) col[i] = Obs[(m-1-i)*order + k];
            lf(f, col, col, m, false, NULL, z, tmp);
            for (int64_t i = 0; i < m; i++) S[i*order + k] = col[i];
        }
        /* M = [S^R - O, O^R - S] (or its block form for m < n). */
        for (int64_t i = 0; i < m; i++)
            for (int64_t k = 0; k < order; k++) {
                double sr = S[(m-1-i)*order + k], o = Obs[i*order + k];
                double orv = Obs[(m-1-i)*order + k], s = S[i*order + k];
                if (full) {
                    M[i*(2*order) + k] = sr - o;
                    M[i*(2*order) + order + k] = orv - s;
                } else {
                    M[i*(2*order) + k] = sr - o;
                    M[(m+i)*(2*order) + order + k] = orv - s;
                }
            }
        /* Naive fb and bf passes from zero state. */
        lf(f, x, yf, n, false, NULL, z, tmp);
        lf(f, yf, yfb, n, true, NULL, z, tmp);
        lf(f, x, yb, n, true, NULL, z, tmp);
        lf(f, yb, yb, n, false, NULL, z, tmp);          /* yb := ybf */
        if (full) {
            for (int64_t i = 0; i < n; i++) d[i] = yb[i] - yfb[i];
        } else {
            for (int64_t i = 0; i < m; i++) {
                d[i] = yb[i] - yfb[i];
                d[m + i] = yb[n - m + i] - yfb[n - m + i];
            }
        }
        /* Keep a copy of the blocks of W = [S^R, O^R] before lstsq destroys M. */
        ok = sig_lstsq(rows, 2 * order, M, d);
        if (ok) {
            /* y_opt = y_fb + W ic_opt */
            for (int64_t i = 0; i < n; i++) out[i] = yfb[i];
            for (int64_t i = 0; i < m; i++) {
                double wl = 0.0, wr = 0.0;
                for (int64_t k = 0; k < order; k++) {
                    double sr = S[(m-1-i)*order + k], orv = Obs[(m-1-i)*order + k];
                    if (full) wl += sr * d[k] + orv * d[order + k];
                    else { wl += sr * d[k]; wr += orv * d[order + k]; }
                }
                if (full) out[i] += wl;
                else { out[i] += wl; out[n - m + i] += wr; }
            }
        }
    }
    free(Obs); free(S); free(col); free(tmp); free(z); free(zi);
    free(yf); free(yfb); free(yb); free(M); free(d);
    return ok;
}

Expr* builtin_zero_phase_filter(Expr* res) {
    const Expr *padopt = NULL, *sizeopt = NULL, *methopt = NULL, *iropt = NULL;
    const OptEntry ents[4] = {
        { "Padding", &padopt, NULL }, { "PaddingSize", &sizeopt, NULL },
        { "Method", &methopt, NULL }, { "ImpulseResponseLength", &iropt, NULL } };
    size_t argc = res->data.function.arg_count;
    if (!options_extract(res, "ZeroPhaseFilter", ents, 4, &argc)) return NULL;
    if (argc != 2) return NULL;
    Expr* const* A = res->data.function.args;
    if (sig_is_sos(A[0])) {
        if (methopt && !(methopt->type == EXPR_SYMBOL && methopt->data.symbol.name == SYM_Automatic)
            && !(methopt->type == EXPR_STRING && strcmp(methopt->data.string, "Padding") == 0)) {
            mth_message("ZeroPhaseFilter", "sosm", "Second-order sections are filtered with Method -> \"Padding\" only.");
            return NULL;
        }
        return sig_sos_zero_phase(res, argc, padopt, sizeopt);
    }

    SigLFilter f;
    int rc = sig_parse_filter("ZeroPhaseFilter", A[0], &f);
    if (rc <= 0) return NULL;

    /* options */
    ZPPad mode = ZP_ODD;
    bool gust = false;
    int64_t edge = 3 * (f.m + 1), irlen = 0;
    const char* bad = NULL;
    if (padopt) {
        if (padopt->type == EXPR_SYMBOL && padopt->data.symbol.name == SYM_None) mode = ZP_NONE;
        else if (padopt->type == EXPR_STRING && strcmp(padopt->data.string, "Odd") == 0) mode = ZP_ODD;
        else if (padopt->type == EXPR_STRING && strcmp(padopt->data.string, "Reflected") == 0) mode = ZP_EVEN;
        else if (padopt->type == EXPR_STRING && strcmp(padopt->data.string, "Fixed") == 0) mode = ZP_CONST;
        else bad = "Padding";
    }
    if (!bad && sizeopt && !(sizeopt->type == EXPR_SYMBOL && sizeopt->data.symbol.name == SYM_Automatic)) {
        if (sizeopt->type == EXPR_INTEGER && sizeopt->data.integer >= 0) edge = sizeopt->data.integer;
        else bad = "PaddingSize";
    }
    if (!bad && methopt && !(methopt->type == EXPR_SYMBOL && methopt->data.symbol.name == SYM_Automatic)) {
        if (methopt->type == EXPR_STRING && strcmp(methopt->data.string, "Gustafsson") == 0) gust = true;
        else if (!(methopt->type == EXPR_STRING && strcmp(methopt->data.string, "Padding") == 0)) bad = "Method";
    }
    if (!bad && iropt && !(iropt->type == EXPR_SYMBOL && iropt->data.symbol.name == SYM_Automatic)) {
        if (iropt->type == EXPR_INTEGER && iropt->data.integer >= 1) irlen = iropt->data.integer;
        else bad = "ImpulseResponseLength";
    }
    if (bad) {
        mth_message("ZeroPhaseFilter", "optx", "Invalid setting for the option %s.", bad);
        sig_lfilter_free(&f);
        return NULL;
    }
    if (mode == ZP_NONE) edge = 0;
    if (gust && f.cplx) {
        mth_message("ZeroPhaseFilter", "gust",
                    "Method -> \"Gustafsson\" needs real filter coefficients.");
        sig_lfilter_free(&f);
        return NULL;
    }

    SigBuf xb;
    if (!sig_buf_ingest(A[1], SIG_RANK1 | SIG_RANK2 | SIG_COMPLEX | SIG_NONEMPTY, &xb)) {
        sig_lfilter_free(&f);
        return NULL;
    }
    int64_t n = xb.n, nch = xb.nch;
    if (!gust && edge >= n && mode != ZP_NONE) {
        mth_message("ZeroPhaseFilter", "len",
                    "The signal must be longer than the padding size %lld.", (long long)edge);
        sig_buf_free(&xb); sig_lfilter_free(&f);
        return NULL;
    }
    bool cp = f.cplx || xb.cplx;
    size_t w = cp ? 2 : 1;
    double* zi = calloc((size_t)(f.m > 0 ? f.m : 1) * 2, sizeof(double));
    double* line = malloc((size_t)n * w * sizeof(double));
    double* lout = malloc((size_t)n * w * sizeof(double));
    double* out = malloc((size_t)(n * nch) * w * sizeof(double));
    bool ok = zi && line && lout && out && (gust || sig_lfilter_zi(&f, zi));
    for (int64_t c = 0; ok && c < nch; c++) {
        for (int64_t k = 0; k < n; k++) {
            size_t s = (size_t)(k * nch + c);
            if (cp) { line[2*k] = xb.cplx ? xb.data[2*s] : xb.data[s];
                      line[2*k+1] = xb.cplx ? xb.data[2*s+1] : 0.0; }
            else line[k] = xb.data[s];
        }
        if (gust || (cp && !f.cplx)) {
            /* A real filter is real-linear: complex data is its real and
             * imaginary parts filtered independently. */
            for (size_t part = 0; part < w && ok; part++) {
                double* rl = malloc((size_t)n * sizeof(double));
                double* ro = malloc((size_t)n * sizeof(double));
                ok = rl && ro;
                if (ok) {
                    for (int64_t k = 0; k < n; k++) rl[k] = line[w*k + part];
                    ok = gust ? zp_gust_line(&f, rl, n, irlen, ro)
                              : zp_pad_line(&f, false, zi, mode, edge, rl, n, ro);
                    for (int64_t k = 0; ok && k < n; k++) lout[w*k + part] = ro[k];
                }
                free(rl); free(ro);
            }
        } else {
            ok = zp_pad_line(&f, cp, zi, mode, edge, line, n, lout);
        }
        for (int64_t k = 0; ok && k < n; k++) {
            size_t s = (size_t)(k * nch + c);
            if (cp) { out[2*s] = lout[2*k]; out[2*s+1] = lout[2*k+1]; }
            else out[s] = lout[k];
        }
    }
    Expr* result = NULL;
    if (ok) {
        result = sig_emit(xb.like, xb.rank, xb.dims, out, cp);
        out = NULL;
    } else if (!gust) {
        mth_message("ZeroPhaseFilter", "zi",
                    "The filter has no steady state (a pole at z = 1); use Method -> \"Gustafsson\".");
    } else {
        mth_message("ZeroPhaseFilter", "gustls",
                    "The Gustafsson initial conditions could not be determined.");
    }
    free(zi); free(line); free(lout); free(out);
    sig_buf_free(&xb); sig_lfilter_free(&f);
    return result;
}
