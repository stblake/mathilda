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

/* The pass's initial state: zi scaled by the first sample it sees (`s0`,
 * interleaved when cp). */
static void scaled_state(const SigLFilter* f, bool cp, const double* zi, const double* s0, double* z) {
    double s0r = s0[0], s0i = cp ? s0[1] : 0.0;
    for (int64_t i = 0; i < f->m; i++) {
        if (cp) {
            double zr = f->cplx ? zi[2*i] : zi[i], zim = f->cplx ? zi[2*i+1] : 0.0;
            z[2*i] = zr * s0r - zim * s0i;
            z[2*i+1] = zr * s0i + zim * s0r;
        } else {
            z[i] = zi[i] * s0r;
        }
    }
}

/* The padding method over one line: x (n samples, stride xs in values) to
 * out (stride os). Two passes over one buffer and nothing else: the forward
 * pass reads the two constructed pads and the data where it lies, and the
 * backward pass runs in place with a negative stride, writing the data part
 * straight into `out` and never computing the left pad's outputs, which are
 * discarded. The same arithmetic, in the same order, as filtering the
 * extended line, reversing, filtering and reversing (scipy filtfilt). */
static bool zp_pad_line(const SigLFilter* f, bool cp, const double* zi, ZPPad mode,
                        int64_t edge, const double* x, ptrdiff_t xs, int64_t n,
                        double* out, ptrdiff_t os) {
    size_t w = cp ? 2 : 1;
    int64_t N = n + 2 * edge;
    double* y = malloc((size_t)N * w * sizeof(double));
    double* pads = malloc((size_t)(edge > 0 ? 2 * edge : 1) * w * sizeof(double));
    double* z = malloc((size_t)(f->m > 0 ? f->m : 1) * 2 * sizeof(double));
    if (!y || !pads || !z) { free(y); free(pads); free(z); return false; }
    double* lp = pads;                 /* the left pad, in time order */
    double* rp = pads + w * (size_t)edge;
    for (size_t t = 0; t < w; t++) {
        double x0 = x[t], xl = x[w * (size_t)((n - 1) * xs) + t];
        for (int64_t i = 0; i < edge; i++) {
            double lv, rv;
            double xli = x[w * (size_t)((edge - i) * xs) + t];   /* left sample i mirrors x[edge - i] */
            double xri = x[w * (size_t)((n - 2 - i) * xs) + t];  /* right sample i mirrors x[n - 2 - i] */
            switch (mode) {
                case ZP_ODD:   lv = 2.0 * x0 - xli; rv = 2.0 * xl - xri; break;
                case ZP_EVEN:  lv = xli;            rv = xri;            break;
                default:       lv = x0;             rv = xl;             break;
            }
            lp[w*i + t] = lv;
            rp[w*i + t] = rv;
        }
    }
    /* forward, from zi times the first extended sample */
    scaled_state(f, cp, zi, edge > 0 ? lp : x, z);
    sig_lfilter_run2(f, lp, 1, y, 1, edge, cp, z);
    sig_lfilter_run2(f, x, xs, y + w * (size_t)edge, 1, n, cp, z);
    sig_lfilter_run2(f, rp, 1, y + w * (size_t)(edge + n), 1, edge, cp, z);
    /* backward, from zi times the last forward output */
    double* last = y + w * (size_t)(N - 1);
    scaled_state(f, cp, zi, last, z);
    sig_lfilter_run2(f, last, -1, last, -1, edge, cp, z);
    double* dlast = y + w * (size_t)(edge + n - 1);
    sig_lfilter_run2(f, dlast, -1, out + w * (size_t)((n - 1) * os), -os, n, cp, z);
    free(y); free(pads); free(z);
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
        if (!gust && (!cp || f.cplx) && (xb.cplx || !cp)) {
            /* the data's own layout: filter channel c in place of copying it
             * out and back */
            ok = zp_pad_line(&f, cp, zi, mode, edge, xb.data + w * (size_t)c, nch, n,
                             out + w * (size_t)c, nch);
            continue;
        }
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
                              : zp_pad_line(&f, false, zi, mode, edge, rl, 1, n, ro, 1);
                    for (int64_t k = 0; ok && k < n; k++) lout[w*k + part] = ro[k];
                }
                free(rl); free(ro);
            }
        } else {
            ok = zp_pad_line(&f, cp, zi, mode, edge, line, 1, n, lout, 1);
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
