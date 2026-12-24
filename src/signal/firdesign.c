/* firdesign.c — FIR filter design and the band filters.
 *
 *   LowpassFilter[data, wc(, n(, wfun))]          HighpassFilter[data, wc(, n(, wfun))]
 *   BandpassFilter[data, {w1, w2}(, n(, wfun))]    BandstopFilter[data, {w1, w2}(, n(, wfun))]
 *       data filtered with a length-n windowed-sinc kernel; frequencies in
 *       radians per sample (divided by SampleRate when given). The kernel is
 *       the ideal response h(t) at t = k - (n-1)/2,
 *           lowpass   sin(wc t)/(Pi t)          highpass  (sin(Pi t) - sin(wc t))/(Pi t)
 *           bandpass  (sin(w2 t) - sin(w1 t))/(Pi t)   bandstop  1 - bandpass (with sin(Pi t))
 *       times wfun[k/(n-1) - 1/2] (default HammingWindow; a window head, a
 *       function, or the n window values), and a lowpass kernel is normalised
 *       to unit DC gain. The default n is
 *       2 h + 1 with h = Round[Pi/d] (one more when that is odd and Pi/d >= h),
 *       d the distance of the band edges from 0, Pi and each other, but at
 *       most the data length; output k is centred on sample k + Floor[n/2] -
 *       (n - 1)/2 (even kernels are half a sample late). Padding ->
 *       "Fixed" (default) | "Reflected" | "Periodic" | c | None. An array of
 *       any rank is filtered separably along every level. A lowpass
 *       cutoff >= Pi leaves the data unchanged.
 *
 *   LeastSquaresFilterKernel[{"Lowpass" | "Highpass", wc}, n]
 *   LeastSquaresFilterKernel[{"Bandpass" | "Bandstop", {w1, w2}}, n]   (the truncated ideal response)
 *   LeastSquaresFilterKernel[{{{a1, b1}, ...}, {g1, ...}(, {wt1, ...})}, n]   (scipy firls, n odd;
 *       a gain may be a pair {start, end} for a linear segment)
 *   EquirippleFilterKernel[{{{a1, b1}, ...}, {g1, ...}(, {wt1, ...})}, n]   (scipy remez:
 *       Parks-McClellan, the Janovetz Remez exchange on a grid of density 16)
 *   WindowedFilterKernel[{"Lowpass", wc} | ..., n(, w)]   (new; scipy firwin, scaled; w any
 *       WindowSequence spec, default scipy's "hamming")
 *   FrequencySamplingFilterKernel[{{f1, ...}, {g1, ...}}, n(, w)]   (new; scipy firwin2)
 *   MinimumPhaseKernel[h, Method -> "Homomorphic" | "Hilbert"]   (new; scipy minimum_phase)
 *       The Hilbert method is ill-conditioned: the bin attaining the minimum
 *       of the zero-phase response becomes log 1e-10, and for a real kernel
 *       the minimum is attained by a symmetric pair of bins, so scipy's answer
 *       depends at the 1e-4 level on which of the two its FFT's roundoff makes
 *       the exact minimum (and on equiripple kernels moves by as much under a
 *       1-ulp change of h). Here the response is symmetrised first, which
 *       makes the answer deterministic; it agrees with scipy to ~1e-4. The
 *       homomorphic method (the default) agrees to rounding.
 */
#include "signal_internal.h"
#include "sig_buf.h"
#include "sig_design.h"
#include "sig_fft.h"
#include "sig_fir.h"
#include "sig_iir.h"

#include <math.h>
#include <stdlib.h>
#include <string.h>

#include "eval.h"
#include "message.h"
#include "options.h"
#include "parse.h"
#include "sym_names.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

typedef enum { B_LOW, B_HIGH, B_BP, B_BS } BType;

static bool head_is(const Expr* e, const char* h) {
    return e && e->type == EXPR_FUNCTION && e->data.function.head->type == EXPR_SYMBOL
        && strcmp(e->data.function.head->data.symbol.name, h) == 0;
}
static bool is_list(const Expr* e) { return head_is(e, SYM_List); }

/* sin(Pi t) for t in Z/2: exact */
static double sinpi_half(double t) {
    double f = floor(t);
    if (t == f) return 0.0;
    return (((int64_t)f) % 2 == 0) ? 1.0 : -1.0;
}

/* the ideal response at offset t */
static double ideal(BType b, double w1, double w2, double t) {
    if (t == 0.0) {
        switch (b) {
            case B_LOW:  return w1 / M_PI;
            case B_HIGH: return 1.0 - w1 / M_PI;
            case B_BP:   return (w2 - w1) / M_PI;
            default:     return 1.0 - (w2 - w1) / M_PI;
        }
    }
    double s = M_PI * t;
    switch (b) {
        case B_LOW:  return sin(w1 * t) / s;
        case B_HIGH: return (sinpi_half(t) - sin(w1 * t)) / s;
        case B_BP:   return (sin(w2 * t) - sin(w1 * t)) / s;
        default:     return (sinpi_half(t) - sin(w2 * t) + sin(w1 * t)) / s;
    }
}

/* ---- windows ---------------------------------------------------------------- */

/* n window values from a window head, a function, or an explicit list;
 * symmetric sampling x_k = k/(n-1) - 1/2. False when not numeric. */
static bool window_values(const Expr* w, int64_t n, double* out) {
    if (is_list(w)) {
        double* v = NULL;
        int64_t m = 0;
        bool ok = sig_vector_real(w, &v, &m) && m == n;
        if (ok) memcpy(out, v, (size_t)n * sizeof(double));
        free(v);
        return ok;
    }
    bool hp;
    if (w->type == EXPR_SYMBOL && sig_window_known(w->data.symbol.name, &hp)) {
        for (int64_t k = 0; k < n; k++) {
            double x = n > 1 ? (double)k / (double)(n - 1) - 0.5 : 0.0;
            if (!sig_window_eval(w->data.symbol.name, false, 0.0, x, &out[k])) return false;
        }
        return true;
    }
    /* any function: wfun[x] evaluated */
    for (int64_t k = 0; k < n; k++) {
        double x = n > 1 ? (double)k / (double)(n - 1) - 0.5 : 0.0;
        Expr* call = expr_new_function(expr_copy((Expr*)w), (Expr*[]){ expr_new_real(x) }, 1);
        Expr* r = eval_and_free(call);
        bool ok = sig_scalar_real(r, &out[k]);
        expr_free(r);
        if (!ok) return false;
    }
    return true;
}

/* WindowSequence[w, n, "Symmetric"] as doubles (any spec it accepts) */
static bool window_sequence(const Expr* w, int64_t n, double* out) {
    Expr* call = expr_new_function(expr_new_symbol("WindowSequence"),
        (Expr*[]){ expr_copy((Expr*)w), expr_new_integer(n), expr_new_string("Symmetric") }, 3);
    Expr* r = eval_and_free(call);
    double* v = NULL;
    int64_t m = 0;
    bool ok = sig_vector_real(r, &v, &m) && m == n;
    if (ok) memcpy(out, v, (size_t)n * sizeof(double));
    free(v);
    expr_free(r);
    return ok;
}

/* ---- the band filters ---------------------------------------------------------- */

static int64_t default_length(BType b, double w1, double w2) {
    double d = (b == B_LOW || b == B_HIGH) ? fmin(w1, M_PI - w1)
                                           : fmin(fmin(w1, M_PI - w2), w2 - w1);
    double r = M_PI / d;
    double m = nearbyint(r);                 /* round half to even, as Round */
    int64_t h = (int64_t)m;
    if ((h % 2) && r >= m) h++;
    if (h < 1) h = 1;
    return 2 * h + 1;
}

typedef enum { P_FIXED, P_REFL, P_PER, P_CONST, P_NONE } PadMode;

/* reflection about the end samples without repeating them: ..., x2, x1, x0, x1, x2, ... */
static int64_t mirror_index(int64_t i, int64_t L) {
    if (L == 1) return 0;
    int64_t p = 2 * L - 2;
    int64_t q = ((i % p) + p) % p;
    return q <= L - 1 ? q : p - q;
}

static Expr* band_filter(Expr* res, BType b, const char* head) {
    const Expr *padopt = NULL, *fsopt = NULL;
    const OptEntry ents[2] = { { "Padding", &padopt, NULL }, { "SampleRate", &fsopt, NULL } };
    size_t argc = res->data.function.arg_count;
    if (!options_extract(res, head, ents, 2, &argc)) return NULL;
    if (argc < 2 || argc > 4) return NULL;
    Expr* const* A = res->data.function.args;
    double w1 = 0.0, w2 = 0.0, fs = 1.0;
    bool band = b == B_BP || b == B_BS;
    if (fsopt && !(fsopt->type == EXPR_SYMBOL && fsopt->data.symbol.name == SYM_Automatic)
        && (!sig_scalar_real(fsopt, &fs) || !(fs > 0.0))) return NULL;
    if (band) {
        if (!is_list(A[1]) || A[1]->data.function.arg_count != 2
            || !sig_scalar_real(A[1]->data.function.args[0], &w1)
            || !sig_scalar_real(A[1]->data.function.args[1], &w2)) return NULL;
        w1 /= fs; w2 /= fs;
        if (!(w1 > 0.0 && w2 > w1 && w2 < M_PI)) {
            mth_message(head, "freq", "The band edges must satisfy 0 < w1 < w2 < Pi (radians per sample).");
            return NULL;
        }
    } else {
        if (!sig_scalar_real(A[1], &w1)) return NULL;
        w1 /= fs;
        if (!(w1 > 0.0)) {
            mth_message(head, "freq", "The cutoff frequency must be positive.");
            return NULL;
        }
    }
    int64_t n = 0;
    if (argc >= 3 && !(A[2]->type == EXPR_SYMBOL && A[2]->data.symbol.name == SYM_Automatic)) {
        if (!sig_scalar_int(A[2], &n) || n < 1) return NULL;
    }
    PadMode pm = P_FIXED;
    double pc = 0.0;
    if (padopt && !(padopt->type == EXPR_SYMBOL && padopt->data.symbol.name == SYM_Automatic)) {
        if (padopt->type == EXPR_SYMBOL && padopt->data.symbol.name == SYM_None) pm = P_NONE;
        else if (padopt->type == EXPR_STRING && strcmp(padopt->data.string, "Fixed") == 0) pm = P_FIXED;
        else if (padopt->type == EXPR_STRING && strcmp(padopt->data.string, "Reflected") == 0) pm = P_REFL;
        else if (padopt->type == EXPR_STRING && strcmp(padopt->data.string, "Periodic") == 0) pm = P_PER;
        else if (sig_scalar_real(padopt, &pc)) pm = P_CONST;
        else {
            mth_message(head, "optx", "Invalid setting for the option Padding.");
            return NULL;
        }
    }
    SigBuf xb;
    if (!sig_buf_ingest(A[0], SIG_ANYRANK | SIG_COMPLEX | SIG_NONEMPTY, &xb)) return NULL;
    bool identity = b == B_LOW && w1 >= M_PI;
    if (!identity && !band && w1 >= M_PI) {
        mth_message(head, "freq", "The cutoff frequency must be below Pi (radians per sample).");
        sig_buf_free(&xb);
        return NULL;
    }
    if (n == 0) {
        n = identity ? 1 : default_length(b, w1, w2);
        if (n > xb.n) n = xb.n;            /* never longer than the data */
    }
    double* h = malloc((size_t)n * sizeof(double));
    double* w = malloc((size_t)n * sizeof(double));
    bool ok = h && w;
    if (ok && argc >= 4) {
        ok = window_values(A[3], n, w);
        if (!ok && sig_is_concrete(A[3]))
            mth_message(head, "win", "The window must be a window function or a list of %lld numbers.", (long long)n);
    } else if (ok) {
        for (int64_t k = 0; ok && k < n; k++) {
            double x = n > 1 ? (double)k / (double)(n - 1) - 0.5 : 0.0;
            ok = sig_window_eval("HammingWindow", false, 0.0, x, &w[k]);
        }
    }
    if (ok) {
        double sum = 0.0;
        for (int64_t k = 0; k < n; k++) {
            double t = (double)k - (double)(n - 1) / 2.0;
            h[k] = identity ? 1.0 : ideal(b, w1, w2, t) * w[k];
            sum += h[k];
        }
        if (b == B_LOW && !identity) {
            if (sum == 0.0) ok = false;
            else for (int64_t k = 0; k < n; k++) h[k] /= sum;
        }
    }
    Expr* r = NULL;
    if (ok) {
        /* separable: the kernel runs along every level of the array */
        size_t wd = xb.cplx ? 2 : 1;
        int rank = xb.rank;
        int64_t dims[SIG_MAX_RANK];
        for (int a = 0; a < rank; a++) dims[a] = xb.dims[a];
        size_t tot = (size_t)xb.total * wd;
        double* cur = malloc((tot ? tot : 1) * sizeof(double));
        if (!cur) ok = false;
        else memcpy(cur, xb.data, tot * sizeof(double));
        for (int a = 0; ok && a < rank; a++) {
            int64_t L = dims[a];
            int64_t nout = pm == P_NONE ? L - n + 1 : L;
            if (nout < 1) { ok = false; break; }
            int64_t inner = 1, outer = 1;
            for (int j = a + 1; j < rank; j++) inner *= dims[j];
            for (int j = 0; j < a; j++) outer *= dims[j];
            size_t row = (size_t)inner * wd;               /* doubles between samples on this axis */
            double* nxt = malloc((size_t)outer * (size_t)nout * row * sizeof(double) + 1);
            int64_t c = n / 2, e = n - 1 - c;              /* an even kernel sits half a sample late */
            int64_t plen = pm == P_NONE ? L : L + c + e;
            double* line = malloc((size_t)plen * sizeof(double));
            ok = nxt && line;
            for (int64_t o = 0; ok && o < outer; o++)
                for (size_t col = 0; ok && col < row; col++) {
                    const double* src = cur + (size_t)o * (size_t)L * row + col;
                    #define X(i) src[(size_t)(i) * row]
                    if (pm == P_NONE) {
                        for (int64_t i = 0; i < L; i++) line[i] = X(i);
                    } else {
                        for (int64_t i = -c; i < L + e; i++) {
                            double v;
                            if (i >= 0 && i < L) v = X(i);
                            else if (pm == P_FIXED) v = X(i < 0 ? 0 : L - 1);
                            else if (pm == P_REFL) v = X(mirror_index(i, L));
                            else if (pm == P_PER) v = X(((i % L) + L) % L);
                            else v = (xb.cplx && (col % 2)) ? 0.0 : pc;
                            line[c + i] = v;
                        }
                    }
                    #undef X
                    ok = sig_fir_valid(h, n, line, plen, 1,
                                       nxt + (size_t)o * (size_t)nout * row + col, (ptrdiff_t)row);
                }
            free(line);
            free(cur);
            cur = nxt;
            dims[a] = nout;
        }
        if (ok) r = sig_emit(xb.like, rank, dims, cur, xb.cplx);
        else free(cur);
    }
    free(h); free(w);
    sig_buf_free(&xb);
    return r;
}

Expr* builtin_lowpass_filter(Expr* res)  { return band_filter(res, B_LOW, "LowpassFilter"); }
Expr* builtin_highpass_filter(Expr* res) { return band_filter(res, B_HIGH, "HighpassFilter"); }
Expr* builtin_bandpass_filter(Expr* res) { return band_filter(res, B_BP, "BandpassFilter"); }
Expr* builtin_bandstop_filter(Expr* res) { return band_filter(res, B_BS, "BandstopFilter"); }

/* ---- band specifications ---------------------------------------------------------- */

/* {"Lowpass" | "Highpass", wc} or {"Bandpass" | "Bandstop", {w1, w2}} */
static bool type_spec(const Expr* s, BType* b, double* w1, double* w2) {
    if (!is_list(s) || s->data.function.arg_count != 2 || s->data.function.args[0]->type != EXPR_STRING)
        return false;
    const char* t = s->data.function.args[0]->data.string;
    const Expr* f = s->data.function.args[1];
    if (strcmp(t, "Lowpass") == 0 || strcmp(t, "Highpass") == 0) {
        *b = t[0] == 'L' ? B_LOW : B_HIGH;
        return sig_scalar_real(f, w1) && *w1 > 0.0 && *w1 < M_PI;
    }
    if (strcmp(t, "Bandpass") == 0 || strcmp(t, "Bandstop") == 0) {
        *b = strcmp(t, "Bandpass") == 0 ? B_BP : B_BS;
        return is_list(f) && f->data.function.arg_count == 2
            && sig_scalar_real(f->data.function.args[0], w1) && sig_scalar_real(f->data.function.args[1], w2)
            && *w1 > 0.0 && *w2 > *w1 && *w2 < M_PI;
    }
    return false;
}

/* {{{a1, b1}, ...}, {g1, ...}(, {wt1, ...})}: bands (radians per sample),
 * gains per band (a number, or a {start, end} pair) and weights */
typedef struct { int nb; double* edge; double* g; double* wt; } MBand;

static void mb_free(MBand* m) { free(m->edge); free(m->g); free(m->wt); }

static bool multiband(const Expr* s, MBand* m) {
    memset(m, 0, sizeof *m);
    if (!is_list(s) || (s->data.function.arg_count != 2 && s->data.function.arg_count != 3)) return false;
    const Expr *bl = s->data.function.args[0], *gl = s->data.function.args[1];
    if (!is_list(bl) || !is_list(gl) || bl->data.function.arg_count == 0
        || gl->data.function.arg_count != bl->data.function.arg_count) return false;
    int nb = (int)bl->data.function.arg_count;
    m->nb = nb;
    m->edge = malloc((size_t)nb * 2 * sizeof(double));
    m->g = malloc((size_t)nb * 2 * sizeof(double));
    m->wt = malloc((size_t)nb * sizeof(double));
    for (int i = 0; i < nb; i++) {
        const Expr* p = bl->data.function.args[i];
        if (!is_list(p) || p->data.function.arg_count != 2
            || !sig_scalar_real(p->data.function.args[0], &m->edge[2*i])
            || !sig_scalar_real(p->data.function.args[1], &m->edge[2*i+1])) { mb_free(m); return false; }
        const Expr* g = gl->data.function.args[i];
        if (is_list(g) && g->data.function.arg_count == 2) {
            if (!sig_scalar_real(g->data.function.args[0], &m->g[2*i])
                || !sig_scalar_real(g->data.function.args[1], &m->g[2*i+1])) { mb_free(m); return false; }
        } else if (sig_scalar_real(g, &m->g[2*i])) {
            m->g[2*i+1] = m->g[2*i];
        } else { mb_free(m); return false; }
        m->wt[i] = 1.0;
    }
    for (int i = 0; i < 2 * nb; i++) {
        if (m->edge[i] < 0.0 || m->edge[i] > M_PI + 1e-12 || (i > 0 && m->edge[i] < m->edge[i-1])) {
            mb_free(m);
            return false;
        }
        if (m->edge[i] > M_PI) m->edge[i] = M_PI;
    }
    if (s->data.function.arg_count == 3) {
        const Expr* wl = s->data.function.args[2];
        if (!is_list(wl) || (int)wl->data.function.arg_count != nb) { mb_free(m); return false; }
        for (int i = 0; i < nb; i++)
            if (!sig_scalar_real(wl->data.function.args[i], &m->wt[i]) || !(m->wt[i] > 0.0)) { mb_free(m); return false; }
    }
    return true;
}

static void msg_spec(const char* head, const Expr* s) {
    if (!sig_is_concrete(s)) return;
    char* t = sig_str(s);
    mth_message(head, "spec", "%s is not a valid filter specification.", t);
    free(t);
}

static Expr* emit_kernel(double* h, int64_t n) { return sig_emit_vec(NULL, n, h, false); }

/* ---- LeastSquaresFilterKernel --------------------------------------------------------- */

static double npsinc(double x) { return x == 0.0 ? 1.0 : sin(M_PI * x) / (M_PI * x); }

/* scipy firls on bands normalised to Nyquist (0..1); n odd */
static bool firls(int64_t n, const MBand* m, double* h) {
    int64_t M = (n - 1) / 2;
    int nb = m->nb;
    double* q = calloc((size_t)n, sizeof(double));
    double* Q = malloc((size_t)(M + 1) * (M + 1) * sizeof(double));
    double* bb = calloc((size_t)(M + 1), sizeof(double));
    if (!q || !Q || !bb) { free(q); free(Q); free(bb); return false; }
    for (int64_t k = 0; k < n; k++)
        for (int i = 0; i < nb; i++) {
            double f0 = m->edge[2*i] / M_PI, f1 = m->edge[2*i+1] / M_PI;
            q[k] += (npsinc(f1 * (double)k) * f1 - npsinc(f0 * (double)k) * f0) * m->wt[i];
        }
    for (int64_t i = 0; i <= M; i++)
        for (int64_t j = 0; j <= M; j++)
            Q[i * (M + 1) + j] = q[i > j ? i - j : j - i] + q[i + j];
    for (int i = 0; i < nb; i++) {
        double f0 = m->edge[2*i] / M_PI, f1 = m->edge[2*i+1] / M_PI;
        double g0 = m->g[2*i], g1 = m->g[2*i+1];
        double sl = (f1 != f0) ? (g1 - g0) / (f1 - f0) : 0.0;
        double ic = g0 - f0 * sl;
        for (int64_t k = 0; k <= M; k++) {
            double bk1 = f1 * (sl * f1 + ic) * npsinc(f1 * (double)k);
            double bk0 = f0 * (sl * f0 + ic) * npsinc(f0 * (double)k);
            if (k == 0) {
                bk1 -= sl * f1 * f1 / 2.0;
                bk0 -= sl * f0 * f0 / 2.0;
            } else {
                double pk = M_PI * (double)k;
                bk1 += sl * cos(pk * f1) / (pk * pk);
                bk0 += sl * cos(pk * f0) / (pk * pk);
            }
            bb[k] += (bk1 - bk0) * m->wt[i];
        }
    }
    /* Q is symmetric positive (semi)definite: Cholesky, else least squares */
    int64_t N = M + 1;
    double* L = malloc((size_t)N * N * sizeof(double));
    double* x = malloc((size_t)N * sizeof(double));
    bool chol = L && x;
    if (chol) {
        memcpy(L, Q, (size_t)N * N * sizeof(double));
        for (int64_t j = 0; chol && j < N; j++) {
            double d = L[j * N + j];
            for (int64_t k = 0; k < j; k++) d -= L[j * N + k] * L[j * N + k];
            if (!(d > 1e-14 * fabs(Q[j * N + j]))) { chol = false; break; }
            d = sqrt(d);
            L[j * N + j] = d;
            for (int64_t i = j + 1; i < N; i++) {
                double s = L[i * N + j];
                for (int64_t k = 0; k < j; k++) s -= L[i * N + k] * L[j * N + k];
                L[i * N + j] = s / d;
            }
        }
        if (chol) {
            for (int64_t i = 0; i < N; i++) {
                double s = bb[i];
                for (int64_t k = 0; k < i; k++) s -= L[i * N + k] * x[k];
                x[i] = s / L[i * N + i];
            }
            for (int64_t i = N - 1; i >= 0; i--) {
                double s = x[i];
                for (int64_t k = i + 1; k < N; k++) s -= L[k * N + i] * x[k];
                x[i] = s / L[i * N + i];
            }
        }
    }
    bool ok = true;
    if (!chol) {
        memcpy(x, bb, (size_t)N * sizeof(double));
        ok = sig_lstsq(N, N, Q, x);
    }
    if (ok) {
        for (int64_t k = 1; k <= M; k++) { h[M - k] = x[k]; h[M + k] = x[k]; }
        h[M] = 2.0 * x[0];
    }
    free(q); free(Q); free(bb); free(L); free(x);
    return ok;
}

Expr* builtin_least_squares_filter_kernel(Expr* res) {
    if (res->data.function.arg_count != 2) return NULL;
    const Expr* s = res->data.function.args[0];
    int64_t n;
    if (!sig_scalar_int(res->data.function.args[1], &n) || n < 1) return NULL;
    BType b;
    double w1 = 0.0, w2 = 0.0;
    double* h = malloc((size_t)n * sizeof(double));
    if (type_spec(s, &b, &w1, &w2)) {
        for (int64_t k = 0; k < n; k++) h[k] = ideal(b, w1, w2, (double)k - (double)(n - 1) / 2.0);
        return emit_kernel(h, n);
    }
    MBand m;
    if (!multiband(s, &m)) { free(h); msg_spec("LeastSquaresFilterKernel", s); return NULL; }
    if (n % 2 == 0) {
        free(h); mb_free(&m);
        mth_message("LeastSquaresFilterKernel", "odd", "A multiband least-squares kernel needs an odd length.");
        return NULL;
    }
    bool ok = firls(n, &m, h);
    mb_free(&m);
    if (!ok) { free(h); return NULL; }
    return emit_kernel(h, n);
}

/* ---- EquirippleFilterKernel: Parks-McClellan (Janovetz remez, as scipy) ---------------- */

#define PI2 (2.0 * M_PI)

static void create_dense_grid(int r, int numtaps, int numband, const double* bands, const double* des,
                              const double* weight, int gridsize, double* Grid, double* D, double* W,
                              int griddensity) {
    double delf = 0.5 / (griddensity * r);
    double grid0 = bands[0];
    (void)numtaps;
    int j = 0;
    for (int band = 0; band < numband; band++) {
        double lowf = band == 0 ? grid0 : bands[2 * band];
        double highf = bands[2 * band + 1];
        int k = (int)((highf - lowf) / delf + 0.5);
        for (int i = 0; i < k && j < gridsize; i++) {
            D[j] = des[band];
            W[j] = weight[band];
            Grid[j] = lowf;
            lowf += delf;
            j++;
        }
        if (j > 0) Grid[j - 1] = highf;
    }
}

static void calc_parms(int r, const int* Ext, const double* Grid, const double* D, const double* W,
                       double* ad, double* x, double* y) {
    for (int i = 0; i <= r; i++) x[i] = cos(PI2 * Grid[Ext[i]]);
    int ld = (r - 1) / 15 + 1;
    for (int i = 0; i <= r; i++) {
        double denom = 1.0, xi = x[i];
        for (int j = 0; j < ld; j++)
            for (int k = j; k <= r; k += ld)
                if (k != i) denom *= 2.0 * (xi - x[k]);
        if (fabs(denom) < 0.00001) denom = 0.00001;
        ad[i] = 1.0 / denom;
    }
    double numer = 0.0, denom = 0.0, sign = 1.0;
    for (int i = 0; i <= r; i++) {
        numer += ad[i] * D[Ext[i]];
        denom += sign * ad[i] / W[Ext[i]];
        sign = -sign;
    }
    double delta = numer / denom;
    sign = 1.0;
    for (int i = 0; i <= r; i++) {
        y[i] = D[Ext[i]] - sign * delta / W[Ext[i]];
        sign = -sign;
    }
}

static double compute_a(double freq, int r, const double* ad, const double* x, const double* y) {
    double denom = 0.0, numer = 0.0, xc = cos(PI2 * freq);
    for (int i = 0; i <= r; i++) {
        double c = xc - x[i];
        if (fabs(c) < 1.0e-7) { numer = y[i]; denom = 1.0; break; }
        c = ad[i] / c;
        denom += c;
        numer += c * y[i];
    }
    return numer / denom;
}

static int search(int r, int* Ext, int gridsize, const double* E) {
    int* found = malloc((size_t)(2 * r + 2) * sizeof(int));
    if (!found) return -1;
    int k = 0;
    if (((E[0] > 0.0) && (E[0] > E[1])) || ((E[0] < 0.0) && (E[0] < E[1]))) found[k++] = 0;
    for (int i = 1; i < gridsize - 1; i++) {
        if (((E[i] >= E[i-1]) && (E[i] > E[i+1]) && (E[i] > 0.0)) ||
            ((E[i] <= E[i-1]) && (E[i] < E[i+1]) && (E[i] < 0.0))) {
            if (k >= 2 * r) { free(found); return -3; }
            found[k++] = i;
        }
    }
    int j = gridsize - 1;
    if (((E[j] > 0.0) && (E[j] > E[j-1])) || ((E[j] < 0.0) && (E[j] < E[j-1]))) {
        if (k >= 2 * r) { free(found); return -3; }
        found[k++] = j;
    }
    if (k < r + 1) { free(found); return -2; }
    int extra = k - (r + 1);
    while (extra > 0) {
        int up = E[found[0]] > 0.0;
        int l = 0, alt = 1;
        for (j = 1; j < k; j++) {
            if (fabs(E[found[j]]) < fabs(E[found[l]])) l = j;
            if (up && E[found[j]] < 0.0) up = 0;
            else if (!up && E[found[j]] > 0.0) up = 1;
            else { alt = 0; break; }
        }
        if (alt && extra == 1) {
            if (fabs(E[found[k-1]]) < fabs(E[found[0]])) l = k - 1;
            else l = 0;
        }
        for (j = l; j < k - 1; j++) found[j] = found[j + 1];
        k--;
        extra--;
    }
    for (int i = 0; i <= r; i++) Ext[i] = found[i];
    free(found);
    return 0;
}

static void freq_sample(int N, const double* A, double* h) {
    double M = (N - 1.0) / 2.0;
    for (int n = 0; n < N; n++) {
        double val = A[0], x = PI2 * (n - M) / N;
        int top = (N % 2) ? (int)M : N / 2 - 1;
        for (int k = 1; k <= top; k++) val += 2.0 * A[k] * cos(x * k);
        h[n] = val / N;
    }
}

static int remez(double* h, int numtaps, int numband, const double* bands, const double* des,
                 const double* weight, int griddensity, int maxiter) {
    int r = numtaps / 2;
    if (numtaps % 2) r++;
    int gridsize = 0;
    for (int i = 0; i < numband; i++)
        gridsize += (int)(2 * r * griddensity * (bands[2*i+1] - bands[2*i]) + 0.5);
    if (gridsize < r + 2) return -2;
    double* Grid = calloc((size_t)gridsize, sizeof(double));
    double* D = calloc((size_t)gridsize, sizeof(double));
    double* W = calloc((size_t)gridsize, sizeof(double));
    double* E = calloc((size_t)gridsize, sizeof(double));
    int* Ext = calloc((size_t)r + 1, sizeof(int));
    double* taps = calloc((size_t)r + 1, sizeof(double));
    double* x = calloc((size_t)r + 1, sizeof(double));
    double* y = calloc((size_t)r + 1, sizeof(double));
    double* ad = calloc((size_t)r + 1, sizeof(double));
    int rc = 0;
    if (!Grid || !D || !W || !E || !Ext || !taps || !x || !y || !ad) { rc = -1; goto done; }
    create_dense_grid(r, numtaps, numband, bands, des, weight, gridsize, Grid, D, W, griddensity);
    for (int i = 0; i <= r; i++) Ext[i] = i * (gridsize - 1) / r;
    Ext[r] = gridsize - 1;
    if (numtaps % 2 == 0)
        for (int i = 0; i < gridsize; i++) {
            double c = cos(M_PI * Grid[i]);
            D[i] /= c;
            W[i] *= c;
        }
    int iter;
    for (iter = 0; iter < maxiter; iter++) {
        calc_parms(r, Ext, Grid, D, W, ad, x, y);
        for (int i = 0; i < gridsize; i++) E[i] = W[i] * (D[i] - compute_a(Grid[i], r, ad, x, y));
        rc = search(r, Ext, gridsize, E);
        if (rc < 0) goto done;
        double mn = INFINITY, mx = 0.0;
        for (int i = 0; i <= r; i++) {
            double cur = fabs(E[Ext[i]]);
            if (cur < mn) mn = cur;
            if (cur > mx) mx = cur;
        }
        if (mx > 0.0 && (mx - mn) / mx < 0.0001) break;
    }
    if (iter == maxiter) { rc = -4; goto done; }
    calc_parms(r, Ext, Grid, D, W, ad, x, y);
    for (int i = 0; i <= numtaps / 2; i++) {
        double c = (numtaps % 2) ? 1.0 : cos(M_PI * (double)i / numtaps);
        taps[i] = compute_a((double)i / numtaps, r, ad, x, y) * c;
    }
    freq_sample(numtaps, taps, h);
done:
    free(Grid); free(D); free(W); free(E); free(Ext); free(taps); free(x); free(y); free(ad);
    return rc;
}

Expr* builtin_equiripple_filter_kernel(Expr* res) {
    if (res->data.function.arg_count != 2) return NULL;
    const Expr* s = res->data.function.args[0];
    int64_t n;
    if (!sig_scalar_int(res->data.function.args[1], &n) || n < 3 || n > 100000) return NULL;
    MBand m;
    BType b;
    double w1, w2;
    if (type_spec(s, &b, &w1, &w2) || !multiband(s, &m)) { msg_spec("EquirippleFilterKernel", s); return NULL; }
    double* bands = malloc((size_t)m.nb * 2 * sizeof(double));
    double* des = malloc((size_t)m.nb * sizeof(double));
    bool ok = true;
    for (int i = 0; i < m.nb; i++) {
        bands[2*i] = m.edge[2*i] / PI2;
        bands[2*i+1] = m.edge[2*i+1] / PI2;
        des[i] = m.g[2*i];
        if (m.g[2*i] != m.g[2*i+1]) ok = false;
    }
    double* h = malloc((size_t)n * sizeof(double));
    int rc = ok ? remez(h, (int)n, m.nb, bands, des, m.wt, 16, 25) : -5;
    free(bands); free(des); mb_free(&m);
    if (rc != 0) {
        free(h);
        if (rc == -5) msg_spec("EquirippleFilterKernel", s);
        else mth_message("EquirippleFilterKernel", "conv",
                         "The Remez exchange did not converge; try a different length or band edges.");
        return NULL;
    }
    return emit_kernel(h, n);
}

/* ---- WindowedFilterKernel (firwin) ----------------------------------------------------- */

Expr* builtin_windowed_filter_kernel(Expr* res) {
    size_t argc = res->data.function.arg_count;
    if (argc < 2 || argc > 3) return NULL;
    const Expr* s = res->data.function.args[0];
    int64_t n;
    if (!sig_scalar_int(res->data.function.args[1], &n) || n < 1) return NULL;
    BType b;
    double w1 = 0.0, w2 = 0.0;
    if (!type_spec(s, &b, &w1, &w2)) { msg_spec("WindowedFilterKernel", s); return NULL; }
    if ((b == B_HIGH || b == B_BS) && n % 2 == 0) {
        mth_message("WindowedFilterKernel", "odd",
                    "A highpass or bandstop kernel needs an odd length (a zero at Nyquist otherwise).");
        return NULL;
    }
    double* win = malloc((size_t)n * sizeof(double));
    Expr* wspec = argc == 3 ? expr_copy(res->data.function.args[2]) : expr_new_string("Hamming");
    bool ok = window_sequence(wspec, n, win);
    expr_free(wspec);
    if (!ok) { free(win); return NULL; }
    double bands[4];
    int nbands;
    switch (b) {
        case B_LOW:  bands[0] = 0.0; bands[1] = w1 / M_PI; nbands = 1; break;
        case B_HIGH: bands[0] = w1 / M_PI; bands[1] = 1.0; nbands = 1; break;
        case B_BP:   bands[0] = w1 / M_PI; bands[1] = w2 / M_PI; nbands = 1; break;
        default:     bands[0] = 0.0; bands[1] = w1 / M_PI; bands[2] = w2 / M_PI; bands[3] = 1.0; nbands = 2; break;
    }
    double* h = malloc((size_t)n * sizeof(double));
    sig_firwin_core(n, bands, nbands, win, true, h);
    free(win);
    return emit_kernel(h, n);
}

/* ---- FrequencySamplingFilterKernel (firwin2) --------------------------------------------- */

Expr* builtin_frequency_sampling_filter_kernel(Expr* res) {
    size_t argc = res->data.function.arg_count;
    if (argc < 2 || argc > 3) return NULL;
    const Expr* s = res->data.function.args[0];
    int64_t n;
    if (!sig_scalar_int(res->data.function.args[1], &n) || n < 3) return NULL;
    Expr* owned = NULL;
    const Expr* sv = sig_list_view(s, &owned);
    double *f = NULL, *g = NULL;
    int64_t nf = 0, ng = 0;
    bool ok = is_list(sv) && sv->data.function.arg_count == 2
        && sig_vector_real(sv->data.function.args[0], &f, &nf)
        && sig_vector_real(sv->data.function.args[1], &g, &ng) && nf == ng && nf >= 2;
    expr_free(owned);
    if (ok) {
        for (int64_t i = 0; i < nf; i++) f[i] /= M_PI;          /* to Nyquist units */
        ok = f[0] == 0.0 && fabs(f[nf - 1] - 1.0) < 1e-12;
        if (ok) f[nf - 1] = 1.0;
        for (int64_t i = 1; ok && i < nf; i++) if (f[i] < f[i - 1]) ok = false;
        /* scipy: 0 and the Nyquist frequency may not be repeated */
        if (ok && nf >= 2 && (f[1] == 0.0 || f[nf - 2] == 1.0)) ok = false;
        if (ok && n % 2 == 0 && g[nf - 1] != 0.0) {
            mth_message("FrequencySamplingFilterKernel", "nyq",
                        "An even-length kernel must have gain 0 at Pi.");
            free(f); free(g);
            return NULL;
        }
    }
    if (!ok) { free(f); free(g); msg_spec("FrequencySamplingFilterKernel", s); return NULL; }
    /* repeated frequencies are nudged apart by eps, as scipy */
    for (int64_t k = 0; k + 1 < nf; k++)
        if (f[k] == f[k + 1]) { f[k] -= 2.220446049250313e-16; f[k + 1] += 2.220446049250313e-16; }
    int64_t nfreqs = 1 + ((int64_t)1 << (int64_t)ceil(log2((double)n)));
    int64_t L = 2 * (nfreqs - 1);
    double* fx = sig_fft_alloc((size_t)nfreqs * 2);
    double* out = malloc((size_t)L * sizeof(double));
    for (int64_t i = 0; i < nfreqs; i++) {
        double x = (double)i / (double)(nfreqs - 1);
        /* np.interp */
        double v;
        if (x <= f[0]) v = g[0];
        else if (x >= f[nf - 1]) v = g[nf - 1];
        else {
            int64_t j = 1;
            while (j < nf && f[j] < x) j++;
            if (f[j] == x) v = g[j];
            else v = g[j-1] + (g[j] - g[j-1]) * (x - f[j-1]) / (f[j] - f[j-1]);
        }
        double ph = -((double)(n - 1) / 2.0) * M_PI * x;
        fx[2*i] = v * cos(ph);
        fx[2*i+1] = v * sin(ph);
    }
    sig_fft_c2r(fx, out, L);
    double* win = malloc((size_t)n * sizeof(double));
    Expr* wspec = argc == 3 ? expr_copy(res->data.function.args[2]) : expr_new_string("Hamming");
    bool wok = true;
    if (wspec->type == EXPR_SYMBOL && wspec->data.symbol.name == SYM_None) {
        for (int64_t k = 0; k < n; k++) win[k] = 1.0;
    } else {
        wok = window_sequence(wspec, n, win);
    }
    expr_free(wspec);
    double* h = malloc((size_t)n * sizeof(double));
    for (int64_t k = 0; k < n; k++) h[k] = out[k] / (double)L * win[k];
    sig_fft_free(fx); free(out); free(win); free(f); free(g);
    if (!wok) { free(h); return NULL; }
    return emit_kernel(h, n);
}

/* ---- MinimumPhaseKernel (minimum_phase) ------------------------------------------------- */

/* complex FFT helpers on interleaved buffers */
static void fft_c(double* b, int64_t n, int sign) { sig_fft_c2c(b, n, sign); }

Expr* builtin_minimum_phase_kernel(Expr* res) {
    const Expr* meth = NULL;
    const OptEntry ents[1] = { { "Method", &meth, NULL } };
    size_t argc = res->data.function.arg_count;
    if (!options_extract(res, "MinimumPhaseKernel", ents, 1, &argc)) return NULL;
    if (argc != 1) return NULL;
    bool hilbert = false;
    if (meth && !(meth->type == EXPR_SYMBOL && meth->data.symbol.name == SYM_Automatic)) {
        if (meth->type == EXPR_STRING && strcmp(meth->data.string, "Hilbert") == 0) hilbert = true;
        else if (!(meth->type == EXPR_STRING && strcmp(meth->data.string, "Homomorphic") == 0)) {
            mth_message("MinimumPhaseKernel", "optx", "Invalid setting for the option Method.");
            return NULL;
        }
    }
    SigBuf hb;
    if (!sig_buf_ingest(res->data.function.args[0], SIG_RANK1 | SIG_NONEMPTY, &hb)) return NULL;
    const Expr* like = res->data.function.args[0];     /* an NDArray answers in kind */
    int64_t nh = hb.n;
    if (nh < 3) { sig_buf_free(&hb); return NULL; }
    int64_t nfft = (int64_t)1 << (int64_t)ceil(log2(2.0 * (double)(nh - 1) / 0.01));
    int64_t nhalf = nh / 2;
    double* B = sig_fft_alloc((size_t)nfft * 2);
    double* T = sig_fft_alloc((size_t)nfft * 2);
    memset(B, 0, (size_t)nfft * 2 * sizeof(double));
    for (int64_t k = 0; k < nh; k++) B[2*k] = hb.data[k];
    sig_buf_free(&hb);
    fft_c(B, nfft, -1);
    double* hm = malloc((size_t)nfft * sizeof(double));
    if (hilbert) {
        /* H = Re(FFT(h) e^(I w)), w = k 2 Pi nhalf / nfft */
        double* H = malloc((size_t)nfft * sizeof(double));
        double mx = -INFINITY, mn = INFINITY;
        for (int64_t k = 0; k < nfft; k++) {
            double w = (double)k * (2.0 * M_PI / (double)nfft * (double)nhalf);
            H[k] = B[2*k] * cos(w) - B[2*k+1] * sin(w);
        }
        /* H[k] = H[nfft - k] for a real kernel; symmetrise, so the bins of a
         * pair that attains the minimum are treated alike whatever the FFT's
         * roundoff (scipy's answer depends on which of the two is exactly the
         * minimum, at the 1e-4 level) */
        for (int64_t k = 1; k < nfft - k; k++) {
            double a = 0.5 * (H[k] + H[nfft - k]);
            H[k] = H[nfft - k] = a;
        }
        for (int64_t k = 0; k < nfft; k++) {
            if (H[k] > mx) mx = H[k];
            if (H[k] < mn) mn = H[k];
        }
        double dp = mx - 1.0, ds = 0.0 - mn;
        double S = 4.0 / pow(sqrt(1.0 + dp + ds) + sqrt(1.0 - dp + ds), 2.0);
        for (int64_t k = 0; k < nfft; k++) H[k] = sqrt((H[k] + ds) * S) + 1e-10;
        /* _dhtm: ifft(mag exp(fft(sig ifft(log mag)))) */
        for (int64_t k = 0; k < nfft; k++) { T[2*k] = log(H[k]); T[2*k+1] = 0.0; }
        fft_c(T, nfft, +1);
        int64_t mid = nfft / 2;
        for (int64_t k = 0; k < nfft; k++) {
            double sg = (k >= 1 && k < mid) ? 1.0 : (k > mid ? -1.0 : 0.0);
            T[2*k] *= sg / (double)nfft; T[2*k+1] *= sg / (double)nfft;
        }
        fft_c(T, nfft, -1);
        for (int64_t k = 0; k < nfft; k++) {
            double e = exp(T[2*k]);
            double re = e * cos(T[2*k+1]) * H[k], im = e * sin(T[2*k+1]) * H[k];
            T[2*k] = re; T[2*k+1] = im;
        }
        fft_c(T, nfft, +1);
        for (int64_t k = 0; k < nfft; k++) hm[k] = T[2*k] / (double)nfft;
        free(H);
    } else {
        double mpos = INFINITY;
        for (int64_t k = 0; k < nfft; k++) {
            double a = hypot(B[2*k], B[2*k+1]);
            T[2*k] = a; T[2*k+1] = 0.0;
            if (a > 0.0 && a < mpos) mpos = a;
        }
        for (int64_t k = 0; k < nfft; k++) T[2*k] = 0.5 * log(T[2*k] + 1e-7 * mpos);
        fft_c(T, nfft, +1);
        int64_t stop = nfft / 2;
        for (int64_t k = 0; k < nfft; k++) {
            double wv = k == 0 ? 1.0 : (k < stop ? 2.0 : ((nfft % 2 && k == stop) ? 1.0 : 0.0));
            T[2*k] = T[2*k] / (double)nfft * wv;     /* real part only */
            T[2*k+1] = 0.0;
        }
        fft_c(T, nfft, -1);
        for (int64_t k = 0; k < nfft; k++) {
            double e = exp(T[2*k]);
            double re = e * cos(T[2*k+1]), im = e * sin(T[2*k+1]);
            T[2*k] = re; T[2*k+1] = im;
        }
        fft_c(T, nfft, +1);
        for (int64_t k = 0; k < nfft; k++) hm[k] = T[2*k] / (double)nfft;
    }
    sig_fft_free(B); sig_fft_free(T);
    int64_t nout = nhalf + nh % 2;
    double* h = malloc((size_t)nout * sizeof(double));
    memcpy(h, hm, (size_t)nout * sizeof(double));
    free(hm);
    return sig_emit_vec(like, nout, h, false);      /* the input's presentation */
}
