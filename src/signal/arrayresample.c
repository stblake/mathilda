/* arrayresample.c — ArrayResample[array, dspec] (WL): resample an array to new
 * dimensions by interpolation, separably along each level.
 *
 *   dspec    n | Scaled[s] (n = Round[(N - 1) s] + 1) | a list, one per level
 *   Resampling -> "Linear" (default) | "Nearest" | "Quadratic" | "Cubic"
 *   Padding    -> "Fixed" (default) | c | "Reflected" | "Periodic" | "Reversed"
 *
 * The samples are corner-aligned: output k of n sits at input coordinate
 * k (N - 1)/(n - 1), so the first and last samples are kept. "Nearest"
 * averages the two neighbours at an exact tie (WL). "Quadratic" and "Cubic"
 * are INTERPOLATING B-splines (degree 2 and 3) of the signal extended without
 * end by Padding -- WL's definition: ArrayResample[{1., 2., 3., 4.}, 7,
 * Resampling -> "Cubic"] is 1.42644... at 0.5 under "Fixed", 1.5558 with
 * Padding -> 0. The infinite extension is truncated at 40 samples a side;
 * the spline's influence decays as (2 - Sqrt[3])^k, below 1e-22 there.
 *
 * Machine precision (exact data is numericalised -- WL keeps "Linear" on exact
 * data exact). Antialiasing -> False and DataRange -> Automatic only.
 */
#include "signal_internal.h"
#include "sig_buf.h"

#include <math.h>
#include <stdlib.h>
#include <string.h>

#include "message.h"
#include "options.h"
#include "sym_names.h"

#define AR_EXT 40

typedef enum { AR_LINEAR, AR_NEAREST, AR_QUAD, AR_CUBIC } ARMethod;

static bool is_list(const Expr* e) {
    return e && e->type == EXPR_FUNCTION
        && e->data.function.head->type == EXPR_SYMBOL
        && e->data.function.head->data.symbol.name == SYM_List;
}

/* One level's target length from n or Scaled[s]; false when invalid. */
static bool parse_len(const Expr* e, int64_t N, int64_t* out) {
    if (e->type == EXPR_INTEGER) { *out = e->data.integer; return *out >= 2; }
    if (e->type == EXPR_FUNCTION && e->data.function.head->type == EXPR_SYMBOL
        && strcmp(e->data.function.head->data.symbol.name, "Scaled") == 0
        && e->data.function.arg_count == 1) {
        double s;
        if (!sig_scalar_real(e->data.function.args[0], &s) || !(s > 0.0)) return false;
        *out = (int64_t)llround((double)(N - 1) * s) + 1;
        return *out >= 2;
    }
    return false;
}

static double bspline(int deg, double t) {
    t = fabs(t);
    if (deg == 3) {
        if (t < 1.0) return 2.0 / 3.0 - t * t + 0.5 * t * t * t;
        if (t < 2.0) { double u = 2.0 - t; return u * u * u / 6.0; }
        return 0.0;
    }
    if (t < 0.5) return 0.75 - t * t;
    if (t < 1.5) { double u = t - 1.5; return 0.5 * u * u; }
    return 0.0;
}

/* B-spline interpolation coefficients of s[0..K) in place (Unser's recursive
 * filter, mirror boundaries; the ends lie AR_EXT samples beyond the data, so
 * the boundary choice does not reach it). */
static void bspline_coeffs(double* c, int64_t K, int deg) {
    double z = (deg == 3) ? sqrt(3.0) - 2.0 : sqrt(8.0) - 3.0;
    double lambda = (deg == 3) ? 6.0 : 8.0;
    for (int64_t k = 0; k < K; k++) c[k] *= lambda;
    /* causal: c+[0] from the mirror-extended sum, truncated */
    double s = c[0], zk = z;
    for (int64_t k = 1; k < K && fabs(zk) > 1e-30; k++, zk *= z) s += zk * c[k];
    c[0] = s;
    for (int64_t k = 1; k < K; k++) c[k] += z * c[k - 1];
    c[K - 1] = (z / (z * z - 1.0)) * (c[K - 1] + z * c[K - 2]);
    for (int64_t k = K - 2; k >= 0; k--) c[k] = z * (c[k + 1] - c[k]);
}

/* Resample one line of N values (strided) to n values. */
static void resample_line(const double* x, int64_t N, ptrdiff_t sx, double* y, int64_t n,
                          ptrdiff_t sy, ARMethod m, const SigPad* pad, double* work) {
    double step = (double)(N - 1) / (double)(n - 1);
    if (m == AR_LINEAR || m == AR_NEAREST) {
        for (int64_t k = 0; k < n; k++) {
            double t = (k == n - 1) ? (double)(N - 1) : (double)k * step;
            int64_t i = (int64_t)floor(t);
            if (i >= N - 1) i = N - 2;
            if (i < 0) i = 0;
            double f = t - (double)i;
            double a = x[i * sx], b = x[(i + 1) * sx];
            if (m == AR_LINEAR) y[k * sy] = a + (b - a) * f;
            else y[k * sy] = (f < 0.5) ? a : (f > 0.5) ? b : 0.5 * (a + b);
        }
        return;
    }
    int deg = (m == AR_CUBIC) ? 3 : 2;
    int64_t K = N + 2 * AR_EXT;
    double* c = work;
    for (int64_t j = 0; j < K; j++) {
        int64_t i = j - AR_EXT;
        double v;
        if (i >= 0 && i < N) v = x[i * sx];
        else if (pad->mode == SIG_PAD_CONST) v = pad->cr;
        else {
            int64_t kk = i < 0 ? -i : i - (N - 1), ii;
            if (i < 0) ii = sig_pad_index(pad->mode, kk, N);
            else {
                switch (pad->mode) {
                    case SIG_PAD_FIXED:    ii = N - 1; break;
                    case SIG_PAD_PERIODIC: ii = ((i % N) + N) % N; break;
                    default:               ii = N - 1 - sig_pad_index(pad->mode, kk, N); break;
                }
            }
            v = x[ii * sx];
        }
        c[j] = v;
    }
    bspline_coeffs(c, K, deg);
    for (int64_t k = 0; k < n; k++) {
        double t = ((k == n - 1) ? (double)(N - 1) : (double)k * step) + (double)AR_EXT;
        int64_t lo = (deg == 3) ? (int64_t)floor(t) - 1 : (int64_t)floor(t + 0.5) - 1;
        double v = 0.0;
        for (int64_t j = lo; j <= lo + deg; j++)
            if (j >= 0 && j < K) v += c[j] * bspline(deg, t - (double)j);
        y[k * sy] = v;
    }
}

Expr* builtin_array_resample(Expr* res) {
    const Expr *ropt = NULL, *popt = NULL, *aopt = NULL, *dopt = NULL;
    const OptEntry ents[4] = { { "Resampling", &ropt, NULL }, { "Padding", &popt, NULL },
                               { "Antialiasing", &aopt, NULL }, { "DataRange", &dopt, NULL } };
    size_t argc = res->data.function.arg_count;
    if (!options_extract(res, "ArrayResample", ents, 4, &argc)) return NULL;
    if (argc != 2) return NULL;
    Expr* const* A = res->data.function.args;
    ARMethod meth = AR_LINEAR;
    if (ropt && !(ropt->type == EXPR_SYMBOL && ropt->data.symbol.name == SYM_Automatic)) {
        const char* s = (ropt->type == EXPR_STRING) ? ropt->data.string
                      : (ropt->type == EXPR_SYMBOL) ? ropt->data.symbol.name : NULL;
        if (s && strcmp(s, "Linear") == 0) meth = AR_LINEAR;
        else if (s && strcmp(s, "Nearest") == 0) meth = AR_NEAREST;
        else if (s && strcmp(s, "Quadratic") == 0) meth = AR_QUAD;
        else if (s && strcmp(s, "Cubic") == 0) meth = AR_CUBIC;
        else {
            char* t = sig_str(ropt);
            mth_message("ArrayResample", "meth",
                        "Resampling -> %s is not \"Linear\", \"Nearest\", \"Quadratic\" or \"Cubic\".", t);
            free(t);
            return NULL;
        }
    }
    SigPad pad;
    memset(&pad, 0, sizeof pad);
    pad.mode = SIG_PAD_FIXED;
    if (popt && !(popt->type == EXPR_SYMBOL && popt->data.symbol.name == SYM_Automatic)) {
        if (popt->type == EXPR_SYMBOL && strcmp(popt->data.symbol.name, "Fixed") == 0) pad.mode = SIG_PAD_FIXED;
        else if (!sig_pad_parse(popt, &pad) || pad.mode == SIG_PAD_NONE || pad.ci != 0.0) {
            mth_message("ArrayResample", "optx", "Invalid setting for the option Padding.");
            return NULL;
        }
    }
    if (aopt && !(aopt->type == EXPR_SYMBOL && aopt->data.symbol.name == SYM_False)) {
        mth_message("ArrayResample", "aa", "Antialiasing -> True is not implemented.");
        return NULL;
    }
    if (dopt && !(dopt->type == EXPR_SYMBOL && dopt->data.symbol.name == SYM_Automatic)) {
        mth_message("ArrayResample", "optx", "Invalid setting for the option DataRange.");
        return NULL;
    }
    SigBuf xb;
    if (!sig_buf_ingest(A[0], SIG_ANYRANK | SIG_COMPLEX | SIG_NONEMPTY, &xb)) return NULL;
    int rank = xb.rank;
    int64_t odims[SIG_MAX_RANK];
    bool ok = true;
    if (is_list(A[1])) {
        if ((int)A[1]->data.function.arg_count != rank) ok = false;
        for (int i = 0; ok && i < rank; i++) ok = parse_len(A[1]->data.function.args[i], xb.dims[i], &odims[i]);
    } else {
        ok = rank == 1 && parse_len(A[1], xb.dims[0], &odims[0]);
    }
    for (int i = 0; ok && i < rank; i++) if (xb.dims[i] < 2) ok = false;
    if (!ok) {
        if (sig_is_concrete(A[1])) {
            char* t = sig_str(A[1]);
            mth_message("ArrayResample", "dims",
                        "%s is not a valid dimension specification (every input and output "
                        "length must be at least 2).", t);
            free(t);
        }
        sig_buf_free(&xb);
        return NULL;
    }
    /* One level at a time, real and imaginary parts as separate lines. */
    size_t w = xb.cplx ? 2 : 1;
    int64_t cur_dims[SIG_MAX_RANK];
    for (int i = 0; i < rank; i++) cur_dims[i] = xb.dims[i];
    size_t tot = (size_t)xb.total;
    double* cur = malloc(tot * w * sizeof(double));
    memcpy(cur, xb.data, tot * w * sizeof(double));
    int64_t maxd = 0;
    for (int i = 0; i < rank; i++) if (xb.dims[i] > maxd) maxd = xb.dims[i];
    double* work = malloc((size_t)(maxd + 2 * AR_EXT + 4) * sizeof(double));
    for (int ax = 0; ax < rank; ax++) {
        int64_t N = cur_dims[ax], n = odims[ax];
        int64_t inner = 1, outer = 1;
        for (int i = ax + 1; i < rank; i++) inner *= cur_dims[i];
        for (int i = 0; i < ax; i++) outer *= cur_dims[i];
        double* nxt = malloc((size_t)(outer * n * inner) * w * sizeof(double));
        for (int64_t o = 0; o < outer; o++)
            for (int64_t in = 0; in < inner; in++)
                for (size_t t = 0; t < w; t++)
                    resample_line(cur + w * (size_t)(o * N * inner + in) + t, N, (ptrdiff_t)(inner * w),
                                  nxt + w * (size_t)(o * n * inner + in) + t, n, (ptrdiff_t)(inner * w),
                                  meth, &pad, work);
        free(cur);
        cur = nxt;
        cur_dims[ax] = n;
    }
    free(work);
    Expr* r = sig_emit(xb.like, rank, cur_dims, cur, xb.cplx);
    sig_buf_free(&xb);
    return r;
}
