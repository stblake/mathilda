/* waveforms.c — periodic and swept test signals.
 *
 *   SquareWave[x]            +1 on [0, 1/2), -1 on [1/2, 1), period 1 (WL; an
 *                            exact Integer even for a machine x)
 *   SquareWave[{y1, y2}, x]  y2 on the first half period, y1 on the second
 *   SawtoothWave[x]          FractionalPart from 0 up to 1, period 1 (WL)
 *   SawtoothWave[{min, max}, x]   min + (max - min) SawtoothWave[x]
 *   TriangleWave[x]          0, 1, 0, -1 at x = 0, 1/4, 1/2, 3/4 (WL)
 *   TriangleWave[{min, max}, x]   centred on (min + max)/2 with half-range (max - min)/2
 *
 *   ChirpSignal[t, {f0, t1, f1}(, method)]   cos of the swept phase (scipy and
 *       MATLAB chirp): method "Linear" (default), "Quadratic", "Logarithmic",
 *       "Hyperbolic"; Phase -> phi (radians), VertexZero -> True
 *   GaussianPulse[t, fc, bw(, part)]  the Gaussian-modulated sinusoid of
 *       scipy.signal.gausspulse / MATLAB gauspuls: envelope exp(-a t^2) with
 *       a set so the spectrum is down "ReferenceLevel" dB (default -6) at the
 *       fractional bandwidth bw around fc; part "InPhase" (default),
 *       "Quadrature" or "Envelope".
 *
 * All are element-wise in x (t). A machine argument runs a C helper, which is
 * also the packed/NDArray kernel of the one-argument forms; exact arguments
 * of the WL waves give exact answers. Symbolic and complex arguments stay
 * unevaluated.
 */
#include "signal_internal.h"
#include "sig_buf.h"

#include <math.h>
#include <stdlib.h>
#include <string.h>

#include "attr.h"
#include "eval.h"
#include "message.h"
#include "ndarray.h"
#include "options.h"
#include "parse.h"
#include "symtab.h"
#include "sym_names.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

static bool is_list(const Expr* e) {
    return e && e->type == EXPR_FUNCTION
        && e->data.function.head->type == EXPR_SYMBOL
        && e->data.function.head->data.symbol.name == SYM_List;
}

/* ---- machine helpers ------------------------------------------------------ */

static double frac1(double x) { return x - floor(x); }
static double sq_r(double x) { return frac1(x) < 0.5 ? 1.0 : -1.0; }
static double saw_r(double x) { return frac1(x); }
static double tri_r(double x) {
    double t = frac1(x);
    if (t <= 0.25) return 4.0 * t;
    if (t <= 0.75) return 2.0 - 4.0 * t;
    return 4.0 * t - 4.0;
}

/* kernels: SquareWave narrows to an exact integer (like Sign / UnitStep);
 * Sawtooth and Triangle keep the real dtype. Complex input declines. */
static bool k_sq_toint(double x, int64_t* o) { if (!isfinite(x)) return false; *o = (int64_t)sq_r(x); return true; }
static bool k_sq_toint_i(int64_t x, int64_t* o) { (void)x; *o = 1; return true; }
static bool k_saw_r(double x, double* o) { *o = saw_r(x); return isfinite(*o); }
static bool k_saw_c(double xr, double xi, double* o, double* oi) {
    if (xi != 0.0) return false;
    *oi = 0.0;
    return k_saw_r(xr, o);
}
static bool k_tri_r(double x, double* o) { *o = tri_r(x); return isfinite(*o); }
static bool k_tri_c(double xr, double xi, double* o, double* oi) {
    if (xi != 0.0) return false;
    *oi = 0.0;
    return k_tri_r(xr, o);
}

static const NDUnaryKernel WK_SQ  = { .to_int_r = k_sq_toint, .to_int_i = k_sq_toint_i, .to_int = true };
static const NDUnaryKernel WK_SAW = { .cplx = k_saw_c, .real = k_saw_r, .real_closed = true };
static const NDUnaryKernel WK_TRI = { .cplx = k_tri_c, .real = k_tri_r, .real_closed = true };

typedef enum { WV_SQ, WV_SAW, WV_TRI } WaveKind;

/* The exact form of one wave at an exact x (FractionalPart-based). */
static Expr* wave_exact(WaveKind k, const Expr* x) {
    const char* body = (k == WV_SQ)
        ? "Function[x, If[x - Floor[x] < 1/2, 1, -1]]"
        : (k == WV_SAW) ? "Function[x, x - Floor[x]]"
        : "Function[x, With[{t = x - Floor[x]}, If[t <= 1/4, 4 t, If[t <= 3/4, 2 - 4 t, 4 t - 4]]]]";
    Expr* f = parse_expression(body);
    return eval_and_free(expr_new_function(f, (Expr*[]){ expr_copy((Expr*)x) }, 1));
}

static bool is_exact_real(const Expr* e) {
    if (e->type == EXPR_INTEGER || e->type == EXPR_BIGINT) return true;
    return e->type == EXPR_FUNCTION && e->data.function.head->type == EXPR_SYMBOL
        && e->data.function.head->data.symbol.name == SYM_Rational;
}

static Expr* wave_scalar(WaveKind k, const Expr* x) {
    if (x->type == EXPR_REAL) {
        double v = (k == WV_SQ) ? sq_r(x->data.real) : (k == WV_SAW) ? saw_r(x->data.real) : tri_r(x->data.real);
        if (!isfinite(v)) return NULL;
        return (k == WV_SQ) ? expr_new_integer((int64_t)v) : expr_new_real(v);
    }
    if (is_exact_real(x)) return wave_exact(k, x);
    if (x->type == EXPR_MPFR) {
        /* arbitrary precision: the exact wave of the exact value of x, then N
         * at x's precision (WL: SawtoothWave[N[7/10, 30]] is 0.7`30) */
        /* SquareWave answers the exact level at any precision (WL) */
        Expr* f = parse_expression(k == WV_SQ ? "Function[{h, x}, h[SetPrecision[x, Infinity]]]"
                                              : "Function[{h, x}, N[h[SetPrecision[x, Infinity]], Precision[x]]]");
        const char* hn = (k == WV_SQ) ? "SquareWave" : (k == WV_SAW) ? "SawtoothWave" : "TriangleWave";
        Expr* call = expr_new_function(f, (Expr*[]){ expr_new_symbol(hn), expr_copy((Expr*)x) }, 2);
        return eval_and_free(call);
    }
    return NULL;
}

/* {lo, hi} rescaling of a unit wave value w in [-1, 1] (square, triangle) or
 * [0, 1) (sawtooth): exact when all three are exact. */
static Expr* rescale(WaveKind k, const Expr* lo, const Expr* hi, Expr* w) {
    const char* body = (k == WV_SAW) ? "Function[{l, h, w}, l + (h - l) w]"
                                     : "Function[{l, h, w}, (l + h)/2 + (h - l)/2 w]";
    Expr* f = parse_expression(body);
    return eval_and_free(expr_new_function(f, (Expr*[]){ expr_copy((Expr*)lo), expr_copy((Expr*)hi), w }, 3));
}

static Expr* wave_builtin(Expr* res, WaveKind k) {
    size_t argc = res->data.function.arg_count;
    if (argc == 1) {
        const Expr* x = res->data.function.args[0];
        if (is_list(x)) {
            /* thread (the head is not Listable in WL; a List argument maps) */
            size_t n = x->data.function.arg_count;
            Expr* L = expr_new_function(expr_new_symbol(SYM_List), NULL, n);
            for (size_t i = 0; i < n; i++) {
                Expr* c = expr_new_function(expr_copy(res->data.function.head),
                                            (Expr*[]){ expr_copy(x->data.function.args[i]) }, 1);
                L->data.function.args[i] = eval_and_free(c);
            }
            return L;
        }
        if (x->type == EXPR_NDARRAY) {
            /* A buffer (the head is not Listable, so the evaluator does not
             * map the kernel for us): the same helpers, one pass. SquareWave
             * answers exact integers, so its buffer is int64. */
            SigBuf xb;
            if (!sig_buf_ingest(x, SIG_ANYRANK, &xb)) return NULL;
            size_t tot = (size_t)xb.total;
            Expr* out;
            if (k == WV_SQ) {
                int64_t* o = malloc((tot ? tot : 1) * sizeof(int64_t));
                for (size_t i = 0; i < tot; i++) o[i] = (int64_t)sq_r(xb.data[i]);
                out = expr_new_ndarray_like(x, xb.rank, xb.dims, o, NDT_INT64);
            } else {
                double* o = malloc((tot ? tot : 1) * sizeof(double));
                for (size_t i = 0; i < tot; i++) o[i] = (k == WV_SAW) ? saw_r(xb.data[i]) : tri_r(xb.data[i]);
                out = sig_emit(x, xb.rank, xb.dims, o, false);
            }
            sig_buf_free(&xb);
            return out;
        }
        return wave_scalar(k, x);
    }
    if (argc != 2) return NULL;
    Expr* own = NULL;
    const Expr* spec = sig_list_view(res->data.function.args[0], &own);
    const Expr* x = res->data.function.args[1];
    Expr* out = NULL;
    if (is_list(spec) && spec->data.function.arg_count == 2) {
        const Expr* lo = spec->data.function.args[0];
        const Expr* hi = spec->data.function.args[1];
        double lv, hv;
        bool num = sig_scalar_real(lo, &lv) && sig_scalar_real(hi, &hv);
        bool machine_spec = lo->type == EXPR_REAL && hi->type == EXPR_REAL;
        if (num && k == WV_SQ && !machine_spec && (is_list(x) || x->type == EXPR_NDARRAY)) {
            /* SquareWave picks one of the two levels: structural, so exact
             * levels stay exact (WL: SquareWave[{2, 5}, {0.1, 0.6}] is {5, 2}). */
            SigBuf xb;
            if (sig_buf_ingest(x, SIG_RANK1, &xb)) {
                Expr* L = expr_new_function(expr_new_symbol(SYM_List), NULL, (size_t)xb.n);
                for (int64_t i = 0; i < xb.n; i++)
                    L->data.function.args[i] = expr_copy((Expr*)(sq_r(xb.data[i]) > 0.0 ? hi : lo));
                out = L;
                sig_buf_free(&xb);
            }
        } else if (num && (is_list(x) || x->type == EXPR_NDARRAY)) {
            /* the buffer form */
            SigBuf xb;
            if (sig_buf_ingest(x, SIG_ANYRANK, &xb)) {
                double* o = malloc((size_t)(xb.total ? xb.total : 1) * sizeof(double));
                for (int64_t i = 0; i < xb.total; i++) {
                    double t = xb.data[i];
                    double w = (k == WV_SQ) ? sq_r(t) : (k == WV_SAW) ? saw_r(t) : tri_r(t);
                    o[i] = (k == WV_SAW) ? lv + (hv - lv) * w : 0.5 * (lv + hv) + 0.5 * (hv - lv) * w;
                }
                out = sig_emit(xb.like, xb.rank, xb.dims, o, false);
                sig_buf_free(&xb);
            }
        } else if (num || (sig_is_concrete(lo) && sig_is_concrete(hi))) {
            Expr* w = wave_scalar(k, x);
            if (w) out = rescale(k, lo, hi, w);
        }
    }
    expr_free(own);
    return out;
}

Expr* builtin_square_wave(Expr* res)   { return wave_builtin(res, WV_SQ); }
Expr* builtin_sawtooth_wave(Expr* res) { return wave_builtin(res, WV_SAW); }
Expr* builtin_triangle_wave(Expr* res) { return wave_builtin(res, WV_TRI); }

/* ---- ChirpSignal ------------------------------------------------------------ */

typedef enum { CH_LIN, CH_QUAD, CH_LOG, CH_HYP } ChirpKind;

static double chirp_phase(ChirpKind k, double t, double f0, double t1, double f1, bool vz) {
    switch (k) {
        case CH_LIN: {
            double beta = (f1 - f0) / t1;
            return 2.0 * M_PI * (f0 * t + 0.5 * beta * t * t);
        }
        case CH_QUAD: {
            double beta = (f1 - f0) / (t1 * t1);
            if (vz) return 2.0 * M_PI * (f0 * t + beta * t * t * t / 3.0);
            return 2.0 * M_PI * (f1 * t + beta * (pow(t1 - t, 3.0) - t1 * t1 * t1) / 3.0);
        }
        case CH_LOG: {
            if (f0 == f1) return 2.0 * M_PI * f0 * t;
            double beta = t1 / log(f1 / f0);
            return 2.0 * M_PI * beta * f0 * (pow(f1 / f0, t / t1) - 1.0);
        }
        case CH_HYP: {
            if (f0 == f1) return 2.0 * M_PI * f0 * t;
            double sing = -f1 * t1 / (f0 - f1);
            return 2.0 * M_PI * (-sing * f0) * log(fabs(1.0 - t / sing));
        }
    }
    return NAN;
}

Expr* builtin_chirp_signal(Expr* res) {
    const Expr *popt = NULL, *vopt = NULL;
    const OptEntry ents[2] = { { "Phase", &popt, NULL }, { "VertexZero", &vopt, NULL } };
    size_t argc = res->data.function.arg_count;
    if (!options_extract(res, "ChirpSignal", ents, 2, &argc)) return NULL;
    if (argc < 2 || argc > 3) return NULL;
    Expr* const* A = res->data.function.args;
    double* sp; int64_t ns;
    if (!sig_vector_real(A[1], &sp, &ns)) return NULL;
    if (ns != 3 || sp[1] <= 0.0) {
        free(sp);
        mth_message("ChirpSignal", "spec", "The sweep must be {f0, t1, f1} with t1 > 0.");
        return NULL;
    }
    double f0 = sp[0], t1 = sp[1], f1 = sp[2];
    free(sp);
    ChirpKind k = CH_LIN;
    if (argc == 3) {
        const char* m = A[2]->type == EXPR_STRING ? A[2]->data.string : "";
        if (strcmp(m, "Linear") == 0) k = CH_LIN;
        else if (strcmp(m, "Quadratic") == 0) k = CH_QUAD;
        else if (strcmp(m, "Logarithmic") == 0) k = CH_LOG;
        else if (strcmp(m, "Hyperbolic") == 0) k = CH_HYP;
        else {
            if (sig_is_concrete(A[2]))
                mth_message("ChirpSignal", "meth",
                            "The sweep is \"Linear\", \"Quadratic\", \"Logarithmic\" or \"Hyperbolic\".");
            return NULL;
        }
    }
    if ((k == CH_LOG && (f0 * f1 <= 0.0)) || (k == CH_HYP && (f0 == 0.0 || f1 == 0.0))) {
        mth_message("ChirpSignal", "freq", "The frequencies of this sweep must be nonzero (and of one sign).");
        return NULL;
    }
    double phi = 0.0;
    if (popt && !(popt->type == EXPR_SYMBOL && popt->data.symbol.name == SYM_Automatic)
        && !sig_scalar_real(popt, &phi)) return NULL;
    bool vz = !(vopt && vopt->type == EXPR_SYMBOL && vopt->data.symbol.name == SYM_False);
    double t;
    if (sig_scalar_real(A[0], &t)) return expr_new_real(cos(chirp_phase(k, t, f0, t1, f1, vz) + phi));
    SigBuf tb;
    if (!sig_buf_ingest(A[0], SIG_ANYRANK, &tb)) return NULL;
    double* o = malloc((size_t)(tb.total ? tb.total : 1) * sizeof(double));
    for (int64_t i = 0; i < tb.total; i++) o[i] = cos(chirp_phase(k, tb.data[i], f0, t1, f1, vz) + phi);
    Expr* r = sig_emit(tb.like, tb.rank, tb.dims, o, false);
    sig_buf_free(&tb);
    return r;
}

/* ---- GaussianPulse ---------------------------------------------------------- */

Expr* builtin_gaussian_pulse(Expr* res) {
    const Expr* ropt = NULL;
    const OptEntry ents[1] = { { "ReferenceLevel", &ropt, NULL } };
    size_t argc = res->data.function.arg_count;
    if (!options_extract(res, "GaussianPulse", ents, 1, &argc)) return NULL;
    if (argc < 3 || argc > 4) return NULL;
    Expr* const* A = res->data.function.args;
    double fc, bw, bwr = -6.0;
    if (!sig_scalar_real(A[1], &fc) || !sig_scalar_real(A[2], &bw)) return NULL;
    if (ropt && !(ropt->type == EXPR_SYMBOL && ropt->data.symbol.name == SYM_Automatic)
        && !sig_scalar_real(ropt, &bwr)) return NULL;
    if (fc < 0.0 || bw <= 0.0 || bwr >= 0.0) {
        mth_message("GaussianPulse", "args",
                    "Need fc >= 0, bandwidth bw > 0 and a ReferenceLevel below 0 dB.");
        return NULL;
    }
    int part = 0;      /* 0 in-phase, 1 quadrature, 2 envelope */
    if (argc == 4) {
        const char* p = A[3]->type == EXPR_STRING ? A[3]->data.string : "";
        if (strcmp(p, "InPhase") == 0) part = 0;
        else if (strcmp(p, "Quadrature") == 0) part = 1;
        else if (strcmp(p, "Envelope") == 0) part = 2;
        else {
            if (sig_is_concrete(A[3]))
                mth_message("GaussianPulse", "part", "The part is \"InPhase\", \"Quadrature\" or \"Envelope\".");
            return NULL;
        }
    }
    double ref = pow(10.0, bwr / 20.0);
    double a = -(M_PI * fc * bw) * (M_PI * fc * bw) / (4.0 * log(ref));
    double t;
    #define GP(T) (part == 2 ? exp(-a * (T) * (T)) : part == 1 ? exp(-a * (T) * (T)) * sin(2.0 * M_PI * fc * (T)) \
                                                         : exp(-a * (T) * (T)) * cos(2.0 * M_PI * fc * (T)))
    if (sig_scalar_real(A[0], &t)) return expr_new_real(GP(t));
    SigBuf tb;
    if (!sig_buf_ingest(A[0], SIG_ANYRANK, &tb)) return NULL;
    double* o = malloc((size_t)(tb.total ? tb.total : 1) * sizeof(double));
    for (int64_t i = 0; i < tb.total; i++) o[i] = GP(tb.data[i]);
    #undef GP
    Expr* r = sig_emit(tb.like, tb.rank, tb.dims, o, false);
    sig_buf_free(&tb);
    return r;
}

void sig_waveforms_init(void) {
    symtab_add_builtin("SquareWave", builtin_square_wave);
    symtab_add_builtin("SawtoothWave", builtin_sawtooth_wave);
    symtab_add_builtin("TriangleWave", builtin_triangle_wave);
    symtab_set_ndarray_unary_kernel("SquareWave", &WK_SQ);
    symtab_set_ndarray_unary_kernel("SawtoothWave", &WK_SAW);
    symtab_set_ndarray_unary_kernel("TriangleWave", &WK_TRI);
    ndk_declare_zero_is_value(&WK_SAW);
    ndk_declare_zero_is_value(&WK_TRI);
    sig_setup("SquareWave", 0,
        "SquareWave[x] gives a square wave of period 1: 1 for 0 <= FractionalPart[x] < 1/2, -1 "
        "otherwise (an exact Integer). SquareWave[{y1, y2}, x] takes the values y2 and y1.", NULL);
    sig_setup("SawtoothWave", 0,
        "SawtoothWave[x] gives a sawtooth wave rising from 0 to 1 over each unit period "
        "(x - Floor[x]). SawtoothWave[{min, max}, x] rises from min to max.", NULL);
    sig_setup("TriangleWave", 0,
        "TriangleWave[x] gives a triangle wave of period 1 taking 0, 1, 0, -1 at x = 0, 1/4, 1/2, "
        "3/4. TriangleWave[{min, max}, x] ranges from min to max.", NULL);
    symtab_add_builtin("ChirpSignal", builtin_chirp_signal);
    sig_setup("ChirpSignal", 0,
        "ChirpSignal[t, {f0, t1, f1}] gives Cos[phase[t]] of a linear frequency sweep from f0 at "
        "t = 0 to f1 at t = t1 (scipy.signal.chirp, MATLAB chirp). ChirpSignal[t, {f0, t1, f1}, "
        "method] with method \"Linear\", \"Quadratic\", \"Logarithmic\" or \"Hyperbolic\". "
        "Options Phase -> phi (radians) and VertexZero -> True (the quadratic's vertex at t = 0).",
        "{Phase -> 0, VertexZero -> True}");
    symtab_add_builtin("GaussianPulse", builtin_gaussian_pulse);
    sig_setup("GaussianPulse", 0,
        "GaussianPulse[t, fc, bw] gives the Gaussian-modulated sinusoid Exp[-a t^2] Cos[2 Pi fc t] "
        "whose spectrum is ReferenceLevel dB (default -6) down at the fractional bandwidth bw "
        "around fc (scipy.signal.gausspulse, MATLAB gauspuls). GaussianPulse[t, fc, bw, part] with "
        "part \"InPhase\", \"Quadrature\" or \"Envelope\".", "{ReferenceLevel -> -6}");
}
