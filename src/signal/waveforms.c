/* waveforms.c — periodic and swept test signals.
 *
 *   SquareWave[x]            +1 on [0, 1/2), -1 on [1/2, 1), period 1 (an
 *                            exact Integer even for a machine x)
 *   SquareWave[{y1, y2}, x]  y2 on the first half period, y1 on the second
 *   SawtoothWave[x]          FractionalPart from 0 up to 1, period 1
 *   SawtoothWave[{min, max}, x]   min + (max - min) SawtoothWave[x]
 *   TriangleWave[x]          0, 1, 0, -1 at x = 0, 1/4, 1/2, 3/4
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
 * of the waves give exact answers. Symbolic and complex arguments stay
 * unevaluated.
 */
#include "signal_internal.h"
#include "sig_buf.h"
#include "linkedlist.h"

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
    if (SIG_IS_MPFR(x)) {
        /* arbitrary precision: the exact wave of the exact value of x, then N
         * at x's precision (SawtoothWave[N[7/10, 30]] is 0.7`30) */
        /* SquareWave answers the exact level at any precision */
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
        if (x->type == EXPR_LINKEDLIST) return ll_map_arg(res, 0);
        if (is_list(x)) {
            /* thread (the head is not Listable; a List argument maps) */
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
        if (num && k == WV_SQ && !machine_spec && (is_list(x) || x->type == EXPR_NDARRAY || x->type == EXPR_LINKEDLIST)) {
            /* SquareWave picks one of the two levels: structural, so exact
             * levels stay exact (SquareWave[{2, 5}, {0.1, 0.6}] is {5, 2}). */
            SigBuf xb;
            if (sig_buf_ingest(x, SIG_RANK1, &xb)) {
                Expr* L = expr_new_function(expr_new_symbol(SYM_List), NULL, (size_t)xb.n);
                for (int64_t i = 0; i < xb.n; i++)
                    L->data.function.args[i] = expr_copy((Expr*)(sq_r(xb.data[i]) > 0.0 ? hi : lo));
                out = L;
                sig_buf_free(&xb);
            }
        } else if (num && (is_list(x) || x->type == EXPR_NDARRAY || x->type == EXPR_LINKEDLIST)) {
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

/* The parsed call: the builtin's scalar and buffer paths, and Compile[]'s
 * scalar lowering (OP_KERNN, through sig_chirp_kernn), all evaluate through
 * chirp_value, so the surfaces agree bit for bit. */
typedef struct { ChirpKind k; double f0, t1, f1, phi; bool vz; } ChirpPlan;

static inline double chirp_value(const ChirpPlan* p, double t) {
    return cos(chirp_phase(p->k, t, p->f0, p->t1, p->f1, p->vz) + p->phi);
}

/* ChirpSignal[t, {f0, t1, f1}(, method), opts] -> plan; false declines (with
 * a message where the interpreter reports one). */
static bool chirp_plan(Expr* res, ChirpPlan* p) {
    const Expr *popt = NULL, *vopt = NULL;
    const OptEntry ents[2] = { { "Phase", &popt, NULL }, { "VertexZero", &vopt, NULL } };
    size_t argc = res->data.function.arg_count;
    if (!options_extract(res, "ChirpSignal", ents, 2, &argc)) return false;
    if (argc < 2 || argc > 3) return false;
    Expr* const* A = res->data.function.args;
    double* sp; int64_t ns;
    if (!sig_vector_real(A[1], &sp, &ns)) return false;
    if (ns != 3 || sp[1] <= 0.0) {
        free(sp);
        mth_message("ChirpSignal", "spec", "The sweep must be {f0, t1, f1} with t1 > 0.");
        return false;
    }
    p->f0 = sp[0]; p->t1 = sp[1]; p->f1 = sp[2];
    free(sp);
    p->k = CH_LIN;
    if (argc == 3) {
        const char* m = A[2]->type == EXPR_STRING ? A[2]->data.string : "";
        if (strcmp(m, "Linear") == 0) p->k = CH_LIN;
        else if (strcmp(m, "Quadratic") == 0) p->k = CH_QUAD;
        else if (strcmp(m, "Logarithmic") == 0) p->k = CH_LOG;
        else if (strcmp(m, "Hyperbolic") == 0) p->k = CH_HYP;
        else {
            if (sig_is_concrete(A[2]))
                mth_message("ChirpSignal", "meth",
                            "The sweep is \"Linear\", \"Quadratic\", \"Logarithmic\" or \"Hyperbolic\".");
            return false;
        }
    }
    if ((p->k == CH_LOG && (p->f0 * p->f1 <= 0.0)) || (p->k == CH_HYP && (p->f0 == 0.0 || p->f1 == 0.0))) {
        mth_message("ChirpSignal", "freq", "The frequencies of this sweep must be nonzero (and of one sign).");
        return false;
    }
    p->phi = 0.0;
    if (popt && !(popt->type == EXPR_SYMBOL && popt->data.symbol.name == SYM_Automatic)
        && !sig_scalar_real(popt, &p->phi)) return false;
    p->vz = !(vopt && vopt->type == EXPR_SYMBOL && vopt->data.symbol.name == SYM_False);
    return true;
}

Expr* builtin_chirp_signal(Expr* res) {
    ChirpPlan p;
    if (!chirp_plan(res, &p)) return NULL;
    const Expr* x = res->data.function.args[0];
    double t;
    if (sig_scalar_real(x, &t)) return expr_new_real(chirp_value(&p, t));
    SigBuf tb;
    if (!sig_buf_ingest(x, SIG_ANYRANK, &tb)) return NULL;
    double* o = malloc((size_t)(tb.total ? tb.total : 1) * sizeof(double));
    for (int64_t i = 0; i < tb.total; i++) o[i] = chirp_value(&p, tb.data[i]);
    Expr* r = sig_emit(tb.like, tb.rank, tb.dims, o, false);
    sig_buf_free(&tb);
    return r;
}

/* Compile[]'s scalar ChirpSignal: the operand run is (kind, f0, t1, f1, phi,
 * vertex-zero, t), the parameters planned once at compile time. */
int sig_chirp_run(Expr* call, double* run, signed char* slot_arg) {
    ChirpPlan p;
    if (!chirp_plan(call, &p)) return -1;
    run[0] = (double)p.k; run[1] = p.f0; run[2] = p.t1; run[3] = p.f1;
    run[4] = p.phi; run[5] = p.vz ? 1.0 : 0.0; run[6] = 0.0;
    for (int i = 0; i < 6; i++) slot_arg[i] = -1;
    slot_arg[6] = 0;                         /* the time: argument 1 */
    return 7;
}

bool sig_chirp_kernn(const double* re, const double* im, size_t n, double* o, double* oi) {
    (void)im;
    if (n != 7) return false;
    ChirpPlan p = { (ChirpKind)(int)re[0], re[1], re[2], re[3], re[4], re[5] != 0.0 };
    *o = chirp_value(&p, re[6]);
    *oi = 0.0;
    return true;
}

/* ---- GaussianPulse ---------------------------------------------------------- */

/* part: 0 in-phase, 1 quadrature, 2 envelope.  The width parameter a is
 * computed from (fc, bw, ref) by gp_width, here and in the compiled kernel,
 * so a run-time fc or bw gives the interpreter's value bit for bit. */
typedef struct { int part; double fc, bw, ref; } GPPlan;

static inline double gp_width(double fc, double bw, double ref) {
    return -(M_PI * fc * bw) * (M_PI * fc * bw) / (4.0 * log(ref));
}

static inline double gp_value(int part, double a, double fc, double t) {
    double env = exp(-a * t * t);
    return part == 2 ? env : part == 1 ? env * sin(2.0 * M_PI * fc * t) : env * cos(2.0 * M_PI * fc * t);
}

static inline bool gp_params_ok(double fc, double bw) { return fc >= 0.0 && bw > 0.0; }

static bool gp_plan(Expr* res, GPPlan* p) {
    const Expr* ropt = NULL;
    const OptEntry ents[1] = { { "ReferenceLevel", &ropt, NULL } };
    size_t argc = res->data.function.arg_count;
    if (!options_extract(res, "GaussianPulse", ents, 1, &argc)) return false;
    if (argc < 3 || argc > 4) return false;
    Expr* const* A = res->data.function.args;
    double bwr = -6.0;
    if (!sig_scalar_real(A[1], &p->fc) || !sig_scalar_real(A[2], &p->bw)) return false;
    if (ropt && !(ropt->type == EXPR_SYMBOL && ropt->data.symbol.name == SYM_Automatic)
        && !sig_scalar_real(ropt, &bwr)) return false;
    if (!gp_params_ok(p->fc, p->bw) || bwr >= 0.0) {
        mth_message("GaussianPulse", "args",
                    "Need fc >= 0, bandwidth bw > 0 and a ReferenceLevel below 0 dB.");
        return false;
    }
    p->part = 0;
    if (argc == 4) {
        const char* s = A[3]->type == EXPR_STRING ? A[3]->data.string : "";
        if (strcmp(s, "InPhase") == 0) p->part = 0;
        else if (strcmp(s, "Quadrature") == 0) p->part = 1;
        else if (strcmp(s, "Envelope") == 0) p->part = 2;
        else {
            if (sig_is_concrete(A[3]))
                mth_message("GaussianPulse", "part", "The part is \"InPhase\", \"Quadrature\" or \"Envelope\".");
            return false;
        }
    }
    p->ref = pow(10.0, bwr / 20.0);
    return true;
}

Expr* builtin_gaussian_pulse(Expr* res) {
    GPPlan p;
    if (!gp_plan(res, &p)) return NULL;
    double a = gp_width(p.fc, p.bw, p.ref);
    const Expr* x = res->data.function.args[0];
    double t;
    if (sig_scalar_real(x, &t)) return expr_new_real(gp_value(p.part, a, p.fc, t));
    SigBuf tb;
    if (!sig_buf_ingest(x, SIG_ANYRANK, &tb)) return NULL;
    double* o = malloc((size_t)(tb.total ? tb.total : 1) * sizeof(double));
    for (int64_t i = 0; i < tb.total; i++) o[i] = gp_value(p.part, a, p.fc, tb.data[i]);
    Expr* r = sig_emit(tb.like, tb.rank, tb.dims, o, false);
    sig_buf_free(&tb);
    return r;
}

/* Compile[]'s scalar GaussianPulse: the operand run is (part, ref, fc, bw, t);
 * fc and bw (arguments 2 and 3) may be run-time scalars, so the kernel checks
 * them as the builtin does and answers NaN (the compiled domain convention)
 * where the builtin would decline. */
int sig_gausspulse_run(Expr* call, double* run, signed char* slot_arg) {
    GPPlan p;
    if (!gp_plan(call, &p)) return -1;
    run[0] = (double)p.part; run[1] = p.ref; run[2] = p.fc; run[3] = p.bw; run[4] = 0.0;
    slot_arg[0] = -1; slot_arg[1] = -1; slot_arg[2] = 1; slot_arg[3] = 2; slot_arg[4] = 0;
    return 5;
}

bool sig_gausspulse_kernn(const double* re, const double* im, size_t n, double* o, double* oi) {
    (void)im;
    if (n != 5 || !gp_params_ok(re[2], re[3])) return false;
    *o = gp_value((int)re[0], gp_width(re[2], re[3], re[1]), re[2], re[4]);
    *oi = 0.0;
    return true;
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
