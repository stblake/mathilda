/* windows.c — the Wolfram Language window functions, element-wise.
 *
 * Every window is a function of x on [-1/2, 1/2] (0 outside, the ends
 * included), Listable | NumericFunction | Protected, as in WL:
 *
 *   HammingWindow       25/46 + 21/46 cos 2 Pi x
 *   HannWindow[x, a]    a + (1 - a) cos 2 Pi x                   (a = 1/2)
 *   BlackmanWindow      21/50 + 1/2 cos 2 Pi x + 2/25 cos 4 Pi x
 *   ExactBlackmanWindow (3969 + 4620 cos 2 Pi x + 715 cos 4 Pi x)/9304
 *   BlackmanHarrisWindow, BlackmanNuttallWindow, NuttallWindow,
 *   FlatTopWindow, KaiserBesselWindow   cosine sums (coefficients below)
 *   BartlettWindow      1 - 2|x|
 *   BartlettHannWindow  0.62 - 0.48|x| + 0.38 cos 2 Pi x
 *   BohmanWindow        (1 - 2|x|) cos 2 Pi|x| + sin(2 Pi|x|)/Pi
 *   ParzenWindow        1 - 24 x^2 + 48|x|^3 (|x| <= 1/4), 2 (1 - 2|x|)^3
 *   CosineWindow[x, a]  cos(Pi x)^a                               (a = 1)
 *   DirichletWindow     1
 *   ConnesWindow        (1 - 4 x^2)^2
 *   WelchWindow         1 - 4 x^2
 *   LanczosWindow       sin(2 Pi x)/(2 Pi x)
 *   PoissonWindow[x, a] exp(-2 a|x|)                              (a = 3)
 *   HannPoissonWindow[x, a]  (1 + cos 2 Pi x)/2 exp(-2 a|x|)      (a = 1)
 *   TukeyWindow[x, a]   1 on |x| <= (1-a)/2, then a cosine taper  (a = 2/3)
 *   KaiserWindow[x, a]  I0(a Sqrt[1 - 4 x^2])/I0(a)               (a = 3)
 *   GaussianWindow[x, s] exp(-x^2/(2 s^2))                         (s = 3/10)
 *
 * (Each definition and default was read off the Wolfram Language's exact
 * values at x = 1/8, 3/10, 0, 1/2.)
 *
 * Three surfaces, one helper per window: a machine real argument runs the C
 * helper directly; the same helper is the element-wise ND kernel (packed
 * Lists, NDArrays) and, through the kernel registry, the Compile[] lowering
 * -- so scalar, List, packed, NDArray and Compile agree bit for bit. An exact
 * or arbitrary-precision argument evaluates the closed form (exact results,
 * as WL: HammingWindow[1/4] is 25/46). A symbolic or complex argument stays
 * unevaluated.
 */
#include "signal_internal.h"
#include "sig_buf.h"
#include "sig_design.h"

#include <math.h>
#include <stdlib.h>
#include <string.h>

#include "attr.h"
#include "eval.h"
#include "ndarray.h"
#include "numeric.h"
#include "parse.h"
#include "symtab.h"
#include "sym_names.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ---- machine helpers ------------------------------------------------------ */

/* cos(Pi t) and sin(Pi t) with the argument reduced exactly (mod 2) before Pi
 * multiplies it: at the half-integers the values are exactly 0, +-1, as they
 * are at the window's special points (Hann at 1/2 is exactly 0; Bohman at 1/2
 * was 3.9*^-17 from sin(M_PI)). */
static double win_cospi(double t) {
    double r = fmod(fabs(t), 2.0);
    if (r == 0.0) return 1.0;
    if (r == 1.0) return -1.0;
    if (r == 0.5 || r == 1.5) return 0.0;
    return cos(M_PI * r);
}
static double win_sinpi(double t) {
    double r = fmod(t, 2.0);
    if (r < 0.0) r += 2.0;
    if (r == 0.0 || r == 1.0) return 0.0;
    if (r == 0.5) return 1.0;
    if (r == 1.5) return -1.0;
    return sin(M_PI * r);
}

static double cos_sum(const double* a, int n, double x) {
    double s = a[0];
    for (int k = 1; k < n; k++) s += a[k] * win_cospi(2.0 * (double)k * x);
    return s;
}

static const double C_HAMMING[]  = { 25.0 / 46.0, 21.0 / 46.0 };
static const double C_BLACKMAN[] = { 21.0 / 50.0, 0.5, 2.0 / 25.0 };
static const double C_XBLACK[]   = { 3969.0 / 9304.0, 4620.0 / 9304.0, 715.0 / 9304.0 };
static const double C_BHARRIS[]  = { 0.35875, 0.48829, 0.14128, 0.01168 };
static const double C_BNUTTALL[] = { 0.3635819, 0.4891775, 0.1365995, 0.0106411 };
static const double C_NUTTALL[]  = { 0.355768, 0.487396, 0.144232, 0.012604 };
static const double C_FLATTOP[]  = { 0.215578947, 0.41663158, 0.277263158, 0.083578947, 0.006947368 };
static const double C_KBESSEL[]  = { 0.402, 0.498, 0.099, 0.001 };

#define IN_SUPPORT(x) (fabs(x) <= 0.5)

static double w_hamming(double x, double a)  { (void)a; return IN_SUPPORT(x) ? cos_sum(C_HAMMING, 2, x) : 0.0; }
static double w_hann(double x, double a)     { return IN_SUPPORT(x) ? a + (1.0 - a) * win_cospi(2.0 * x) : 0.0; }
static double w_blackman(double x, double a) { (void)a; return IN_SUPPORT(x) ? cos_sum(C_BLACKMAN, 3, x) : 0.0; }
static double w_xblack(double x, double a)   { (void)a; return IN_SUPPORT(x) ? cos_sum(C_XBLACK, 3, x) : 0.0; }
static double w_bharris(double x, double a)  { (void)a; return IN_SUPPORT(x) ? cos_sum(C_BHARRIS, 4, x) : 0.0; }
static double w_bnuttall(double x, double a) { (void)a; return IN_SUPPORT(x) ? cos_sum(C_BNUTTALL, 4, x) : 0.0; }
static double w_nuttall(double x, double a)  { (void)a; return IN_SUPPORT(x) ? cos_sum(C_NUTTALL, 4, x) : 0.0; }
static double w_flattop(double x, double a)  { (void)a; return IN_SUPPORT(x) ? cos_sum(C_FLATTOP, 5, x) : 0.0; }
static double w_kbessel(double x, double a)  { (void)a; return IN_SUPPORT(x) ? cos_sum(C_KBESSEL, 4, x) : 0.0; }
static double w_bartlett(double x, double a) { (void)a; return IN_SUPPORT(x) ? 1.0 - 2.0 * fabs(x) : 0.0; }
static double w_bhann(double x, double a) {
    (void)a;
    return IN_SUPPORT(x) ? 0.62 - 0.48 * fabs(x) + 0.38 * win_cospi(2.0 * x) : 0.0;
}
static double w_bohman(double x, double a) {
    (void)a;
    if (!IN_SUPPORT(x)) return 0.0;
    double t = fabs(x);
    return (1.0 - 2.0 * t) * win_cospi(2.0 * t) + win_sinpi(2.0 * t) / M_PI;
}
static double w_parzen(double x, double a) {
    (void)a;
    if (!IN_SUPPORT(x)) return 0.0;
    double t = fabs(x);
    if (t <= 0.25) return 1.0 - 24.0 * t * t + 48.0 * t * t * t;
    double u = 1.0 - 2.0 * t;
    return 2.0 * u * u * u;
}
static double w_cosine(double x, double a) { return IN_SUPPORT(x) ? pow(win_cospi(x), a) : 0.0; }
static double w_dirichlet(double x, double a) { (void)a; return IN_SUPPORT(x) ? 1.0 : 0.0; }
static double w_connes(double x, double a) {
    (void)a;
    if (!IN_SUPPORT(x)) return 0.0;
    double u = 1.0 - 4.0 * x * x;
    return u * u;
}
static double w_welch(double x, double a) { (void)a; return IN_SUPPORT(x) ? 1.0 - 4.0 * x * x : 0.0; }
static double w_lanczos(double x, double a) {
    (void)a;
    if (!IN_SUPPORT(x)) return 0.0;
    if (x == 0.0) return 1.0;
    return win_sinpi(2.0 * x) / (2.0 * M_PI * x);
}
static double w_poisson(double x, double a) { return IN_SUPPORT(x) ? exp(-2.0 * a * fabs(x)) : 0.0; }
static double w_hpoisson(double x, double a) {
    return IN_SUPPORT(x) ? 0.5 * (1.0 + win_cospi(2.0 * x)) * exp(-2.0 * a * fabs(x)) : 0.0;
}
static double w_tukey(double x, double a) {
    if (!IN_SUPPORT(x)) return 0.0;
    double t = fabs(x), e = 0.5 * (1.0 - a);
    if (t <= e || a == 0.0) return 1.0;
    return 0.5 * (1.0 + win_cospi(2.0 * (t - e) / a));
}
static double w_kaiser(double x, double a) {
    if (!IN_SUPPORT(x)) return 0.0;
    double u = 1.0 - 4.0 * x * x;
    return sig_i0(a * sqrt(u > 0.0 ? u : 0.0)) / sig_i0(a);
}
static double w_gaussian(double x, double s) { return IN_SUPPORT(x) ? exp(-x * x / (2.0 * s * s)) : 0.0; }

/* ---- the table -------------------------------------------------------------- */

typedef struct {
    const char* name;
    double (*f)(double x, double a);
    double dflt;            /* default parameter (unused when !has_param) */
    bool has_param;         /* accepts H[x, a] */
    const char* dflt_src;   /* the default as exact source */
    bool (*param_ok)(double a);
    const char* body;       /* the closed form in x (and a), |x| <= 1/2 */
} WinDef;

static bool p_any(double a)    { (void)a; return true; }
static bool p_pos(double a)    { return a > 0.0; }
static bool p_unit(double a)   { return a >= 0.0 && a <= 1.0; }
static bool p_nonneg(double a) { return a >= 0.0; }

static const WinDef WINDOWS[] = {
    { "HammingWindow", w_hamming, 0, false, NULL, NULL, "25/46 + 21/46 Cos[2 Pi x]" },
    { "HannWindow", w_hann, 0.5, true, "1/2", p_any, "a + (1 - a) Cos[2 Pi x]" },
    { "BlackmanWindow", w_blackman, 0, false, NULL, NULL, "21/50 + Cos[2 Pi x]/2 + 2/25 Cos[4 Pi x]" },
    { "ExactBlackmanWindow", w_xblack, 0, false, NULL, NULL,
      "(3969 + 4620 Cos[2 Pi x] + 715 Cos[4 Pi x])/9304" },
    { "BlackmanHarrisWindow", w_bharris, 0, false, NULL, NULL,
      "(35875 + 48829 Cos[2 Pi x] + 14128 Cos[4 Pi x] + 1168 Cos[6 Pi x])/100000" },
    { "BlackmanNuttallWindow", w_bnuttall, 0, false, NULL, NULL,
      "(3635819 + 4891775 Cos[2 Pi x] + 1365995 Cos[4 Pi x] + 106411 Cos[6 Pi x])/10000000" },
    { "NuttallWindow", w_nuttall, 0, false, NULL, NULL,
      "(88942 + 121849 Cos[2 Pi x] + 36058 Cos[4 Pi x] + 3151 Cos[6 Pi x])/250000" },
    { "FlatTopWindow", w_flattop, 0, false, NULL, NULL,
      "(215578947 + 416631580 Cos[2 Pi x] + 277263158 Cos[4 Pi x] + 83578947 Cos[6 Pi x] "
      "+ 6947368 Cos[8 Pi x])/1000000000" },
    { "KaiserBesselWindow", w_kbessel, 0, false, NULL, NULL,
      "(402 + 498 Cos[2 Pi x] + 99 Cos[4 Pi x] + Cos[6 Pi x])/1000" },
    { "BartlettWindow", w_bartlett, 0, false, NULL, NULL, "1 - 2 Abs[x]" },
    { "BartlettHannWindow", w_bhann, 0, false, NULL, NULL, "31/50 - 12/25 Abs[x] + 19/50 Cos[2 Pi x]" },
    { "BohmanWindow", w_bohman, 0, false, NULL, NULL,
      "(1 - 2 Abs[x]) Cos[2 Pi Abs[x]] + Sin[2 Pi Abs[x]]/Pi" },
    { "ParzenWindow", w_parzen, 0, false, NULL, NULL,
      "If[Abs[x] <= 1/4, 1 - 24 x^2 + 48 Abs[x]^3, 2 (1 - 2 Abs[x])^3]" },
    { "CosineWindow", w_cosine, 1.0, true, "1", p_any, "Cos[Pi x]^a" },
    { "DirichletWindow", w_dirichlet, 0, false, NULL, NULL, "1" },
    { "ConnesWindow", w_connes, 0, false, NULL, NULL, "(1 - 4 x^2)^2" },
    { "WelchWindow", w_welch, 0, false, NULL, NULL, "1 - 4 x^2" },
    { "LanczosWindow", w_lanczos, 0, false, NULL, NULL, "If[x == 0, 1, Sin[2 Pi x]/(2 Pi x)]" },
    { "PoissonWindow", w_poisson, 3.0, true, "3", p_any, "Exp[-2 a Abs[x]]" },
    { "HannPoissonWindow", w_hpoisson, 1.0, true, "1", p_any,
      "(1 + Cos[2 Pi x])/2 Exp[-2 a Abs[x]]" },
    { "TukeyWindow", w_tukey, 2.0 / 3.0, true, "2/3", p_unit,
      "If[a == 0 || Abs[x] <= (1 - a)/2, 1, (1 + Cos[2 Pi (Abs[x] - (1 - a)/2)/a])/2]" },
    { "KaiserWindow", w_kaiser, 3.0, true, "3", p_nonneg,
      "BesselI[0, a Sqrt[1 - 4 x^2]]/BesselI[0, a]" },
    { "GaussianWindow", w_gaussian, 0.3, true, "3/10", p_pos, "Exp[-x^2/(2 a^2)]" },
};
#define N_WINDOWS (sizeof WINDOWS / sizeof WINDOWS[0])

static const WinDef* win_lookup(const char* name) {
    for (size_t i = 0; i < N_WINDOWS; i++)
        if (strcmp(WINDOWS[i].name, name) == 0) return &WINDOWS[i];
    return NULL;
}

/* For WindowSequence and the spectral heads: evaluate a WL window head at a
 * machine x (with parameter a, or its default when !has_param). False when
 * `name` is not a window or the parameter is invalid. */
bool sig_window_eval(const char* name, bool have_param, double a, double x, double* out) {
    const WinDef* w = win_lookup(name);
    if (!w) return false;
    if (have_param && !w->has_param) return false;
    double p = have_param ? a : w->dflt;
    if (w->has_param && !w->param_ok(p)) return false;
    *out = w->f(x, p);
    return true;
}

bool sig_window_known(const char* name, bool* has_param) {
    const WinDef* w = win_lookup(name);
    if (!w) return false;
    if (has_param) *has_param = w->has_param;
    return true;
}

/* ---- the element-wise kernels ---------------------------------------------- *
 * One static NDUnaryKernel per window (its cplx arm declines a non-real
 * element, as the builtin leaves a complex argument unevaluated) and one
 * NDBinaryKernel for the parameterised ones. The arms are generated per
 * window because a kernel is a plain function pointer with no closure. */
#define WIN_KERNELS(ID, IDX)                                                      \
    static bool wk_##ID##_r(double x, double* o) {                                \
        *o = WINDOWS[IDX].f(x, WINDOWS[IDX].dflt); return isfinite(*o); }         \
    static bool wk_##ID##_c(double xr, double xi, double* o, double* oi) {        \
        if (xi != 0.0) return false;                                              \
        *oi = 0.0; return wk_##ID##_r(xr, o); }                                   \
    static const NDUnaryKernel WKU_##ID = { .cplx = wk_##ID##_c,                  \
                                             .real = wk_##ID##_r,                 \
                                             .real_closed = true };               \
    static bool wk_##ID##_b(double xr, double xi, double ar, double ai,           \
                            double* o, double* oi) {                              \
        if (xi != 0.0 || ai != 0.0 || !WINDOWS[IDX].has_param                     \
            || !WINDOWS[IDX].param_ok(ar)) return false;                          \
        *o = WINDOWS[IDX].f(xr, ar); *oi = 0.0; return isfinite(*o); }            \
    static const NDBinaryKernel WKB_##ID = { .cplx = wk_##ID##_b, .real_closed = true };

WIN_KERNELS(hamming, 0)   WIN_KERNELS(hann, 1)      WIN_KERNELS(blackman, 2)
WIN_KERNELS(xblack, 3)    WIN_KERNELS(bharris, 4)   WIN_KERNELS(bnuttall, 5)
WIN_KERNELS(nuttall, 6)   WIN_KERNELS(flattop, 7)   WIN_KERNELS(kbessel, 8)
WIN_KERNELS(bartlett, 9)  WIN_KERNELS(bhann, 10)    WIN_KERNELS(bohman, 11)
WIN_KERNELS(parzen, 12)   WIN_KERNELS(cosine, 13)   WIN_KERNELS(dirichlet, 14)
WIN_KERNELS(connes, 15)   WIN_KERNELS(welch, 16)    WIN_KERNELS(lanczos, 17)
WIN_KERNELS(poisson, 18)  WIN_KERNELS(hpoisson, 19) WIN_KERNELS(tukey, 20)
WIN_KERNELS(kaiser, 21)   WIN_KERNELS(gaussian, 22)

static const NDUnaryKernel* const WKU[N_WINDOWS] = {
    &WKU_hamming, &WKU_hann, &WKU_blackman, &WKU_xblack, &WKU_bharris, &WKU_bnuttall,
    &WKU_nuttall, &WKU_flattop, &WKU_kbessel, &WKU_bartlett, &WKU_bhann, &WKU_bohman,
    &WKU_parzen, &WKU_cosine, &WKU_dirichlet, &WKU_connes, &WKU_welch, &WKU_lanczos,
    &WKU_poisson, &WKU_hpoisson, &WKU_tukey, &WKU_kaiser, &WKU_gaussian,
};
static const NDBinaryKernel* const WKB[N_WINDOWS] = {
    &WKB_hamming, &WKB_hann, &WKB_blackman, &WKB_xblack, &WKB_bharris, &WKB_bnuttall,
    &WKB_nuttall, &WKB_flattop, &WKB_kbessel, &WKB_bartlett, &WKB_bhann, &WKB_bohman,
    &WKB_parzen, &WKB_cosine, &WKB_dirichlet, &WKB_connes, &WKB_welch, &WKB_lanczos,
    &WKB_poisson, &WKB_hpoisson, &WKB_tukey, &WKB_kaiser, &WKB_gaussian,
};

/* ---- the builtin ----------------------------------------------------------- */

/* The closed form for an exact or arbitrary-precision argument:
 * If[Abs[x] > 1/2, 0, body] with x (and a) substituted, evaluated. */
static Expr* closed_form(const WinDef* w, const Expr* x, const Expr* a) {
    char src[1024];
    bool inexact = x->type == EXPR_MPFR || (a && a->type == EXPR_MPFR);
    if (inexact)
        /* An arbitrary-precision argument is an exact dyadic rational: take it
         * exactly, evaluate the closed form exactly, and round once at the
         * argument's precision. Evaluating the form in MPFR instead leaves a
         * cancellation residue at a zero of the window (BartlettHannWindow at
         * 1/2 is 0.62 - 0.24 - 0.38, which came back as -1.6*^-55) -- and the
         * evaluator's machine-underflow net lands exactly there, recomputing a
         * machine 0. from a nonzero argument through this path. */
        snprintf(src, sizeof src,
                 "Function[{x, a}, N[Function[{x, a}, If[Abs[x] > 1/2, 0, %s]]"
                 "[SetPrecision[x, Infinity], SetPrecision[a, Infinity]], "
                 "Min[Precision[x], Precision[a]]]]", w->body);
    else
        snprintf(src, sizeof src, "Function[{x, a}, If[Abs[x] > 1/2, 0, %s]]", w->body);
    Expr* f = parse_expression(src);
    if (!f) return NULL;
    Expr* pa = a ? expr_copy((Expr*)a) : (w->dflt_src ? parse_expression(w->dflt_src) : expr_new_integer(0));
    Expr* call = expr_new_function(f, (Expr*[]){ expr_copy((Expr*)x), pa }, 2);
    return eval_and_free(call);
}

static bool is_exactish_real(const Expr* e) {
    /* an exact real number or an arbitrary-precision real: not a machine Real
     * (that takes the helper), not complex, not symbolic */
    if (e->type == EXPR_INTEGER || e->type == EXPR_BIGINT || e->type == EXPR_MPFR) return true;
    if (e->type == EXPR_FUNCTION && e->data.function.head->type == EXPR_SYMBOL
        && e->data.function.head->data.symbol.name == SYM_Rational) return true;
    if (e->type == EXPR_REAL) return false;
    /* a closed-form real constant (Pi/8, Sqrt[2]/4): NumericQ and real */
    double v;
    return sig_scalar_real(e, &v) && expr_is_numeric_quantity(e);
}

static Expr* builtin_window(Expr* res) {
    const char* h = res->data.function.head->data.symbol.name;
    const WinDef* w = win_lookup(h);
    if (!w) return NULL;
    size_t argc = res->data.function.arg_count;
    if (argc < 1 || argc > (w->has_param ? 2u : 1u)) return NULL;
    const Expr* x = res->data.function.args[0];
    const Expr* a = argc == 2 ? res->data.function.args[1] : NULL;
    /* machine reals: the shared helper */
    if (x->type == EXPR_REAL && (!a || a->type == EXPR_REAL || a->type == EXPR_INTEGER)) {
        double p = w->dflt;
        if (a) p = (a->type == EXPR_REAL) ? a->data.real : (double)a->data.integer;
        if (w->has_param && !w->param_ok(p)) return NULL;
        double v = w->f(x->data.real, p);
        return isfinite(v) ? expr_new_real(v) : NULL;
    }
    if (a && a->type == EXPR_REAL && (x->type == EXPR_INTEGER || is_exactish_real(x))) {
        /* a machine parameter makes the answer machine precision */
        double xv;
        if (!sig_scalar_real(x, &xv) || (w->has_param && !w->param_ok(a->data.real))) return NULL;
        double v = w->f(xv, a->data.real);
        return isfinite(v) ? expr_new_real(v) : NULL;
    }
    /* exact or arbitrary-precision: the closed form */
    if (is_exactish_real(x) && (!a || is_exactish_real(a))) {
        if (a && w->has_param) {
            double av;
            if (!sig_scalar_real(a, &av) || !w->param_ok(av)) return NULL;
        }
        return closed_form(w, x, a);
    }
    return NULL;   /* symbolic or complex: unevaluated */
}

void sig_windows_init(void) {
    /* Literal registrations: the audit tools find heads by scanning for
     * symtab_add_builtin("Name", ...); see signal_init.c. */
    symtab_add_builtin("HammingWindow", builtin_window);
    symtab_add_builtin("HannWindow", builtin_window);
    symtab_add_builtin("BlackmanWindow", builtin_window);
    symtab_add_builtin("ExactBlackmanWindow", builtin_window);
    symtab_add_builtin("BlackmanHarrisWindow", builtin_window);
    symtab_add_builtin("BlackmanNuttallWindow", builtin_window);
    symtab_add_builtin("NuttallWindow", builtin_window);
    symtab_add_builtin("FlatTopWindow", builtin_window);
    symtab_add_builtin("KaiserBesselWindow", builtin_window);
    symtab_add_builtin("BartlettWindow", builtin_window);
    symtab_add_builtin("BartlettHannWindow", builtin_window);
    symtab_add_builtin("BohmanWindow", builtin_window);
    symtab_add_builtin("ParzenWindow", builtin_window);
    symtab_add_builtin("CosineWindow", builtin_window);
    symtab_add_builtin("DirichletWindow", builtin_window);
    symtab_add_builtin("ConnesWindow", builtin_window);
    symtab_add_builtin("WelchWindow", builtin_window);
    symtab_add_builtin("LanczosWindow", builtin_window);
    symtab_add_builtin("PoissonWindow", builtin_window);
    symtab_add_builtin("HannPoissonWindow", builtin_window);
    symtab_add_builtin("TukeyWindow", builtin_window);
    symtab_add_builtin("KaiserWindow", builtin_window);
    symtab_add_builtin("GaussianWindow", builtin_window);
    for (size_t i = 0; i < N_WINDOWS; i++) {
        symtab_get_def(WINDOWS[i].name)->attributes |= (ATTR_LISTABLE | ATTR_NUMERICFUNCTION | ATTR_PROTECTED);
        symtab_set_ndarray_unary_kernel(WINDOWS[i].name, WKU[i]);
        /* 0 outside the support is a value, not an underflow */
        ndk_declare_zero_is_value(WKU[i]);
        if (WINDOWS[i].has_param) {
            symtab_set_ndarray_binary_kernel(WINDOWS[i].name, WKB[i]);
            ndk_declare_zero_is_value(WKB[i]);
        }
        char doc[512];
        if (WINDOWS[i].has_param)
            snprintf(doc, sizeof doc, "%s[x] gives the %s window function of x, %s for |x| <= 1/2 and 0 "
                     "outside, with a = %s; %s[x, a] uses the parameter a.", WINDOWS[i].name,
                     WINDOWS[i].name, WINDOWS[i].body, WINDOWS[i].dflt_src, WINDOWS[i].name);
        else
            snprintf(doc, sizeof doc, "%s[x] gives the %s window function of x: %s for |x| <= 1/2, "
                     "0 outside.", WINDOWS[i].name, WINDOWS[i].name, WINDOWS[i].body);
        symtab_set_docstring(WINDOWS[i].name, doc);
    }
}
