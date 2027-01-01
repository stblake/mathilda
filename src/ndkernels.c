/* `jn` / `yn` (Bessel functions of integer order) are X/Open extensions to
 * <math.h>, NOT C99. glibc hides them under -std=c99, so the BesselJ / BesselY
 * kernels below fail to compile on Linux with "implicit declaration of function
 * 'jn'" while Darwin — which exposes them regardless of the standard — builds
 * clean, masking the break locally (issue #37). Request the X/Open namespace
 * explicitly, before any include: a no-op on Darwin, the fix on glibc.
 * `make check-c99` enforces this convention tree-wide. */
#ifndef _XOPEN_SOURCE
#define _XOPEN_SOURCE 600
#endif

/* ndkernels.c — machine-precision element-wise kernels for the elementary
 * functions, mapped over NDArray buffers at C speed by the evaluator's NDArray
 * fast path (see ndarray_map_unary / ndarray_map_binary and the dispatch hook
 * in eval.c). Each kernel mirrors the corresponding scalar builtin's libc
 * computation (csin, 1/ctan, clog, ...) so an NDArray argument evaluates to the
 * same values the List path would produce, without any per-element Expr.
 *
 * Special functions (Gamma, Erf, Bessel, ...) register their own kernels from
 * their own modules; this file owns only the libc-expressible elementary set. */

#include "ndarray.h"
#include "gamma.h"
#include "loggamma.h"
/* The complex forms of the exponential-integral family are the interpreter's own
 * ascending series, shared rather than reimplemented — each declines where the
 * series has cancelled away too much of the answer for a double to carry. */
#include "expintegralei.h"
#include "sinintegral.h"
#include "cosintegral.h"
#include "sinhintegral.h"
#include "coshintegral.h"
#include "logintegral.h"
#include "elliptic.h"
#include "symtab.h"
#include "mth_machine_log.h"                /* the one machine Log (scalar/ND/VM) */
#include "mth_machine_mod.h"                /* the one machine Mod (scalar/ND/VM) */
#include "mth_machine_elem.h"               /* the one machine elementary function (scalar/ND/VM) */
#include "piecewise.h"                         /* Unitize machine helpers */
#include "numbertheory/numbertheory.h"          /* factorialpower_machine */
#include "numbertheory/cyclotomic.h"            /* cyclo_machine_r/_c, cyclo_exact_i64 */
#include "special_functions/sf_machine.h"
#include "special_functions/sf_machine_gamma.h"
#include "special_functions/sf_machine_expint.h"
#include "special_functions/sf_machine_ellk.h"
#include "special_functions/sf_machine_plog.h"
#include "special_functions/sf_machine_zeta.h" /* zeta-family real + complex kernels */
#include "special_functions/sf_machine_hyper.h"  /* complex hypergeometric-family kernels */
#include "special_functions/sf_machine_error.h"   /* complex erf family, Fresnel, Sinc, InverseErf(c) */
#include "special_functions/sf_machine_bessel.h"
#include "special_functions/parabolic_cylinder.h" /* sf_machine_pcfd[_c] */
#include "special_functions/gegenbauer.h"         /* sf_machine_gegenbauer[2]_c */
#include "special_functions/jacobi_elliptic.h"    /* sf_machine_jacobi */
#include "special_functions/hankel_spherical.h"   /* sf_machine_hankel_sph */
#include "special_functions/elliptic_theta.h"     /* sf_machine_theta */
#include "special_functions/weierstrass.h"        /* sf_machine_weierstrass */
#include "special_functions/betaregularized.h"    /* sf_machine_betareg[4] */
#include "special_functions/appell.h"             /* sf_machine_appell */
#include "special_functions/sf_machine_meijerg.h" /* MeijerG flattened n-ary kernel */
#include "special_functions/sf_machine_mathieu.h" /* MathieuC / MathieuCPrime */
#include "special_functions/sf_machine_dirichlet.h" /* DirichletL n-ary kernel */
#include "special_functions/surd.h"          /* Surd binary kernel (sf_surd_r), CubeRoot */
#include "special_functions/riemannr.h"      /* RiemannR unary kernel */
#include "special_functions/besseljzero.h"   /* BesselJZero binary kernel */
#include "special_functions/mathieu_char.h"  /* MathieuCharacteristicA/B kernels */
#include "special_functions/mathieu_exponent.h" /* MathieuCharacteristicExponent */
#include "special_functions/riemann_siegel.h" /* RiemannSiegelZ / Theta unary kernels */
#include "special_functions/stieltjesgamma.h" /* sf_machine_stieltjes */
#include "special_functions/carlsonrf.h"      /* sf_machine_carlson_rf */
#include "special_functions/jacobizeta.h"     /* sf_machine_jacobi_zeta */
#include "special_functions/sf_machine_nielsen.h" /* Nielsen PolyLog n-ary kernel */
#include "special_functions/sf_machine_angerkelvin.h" /* AngerJ/WeberE complex + 3-arg */
#include <complex.h>
#include <math.h>
#include <stdbool.h>

/* ---- descriptor generators ---------------------------------------------- */

/* Real-closed unary: real input -> real output. REXPR (in `x`) is the fast real
 * kernel; CEXPR (in `z`) the complex kernel (used for complex input and float32
 * generic path). */
#define UK_CLOSED(NAME, REXPR, CEXPR)                                          \
    static bool ndk_##NAME##_r(double x, double* o) {                          \
        double v = (REXPR); *o = v; return isfinite(v); }                      \
    static bool ndk_##NAME##_c(double ar, double ai, double* rr, double* ri) { \
        double complex z = mth_cmplx(ar, ai); double complex w = (CEXPR);            \
        *rr = creal(w); *ri = cimag(w);                                        \
        return isfinite(*rr) && isfinite(*ri); }                               \
    static const NDUnaryKernel NDKU_##NAME =                                   \
        { ndk_##NAME##_c, ndk_##NAME##_r, true, false, NULL, NULL, false, NULL }

/* Escaping unary: real input may leave the real axis (Log/ArcSin/...). Complex
 * kernel only; the engine promotes the result dtype iff any element is complex. */
#define UK_ESC(NAME, CEXPR)                                                    \
    static bool ndk_##NAME##_c(double ar, double ai, double* rr, double* ri) { \
        double complex z = mth_cmplx(ar, ai); double complex w = (CEXPR);            \
        *rr = creal(w); *ri = cimag(w);                                        \
        return isfinite(*rr) && isfinite(*ri); }                               \
    static const NDUnaryKernel NDKU_##NAME =                                   \
        { ndk_##NAME##_c, NULL, false, false, NULL, NULL, false, NULL }

/* Escaping unary with a branch-cut fix: on the real (1, inf) cut, C99's casin /
 * cacos / catanh land on the opposite side from the scalar builtins (which
 * follow Mathematica). Flip the imaginary sign for real input x > 1 to agree
 * with builtin_arcsin / builtin_arccos / builtin_arctanh (trig.c:1087,
 * 1130; hyperbolic.c:609). */
#define UK_ESC_FLIP(NAME, CEXPR)                                               \
    static bool ndk_##NAME##_c(double ar, double ai, double* rr, double* ri) { \
        double complex z = mth_cmplx(ar, ai); double complex w = (CEXPR);            \
        *rr = creal(w); *ri = cimag(w);                                        \
        if (ai == 0.0 && ar > 1.0) *ri = -*ri;                                 \
        return isfinite(*rr) && isfinite(*ri); }                               \
    static const NDUnaryKernel NDKU_##NAME =                                   \
        { ndk_##NAME##_c, NULL, false, false, NULL, NULL, false, NULL }

/* Same fix for the reciprocal inverses (ArcSec/ArcCsc/ArcCoth): here it is
 * 1/x that lands on a cut, so the condition is on the input being real with
 * 0 < |x| < 1 — both cuts, since 1/x is then outside [-1, 1] on either side.
 * Matches builtin_arcsec / builtin_arccsc (trig.c) and builtin_arccoth
 * (hyperbolic.c), which reach the negative side through their Pi-minus / odd
 * folds rather than through this branch. */
#define UK_ESC_RECIP_FLIP(NAME, CEXPR)                                         \
    static bool ndk_##NAME##_c(double ar, double ai, double* rr, double* ri) { \
        double complex z = mth_cmplx(ar, ai); double complex w = (CEXPR);            \
        *rr = creal(w); *ri = cimag(w);                                        \
        if (ai == 0.0 && ar != 0.0 && fabs(ar) < 1.0) *ri = -*ri;              \
        return isfinite(*rr) && isfinite(*ri); }                               \
    static const NDUnaryKernel NDKU_##NAME =                                   \
        { ndk_##NAME##_c, NULL, false, false, NULL, NULL, false, NULL }

/* Projection: always a real result (Abs/Re/Im/Arg), even for complex input.
 * VEXPR (in `ar`, `ai`) is the real-valued result. */
#define UK_PROJ(NAME, VEXPR)                                                   \
    static bool ndk_##NAME##_c(double ar, double ai, double* rr, double* ri) { \
        (void)ar; (void)ai;                                                    \
        double v = (VEXPR); *rr = v; *ri = 0.0; return isfinite(v); }          \
    static const NDUnaryKernel NDKU_##NAME =                                   \
        { ndk_##NAME##_c, NULL, false, true, NULL, NULL, false, NULL }

/* ---- trigonometric (real-closed) ---------------------------------------- */
UK_CLOSED(Sin, sin(x),        mth_sin_machine_z(z));   /* mth_machine_elem.h: G4 */
UK_CLOSED(Cos, cos(x),        mth_cos_machine_z(z));
UK_CLOSED(Tan, tan(x),        mth_tan_machine_z(z));
UK_CLOSED(Cot, 1.0 / tan(x),  mth_cot_machine_z(z));
UK_CLOSED(Sec, 1.0 / cos(x),  mth_sec_machine_z(z));
UK_CLOSED(Csc, 1.0 / sin(x),  mth_csc_machine_z(z));

/* ---- hyperbolic (real-closed) ------------------------------------------- */
UK_CLOSED(Sinh, sinh(x),       mth_sinh_machine_z(z));
UK_CLOSED(Cosh, cosh(x),       mth_cosh_machine_z(z));
UK_CLOSED(Tanh, tanh(x),       mth_tanh_machine_z(z));
UK_CLOSED(Coth, 1.0 / tanh(x), mth_coth_machine_z(z));
UK_CLOSED(Sech, 1.0 / cosh(x), mth_sech_machine_z(z));
UK_CLOSED(Csch, 1.0 / sinh(x), mth_csch_machine_z(z));

/* ---- exp / log ---------------------------------------------------------- */
UK_CLOSED(Exp, exp(x), mth_exp_machine_z(z));
UK_ESC(Log, mth_log_machine_z(z));   /* positive real -> libm log, as the VM */

/* Log10 / Log2: escaping like Log (a negative real lands off the real axis),
 * but a positive real goes through libm's log10 / log2 rather than
 * clog(z)/ln(b), so exact powers of the base are exact -- Log10[1000.] is 3.,
 * where log(1000.)/log(10.) is 2.9999999999999996 -- and every element agrees
 * with builtin_log10 / builtin_log2, which take the same libm path. The real
 * arm is the Compile[] scalar path; it declines off the positive axis so the
 * VM bails to the interpreter instead of inventing a real answer. */
#define ND_LN10 MTH_LN10
#define ND_LN2  MTH_LN2
#define UK_FIXED_LOG(NAME, RFN, LNB)                                            \
    static bool ndk_##NAME##_c(double ar, double ai, double* rr, double* ri) { \
        double complex w = mth_logb_fixed_machine_z(ar, ai, RFN, (LNB));       \
        *rr = creal(w); *ri = cimag(w);                                        \
        return isfinite(*rr) && isfinite(*ri); }                               \
    static bool ndk_##NAME##_r(double x, double* o) {                          \
        if (!(x > 0.0)) return false;                                          \
        *o = RFN(x); return isfinite(*o); }                                    \
    static const NDUnaryKernel NDKU_##NAME =                                   \
        { ndk_##NAME##_c, ndk_##NAME##_r, false, false, NULL, NULL, false, NULL }
UK_FIXED_LOG(Log10, log10, ND_LN10);
UK_FIXED_LOG(Log2,  log2,  ND_LN2);

/* ---- inverse trig ------------------------------------------------------- */
UK_CLOSED(ArcTan, atan(x),       mth_atan_machine_z(z));   /* one helper: G4 */
UK_CLOSED(ArcCot, atan(1.0 / x), mth_acot_machine_z(z));
UK_ESC(ArcSin, mth_asin_machine_z(z));   /* the helper takes the cut side */
UK_ESC(ArcCos, mth_acos_machine_z(z));
UK_ESC_RECIP_FLIP(ArcSec, cacos(1.0 / z));
UK_ESC_RECIP_FLIP(ArcCsc, casin(1.0 / z));

/* ---- inverse hyperbolic ------------------------------------------------- */
UK_CLOSED(ArcSinh, asinh(x),        mth_asinh_machine_z(z));
UK_CLOSED(ArcCsch, asinh(1.0 / x),  mth_acsch_machine_z(z));
UK_ESC(ArcCosh, cacosh(z));
UK_ESC_FLIP(ArcTanh, catanh(z));
UK_ESC_RECIP_FLIP(ArcCoth, catanh(1.0 / z));
/* ArcSech[x] = ArcCosh[1/x] with 1/x REAL for real x: complex division
 * 1/(x + 0 i) for x < 0 is 1/x - 0 i, a negative zero that puts cacosh on the
 * lower side of its cut (ArcSech[-3.7] = -1.84 i instead of ArcCosh[-0.27] =
 * +1.84 i).  Same expression as builtin_arcsech. */
UK_ESC(ArcSech, (ai == 0.0 ? cacosh((1.0 / ar) + 0.0 * I) : cacosh(1.0 / z)));

/* ---- projections & sign ------------------------------------------------- */
/* Abs: written by hand (not UK_PROJ) so it leaves no unused projection
 * descriptor -- the registered kernel is NDKU_AbsInt below, which reuses this
 * ndk_Abs_c for the real/complex magnitude and adds the integer arm. */
static bool ndk_Abs_c(double ar, double ai, double* rr, double* ri) {
    (void)ar; (void)ai; double v = hypot(ar, ai); *rr = v; *ri = 0.0; return isfinite(v); }
/* Abs of an EXACT integer is an exact integer, and hypot() is not that: a
 * projection kernel writes a real dtype, so Abs[{-1, 2}] would be {1., 2.}
 * where the List path gives {1, 2}. The integer arm below makes the buffer
 * answer the same thing, and ndarray_map_unary now falls through to the
 * projection above for every dtype this arm does not cover.
 *
 * |INT64_MIN| is not representable, so that abandons the whole array and the
 * List path answers with the exact bignum -- the same contract as every other
 * integer kernel here. Sequence alignment is what found this: its substitution
 * row is Abs[seq - ch] over an int64 buffer, once per row. */
static bool ndk_Abs_ii(int64_t x, int64_t* o) {
    if (x == INT64_MIN) return false;
    *o = (x < 0) ? -x : x;
    return true;
}
static const NDUnaryKernel NDKU_AbsInt =
    { ndk_Abs_c, NULL, false, true, NULL, ndk_Abs_ii, true, NULL };
UK_PROJ(Re,  ar);
/* Im: the imaginary part. Written by hand rather than via UK_PROJ because it
 * needs a NARROWING pair and must not leave an unused projection descriptor.
 * Real -- or exact-integer -- input is the exact Integer 0, so the narrowing arm
 * writes an NDT_INT64 zero buffer to match the List path (Im left pack.c's
 * NOT_AWARE list on 2026-08-12, where it had cost ~22x an aware head). It is
 * unconditionally 0: the imaginary part of any real value is 0, finite or not,
 * so unlike Sign there is nothing to reject. COMPLEX input takes ndk_Im_c (the
 * imaginary part, a Real), which ndarray_map_unary's narrowing branch skips for
 * complex dtypes -- exactly as Sign and Abs do. */
static bool ndk_Im_c(double ar, double ai, double* rr, double* ri) {
    (void)ar; *rr = ai; *ri = 0.0; return isfinite(ai); }
static bool ndk_Im_ir(double x, int64_t* o) { (void)x; *o = 0; return true; }
static bool ndk_Im_ii(int64_t x, int64_t* o) { (void)x; *o = 0; return true; }
static const NDUnaryKernel NDKU_ImInt =
    { ndk_Im_c, NULL, false, true, ndk_Im_ir, ndk_Im_ii, true, NULL };
UK_PROJ(Arg, atan2(ai, ar));
UK_CLOSED(Conjugate, x, conj(z));
/* Sign: real -> {-1,0,1}; complex -> z/|z| (0 at the origin). */
static bool ndk_Sign_r(double x, double* o) {
    *o = (x > 0.0) ? 1.0 : (x < 0.0 ? -1.0 : 0.0); return true;
}
static bool ndk_Sign_c(double ar, double ai, double* rr, double* ri) {
    double m = hypot(ar, ai);
    if (m == 0.0) { *rr = 0.0; *ri = 0.0; return true; }
    *rr = ar / m; *ri = ai / m; return isfinite(*rr) && isfinite(*ri);
}
/* Sign's narrowing pair. Real or exact-integer input gives the exact Integer
 * -1/0/1 (Sign[-0.] is 0); COMPLEX input keeps ndk_Sign_c above, which is
 * z/|z| and not an integer at all -- ndarray_map_unary's narrowing branch skips
 * complex dtypes for exactly that reason. Defined here rather than with the
 * other narrowing kernels because this descriptor is declared earlier. */
static bool ndk_Sign_i(double x, int64_t* o) {
    if (!isfinite(x)) return false;
    *o = (x > 0.0) ? 1 : (x < 0.0) ? -1 : 0;        /* -0. gives 0 */
    return true;
}
static bool ndk_Sign_ii(int64_t x, int64_t* o) { *o = (x > 0) - (x < 0); return true; }
static const NDUnaryKernel NDKU_Sign =
    { ndk_Sign_c, ndk_Sign_r, true, false, ndk_Sign_i, ndk_Sign_ii, true, NULL };

/* ---- rounding / integer-part (real-closed, real-only) ------------------- */
/* Floor/Ceiling/Round/IntegerPart/FractionalPart over a real array via libc.
 * Real-only (cplx = NULL): a complex NDArray declines and degrades to the List
 * path, where the scalar builtin applies the componentwise complex rule. Round
 * replicates piecewise.c's round_half_even (banker's rounding) exactly rather
 * than trusting the ambient FP rounding mode. */
static bool ndk_Floor_r(double x, double* o)   { double v = floor(x); *o = v; return isfinite(v); }
static bool ndk_Ceiling_r(double x, double* o)  { double v = ceil(x);  *o = v; return isfinite(v); }
static bool ndk_IntegerPart_r(double x, double* o) { double v = trunc(x); *o = v; return isfinite(v); }
static bool ndk_FractionalPart_r(double x, double* o) { double v = x - trunc(x); *o = v; return isfinite(v); }
/* Componentwise, like Floor/Ceiling/Round on a complex: FractionalPart[z] is
 * FractionalPart[Re z] + I FractionalPart[Im z].  Unlike those three it is safe
 * to answer here — they produce Complex[Integer, Integer], which the compile
 * engine's type lattice cannot express, while this one is Complex[Real, Real]. */
static bool ndk_FractionalPart_c(double ar, double ai, double* rr, double* ri) {
    *rr = ar - trunc(ar); *ri = ai - trunc(ai);
    return isfinite(*rr) && isfinite(*ri);
}
static bool ndk_Round_r(double x, double* o) {
    double f = floor(x), r = x - f, v;
    if (r < 0.5)      v = f;
    else if (r > 0.5) v = f + 1.0;
    else              v = (fmod(fabs(f), 2.0) == 0.0) ? f : f + 1.0; /* half -> even */
    *o = v; return isfinite(v);
}
/* ---- narrowing: real in, EXACT INTEGER out ------------------------------ *
 *
 * Floor[{0.25, 0.5, 1.0}] is {0, 0, 1} -- exact Integers, not {0., 0., 1.}. No
 * category above can say that, which is why all of these sat on pack.c's
 * NOT_AWARE list computing nothing, and why UnitStep had no kernel at all and
 * cost ~500 ns/element (Game of Life 658x behind Mathematica, the vectorised
 * Monte Carlo pi 27x).
 *
 * The real forms reuse the very expressions the real-closed kernels above
 * already use, so the two agree on the value by construction and only the output
 * type differs; ndk_narrow_ok is the shared representability guard.
 *
 * Every one of these was checked against the scalar builtin AND Mathematica:
 * Round is banker's (2.5 -> 2, 3.5 -> 4, -2.5 -> -2), IntegerPart truncates
 * toward zero, Sign[-0.] is 0, and UnitStep[0.] and UnitStep[-0.] are both 1
 * (`x >= 0.0` is true for negative zero, which is what makes that fall out). */

/* An exact-integer-valued double that fits int64. Rejects non-finite values and
 * anything outside the range, which abandons the array so the List path answers
 * exactly -- the same abandon-never-wrap contract as ci_*_i64. The bound is
 * written as a power of two because (double)INT64_MAX is not representable and
 * rounds up. */
static bool ndk_narrow_ok(double v, int64_t* out) {
    if (!(v >= -9223372036854775808.0 && v < 9223372036854775808.0)) return false;
    *out = (int64_t)v;
    return true;
}

static bool ndk_Floor_i(double x, int64_t* o)       { return ndk_narrow_ok(floor(x), o); }
static bool ndk_Ceiling_i(double x, int64_t* o)     { return ndk_narrow_ok(ceil(x), o); }
static bool ndk_IntegerPart_i(double x, int64_t* o) { return ndk_narrow_ok(trunc(x), o); }
static bool ndk_Round_i(double x, int64_t* o) {
    double v;
    if (!ndk_Round_r(x, &v)) return false;          /* shares the banker's rule */
    return ndk_narrow_ok(v, o);
}
static bool ndk_UnitStep_i(double x, int64_t* o) {
    if (isnan(x)) return false;
    *o = (x >= 0.0) ? 1 : 0;                        /* -0. >= 0. is true -> 1 */
    return true;
}
static bool ndk_UnitBox_i(double x, int64_t* o) {
    if (isnan(x)) return false;
    *o = (x >= -0.5 && x <= 0.5) ? 1 : 0;           /* closed box: UnitBox[1/2] = 1 */
    return true;
}

/* Exact-integer input. Floor/Ceiling/Round/IntegerPart are the identity on an
 * integer; Sign and UnitStep are not. This arm is what lets the vectorised Game
 * of Life work on the buffer: its neighbour count is an int64 grid, so its
 * UnitStep sees integers, not reals. */
static bool ndk_ident_ii(int64_t x, int64_t* o)    { *o = x; return true; }
static bool ndk_UnitStep_ii(int64_t x, int64_t* o) { *o = (x >= 0) ? 1 : 0; return true; }
/* An integer lies in the closed box [-1/2, 1/2] iff it is exactly 0. */
static bool ndk_UnitBox_ii(int64_t x, int64_t* o)  { *o = (x == 0) ? 1 : 0; return true; }

/* UnitStep and UnitBox have no real-closed or complex kernel on purpose: a
 * real-typed result would be the wrong head (both answer with an exact Integer
 * 0/1), and there is no complex form of either. They are reachable only through
 * the narrowing path. */
static const NDUnaryKernel NDKU_UnitStep =
    { NULL, NULL, false, false, ndk_UnitStep_i, ndk_UnitStep_ii, true, NULL };
static const NDUnaryKernel NDKU_UnitBox =
    { NULL, NULL, false, false, ndk_UnitBox_i, ndk_UnitBox_ii, true, NULL };

/* Unitize: narrowing-only for the same reason as UnitStep -- the answer is the
 * exact Integer 0/1 whatever the input precision (Unitize[{1., 0.}] is
 * {1, 0}). The arms ARE the scalar builtin's machine helpers (piecewise.c), so
 * the scalar, List, packed, NDArray and SparseArray surfaces share one
 * implementation. No complex arm: a complex buffer declines and the List path
 * answers (Unitize[1 + I] is 1). NaN declines the whole array. */
static const NDUnaryKernel NDKU_Unitize =
    { NULL, NULL, false, false, unitize_machine_r, unitize_machine_i, true, NULL };
/* Unitize[x, dx]: |x| >= dx -> 1, both exact-integer arms. A threshold that is
 * not a finite positive number makes the helper decline, so the List path
 * issues Unitize::post per element exactly as it would unpacked. */
static const NDBinaryKernel NDKB_Unitize =
    { .to_int_r = unitize_machine_tol_r, .to_int_i = unitize_machine_tol_i, .to_int = true };

/* The other five keep their existing real-closed kernels untouched -- the
 * Compile VM and the scalar consumers still use those -- and gain the narrowing
 * pair, which only ndarray_map_unary prefers. */
static const NDUnaryKernel NDKU_Floor          = { NULL, ndk_Floor_r,          true, false, ndk_Floor_i,       ndk_ident_ii, true, NULL };
static const NDUnaryKernel NDKU_Ceiling        = { NULL, ndk_Ceiling_r,        true, false, ndk_Ceiling_i,     ndk_ident_ii, true, NULL };
static const NDUnaryKernel NDKU_Round          = { NULL, ndk_Round_r,          true, false, ndk_Round_i,       ndk_ident_ii, true, NULL };
static const NDUnaryKernel NDKU_IntegerPart    = { NULL, ndk_IntegerPart_r,    true, false, ndk_IntegerPart_i, ndk_ident_ii, true, NULL };
static const NDUnaryKernel NDKU_FractionalPart = { ndk_FractionalPart_c, ndk_FractionalPart_r, true, false, NULL, NULL, false, NULL };

/* Ramp: the positive part, and the reason it belongs HERE rather than with the
 * narrowing six above is its exactness rule. Floor and UnitStep answer with an
 * exact Integer whatever they are given; Ramp answers at the ARGUMENT's own
 * exactness (Ramp[-1.] is 0., Ramp[-3] is the exact 0), which is precisely what
 * real_closed means. So a Real buffer maps to a Real buffer of the same width
 * and nothing has to be gated.
 *
 * No complex kernel: Ramp[1. + 2. I] is unevaluated in Mathematica, and a NULL
 * cplx makes ndarray_map_unary decline a complex buffer, which degrades to the
 * List path and reproduces that exactly.
 *
 * NaN returns false, abandoning the whole array, because the scalar builtin
 * cannot decide the sign of a NaN either and leaves Ramp[x] unevaluated -- the
 * buffer must not answer where the List would not.
 *
 * No int64 arm: `to_int` is for real-in/integer-out, which is a different
 * function. An int64 buffer therefore materialises, as it does for every head
 * absent from pack.c's INT64_OK list, and the exact Integer answer is unchanged. */
static bool ndk_Ramp_r(double x, double* o) {
    if (isnan(x)) return false;
    *o = (x < 0.0) ? 0.0 : x;
    return true;
}
static const NDUnaryKernel NDKU_Ramp = { NULL, ndk_Ramp_r, true, false, NULL, NULL, false, NULL };

/* UnitTriangle / HeavisideLambda: Max[0, 1 - |x|], real-closed like Ramp (the
 * value carries the argument's exactness), so a Real buffer maps to a Real
 * buffer.  The arm IS the scalar builtin's machine helper (piecewise.c).  No
 * int64 arm (an exact integer answers exactly on the List path) and no complex
 * arm (a complex argument is unevaluated). */
static const NDUnaryKernel NDKU_UnitTriangle =
    { NULL, unittriangle_machine_r, true, false, NULL, NULL, false, NULL };
/* HeavisidePi: narrowing like UnitBox (an exact Integer 0/1), open at the jump
 * points: the helper declines |x| == 1/2, which abandons the array so the List
 * path leaves that element unevaluated, as the scalar does. */
static const NDUnaryKernel NDKU_HeavisidePi =
    { NULL, NULL, false, false, heavisidepi_machine_r, heavisidepi_machine_i, true, NULL };
/* HeavisideTheta: narrowing like UnitStep (an exact Integer 0/1); the
 * piecewise.c helpers decline at 0, where it has no value, so the List path
 * leaves that element unevaluated as the scalar does. */
static const NDUnaryKernel NDKU_HeavisideTheta =
    { NULL, NULL, false, false, heavisidetheta_machine_r, heavisidetheta_machine_i, true, NULL };
/* The two-argument products H[x, y] = H[x] H[y] (piecewise.c helpers; the
 * scalar builtins fold the one-argument helpers the same way).  UnitTriangle /
 * HeavisideLambda are real-closed and have no complex arm (a complex argument
 * is unevaluated); HeavisidePi / HeavisideTheta narrow to an exact Integer. */
static bool ndk_UnitTriangle2_c(double are, double aim, double bre, double bim,
                                double* rr, double* ri) {
    if (aim != 0.0 || bim != 0.0) return false;
    *ri = 0.0;
    return unittriangle2_machine_r(are, bre, rr);
}
static const NDBinaryKernel NDKB_UnitTriangle =
    { .cplx = ndk_UnitTriangle2_c, .real_closed = true };
static const NDBinaryKernel NDKB_HeavisidePi =
    { .to_int_r = heavisidepi2_machine_r, .to_int_i = heavisidepi2_machine_i, .to_int = true };
/* UnitBox[x, y] = UnitBox[x] UnitBox[y], the closed box, narrowing like the
 * one-argument kernel (piecewise.c unitbox2_machine_r / _i). */
static const NDBinaryKernel NDKB_UnitBox =
    { .to_int_r = unitbox2_machine_r, .to_int_i = unitbox2_machine_i, .to_int = true };
static const NDBinaryKernel NDKB_HeavisideTheta =
    { .to_int_r = heavisidetheta2_machine_r, .to_int_i = heavisidetheta2_machine_i,
      .to_int = true };

/* ---- binary (scalar-index) ---------------------------------------------- */

/* Log[b, z] = Log(z)/Log(b) through mth_log_machine_z, so a positive real
 * pair is log(z)/log(b) -- what builtin_log and Compile[] compute. Kernel receives (a0, a1) = (base, arg). May
 * escape to complex, so real_closed = false (the engine narrows real results). */
static bool ndk_LogB_c(double bre, double bim, double zre, double zim,
                       double* rr, double* ri) {
    double complex b = bre + bim * I, z = zre + zim * I;
    double complex lb = mth_log_machine_z(b);
    /* lb == 0: base 1 (ComplexInfinity). A non-finite lb is base 0: log z /
     * (-Infinity) would read as 0., but the value is Indeterminate (as the
     * scalar Log[0., 2.] and the reference give), so decline to the evaluator. */
    if (lb == 0.0 || !isfinite(creal(lb)) || !isfinite(cimag(lb))) return false;
    double complex w = mth_log_machine_z(z) / lb;
    *rr = creal(w); *ri = cimag(w);
    return isfinite(*rr) && isfinite(*ri);
}
static const NDBinaryKernel NDKB_Log = { .cplx = ndk_LogB_c };

/* ArcTan[x, y] = arg(x + I y). Real for real inputs (real_closed). */
static bool ndk_ArcTan2_c(double xre, double xim, double yre, double yim,
                          double* rr, double* ri) {
    /* REAL inputs go straight to atan2, which is what the scalar builtin calls
     * (src/trig.c). The complex form below is arg via csqrt and clog, and on
     * real data it lands 1-2 ulp away from atan2 -- 68 of 400 elements differed
     * on the sweep's `arctan2` probe. Under the sweep's 1e-5 tolerance that
     * never showed, but the contract this file states at the top is that a
     * kernel reproduces the scalar builtin's libc computation, and here it
     * simply had not. atan2 also gets the branch at (0, 0), the negative-zero
     * sign convention and the infinities right by definition, where the
     * csqrt/clog route declines on s == 0 and abandoned the whole array for one
     * such pair. */
    if (xim == 0.0 && yim == 0.0) {
        *rr = atan2(yre, xre); *ri = 0.0;
        return isfinite(*rr);
    }
    double complex x = xre + xim * I, y = yre + yim * I;
    double complex s = csqrt(x * x + y * y);
    if (s == 0.0) return false;
    double complex w = -I * clog((x + I * y) / s);
    *rr = creal(w); *ri = cimag(w);
    return isfinite(*rr) && isfinite(*ri);
}
static const NDBinaryKernel NDKB_ArcTan = { .cplx = ndk_ArcTan2_c, .real_closed = true };

/* Mod[m, n] (the floored remainder, carrying the divisor's sign) and
 * Quotient[m, n] = floor(m/n) over real arrays. Mod is mth_mod_machine -- the
 * scalar builtin's helper, so the surfaces agree bit for bit; the old
 * m - n floor(m/n) collapsed to 0. when m/n rounded up to an integer
 * (numeric-tower review G3). Kernel receives (m, n); declines any complex
 * operand or a zero divisor -> List path. real_closed. */
static bool ndk_Mod_c(double mre, double mim, double nre, double nim,
                      double* rr, double* ri) {
    if (mim != 0.0 || nim != 0.0) return false;
    if (!mth_mod_machine(mre, nre, rr)) return false;
    *ri = 0.0; return true;
}
static bool ndk_Quotient_c(double mre, double mim, double nre, double nim,
                           double* rr, double* ri) {
    if (mim != 0.0 || nim != 0.0) return false;
    if (!mth_quotient_machine(mre, nre, rr)) return false;  /* the exact floor */
    *ri = 0.0; return true;
}
/* ---- Mod / Quotient: the EXACT integer arms ------------------------------ *
 *
 * WHY THESE EXIST. `Mod` had a kernel and was packed_aware, but was absent from
 * pack.c's INT64_OK -- correctly, because the double kernel above would write
 * {0., 1.} where the List path gives the exact {0, 1}. The consequence was not
 * that Mod was slow. It was that Mod DESTROYED PACKING, and everything
 * downstream of it paid:
 *
 *     jv = Mod[Range[10^6] 7919, 1000]      came back a plain List of 10^6
 *                                           boxed Integers
 *     Union[kv]        807 ms   ->  4.58 ms once the buffer survives  (176x)
 *     Tally[jv]        68.1 ms  ->  1.89 ms                            (36x)
 *     DeleteDuplicates 67.1 ms  ->  1.80 ms                            (37x)
 *
 * The set operations were never the problem: they are on AWARE and INT64_OK and
 * are fast when handed a buffer. They never were, because the very first
 * operation in the pipeline dropped it. That is the shape of finding this
 * round's audit was written to see -- a head whose own row looks fine and whose
 * cost lands on its consumers.
 *
 * SEMANTICS, matched to builtin_mod / builtin_quotient in core.c rather than to
 * C's operators, which truncate toward zero where these floor:
 *   Quotient[m, n] = Floor[m/n]           (core.c: mpz_fdiv_q)
 *   Mod[m, n]      = m - n Floor[m/n]     so the result carries n's sign
 * Checked against Mathematica: Mod[-7, 3] = 2, Mod[7, -3] = -2,
 * Quotient[-7, 3] = -3, Quotient[7, -3] = -3.
 *
 * Every "return false" abandons the whole array to the List path, which answers
 * with GMP:
 *   n == 0        Mod[m, 0] and Quotient[m, 0] are unevaluated, not a trap
 *   n == -1       m % -1 and m / -1 are UB at m == INT64_MIN. Mod is 0 for all
 *                 m, so that one is answered directly; Quotient[INT64_MIN, -1]
 *                 overflows int64 and declines.
 *   real, unrepresentable  ndk_narrow_ok's range test, as for Floor. */
static bool ndk_Mod_ii(int64_t m, int64_t n, int64_t* o) {
    if (n == 0) return false;
    if (n == -1 || n == 1) { *o = 0; return true; }   /* also dodges the UB */
    int64_t r = m % n;
    if (r != 0 && ((r < 0) != (n < 0))) r += n;       /* truncated -> floored */
    *o = r;
    return true;
}

/* Mod[arr, n] over a whole int64 buffer for a constant n >= 2: the quotient is
 * estimated from a precomputed double reciprocal and corrected exactly in
 * integer arithmetic, so the loop has no hardware division and no per-element
 * call -- it vectorises. For |x| < 2^52 the estimate floor(x * (1/n)) is off by
 * at most one, which the two conditional corrections absorb; a larger element
 * takes the % path. Bit-identical to ndk_Mod_ii (floored remainder in [0, n)).
 * Declines (per-element loop) for n < 2 and for Mod[n, arr]. */
static bool ndk_Mod_whole(const int64_t* in, size_t sz, int64_t n, bool arr_first,
                          int64_t* out) {
    if (!arr_first || n < 2) return false;
    const double inv = 1.0 / (double)n;
    const int64_t lim = (int64_t)1 << 52;
    for (size_t i = 0; i < sz; i++) {
        int64_t x = in[i];
        int64_t r;
        if (x > -lim && x < lim) {
            int64_t q = (int64_t)floor((double)x * inv);
            r = x - q * n;
            r += (r < 0) ? n : 0;
            r -= (r >= n) ? n : 0;
        } else {
            r = x % n;
            if (r < 0) r += n;
        }
        out[i] = r;
    }
    return true;
}

static bool ndk_Quotient_ii(int64_t m, int64_t n, int64_t* o) {
    if (n == 0) return false;
    if (n == -1 && m == INT64_MIN) return false;      /* overflows int64 */
    int64_t q = m / n, r = m % n;
    if (r != 0 && ((r < 0) != (n < 0))) q -= 1;       /* truncated -> floored */
    *o = q;
    return true;
}

/* Quotient NARROWS: real in, exact Integer out, matching builtin_quotient's
 * real fallback, which ends in expr_new_integer((int64_t)floor(...)). Mod has
 * no such arm on purpose -- its result takes the argument's exactness, and
 * `real_closed` already says that. */
static bool ndk_Quotient_ri(double m, double n, int64_t* o) {
    double q;
    if (!mth_quotient_machine(m, n, &q)) return false;   /* the exact floor */
    return ndk_narrow_ok(q, o);
}

static const NDBinaryKernel NDKB_Mod =
    { .cplx = ndk_Mod_c, .real_closed = true, .to_int_i = ndk_Mod_ii, .to_int = true,
      .whole_i = ndk_Mod_whole };
static const NDBinaryKernel NDKB_Quotient =
    { .cplx = ndk_Quotient_c, .real_closed = true, .to_int_r = ndk_Quotient_ri,
      .to_int_i = ndk_Quotient_ii, .to_int = true };

/* ---- special functions: real machine kernels ---------------------------- */
/* These cover the common real-array case at C speed via libc; a complex NDArray
 * (no cplx kernel) or an out-of-fast-domain element (order non-integer, pole)
 * declines and the evaluator degrades that call to the exact List path. */

static bool ndk_Gamma_r(double x, double* o) { double v = tgamma(x); *o = v; return isfinite(v); }
/* Complex Gamma is the interpreter's own Lanczos series, shared rather than
 * reimplemented — see gamma.h.  real_closed stays true, so a real argument
 * still takes tgamma above and only a complex one reaches the Lanczos path. */
static const NDUnaryKernel NDKU_Gamma = { gamma_machine_complex, ndk_Gamma_r, true, false, NULL, NULL, false, NULL };

/* Factorial[x] = Gamma[x + 1] over a real array (matches builtin_factorial's
 * real path). A pole (negative integer) yields non-finite -> declines. */
static bool ndk_Factorial_r(double x, double* o) { double v = tgamma(x + 1.0); *o = v; return isfinite(v); }
static const NDUnaryKernel NDKU_Factorial = { NULL, ndk_Factorial_r, true, false, NULL, NULL, false, NULL };

/* LogGamma is real only for x > 0; for x <= 0 it is complex (lgamma loses the
 * imaginary part), so decline and let the List path handle it. */
static bool ndk_LogGamma_r(double x, double* o) {
    if (!(x > 0.0)) return false;
    double v = lgamma(x); *o = v; return isfinite(v);
}
/* Complex LogGamma is the CONTINUED log-gamma (imaginary part unbounded in
 * Im z), shared with the interpreter so the branch structure has one home.
 * real_closed stays true: the real kernel above declines for x <= 0, where the
 * true value is complex and a CT_REAL program cannot carry it. */
static const NDUnaryKernel NDKU_LogGamma = { loggamma_machine_complex, ndk_LogGamma_r, true, false, NULL, NULL, false, NULL };

static bool ndk_Erf_r(double x, double* o)  { return sf_erf_r(x, o); }
static bool ndk_Erfc_r(double x, double* o) { return sf_erfc_r(x, o); }
/* Both arms are the sf_machine_error.c kernels (the scalar builtin and the
 * Compile opcodes OP_ERF_R / OP_ERFC_R / OP_VERF_R / OP_VERFC_R call the same
 * helpers, so every surface agrees bit for bit). */
static const NDUnaryKernel NDKU_Erf  = { sf_erf_c,  ndk_Erf_r,  true, false, NULL, NULL, false, NULL };
static const NDUnaryKernel NDKU_Erfc = { sf_erfc_c, ndk_Erfc_r, true, false, NULL, NULL, false, NULL };
/* Erf[z0, z1] = erf(z1) - erf(z0): sf_erf2_r / sf_erf2_c, the scalar builtin's
 * helpers.  Erf[x, x] is a genuine exact zero, so the lane check is RANGE. */
static bool ndk_Erf2_c(double are, double aim, double bre, double bim,
                       double* rr, double* ri) {
    if (aim == 0.0 && bim == 0.0) { *ri = 0.0; return sf_erf2_r(are, bre, rr); }
    return sf_erf2_c(are, aim, bre, bim, rr, ri);
}
static const NDBinaryKernel NDKB_Erf = { .cplx = ndk_Erf2_c, .real_closed = true };

/* Bessel J/Y/I/K over real AND complex arrays (real order): the shared
 * dispatch in special_functions/sf_machine_bessel.c, which the scalar builtins
 * call too, so the surfaces agree bit for bit. A real element whose value is
 * complex (BesselJ[1/2, -2.]) declines -> List path. */
static bool ndk_BesselJ_c(double nre, double nim, double zre, double zim, double* rr, double* ri)
{ return sf_bessel_nd(SF_BESSEL_J, nre, nim, zre, zim, rr, ri); }
static bool ndk_BesselY_c(double nre, double nim, double zre, double zim, double* rr, double* ri)
{ return sf_bessel_nd(SF_BESSEL_Y, nre, nim, zre, zim, rr, ri); }
static bool ndk_BesselI_c(double nre, double nim, double zre, double zim, double* rr, double* ri)
{ return sf_bessel_nd(SF_BESSEL_I, nre, nim, zre, zim, rr, ri); }
static bool ndk_BesselK_c(double nre, double nim, double zre, double zim, double* rr, double* ri)
{ return sf_bessel_nd(SF_BESSEL_K, nre, nim, zre, zim, rr, ri); }
static const NDBinaryKernel NDKB_BesselJ = { .cplx = ndk_BesselJ_c, .real_closed = true };
static const NDBinaryKernel NDKB_BesselY = { .cplx = ndk_BesselY_c, .real_closed = true };
static const NDBinaryKernel NDKB_BesselI = { .cplx = ndk_BesselI_c, .real_closed = true };
static const NDBinaryKernel NDKB_BesselK = { .cplx = ndk_BesselK_c, .real_closed = true };
/* StruveH / StruveL over real AND complex arrays (real order): sf_struve_nd,
 * the dispatch the scalar builtins use too, so the surfaces agree bit for bit.
 * A real element whose value is complex (z < 0, non-integer order) declines
 * -> List path. */
static bool ndk_StruveH_c(double nre, double nim, double zre, double zim, double* rr, double* ri)
{ return sf_struve_nd(0, nre, nim, zre, zim, rr, ri); }
static bool ndk_StruveL_c(double nre, double nim, double zre, double zim, double* rr, double* ri)
{ return sf_struve_nd(1, nre, nim, zre, zim, rr, ri); }
static const NDBinaryKernel NDKB_StruveH = { .cplx = ndk_StruveH_c, .real_closed = true };
static const NDBinaryKernel NDKB_StruveL = { .cplx = ndk_StruveL_c, .real_closed = true };

/* FactorialPower[x, n] and FactorialPower[x, n, h]: factorialpower_machine,
 * the scalar builtin's helper.  Real arguments only (a complex element, n = 0
 * and an overflow decline to the List path). */
static bool ndk_FactorialPower_c(double xre, double xim, double nre, double nim,
                                 double* rr, double* ri) {
    if (xim != 0.0 || nim != 0.0) return false;
    *ri = 0.0;
    return factorialpower_machine(xre, nre, 1.0, rr);
}
static const NDBinaryKernel NDKB_FactorialPower = { .cplx = ndk_FactorialPower_c,
  .real_closed = true };
static bool ndk_FactorialPower_n(const double* re, const double* im, size_t n,
                                 double* rr, double* ri) {
    if (n != 3 || im[0] != 0.0 || im[1] != 0.0 || im[2] != 0.0) return false;
    *ri = 0.0;
    return factorialpower_machine(re[0], re[1], re[2], rr);
}
static const NDNaryKernel NDKN_FactorialPower = { ndk_FactorialPower_n, 3, true, 0, 0 };

/* Beta[a, b], real and complex: the Gamma family's kernel (sf_machine_gamma.c),
 * shared with the scalar builtin so the surfaces agree bit for bit. */
static bool ndk_Beta_c(double are, double aim, double bre, double bim,
                       double* rr, double* ri) {
    return sfg_beta_c(are, aim, bre, bim, rr, ri);
}
static const NDBinaryKernel NDKB_Beta = { .cplx = ndk_Beta_c, .real_closed = true };

/* The Legendre elliptic integrals over real arrays, by Carlson's symmetric
 * forms (src/special_functions/elliptic.c). PARAMETER convention m = k^2.
 *
 * Real arguments only: a complex element declines, and so does one outside the
 * real principal domain (m > 1 for the complete forms, or 1 - m Sin[phi]^2 < 0
 * for the incomplete), because there the value is genuinely complex and only the
 * FLINT/Arb path places the branch correctly. Declining ABANDONS the array and
 * the List path answers exactly -- slower, never wrong.
 *
 * EllipticE carries BOTH a unary and a binary kernel, because the head is
 * arity-overloaded: EllipticE[m] is complete and EllipticE[phi, m] incomplete.
 * EllipticPi likewise: a BINARY kernel for the complete form, and an N-ARY one
 * for the incomplete, which the element-wise NDArray layer cannot use (it tops
 * out at arity 2) but Compile[]'s OP_KERNN does -- so registering it is what
 * lowers EllipticPi[n, phi, m] inside Compile[]. Both decline p <= 0, where the
 * value is genuinely complex rather than a real principal value; the builtin's
 * delist fallback keeps the NDArray surface correct there and for arity 3. */
static bool ndk_EllipticK_r(double m, double* o) { return elliptic_machine_k(m, o); }
static bool ndk_EllipticE_r(double m, double* o) { return elliptic_machine_e_complete(m, o); }
/* Complex arms (sf_machine_ellk.c, complex AGM): the same kernels the scalar
 * EllipticK[z] / EllipticE[z] call for a machine-complex z. A REAL buffer keeps
 * real_closed: its real arm declines m > 1 (complex value), which abandons the
 * buffer to the List path, whose scalar call then takes the complex kernel. */
static const NDUnaryKernel NDKU_EllipticK = { sf_machine_ellk_k_c, ndk_EllipticK_r, true, false, NULL, NULL, false, NULL };
static const NDUnaryKernel NDKU_EllipticE = { sf_machine_ellk_e_c, ndk_EllipticE_r, true, false, NULL, NULL, false, NULL };

static bool ndk_EllipticF_c(double pre, double pim, double mre, double mim,
                            double* rr, double* ri) {
    if (pim != 0.0 || mim != 0.0) return false;
    if (!elliptic_machine_f(pre, mre, rr)) return false;
    *ri = 0.0; return isfinite(*rr);
}
static bool ndk_EllipticEInc_c(double pre, double pim, double mre, double mim,
                               double* rr, double* ri) {
    if (pim != 0.0 || mim != 0.0) return false;
    if (!elliptic_machine_e_inc(pre, mre, rr)) return false;
    *ri = 0.0; return isfinite(*rr);
}
static const NDBinaryKernel NDKB_EllipticF = { .cplx = ndk_EllipticF_c, .real_closed = true };
static const NDBinaryKernel NDKB_EllipticE = { .cplx = ndk_EllipticEInc_c, .real_closed = true };

static bool ndk_EllipticPi_c(double nre, double nim, double mre, double mim,
                             double* rr, double* ri) {
    if (nim != 0.0 || mim != 0.0) return false;
    if (!elliptic_machine_pi(nre, mre, rr)) return false;
    *ri = 0.0; return isfinite(*rr);
}
static const NDBinaryKernel NDKB_EllipticPi = { .cplx = ndk_EllipticPi_c, .real_closed = true };

static bool ndk_EllipticPiInc_n(const double* re, const double* im, size_t n,
                                double* rr, double* ri) {
    if (n != 3) return false;
    for (size_t i = 0; i < 3; i++) if (im[i] != 0.0) return false;
    if (!elliptic_machine_pi_inc(re[0], re[1], re[2], rr)) return false;
    *ri = 0.0; return isfinite(*rr);
}
static const NDNaryKernel NDKN_EllipticPi = { ndk_EllipticPiInc_n, 3, true, 0, 0 };

/* Exponential-integral family and friends.  The kernels (sf_machine_expint.c)
 * are the ones the scalar builtins call, so the surfaces agree bit for bit.
 * All are registered real-closed: the `real` function DECLINES (returns false)
 * for an argument whose true value is complex or infinite (Ci/Chi/li of a
 * negative argument, the poles), which abandons the buffer to the List path;
 * a complex buffer goes through the `cplx` kernel. */
static bool ndk_ExpIntegralEi_r(double x, double* o) { return sf_machine_ei(x, o); }
static bool ndk_LogIntegral_r(double x, double* o)   { return sf_machine_li(x, o); }
static bool ndk_SinIntegral_r(double x, double* o)   { return sf_machine_si(x, o); }
static bool ndk_CosIntegral_r(double x, double* o)   { return sf_machine_ci(x, o); }
static bool ndk_SinhIntegral_r(double x, double* o)  { return sf_machine_shi(x, o); }
static bool ndk_CoshIntegral_r(double x, double* o)  { return sf_machine_chi(x, o); }
static bool ndk_Sinc_r(double x, double* o)          { return sf_sinc_r(x, o); }
/* InverseErf/InverseErfc: the piecewise-polynomial kernels (decline at the
 * poles +-1 / 0, 2 and outside the real domain). */
static bool ndk_InverseErf_r(double x, double* o)    { return sf_inverse_erf_r(x, o); }
static bool ndk_InverseErfc_r(double x, double* o)   { return sf_inverse_erfc_r(x, o); }
static const NDUnaryKernel NDKU_ExpIntegralEi = { expintegralei_machine_complex, ndk_ExpIntegralEi_r, true, false, NULL, NULL, false, NULL };
static const NDUnaryKernel NDKU_LogIntegral   = { logintegral_machine_complex, ndk_LogIntegral_r,   true, false, NULL, NULL, false, NULL };
static const NDUnaryKernel NDKU_SinIntegral   = { sinintegral_machine_complex, ndk_SinIntegral_r,   true, false, NULL, NULL, false, NULL };
static const NDUnaryKernel NDKU_CosIntegral   = { cosintegral_machine_complex, ndk_CosIntegral_r,   true, false, NULL, NULL, false, NULL };
static const NDUnaryKernel NDKU_SinhIntegral  = { sinhintegral_machine_complex, ndk_SinhIntegral_r,  true, false, NULL, NULL, false, NULL };
static const NDUnaryKernel NDKU_CoshIntegral  = { coshintegral_machine_complex, ndk_CoshIntegral_r,  true, false, NULL, NULL, false, NULL };
static const NDUnaryKernel NDKU_Sinc          = { sf_sinc_c, ndk_Sinc_r,     true, false, NULL, NULL, false, NULL };
static const NDUnaryKernel NDKU_InverseErf    = { NULL, ndk_InverseErf_r,    true, false, NULL, NULL, false, NULL };
static const NDUnaryKernel NDKU_InverseErfc   = { NULL, ndk_InverseErfc_r,   true, false, NULL, NULL, false, NULL };
/* CubeRoot: Surd[x, 3]'s kernel (src/special_functions/surd.c), real-closed;
 * no complex arm (a non-real element is CubeRoot::preal -> the List path). */
/* RiemannR: the double-double Gram series (src/special_functions/riemannr.c).
 * Not real-closed (x < 0 is complex); the real arm declines x < 1/e, where the
 * alternating series cancels, so such a buffer goes to the List path and the
 * scalar builtin's MPFR route -- the same split the scalar path makes. */
static const NDUnaryKernel NDKU_RiemannR      = { riemannr_machine_complex, sf_riemannr_r, false, false, NULL, NULL, false, NULL };
static const NDUnaryKernel NDKU_CubeRoot      = { NULL, sf_cuberoot_r,       true, false, NULL, NULL, false, NULL };

static bool ndk_Erfi_r(double x, double* o)          { return sf_erfi_r(x, o); }
static bool ndk_ProductLog_r(double x, double* o)    { return sf_machine_productlog(x, o); }
static bool ndk_FresnelC_r(double x, double* o)      { return sf_fresnel_c_r(x, o); }
static bool ndk_FresnelS_r(double x, double* o)      { return sf_fresnel_s_r(x, o); }
static bool ndk_PolyGamma_r(double x, double* o)     { return sfg_digamma(x, o); }
static bool ndk_PolyGamma_u(double xr, double xi, double* rr, double* ri) {
    return sfg_polygamma_c(0, xr, xi, rr, ri);
}
static bool ndk_HarmonicNumber_r(double x, double* o){ return sf_machine_harmonic(x, o); }
static bool ndk_Zeta_r(double x, double* o)          { return sf_machine_zeta(x, o); }
static bool ndk_Fibonacci_r(double x, double* o)     { return sf_machine_fibonacci(x, o); }
static bool ndk_LucasL_r(double x, double* o)        { return sf_machine_lucasl(x, o); }
static const NDUnaryKernel NDKU_Erfi           = { sf_erfi_c, ndk_Erfi_r,      true, false, NULL, NULL, false, NULL };
static const NDUnaryKernel NDKU_ProductLog     = { sf_machine_productlog_c, ndk_ProductLog_r, true, false, NULL, NULL, false, NULL };
/* ProductLog[k, z]: sf_machine_productlog_k, the scalar builtin's helper.
 * Real-closed: a real pair whose value is complex (z < -1/e, k != 0 off W_{-1}'s
 * segment) declines and the List path answers it, complex, as the scalar does. */
static bool ndk_ProductLog2_c(double kre, double kim, double zre, double zim,
                              double* rr, double* ri) {
    if (kim != 0.0) return false;
    if (!sf_machine_productlog_k(kre, zre, zim, rr, ri)) return false;
    return !(zim == 0.0 && *ri != 0.0);
}
static const NDBinaryKernel NDKB_ProductLog = { .cplx = ndk_ProductLog2_c, .real_closed = true };
static const NDUnaryKernel NDKU_FresnelC       = { sf_fresnel_c_c, ndk_FresnelC_r, true, false, NULL, NULL, false, NULL };
static const NDUnaryKernel NDKU_FresnelS       = { sf_fresnel_s_c, ndk_FresnelS_r, true, false, NULL, NULL, false, NULL };
static const NDUnaryKernel NDKU_PolyGamma      = { ndk_PolyGamma_u, ndk_PolyGamma_r, true, false, NULL, NULL, false, NULL };
static const NDUnaryKernel NDKU_HarmonicNumber = { NULL, ndk_HarmonicNumber_r, true, false, NULL, NULL, false, NULL };
/* JacobiZeta[phi, m] (real) and CarlsonRF[x, y, z] (real and complex): the
 * scalar builtins' helpers.  R_F of a negative or complex argument is complex,
 * so CarlsonRF is not real-closed. */
static bool ndk_JacobiZeta_c(double pre, double pim, double mre, double mim,
                             double* rr, double* ri) {
    if (pim != 0.0 || mim != 0.0) return false;
    *ri = 0.0;
    return sf_machine_jacobi_zeta(pre, mre, rr);
}
static const NDBinaryKernel NDKB_JacobiZeta = { .cplx = ndk_JacobiZeta_c, .real_closed = true };
static bool ndk_CarlsonRF_n(const double* re, const double* im, size_t n,
                            double* rr, double* ri) {
    if (n != 3) return false;
    return sf_machine_carlson_rf(re[0], im[0], re[1], im[1], re[2], im[2], rr, ri);
}
static const NDNaryKernel NDKN_CarlsonRF = { ndk_CarlsonRF_n, 3, false, 0, 0 };

/* StieltjesGamma[n, a]: sf_machine_stieltjes, the scalar builtin's helper.
 * Real a > 0 and an integer order only; anything else declines to the List
 * path (StieltjesGamma::intnm, the poles, a complex value from arb). */
static bool ndk_StieltjesGamma_c(double nre, double nim, double are, double aim,
                                 double* rr, double* ri) {
    if (nim != 0.0 || aim != 0.0) return false;
    *ri = 0.0;
    return sf_machine_stieltjes(nre, are, rr);
}
/* a0_exact_int: StieltjesGamma[1., a] is StieltjesGamma::intnm, so the index
 * must arrive as an exact Integer (a broadcast scalar; Compile[]: _Integer). */
static const NDBinaryKernel NDKB_StieltjesGamma = { .cplx = ndk_StieltjesGamma_c,
  .real_closed = true, .a0_exact_int = true };
/* HarmonicNumber[n, r]: sf_machine_harmonic2, the scalar builtin's helper.
 * Real (n, r) only; a complex element or n <= -1 declines to the List path. */
static bool ndk_HarmonicNumber2_c(double nre, double nim, double rre, double rim,
                                  double* rr, double* ri) {
    if (nim != 0.0 || rim != 0.0) return false;
    *ri = 0.0;
    return sf_machine_harmonic2(nre, rre, rr);
}
static const NDBinaryKernel NDKB_HarmonicNumber = { .cplx = ndk_HarmonicNumber2_c,
  .real_closed = true };
/* Zeta's complex arm: the same sf_zeta_c the scalar builtin calls. */
static bool ndk_Zeta_c(double sr, double si, double* rr, double* ri) { return sf_zeta_c(sr, si, rr, ri); }
static const NDUnaryKernel NDKU_Zeta           = { ndk_Zeta_c, ndk_Zeta_r,     true, false, NULL, NULL, false, NULL };
/* RiemannSiegelZ / RiemannSiegelTheta: the scalar builtins' machine helpers
 * (arb at a 53-bit target), real and complex arms. */
static bool ndk_RSZ_c(double a, double b, double* r, double* i) { return sf_machine_riemann_siegel_z_c(a, b, r, i); }
static bool ndk_RST_c(double a, double b, double* r, double* i) { return sf_machine_riemann_siegel_theta_c(a, b, r, i); }
static const NDUnaryKernel NDKU_RiemannSiegelZ     = { ndk_RSZ_c, sf_machine_riemann_siegel_z,     true, false, NULL, NULL, false, NULL };
static const NDUnaryKernel NDKU_RiemannSiegelTheta = { ndk_RST_c, sf_machine_riemann_siegel_theta, true, false, NULL, NULL, false, NULL };
static const NDUnaryKernel NDKU_Fibonacci      = { NULL, ndk_Fibonacci_r,      true, false, NULL, NULL, false, NULL };
static const NDUnaryKernel NDKU_LucasL         = { NULL, ndk_LucasL_r,         true, false, NULL, NULL, false, NULL };
/* Fibonacci[n, x] / LucasL[n, x]: the polynomials, through the helpers the
 * scalar builtins call (sf_machine_fibonacci_poly / sf_machine_lucas_poly), so
 * the surfaces agree bit for bit.  Real (n, x) only: a complex element
 * declines and the List path answers it, as the scalar does. */
static bool ndk_FibonacciPoly_c(double nre, double nim, double xre, double xim,
                                double* rr, double* ri) {
    if (nim != 0.0 || xim != 0.0) return false;
    *ri = 0.0;
    return sf_machine_fibonacci_poly(nre, xre, rr);
}
static bool ndk_LucasPoly_c(double nre, double nim, double xre, double xim,
                            double* rr, double* ri) {
    if (nim != 0.0 || xim != 0.0) return false;
    *ri = 0.0;
    return sf_machine_lucas_poly(nre, xre, rr);
}
static const NDBinaryKernel NDKB_Fibonacci = { .cplx = ndk_FibonacciPoly_c, .real_closed = true };
static const NDBinaryKernel NDKB_LucasL    = { .cplx = ndk_LucasPoly_c, .real_closed = true };
/* Airy: real and complex arms of the shared kernels (sf_machine_bessel.c). */
static bool ndk_AiryAi_c(double a, double b, double* r, double* i)      { return sf_airy_nd(SF_AIRY_AI, a, b, r, i); }
static bool ndk_AiryBi_c(double a, double b, double* r, double* i)      { return sf_airy_nd(SF_AIRY_BI, a, b, r, i); }
static bool ndk_AiryAiPrime_c(double a, double b, double* r, double* i) { return sf_airy_nd(SF_AIRY_AIP, a, b, r, i); }
static bool ndk_AiryBiPrime_c(double a, double b, double* r, double* i) { return sf_airy_nd(SF_AIRY_BIP, a, b, r, i); }
static const NDUnaryKernel NDKU_AiryAi      = { ndk_AiryAi_c,      sf_airy_ai_r,  true, false, NULL, NULL, false, NULL };
static const NDUnaryKernel NDKU_AiryBi      = { ndk_AiryBi_c,      sf_airy_bi_r,  true, false, NULL, NULL, false, NULL };
static const NDUnaryKernel NDKU_AiryAiPrime = { ndk_AiryAiPrime_c, sf_airy_aip_r, true, false, NULL, NULL, false, NULL };
static const NDUnaryKernel NDKU_AiryBiPrime = { ndk_AiryBiPrime_c, sf_airy_bip_r, true, false, NULL, NULL, false, NULL };

/* PolyGamma[n, x] and HurwitzZeta[s, a].  PolyGamma matters as a BINARY kernel
 * even when written unary: the evaluator canonicalises PolyGamma[x] to
 * PolyGamma[0, x] before anything downstream sees it. */
/* Integer order n, real or complex x: the Gamma family's kernel. */
static bool ndk_PolyGamma_c(double nre, double nim, double xre, double xim,
                            double* rr, double* ri) {
    if (nim != 0.0) return false;
    if (nre != floor(nre)) {                     /* fractional order: the scalar's helper */
        if (xim != 0.0) return false;
        *ri = 0.0;
        return sf_machine_polygamma_frac(nre, xre, rr);
    }
    if (nre < 0.0 || nre > (double)SFG_POLYGAMMA_MAX_N) return false;
    return sfg_polygamma_c((int)nre, xre, xim, rr, ri);
}
/* HurwitzZeta: real and complex arms are both sf_hurwitz_c (which hands an
 * all-real call to the real kernel), exactly as the scalar builtin does. */
static bool ndk_HurwitzZeta_c(double sre, double sim, double are, double aim,
                              double* rr, double* ri) {
    return sf_hurwitz_c(sre, sim, are, aim, rr, ri);
}
/* Zeta[s, a]: sf_zeta2_c, the symmetric convention the scalar builtin uses
 * (it differs from HurwitzZeta for a <= 0). */
static bool ndk_Zeta2_c(double sre, double sim, double are, double aim,
                        double* rr, double* ri) {
    return sf_zeta2_c(sre, sim, are, aim, rr, ri);
}
static bool ndk_Pochhammer_c(double are, double aim, double nre, double nim,
                             double* rr, double* ri) {
    return sfg_pochhammer_c(are, aim, nre, nim, rr, ri);
}
static bool ndk_Binomial_c(double nre, double nim, double kre, double kim,
                           double* rr, double* ri) {
    if (nim != 0.0 || kim != 0.0) return false;
    double v; if (!sf_machine_binomial(nre, kre, &v)) return false;
    *rr = v; *ri = 0.0; return true;
}
/* LegendreP / LegendreQ: the shared real + complex helpers of
 * sf_machine_plog.c (the scalar builtins call the same ones).  Registered
 * real_closed, so a REAL element whose value leaves the real axis -- LegendreQ
 * at a real |x| > 1 -- must DECLINE here rather than have its imaginary part
 * dropped; the List path then answers it (complex) exactly as the scalar does. */
static bool ndk_LegendreP_c(double nre, double nim, double xre, double xim,
                            double* rr, double* ri) {
    if (nim != 0.0) return false;
    if (xim == 0.0 && nre >= 0.0) {          /* the real hot path, one call deep */
        if (!sf_machine_legendre_p(nre, xre, rr)) return false;
        *ri = 0.0; return true;
    }
    return sf_machine_legendre_p_c(nre, xre, xim, rr, ri);
}
static bool ndk_LegendreQ_c(double nre, double nim, double xre, double xim,
                            double* rr, double* ri) {
    if (nim != 0.0) return false;
    if (xim == 0.0) {
        if (!sf_machine_legendre_q(nre, xre, rr)) return false;   /* |x| >= 1 declines */
        *ri = 0.0; return true;
    }
    return sf_machine_legendre_q_c(nre, xre, xim, rr, ri);
}
static const NDBinaryKernel NDKB_Pochhammer = { .cplx = ndk_Pochhammer_c, .real_closed = true };
static const NDBinaryKernel NDKB_Binomial   = { .cplx = ndk_Binomial_c, .real_closed = true };
static const NDBinaryKernel NDKB_LegendreP  = { .cplx = ndk_LegendreP_c, .real_closed = true };
static const NDBinaryKernel NDKB_LegendreQ  = { .cplx = ndk_LegendreQ_c, .real_closed = true };

/* ExpIntegralE[n, z]: integer order n >= 0 (sf_machine_expint.c, the kernels
 * the scalar builtin calls). Real x > 0 stays real; complex z, and real x < 0
 * (complex-valued), go through the complex kernel. Registered real-closed, so a
 * real buffer holding an x < 0 abandons to the List path, which answers it. */
static bool ndk_ExpIntegralE_c(double nre, double nim, double xre, double xim,
                               double* rr, double* ri) {
    if (nim != 0.0) return false;
    if (xim == 0.0) {
        double v;
        if (sf_machine_expn(nre, xre, &v)) { *rr = v; *ri = 0.0; return true; }
        if (xre >= 0.0) return false;            /* x = 0: exact 1/(n-1) or pole */
    }
    return sf_machine_expn_c(nre, xre, xim, rr, ri);
}
/* Escaping, not real-closed: for a real x < 0 the value is complex (the
 * principal branch of E_n on the negative axis, ExpIntegralE[7., -1.5] =
 * 1.1236 - 0.0497 I), and a real-closed registration dropped that imaginary
 * part on the packed / NDArray / Compile surfaces (numeric-tower review, the G2
 * class, found by check-machine-boundary's ordinary probes). */
static const NDBinaryKernel NDKB_ExpIntegralE = { .cplx = ndk_ExpIntegralE_c };

/* Anger-Weber and Kelvin: (nu, z) shims over the shared machine helpers of
 * special_functions/sf_machine_angerkelvin.c, which the scalar builtins call
 * too -- so scalar, packed, NDArray and Compile[] agree bit for bit. AngerJ and
 * WeberE have a machine COMPLEX arm (real order, complex z; a real z gives the
 * real kernel's answer), and a three-argument n-ary kernel for the associated
 * functions AngerJ[nu, mu, z] / WeberE[nu, mu, z]. The Kelvin kernels decline
 * where the value is complex (-> List path -> arb). The Kelvin unary kernels
 * are the order-0 one-argument forms KelvinBer[x], ... */
static bool ndk_AngerJ_c(double nre, double nim, double zre, double zim, double* rr, double* ri) {
    return sf_machine_anger_weber_c(0, nre, nim, zre, zim, rr, ri);
}
static bool ndk_WeberE_c(double nre, double nim, double zre, double zim, double* rr, double* ri) {
    return sf_machine_anger_weber_c(1, nre, nim, zre, zim, rr, ri);
}
static const NDBinaryKernel NDKB_AngerJ = { .cplx = ndk_AngerJ_c, .real_closed = true };
static const NDBinaryKernel NDKB_WeberE = { .cplx = ndk_WeberE_c, .real_closed = true };
static bool ndk_AngerJ_n(const double* re, const double* im, size_t n, double* rr, double* ri) {
    if (n != 3) return false;
    return sf_machine_anger_weber3_c(0, re[0], im[0], re[1], im[1], re[2], im[2], rr, ri);
}
static bool ndk_WeberE_n(const double* re, const double* im, size_t n, double* rr, double* ri) {
    if (n != 3) return false;
    return sf_machine_anger_weber3_c(1, re[0], im[0], re[1], im[1], re[2], im[2], rr, ri);
}
static const NDNaryKernel NDKN_AngerJ = { ndk_AngerJ_n, 3, true, 0, 0 };
static const NDNaryKernel NDKN_WeberE = { ndk_WeberE_n, 3, true, 0, 0 };
static bool ndk_ber_r(double nu, double x, double* o) { return sf_machine_kelvin(0, nu, x, o); }
static bool ndk_bei_r(double nu, double x, double* o) { return sf_machine_kelvin(1, nu, x, o); }
static bool ndk_ker_r(double nu, double x, double* o) { return sf_machine_kelvin(2, nu, x, o); }
static bool ndk_kei_r(double nu, double x, double* o) { return sf_machine_kelvin(3, nu, x, o); }
#define NDK_KELVIN0(NAME, W)                                                   \
static bool ndk_##NAME##0_r(double x, double* o) { return sf_machine_kelvin(W, 0.0, x, o); } \
static bool ndk_##NAME##0_c(double re, double im, double* ore, double* oim) {  \
    if (im != 0.0) return false;                                               \
    if (!sf_machine_kelvin(W, 0.0, re, ore)) return false;                     \
    *oim = 0.0; return true;                                                   \
}                                                                              \
static const NDUnaryKernel NDKU_##NAME = { ndk_##NAME##0_c, ndk_##NAME##0_r, true, false, NULL, NULL, false, NULL };
NDK_KELVIN0(KelvinBer, 0)
NDK_KELVIN0(KelvinBei, 1)
NDK_KELVIN0(KelvinKer, 2)
NDK_KELVIN0(KelvinKei, 3)
#undef NDK_KELVIN0

#define NDK_BIN2(NAME, FN)                                                     \
static bool ndk_##NAME##_c(double are, double aim, double bre, double bim,     \
                           double* rr, double* ri) {                           \
    if (aim != 0.0 || bim != 0.0) return false;                                \
    double v; if (!FN(are, bre, &v)) return false;                             \
    *rr = v; *ri = 0.0; return true;                                           \
}                                                                              \
static const NDBinaryKernel NDKB_##NAME = { .cplx = ndk_##NAME##_c, .real_closed = true };
NDK_BIN2(QPochhammer,       sf_machine_qpochhammer)
NDK_BIN2(KelvinBer,         ndk_ber_r)
NDK_BIN2(KelvinBei,         ndk_bei_r)
NDK_BIN2(KelvinKer,         ndk_ker_r)
NDK_BIN2(KelvinKei,         ndk_kei_r)
NDK_BIN2(Surd,              sf_surd_r)          /* Surd[x, n]: real root, integer n */
NDK_BIN2(BesselJZero,       sf_bessel_j_zero_r) /* BesselJZero[n, k]: real n, integer k */
NDK_BIN2(BesselYZero,       sf_bessel_y_zero_r) /* BesselYZero[n, k]: real n >= 0 */
NDK_BIN2(MathieuCharacteristicA, sf_mathieu_char_a_r) /* real r, real q */
NDK_BIN2(MathieuCharacteristicB, sf_mathieu_char_b_r)
/* MathieuCharacteristicExponent[a, q]: complex in both slots, and a real pair
 * leaves the reals in an instability band (r + I t), so not real-closed. */
static bool ndk_MathieuCharacteristicExponent_c(double are, double aim, double bre, double bim,
                                                double* rr, double* ri) {
    return sf_mathieu_exponent(are, aim, bre, bim, rr, ri);
}
static const NDBinaryKernel NDKB_MathieuCharacteristicExponent =
    { .cplx = ndk_MathieuCharacteristicExponent_c };
#undef NDK_BIN2

/* PolyLog[s, z]: written out because it has a machine COMPLEX arm. A wholly
 * real element uses the real kernel and DECLINES where the value leaves the
 * real axis (z > 1), since the descriptor is real_closed; a complex element
 * uses sf_polylog_c. Same helpers as the scalar builtin. */
static bool ndk_PolyLog_c(double sre, double sim, double zre, double zim,
                          double* rr, double* ri) {
    if (sim == 0.0 && zim == 0.0) {
        double v; if (!sf_machine_polylog(sre, zre, &v)) return false;
        *rr = v; *ri = 0.0; return true;
    }
    return sf_polylog_c(sre, sim, zre, zim, rr, ri);
}
static const NDBinaryKernel NDKB_PolyLog = { .cplx = ndk_PolyLog_c, .real_closed = true };
/* Hypergeometric0F1[b, z]: written out (not NDK_BIN2) for its machine COMPLEX
 * arm -- a complex z or b goes to sf_machine_hyper0f1_c instead of declining, so
 * a complex buffer computes on the buffer. Same helpers as the scalar builtin. */
static bool ndk_hyp0f1(int reg, double are, double aim, double bre, double bim,
                       double* ore, double* oim) {
    double b[1] = { are }, bi[1] = { aim };
    bool cx = aim != 0.0 || bim != 0.0, is_c;
    if (!sf_hyp_pfq_point(NULL, NULL, 0, b, bi, 1, bre, bim, bim != 0.0, reg,
                          ore, oim, &is_c)) return false;
    if (!cx) *oim = 0.0;
    return true;
}
static bool ndk_Hypergeometric0F1_c(double are, double aim, double bre, double bim,
                                    double* ore, double* oim) {
    return ndk_hyp0f1(0, are, aim, bre, bim, ore, oim);
}
static bool ndk_Hypergeometric0F1Regularized_c(double are, double aim, double bre,
                                               double bim, double* ore, double* oim) {
    return ndk_hyp0f1(1, are, aim, bre, bim, ore, oim);
}
/* grain: the hypergeometric kernels cost 0.1-10 us an element, so a buffer
 * map threads at a few hundred elements a worker (NDBinaryKernel.grain) */
#define NDK_HYP_GRAIN 256
static const NDBinaryKernel NDKB_Hypergeometric0F1 =
    { .cplx = ndk_Hypergeometric0F1_c, .real_closed = true, .grain = NDK_HYP_GRAIN };
static const NDBinaryKernel NDKB_Hypergeometric0F1Regularized =
    { .cplx = ndk_Hypergeometric0F1Regularized_c, .real_closed = true,
      .grain = NDK_HYP_GRAIN };

/* ChebyshevT and ChebyshevU are written out rather than generated by NDK_BIN2
 * because each has a machine COMPLEX arm as well (the generated form declines
 * all complex input). The order `a` must still be a real integer; the argument
 * `b` may be complex, so a packed/visible complex buffer computes on the buffer
 * instead of materialising to the scalar path. Same raw-double helpers as the
 * scalar dispatch, so the surfaces agree bit-for-bit. */
static bool ndk_ChebyshevT_c(double are, double aim, double bre, double bim,
                             double* ore, double* oim) {
    if (aim != 0.0) return false;                 /* order must be a real integer */
    if (bim == 0.0) {                              /* real argument */
        double v; if (!sf_machine_chebyshev_t(are, bre, &v)) return false;
        *ore = v; *oim = 0.0; return true;
    }
    return sf_machine_chebyshev_t_c(are, bre, bim, ore, oim);   /* complex argument */
}
static const NDBinaryKernel NDKB_ChebyshevT = { .cplx = ndk_ChebyshevT_c, .real_closed = true };

static bool ndk_ChebyshevU_c(double are, double aim, double bre, double bim,
                             double* ore, double* oim) {
    if (aim != 0.0) return false;                 /* order must be a real integer */
    if (bim == 0.0) {                              /* real argument */
        double v; if (!sf_machine_chebyshev_u(are, bre, &v)) return false;
        *ore = v; *oim = 0.0; return true;
    }
    return sf_machine_chebyshev_u_c(are, bre, bim, ore, oim);   /* complex argument */
}
static const NDBinaryKernel NDKB_ChebyshevU = { .cplx = ndk_ChebyshevU_c, .real_closed = true };

/* HermiteH[n, x] (physicists'). Hand-written rather than via NDK_BIN2 because it
 * carries a machine COMPLEX arm: the order `a` must be a real integer, but the
 * argument `b` = x may be complex, so a packed/visible complex buffer computes
 * on the buffer. Same raw-double helpers as the scalar dispatch, so the surfaces
 * agree bit-for-bit. */
static bool ndk_HermiteH_c(double are, double aim, double bre, double bim,
                           double* ore, double* oim) {
    if (aim != 0.0) return false;                 /* order must be a real integer */
    if (bim == 0.0) {                              /* real argument */
        double v; if (!sf_machine_hermite_h(are, bre, &v)) return false;
        *ore = v; *oim = 0.0; return true;
    }
    return sf_machine_hermite_h_c(are, bre, bim, ore, oim);   /* complex argument */
}
static const NDBinaryKernel NDKB_HermiteH = { .cplx = ndk_HermiteH_c, .real_closed = true };

/* ParabolicCylinderD[nu, z], real or complex order and argument, through
 * sf_machine_pcfd / sf_machine_pcfd_cc -- the scalar builtin's machine helpers,
 * so the surfaces agree bit for bit. Declines only a value outside the normal
 * double range (the buffer is then delisted and the MPFR path answers). */
static bool ndk_ParabolicCylinderD_c(double are, double aim, double bre, double bim,
                                     double* ore, double* oim) {
    if (aim != 0.0) return sf_machine_pcfd_cc(are, aim, bre, bim, ore, oim);
    if (bim == 0.0) {
        double v; if (!sf_machine_pcfd(are, bre, &v)) return false;
        *ore = v; *oim = 0.0; return true;
    }
    return sf_machine_pcfd_c(are, bre, bim, ore, oim);
}
static const NDBinaryKernel NDKB_ParabolicCylinderD = { .cplx = ndk_ParabolicCylinderD_c,
  .real_closed = true };

/* Cyclotomic[n, x]: the product formula in scaled doubles (cyclotomic.c),
 * real or complex x, shared with the scalar builtin and Compile[]. The index n
 * must be an exact Integer (Cyclotomic[2., x] is Cyclotomic::intnm), hence
 * a0_exact_int; it reaches the kernel as a double, exact to 2^53. An int64
 * buffer takes the exact arm (cyclo_exact_i64), which declines -- to the List
 * path's GMP answer -- for a value past int64. An exact 0 is a genuine value
 * (Cyclotomic[1, 1.]), so the lanes are checked for range only. */
static bool ndk_Cyclotomic_c(double are, double aim, double bre, double bim,
                             double* ore, double* oim) {
    if (aim != 0.0 || are != floor(are) || are < 0.0 || are > 9007199254740992.0)
        return false;
    int64_t n = (int64_t)are;
    if (bim == 0.0) {
        double v; if (!cyclo_machine_r(n, bre, &v)) return false;
        *ore = v; *oim = 0.0; return true;
    }
    return cyclo_machine_c(n, bre, bim, ore, oim);
}
static bool ndk_Cyclotomic_ii(int64_t n, int64_t x, int64_t* out) {
    return cyclo_exact_i64(n, x, out);
}
static const NDBinaryKernel NDKB_Cyclotomic = { .cplx = ndk_Cyclotomic_c, .real_closed = true,
  .to_int_i = ndk_Cyclotomic_ii, .to_int = true, .a0_exact_int = true };

/* GegenbauerC[n, z] = 2 ChebyshevT[n, z]/n: sf_machine_gegenbauer2_c, the
 * scalar builtin's helper. Complex beyond z = -1 for a non-integer n, so not
 * real-closed. */
static bool ndk_GegenbauerC_c(double are, double aim, double bre, double bim,
                              double* ore, double* oim) {
    return sf_machine_gegenbauer2_c(are, aim, bre, bim, ore, oim);
}
static const NDBinaryKernel NDKB_GegenbauerC = { .cplx = ndk_GegenbauerC_c };

/* The Jacobi elliptic family (JacobiSN ... JacobiSD, JacobiAmplitude,
 * InverseJacobiSN / CN / DN): (u, m) with real or complex parts, through
 * sf_machine_jacobi -- the scalar builtins' helper, so the surfaces agree bit
 * for bit. Real u and m give a real value (InverseJacobiSN / CN decline where
 * theirs is complex, and the List path answers).
 *
 * InverseJacobiDN is the exception, so it is registered escaping (not
 * real-closed): for real 0 <= v < Sqrt[1 - m], 0 < m < 1, the helper returns
 * the complex branch K + i y. A real-closed registration wrote that into a
 * real buffer and dropped y (numeric-tower review G2: packed
 * InverseJacobiDN[{0.3, 0.5}, 1.*^-10] was {1.5708, 1.5708}, the scalar
 * 1.5708 + 12.35 I). The escaping map computes complex and narrows to real
 * only when every element is real. */
#define NDK_JAC_KERNEL(NAME, CODE, REAL_CLOSED)                                   \
    static bool ndk_##NAME##_c(double are, double aim, double bre, double bim,    \
                               double* ore, double* oim) {                        \
        return sf_machine_jacobi(CODE, are, aim, bre, bim, ore, oim);              \
    }                                                                             \
    static const NDBinaryKernel NDKB_##NAME = { .cplx = ndk_##NAME##_c, .real_closed = REAL_CLOSED };
#define NDK_JAC(NAME, CODE) NDK_JAC_KERNEL(NAME, CODE, true)
NDK_JAC(JacobiSN, JAC_SN) NDK_JAC(JacobiCN, JAC_CN) NDK_JAC(JacobiDN, JAC_DN)
NDK_JAC(JacobiCD, JAC_CD) NDK_JAC(JacobiCS, JAC_CS) NDK_JAC(JacobiDC, JAC_DC)
NDK_JAC(JacobiDS, JAC_DS) NDK_JAC(JacobiNC, JAC_NC) NDK_JAC(JacobiND, JAC_ND)
NDK_JAC(JacobiNS, JAC_NS) NDK_JAC(JacobiSC, JAC_SC) NDK_JAC(JacobiSD, JAC_SD)
NDK_JAC(JacobiAmplitude, JAC_AM) NDK_JAC(InverseJacobiSN, JAC_ISN)
NDK_JAC(InverseJacobiCN, JAC_ICN) NDK_JAC_KERNEL(InverseJacobiDN, JAC_IDN, false)

/* HankelH1/H2 and the spherical Bessel family, (order, z) with real or complex
 * parts, through sf_machine_hankel_sph -- the scalar builtins' helper. The
 * Hankel functions are complex for real input, and j, y go complex for a
 * non-integer order below 0, so none is real-closed. */
#define NDK_HS(NAME, CODE)                                                        \
    static bool ndk_##NAME##_c(double are, double aim, double bre, double bim,    \
                               double* ore, double* oim) {                        \
        return sf_machine_hankel_sph(CODE, are, aim, bre, bim, ore, oim);          \
    }                                                                             \
    static const NDBinaryKernel NDKB_##NAME = { .cplx = ndk_##NAME##_c };
NDK_HS(HankelH1, HS_H1) NDK_HS(HankelH2, HS_H2)
NDK_HS(SphericalHankelH1, HS_SH1) NDK_HS(SphericalHankelH2, HS_SH2)
/* j and y are real on real input except for a non-integer order below 0: real-
 * closed (so the threaded real lane runs), declining such an element -- the
 * List path then answers it complex. */
#define NDK_HSR(NAME, CODE)                                                       \
    static bool ndk_##NAME##_c(double are, double aim, double bre, double bim,    \
                               double* ore, double* oim) {                        \
        if (!sf_machine_hankel_sph(CODE, are, aim, bre, bim, ore, oim)) return false; \
        return !(aim == 0.0 && bim == 0.0 && *oim != 0.0);                        \
    }                                                                             \
    static const NDBinaryKernel NDKB_##NAME = { .cplx = ndk_##NAME##_c, .real_closed = true };
NDK_HSR(SphericalBesselJ, HS_SJ) NDK_HSR(SphericalBesselY, HS_SY)

/* LaguerreL[n, x] (ordinary Laguerre, a = 0). Hand-written rather than via
 * NDK_BIN2 because it carries a machine COMPLEX arm: the order `a` (here the
 * polynomial degree n) must be a real integer, but the argument `b` = x may be
 * complex, so a packed/visible complex buffer computes on the buffer. Same
 * raw-double helpers as the scalar dispatch, so the surfaces agree bit-for-bit.
 * (The generalized LaguerreL[n, a, x] uses the 3-arg N-ary kernel below.) */
static bool ndk_LaguerreL_c(double are, double aim, double bre, double bim,
                            double* ore, double* oim) {
    if (aim != 0.0) return false;                 /* order must be a real integer */
    if (bim == 0.0) {                              /* real argument */
        double v; if (!sf_machine_laguerre_l(are, bre, &v)) return false;
        *ore = v; *oim = 0.0; return true;
    }
    return sf_machine_laguerre_l_c(are, bre, bim, ore, oim);   /* complex argument */
}
static const NDBinaryKernel NDKB_LaguerreL = { .cplx = ndk_LaguerreL_c, .real_closed = true };

/* N-ary kernels: arity >= 3, which the unary/binary descriptors cannot express.
 * Consumed by the Compile[] VM; the NDArray element-wise path still degrades for
 * these heads, since "one array plus broadcast scalars" is a different question. */
static bool ndk_LerchPhi_n(const double* re, const double* im, size_t n,
                           double* rr, double* ri) {
    if (n != 3) return false;
    /* sf_lerch_c hands an all-real call to sf_machine_lerchphi, as the scalar
     * builtin does. */
    return sf_lerch_c(re[0], im[0], re[1], im[1], re[2], im[2], rr, ri);
}
/* The hypergeometric n-ary kernels: a real arm (real result, the Compile[] real
 * VM) and, when any argument has an imaginary part, the machine-complex twin
 * (sf_machine_hyper.h). Real arguments never take the complex arm -- a real
 * 2F1 on its cut z > 1 declines here rather than handing a complex value to a
 * real-typed consumer. */
static bool ndk_any_im(const double* im, size_t n) {
    for (size_t i = 0; i < n; i++) if (im[i] != 0.0) return true;
    return false;
}
/* p upper parameters, q lower, then z, as (re, im) slices -- through
 * sf_hyp_pfq_point, the scalar builtins' helper (double kernel, certified arb
 * fallback), so every surface agrees bit-for-bit. A real call whose value is
 * complex (a 2F1 on its cut) declines: the real VM cannot hold it. */
static bool ndk_hyp_point(size_t p, size_t q, int reg, const double* re, const double* im,
                          double* rr, double* ri) {
    bool zc = im[p + q] != 0.0, cx = ndk_any_im(im, p + q + 1), is_c;
    if (!sf_hyp_pfq_point(re, im, p, re + p, im + p, q, re[p + q], im[p + q], zc, reg,
                          rr, ri, &is_c)) return false;
    if (!cx && is_c) return false;
    if (!cx) *ri = 0.0;
    return true;
}
static bool ndk_Hyper1F1_n(const double* re, const double* im, size_t n,
                           double* rr, double* ri) {
    if (n != 3) return false;
    return ndk_hyp_point(1, 1, 0, re, im, rr, ri);
}
static bool ndk_Hyper2F1_n(const double* re, const double* im, size_t n,
                           double* rr, double* ri) {
    if (n != 4) return false;
    return ndk_hyp_point(2, 1, 0, re, im, rr, ri);
}
static bool ndk_Hyper1F1Reg_n(const double* re, const double* im, size_t n,
                              double* rr, double* ri) {
    if (n != 3) return false;
    return ndk_hyp_point(1, 1, 1, re, im, rr, ri);
}
static bool ndk_Hyper2F1Reg_n(const double* re, const double* im, size_t n,
                              double* rr, double* ri) {
    if (n != 4) return false;
    return ndk_hyp_point(2, 1, 1, re, im, rr, ri);
}
/* Generalized LaguerreL[n, a, x]: re[0] = n, re[1] = a, re[2] = x. Real only
 * (the Compile VM consumes it); a complex argument falls to the interpreter. */
static bool ndk_LaguerreL_n(const double* re, const double* im, size_t n,
                            double* rr, double* ri) {
    if (n != 3 || im[0] || im[1] || im[2]) return false;
    double v; if (!sf_machine_laguerre_l_assoc(re[0], re[1], re[2], &v)) return false;
    *rr = v; *ri = 0.0; return true;
}
/* JacobiP[n, a, b, x]: re[0..3] = n, a, b, x. Real n, a, b; x real or complex,
 * through sf_machine_jacobi_p[_c] -- the scalar builtin's machine helper. */
static bool ndk_JacobiP_n(const double* re, const double* im, size_t n,
                          double* rr, double* ri) {
    if (n != 4 || im[0] || im[1] || im[2]) return false;
    if (im[3] != 0.0) return sf_machine_jacobi_p_c(re[0], re[1], re[2], re[3], im[3], rr, ri);
    double v; if (!sf_machine_jacobi_p(re[0], re[1], re[2], re[3], &v)) return false;
    *rr = v; *ri = 0.0; return true;
}
/* WhittakerM[k, m, z]: re[0] = k, re[1] = m, re[2] = z. Real only (the Compile VM
 * consumes it); a complex argument falls to the interpreter. */
static bool ndk_WhittakerM_n(const double* re, const double* im, size_t n,
                             double* rr, double* ri) {
    if (n != 3 || im[0] || im[1]) return false;
    if (im[2] != 0.0) return sf_machine_whittaker_m_c(re[0], re[1], re[2], im[2], rr, ri);
    double v; if (!sf_machine_whittaker_m(re[0], re[1], re[2], &v)) return false;
    *rr = v; *ri = 0.0; return true;
}
/* MathieuC / MathieuCPrime [a, q, z]: complex in every slot. A real call can
 * have a purely imaginary value (an instability band); the kernel returns it
 * whole -- ndarray_map_nary widens the output buffer to complex, and the
 * Compile VM's real-slot KERNN hands such a call to the interpreter (oi != 0),
 * so the imaginary part is never dropped. The plan cache behind
 * sf_machine_mathieu is thread-local, so nd_parallel_for may split the map. */
static bool ndk_mathieu_n(int deriv, const double* re, const double* im, size_t n,
                          double* rr, double* ri) {
    if (n != 3) return false;
    return sf_machine_mathieu(deriv, re[0], im[0], re[1], im[1], re[2], im[2], rr, ri);
}
static bool ndk_MathieuC_n(const double* re, const double* im, size_t n,
                           double* rr, double* ri) {
    return ndk_mathieu_n(0, re, im, n, rr, ri);
}
static bool ndk_MathieuCPrime_n(const double* re, const double* im, size_t n,
                                double* rr, double* ri) {
    return ndk_mathieu_n(1, re, im, n, rr, ri);
}
/* MathieuS / MathieuSPrime: the odd twins, the same plan cache. */
static bool ndk_MathieuS_n(const double* re, const double* im, size_t n,
                           double* rr, double* ri) {
    if (n != 3) return false;
    return sf_machine_mathieu_fn(1, 0, re[0], im[0], re[1], im[1], re[2], im[2], rr, ri);
}
static bool ndk_MathieuSPrime_n(const double* re, const double* im, size_t n,
                                double* rr, double* ri) {
    if (n != 3) return false;
    return sf_machine_mathieu_fn(1, 1, re[0], im[0], re[1], im[1], re[2], im[2], rr, ri);
}
/* HypergeometricU[a, b, z]: re[0] = a, re[1] = b, re[2] = z. Real only. */
static bool ndk_HypergeometricU_n(const double* re, const double* im, size_t n,
                                  double* rr, double* ri) {
    if (n != 3) return false;
    bool cx = ndk_any_im(im, 3), is_c;
    if (!sf_hyp_u_point(re[0], im[0], re[1], im[1], re[2], im[2], im[2] != 0.0,
                        rr, ri, &is_c)) return false;
    if (!cx && is_c) return false;            /* z < 0: complex, not for the real VM */
    if (!cx) *ri = 0.0;
    return true;
}
/* WhittakerW[k, m, z]: re[0] = k, re[1] = m, re[2] = z. Real only. */
static bool ndk_WhittakerW_n(const double* re, const double* im, size_t n,
                             double* rr, double* ri) {
    if (n != 3 || im[0] || im[1]) return false;
    if (im[2] != 0.0) return sf_machine_whittaker_w_c(re[0], re[1], re[2], im[2], rr, ri);
    double v; if (!sf_machine_whittaker_w(re[0], re[1], re[2], &v)) return false;
    *rr = v; *ri = 0.0; return true;
}
/* PFQ arrives already flattened by the compiler's lowering: re[0] carries p, so
 * q is whatever is left after the p upper parameters and the final z. */
static bool ndk_pfq_flat(int reg, const double* re, const double* im, size_t n,
                         double* rr, double* ri) {
    if (n < 2 || im[0] != 0.0) return false;
    size_t p = (size_t)re[0];
    if (n < p + 2) return false;
    size_t q = n - p - 2;
    return ndk_hyp_point(p, q, reg, re + 1, im + 1, rr, ri);
}
static bool ndk_HypergeometricPFQ_n(const double* re, const double* im, size_t n,
                                    double* rr, double* ri) {
    return ndk_pfq_flat(0, re, im, n, rr, ri);
}
static bool ndk_HypergeometricPFQReg_n(const double* re, const double* im, size_t n,
                                       double* rr, double* ri) {
    return ndk_pfq_flat(1, re, im, n, rr, ri);
}
static const NDNaryKernel NDKN_HypergeometricPFQ = { ndk_HypergeometricPFQ_n, 0, true, 0, NDK_HYP_GRAIN };
static const NDNaryKernel NDKN_HypergeometricPFQRegularized =
    { ndk_HypergeometricPFQReg_n, 0, true, 0, NDK_HYP_GRAIN };
static const NDNaryKernel NDKN_Hypergeometric1F1Regularized = { ndk_Hyper1F1Reg_n, 3, true, 0, NDK_HYP_GRAIN };
static const NDNaryKernel NDKN_Hypergeometric2F1Regularized = { ndk_Hyper2F1Reg_n, 4, true, 0, NDK_HYP_GRAIN };
/* MeijerG arrives flattened by the compiler's lowering in the layout
 * sf_mg_eval_flat documents: [shape code, r, a_1..a_p, b_1..b_q, z]. The
 * helper is the one behind the scalar builtin and the buffer path (it falls
 * back to arb internally on a declined point, so it never answers NaN). */
static bool ndk_MeijerG_n(const double* re, const double* im, size_t n,
                          double* rr, double* ri) {
    return sf_mg_eval_flat(re, im, n, rr, ri);
}
static const NDNaryKernel NDKN_MeijerG = { ndk_MeijerG_n, 0, true, 0, 0 };
static const NDNaryKernel NDKN_LerchPhi            = { ndk_LerchPhi_n, 3, true, 0, 0 };
/* PolyLog[n, p, z], Nielsen's S_{n,p}(z): sf_nielsen_c, the scalar builtin's
 * helper. Complex beyond z = 1 even for real arguments, so not real-closed. */
static bool ndk_PolyLog_n(const double* re, const double* im, size_t n,
                          double* rr, double* ri) {
    if (n != 3) return false;
    return sf_nielsen_c(re[0], im[0], re[1], im[1], re[2], im[2], rr, ri);
}
static const NDNaryKernel NDKN_PolyLog              = { ndk_PolyLog_n, 3, false, 0, 0 };
/* DirichletL[k, j, s]: k, j integer labels (an imaginary part, or a
 * non-integer / out-of-range label, declines), s complex. The helper is the one
 * behind the scalar builtin and its buffer loop; a complex character makes the
 * value complex even at real s, so the kernel is not real-closed. */
static bool ndk_DirichletL_n(const double* re, const double* im, size_t n,
                             double* rr, double* ri) {
    if (n != 3 || im[0] != 0.0 || im[1] != 0.0) return false;
    return sf_dirichlet_l_c(re[0], re[1], re[2], im[2], rr, ri);
}
static const NDNaryKernel NDKN_DirichletL          = { ndk_DirichletL_n, 3, false, 0, 0 };
static const NDNaryKernel NDKN_Hypergeometric1F1   = { ndk_Hyper1F1_n, 3, true, 0, NDK_HYP_GRAIN };
static const NDNaryKernel NDKN_Hypergeometric2F1   = { ndk_Hyper2F1_n, 4, true, 0, NDK_HYP_GRAIN };
static const NDNaryKernel NDKN_LaguerreL           = { ndk_LaguerreL_n, 3, true, 0, 0 };
static const NDNaryKernel NDKN_JacobiP             = { ndk_JacobiP_n, 4, true, 0, 0 };
static const NDNaryKernel NDKN_WhittakerM          = { ndk_WhittakerM_n, 3, true, 0, 0 };
static const NDNaryKernel NDKN_HypergeometricU     = { ndk_HypergeometricU_n, 3, true, 0, NDK_HYP_GRAIN };
static const NDNaryKernel NDKN_WhittakerW          = { ndk_WhittakerW_n, 3, true, 0, 0 };
/* GegenbauerC[n, l, z]: complex in every slot, through sf_machine_gegenbauer_c
 * (the scalar builtin's helper). A real call can be complex (z < -1 with a
 * non-integer n), so not real-closed. */
static bool ndk_GegenbauerC_n(const double* re, const double* im, size_t n,
                              double* rr, double* ri) {
    if (n != 3) return false;
    return sf_machine_gegenbauer_c(re[0], im[0], re[1], im[1], re[2], im[2], rr, ri);
}
static const NDNaryKernel NDKN_GegenbauerC         = { ndk_GegenbauerC_n, 3, false, 0, 0 };
/* EllipticTheta / EllipticThetaPrime [a, u, q]: re[0] = a (1..4, exact), then u
 * and q real or complex, through sf_machine_theta -- the scalar builtins'
 * helper. Complex for a real negative q (theta_1, theta_2), so not real-closed. */
static bool ndk_theta_n(int prime, const double* re, const double* im, size_t n,
                        double* rr, double* ri) {
    if (n != 3 || im[0] != 0.0 || re[0] != floor(re[0]) || re[0] < 1.0 || re[0] > 4.0)
        return false;
    return sf_machine_theta((int)re[0], prime, re[1], im[1], re[2], im[2], rr, ri);
}
static bool ndk_EllipticTheta_n(const double* re, const double* im, size_t n,
                                double* rr, double* ri) {
    return ndk_theta_n(0, re, im, n, rr, ri);
}
static bool ndk_EllipticThetaPrime_n(const double* re, const double* im, size_t n,
                                     double* rr, double* ri) {
    return ndk_theta_n(1, re, im, n, rr, ri);
}
static const NDNaryKernel NDKN_EllipticTheta      = { ndk_EllipticTheta_n, 3, false, 0, 0 };
/* WeierstrassP / PPrime / Zeta / Sigma [u, {g2, g3}] arrive from the compiler's
 * lowering flattened as the run [g2, g3, u] (u last, so a strip-mined loop
 * feeds it as the tile), through sf_machine_weierstrass -- the scalar
 * builtins' helper. Real invariants and real u give a real value. */
static bool ndk_wp_n(int kind, const double* re, const double* im, size_t n,
                     double* rr, double* ri) {
    if (n != 3) return false;
    return sf_machine_weierstrass(kind, re[0], im[0], re[1], im[1], re[2], im[2], rr, ri);
}
static bool ndk_WeierstrassP_n(const double* re, const double* im, size_t n, double* rr, double* ri) {
    return ndk_wp_n(WP_P, re, im, n, rr, ri);
}
static bool ndk_WeierstrassPPrime_n(const double* re, const double* im, size_t n, double* rr, double* ri) {
    return ndk_wp_n(WP_PPRIME, re, im, n, rr, ri);
}
static bool ndk_WeierstrassZeta_n(const double* re, const double* im, size_t n, double* rr, double* ri) {
    return ndk_wp_n(WP_ZETA, re, im, n, rr, ri);
}
static bool ndk_WeierstrassSigma_n(const double* re, const double* im, size_t n, double* rr, double* ri) {
    return ndk_wp_n(WP_SIGMA, re, im, n, rr, ri);
}
/* BetaRegularized[z, a, b] and [z0, z1, a, b] -- one kernel, both arities,
 * through the scalar builtin's helpers. Complex for z outside [0, 1] with a
 * non-integer b, so not real-closed. */
static bool ndk_BetaRegularized_n(const double* re, const double* im, size_t n,
                                  double* rr, double* ri) {
    if (n == 3) return sf_machine_betareg(re[0], im[0], re[1], im[1], re[2], im[2], rr, ri);
    if (n == 4) return sf_machine_betareg4(re[0], im[0], re[1], im[1], re[2], im[2],
                                           re[3], im[3], rr, ri);
    return false;
}
static const NDNaryKernel NDKN_BetaRegularized    = { ndk_BetaRegularized_n, 3, false, 4, 0 };
/* Beta[z, a, b] and Beta[z0, z1, a, b]: sf_machine_beta_inc, the Beta builtin's
 * helper (the four-argument form the difference of two, as the builtin forms
 * it).  Complex for z outside [0, 1], so not real-closed. */
static bool ndk_BetaInc_n(const double* re, const double* im, size_t n,
                          double* rr, double* ri) {
    if (n != 3 && n != 4) return false;
    size_t a0 = n - 3;
    if (!sf_machine_beta_inc(re[a0], im[a0], re[a0 + 1], im[a0 + 1], re[a0 + 2], im[a0 + 2], rr, ri))
        return false;
    if (n == 4) {
        double wr, wi;
        if (!sf_machine_beta_inc(re[0], im[0], re[2], im[2], re[3], im[3], &wr, &wi)) return false;
        *rr -= wr; *ri -= wi;
    }
    return true;
}
static const NDNaryKernel NDKN_Beta = { ndk_BetaInc_n, 3, false, 4, 0 };
/* AppellF1..F4 [params..., x, y] through sf_machine_appell -- the scalar
 * builtins' helper. Complex for real arguments beyond the cuts, so not
 * real-closed. */
static bool ndk_AppellF1_n(const double* re, const double* im, size_t n, double* rr, double* ri) {
    return n == 6 && sf_machine_appell(1, re, im, rr, ri);
}
static bool ndk_AppellF2_n(const double* re, const double* im, size_t n, double* rr, double* ri) {
    return n == 7 && sf_machine_appell(2, re, im, rr, ri);
}
static bool ndk_AppellF3_n(const double* re, const double* im, size_t n, double* rr, double* ri) {
    return n == 7 && sf_machine_appell(3, re, im, rr, ri);
}
static bool ndk_AppellF4_n(const double* re, const double* im, size_t n, double* rr, double* ri) {
    return n == 6 && sf_machine_appell(4, re, im, rr, ri);
}
static const NDNaryKernel NDKN_AppellF1 = { ndk_AppellF1_n, 6, false, 0, 0 };
static const NDNaryKernel NDKN_AppellF2 = { ndk_AppellF2_n, 7, false, 0, 0 };
static const NDNaryKernel NDKN_AppellF3 = { ndk_AppellF3_n, 7, false, 0, 0 };
static const NDNaryKernel NDKN_AppellF4 = { ndk_AppellF4_n, 6, false, 0, 0 };
static const NDNaryKernel NDKN_WeierstrassP       = { ndk_WeierstrassP_n, 3, true, 0, 0 };
static const NDNaryKernel NDKN_WeierstrassPPrime  = { ndk_WeierstrassPPrime_n, 3, true, 0, 0 };
static const NDNaryKernel NDKN_WeierstrassZeta    = { ndk_WeierstrassZeta_n, 3, true, 0, 0 };
static const NDNaryKernel NDKN_WeierstrassSigma   = { ndk_WeierstrassSigma_n, 3, true, 0, 0 };
static const NDNaryKernel NDKN_EllipticThetaPrime = { ndk_EllipticThetaPrime_n, 3, false, 0, 0 };
static const NDNaryKernel NDKN_MathieuC            = { ndk_MathieuC_n, 3, true, 0, 0 };
static const NDNaryKernel NDKN_MathieuCPrime       = { ndk_MathieuCPrime_n, 3, true, 0, 0 };
static const NDNaryKernel NDKN_MathieuS            = { ndk_MathieuS_n, 3, true, 0, 0 };
static const NDNaryKernel NDKN_MathieuSPrime       = { ndk_MathieuSPrime_n, 3, true, 0, 0 };
#define REG_N(NAME) symtab_set_ndarray_nary_kernel(#NAME, &NDKN_##NAME)
static const NDBinaryKernel NDKB_PolyGamma   = { .cplx = ndk_PolyGamma_c, .real_closed = true };
static const NDBinaryKernel NDKB_HurwitzZeta = { .cplx = ndk_HurwitzZeta_c, .real_closed = true };
static const NDBinaryKernel NDKB_Zeta        = { .cplx = ndk_Zeta2_c, .real_closed = true };
/* Gamma[a, z], the upper incomplete gamma: gamma_upper_machine, the helper the
 * scalar builtin calls.  Registered real_closed, so a REAL pair whose value
 * leaves the real axis (z < 0 with a non-integer a) declines here and the List
 * path answers it, complex, exactly as the scalar does. */
static bool ndk_GammaUpper_c(double are, double aim, double zre, double zim,
                             double* rr, double* ri) {
    if (!gamma_upper_machine(are, aim, zre, zim, rr, ri)) return false;
    return !(aim == 0.0 && zim == 0.0 && *ri != 0.0);
}
static const NDBinaryKernel NDKB_Gamma       = { .cplx = ndk_GammaUpper_c, .real_closed = true };

/* ---- registration ------------------------------------------------------- */

/* There were DEGRADE SENTINELS here — descriptors with NULL function pointers,
 * registered for heads with no machine numerics so the map declined per element
 * and the evaluator threaded over the equivalent nested List.  Every one of
 * those heads now has a real kernel, so the sentinels, the lists naming them
 * and the loops walking those lists are all gone.  If a head ever again has
 * genuinely unavailable numerics, register `{NULL, NULL, false, false}` for it:
 * an explicit "known, and deliberately has no fast path" reads differently from
 * an absent registry entry, and the coverage audit distinguishes them. */

/* Lane-check modes (ndarray.h, "Lane checks"). The DEFAULT is ND_LANE_FULL;
 * these tables are the opt-outs, each a claim about the function:
 *
 * NONE -- a machine-number input (a buffer holds no subnormals) gives a
 * normal output or an exact zero at a special point, so no lane can need the
 * scalar net. sin/tan/sinh/tanh/arcsin/arctan/arcsinh of a normal x is about x
 * (normal); cos, sec, csc, cosh, cot, coth are bounded away from 0 in double
 * (|cos x| >= ~6e-17); log/arccos/arcsec/arccosh are exactly 0 only at +-1 and
 * otherwise at least ~1e-16; projections and rounding return parts or
 * integers; cbrt of a normal is normal. Their escaping complex values
 * (Log[-x], ArcSin[2.]) have normal parts. These are the cheap elementary
 * heads, where a per-element check cost ~20% on Sin over 10^7 elements.
 *
 * NOT here, although elementary: ArcCot, ArcCsc, ArcTanh, ArcCoth, ArcCsch,
 * which decay like 1/x (ArcCot[1.*^308] is 1.*^-308, below DBL_MIN), and
 * Sech, Csch, Exp, which underflow.
 *
 * RANGE -- an exact zero from a nonzero argument is a genuine value:
 * ArcSech[1.], LogGamma[1.], InverseErfc[1.], Zeta at the trivial zeros;
 * Mod / Quotient / Unitize, Log[b, 1.], Binomial[2., 3.], Pochhammer[-2., 3.],
 * QPochhammer[1., q]. Their subnormal and non-finite lanes are still checked. */
static const NDUnaryKernel* const ND_LANE_NONE_U[] = {
    &NDKU_Sin, &NDKU_Cos, &NDKU_Tan, &NDKU_Cot, &NDKU_Sec, &NDKU_Csc,
    &NDKU_Sinh, &NDKU_Cosh, &NDKU_Tanh, &NDKU_Coth,
    &NDKU_Log, &NDKU_Log10, &NDKU_Log2,
    &NDKU_ArcSin, &NDKU_ArcCos, &NDKU_ArcTan, &NDKU_ArcSec, &NDKU_ArcSinh, &NDKU_ArcCosh,
    &NDKU_AbsInt, &NDKU_Re, &NDKU_ImInt, &NDKU_Arg, &NDKU_Conjugate,
    &NDKU_Sign, &NDKU_UnitStep, &NDKU_UnitBox, &NDKU_Ramp, &NDKU_Unitize,
    &NDKU_UnitTriangle, &NDKU_HeavisidePi, &NDKU_HeavisideTheta,
    &NDKU_Floor, &NDKU_Ceiling, &NDKU_Round, &NDKU_IntegerPart, &NDKU_FractionalPart,
    &NDKU_CubeRoot,
};
static const NDUnaryKernel* const ND_LANE_RANGE_U[] = {
    &NDKU_ArcSech, &NDKU_LogGamma, &NDKU_InverseErfc, &NDKU_Zeta,
};
static const NDBinaryKernel* const ND_LANE_RANGE_B[] = {
    &NDKB_Mod, &NDKB_Quotient, &NDKB_Unitize, &NDKB_Log, &NDKB_Binomial,
    &NDKB_Pochhammer, &NDKB_QPochhammer, &NDKB_Erf,
    &NDKB_UnitTriangle,   /* UnitTriangle[0.3, 2.] is a genuine 0. */
    &NDKB_Cyclotomic,     /* Cyclotomic[1, 1.] is a genuine 0. */
};
#define ND_COUNT(a) (sizeof(a) / sizeof((a)[0]))

/* Kernels declared ND_LANE_RANGE from other modules (ndk_declare_zero_is_value).
 * Registration happens once at init; a short linear scan is cheaper than the
 * map it gates, which runs over a whole buffer. */
#define ND_EXTRA_RANGE_MAX 64
static const void* g_nd_extra_range[ND_EXTRA_RANGE_MAX];
static int g_nd_extra_range_n = 0;

void ndk_declare_zero_is_value(const void* kernel) {
    if (kernel && g_nd_extra_range_n < ND_EXTRA_RANGE_MAX)
        g_nd_extra_range[g_nd_extra_range_n++] = kernel;
}

static bool nd_extra_range(const void* k) {
    for (int i = 0; i < g_nd_extra_range_n; i++) if (g_nd_extra_range[i] == k) return true;
    return false;
}

int ndk_unary_lane_mode(const NDUnaryKernel* k) {
    if (nd_extra_range(k)) return ND_LANE_RANGE;
    for (size_t i = 0; i < ND_COUNT(ND_LANE_NONE_U); i++)
        if (k == ND_LANE_NONE_U[i]) return ND_LANE_NONE;
    for (size_t i = 0; i < ND_COUNT(ND_LANE_RANGE_U); i++)
        if (k == ND_LANE_RANGE_U[i]) return ND_LANE_RANGE;
    return ND_LANE_FULL;
}

int ndk_binary_lane_mode(const NDBinaryKernel* k) {
    if (nd_extra_range(k)) return ND_LANE_RANGE;
    for (size_t i = 0; i < ND_COUNT(ND_LANE_RANGE_B); i++)
        if (k == ND_LANE_RANGE_B[i]) return ND_LANE_RANGE;
    return ND_LANE_FULL;
}

#define REG_U(NAME) symtab_set_ndarray_unary_kernel(#NAME, &NDKU_##NAME)
#define REG_B(NAME, DESC) symtab_set_ndarray_binary_kernel(#NAME, &DESC)

void ndkernels_init(void) {
    REG_U(Sin);  REG_U(Cos);  REG_U(Tan);
    REG_U(Cot);  REG_U(Sec);  REG_U(Csc);
    REG_U(Sinh); REG_U(Cosh); REG_U(Tanh);
    REG_U(Coth); REG_U(Sech); REG_U(Csch);
    REG_U(Exp);  REG_U(Log);  REG_U(Log10);  REG_U(Log2);
    REG_U(ArcSin); REG_U(ArcCos); REG_U(ArcTan);
    REG_U(ArcCot); REG_U(ArcSec); REG_U(ArcCsc);
    REG_U(ArcSinh); REG_U(ArcCosh); REG_U(ArcTanh);
    REG_U(ArcCoth); REG_U(ArcSech); REG_U(ArcCsch);
    symtab_set_ndarray_unary_kernel("Abs", &NDKU_AbsInt);
    REG_U(Re); symtab_set_ndarray_unary_kernel("Im", &NDKU_ImInt); REG_U(Arg);
    REG_U(Conjugate); REG_U(Sign);
    REG_U(UnitStep); REG_U(UnitBox); REG_U(Ramp);
    REG_U(UnitTriangle); REG_U(HeavisidePi);
    symtab_set_ndarray_unary_kernel("HeavisideLambda", &NDKU_UnitTriangle);
    REG_U(HeavisideTheta);
    REG_B(UnitTriangle, NDKB_UnitTriangle);   /* H[x, y] = H[x] H[y] */
    symtab_set_ndarray_binary_kernel("HeavisideLambda", &NDKB_UnitTriangle);
    REG_B(HeavisidePi, NDKB_HeavisidePi);
    REG_B(UnitBox, NDKB_UnitBox);             /* UnitBox[x, y] */
    REG_B(HeavisideTheta, NDKB_HeavisideTheta);
    REG_U(Unitize); REG_B(Unitize, NDKB_Unitize);
    REG_U(Floor); REG_U(Ceiling); REG_U(Round);
    REG_U(IntegerPart); REG_U(FractionalPart);

    REG_B(Log, NDKB_Log);      /* two-arg Log[b, x] */
    REG_B(ArcTan, NDKB_ArcTan); /* two-arg ArcTan[x, y] */
    REG_B(Mod, NDKB_Mod);       /* Mod[array, n] */
    REG_B(Quotient, NDKB_Quotient); /* Quotient[array, n] */

    /* Special functions: real C-loop where libc provides it. */
    REG_U(Gamma); REG_U(LogGamma); REG_U(Erf); REG_U(Erfc);
    REG_B(Erf, NDKB_Erf);                    /* Erf[z0, z1] */
    REG_U(Factorial);
    REG_B(BesselJ, NDKB_BesselJ);
    REG_U(EllipticK); REG_U(EllipticE);      /* complete: one argument  */
    REG_B(EllipticF, NDKB_EllipticF);        /* incomplete: phi and m   */
    REG_B(EllipticE, NDKB_EllipticE);
    REG_B(EllipticPi, NDKB_EllipticPi);
    REG_N(EllipticPi);
    REG_B(BesselY, NDKB_BesselY);
    REG_B(Beta,    NDKB_Beta);
    REG_B(FactorialPower, NDKB_FactorialPower);   /* FactorialPower[x, n] */
    REG_B(StruveH, NDKB_StruveH);   /* real + complex z via sf_struve_nd; Compile[] too */
    REG_B(StruveL, NDKB_StruveL);   /* real + complex z via sf_struve_nd; Compile[] too */
    REG_B(AngerJ,  NDKB_AngerJ);    /* sf_machine_anger_weber(_c) */
    REG_B(WeberE,  NDKB_WeberE);
    REG_N(AngerJ); REG_N(WeberE);   /* [nu, mu, z]: sf_machine_anger_weber3_c */
    REG_B(KelvinBer, NDKB_KelvinBer); REG_U(KelvinBer);   /* sf_machine_kelvin; */
    REG_B(KelvinBei, NDKB_KelvinBei); REG_U(KelvinBei);   /* REG_U = order-0   */
    REG_B(KelvinKer, NDKB_KelvinKer); REG_U(KelvinKer);   /* one-arg form      */
    REG_B(KelvinKei, NDKB_KelvinKei); REG_U(KelvinKei);
    REG_B(Surd,    NDKB_Surd);      /* declines even roots of x < 0 -> List path */
    REG_U(CubeRoot);                /* Surd[x, 3]: the same sf_surd_r */
    REG_U(RiemannR);                /* Gram series; declines x < 1/e -> List path */
    REG_B(BesselJZero, NDKB_BesselJZero); /* real n > -1, integer-valued k */
    REG_B(BesselYZero, NDKB_BesselYZero); /* real n >= 0, integer-valued k */
    REG_B(MathieuCharacteristicA, NDKB_MathieuCharacteristicA); /* sf_mathieu_char_r */
    REG_B(MathieuCharacteristicB, NDKB_MathieuCharacteristicB);
    REG_B(MathieuCharacteristicExponent, NDKB_MathieuCharacteristicExponent); /* sf_mathieu_exponent */

    /* Exponential-integral family (sf_machine.c) + two already-existing
     * double algorithms that were simply never registered. */
    REG_U(ExpIntegralEi); REG_U(LogIntegral);
    REG_U(SinIntegral);   REG_U(CosIntegral);
    REG_U(SinhIntegral);  REG_U(CoshIntegral);
    REG_U(Sinc);          REG_U(InverseErf);   REG_U(InverseErfc);
    REG_U(Erfi);          REG_U(ProductLog);
    REG_B(ProductLog, NDKB_ProductLog);   /* ProductLog[k, z] */
    REG_U(FresnelC);      REG_U(FresnelS);
    REG_U(PolyGamma);     REG_U(HarmonicNumber);
    REG_B(HarmonicNumber, NDKB_HarmonicNumber);   /* HarmonicNumber[n, r] */
    REG_B(StieltjesGamma, NDKB_StieltjesGamma);   /* StieltjesGamma[n, a] */
    REG_B(JacobiZeta, NDKB_JacobiZeta);           /* JacobiZeta[phi, m] */
    REG_N(CarlsonRF);                             /* CarlsonRF[x, y, z] */
    REG_U(Zeta);          REG_U(Fibonacci);    REG_U(LucasL);
    REG_B(Fibonacci, NDKB_Fibonacci); REG_B(LucasL, NDKB_LucasL);   /* [n, x] polynomials */
    REG_U(RiemannSiegelZ); REG_U(RiemannSiegelTheta);
    REG_B(PolyGamma,   NDKB_PolyGamma);
    REG_B(HurwitzZeta, NDKB_HurwitzZeta);
    REG_B(Zeta,        NDKB_Zeta);        /* Zeta[s, a] (array s or a) */
    REG_B(Gamma,       NDKB_Gamma);       /* Gamma[a, z] (array a or z) */
    REG_B(Pochhammer,  NDKB_Pochhammer);
    REG_B(Binomial,    NDKB_Binomial);
    REG_B(LegendreP,   NDKB_LegendreP);
    REG_B(LegendreQ,   NDKB_LegendreQ);
    REG_B(ExpIntegralE, NDKB_ExpIntegralE);
    REG_B(ChebyshevT,  NDKB_ChebyshevT);
    REG_B(ChebyshevU,  NDKB_ChebyshevU);
    REG_B(Cyclotomic,  NDKB_Cyclotomic);  /* Cyclotomic[n, x] (array x) */
    REG_B(LaguerreL,   NDKB_LaguerreL);   /* LaguerreL[n, x] (array x) */
    REG_B(HermiteH,    NDKB_HermiteH);    /* HermiteH[n, x] (array x) */
    REG_B(ParabolicCylinderD, NDKB_ParabolicCylinderD); /* D_nu(z), real nu */
    REG_B(GegenbauerC, NDKB_GegenbauerC);   /* GegenbauerC[n, z] = 2 T_n(z)/n */
    REG_N(GegenbauerC);                     /* GegenbauerC[n, l, z] */
    REG_B(JacobiSN, NDKB_JacobiSN); REG_B(JacobiCN, NDKB_JacobiCN); REG_B(JacobiDN, NDKB_JacobiDN);
    REG_B(JacobiCD, NDKB_JacobiCD); REG_B(JacobiCS, NDKB_JacobiCS); REG_B(JacobiDC, NDKB_JacobiDC);
    REG_B(JacobiDS, NDKB_JacobiDS); REG_B(JacobiNC, NDKB_JacobiNC); REG_B(JacobiND, NDKB_JacobiND);
    REG_B(JacobiNS, NDKB_JacobiNS); REG_B(JacobiSC, NDKB_JacobiSC); REG_B(JacobiSD, NDKB_JacobiSD);
    REG_B(JacobiAmplitude, NDKB_JacobiAmplitude);
    REG_B(InverseJacobiSN, NDKB_InverseJacobiSN); REG_B(InverseJacobiCN, NDKB_InverseJacobiCN);
    REG_B(InverseJacobiDN, NDKB_InverseJacobiDN);
    REG_B(HankelH1, NDKB_HankelH1); REG_B(HankelH2, NDKB_HankelH2);
    REG_B(SphericalBesselJ, NDKB_SphericalBesselJ); REG_B(SphericalBesselY, NDKB_SphericalBesselY);
    REG_B(SphericalHankelH1, NDKB_SphericalHankelH1); REG_B(SphericalHankelH2, NDKB_SphericalHankelH2);
    REG_N(EllipticTheta); REG_N(EllipticThetaPrime);   /* [a, u, q], a = 1..4 */
    REG_N(BetaRegularized);                            /* [z, a, b] and [z0, z1, a, b] */
    REG_N(FactorialPower);                             /* FactorialPower[x, n, h] */
    REG_N(Beta);                                       /* Beta[z, a, b], Beta[z0, z1, a, b] */
    REG_N(AppellF1); REG_N(AppellF2); REG_N(AppellF3); REG_N(AppellF4);
    REG_N(WeierstrassP); REG_N(WeierstrassPPrime);     /* [g2, g3, u] for Compile[]; the */
    REG_N(WeierstrassZeta); REG_N(WeierstrassSigma);   /* builtins thread buffers u     */
    REG_U(AiryAi); REG_U(AiryBi); REG_U(AiryAiPrime); REG_U(AiryBiPrime);
    REG_B(BesselI,           NDKB_BesselI);
    REG_B(BesselK,           NDKB_BesselK);
    REG_B(PolyLog,           NDKB_PolyLog);
    REG_B(QPochhammer,       NDKB_QPochhammer);
    REG_B(Hypergeometric0F1, NDKB_Hypergeometric0F1);
    REG_B(Hypergeometric0F1Regularized, NDKB_Hypergeometric0F1Regularized);
    REG_N(Hypergeometric1F1Regularized); REG_N(Hypergeometric2F1Regularized);
    REG_N(HypergeometricPFQRegularized);
    REG_N(LerchPhi); REG_N(Hypergeometric1F1); REG_N(Hypergeometric2F1);
    REG_N(HypergeometricPFQ);
    REG_N(MeijerG);     /* MeijerG[{{..},{..}}, {{..},{..}}, z(, r)] for Compile[] */
    REG_N(LaguerreL);   /* generalized LaguerreL[n, a, x] for Compile[] */
    REG_N(JacobiP);     /* JacobiP[n, a, b, x]: buffers and Compile[] */
    REG_N(WhittakerM);  /* WhittakerM[k, m, z] for Compile[] */
    REG_N(MathieuC);       /* MathieuC[a, q, z] for Compile[] */
    REG_N(MathieuCPrime);  /* MathieuCPrime[a, q, z] for Compile[] */
    REG_N(MathieuS);       /* MathieuS[a, q, z] for Compile[] */
    REG_N(MathieuSPrime);  /* MathieuSPrime[a, q, z] for Compile[] */
    REG_N(HypergeometricU); /* HypergeometricU[a, b, z] for Compile[] */
    REG_N(WhittakerW);  /* WhittakerW[k, m, z] for Compile[] */
    REG_N(DirichletL);  /* DirichletL[k, j, s] for Compile[] */
    REG_N(PolyLog);     /* Nielsen PolyLog[n, p, z]; PolyLog[s, z] is REG_B */

}
