/*
 * nint_internal.h -- shared types and cross-file functions of NIntegrate
 * (nint.c and nint_*.c).  Not a public header.
 *
 * File map:
 *   nint.c            builtin_nintegrate, nintegrate_core (symbolic
 *                     pre-evaluation, option parsing, the escalation pass),
 *                     ni_integrate (dispatch onto MC / cubature / iterated /
 *                     contour / 1-D) and ni_dispatch_1d, registration
 *   nint_options.c    option values, Method names, iterator-bound
 *                     classification, tolerances and resource budgets
 *   nint_sample.c     variable binding, the sampling context NiCtx, compiled /
 *                     interpreted / MPFR samplers, the endpoint cancellation
 *                     guard, the numeric check of the integrand
 *   nint_result.c     ni_warn, goal warnings, result construction (machine
 *                     and MPFR), precision caps
 *   nint_preproc.c    symbolic preprocessing: oscillatory-kernel detection,
 *                     singular points, Exclusions, phase substitution,
 *                     interpolant breakpoints, symbolic swell
 *   nint_finite.c     finite real ranges at machine precision: the rule
 *                     cascade, Levin collocation, oscillatory endpoints
 *   nint_finite_mp.c  finite real ranges at WorkingPrecision (MPFR rules)
 *   nint_infinite.c   half line (Fourier, contour rotation) and whole line
 *   nint_contour.c    complex contours, rays, Cauchy principal values
 *   nint_multi.c      Monte Carlo, Genz-Malik cubature, nested rules,
 *                     multivariate Levin, Boole/UnitStep region handling
 */
#ifndef MATHILDA_NINT_INTERNAL_H
#define MATHILDA_NINT_INTERNAL_H

#include "nint.h"
#include "fem.h"
#include "modular.h"   /* mth_block_enter/leave, mth_bind_push/pop: unwind-safe localisation */
#include "gkadapt.h"
#include "denint.h"
#include "dequad.h"
#include "nc_phase.h"      /* linear-phase groups, Bessel -> Hankel */
#include "oscint.h"
#include "oscde.h"
#include "mcint.h"
#include "cubature.h"
#include "ncrule.h"
#include "levincoll.h"
#include "compile/autocompile.h"

#include <complex.h>
#include <fenv.h>
#include <float.h>
#include <math.h>
#include <stdarg.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#ifdef USE_MPFR
#  include <mpfr.h>
#endif

#include "arithmetic.h"   /* is_complex, make_complex, is_rational */
#include "attr.h"
#include "core.h"     /* leaf_count_internal */
#include "common.h"   /* common_scan_inexact */
#include "rationalize.h"  /* internal_contains_inexact: exact range endpoints */
#include "message.h"  /* mth_msg_suppress_push, mth_msg_fired_count */
#include "mtime.h"    /* mth_cpu_seconds: the oscillatory-endpoint probe cost (CPU, so load cannot fake a cost spike) */
#include "eval.h"
#include "nc_accuracy.h"  /* shared AccuracyGoal/PrecisionGoal handling */
#include "numeric.h"
#include "sym_names.h"
#include "symtab.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* Block-style binding of one integration variable (nint_sample.c). */
typedef struct {
    const char* name;
    int         token;     /* binding frame (modular.h mth_bind_push) */
    bool        valid;
} NiBind;

/* Abscissa map applied before binding the integration variable. */
typedef enum {
    NI_MAP_AFFINE = 0,  /* x_scale·z + x_shift (real axis, reflection, contour) */
    NI_MAP_EXP_LO,      /* end_a + span·e^{-z}: maps z∈[0,∞) onto a singular a   */
    NI_MAP_EXP_HI       /* end_a − span·e^{-z}: maps z∈[0,∞) onto a singular b   */
} NiMapMode;

typedef struct {
    Expr*       body;    /* borrowed integrand (free in the variable)      */
    NiBind*     bind;
    NumericSpec spec;
    /* Abscissa map: the variable is bound to (x_scale·x + x_shift), used to
     * reflect a (-∞, b] range onto a half line and (later) to parametrise a
     * complex contour. */
    double _Complex x_scale;
    double _Complex x_shift;
    /* Exponential endpoint map (NI_MAP_EXP_*): tames a singular finite endpoint
     * by spreading it onto a half line.  The sample is multiplied by the map
     * Jacobian span·e^{-z}, which vanishes at the singular end. */
    NiMapMode   map_mode;
    double      end_a;   /* singular endpoint coordinate                   */
    double      span;    /* b − a > 0                                      */
    /* Auto-compile fast path (machine-precision, real-abscissa integrals only).
     * Opt-in per entry point via ac_enabled; compiled lazily on first sample and
     * freed by the caller after ni_bind_restore. */
    bool          ac_enabled;
    bool          ac_tried;
    AutoCompiled* ac;
    /* Compiled MPFR fast path for a high-WorkingPrecision integral: the compiled
     * body evaluates f[x] at the working precision, avoiding the per-sample
     * tree-walk.  Same lazy-compile / faithful-degrade contract as `ac`. */
    AutoCompiled* ac_prec;
    /* The sampling-parameter interval of the current rule (±Inf when open),
     * used to tell an out-of-range sample in the bulk of the interval from one
     * at an endpoint singularity (ni_note_beyond). */
    double ep_lo, ep_hi;
#ifdef USE_MPFR
    /* Endpoint cancellation guard of the MPFR finite-interval rules (see
     * ni_sample_mpfr_guarded): the exact endpoints of the range being
     * integrated (borrowed, valid while gd_on), and per endpoint whether its
     * deep samples were found free of cancellation (1), cancelling at
     * gd_rate lost bits per bit of distance (2), losing a depth-independent
     * gd_rate bits (4), probed once at depth gd_L1 losing gd_lost1 bits (3),
     * or not yet probed (0). */
    bool        gd_on;
    mpfr_srcptr gd_a, gd_b;
    /* The exact integrand the guard's raised-precision evaluations use in
     * place of `body` (borrowed; NULL to use `body`), see NiOpts.pre_body. */
    Expr*       gd_exact;
    int         gd_state[2];
    double      gd_rate[2];
    double      gd_L1[2], gd_lost1[2];
#endif
} NiCtx;


/* Classification of an integration bound. */
typedef enum {
    NI_B_FIN,    /* finite real, value in z (imag 0)        */
    NI_B_CPLX,   /* finite complex, value in z              */
    NI_B_PINF,   /* +Infinity                               */
    NI_B_NINF,   /* -Infinity                               */
    NI_B_CRAY,   /* complex infinite ray, unit dir in dir   */
    NI_B_BAD     /* ComplexInfinity / symbolic / non-numeric */
} NiBoundKind;

typedef struct { NiBoundKind kind; double _Complex z; double _Complex dir; } NiBound;


typedef enum {
    NI_AUTO = 0, NI_GK, NI_DE, NI_TRAP, NI_LEVIN,
    NI_MC, NI_QMC, NI_AMC, NI_PV, NI_OSCSING,
    NI_RIEMANN, NI_NEWTONCOTES,
    NI_UNIMPL          /* recognised name with no implementation yet            */
} NiMethod;


typedef struct {
    NiMethod method;
    const char* method_name; /* requested Method name (for the warning); NULL=Automatic */
    bool   prec_mpfr;       /* WorkingPrecision selects MPFR                 */
    long   bits;            /* MPFR internal working precision (guarded)      */
    long   target_bits;     /* user-requested precision; result rounded back  */
    double acc_goal;        /* AccuracyGoal digits (nc_accuracy.h sentinels)  */
    bool   acc_goal_user;   /* AccuracyGoal given explicitly (else the default
                             * floor is rescaled to the integrand, see
                             * ni_scale_accuracy_floor)                       */
    double prec_goal;       /* PrecisionGoal digits (nc_accuracy.h sentinels) */
    int    max_recursion;   /* -1 => Automatic                                */
    int    min_recursion;   /* default 0                                      */
    long   max_points;      /* -1 => Automatic                                */
    Expr*  exclusions;      /* borrowed; NULL if none                         */
    /* Fixed-rule sub-options (RiemannRule / TrapezoidalRule / NewtonCotesRule). */
    int    rule_type;       /* Riemann sampling: 0 Left, 1 Right, 2 Midpoint   */
    bool   romberg;         /* Romberg (Richardson) extrapolation; default on  */
    int    nc_points;       /* Newton–Cotes points per panel (2..5); default 3 */
    /* The outer spec's nodes as written ({x, n0, n1, ...} args, borrowed), so
     * the MPFR paths take endpoints such as 2 Pi at the working precision
     * rather than as their double (see ni_endpoint_mpfr). */
    Expr* const* spec_nodes;
    size_t       spec_nnodes;
    /* At WorkingPrecision ni_dispatch_1d hands the rules pre_body, the
     * integrand with its exact constants numericalized once at `bits`
     * (ni_prenumericalize); exact_body is the integrand as given (both
     * borrowed, NULL when not in effect).  The endpoint cancellation guard
     * re-evaluates the deep nodes of pre_body through exact_body, since a
     * constant carried at the working precision caps the precision of every
     * sum it enters at that precision. */
    const Expr*  pre_body;
    Expr*        exact_body;
} NiOpts;


typedef struct { bool have, conv; double _Complex val; double err; } NiAtt;


/* 1: signs written; 0: no numeric sample there; -1: stop probing. */
typedef int (*NiOseSign)(void* ctx, double d, int* sr, int* si);


typedef struct {
    NiCtx cg, cgp;          /* the phase and its derivative (machine)       */
    NiCtx camp;             /* the amplitude                                 */
    LevinKernel kind;
    double end;             /* the oscillatory endpoint                      */
    int side;               /* +1: the lower endpoint, -1: the upper one     */
    double s;               /* v = s g -> +oo at the endpoint                */
    double d0;              /* distance of the split point from `end`        */
    double dlast;           /* the previous inverse (warm start)             */
    Expr *g, *gp, *amp;     /* owned bodies of cg, cgp, camp                 */
} NiPhaseMap;


/* Limits shared between the NIntegrate files. */
#define NI_GD_MAX_EXTRA 16384L
#define NI_SING_MAX_DEGREE 24   /* polynomial singular arguments (also below) */
#define NI_SING_MAX 32
#define NI_SING_ANALYTIC  1   /* Log[u], u^p: singular where u = 0              */
#define NI_SING_PIECEWISE 2   /* kinks and jumps of the piecewise heads         */

/* Escalation and precision records (see nint_sample.c). */
extern bool g_ni_beyond;
extern long g_ni_sample_bits;
extern bool g_ni_escalated;
extern double g_ni_guard_noise_l2;
extern long g_ni_endpoint_bits;
extern bool s_ni_ose_gaveup;

/* ---- nint_sample.c ---- */
bool ni_to_double_real(Expr* e, double* out);
bool ni_to_complex(Expr* e, double _Complex* out);
bool ni_beyond_double(const Expr* e);
void ni_bind_snapshot(NiBind* b, const char* name);
void ni_bind_clear_temp(SymbolDef* def);
void ni_bind_set(NiBind* b, Expr* value);
void ni_bind_restore(NiBind* b);
void ni_ctx_init(NiCtx* c, Expr* body, NiBind* bind, NumericSpec spec);
void ni_ctx_rebody(NiCtx* c, Expr* body);
Expr* ni_sample_eval(Expr* body);
bool ni_sample_machine(void* vctx, double x, double _Complex* out);
#ifdef USE_MPFR
Expr* ni_widen_numbers(const Expr* e, long bits);
#endif
#ifdef USE_MPFR
bool ni_sample_mpfr(void* vctx, const mpfr_t x, mpfr_t out_re, mpfr_t out_im);
#endif
int ni_probe_machine(NiCtx* c, double x, double _Complex* v);
bool ni_check_numeric(Expr* body, const char* var, double a, double b);

/* ---- nint_options.c ---- */
bool ni_infinity_dir(Expr* e, double _Complex* dir);
void ni_classify(Expr* e, NiBound* b);
Expr* ni_num_endpoint(Expr* e);
bool ni_method_implemented(NiMethod m);
bool ni_is_option_arg(Expr* e);
bool ni_apply_option(Expr* rule, NiOpts* o);
bool ni_is_spec(Expr* e);
void ni_machine_tols(const NiOpts* o, double* reltol, double* abstol);
double ni_wp_digits(const NiOpts* o);
void ni_effective_goals(const NiOpts* o, double* acc_digits,
                               double* prec_digits);
int ni_de_levels(const NiOpts* o);
#ifdef USE_MPFR
double ni_mpfr_reltol(const NiOpts* o);
#endif
#ifdef USE_MPFR
int ni_mpfr_levels(const NiOpts* o);
#endif
void ni_gk_budget(const NiOpts* o, int* max_subdiv, long* max_eval);

/* ---- nint_result.c ---- */
void ni_warn(const char* tag, const char* fmt, ...);
Expr* ni_from_complex_d(double _Complex c);
#ifdef USE_MPFR
Expr* ni_cap_precision(Expr* out, double noise_l2, long target_bits,
                               bool endpoint);
#endif
#ifdef USE_MPFR
Expr* ni_mpfr_build(const mpfr_t re, const mpfr_t im, long target_bits);
#endif
void ni_warn_goal(const NiOpts* o, double achieved_err, double result_mag);
#ifdef USE_MPFR
void ni_warn_goal_mpfr(const NiOpts* o, bool in_range,
                              double achieved_err, double result_mag);
#endif

/* ---- nint_preproc.c ---- */
bool levin_is_head(const Expr* e, const char* head);
bool levin_detect_kernel(const Expr* body, const char* var,
                                LevinKernel* kind, Expr** g_out, Expr** amp_out);
Expr* levin_phase_derivative(const Expr* g, const char* var);
bool ni_fourier_detect(const Expr* body, const char* var,
                              OscDeKind* kind, double* omega);
bool ni_free_of_var(const Expr* e, const char* var);
int ni_numeric_poly_degree(const Expr* u, const char* var);
#ifdef USE_MPFR
Expr* ni_prenumericalize(Expr* e, const char* var, NumericSpec spec);
#endif
void ni_extract_points(Expr* excl, const char* var, double a, double b,
                              double* pts, int* n, int maxn);
int ni_dbl_cmp(const void* x, const void* y);
#ifdef USE_MPFR
int ni_interior_singular_points(Expr* body, const char* var, double a, double b,
                                       Expr** roots, double* vals, int maxn, int mode);
#endif
Expr* ni_ev(const char* head, Expr** args, size_t n, const char* var);
Expr* ni_ev2(const char* head, Expr* a, Expr* b, const char* var);
Expr* ni_try_phase_substitution(Expr* body, const char* var, Expr* amin,
                                       Expr* amax, Expr* const* opts, size_t nopts);
double* ni_piecewise_breakpoints(Expr* body, const char* var, double a, double b,
                                        int* nout);
bool ni_symbolic_swell(Expr* held, Expr* evald);
bool ni_held_body_numeric(Expr* body, Expr** specs, size_t nspecs);

/* ---- nint_finite.c ---- */
#ifdef USE_MPFR
bool ni_try_levin_collocation_mpfr(NiCtx* ctx, double a, double b,
                                          const NiOpts* o, double min_phase,
                                          bool* weak, mpfr_t re, mpfr_t im,
                                          bool* conv);
#endif
void ni_ncr_budget(const NiOpts* o, int* max_levels, long* max_eval);
bool ni_osc_endpoint_probe(NiOseSign probe, void* pc);
bool ni_osc_endpoint_machine(NiCtx* c, double a, double b, int side);
bool ni_pm_invert(NiPhaseMap* pm, double v, double* dout);
bool ni_pm_sample(void* vp, double v, double _Complex* out);
bool ni_pm_detect(const Expr* body, const char* var, LevinKernel* kind,
                         Expr** g, Expr** gp, Expr** amp);
void ni_pm_teardown(NiPhaseMap* pm);
bool ni_pm_setup(NiCtx* ctx, double a, double b, int side, NiPhaseMap* pm);
NiAtt ni_core_finite(NiCtx* ctx, double a, double b, const NiOpts* o);
Expr* ni_run_1d_finite_real(Expr* body, const char* var,
                                   double a, double b, const NiOpts* o);

/* ---- nint_finite_mp.c ---- */
#ifdef USE_MPFR
void ni_endpoint_mpfr(const NiOpts* o, double d, mpfr_t out);
#endif
#ifdef USE_MPFR
int ni_mpfr_rc(NiCtx* ctx, DenRecentreKind kind, mpfr_srcptr a, mpfr_srcptr b,
                      const NiOpts* o, int depth, mpfr_t re, mpfr_t im, double* abserr);
#endif
#ifdef USE_MPFR
bool ni_mpfr_finite(NiCtx* ctx, double a, double b, const NiOpts* o,
                           mpfr_t re, mpfr_t im, double* abserr);
#endif

/* ---- nint_infinite.c ---- */
Expr* ni_run_1d_halfline(Expr* body, const char* var, double a,
                                bool reflect, double sign, const NiOpts* o);
Expr* ni_run_1d_wholeline(Expr* body, const char* var, double sign,
                                 const NiOpts* o);

/* ---- nint_contour.c ---- */
Expr* ni_run_contour(Expr* body, const char* var,
                            const double _Complex* nodes, int nnodes,
                            const NiOpts* o);
Expr* ni_run_ray(Expr* body, const char* var, double _Complex z0,
                        double _Complex dir, double sign, const NiOpts* o);
Expr* ni_run_pv(Expr* body, const char* var, double a, double b,
                       double* pts, int npts, const NiOpts* o);

/* ---- nint_multi.c ---- */
bool ni_body_has_region(const Expr* e);
bool ni_mentions_symbol(const Expr* e, const char* name);
Expr* ni_region_to_piecewise(const Expr* e);
void ni_region_boundaries(const Expr* e, bool in_cond, Expr*** out,
                                 size_t* n, size_t* cap);
Expr* ni_run_mc(Expr* body, Expr** specs, size_t d, const NiOpts* o, bool quasi);
bool ni_cub_mpfr_goal_ok(const NiOpts* o);
Expr* ni_try_cubature(Expr* body, Expr** specs, size_t d, const NiOpts* o);
Expr* ni_try_levin_nd(Expr* body, Expr** specs, size_t nspecs,
                             const NiOpts* o);

#endif /* MATHILDA_NINT_INTERNAL_H */
