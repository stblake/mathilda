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
 *                     (machine and WorkingPrecision)
 *   nint_rules.c      the named rules and strategies ("GlobalAdaptive",
 *                     "LocalAdaptive", "GaussKronrodRule", ...) with their
 *                     singularity handlers, and the named oscillatory methods
 *                     (panel rules from nrule.c)
 *   nint_multi.c      the multidimensional dispatch (ni_multidim), Monte
 *                     Carlo / randomised QMC / lattice rules, Genz-Malik
 *                     cubature, Duffy coordinates, multivariate Levin,
 *                     Boole/UnitStep region handling
 *   nint_nest.c       the iterated rule in C: nested QAGS over dependent and
 *                     infinite bounds, region breakpoints
 *   nint_region.c     {x, y, ...} \[Element] reg: geometric regions lowered to
 *                     ordinary iterated integrals (maps + Jacobians)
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
#include "print.h"    /* expr_to_string: the option and limit messages */
#include "sym_names.h"
#include "symtab.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ------------------------------------------------------------------ *
 *  Per-call context                                                   *
 * ------------------------------------------------------------------ *
 *
 * The state one NIntegrate call accumulates while its rules sample: whether
 * a machine sample left the double range (the pass is then re-run in MPFR),
 * whether this is that re-run, and the precision records an MPFR run reports
 * through NIntegrate::precw.  nintegrate_core owns one NiContext on its C
 * stack, initialises it, and threads a pointer to it through NiOpts.cx and
 * NiCtx.cx to every sampler and rule that reads or writes it.
 *
 * Re-entrancy: an iterated multidimensional integral samples its outer
 * variable by evaluating an inner NIntegrate, which enters nintegrate_core
 * again and gets a context of its own; the outer call's records are never
 * touched by the inner one.  Unwinds: nothing is global, so neither an
 * Abort[] / Throw (which return through nintegrate_core) nor a
 * TimeConstrained siglongjmp (which skips it) can leave state behind -- the
 * abandoned context dies with its stack frame.  (Before, the records were
 * globals saved and restored by hand around the call, and a timeout inside
 * an inner integral left the outer call's globals at the inner values.) */
typedef struct NiContext {
    /* A machine sample left the double range (ni_note_beyond): the machine
     * pass is discarded and re-run on the MPFR path at machine-equivalent
     * precision.  While `escalated` is false the goal diagnostics of such a
     * pass are withheld. */
    bool   beyond;
    bool   escalated;     /* this pass is the MPFR re-run                    */
    /* A timeout, MemoryConstrained trip or interrupt was seen by the samplers'
     * poll (ni_sample_stop): every further sample declines, so the rule
     * cascade unwinds through its own frees within microseconds.  The
     * compiled sample path reaches no evaluator step, so before this a
     * timed-out NIntegrate ran on until TimeConstrained's backstop unwound it,
     * leaking the adaptive heaps (~1.5 MB a timeout). */
    bool   stopped;
    /* Fewest bits carried by an MPFR-pass sample value (0: none seen).  An
     * integrand that returns machine numbers inside a WorkingPrecision run
     * cannot deliver the requested digits; nintegrate_core reports it (precw). */
    long   sample_bits;
    /* Fewest bits an EXACT range endpoint numericalised to inside a
     * WorkingPrecision pass (0: every endpoint reached the working precision);
     * set by ni_endpoint_mpfr for a node whose working-precision value came
     * back short (a head with only a machine implementation).  The result is
     * then rounded to those bits (precw).  An endpoint given inexact (1.1) is
     * taken as its binary value, as N takes it, and is not counted. */
    long   endpoint_bits;
    /* log2 of the absolute error the endpoint cancellation guard could not
     * remove (-INFINITY: none).  A deep sample whose raised-precision
     * re-evaluation is capped by an inexact constant of the integrand keeps
     * the noise its cancellation left; its size times the node's distance to
     * the endpoint is accumulated here, and the result's precision is lowered
     * to what that error leaves (precw). */
    double guard_noise_l2;
    /* Compiled -> False, or an EvaluationMonitor (which must see every
     * sample with the variables bound): no sampler compiles the integrand,
     * every sample goes through the interpreter (ni_sample_eval). */
    bool   no_compile;
    /* Number of integration variables of this call (1: a one-dimensional
     * rule, or the outer axis of an iterated integral). */
    int    ndim;
    /* Why the rules stopped short of their goal, for the message
     * ni_warn_goal emits (NiFailKind; the most specific record is kept):
     * the count of bisections or evaluations it reports, the abscissa where
     * the error was largest (NAN: unknown) and the variable's name. */
    int         fail_kind;
    long        fail_count;
    double      fail_near;
    const char* fail_var;
    /* An explicit MaxPoints or MaxRecursion budget has run out: the
     * remaining fallback rules of the cascade must not spend past it, so the
     * run ends with the estimate it has and the specific message. */
    bool   budget_spent;
    /* The divergence screen of an oscillatory integrand on an infinite range
     * found lobes that do not decay (ni_osc_divergent): the machine pass is
     * the final one (no MPFR re-run of a divergent integral) and the phase
     * substitution, which would only move the divergence into an inner
     * call, is skipped. */
    bool   osc_divergent;
    /* This call runs at WorkingPrecision (the MPFR rules): a machine-
     * precision sample of its integrand is a probe (a detector, a scan, a
     * golden-section point), not a value its result is made of
     * (ni_eval_at raises g_ni_probe_depth around it). */
    bool   wp;
    /* This call is itself evaluated for such a probe of an enclosing
     * WorkingPrecision integral: it runs at machine precision with the
     * machine defaults, and spends nothing on refinements whose only purpose
     * is a diagnostic (the all-zero refinement behind NIntegrate::izero). */
    bool   probe;
} NiContext;

/* Nonzero while an integrand sample at machine precision is evaluated for a
 * WorkingPrecision run (NiContext.wp): an NIntegrate entered then -- the
 * inner integral of an iterated integral, an NIntegrate written in the
 * integrand -- needs only a machine value (nint.c).  Registered with
 * tc_register_unwind_counter. */
extern int g_ni_probe_depth;

/* Reasons a rule stopped short, in increasing order of specificity
 * (ni_note_fail keeps the highest). */
typedef enum {
    NI_FAIL_NONE = 0,
    NI_FAIL_SLOW,     /* no resource cap reached: slwcon                     */
    NI_FAIL_EINCR,    /* subdivision cap reached, error kept increasing: eincr */
    NI_FAIL_NCVB,     /* subdivision (MaxRecursion) cap reached: ncvb         */
    NI_FAIL_MAXP      /* the MaxPoints budget ran out: maxp                    */
} NiFailKind;

/* A fresh context (no sample out of range, no precision shortfall). */
void ni_context_init(NiContext* cx);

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
    NiContext*  cx;      /* the call's context (borrowed, never NULL)      */
    /* ni_body_nonoscillatory(body, var), cached (-1: not yet asked) */
    signed char osc_free;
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
    /* Set by the machine Gauss-Kronrod and tanh-sinh rules of the finite
     * cascade: their last run sampled nothing but exact zeros (a vanishing
     * integrand, or a feature none of its nodes reached; see
     * ni_run_1d_finite_real and NIntegrate::izero). */
    bool zero_run;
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
    /* the named rules and strategies of nint_rules.c (NI_GK is
     * "GlobalAdaptive" / "GaussKronrodRule") and its oscillatory methods */
    NI_LOCALADAPT, NI_LK, NI_CC, NI_DEOSC, NI_EXTRAPOSC,
    /* multidimensional rules (nint_multi.c / nint_nest.c) */
    NI_AQMC,           /* AdaptiveQuasiMonteCarlo (NI_AMC: AdaptiveMonteCarlo)  */
    NI_MULTIPERIODIC,  /* shifted rank-1 Korobov lattice, periodic integrands   */
    NI_DUFFY,          /* Duffy's coordinates for a vertex point singularity    */
    NI_MDRULE,         /* MultidimensionalRule: adaptive Genz-Malik cubature    */
    NI_CARTESIAN,      /* CartesianRule: nested (product) Gauss-Kronrod         */
    NI_UNIMPL          /* recognised name with no implementation yet            */
} NiMethod;

/* The panel rule, strategy and singularity handling of a "GlobalAdaptive" /
 * "LocalAdaptive" / rule-method run (nint_rules.c; the sub-options of
 * Method -> {"GlobalAdaptive", Method -> rule, ...}). */
typedef enum { NI_RULE_GK = 0, NI_RULE_LK, NI_RULE_CC, NI_RULE_NC } NiRuleKind;
typedef enum { NI_STRAT_GLOBAL = 0, NI_STRAT_LOCAL } NiStrategy;
typedef enum {
    NI_SH_AUTO = 0,    /* the double-exponential rule on the singular panel */
    NI_SH_NONE,        /* bisection only                                    */
    NI_SH_IMT,         /* x = e^(1 - 1/t) at the singular end               */
    NI_SH_DE,          /* tanh-sinh on the singular panel                   */
    NI_SH_SIDISIN      /* Sidi's sin^4 transformation of the panel          */
} NiSingHandler;
typedef struct {
    NiRuleKind    rule;
    int           points;        /* "Points"; -1: Automatic                   */
    NiStrategy    strategy;
    NiSingHandler handler;       /* "SingularityHandler"                      */
    int           sing_depth;    /* "SingularityDepth"; -1: Automatic (4),
                                  * INT_MAX: Infinity                         */
    int           max_err_incr;  /* "MaxErrorIncreases"; -1: Automatic,
                                  * INT_MAX: Infinity                         */
    int           partitioning;  /* "Partitioning"; -1: Automatic (2)         */
} NiRuleSpec;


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
    NiRuleSpec rs;          /* named rule / strategy (nint_rules.c)           */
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
    /* The call's context (nintegrate_core's, borrowed; see NiContext). */
    NiContext*   cx;
    /* Compiled -> False (true), True/Automatic (false). */
    bool         compiled_off;
    /* EvaluationMonitor's body (borrowed from the call; NULL: None). */
    Expr*        monitor;
    /* Method -> {"SymbolicPreprocessing", ...}: the automatic preprocessing
     * steps switched off (NI_PP_* bits; 0: all on, the default). */
    unsigned     pp_off;
    /* Method -> {"UnitCubeRescaling", ...}: the ranges are mapped onto the
     * unit cube before the inner Method (ucr_method, borrowed; NULL:
     * Automatic) runs; ucr_frc: "FunctionalRangeChange" (bounds that depend
     * on outer variables are rescaled too). */
    bool         ucr;
    bool         ucr_frc;
    Expr*        ucr_method;
    /* An estimate of the magnitude of the integral over the range the MPFR
     * rules are integrating (a machine-precision L1 probe, set by
     * ni_mpfr_finite; 0: none).  It turns an explicit AccuracyGoal into the
     * relative tolerance those rules take (ni_mpfr_reltol): before, they were
     * told only the PrecisionGoal, and AccuracyGoal -> 3 at WorkingPrecision
     * -> 20 still ran to ten digits (issue #271). */
    double       mp_abs_mag;
    /* An absolute error floor for one piece of a range split at its jumps
     * or kinks (ni_run_contour; 0: none): the run's goal on the whole, so a
     * piece worth nothing next to the others is not run to relative digits
     * of itself.  Reaches the MPFR rules like an AccuracyGoal, through
     * mp_abs_mag (ni_mpfr_reltol). */
    double       mp_abs_floor;
} NiOpts;

/* The preprocessing steps "SymbolicPreprocessing" switches (NiOpts.pp_off). */
enum {
    NI_PP_NO_EVENODD   = 1u << 0,  /* "EvenOddSubdivision": parity folding       */
    NI_PP_NO_PIECEWISE = 1u << 1,  /* "SymbolicPiecewiseSubdivision": splitting
                                    * at the kinks and jumps of piecewise and
                                    * lattice heads and singular points        */
    NI_PP_NO_OSC       = 1u << 2   /* "OscillatorySelection": the oscillatory
                                    * rules (phase substitution, Ooura-Mori,
                                    * contour rotation, lobe sums)             */
};
/* The Automatic method with the oscillatory rules / the parity folding /
 * the piecewise splitting selected. */
#define NI_AUTO_OSC(o)  ((o)->method == NI_AUTO && !((o)->pp_off & NI_PP_NO_OSC))
#define NI_AUTO_PAR(o)  ((o)->method == NI_AUTO && !((o)->pp_off & NI_PP_NO_EVENODD))
#define NI_AUTO_PW(o)   ((o)->method == NI_AUTO && !((o)->pp_off & NI_PP_NO_PIECEWISE))
/* The WorkingPrecision split of a range at the jumps and kinks of its
 * piecewise heads, and the iterated integral's split of an outer axis at
 * their projections, also under a named one-dimensional rule or strategy:
 * the split is symbolic preprocessing of the range, the rule then integrates
 * each smooth piece (the reference's piecewise subdivision applies to every
 * rule).  Without it a named rule bisected towards each jump of every inner
 * integral at 20 digits, and an iterated integral never finished. */
#define NI_RULE_PW(o)   (((o)->method == NI_AUTO || (o)->method == NI_GK                \
                          || (o)->method == NI_LOCALADAPT || (o)->method == NI_LK       \
                          || (o)->method == NI_CC || (o)->method == NI_DE)              \
                         && !((o)->pp_off & NI_PP_NO_PIECEWISE))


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


/* ------------------------------------------------------------------ *
 *  Limits and defaults                                                *
 * ------------------------------------------------------------------ *
 * Every resource cap and default of NIntegrate that is not a property of a
 * single rule, by name, with the reason for its value. */

/* Extra bits an MPFR run carries over the requested precision: the integrand
 * can lose digits to cancellation at off-node sample points (as in NSum); the
 * result is rounded back to the request. */
#define NI_MPFR_GUARD_BITS      64
/* PrecisionGoal of the MPFR re-run of a machine pass that left the double
 * range, unless one was given: the result carries 53 bits, and the nested
 * rules make the last few digits nearly free. */
#define NI_ESCALATED_PREC_GOAL  12.0
/* Smallest relative tolerance asked of a machine-precision rule: two digits
 * above the double's rounding unit, which no estimate can certify past. */
#define NI_MACHINE_MIN_RELTOL   1e-14
/* Gauss-Kronrod subdivisions under MaxRecursion -> Automatic, and the
 * ceiling (2^22 by MaxRecursion, at most 4e6 panels) for an explicit one:
 * enough for thousands of oscillations, bounded in memory. */
#define NI_GK_AUTO_SUBDIV       800
/* The share of its bisections (of at least NI_GK_EINCR_MIN) at which the
 * global error of the adaptive Gauss-Kronrod strategy may have increased
 * before a run that stops at its subdivision cap is reported as
 * NIntegrate::eincr rather than ::ncvb: an integrand the
 * rule resolves sheds error at nearly every bisection, so a run in which
 * more than half of them RAISED it is not converging at all (a divergent
 * 1/x on [0, 1] raises it at ~46% of its bisections: ncvb). */
#define NI_GK_EINCR_FRACTION    0.5
#define NI_GK_EINCR_MIN         50
/* PrecisionGoal of a WorkingPrecision run under PrecisionGoal -> Automatic:
 * the working precision less this many digits.  The rules then deliver
 * (nearly) every digit the result is labelled with: at WorkingPrecision - 10
 * the half-line Fourier rule stopped at ~20 of 30 labelled digits. */
#define NI_MPFR_GOAL_MARGIN     2.0
#define NI_GK_MAX_RECURSION     22
#define NI_GK_MAX_SUBDIV        4000000
/* Double-exponential level counts: Automatic, and the clamp of an explicit
 * MaxRecursion (fewer than 6 levels never reach machine precision; 24 is
 * far past the double's resolution of the step).  MPFR runs take at least
 * NI_MPFR_MIN_LEVELS, since every level adds about as many digits. */
#define NI_DE_LEVELS_AUTO       13
#define NI_DE_LEVELS_MIN        6
#define NI_DE_LEVELS_MAX        24
#define NI_MPFR_MIN_LEVELS      16
/* Equally-spaced rules (TrapezoidalRule / NewtonCotesRule / RiemannRule):
 * Automatic level counts (2^20 panels Romberg-extrapolated, 2^24 Riemann
 * panels, which converge only algebraically), the level ceiling of an
 * explicit MaxRecursion, and the evaluation cap of an unextrapolated Riemann
 * sum so an over-tight PrecisionGoal cannot grind indefinitely. */
#define NI_NCR_LEVELS_AUTO      18
#define NI_NCR_RIEMANN_LEVELS_AUTO 22
#define NI_NCR_MAX_LEVELS       29
#define NI_NCR_RIEMANN_MAX_EVAL 4000000
/* Interior points taken from Exclusions (and principal-value poles from the
 * interior nodes of a range): a fixed array, far more than a hand-written
 * list holds; points past it are dropped. */
#define NI_MAX_EXCLUSIONS       64
/* Integration variables NIntegrate localises while it pre-evaluates the
 * integrand (and binds for the held-integrand probe). */
#define NI_MAX_VARS             16
/* Monte Carlo: largest dimension (the samplers' stack arrays), default point
 * budget, and default relative goal (~2 digits, the statistical rule's own
 * resolution at that budget). */
#define NI_MC_MAX_DIM           MC_MAX_DIM
#define NI_MC_DEFAULT_POINTS    2000000
#define NI_MC_DEFAULT_RELTOL    1e-2
/* Largest dimension the Genz-Malik cubature takes: its 2^d + O(d^2) rule
 * nodes per region (4409 at 12, 33249 at 15) make higher dimensions
 * randomised QMC's.  From NI_CUB_RQMC_DIM on, a box the cubature does not
 * finish within its budget falls back to randomised QMC (the smaller error
 * estimate wins). */
#define NI_CUB_MAX_DIM          15
#define NI_CUB_RQMC_DIM         6
#define NI_CUB_HIGHDIM_EVALS    2000000L
#define NI_CUB_SMOOTH_HEADROOM  0.1
/* ni_try_cubature modes: Automatic (warns on a missed goal), the plain
 * MultidimensionalRule (no singular retries), and a trial that declines a
 * missed goal so another rule can run. */
#define NI_CUB_AUTO             0
#define NI_CUB_PLAIN            1
#define NI_CUB_TRY              2
#define NI_CUB_RQMC             3   /* randomised QMC only (a region integrand) */
/* Region integrands (Boole, UnitStep) over a constant box are integrated by
 * the nested rule with exact breakpoints up to this dimension; above it the
 * nested cost (~(21 n)^d samples) is randomised QMC's. */
#define NI_NEST_REGION_MAX_DIM  4
/* Highest collocation order of the Levin rule (a dense solve per order). */
#define NI_LEVIN_MAX_ORDER      64
/* Outer-axis evaluation caps of the two-dimensional Levin rule: an outer
 * axis that does not settle (an oscillatory endpoint singularity) returns
 * its best estimate in finite time; the factored-once path is far cheaper
 * per sample, so it gets the higher cap. */
#define NI_LEVIN_ND_EVALS       6000
/* Smallest phase change (radians) along an axis for Automatic to reduce it by
 * the two-dimensional Levin rule: two periods; below it the integrand is
 * smooth and the cubature is far cheaper. */
#define NI_LEVIN_ND_MIN_PHASE   (4.0 * M_PI)
#define NI_LEVIN_ND_EVALS_PREP  50000
/* Lobes integrated between the zeros on a half line (machine and MPFR
 * oscillatory fallbacks), and by the phase-coordinate rule, whose lobes are
 * cheap and converge geometrically under Wynn's epsilon. */
#define NI_OSC_HALFLINE_LOBES   600
#define NI_PHASE_COORD_LOBES    2000
#define NI_GD_MAX_EXTRA 16384L
#define NI_SING_MAX_DEGREE 24   /* polynomial singular arguments (also below) */
#define NI_SING_MAX 32
#define NI_SING_ANALYTIC  1   /* Log[u], u^p: singular where u = 0              */
#define NI_SING_PIECEWISE 2   /* kinks and jumps of the piecewise heads         */
#define NI_SING_LATTICE   4   /* jumps of Floor/Ceiling/Round/Mod/... of a polynomial */
#define NI_SING_BRANCH    8   /* Log[u], u^p with p not an integer (no poles)        */

/* ---- nint_sample.c ---- */
bool ni_to_double_real(Expr* e, double* out);
bool ni_to_complex(Expr* e, double _Complex* out);
bool ni_beyond_double(const Expr* e);
void ni_bind_snapshot(NiBind* b, const char* name);
void ni_bind_clear_temp(SymbolDef* def);
void ni_bind_set(NiBind* b, Expr* value);
void ni_bind_restore(NiBind* b);
void ni_ctx_init(NiCtx* c, Expr* body, NiBind* bind, NumericSpec spec,
                 NiContext* cx);
void ni_ctx_rebody(NiCtx* c, Expr* body);
bool ni_ctx_osc_free(NiCtx* c);
Expr* ni_sample_eval(Expr* body);
Expr* ni_sample_eval_aux(Expr* body);   /* no EvaluationMonitor: a bound, not a sample */
bool ni_sample_machine(void* vctx, double x, double _Complex* out);
#ifdef USE_MPFR
Expr* ni_widen_numbers(const Expr* e, long bits);
#endif
#ifdef USE_MPFR
bool ni_sample_mpfr(void* vctx, const mpfr_t x, mpfr_t out_re, mpfr_t out_im);
#endif
int ni_probe_machine(NiCtx* c, double x, double _Complex* v);
/* EvaluationMonitor: a binding frame that installs `monitor` (NULL: shadows
 * an enclosing call's monitor) for ni_sample_eval to evaluate after every
 * integrand sample; returns the frame token for ni_monitor_pop.  Unwind-safe
 * (a binding frame, drained by a TimeConstrained timeout). */
int  ni_monitor_push(Expr* monitor);
void ni_monitor_pop(int token);
bool ni_monitor_active(void);
void ni_monitor_init(void);
bool ni_check_numeric(Expr* body, const char* var, double a, double b,
                      NiContext* cx);

/* ---- nint_options.c ---- */
void ni_opts_init(NiOpts* o, NiContext* cx);
NcrRuleKind ni_ncr_kind(const NiOpts* o);
bool ni_infinity_dir(Expr* e, double _Complex* dir);
void ni_classify(Expr* e, NiBound* b);
Expr* ni_num_endpoint(Expr* e);
bool ni_method_implemented(NiMethod m);
bool ni_is_option_arg(Expr* e);
bool ni_is_known_option_arg(Expr* e);
bool ni_check_goals(const NiOpts* o);
void ni_warn_optx(const Expr* key, const Expr* where);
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
#ifdef USE_MPFR
Expr* ni_mpfr_result(mpfr_t re, mpfr_t im, double sign, bool conv,
                     double abserr, const NiOpts* o);
#endif
Expr* ni_finish_precision(Expr* out, const NiOpts* o);
void ni_warn(const char* tag, const char* fmt, ...);
Expr* ni_from_complex_d(double _Complex c);
#ifdef USE_MPFR
/* The L1 norm of the integrand over [a, b] at machine precision (a 16-point
 * Gauss rule; 0 when a sample has no finite double value). */
double ni_mpfr_l1_probe(NiCtx* ctx, double a, double b);
Expr* ni_cap_precision(Expr* out, double noise_l2, long target_bits,
                               bool endpoint);
#endif
#ifdef USE_MPFR
Expr* ni_mpfr_build(const mpfr_t re, const mpfr_t im, long target_bits);
Expr* ni_round_result(Expr* out, long bits);
#endif
void ni_warn_goal(const NiOpts* o, double achieved_err, double result_mag);
bool ni_samples_short(const NiOpts* o);
/* Record why a rule stopped short (NiFailKind; the most specific record is
 * kept), for the message ni_warn_goal emits. */
void ni_note_fail(NiContext* cx, int kind, long count, double near,
                  const char* var);
/* Record the verdict of an adaptive Gauss-Kronrod run (budgets as passed to
 * it, variable name and the affine map of its abscissa) -- maxp, ncvb,
 * eincr or slwcon -- and mark an explicit MaxPoints / MaxRecursion budget as
 * spent.  Nothing when it converged. */
void ni_note_gk(const NiOpts* o, const GkResult* R, int max_subdiv,
                long max_eval, const char* var, double x_scale,
                double x_shift);
#ifdef USE_MPFR
void ni_warn_goal_mpfr(const NiOpts* o, bool in_range,
                              double achieved_err, double result_mag);
#endif

/* ---- nint_preproc.c ---- */
bool ni_body_nonoscillatory(const Expr* body, const char* var);
bool ni_mentions(const Expr* e, const char* name);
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
int ni_interior_singular_points(Expr* body, const char* var, double a, double b,
                                       Expr** roots, double* vals, int maxn, int mode);
int ni_poly_real_roots_in(Expr* const* us, int nu, const char* var, double a, double b,
                          Expr** roots, double* vals, int maxn);
double* ni_level_breakpoints(Expr* body, const char* var, double a, double b, int* nout);
double* ni_machine_breakpoints(Expr* body, const char* var, double a, double b, int* nout);
Expr* ni_ev(const char* head, Expr** args, size_t n, const char* var);
Expr* ni_ev2(const char* head, Expr* a, Expr* b, const char* var);
Expr* ni_try_phase_substitution(Expr* body, const char* var, Expr* amin,
                                       Expr* amax, Expr* const* opts, size_t nopts);
double* ni_piecewise_breakpoints(Expr* body, const char* var, double a, double b,
                                        int* nout);
bool ni_symbolic_swell(Expr* held, Expr* evald);
bool ni_poly_eval_machine(const Expr* u, const char* var, double x, double* out);
bool ni_singular_at(const Expr* body, const char* var, double c, double span);
Expr* ni_shift_about(const Expr* body, const char* var, double c, double s, double span);
Expr* ni_shift_about_exact(const Expr* body, const char* var, double c, double s, double span,
                           const Expr* cx);
int ni_peak_features(const Expr* body, const char* var, double* centres, double* widths,
                     int maxn);
int ni_parity(const Expr* body, const char* var);
bool ni_parity_possible(NiCtx* c, double scale);
bool ni_held_body_numeric(Expr* body, Expr** specs, size_t nspecs);

/* ---- nint_finite.c ---- */
#ifdef USE_MPFR
bool ni_try_levin_collocation_mpfr(NiCtx* ctx, double a, double b,
                                          const NiOpts* o, double min_phase,
                                          bool* weak, mpfr_t re, mpfr_t im,
                                          bool* conv);
#endif
void ni_ncr_budget(const NiOpts* o, int* max_levels, long* max_eval);
bool ni_osc_endpoint_probe(NiOseSign probe, void* pc, bool* gaveup);
bool ni_osc_endpoint_machine(NiCtx* c, double a, double b, int side, bool* gaveup);
bool ni_pm_invert(NiPhaseMap* pm, double v, double* dout);
bool ni_pm_sample(void* vp, double v, double _Complex* out);
bool ni_pm_detect(const Expr* body, const char* var, LevinKernel* kind,
                         Expr** g, Expr** gp, Expr** amp);
void ni_pm_teardown(NiPhaseMap* pm);
bool ni_pm_setup(NiCtx* ctx, double a, double b, int side, NiPhaseMap* pm);
NiAtt ni_core_finite(NiCtx* ctx, double a, double b, const NiOpts* o);
void ni_warn_izero(const NiOpts* o);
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
/* The divergence screen (osc_tail_divergent_machine) of an oscillatory
 * integrand on [a, oo), or on (-oo, -a] through x = -u when `reflect`:
 * true when its half-period integrals do not decay, with the last lobe
 * magnitude in *lobe.  Samples at machine precision, muted, and leaves the
 * call's context as it found it. */
bool ni_osc_divergent(Expr* body, const char* var, double a, bool reflect,
                      const NiOpts* o, double* lobe);

/* ---- nint_contour.c ---- */
Expr* ni_run_contour(Expr* body, const char* var,
                            const double _Complex* nodes, int nnodes,
                            const NiOpts* o);
Expr* ni_run_ray(Expr* body, const char* var, double _Complex z0,
                        double _Complex dir, double sign, const NiOpts* o);
Expr* ni_run_pv(Expr* body, const char* var, double a, double b,
                       double* pts, int npts, const NiOpts* o);

/* ---- nint_rules.c ---- */
/* The named rule methods and strategies run the integral (NI_GK,
 * NI_LOCALADAPT, NI_LK, NI_CC). */
bool ni_rules_engaged(const NiOpts* o);
/* A finite real parameter interval through ctx's machine sampler. */
NiAtt ni_rules_core_finite(NiCtx* ctx, double a, double b, const NiOpts* o);
#ifdef USE_MPFR
/* The same at the working precision (ctx in MPFR mode); (re, im) at o->bits. */
bool ni_rules_mpfr_finite(NiCtx* ctx, mpfr_srcptr a, mpfr_srcptr b, const NiOpts* o,
                          mpfr_t re, mpfr_t im, double* abserr);
bool ni_rules_mpfr_auto_bisect(NiCtx* ctx, mpfr_srcptr a, mpfr_srcptr b, const NiOpts* o,
                               long max_eval, mpfr_t re, mpfr_t im, double* abserr);
#endif
/* Infinite real ranges under a named rule method, and the oscillatory methods
 * on any real range.  *handled false: not this module's (nothing done). */
Expr* ni_rules_dispatch_1d(Expr* body, const char* var, const NiBound* lo,
                           const NiBound* hi, const NiOpts* o, bool* handled);

/* ---- nint_multi.c ---- */
/* nint_region.c: NIntegrate[f, ..., {x, y, ...} \[Element] reg, ...] -- the
 * region lowered to ordinary iterated integrals (see the file comment). */
bool  ni_is_region_spec(const Expr* e);
/* The integral, or NULL (unevaluated; a message has been emitted when the
 * region itself is the reason).  body: the evaluated integrand (borrowed). */
Expr* ni_region_integrate(Expr* body, Expr* res, size_t pos_end);
/* A numeric bounding box of the full-dimensional region `reg` in nv
 * coordinates (false: unknown). */
bool ni_region_bbox(const Expr* reg, size_t nv, double* lo, double* hi);
bool ni_body_has_region(const Expr* e);
Expr* ni_region_to_piecewise(const Expr* e);
void ni_region_boundaries(const Expr* e, bool in_cond, Expr*** out,
                                 size_t* n, size_t* cap);
/* A lattice head's argument u (borrowed): it jumps where u = off + k period
 * (period, off owned exact expressions). */
typedef struct { const Expr* u; Expr* period; Expr* off; } NiLattice;
void ni_region_lattice(const Expr* e, NiLattice** out, size_t* n, size_t* cap);
bool ni_body_piecewise(const Expr* body, Expr** specs, size_t d);
int ni_piecewise_outer_points(const Expr* body, Expr** specs, size_t d, double a, double b,
                              Expr** roots, double* vals, int maxn);
Expr* ni_run_mc(Expr* body, Expr** specs, size_t d, const NiOpts* o, NiMethod method);
bool ni_cub_mpfr_goal_ok(const NiOpts* o);
Expr* ni_try_cubature(Expr* body, Expr** specs, size_t d, const NiOpts* o, int mode);
Expr* ni_multidim(Expr* res, size_t argc, size_t pos_end, const NiOpts* o, bool* done);

/* ---- nint_nest.c ---- */
Expr* ni_try_nested(Expr* body, Expr** specs, size_t d, const NiOpts* o, bool region);
Expr* ni_try_levin_nd(Expr* body, Expr** specs, size_t nspecs,
                             const NiOpts* o);

#endif /* MATHILDA_NINT_INTERNAL_H */
