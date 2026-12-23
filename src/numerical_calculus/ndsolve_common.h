/* Mathilda — NDSolve shared infrastructure.
 *
 * NDSolve is factored into two independent axes ("two-way modularity"):
 *
 *   1. Problem class.  A user problem (ODE IVP; later BVP/DAE/PDE) is compiled
 *      by the front-end in ndsolve.c into a first-order autonomous-or-not system
 *
 *          dY/dt = f(t, Y),   Y in R^d,   Y(t0) = Y0
 *
 *      captured by `NdProblem`.  Higher-order ODEs are reduced to first order;
 *      complex-valued ODEs are realified (Re/Im split, dimension doubled) so the
 *      entire real machinery below is reused.
 *
 *   2. Numerical method.  Each integrator (Euler, Midpoint, RK4, DOPRI5,
 *      BackwardEuler, BDF, Adams, ...) is a self-contained module exposing the
 *      common `NdStepper` vtable and implementing only *single-step* logic.  A
 *      single shared adaptive driver (`nd_integrate`) owns the time loop,
 *      step-size control, rejection, monitors and sample collection.
 *
 * The RHS sampler evaluates the symbolic reduced right-hand sides at numeric
 * points by Block-localizing the reduced-state symbols and the independent
 * variable, following the NIntegrate binding pattern (src/numerical_calculus/
 * nint.c).  Symbolic Jacobians and the dense linear solve reused by the
 * implicit steppers follow the FindRoot pattern (src/numerical_roots/findroot.c).
 */
#ifndef NDSOLVE_COMMON_H
#define NDSOLVE_COMMON_H

#include "../expr.h"
#include "../symtab.h"
#include "../numeric.h"
#include <stdbool.h>
#include <stddef.h>

/* ------------------------------------------------------------------ *
 *  Block-style variable binding (mirrors nint.c's NiBind)             *
 * ------------------------------------------------------------------ */
typedef struct {
    const char* name;      /* interned symbol name (borrowed)         */
    int         token;     /* binding frame (modular.h mth_bind_push) */
    bool        valid;
} NdBind;

void nd_bind_snapshot(NdBind* b, const char* name);
void nd_bind_set(NdBind* b, Expr* value);   /* value is copied internally */
void nd_bind_restore(NdBind* b);

/* Coerce a real-valued numeric leaf (Integer/Real/BigInt/Rational/MPFR) to a
 * double.  Returns false, leaving *out untouched, for anything non-real. */
bool nd_to_double(const Expr* e, double* out);

/* ------------------------------------------------------------------ *
 *  Small expr helpers shared by the ODE and MOL/PDE front-ends        *
 * ------------------------------------------------------------------ */
/* head[a] / head[a, b] — `head` is an interned/plain symbol name; the argument
 * Exprs are consumed into the new call. */
Expr* nd_call1(const char* head, Expr* a);
Expr* nd_call2(const char* head, Expr* a, Expr* b);

/* Evaluate + numericalize `e` (borrowed) to a finite double under `spec`.
 * Returns false (leaving *out untouched) if it does not reduce to a real. */
bool nd_eval_to_double(Expr* e, NumericSpec spec, double* out);

/* Apply {lits[i] -> subs[i]} to `body` (CONSUMED) via ReplaceAll, evaluating.
 * The lits/subs arrays are borrowed (copied internally).  Returns the rewritten
 * expression (caller owns). */
Expr* nd_replace_all(Expr* body, Expr** lits, Expr** subs, size_t n);
/* Its fast path for literal left sides (ndsolve_rk.c); NULL = not applicable,
 * body untouched. */
Expr* nd_replace_literal_fast(Expr* body, Expr** lits, Expr** subs, size_t n);

/* ------------------------------------------------------------------ *
 *  Compiled linear operator (fast path)                               *
 * ------------------------------------------------------------------ *
 * When the reduced RHS is linear in the state — dY/dt = A·Y + s(t) with a
 * constant matrix A — the method-of-lines front-end compiles it into this
 * numeric operator so the driver evaluates the RHS by a (banded) matrix–vector
 * product instead of re-evaluating symbolic expressions, uses A directly as the
 * exact Jacobian, and solves the implicit iteration matrix with a banded LU. */
typedef struct {
    size_t  n;              /* system size (= d)                              */
    double* A;              /* constant n*n matrix, row-major (owned)         */
    int     kl, ku;         /* lower/upper half-bandwidth of the nonzeros     */
    bool    banded;         /* narrow enough for the banded solve             */
    double* s0;             /* constant forcing vector (n), or NULL           */
    Expr**  st;             /* per-node time-dependent forcing (n), or NULL   */
    bool    time_forcing;   /* forcing depends on t (use st, bind t per call) */
    /* BLAS/LAPACK band storage of A (column-major, ld = kl+ku+1), packed once
     * at build time when `banded` and built with USE_LAPACK; NULL otherwise.
     * A(i,j) lives at AB[(ku + i - j) + j*(kl+ku+1)].  Feeds cblas_dgbmv for the
     * matvec and seeds the dgbtrf factor band for the implicit solve. */
    double* AB;
} NdOperator;

void nd_operator_free(NdOperator* op);

/* out = A·Y for the compiled operator (banded BLAS dgbmv, dense BLAS dgemv, or a
 * scalar fallback), no forcing term.  out and Y are length op->n. */
void nd_operator_matvec(const NdOperator* op, const double* Y, double* out);

/* Compiled nonlinear RHS (ndsolve_compile.{c,h}); opaque here. */
typedef struct NdCompiled NdCompiled;

/* Banded no-pivot LU solve of the n*n dense matrix `M` (nonzeros within
 * bandwidth kl/ku) against `b` (overwritten with the solution).  Returns false
 * on a (near-)zero pivot, so the caller can fall back to the dense solve. */
bool nd_banded_solve(size_t n, int kl, int ku, double* M, double* b);

/* Solve (I - coef*A)·x = b for the compiled operator `op` (constant Jacobian).
 * Builds and LU-factors the iteration matrix ONCE per call; when `op` is banded
 * and LAPACK is present this uses the pivoted banded factor/solve, else a dense
 * pivoted (or scalar-fallback) path.  `b` is overwritten with x.  Returns false
 * only on a singular iteration matrix.  For reuse across Newton iterations with
 * the SAME coef, see nd_iter_factor / nd_iter_solve below. */
typedef struct NdIterFactor NdIterFactor;
/* Build+factor (I - coef*A); reused across Newton iterations at fixed coef. */
NdIterFactor* nd_iter_factor(const NdOperator* op, size_t d, double coef,
                             const double* Jdense);
/* Solve using a prebuilt factor; `b` overwritten with the solution. */
bool nd_iter_solve(NdIterFactor* F, double* b);
void nd_iter_factor_free(NdIterFactor* F);

/* ------------------------------------------------------------------ *
 *  Compiled problem: dY/dt = f(t, Y)                                  *
 * ------------------------------------------------------------------ */
/* Resolved tolerances (see nd_resolve_tol). */
typedef struct { double rtol, atol; } NdTol;

typedef struct NdProblem NdProblem;

struct NdProblem {
    size_t   d;             /* reduced first-order dimension                 */

    /* symbolic evaluation context (owned unless noted) */
    NdBind   bind_t;        /* bind for the independent variable t            */
    NdBind*  bind_y;        /* array[d], one per reduced-state symbol         */
    Expr**   f;             /* array[d] reduced RHS bodies f_i(t, Y) (owned)  */
    Expr**   ysym;          /* array[d] reduced-state symbol Exprs (owned)    */
    NumericSpec spec;       /* machine double vs MPFR                          */
    Expr*    eval_monitor;  /* borrowed EvaluationMonitor body, or NULL       */
    NdOperator* op;         /* compiled linear fast path, or NULL (owned)     */
    NdCompiled* compiled;   /* compiled nonlinear RHS fast path, or NULL      */
    bool     compile_failed;/* nonlinear RHS could not be compiled (use eval) */

    /* MPFR (high-WorkingPrecision) RHS fast path: one autocompiled program per
     * reduced component, built lazily in nd_rhs_mpfr.  ac_prec_tried gates the
     * one-shot build; ac_prec_ok means every component compiled (and no
     * EvaluationMonitor is attached, matching the machine path). */
    struct AutoCompiled** ac_prec;   /* array[d] or NULL (owned) */
    bool     ac_prec_tried;
    bool     ac_prec_ok;

    /* Jacobian (implicit steppers only; built lazily, owned) */
    Expr***  jac;           /* jac[i][j] = D[f_i, y_j], or NULL entry -> FD    */
    bool     jac_built;

    /* domain + initial state */
    const char* tvar;       /* interned independent-variable name (borrowed)  */
    double   t0, tmin, tmax;
    double*  Y0;            /* array[d] (owned)                               */
    /* The same data as given, before rounding to double (owned, each may be
     * NULL): the arbitrary-precision driver reads the initial point, the
     * initial state and the interval ends from these at the working
     * precision, so a 40-digit initial condition is not cut to 16 digits. */
    Expr*    t0_expr;
    Expr*    tmin_expr;
    Expr*    tmax_expr;
    Expr**   Y0_expr;       /* array[y0_expr_n] or NULL                       */
    size_t   y0_expr_n;

    /* resolved tolerances, set by the driver before stepping (for implicit
     * steppers' Newton convergence test). */
    struct { double rtol, atol; } tol;

    /* FSAL (first-same-as-last) state, owned by the adaptive driver during an
     * integration.  For an FSAL stepper (DOPRI5) the last stage of an accepted
     * step equals f at the new point, which is both the next step's first stage
     * and the node slope — so it is computed once, not three times.  `fsal_cur`
     * holds f(t, Y) for the current step (the reusable first stage); the stepper
     * writes f(t+h, Ynew) into `fsal_pending`, which the driver promotes to
     * `fsal_cur` (and the node slope) on acceptance.  fsal==false disables it. */
    bool     fsal;
    double*  fsal_cur;      /* f(t, Y): reusable stage-1 (length d)  */
    double*  fsal_pending;  /* f(t+h, Ynew): stage-7 (length d)      */

    /* result assembly: mapping reduced components -> dependent functions */
    size_t   nfun;          /* number of dependent functions                  */
    size_t   nfun_all;      /* ... including unrequested unknowns (0 = nfun)   */
    const char** fun_names; /* array[nfun] interned names (borrowed)          */
    size_t*  fun_state0;    /* array[nfun] reduced index of each function's y  */
    bool     fun_applied;   /* NDSolve[..,u[x],..] -> return u[x] -> IF form   */
    bool     realified;     /* complex system split into Re/Im (dim doubled)   */
    /* WhenEvent events (ndsolve_events.{c,h}), or NULL when there are none
     * (owned; freed with nd_events_free). */
    struct NdEvents* events;
    size_t   d_complex;     /* original complex dimension when realified       */
    /* [autoorder] Taylor node derivatives K of the result's Hermite pieces
     * (degree 2K + 1); 0 = the default 3.  The explicit driver raises it for
     * a pair whose steps outrun the degree-7 piece (ndsolve_rk.c). */
    int      node_k;

    /* Problem-supplied numerics (the vectorised method of lines,
     * ndsolve_molvec.c; finite elements, fem_time.c).  When set, nd_rhs_real
     * and nd_jacobian_real dispatch to them before anything else; hook_ctx is
     * the owner's state.  jac_csr_hook is the sparse Jacobian itself (CSR, d
     * rows, int64 indices, owned by the problem and valid until the next
     * call), which the stiff family (ndsolve_stiff_la.c) factors as a band or
     * sparse iteration matrix: prefer it to the dense jac_hook, O(d^2).
     * [hooks] The mass-matrix form: when mass_rp is set the system is
     * M y' = g(t, y) with the constant sparse M (CSR d x d, borrowed, valid
     * for the integration); jac_csr_hook is then dg/dy, and rhs_hook still
     * returns f = M^-1 g.  The stiff family factors a M - dg/dy, never the
     * dense M^-1 dg/dy. */
    bool (*rhs_hook)(NdProblem* P, double t, const double* Y, double* out);
    bool (*jac_hook)(NdProblem* P, double t, const double* Y, double* Jdense);
    bool (*jac_csr_hook)(NdProblem* P, double t, const double* Y, const int64_t** rp,
                         const int64_t** ci, const double** x);
    const int64_t* mass_rp;   /* [hooks] mass matrix (NULL: the identity)     */
    const int64_t* mass_ci;
    const double*  mass_x;
    /* [hooks] the second-order form: y = (U, V) with U' = V in the first d/2
     * rows (M = I, Jacobian [0 I] there); the stiff family then factors the
     * d/2 x d/2 Schur complement on V instead of the d x d matrix. */
    bool           hook_second_order;
    /* [hooks] planar coordinates of the factored unknowns (2 each: all d, or
     * the d/2 V unknowns of the second-order form; borrowed) or NULL: a
     * symmetric positive definite iteration matrix is then factored by the
     * geometric nested-dissection Cholesky (fem_chol.h). */
    const double*  hook_xy;
    void*    hook_ctx;
    /* Extra inputs of the right-hand side besides t and the state: the
     * delayed values z_m = u^(j)(t - tau_m) of a delay equation
     * (ndsolve_delay.{c,h}), filled by the sampler before every evaluation.
     * The compiled RHS takes them as arguments after t; the interpreted one
     * binds the symbols. */
    struct NdDelay* delay;   /* owned, or NULL                                  */
    size_t   nextra;
    Expr**   extra_sym;      /* [nextra] symbols (owned)                        */
    NdBind*  bind_extra;     /* [nextra]                                        */
    double*  extra_val;      /* [nextra] current values (owned)                 */
};

/* Problems whose RHS compiled / fell back to the interpreter (statistics). */
extern int64_t g_nd_rhs_compiled, g_nd_rhs_interpreted;

/* Evaluate the reduced RHS at (t, Y): writes out[0..d-1] = f(t, Y).
 * Returns false if any component fails to numericalize to a finite double. */
bool nd_rhs_real(NdProblem* P, double t, const double* Y, double* out);

/* Bind t and every reduced-state symbol to the numeric point (t, Y), and
 * evaluate a bound expression to a finite machine double (false otherwise).
 * Shared by the RHS sampler and the event layer (ndsolve_events.c). */
void nd_bind_point(NdProblem* P, double t, const double* Y);
bool nd_eval_bound(NdProblem* P, Expr* e, double* out);

/* Run a StepMonitor / EvaluationMonitor body; a Throw or Abort[] it raises is
 * parked so the NDSolve call unwinds with it (eval_unwind_pending() is then
 * true and every loop must stop).  nd_park_user_unwind parks an evaluated
 * result of user code the same way. */
void nd_fire_monitor(Expr* m);
void nd_park_user_unwind(const Expr* r);

/* Free the MPFR RHS compiled fast path (P->ac_prec[0..d-1]).  Safe on NULL and
 * idempotent; called from every NdProblem teardown site (ndsolve.c + MoL). */
void nd_ac_prec_free(NdProblem* P);

/* Evaluate the Jacobian J[i*d+j] = df_i/dY_j at (t, Y) into a dense row-major
 * buffer (d*d doubles).  Uses the symbolic Jacobian where available and a
 * central finite-difference fallback otherwise.  Returns false on failure. */
bool nd_jacobian_real(NdProblem* P, double t, const double* Y, double* Jout);

/* ------------------------------------------------------------------ *
 *  Options                                                            *
 * ------------------------------------------------------------------ */
/* Step budget used when MaxSteps is Automatic, i.e. when the user did not ask
 * for a wall. It is a runaway backstop, NOT a resolution knob.
 *
 * It used to be 10000, and that number silently produced WRONG ANSWERS on any
 * routine long-horizon solve. A harmonic oscillator over {t, 0, 1000} at the
 * default 8-digit goal needs ~60000 adaptive steps; the driver stopped at
 * 10000, returned an InterpolatingFunction covering only the part it reached,
 * and evaluating at t = 1000 then EXTRAPOLATED off the end -- x[1000] came back
 * as 1.78e6 where Cos[1000] = 0.5624. Both scipy and Mathematica answer 0.5624.
 * The failure is invisible in a timing: quitting early is fast.
 *
 * A large backstop is safe here because exhausting it is not how a divergent
 * problem ends. The driver has an independent step-size-underflow guard
 * (ND_ERR_STEPSIZE / ND_ERR_NONCONV) that fires when the controller collapses,
 * which is what actually catches a blow-up or a Newton failure. MaxSteps is
 * only reached by a problem that is making real progress and simply needs more
 * steps than a fixed guess allowed.
 *
 * An EXPLICIT MaxSteps -> n stays a hard wall, exactly as before: a user who
 * names a budget is asking to be stopped at it. */
#define ND_AUTO_MAX_STEPS ((int64_t)2000000)

typedef struct {
    const char* method;        /* interned method name, or NULL = Automatic   */
    Expr*       method_subopts;/* borrowed List of Rule suboptions, or NULL   */
    NumericSpec spec;          /* machine vs MPFR                             */
    long        wp_bits;       /* working precision in bits (MPFR)            */
    double      acc_goal;      /* digits; -1 = Automatic; HUGE_VAL = Infinity  */
    double      prec_goal;     /* digits; -1 = Automatic; HUGE_VAL = Infinity  */
    int64_t     max_steps;     /* -1 = Automatic (see ND_AUTO_MAX_STEPS)     */
    double      max_step_size; /* <= 0 => unbounded                          */
    double      max_step_fraction; /* default 1/10                           */
    double      starting_step; /* <= 0 => automatic (Hairer)                 */
    int         interp_order;  /* -1 => Automatic (3, cubic Hermite); ND_INTERP_ORDER_ALL */
    Expr*       step_monitor;  /* borrowed, or NULL                          */
    Expr*       eval_monitor;  /* borrowed, or NULL                          */
    Expr*       norm_function; /* borrowed, or NULL (reserved)               */
} NdOpts;

/* InterpolationOrder -> All: the method's own dense output adds interior nodes. */
#define ND_INTERP_ORDER_ALL 1000

void nd_opts_default(NdOpts* o);

/* Resolved tolerances from goals + working precision. */
NdTol nd_resolve_tol(const NdOpts* o);

/* ------------------------------------------------------------------ *
 *  Stepper vtable (method axis)                                       *
 * ------------------------------------------------------------------ */
typedef enum {
    ND_ADAPTIVE  = 1u << 0,  /* single_step fills Yerr (embedded estimate)    */
    ND_IMPLICIT  = 1u << 1,  /* needs Jacobian + Newton per step              */
    ND_MULTISTEP = 1u << 2,  /* keeps history; needs startup + reset          */
    ND_FSAL      = 1u << 3,  /* first-same-as-last: K[0..d) reusable next step */
    /* explicit one-step family (ndsolve_rk.h): nd_integrate hands the whole
     * integration to nd_rk_integrate, which reads Method's sub-options */
    ND_SELF_DRIVEN = 1u << 4
} NdStepperFlags;

typedef struct NdStepper NdStepper;

struct NdStepper {
    const char* name;
    unsigned    flags;
    int         order;      /* order p of the propagated solution             */
    int         err_order;  /* order of the embedded/effective error estimate */
    int         stages;     /* s: K scratch length is stages*d                */

    /* Advance one step of size h from (t, Y).  Writes Ynew[0..d).  If
     * ND_ADAPTIVE, also writes Yerr[0..d) (per-component local error).
     * K (length stages*d, may be NULL if stages==0) may cache stage
     * derivatives for FSAL / dense output.  Returns false to signal a failed
     * step (the driver then reduces h). */
    bool (*single_step)(const NdStepper* S, NdProblem* P,
                        double t, const double* Y, double h,
                        double* Ynew, double* Yerr, double* K);

    const char* doc;        /* docstring for NDSolve`Name                     */
};

/* Registry: look up a stepper by (interned or plain) method name.  NULL if
 * unknown.  "Automatic"/NULL resolves to the default non-stiff method. */
const NdStepper* nd_lookup_stepper(const char* name);
const NdStepper* nd_default_stepper(void);
/* Enumerate all steppers (for registration of NDSolve`Name builtins). */
size_t           nd_stepper_count(void);
const NdStepper* nd_stepper_at(size_t i);

/* Steppers defined in the per-method modules. */
extern const NdStepper nd_stepper_explicit_euler;
extern const NdStepper nd_stepper_explicit_midpoint;
extern const NdStepper nd_stepper_rk4;
extern const NdStepper nd_stepper_dopri5;
extern const NdStepper nd_stepper_backward_euler;
extern const NdStepper nd_stepper_implicit_trapezoid;
extern const NdStepper nd_stepper_bdf;
extern const NdStepper nd_stepper_adams;
/* explicit one-step family (ndsolve_rk*.c, ND_SELF_DRIVEN) */
extern const NdStepper nd_stepper_erk;
extern const NdStepper nd_stepper_rk23;
extern const NdStepper nd_stepper_rk45;
extern const NdStepper nd_stepper_dop853;
extern const NdStepper nd_stepper_explicit_modified_midpoint;
extern const NdStepper nd_stepper_extrapolation;
extern const NdStepper nd_stepper_doublestep;
extern const NdStepper nd_stepper_projection;
extern const NdStepper nd_stepper_orthoproj;
extern const NdStepper nd_stepper_sprk;
extern const NdStepper nd_stepper_composition;
extern const NdStepper nd_stepper_splitting;
extern const NdStepper nd_stepper_locallyexact;

/* ------------------------------------------------------------------ *
 *  Shared numeric helpers used by steppers                            *
 * ------------------------------------------------------------------ */

/* Weighted RMS norm of e against the per-component scale sc_i = atol+rtol|y_i|,
 * blending the current and proposed states y and ynew for the scale. */
double nd_wrms_norm(size_t d, const double* e, const double* y,
                    const double* ynew, NdTol tol);

/* Dense linear solve A x = b (A is n*n row-major, destroyed; b length n,
 * overwritten with the solution).  Gaussian elimination, partial pivoting.
 * Returns false iff A is singular. */
bool nd_dense_solve(size_t n, double* A, double* b);

/* Newton solve of the implicit stage residual for the theta-method family used
 * by the implicit steppers:  Ynew = Ybase + h*theta*f(t1, Ynew) + rhs_const,
 * i.e. solves  G(Z) = Z - Ybase - h*theta*f(t1, Z) - rhs_const = 0.
 * `rhs_const` may be NULL (treated as 0).  Writes the converged Z into Ynew,
 * returns false on non-convergence.  Reused by BackwardEuler (theta=1,
 * Ybase=Yn), ImplicitTrapezoid (theta=1/2, rhs_const=h/2 f(tn,Yn)) and BDF. */
bool nd_newton_theta(NdProblem* P, double t1, const double* Ybase,
                     double h, double theta, const double* rhs_const,
                     const double* Zguess, double* Ynew, NdTol tol);

/* ------------------------------------------------------------------ *
 *  Solution accumulation + adaptive driver                            *
 * ------------------------------------------------------------------ */
typedef struct {
    size_t  n, cap;
    size_t  d;
    double* ts;   /* n            */
    double* Ys;   /* n*d          */
    double* dYs;  /* n*d (slopes) */
} NdSolution;

void nd_solution_init(NdSolution* s, size_t d);
void nd_solution_free(NdSolution* s);
/* Append an accepted node (t, Y[d], Y'[d]).  Used by the multistep drivers. */
void nd_solution_push(NdSolution* s, double t, const double* Y, const double* dY);
/* Append the post-event node of a WhenEvent state reset at the abscissa of the
 * node just pushed; `dir` < 0 (integrating backward) orders it before that
 * node, so the table reads left value then right value in ascending time. */
void nd_solution_push_jump(NdSolution* s, double t, const double* Y, const double* dY,
                           double dir);

typedef enum {
    ND_OK = 0,
    ND_ERR_MAXSTEPS,     /* MaxSteps exhausted (partial solution returned)     */
    ND_ERR_STEPSIZE,     /* step size collapsed (singularity/stiffness)        */
    ND_ERR_NONCONV,      /* implicit Newton failed to converge                 */
    ND_ERR_SAMPLE,       /* RHS could not be evaluated at t0                    */
    ND_ERR_UNWIND,       /* a Throw / Abort[] from user code is unwinding      */
    ND_ERR_INIT          /* the method's set-up failed (message already given)  */
} NdStatus;

/* Integrate the problem with the given stepper and options, accumulating
 * accepted nodes (t_i, Y_i, Y'_i) into `sol` over [tmin, tmax].  Handles both
 * embedded-adaptive and fixed-order (step-doubling) error control. */
NdStatus nd_integrate(NdProblem* P, const NdStepper* S, const NdOpts* o,
                      NdSolution* sol);

/* ------------------------------------------------------------------ *
 *  Services every machine-precision one-step driver provides          *
 *  (the classic driver in ndsolve_common.c and the explicit family's  *
 *  nd_osm_integrate in ndsolve_rk.c call the same functions, so a     *
 *  problem's limits, monitors, events, delays, stiffness watchdog and *
 *  abort polling do not depend on which driver runs it)              *
 * ------------------------------------------------------------------ */
/* The limits on a trial step h (signed, direction dir) from t toward target:
 * MaxStepSize, MaxStepFraction of the span, and for a delay equation
 * integrated forward no step longer than the smallest delay (each delayed
 * point then lies in the computed part) and an end on the next breakpoint the
 * step would cross.  Landing on `target` itself is the caller's. */
double nd_limit_step(const NdProblem* P, const NdOpts* o, double t, double h,
                     double target, double dir);
/* Cooperative TimeConstrained and Ctrl-C poll: a compiled right-hand side
 * never enters the evaluator, so the loop polls on every 64th value of its
 * step counter n.  true = leave the loop now (the evaluator raises the abort
 * at its next poll). */
bool nd_poll_stop(int64_t n);
/* StepMonitor at the accepted node (t, Y), with t and the state bound.  true
 * when a Throw / Abort[] (from it or from earlier user code) is unwinding:
 * the driver then returns ND_ERR_UNWIND. */
bool nd_step_monitor(NdProblem* P, const NdOpts* o, double t, const double* Y);

/* Multistep integrators (BDF, Adams) manage their own history and run a
 * dedicated fixed-step loop; nd_integrate dispatches to these for the
 * ND_MULTISTEP steppers.  The initial node must NOT be pre-recorded. */
NdStatus nd_multistep_bdf(NdProblem* P, const NdOpts* o, NdSolution* sol);
NdStatus nd_multistep_adams(NdProblem* P, const NdOpts* o, NdSolution* sol);
/* The explicit one-step family (ND_SELF_DRIVEN steppers), ndsolve_rk.c. */
NdStatus nd_rk_integrate(NdProblem* P, const NdStepper* S, const NdOpts* o, NdSolution* sol);
void nd_rk_init(void);

/* Shared: choose a fixed step for the multistep methods (Hairer initial step,
 * clamped).  `dir` is +1 (toward tmax) or -1 (toward tmin). */
double nd_fixed_step(NdProblem* P, const NdOpts* o, NdTol tol, double dir);

/* Hairer's starting-step-size heuristic (HNW I.II.4), clamped by MaxStepSize /
 * MaxStepFraction.  Returns a signed step (magnitude times `dir`).  Shared by
 * the adaptive one-step driver and the adaptive multistep (BDF/Adams) loops. */
double nd_initial_step(NdProblem* P, const NdOpts* o, NdTol tol,
                       double t0, const double* Y0, const double* f0,
                       int order, double dir);

/* Build the NDSolve result: a rule list {u -> InterpolatingFunction[...], ...}
 * (or {u[x] -> IF[x], ...} when P->fun_applied) from the accumulated solution.
 * Consumes nothing; caller owns the returned Expr*. */
Expr* nd_build_result(NdProblem* P, const NdOpts* o, const NdSolution* sol);

/* Build the result for a realified complex system: each dependent function k
 * combines its Re component (reduced state 2*fun_state0[k]) and Im component
 * (2*fun_state0[k]+1) into u -> Function[{t}, ifRe[t] + I ifIm[t]] (or u[t] ->
 * ifRe[t] + I ifIm[t] when P->fun_applied).  Call after integrating the realified
 * problem. */
Expr* nd_build_result_complex(NdProblem* P, const NdOpts* o, const NdSolution* sol);

/* ------------------------------------------------------------------ *
 *  Complex realification helpers — ndsolve_mol.c                      *
 * ------------------------------------------------------------------ */
/* True if `e` contains the imaginary unit I or a Complex[..] head. */
bool nd_has_imaginary(const Expr* e);
/* Numericalize `val` and split into real/imag doubles (both must be finite). */
bool nd_split_reim(Expr* val, NumericSpec spec, double* re, double* im);
/* Transform the complex first-order system dZ/dt=f(Z) (Z=P->ysym, length nunk)
 * into the real interleaved system (2k=Re Z_k, 2k+1=Im Z_k) in place, doubling
 * P->d.  Y0re/Y0im (length nunk) seed the real initial state. */
bool nd_realify(NdProblem* P, size_t nunk, const double* Y0re, const double* Y0im);

/* ------------------------------------------------------------------ *
 *  PDE front-end (Method of Lines) — ndsolve_mol.c                    *
 * ------------------------------------------------------------------ */
/* Solve a partial differential equation problem by the method of lines: the
 * spatial operator is discretized on a grid, reducing the PDE to the large
 * first-order ODE system the shared driver already integrates.  `res` is the
 * whole NDSolve[eqns, u, {t,..}, {x,..}, opts...] call; `o` carries the parsed
 * options; `forced_method` (or NULL) forces a time-integration stepper.
 * Returns the {{u -> InterpolatingFunction[...]}} result, or NULL to leave the
 * call unevaluated. */
Expr* nd_mol_solve(Expr* res, const NdOpts* o, const char* forced_method);

/* The coordinate list {c[0], ..., c[m-1]} of one tabulated solution point, the
 * method-of-lines builders' coordinates being (t, x[, y]) in that canonical
 * order.  nd_mol_solve accepts the independent variables in any order (u[x, t]
 * with {x, ..}, {t, ..}): it solves the canonical (t-first) problem and sets
 * the active output permutation, so the InterpolatingFunction is tabulated --
 * and so applied, and differentiated -- in the user's argument order.  The
 * entries of c are consumed. */
Expr* nd_mol_coord(Expr** c, size_t m);

#ifdef USE_MPFR
/* Arbitrary-precision integrator (state, time and step size all MPFR).  Used
 * when WorkingPrecision exceeds MachinePrecision.  Runs the adaptive DOPRI5
 * pair (or fixed RK4 when the requested method is RK4) and returns the assembled
 * MPFR InterpolatingFunction rule list, or NULL on failure. */
Expr* nd_solve_mpfr(NdProblem* P, const NdOpts* o, const NdStepper* S);
/* Does the arbitrary-precision driver handle (or deliberately decline, with
 * a message) Method -> name?  (ndsolve_mpfr.c) */
bool nd_mpfr_knows_method(const char* name);

/* Grid parameters describing a 1-D method-of-lines problem, so the MPFR path can
 * assemble the 2-D InterpolatingFunction over (t, x). */
typedef struct {
    const char* fname;
    bool        applied;
    const char* tvar;
    const char* xvar;
    double      xmin, h;
    size_t      nx;
    int         torder;
    bool        periodic;
    Expr*       bc_left;    /* boundary value exprs (in t, and states for       */
    Expr*       bc_right;   /* Neumann/Robin), or NULL when periodic             */
    double      xmax;       /* node gi is xmin + gi (xmax - xmin) / (nx - 1)     */
} NdMolGrid;

/* Integrate a 1-D MoL NdProblem at MPFR precision and assemble the 2-D MPFR
 * InterpolatingFunction u[t, x].  Returns NULL on failure. */
Expr* nd_solve_mpfr_mol(NdProblem* P, const NdOpts* o, const NdStepper* S,
                        const NdMolGrid* g);
#endif

#endif /* NDSOLVE_COMMON_H */
