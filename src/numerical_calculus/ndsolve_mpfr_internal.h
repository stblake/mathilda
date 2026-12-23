/* Mathilda — NDSolve at WorkingPrecision > MachinePrecision: internals shared
 * by the arbitrary-precision integrators.
 *
 *   ndsolve_mpfr.c          driver, method dispatch, DOPRI5/RK4, BDF, Taylor,
 *                           the solution store and the InterpolatingFunction
 *   ndsolve_mpfr_ctx.c      the evaluation context (right-hand side, Jacobian,
 *                           tolerances, error norm, MPFR LU, dense-output data)
 *   ndsolve_mpfr_erk.c      explicit Runge-Kutta with exact rational tableaux
 *   ndsolve_mpfr_extrap.c   extrapolation: Gragg-Bulirsch-Stoer (explicit
 *                           midpoint), explicit Euler, linearly implicit Euler
 *                           and midpoint
 *   ndsolve_mpfr_adams.c    Adams-Bashforth-Moulton, variable step and order
 *   ndsolve_mpfr_sprk.c     symplectic partitioned RK (triple-jump compositions)
 *   ndsolve_mpfr_irk.c      implicit Runge-Kutta (Gauss, Radau IA/IIA, Lobatto
 *                           IIIA/B/C), coefficients computed at the working
 *                           precision
 *
 * Everything accuracy-critical is MPFR: the state, t, h, every method
 * coefficient (exact rationals, or roots computed at the working precision),
 * the right-hand side and the Jacobian, and the error estimate relative to
 * the tolerances (whose quotient is O(1), so only it is a double).  The step
 * size h is a double-valued MPFR number: t accumulates exactly, the last step
 * lands on the endpoint exactly, and the size of a step is a heuristic. */
#ifndef NDSOLVE_MPFR_INTERNAL_H
#define NDSOLVE_MPFR_INTERNAL_H

#ifdef USE_MPFR
#include "ndsolve_common.h"
#include "ndsolve_taylor.h"
#include <mpfr.h>

/* Counters of the last integration: f evaluations, Jacobians, LUs, steps,
 * rejected steps (tests). */
void nd_mpfr_last_stats(long out[5]);

/* ---- vectors ---- */
mpfr_t* mp_vec(size_t n, long bits);
void    mp_vec_free(mpfr_t* v, size_t n);

/* The precision at which a step is "effectively zero" (see ndsolve_mpfr.c). */
long mp_resolution_bits(long bits);

/* ---- the solution store ----
 * Each node carries t, Y and Y'; with K > 1 also Y'', ..., Y^(K) (hd, K - 1
 * per component), which the result hands to Interpolation as a degree-(2K+1)
 * two-point Hermite table. */
typedef struct { size_t n, cap, d; long bits; int K; mpfr_t* t; mpfr_t* Y; mpfr_t* dY; mpfr_t* hd; } MpSol;
void mpsol_init(MpSol* s, size_t d, long bits);
void mpsol_free(MpSol* s);
void mpsol_push(MpSol* s, const mpfr_t t, mpfr_t* Y, mpfr_t* dY);
/* C[k*d + i] = Y_i^(k)/k!, k = 0..K */
void mpsol_push_taylor(MpSol* s, const mpfr_t t, mpfr_t* C);
void mpsol_order_jump(MpSol* s, int dir);

/* Right-hand side through the compiled MPFR programs or the interpreter
 * (ndsolve_mpfr.c); MpCtx's mpc_rhs tries the tape first. */
bool nd_rhs_mpfr(NdProblem* P, const mpfr_t t, mpfr_t* Y, mpfr_t* out, long bits);

/* ---- tolerances at the working precision ---- */
typedef struct { mpfr_t rtol, atol; double digits; } MpTol;

/* ---- MPFR dense LU (partial pivoting) ---- */
typedef struct { size_t n; mpfr_t* a; size_t* piv; long bits; } MpLU;
void mp_lu_init(MpLU* F, size_t n, long bits);
void mp_lu_clear(MpLU* F);
/* Factor F->a (row-major n*n, set by the caller) in place; false if singular. */
bool mp_lu_factor(MpLU* F);
/* Solve with the factors, b overwritten by x. */
void mp_lu_solve(const MpLU* F, mpfr_t* b);

/* ---- the evaluation context ---- */
typedef struct MpCtx {
    NdProblem*    P;
    const NdOpts* o;
    size_t        d;
    long          bits;        /* guard-padded working precision         */
    long          ubits;       /* resolution of the returned abscissae   */
    MpTol         tol;
    NdTaylorTape* tape;        /* RHS tape (eval + Taylor coefficients)  */
    bool          tape_tried;
    /* Jacobian: tape over D[f_i, y_j] (d*d) followed by D[f_i, t] (d) */
    NdTaylorTape* jtape;
    struct AutoCompiled** jac_ac;   /* compiled fallback, (d+1)*d entries */
    Expr**        jexpr;       /* the (d+1)*d symbolic derivatives (owned) */
    bool          jac_tried;
    int           jac_mode;    /* 0 none (finite differences), 1 tape, 2 compiled, 3 interpreted */
    /* dense output: node derivative order (1 = Y, Y' only) */
    int           K;
    mpfr_t*       Cbuf;        /* (K+1)*d */
    mpfr_t*       fbuf;        /* d */
    /* counters (tests read them through Internal`NDSolveMPFRStats) */
    long nfev, njev, nlu, nsteps, nrej;
} MpCtx;

void mpc_init(MpCtx* C, NdProblem* P, const NdOpts* o, long bits);
/* D[f, v] (v a state symbol or t), safe while the state symbols are bound. */
Expr* mpc_derivative(NdProblem* P, const Expr* f, const Expr* v);
void mpc_clear(MpCtx* C);
/* out = f(t, Y) */
bool mpc_rhs(MpCtx* C, const mpfr_t t, mpfr_t* Y, mpfr_t* out);
/* J[i*d + j] = df_i/dy_j and (ft != NULL) ft[i] = df_i/dt at (t, Y), with f0 =
 * f(t, Y) supplied for the finite-difference fallback. */
bool mpc_jac(MpCtx* C, const mpfr_t t, mpfr_t* Y, mpfr_t* f0, mpfr_t* J, mpfr_t* ft);
/* Scaled RMS norm of the error e against y and yn: sqrt(mean (e_i/sc_i)^2),
 * sc_i = atol + rtol max(|y_i|, |yn_i|), the quotient taken in MPFR. */
double mpc_err(const MpCtx* C, mpfr_t* e, mpfr_t* y, mpfr_t* yn);
/* The same norm for a double-free comparison of two vectors (a - b). */
double mpc_err_diff(const MpCtx* C, mpfr_t* a, mpfr_t* b, mpfr_t* y);
/* Choose the dense-output derivative order for a method of order p and set
 * sol->K to it (requires the RHS tape; 1 otherwise). */
void mpc_set_dense(MpCtx* C, MpSol* sol, int p);
/* Use sol's existing node derivative order (a method switch mid-solution). */
void mpc_adopt_dense(MpCtx* C, MpSol* sol);
/* Push the node (t, Y) with its dense-output data; f = f(t, Y) if known
 * (else NULL: computed). */
bool mpc_push(MpCtx* C, MpSol* sol, const mpfr_t t, mpfr_t* Y, mpfr_t* f);
/* Starting step (Hairer's), as a positive double. */
double mpc_initial_step(MpCtx* C, const mpfr_t t0, mpfr_t* Y0, mpfr_t* f0, int order,
                        double span);
/* Step caps from MaxStepSize / MaxStepFraction */
double mpc_step_cap(const MpCtx* C);
/* Run the StepMonitor, if any, with t and the state bound to the node. */
void mpc_step_monitor(MpCtx* C, const mpfr_t t, mpfr_t* Y);
void mp_step_monitor(NdProblem* P, const NdOpts* o, const mpfr_t t, mpfr_t* Y);

/* ---- integrators (one direction, from (t0, Y0) to target; node at t0 is
 * pushed by the caller) ---- */
typedef struct {
    int  order;              /* propagated order                         */
    int  err_order;          /* embedded order                           */
    int  s;                  /* stages                                   */
    bool fsal;
    bool adaptive;           /* has an embedded estimate                 */
    const long (*c)[2];      /* c[s]   as {num, den}                     */
    const long (*a)[2];      /* a[s*s] row-major, strictly lower         */
    const long (*b)[2];      /* b[s]                                     */
    const long (*e)[2];      /* e[s] = b - bhat (NULL when !adaptive)    */
    const char* name;
} MpErkTableau;

/* Look up an exact explicit tableau by method name / order (NULL: none). */
const MpErkTableau* mp_erk_lookup(const char* name, int order);
NdStatus mp_erk_dir(MpCtx* C, MpSol* sol, const MpErkTableau* T,
                    const mpfr_t t0, mpfr_t* Y0, const mpfr_t target, int64_t* budget);

typedef enum {
    MPX_MIDPOINT = 0,        /* Gragg-Bulirsch-Stoer (h^2 expansion)     */
    MPX_EULER,               /* explicit Euler (h expansion)             */
    MPX_LI_EULER,            /* linearly implicit Euler (h expansion)    */
    MPX_LI_MIDPOINT          /* linearly implicit midpoint, Bader-Deuflhard (h^2) */
} MpExtrapBase;
NdStatus mp_extrap_dir(MpCtx* C, MpSol* sol, MpExtrapBase base, int kmax_user,
                       const mpfr_t t0, mpfr_t* Y0, const mpfr_t target, int64_t* budget);

/* Variable-step variable-order (1-12) Adams PECE (ndsolve_mpfr_adams.c). */
NdStatus mp_adams_dir(MpCtx* C, MpSol* sol, const mpfr_t t0, mpfr_t* Y0,
                      const mpfr_t target, int64_t* budget);

/* Symplectic partitioned RK for separable q' = F(t, p), p' = G(t, q): fixed
 * steps of the triple-jump composition of Stormer-Verlet, any even order
 * (ndsolve_mpfr_sprk.c).  *declined: the system is not separable. */
NdStatus mp_sprk_dir(MpCtx* C, MpSol* sol, int order, const Expr* posvars,
                     const mpfr_t t0, mpfr_t* Y0, const mpfr_t target, int64_t* budget,
                     bool* declined);

typedef enum {
    MPI_GAUSS = 0, MPI_RADAU_IIA, MPI_RADAU_IA, MPI_LOBATTO_IIIA,
    MPI_LOBATTO_IIIB, MPI_LOBATTO_IIIC
} MpIrkFamily;
int mp_irk_order(MpIrkFamily fam, int stages);
bool mp_irk_trial(MpCtx* C, MpIrkFamily fam, int stages, const mpfr_t t, mpfr_t* Y, double H);
/* Default stage count of an IRK family for D goal digits (Automatic order). */
int mp_irk_default_stages(MpIrkFamily fam, double D);
NdStatus mp_irk_dir(MpCtx* C, MpSol* sol, MpIrkFamily fam, int stages,
                    const mpfr_t t0, mpfr_t* Y0, const mpfr_t target, int64_t* budget);

#endif /* USE_MPFR */
#endif /* NDSOLVE_MPFR_INTERNAL_H */
