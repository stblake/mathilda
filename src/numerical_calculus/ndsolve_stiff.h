/* Mathilda — NDSolve stiff and multistep solvers: shared internal API.
 *
 * Everything here is internal to the stiff/multistep family
 * (ndsolve_stiff_la.c, ndsolve_stiff_driver.c, ndsolve_irk.c, ndsolve_bdf.c,
 * ndsolve_adams.c, ndsolve_linimp.c).  The rest of NDSolve sees only the
 * three entry points declared at the end (nd_stiff_handles,
 * nd_stiff_integrate and the Automatic stiffness watchdog).
 *
 * Layers
 *   1. NdsJac   -- the Jacobian provider.  The problem's own sparse
 *                  Jacobian when it supplies one (P->jac_csr_hook: the
 *                  vectorised method of lines, finite elements); else the
 *                  constant matrix of a compiled linear operator; else the
 *                  ANALYTIC Jacobian (symbolic D of every structurally
 *                  non-zero entry, each compiled to bytecode); else finite
 *                  differences (band-coloured over the RHS, or the shared
 *                  dense nd_jacobian_real).  The sparsity pattern is read off
 *                  the right-hand sides (or the supplied matrix), so a
 *                  method-of-lines system gets a BANDED Jacobian and banded
 *                  LUs, and a wider sparse one (periodic, 2-D, a mesh) a
 *                  sparse LU.
 *   2. NdsLu    -- LU factors of  a I - J  (real a) and  (a + i b) I - J
 *                  (complex), dense, banded or sparse, LAPACK when present.
 *                  A factor is kept across Newton iterations and steps.
 *
 * The mass-matrix form.  A problem may state itself as  M y' = g(t, y)  with
 * a constant sparse M (P->mass_*, finite elements); its jac_csr_hook is then
 * the Jacobian G of g, and rhs_hook still returns f = M^-1 g.  The engines
 * are unchanged: they solve (a I - J) x = b with J = M^-1 G, which the LU
 * layer does as (a M - G) x = M b, factoring the sparse a M - G -- never the
 * dense M^-1 G.
 *   3. engines  -- each method is an NdsEngine (create / restart / step /
 *                  dense / destroy) that makes ONE accepted step at a time.
 *   4. the loop -- ndsolve_stiff_driver.c owns the time loop: endpoints,
 *                  MaxSteps, WhenEvent location (through the engine's dense
 *                  output), StepMonitor, the solution table, and method
 *                  switching (StiffnessSwitching, LSODA, Automatic).
 */
#ifndef NDSOLVE_STIFF_H
#define NDSOLVE_STIFF_H

#include "ndsolve_common.h"
#include <stdbool.h>
#include <stddef.h>

/* ------------------------------------------------------------------ *
 *  Statistics of the last machine-precision solve (Internal`          *
 *  NDSolveStatistics[]); reset at the start of every stiff solve.     *
 * ------------------------------------------------------------------ */
typedef struct {
    long steps;        /* accepted steps                                  */
    long rejects;      /* rejected steps (error test or Newton failure)   */
    long nfev;         /* right-hand-side evaluations                     */
    long njev;         /* Jacobian evaluations                            */
    long nlu;          /* LU factorisations (a complex one counts once)   */
    long nsolve;       /* linear solves (back-substitutions)              */
    long nnewton;      /* Newton iterations                               */
    long switches;     /* method switches (stiff <-> non-stiff)           */
    char method[48];   /* the method that ran last ("Radau", "BDF", ...)  */
    char jacobian[24]; /* "Constant", "Analytic", "FiniteDifference"      */
    bool stiff_detected; /* Automatic: the watchdog switched to a stiff method */
} NdsStats;

extern NdsStats nds_stats;
void nds_stats_reset(void);

/* ------------------------------------------------------------------ *
 *  Jacobian provider                                                  *
 * ------------------------------------------------------------------ */
enum { NDS_JAC_CONST = 0, NDS_JAC_ANALYTIC = 1, NDS_JAC_FD = 2, NDS_JAC_HOOK = 3 };

typedef struct NdsJac {
    size_t d;
    int    kind;          /* NDS_JAC_*                                       */
    bool   banded;        /* store and factor in band form                   */
    int    kl, ku;        /* half-bandwidths of the structural pattern       */
    int    ldj;           /* band storage leading dimension kl + ku + 1      */
    /* The current Jacobian.  Dense: row-major d*d.  Banded: column-major band,
     * J(i,j) at J[(ku + i - j) + j * ldj]. */
    double* J;
    bool   valid;         /* J holds a Jacobian                              */
    double tj;            /* where it was evaluated                          */
    /* analytic: one compiled program per structural non-zero */
    size_t nnz;
    size_t nprog;         /* entries 0..nprog-1 have programs; the rest are constants (in vals) */
    int*   ri;            /* row of entry k                                  */
    int*   ci;            /* column of entry k                               */
    void** prog;          /* CompiledProgram* per entry                      */
    double* vals;         /* nnz scratch                                     */
    double* args;         /* d + 1 scratch: (Y, t)                           */
    /* finite differences (banded colouring) scratch */
    double *yp, *fp;
    /* NDS_JAC_HOOK: the problem's sparse Jacobian (P->jac_csr_hook) on a
     * pattern merged with the diagonal (or with the mass matrix, P->mass_*):
     * row pointers prp[d+1], columns pci[pnnz] (sorted in each row), the
     * Jacobian's values pj and the mass matrix's (1 on the diagonal without
     * one) pm on that pattern.  The storage layout (dense / banded / sparse)
     * is chosen from the pattern at each evaluation. */
    bool    sparse;       /* factor with the sparse LU (no band storage)     */
    bool    mass;         /* the mass-matrix form M y' = g                   */
    size_t  pnnz, pcap;
    int64_t *prp, *pci;
    double  *pj, *pm;
    long*   pmark;        /* d scratch for the pattern merge                 */
    const int64_t *mrp, *mci; const double* mx;   /* M (borrowed from P)   */
    const double* xy;     /* planar coordinates of the unknowns (P->hook_xy) */
    /* the factor pattern (ndsolve_stiff_la.c): nf rows, value
     * a^2 fc2 + a fc1 + fc0 at the shift a; nf = d/2 in the second-order
     * form (so), whose solve also needs Gu (gurp, guci, gux) */
    bool    so_wanted, so;
    size_t  nf, fnnz, fcap;
    int64_t *frp, *fci;
    double  *fc2, *fc1, *fc0;
    int64_t *gurp, *guci;
    double  *gux;
    bool    sym;          /* the factor pattern and its values are symmetric */
    /* sparse layout without UMFPACK: a reverse Cuthill-McKee renumbering
     * (perm[new] = old) and the bandwidth of the renumbered pattern */
    int*    perm;
    int*    iperm;
    int     rkl, rku;
    bool    rcm_ok;
} NdsJac;

/* Build the provider for P (pattern, analytic programs).  Never fails: the
 * fallback is finite differences. */
void nds_jac_init(NdsJac* J, NdProblem* P);
void nds_jac_free(NdsJac* J);
/* Evaluate the Jacobian at (t, y); f = f(t, y) (used by the finite-difference
 * fallback; may be NULL).  Counts nds_stats.njev. */
bool nds_jac_eval(NdsJac* J, NdProblem* P, double t, const double* y, const double* f);
/* out = J * v  (for the stiffness estimates).  Available unless the
 * Jacobian is a finite-difference one or in the mass-matrix form (J = M^-1 G
 * is not at hand there): nds_jac_can_matvec. */
void nds_jac_matvec(const NdsJac* J, const double* v, double* out);
bool nds_jac_can_matvec(const NdsJac* J);
/* LSODA's weighted max-row-sum norm  max_i w_i sum_j |J_ij| / w_j  (w = ewt);
 * in the mass-matrix form each row of G is divided by M's diagonal (a
 * lumped M^-1). */
double nds_jac_wnorm(const NdsJac* J, const double* ewt);

/* ------------------------------------------------------------------ *
 *  LU factors of  (ar + i ai) I - J                                   *
 * ------------------------------------------------------------------ */
typedef struct NdsLu {
    size_t d;
    bool   cplx;          /* complex factor (interleaved re/im)              */
    bool   banded;
    int    kl, ku, ldab;  /* band factor storage (LAPACK gbtrf layout)       */
    double* a;            /* factor storage                                  */
    int*   ipiv;
    bool   ok;            /* holds a usable factor                           */
    double ar, ai;        /* the shift it was built for                      */
    int    lapack;        /* 1: LAPACK factor, 0: in-house                    */
    size_t cap;           /* doubles allocated in a                          */
    bool   sparse;        /* a sparse factor (sf / chol) of the pattern      */
    void*  sf;            /* SpFactor* (src/sparse/sparse_la.h)              */
    void*  chol;          /* FemChol* (fem_chol.h): SPD, planar unknowns     */
    int*   perm;          /* banded factor of the RCM-renumbered matrix:
                           * perm[new] = old (owned copy), else NULL        */
    double* mrhs;         /* 4d scratch: M b, RCM / interleaved / Schur      */
    size_t nf;            /* order of the factored matrix (d, or d/2)        */
    const NdsJac* jac;    /* the provider it was factored from (mass form)   */
} NdsLu;

void nds_lu_init(NdsLu* L, size_t d, bool cplx);
void nds_lu_free(NdsLu* L);
/* Factor (ar + i ai) I - J from the provider's current Jacobian.  ai must be
 * 0 for a real factor.  Counts nds_stats.nlu.  False on a singular matrix. */
bool nds_lu_factor(NdsLu* L, const NdsJac* J, double ar, double ai);
/* Solve in place: real b[d], or complex (br[d], bi[d]).  Counts nsolve. */
void nds_lu_solve(NdsLu* L, double* b);
void nds_lu_solve_c(NdsLu* L, double* br, double* bi);

/* ------------------------------------------------------------------ *
 *  The integration context shared by the loop and the engines         *
 * ------------------------------------------------------------------ */
typedef struct NdsCtx {
    NdProblem*   P;
    const NdOpts* o;
    NdTol        tol;
    size_t       d;
    double       dir;       /* +1 / -1                                        */
    double       t_end;     /* target of the current direction                */
    double       span;      /* |tmax - tmin|                                  */
    double       hmax;      /* MaxStepSize / MaxStepFraction cap              */
    double       hstart;    /* StartingStepSize (0 = automatic)               */
    /* current accepted state and its derivative f(t, y) */
    double       t, *y, *f;
    /* the step just taken: [t_old, t] (engines' dense output covers it)     */
    double       t_old, *y_old, *f_old;
    /* an engine's own estimate of y'(t) for the dense output, when f(t, y)
     * is a poor interpolation slope (set per step; the loop clears it) */
    double*      fnode;
    bool         fnode_valid;
    NdsJac*      jac;
    Expr*        subopts;   /* borrowed method sub-option list, or NULL       */
    bool         auto_stiff; /* StiffnessSwitching's stiff method is the default */
} NdsCtx;

/* Counted right-hand side. */
bool nds_f(NdsCtx* C, double t, const double* y, double* out);
/* WRMS norm with the scale atol + rtol max(|y|, |ynew|) (ynew may be NULL). */
double nds_norm(const NdsCtx* C, const double* e, const double* y, const double* ynew);
/* Hairer's starting step for a method of the given order. */
double nds_initial_step(NdsCtx* C, int order);
/* Smallest step the engines take at t before reporting ND_ERR_STEPSIZE. */
double nds_hmin(const NdsCtx* C, double t);
/* Clamp a step magnitude to hmax and so it does not pass t_end; returns the
 * signed step.  *last is set when the step lands on t_end. */
double nds_clamp_step(const NdsCtx* C, double hmag, bool* last);

/* Sub-option lookup in C->subopts: the value of "name" -> v (borrowed), or
 * NULL.  Accepts both string and symbol option names. */
Expr*  nds_subopt(const NdsCtx* C, const char* name);
double nds_subopt_real(const NdsCtx* C, const char* name, double dflt);
int    nds_subopt_int(const NdsCtx* C, const char* name, int dflt);
/* The string (or symbol name) value of a sub-option, or NULL. */
const char* nds_subopt_str(const NdsCtx* C, const char* name);

/* ------------------------------------------------------------------ *
 *  Engines                                                            *
 * ------------------------------------------------------------------ */
typedef struct NdsEngine NdsEngine;
struct NdsEngine {
    const char* name;
    /* (Re)start at (C->t, C->y, C->f); h is a step suggestion (0: choose). */
    void     (*restart)(NdsEngine* E, NdsCtx* C, double h);
    /* Make one ACCEPTED step toward C->t_end (never past it).  On success
     * the old state moves to C->t_old/y_old/f_old and C->t/y/f hold the new
     * one, f = f(t, y) (an engine may supply its own accurate approximation of
     * it).  Returns ND_OK or a terminal status. */
    NdStatus (*step)(NdsEngine* E, NdsCtx* C);
    /* The engine's dense output on [C->t_old, C->t]. */
    void     (*dense)(NdsEngine* E, NdsCtx* C, double s, double* ys);
    /* Current step-size suggestion (signed or magnitude, see engines). */
    double   (*hnext)(NdsEngine* E);
    /* Switching signal after an accepted step: +1 the problem looks stiff
     * (a non-stiff engine asks for a stiff one), +2 stiff with an oscillatory
     * dominant spectrum, -1 it looks non-stiff (a stiff engine asks for an
     * explicit one), 0 stay.  May be NULL. */
    int      (*stiffness)(NdsEngine* E, NdsCtx* C);
    void     (*destroy)(NdsEngine* E);
};

/* Engine constructors (each returns NULL on a bad sub-option, after a
 * message). */
NdsEngine* nds_irk_create(NdsCtx* C, int family, int stages);
NdsEngine* nds_bdf_create(NdsCtx* C, bool ndf, int maxorder);
/* Nordsieck (LSODE/VODE-style) engine: kind 0 Adams, 1 BDF, 2 LSODA
 * (automatic Adams <-> BDF switching). */
NdsEngine* nds_nordsieck_create(NdsCtx* C, int kind, int maxord_adams, int maxord_bdf);
/* Variable-coefficient Nordsieck (VODE/CVODE) engine: BDF with modified
 * Newton (bdf = true) or Adams with functional iteration. */
NdsEngine* nds_cvode_create(NdsCtx* C, bool bdf, int qmax);
/* Linearly implicit extrapolation: base 0 Euler (SEULEX), 1 midpoint,
 * 2 modified midpoint (SODEX); fixed = true for the single base step with
 * Richardson-free order 1/2 step control. */
NdsEngine* nds_linimp_create(NdsCtx* C, int base, bool extrapolate);
/* Explicit DOPRI5 engine (the non-stiff side of StiffnessSwitching). */
NdsEngine* nds_explicit_create(NdsCtx* C);

/* ------------------------------------------------------------------ *
 *  Implicit Runge-Kutta coefficient families                          *
 * ------------------------------------------------------------------ */
enum {
    NDS_IRK_GAUSS = 0,
    NDS_IRK_RADAU_IA,
    NDS_IRK_RADAU_IIA,
    NDS_IRK_LOBATTO_IIIA,
    NDS_IRK_LOBATTO_IIIB,
    NDS_IRK_LOBATTO_IIIC,
    NDS_IRK_NFAMILIES
};
#define NDS_IRK_MAXSTAGES 16

/* Classical order of the s-stage member of a family. */
int nds_irk_order(int family, int s);
/* Stages of the member of a family of (at least) the given order. */
int nds_irk_stages_for_order(int family, int order);
/* The family's reference name ("ImplicitRungeKuttaGaussCoefficients", ...)
 * and the inverse lookup (-1 if unknown). */
const char* nds_irk_family_name(int family);
int nds_irk_family_lookup(const char* name);

/* The Butcher tableau of the s-stage member, rounded to double (cached).
 * A is s*s row-major.  Returns false for an unsupported (family, s). */
bool nds_irk_tableau(int family, int s, double* A, double* b, double* c);

#ifdef USE_MPFR
#include <mpfr.h>
/* The same tableau to `bits` of precision: A[s*s], b[s], c[s] must be
 * mpfr_init2'ed by the caller (any precision; they are set to round-to-
 * nearest values correct to at least `bits` bits).  Nodes are the roots of
 * the family's Legendre combination, found by Newton's method at the working
 * precision; A and b solve the simplifying conditions B(s), C(s) / D(s) by
 * Gaussian elimination at the working precision.  Exact rationals and
 * radicals are also available at the language level through
 * NDSolve`ImplicitRungeKutta<Family>Coefficients[order, Infinity]. */
bool nds_irk_tableau_mpfr(int family, int s, long bits, mpfr_t* A, mpfr_t* b, mpfr_t* c);
#endif

/* ------------------------------------------------------------------ *
 *  Entry points used by the shared NDSolve code                       *
 * ------------------------------------------------------------------ */
/* Is S (with the method sub-options of o) one this family integrates in its
 * own loop?  Includes "Extrapolation" with a linearly implicit sub-method. */
bool     nd_stiff_handles(const NdStepper* S, const NdOpts* o);
/* Integrate P with stepper S over [tmin, tmax] (both directions). */
NdStatus nd_stiff_integrate(NdProblem* P, const NdStepper* S, const NdOpts* o,
                            NdSolution* sol);
/* Automatic stiffness watchdog for the shared one-step driver.  _begin arms
 * it when the method is Automatic; _step is called after every accepted step
 * of the shared driver and returns true when the problem has been found
 * stiff (the driver then stops); _resume, called after each direction,
 * continues the integration with a stiff method from the last node when the
 * watchdog fired, and returns the combined status. */
void     nd_stiff_watch_begin(NdProblem* P, const NdStepper* S, const NdOpts* o);
bool     nd_stiff_watch_step(NdProblem* P, double t, const double* Y,
                             const double* f, double h);
NdStatus nd_stiff_watch_resume(NdProblem* P, const NdOpts* o, NdSolution* sol,
                               double target, NdStatus st);
void     nd_stiff_watch_end(void);

/* True when P was last integrated (in part) by a stiff method: its dense
 * output must not use Taylor node derivatives (they are amplified by the
 * stiff eigenvalues). */
bool     nd_stiff_wants_cubic(const NdProblem* P);

/* Register the coefficient builtins and Internal`NDSolveStatistics. */
void     nd_stiff_init(void);

/* Steppers of this family (registry entries). */
extern const NdStepper nd_stepper_irk;          /* "ImplicitRungeKutta"    */
extern const NdStepper nd_stepper_radau;        /* "Radau" (scipy name)    */
extern const NdStepper nd_stepper_implicit_midpoint;
extern const NdStepper nd_stepper_lsoda;
extern const NdStepper nd_stepper_vode;
extern const NdStepper nd_stepper_zvode;
extern const NdStepper nd_stepper_odeint;
extern const NdStepper nd_stepper_ndf;
extern const NdStepper nd_stepper_stiffswitch;
extern const NdStepper nd_stepper_lie;          /* LinearlyImplicitEuler   */
extern const NdStepper nd_stepper_lim;          /* LinearlyImplicitMidpoint */
extern const NdStepper nd_stepper_limm;         /* ...ModifiedMidpoint     */
extern const NdStepper nd_stepper_extrap_li;    /* internal: Extrapolation with a linearly implicit sub-method */

#endif /* NDSOLVE_STIFF_H */
