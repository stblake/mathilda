/*
 * findmin_internal.h
 *
 * Shared declarations for the split FindMinimum / FindMaximum /
 * NMinimize / NMaximize implementation. findmin.c was one 9.7k-line
 * translation unit; it is now one file per optimizer plus two shared
 * cores (findmin_common.c local, findmin_nm_common.c global). This
 * header carries the shared types, tuning constants, the file-static
 * global registries (as extern), and the prototypes for every symbol
 * used across those translation units. Method-internal helpers stay
 * static in their own file and are NOT declared here.
 *
 * Mirrors the ndsolve_common.h pattern in this directory.
 */
#ifndef FINDMIN_INTERNAL_H
#define FINDMIN_INTERNAL_H

#include "findmin.h"

#include <math.h>
/* M_PI is POSIX, not C99: glibc hides it under -std=c99. See CLAUDE.md §10. */
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif
#include <stdarg.h>
#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#ifdef USE_MPFR
#  include <mpfr.h>
#endif
#include "arithmetic.h"
#include "attr.h"
#include "compile/compile.h"
#include "eval.h"
#include "expr.h"
#include "numeric.h"
#include "sym_names.h"
#include "symtab.h"

/* ================= shared types ================= */


/* ------------------------------------------------------------------ *
 *  Types                                                              *
 * ------------------------------------------------------------------ */

typedef enum {
    FM_METHOD_AUTOMATIC = 0,
    FM_METHOD_BRENT,
    FM_METHOD_QUASINEWTON,   /* BFGS */
    FM_METHOD_CONJGRAD,      /* Polak-Ribière+ */
    FM_METHOD_NEWTON,
    FM_METHOD_LBFGSB,        /* limited-memory BFGS + bounds (Mathilda ext.) */
    FM_METHOD_POWELL,        /* derivative-free conjugate directions */
    FM_METHOD_NELDERMEAD,    /* derivative-free downhill simplex */
    FM_METHOD_TNC,           /* truncated Newton (Hessian-free) + bounds */
    FM_METHOD_SLSQP,         /* sequential least-squares QP (constrained SQP) */
    FM_METHOD_COBYLA,        /* derivative-free linear-approximation (constrained) */
    FM_METHOD_COBYQA,        /* derivative-free quadratic-approximation (constrained) */
    FM_METHOD_NEWTONCG,      /* line-search truncated Newton (Hessian-free CG)       */
    FM_METHOD_DOGLEG,        /* trust-region Powell dogleg (needs SPD Hessian)       */
    FM_METHOD_TRUSTNCG,      /* trust-region Steihaug-Toint CG (Hessian-free)        */
    FM_METHOD_TRUSTEXACT,    /* trust-region Moré-Sorensen (exact subproblem)        */
    FM_METHOD_TRUSTKRYLOV,   /* trust-region GLTR/Lanczos (Hessian-free)             */
    FM_METHOD_GRADIENT,      /* steepest descent (projected, strong-Wolfe search)     */
    FM_METHOD_LM             /* Levenberg-Marquardt on a sum of squares (FindFit's LM) */
} FmMethod;

typedef enum {
    FM_PREC_MACHINE = 0
#ifdef USE_MPFR
    , FM_PREC_MPFR
#endif
} FmPrecMode;

typedef enum {
    FM_SPEC_BAD = 0,
    FM_SPEC_VAR_ONLY,   /* {x}                       -> x0 = 1 (MMA-default) */
    FM_SPEC_SINGLE,     /* {x, x0}                                           */
    FM_SPEC_TWO_START,  /* {x, x0, x1}               -> derivative free      */
    FM_SPEC_BRACKET     /* {x, xstart, xmin, xmax}                           */
} FmSpecKind;

typedef struct {
    FmMethod   method;
    FmPrecMode prec_mode;
    long       wp_bits;          /* MPFR bits when prec_mode == MPFR    */
    int64_t    max_iter;         /* default 500                          */
    bool       max_iter_set;     /* true if MaxIterations given explicitly */
    double     acc_goal_digits;  /* filled at WP/2 if Automatic          */
    double     prec_goal_digits;
    Expr*      gradient;         /* borrowed; user-supplied list or NULL */
    Expr*      step_monitor;     /* borrowed; or NULL                    */
    Expr*      eval_monitor;     /* borrowed; or NULL                    */
    /* Method sub-options (Method -> {"Newton", "Hessian" -> h, ...}).  A
     * zeroed FmOpts (memset) is the all-defaults setting. */
    Expr*      hessian;          /* borrowed, held: "Hessian" -> h, or NULL */
    int        step_memory;      /* "StepMemory" -> m (QuasiNewton); 0 = default */
    int        step_control;     /* FM_STEP_LINESEARCH / _TRUSTREGION / _NONE */
    double     wp_digits;        /* WorkingPrecision as given (digits), for ::precw */
    bool       no_compile;       /* Compiled -> False: interpreter evaluation only */
} FmOpts;
enum { FM_STEP_LINESEARCH = 0, FM_STEP_TRUSTREGION = 1, FM_STEP_NONE = 2 };

/* Per-variable snapshot for Block-style binding. */
typedef struct {
    const char* name;            /* interned                            */
    int         token;     /* binding frame (modular.h mth_bind_push) */
    bool        valid;
} FmVarBind;

/* Per-variable box (used both for 4-elt specs and parsed inequalities).
 * `has_lo`/`has_hi` flag presence. */
typedef struct {
    bool   has_lo, has_hi;
    double lo, hi;
    /* The bound as written when it is not a machine number (1/10, a
     * 30-digit MPFR value), or NULL.  The machine solvers use lo/hi; the
     * WorkingPrecision paths clamp to THIS, numericalised at the working
     * precision and rounded into the feasible side (fm_box_bound_mpfr) --
     * the double 0.1 is 0.1000000000000000055..., which violates b <= 1/10
     * at 30 digits.  Owned by the array that fm_collect_constraints / the
     * driver filled (released by fm_boxes_release); a struct copy of a box
     * only borrows it.  Zero-initialise (calloc) every FmBox array. */
    Expr*  lo_x;
    Expr*  hi_x;
} FmBox;

/* Release the exact bounds held by boxes[0..n) (the array itself is the
 * caller's).  NULL-safe. */
void fm_boxes_release(FmBox* boxes, size_t n);
/* Record `exact` (borrowed; a reference is kept unless it is a machine Real)
 * as the exact form of the lower / upper bound of `b`, replacing any. */
void fm_box_set_exact(FmBox* b, bool upper, const Expr* exact);

/* General (non-box) inequality g(x) <= 0 or equality h(x) == 0. The
 * objective during the outer μ loop is f(x) + μ * Σ max(0,g_i)^2
 *                                              + μ * Σ h_j^2.
 * For the inner solver we evaluate each constraint expression directly,
 * and (when present) its symbolic gradient — needed so the augmented
 * objective is differentiated consistently with its value. */
typedef struct {
    Expr*  expr;       /* owned: feasible ≡ (expr <= 0) or (expr == 0)        */
    Expr** grad_exprs; /* owned: ∇expr w.r.t. vars (length n), or NULL → FD   */
    bool   equality;   /* true → equality constraint                          */
} FmGenCon;

/* A disjunctive (Or) constraint: feasible ≡ at least ONE branch is feasible.
 * Stored as its boolean-of-comparisons subtree over the effective variables.
 * The penalty contribution is the MINIMUM branch penalty (fm_bool_penalty), so
 * a point satisfying any one branch scores zero and the (total ≤ NM_FEAS_RANK)
 * feasibility test still means "feasible". Because the min() is non-smooth it is
 * consumed only by the derivative-free global search (NMinimize); the smooth
 * local polish leaves disjunction feasibility to the Deb accept/reject gate, and
 * FindMinimum's gradient penalty method rejects Or outright. Evaluated by the
 * interpreter rather than a compiled program — disjunctive problems are rare. */
typedef struct {
    Expr*  expr;       /* owned: the Or[...] constraint subtree                */
} FmDisjunction;

/* A "one-hot" / assignment group: an equality constraint of the form
 * x_{i1} + x_{i2} + ... + x_{im} == k over DISTINCT binary optimization
 * variables (e.g. each row/column of an assignment matrix summing to 1). The
 * integer local search repairs each group to exactly k ones so the 2-flip swap
 * move can then navigate to full feasibility — the structure single-coordinate
 * descent cannot reach from a random rounded start. `idx` is owned. */
typedef struct {
    size_t* idx;       /* owned: indices (into the effective variable list)     */
    size_t  len;
    int     k;         /* target sum                                            */
} NmOneHot;

/* Limited-memory state: the m most recent correction pairs stored in circular
 * buffers S,Y (each pair occupies one length-n row), rho_i = 1/(y_i·s_i), and
 * the H0 scaling gamma = (s_last·y_last)/(y_last·y_last). `cnt` counts valid
 * pairs (≤ m); `head` is the slot the NEXT pair overwrites (the oldest, once
 * the ring is full). */
typedef struct {
    size_t  n, m, cnt, head;
    double* S;      /* m*n */
    double* Y;      /* m*n */
    double* rho;    /* m   */
    double  gamma;
} FmLbfgsMem;

/* --- Backtracking line search + active-set bound handling -------------- *
 *
 * L-BFGS needs a line search that tries the quasi-Newton unit step (alpha = 1)
 * FIRST — the shared fm_line_search caps the initial step at 1/||d|| for
 * steepest descent, which throttles the well-scaled L-BFGS direction and stalls
 * convergence on ill-conditioned problems. Bounds are handled by an active-set
 * projection:
 * a coordinate resting on a box face with the gradient pushing outward is
 * fixed (masked out of the two-loop and the direction), so the free variables
 * optimise in the reduced subspace; the search is capped at the step that
 * reaches the nearest remaining face, at which point that coordinate joins the
 * active set. This is the practical active-set L-BFGS-B; it reaches the same
 * optima as the reference generalized-Cauchy-point algorithm. */

/* Immutable per-solve context, so the line-search helpers stay tidy. */
typedef struct {
    Expr* f; Expr** g_exprs; FmVarBind* binds; size_t n;
    const FmGenCon* gens; size_t ngens; double mu;
    const FmBox* boxes; const FmOpts* opts; bool augmented;
} FmLbfgsCtx;

/* Quadratic-model operator handed to a subproblem solver: either a dense B
 * (dogleg / trust-exact and the GLTR tridiagonal) or a Hessian-vector context
 * (the CG-based methods). fm_quad_matvec hides which one. */
typedef struct {
    size_t              n;
    const double*       B;        /* dense n·n, or NULL → use the Hv path      */
    const FmLbfgsCtx*   c;        /* Hv context (NULL for a pure dense B)       */
    const double*       xbase;    /* Hv base point                             */
    const double*       gbase;    /* Hv base gradient = ∇f(xbase)              */
    double*             xpert;    /* Hv scratch (n)                            */
    double*             gpert;    /* Hv scratch (n)                            */
    const bool*         active0;  /* all-false mask (n): unconstrained subspace */
} FmQuad;

/* A subproblem solver: given g and Δ, fill the step p and set *hits when the
 * step reaches the trust boundary. The driver recovers pᵀBp itself, so solvers
 * need not return it. Returns false only on an unrecoverable failure. */
typedef bool (*FmSubSolver)(const FmQuad* q, const double* g, double gnorm,
                            double Delta, double* p, bool* hits);

enum { NM_AUTO = 0, NM_DE, NM_NELDERMEAD, NM_RANDOMSEARCH, NM_SA, NM_SHGO,
       NM_DUAL_ANNEALING, NM_DIRECT, NM_BASIN_HOPPING };

typedef struct {
    int      method;         /* NM_AUTO / NM_DE / ...                        */
    int      search_points;  /* 0 ⇒ auto                                     */
    double   F;              /* DE scaling factor;   <0 ⇒ auto               */
    double   CR;             /* DE crossover prob.;  <0 ⇒ auto               */
    double   reflect_ratio;  /* NelderMead reflection coeff;  <0 ⇒ default 1  */
    double   expand_ratio;   /* NelderMead expansion coeff;   <0 ⇒ default 2  */
    double   contract_ratio; /* NelderMead contraction coeff; <0 ⇒ default .5 */
    double   shrink_ratio;   /* NelderMead shrink coeff;      <0 ⇒ default .5 */
    double   tolerance;      /* simplex convergence tolerance; <0 ⇒ default    */
    int      post_process;   /* -1 auto (on) / 1 on / 0 off (skip polish)    */
    Expr*    init_points;    /* "InitialPoints" -> {{...},...}, borrowed / NULL */
    Expr*    penalty_fn;     /* "PenaltyFunction" -> f, borrowed / NULL ⇒ auto */
    double   perturb_scale;  /* SA "PerturbationScale"; <0 ⇒ default 1.0       */
    Expr*    boltzmann_fn;   /* SA "BoltzmannExponent" -> f, borrowed / NULL ⇒ auto */
    int      level_iterations;/* SA "LevelIterations"; <=0 ⇒ auto (50)         */
    int      shgo_sampling;  /* SHGO "SamplingMethod": 0 Simplicial / 1 Sobol / 2 Halton */
    int      shgo_iters;     /* SHGO "Iterations" (scipy iters); <=0 ⇒ auto (1) */
    double   da_visit;       /* DualAnnealing "VisitingParameter" qv; <=0 ⇒ default 2.62 */
    double   da_accept;      /* DualAnnealing "AcceptanceParameter" qa; 0 ⇒ default -5.0 */
    double   da_init_temp;   /* DualAnnealing "InitialTemperature"; <=0 ⇒ default 5230  */
    double   da_restart_ratio;/* DualAnnealing "RestartTemperatureRatio"; <=0 ⇒ default */
    int      da_local_search;/* DualAnnealing "LocalSearch": -1 auto(on) / 1 on / 0 off  */
    /* DIRECT (DIviding RECTangles), mirroring scipy.optimize.direct. Sentinels:
     * <0 / <=0 ⇒ take the scipy default (see NM_DIRECT_* macros / nm_direct). */
    int      direct_locally_biased; /* "LocallyBiased": -1 auto(on, DIRECT-L) / 1 on / 0 off (original DIRECT) */
    double   direct_eps;     /* "Epsilon": potentially-optimal slack; <0 ⇒ 1e-4    */
    int      direct_max_fun; /* "MaxFunctionEvaluations"; <=0 ⇒ auto 1000*n (capped) */
    int      direct_max_iter;/* "MaxIterations"; <=0 ⇒ default 1000                 */
    double   direct_vol_tol; /* "VolumeTolerance"; <0 ⇒ 1e-16                        */
    double   direct_len_tol; /* "LengthTolerance"; <0 ⇒ 1e-6                         */
    double   direct_fmin;    /* "MinValue": known global minimum; -inf ⇒ inactive   */
    double   direct_fmin_rtol;/* "MinValueTolerance": rel. tol vs MinValue; <0 ⇒ 1e-4 */
    /* Basin Hopping, mirroring scipy.optimize.basinhopping. Sentinels:
     * <=0 / <0 ⇒ take the scipy default (see NM_BH_* macros / nm_basin_hopping). */
    double   bh_temp;        /* "Temperature" (scipy T); <=0 ⇒ default 1.0          */
    double   bh_step;        /* "StepSize" (scipy stepsize); <=0 ⇒ default 0.5      */
    int      bh_interval;    /* "StepInterval" (scipy interval); <=0 ⇒ default 50   */
    double   bh_target_accept;/* "TargetAcceptanceRate" (scipy target_accept_rate); <0 ⇒ 0.5 */
    double   bh_step_factor; /* "StepFactor" (scipy stepwise_factor); <0 ⇒ 0.9      */
    int      bh_niter_success;/* "SuccessIterations" (scipy niter_success); <=0 ⇒ off */
    uint64_t seed;
} NmConfig;

/* SplitMix64 — a small, fast, fully deterministic PRNG (mirrors mcint). A
 * fixed default seed makes the stochastic search reproducible so the unit
 * tests are stable; "RandomSeed" overrides it. */
typedef struct { uint64_t s; } NmRng;

/* Block-localise a set of head symbols: snapshot and clear their Own/DownValues
 * so an objective/constraint/variable expression that mentions x[i] evaluates
 * with x free — expanding Table/Sum symbolically without capturing any stray
 * user definition. Restored by nm_heads_restore. */
typedef struct { const char* name; int token; bool valid; } NmHeadSave;   /* token: mth_bind_push */

/* ------------------------------------------------------------------ *
 *  Driver context bundle + point evaluation / comparison             *
 * ------------------------------------------------------------------ */

typedef struct {
    Expr*        f_raw;          /* objective (borrowed)                     */
    Expr**       vars;           /* variable symbols (borrowed)             */
    size_t       n;
    FmVarBind*   binds;
    Expr**       g_exprs;        /* symbolic ∇f, or NULL → finite diff       */
    FmGenCon*    gens;
    size_t       ngens;
    FmBox*       boxes;
    const FmOpts* opts;
    const bool*  is_int;
    bool         any_int;
    /* True iff at least one CONTINUOUS optimization variable appears in the
     * objective. When false, the continuous variables are constraint-only helpers
     * (e.g. MTZ ordering variables in a TSP), so the expensive continuous-
     * relaxation recovery in nm_local_polish — which exists to optimize/rescue
     * continuous objective variables — is pure overhead and is skipped. */
    bool         cont_in_obj;
    const double* reg_lo;
    const double* reg_hi;
    /* Machine-precision fast path: a bytecode-compiled objective and per-general-
     * constraint programs over the effective variables, or NULL to use the
     * interpreter. Each point evaluation prefers the compiled program and falls
     * back to the interpreter when it is absent or reports a domain/non-finite
     * result — so the compiled path is a pure speedup, never a correctness risk. */
    CompiledProgram*  f_prog;    /* objective, or NULL                          */
    CompiledProgram** g_progs;   /* per-constraint (len ngens), entries may NULL */
    /* "PenaltyFunction" -> f. Borrowed / NULL ⇒ Automatic (built-in squared
     * penalty). When set, the global-search violation of each active constraint
     * is scored as f[violation] rather than violation^2; see nm_eval_pen. */
    Expr*             penalty_fn;
    /* Disjunctive (Or) constraints. Each contributes min-over-branch penalty via
     * the interpreter (fm_bool_penalty); len ndisj, borrowed from the setup. */
    FmDisjunction*    disj;
    size_t            ndisj;
    /* One-hot / assignment groups detected from the equality constraints; owned,
     * freed at driver cleanup. Empty for problems without assignment structure. */
    NmOneHot*         onehots;
    size_t            n_onehots;
    /* nm_local_polish is a basin-hopping QUENCH: an unconstrained polish uses
     * the step-capped fm_run_bfgs_local, which stays in its basin, instead of
     * the expanding search that lets the driver's final polish travel.  Set
     * by nm_basin_hopping for its own run only. */
    bool              local_quench;
} NmDriver;

/* ============================================================================
 *  Dual Annealing — Generalized Simulated Annealing (Tsallis & Stariolo,
 *  Physica A 233 (1996) 395-406; Xiang, Sun, Fan & Gong, Phys. Lett. A 233
 *  (1997) 216-220) with a local search after each Markov chain, mirroring
 *  scipy.optimize.dual_annealing.
 *
 *  Two Tsallis q-generalizations of the classical distributions:
 *    - the VISITING distribution (shape qv) draws a heavy-tailed Cauchy-Lorentz
 *      jump whose scale is set by the visiting temperature T(si). qv -> 1 is
 *      Gaussian (classical SA), qv = 2 is Cauchy (fast SA), qv > 2 has the heavy
 *      tails that let the walk escape deep basins. Jumps beyond a tail limit are
 *      folded back into the box, so a hot chain samples the box near-uniformly.
 *    - the ACCEPTANCE distribution (shape qa) is a generalized Metropolis rule
 *      on the penalized energy, with acceptance temperature T/(step+1).
 *  The temperature follows the GSA cooling schedule and REANNEALS (resets to T0)
 *  once it drops below T0 * restart_ratio, so one chain keeps exploring across
 *  the whole budget. After each chain a local search (Mathilda's shared
 *  nm_local_polish: BFGS / augmented-Lagrangian / integer descent) refines the
 *  incumbent — the second "annealing" that makes the method dual. Deb's
 *  feasibility rules (nm_better) select the reported best, so box + general
 *  constraints + integer domains work with no Dual-Annealing-specific code.
 *
 *  "SearchPoints" -> K runs K independent chains (default 1, matching scipy's
 *  single chain) and keeps the Deb-best. Sub-options: "VisitingParameter" (qv),
 *  "AcceptanceParameter" (qa), "InitialTemperature" (T0),
 *  "RestartTemperatureRatio", "LocalSearch" (on/off), "MaxIterations" (the
 *  per-chain temperature-step budget), "RandomSeed", "PostProcess".
 * ========================================================================== */

/* Visiting-distribution factors that depend only on qv (precomputed once). */
typedef struct {
    double qv;
    double factor4p;   /* sqrt(pi) * factor2 / (factor3 * (3 - qv))           */
    double factor6;    /* pi (1-f5) / sin(pi (1-f5)) / Gamma(2 - f5)          */
} DaFactors;

/* ---- The complex: vertex set + edge list (the graph 1-skeleton) ------------ */

typedef struct {
    size_t  n;          /* dimension                                            */
    double* V;          /* nv * n vertex coordinates (row-major)                */
    double* fv;         /* nv objective values                                  */
    double* pv;         /* nv constraint-violation penalties                    */
    size_t  nv, vcap;
    size_t* E;          /* ne * 2 edge endpoints (duplicates harmless)          */
    size_t  ne, ecap;
} ShgoCx;

/* Variable set: symbols (borrowed), integer-domain mask, and per-variable
 * search-interval hints parsed from {x, lo, hi} / {x, x0, lo, hi} specs. */
typedef struct {
    size_t  n;
    Expr**  vars;
    bool*   is_int;
    double* rlo;
    double* rhi;
    bool*   has_rlo;
    bool*   has_rhi;
    bool    any_int;
} NmVarSet;

/* ============ shared tuning constants ============ */


/* ------------------------------------------------------------------ *
 *  Brent's minimisation (1D, machine precision)                        *
 * ------------------------------------------------------------------ */

#define FM_CGOLD 0.3819660112501051
#define FM_ZEPS  1.0e-12

/* ================================================================== *
 *  Trust-region method family                                         *
 *  (Newton-CG, dogleg, trust-ncg, trust-exact, trust-krylov)          *
 * ================================================================== *
 *
 * Five UNCONSTRAINED smooth minimizers that mirror the corresponding
 * scipy.optimize.minimize methods. Four are genuine trust-region methods
 * sharing one driver (fm_run_trust_region) and differing only in how they
 * solve the trust-region subproblem  min_{||p||<=Δ}  g·p + ½ pᵀB p:
 *
 *   dogleg        Powell dogleg path (needs a positive-definite Hessian B)
 *   trust-ncg     Steihaug-Toint truncated CG (Hessian-vector products only)
 *   trust-exact   Moré-Sorensen near-exact subproblem (indefinite B / hard case)
 *   trust-krylov  GLTR: Lanczos-tridiagonalize B in the Krylov space of g, then
 *                 solve the small tridiagonal subproblem exactly (Moré-Sorensen)
 *
 * Newton-CG is line-search (not trust-region) and gets its own runner.
 *
 * Curvature access splits the family: dogleg and trust-exact form the full
 * Hessian (symbolic via fm_eval_hessian, else finite-differenced column by
 * column from the compiled gradient); the other three never form B and use
 * Hessian-vector products Hv ≈ (∇f(x+hv)-∇f(x))/h — the exact FD kernel
 * fm_tnc_hessvec already used by TNC. scipy's trust-region methods are all
 * unconstrained, so the dispatcher rejects general (non-box) constraints for
 * these five exactly as Powell/NelderMead do; the runners assume ngens == 0.
 *
 * Constants match scipy._trustregion: Δ0 = 1, Δmax = 1000, accept when the
 * actual/predicted-reduction ratio ρ > 0.15, shrink Δ by ¼ when ρ < ¼, expand
 * by 2 when ρ > ¾ AND the step reached the boundary. */

#define FM_TR_DELTA0   1.0
#define FM_TR_DELTAMAX 1000.0
#define FM_TR_ETA      0.15

/* ================================================================== *
 *  NMinimize / NMaximize — numerical GLOBAL optimization             *
 * ================================================================== *
 *
 *  Layered directly on the FindMinimum machinery above. NMinimize reuses
 *  the same Block-style variable binding (fm_bind_*), objective and
 *  constraint evaluation (fm_eval_scalar / fm_eval_penalty), constraint
 *  parsing (fm_collect_constraints → boxes + general FmGenCon[] +
 *  disjunctions), local polishers (fm_run_bfgs / fm_run_penalty, plus
 *  fm_run_bfgs_mpfr for WorkingPrecision), and the result builders. What is new
 *  here is the stochastic *global* search — DifferentialEvolution (Automatic
 *  default), NelderMead, RandomSearch, SimulatedAnnealing — mixed-integer
 *  handling via Element[x, Integers], and the infeasible {Infinity, ...} return.
 *
 *  Constraints are handled with Deb's feasibility rules during the global
 *  search (no penalty-weight tuning): a feasible point always beats an
 *  infeasible one; among feasible points the smaller objective wins; among
 *  infeasible points the smaller total violation wins. The global best is
 *  then polished with the exact local solver and re-checked for feasibility.
 *
 *  Disjunctive (Or) constraints — feasible iff at least one branch holds — are
 *  supported here (but not in FindMinimum's smooth gradient path): each adds its
 *  minimum-branch penalty (fm_bool_penalty), 0 when any branch is satisfied, so
 *  the same Deb gate selects it with no extra tuning. The derivative-free global
 *  search consumes the non-smooth min directly; the local polish optimises only
 *  the conjunctive part and the post-polish feasibility gate keeps the result
 *  inside the disjunctive-feasible region.
 */

#define NM_DEFAULT_SPAN   10.0     /* half-width of the default search box   */
#define NM_BOUND_SPAN     20.0     /* span added when only one bound is known*/
#define NM_AUTO_RUNS      4        /* Method -> Automatic: independent best-of-K
                                    * DE runs (distinct seeds, keep best) for
                                    * robustness against a stochastic search's
                                    * seed luck on a deceptive basin           */
/* ------------------------------------------------------------------------
 * TWO feasibility thresholds, because there are two genuinely different jobs.
 * Both are stated on the ACTUAL constraint violation and SQUARED here, since
 * nm_eval_pen accumulates Σ violation² (findmin_nm_common.c:230-268) and every
 * comparison below is against that squared total. Do NOT compare an unsquared
 * quantity against either.
 *
 *   NM_FEAS_RANK   — Deb's rule during the SEARCH. A ranking heuristic: "which
 *                    of these two candidates should the search prefer." It is
 *                    LOOSE on purpose. Deb's rule only consults the objective
 *                    when BOTH points count as feasible; if the threshold is
 *                    tighter than the residual the problem can actually reach,
 *                    nothing is ever feasible, the rule degenerates to
 *                    `pa < pb`, and the search silently stops optimising the
 *                    objective at all. That is not hypothetical — setting this
 *                    to 1e-16 made the 15-dimensional equality-constrained
 *                    test_minimax_chebyshev return 1.85479 against a known
 *                    optimum of 0.125116, because its best achievable residual
 *                    is 1.15e-8 (squared: 1.32e-16) and so never qualified.
 *
 *   NM_FEAS_RETURN — the RETURN path. A correctness claim: "a caller is being
 *                    handed this point and told it satisfies its constraints."
 *                    It is TIGHT, and it is enforced — a result that cannot
 *                    meet it is reported as {Infinity, x -> Indeterminate}
 *                    rather than returned with a violation and called feasible.
 *
 * These are deliberately different numbers with deliberately different names.
 * The original bug was ONE constant doing BOTH jobs by accident: NM_FEAS_EPS
 * was documented as "penalty ≤ this ⇒ feasible", was compared against a squared
 * quantity (so it meant a 1e-4 violation, not 1e-8), and was used both to steer
 * the search and to decide what got returned. NMinimize therefore answered
 * NMinimize[{x^2+y^2, x+y >= 2}, {x,y}] with x + y = 1.99990 — a point violating
 * its own constraint, reported as the solution (docs/notes/NMINIMIZE_FEASIBILITY_BUG.md).
 * Splitting the constant is not re-introducing that: the failure there was an
 * unnamed conflation, and the fix is that each threshold is now named for the
 * question it answers and used only for that question.
 *
 * nm_better()        uses NM_FEAS_RANK   — search-time ranking.
 * nm_better_return() uses NM_FEAS_RETURN — post-polish selection and the gate.
 *
 * NM_FEAS_RANK is 1.0e-8, bit-identical to the historical NM_FEAS_EPS, so
 * search trajectories are unchanged from before this split.
 * ------------------------------------------------------------------------ */
#define NM_FEAS_RANK_VIOL    1.0e-4   /* search ranking: loose, keeps Deb's rule
                                       * able to reach its objective branch      */
#define NM_FEAS_RANK         (NM_FEAS_RANK_VIOL * NM_FEAS_RANK_VIOL)
/* 1.0e-5 is an EMPIRICAL bound, not a round number, and the value was corrected
 * downward-to-upward once during this fix rather than guessed:
 *
 *   continuous, all 8 methods   ~4e-12 .. 7.5e-12   (measured)
 *   mixed-integer + continuous  ~6e-6               (measured)
 *
 * Units and provenance: these are the max constraint VIOLATION of the returned
 * point (not the squared penalty NM_FEAS_RETURN is compared against), measured
 * on NMinimize[{x^2 + y^2, x + y >= 2}, {x, y}] with each of the 8 Method
 * settings (DifferentialEvolution, NelderMead, RandomSearch,
 * SimulatedAnnealing, SHGO, DualAnnealing, DIRECT, BasinHopping). An equality
 * such as x^2 + y^2 == 1 lands at ~7e-9 (penalty ~5e-17). Until 2026-09-28
 * NelderMead was the exception at ~1e-6 (penalty ~1e-12, inside the gate but
 * six orders looser): its per-restart polish guard kept the raw fixed-penalty
 * simplex vertex over the polished feasible point; see nm_neldermead. Re-measured
 * after that fix: 4.0e-12 for NelderMead as well.
 *
 * The mixed-integer path refines continuous coordinates through the penalty
 * solver with integers pinned, and that solve converges to ~6e-6, not to the
 * ~1e-12 the purely-continuous path reaches. A guarantee tighter than the
 * implementation can honour does not make results more correct — it turns
 * solvable problems into {Infinity, x -> Indeterminate}. An earlier 1.0e-6 here
 * did exactly that to
 * NMinimize[{x + 2y, x^2 + 2y^2 <= 3, x + y == 2, x in Integers}, {x, y}],
 * which has the exact solution x = 1, y = 1.
 *
 * So this is set where every supported problem class can actually meet it: 10x
 * tighter than the violation the bug shipped (1e-4) and 100x tighter than the
 * old effective give-up threshold (1e-3), while never rejecting a problem the
 * solver can genuinely solve. Tightening it further is a real improvement and
 * requires first tightening the mixed-integer continuous refinement — see
 * docs/notes/NMINIMIZE_FEASIBILITY_BUG.md. */
#define NM_FEAS_RETURN_VIOL  1.0e-5   /* return path: what a caller may receive */
#define NM_FEAS_RETURN       (NM_FEAS_RETURN_VIOL * NM_FEAS_RETURN_VIOL)
#define NM_PENALTY_MU     1.0e6    /* fixed penalty weight for NelderMead/SA */
#define NM_SA_TOTAL_CAP   120000   /* SA aggregate iteration cap across chains
                                    * when "SearchPoints" -> K > 1 restarts     */
#define NM_SA_BURN_IN     30       /* trial steps probed per chain to measure
                                    * the objective scale for the temperature   */
#define NM_DEFAULT_SEED   20260814ULL
#define NM_MAX_REGION_EXPAND 4     /* infeasible-region rescue: grow +-SPAN by
                                    * 10^k for k = 1..this (up to +-1e5)       */
#define NM_MAX_INT_EDGE_EXPAND 16 /* an integer best point pinned to an unbounded
                                    * side: widen it 10x up to this many times
                                    * (10 * 10^16 > 2^53) before ::ubnd */

/* Dual Annealing (Generalized Simulated Annealing) defaults, matching
 * scipy.optimize.dual_annealing. See nm_dual_annealing. */
#define NM_DA_VISIT          2.62      /* qv: visiting-distribution shape, (1,3] */
#define NM_DA_ACCEPT        (-5.0)     /* qa: acceptance-distribution shape      */
#define NM_DA_INIT_TEMP      5230.0    /* T0: initial (and post-reanneal) temp   */
#define NM_DA_RESTART_RATIO  2.0e-5    /* reanneal when T < T0 * this            */
#define NM_DA_MAXITER        1000      /* temperature-step budget (scipy maxiter)*/
#define NM_DA_MAXFUN         10000000LL/* objective-evaluation safety cap        */
#define NM_DA_STALL_MAX      1000      /* forced local search after this many
                                        * non-improving chains (scipy default)   */
#define NM_DA_TAIL_LIMIT     1.0e8     /* clamp bound on a raw visiting jump      */
#define NM_DA_MIN_VISIT      1.0e-10   /* nudge off the lower bound after wrap    */

/* DIRECT (DIviding RECTangles) defaults, matching scipy.optimize.direct.
 * See nm_direct. */
#define NM_DIRECT_EPS        1.0e-4    /* eps: potentially-optimal slack          */
#define NM_DIRECT_MAXITER    1000      /* maxiter: division-round budget          */
#define NM_DIRECT_MAXFUN_PER_DIM 1000  /* auto maxfun = this * n (scipy rule)     */
#define NM_DIRECT_MAXFUN_CAP 20000000  /* absolute maxfun ceiling (~1 GiB store)  */
#define NM_DIRECT_VOLTOL     1.0e-16   /* stop when incumbent cell volume < this  */
#define NM_DIRECT_LENTOL     1.0e-6    /* stop when incumbent cell half-side < this*/
#define NM_DIRECT_FMINRTOL   1.0e-4    /* rel. tol for the MinValue early stop     */

/* ============================================================================
 *  Basin Hopping — Monte-Carlo minimization (Wales & Doye, J. Phys. Chem. A 101
 *  (1997) 5111-5116), mirroring scipy.optimize.basinhopping.
 *
 *  Each hop is a random displacement of the current point followed by a full
 *  LOCAL MINIMIZATION (the "quench"); the Metropolis accept/reject then compares
 *  the two LOCALLY-MINIMIZED energies rather than the raw objective, so the walk
 *  moves on the coarse-grained landscape of basin floors instead of the rugged
 *  surface — the feature that makes it strong on funnel-shaped multimodal
 *  problems. One step:
 *    1. x_trial = clip(x_cur + Uniform(-stepsize, stepsize)^n)  into the box.
 *    2. quench: nm_local_polish(x_trial) -> (f, pen).
 *    3. accept iff exp(min(0, -(E_trial - E_cur)/T)) >= rand  (generalized
 *       Metropolis on the penalized energy E = f + MU*pen).
 *    4. every "StepInterval" steps, ADAPT the step size toward a target accept
 *       rate: rate > target => stepsize /= factor (bigger steps, escape a basin),
 *       else stepsize *= factor (smaller steps).
 *  The lowest quenched point ever seen (by Deb's rules, nm_better) is reported,
 *  so box + general + integer constraints work through the shared nm_local_polish
 *  with no Basin-Hopping-specific code. "SearchPoints" -> K runs K independent
 *  multi-start hops and keeps the Deb-best (default NM_BH_RUNS = 2; scipy runs 1);
 *  MaxIterations is the hop count (default 100 == scipy niter). The one
 *  differences from scipy are the local minimizer (Mathilda's BFGS /
 *  augmented-Lagrangian / integer-descent polish, not L-BFGS-B/SLSQP), the
 *  return-to-best restart (NM_BH_RESET) and the two default chains.
 * ========================================================================== */

/* Basin Hopping defaults, matching scipy.optimize.basinhopping. See
 * nm_basin_hopping. */
#define NM_BH_TEMP           1.0       /* T:  Metropolis temperature (scipy T)      */
#define NM_BH_STEP           0.5       /* stepsize: initial displacement half-width */
#define NM_BH_INTERVAL       50        /* interval: steps between step-size updates */
#define NM_BH_TARGET_ACCEPT  0.5       /* target acceptance rate for the adaptation */
#define NM_BH_STEP_FACTOR    0.9       /* multiplicative step-size adjustment factor*/
#define NM_BH_NITER          100       /* default hop count (== scipy niter)        */
/* The two deliberate departures from scipy's defaults (see nm_basin_hopping):
 * restart the walk from the best minimum after NM_BH_RESET consecutive hops
 * that did not improve it, and run NM_BH_RUNS independent chains unless
 * "SearchPoints" says otherwise. */
#define NM_BH_RESET          5         /* non-improving hops before return-to-best  */
#define NM_BH_RUNS           2         /* default independent chains (SearchPoints) */

/* ===== file-static global registries (defined in findmin_common.c) ===== */
extern double g_fm_al_fscale;
extern bool g_fm_quiet;
extern const char* g_fm_name;
extern const double* g_fm_al_lambda;
extern const FmGenCon* g_fm_al_gens;
extern Expr* g_fm_obj_expr;
extern CompiledProgram* g_fm_obj_prog;
extern size_t g_fm_obj_nargs;
extern Expr** g_fm_grad_exprs;
extern CompiledProgram** g_fm_grad_progs;
extern size_t g_fm_grad_n;

/* Compiled programs for the other expressions a solve evaluates over and over
 * -- the general constraints and their gradient components -- keyed by node
 * identity and consulted by fm_eval_scalar / fm_eval_gradient after the
 * objective registration above. Without them the penalty path evaluated every
 * constraint, and each component of its gradient, in the interpreter at every
 * point, re-binding all n variables each time, though the driver had already
 * compiled the constraints for its own search. Programs are borrowed. A
 * driver takes fm_progs_mark() before registering and fm_progs_release(mark)
 * before freeing the programs or the expressions, so a nested solve leaves its
 * caller's entries in place. A registered node is alive (the driver holds it),
 * so its address cannot be reused by another expression meanwhile. */
size_t fm_progs_mark(void);
void   fm_progs_register(const Expr* e, CompiledProgram* p, size_t nargs);
void   fm_progs_release(size_t mark);

/* The MPFR twin of the registry above: arbitrary-precision programs
 * (autocompile_new_prec at the WorkingPrecision) for the objective and the
 * components of its symbolic gradient, keyed by node identity. When one is
 * registered for the expression fm_eval_with_bindings is asked to evaluate at
 * an MPFR spec, the point is served by the register machine -- no expr_copy,
 * no n OwnValue installs, no interpreter walk re-numericalizing every exact
 * constant (Cos[Pi (3 - Sqrt[5])] in a Thomson energy) at every point -- and
 * falls back to the interpreter for that point when the program declines (a
 * non-finite value). Never consulted with an EvaluationMonitor, which fires
 * per interpreter evaluation. Programs are borrowed; the same mark / release
 * discipline as fm_progs_*. */
struct AutoCompiled;
size_t fm_mpfr_progs_mark(void);
void   fm_mpfr_progs_register(const Expr* e, struct AutoCompiled* ac, size_t nargs);
void   fm_mpfr_progs_release(size_t mark);

/* ============ cross-file function prototypes ============ */

void fm_warn(const char* fn, const char* tag, const char* fmt, ...);
/* The expression as a message would show it: the InputForm string when it
 * is at most `budget` characters, else a skeleton in the style of Short --
 * a long Plus / Times / List keeps its first and last elements around a
 * <<k>> count (a 3000-term objective in FindMinimum::nrnum printed whole).
 * Owned string. */
char* fm_short_string(const Expr* e, size_t budget);
/* Head::precw, shared by FindMinimum, FindMaximum, NMinimize, NMaximize and
 * FindRoot.  `held` is the objective (or system, constraint, gradient ...)
 * as the call gave it, its variables already blocked.  At a WorkingPrecision
 * a machine number it reaches -- written in it, or through a symbol's value
 * (c = 0.1; FindMinimum[(x - c)^2, ..., WorkingPrecision -> 30]) -- would run
 * the whole search at machine precision while the answer is tagged with the
 * working precision.  When the evaluated form holds a machine real this
 * says so once (*warned guards repeats; `fn_text` is the text shown in the
 * message, NULL for the evaluated expression itself) and returns
 * SetPrecision[evaluated, digits], owned, as the reference computes: the
 * machine numbers extended to the working precision.  NULL when there is
 * no machine number (the caller keeps `held`).  `digits_text` is the
 * WorkingPrecision as the message prints it ("30." or "30"). */
Expr* fm_precw_lift(const char* head, const Expr* held, double digits,
                    const char* digits_text, bool* warned, const Expr* fn_text);
/* g_fm_name::cvmit -- the main iteration loop hit MaxIterations. */
void fm_warn_maxit(const FmOpts* opts);
/* g_fm_name::lstol, the reference's text (opts: the precision it names). */
void fm_warn_lstol(const FmOpts* opts);
/* Element[pt, region] as inequalities over pt (a List of the region's
 * dimension, or a scalar for an Interval): Disk, Ball, Rectangle, Cuboid,
 * Interval, and whatever RegionMember states as inequalities.  Owned; NULL
 * when the region is not one of those. */
Expr* fm_region_constraint(const Expr* pt, const Expr* region);
/* Every |d_i| <= t_i = max(10^-AccuracyGoal, 10^-PrecisionGoal |x_i|), and
 * sum |g_i| t_i <= max(10^-PrecisionGoal |f|, 10^-AccuracyGoal): a predicted
 * step to the minimiser inside the requested tolerance, across which the
 * gradient is noise at f's goal (a line search that fails there has
 * converged, not failed). */
bool fm_step_within_goals(const double* x, const double* d, const double* g, double fx,
                          size_t n, const FmOpts* opts);
bool fm_expr_to_double_real(Expr* e, double* out);
bool fm_is_option_arg(Expr* e);
bool fm_parse_working_precision(Expr* val,
                                       FmPrecMode* mode, long* bits);
bool fm_parse_goal(Expr* val, double* digits_out);
bool fm_apply_option(Expr* rule, FmOpts* opts);
void fm_bind_snapshot(FmVarBind* b, const char* name);
void fm_bind_clear_temp(FmVarBind* b);
void fm_bind_restore(FmVarBind* b);
void fm_fire_monitor(Expr* monitor);
Expr* fm_eval_with_bindings(Expr* f, FmVarBind* binds,
                                   Expr* const* values, size_t n,
                                   Expr* eval_monitor,
                                   NumericSpec spec);
bool fm_eval_scalar(Expr* f, FmVarBind* binds,
                           const double* x, size_t n,
                           const FmOpts* opts, double* out);
Expr** fm_compute_gradient(Expr* f, Expr** vars, size_t n);
Expr*** fm_compute_hessian(Expr* f, Expr** vars, size_t n);
bool fm_grad_finite_diff(Expr* f, FmVarBind* binds,
                                const double* x, size_t n,
                                const FmOpts* opts, double* g_out);
bool fm_eval_gradient(Expr** g_exprs, FmVarBind* binds,
                             const double* x, size_t n,
                             const FmOpts* opts, double* g_out);
bool fm_eval_hessian(Expr*** H_exprs, FmVarBind* binds,
                            const double* x, size_t n,
                            const FmOpts* opts, double* H_out /* n*n */);
Expr* fm_build_result(double fmin, Expr** vars, const double* vals,
                             size_t n);
/* Final gradient polish of a machine-precision local minimiser of a smooth
 * objective (unconstrained or box-interior).
 *
 * Every solver stops on tests that compare VALUES of f (line search, step
 * size, simplex spread) or on a central-difference gradient, and near a
 * minimum f(x* + d) - f(x*) ~ |d|^2: with f known to eps the minimiser is
 * resolved only to ~sqrt(eps) -- the argmin of a smooth 1-D objective came
 * back 5e-8 off while its values agreed to the last digit.  The gradient
 * vanishes linearly in d, so Newton steps on an accurate gradient (symbolic,
 * else the order-4 difference) seeded with a difference Hessian keep
 * converging to ~eps^(4/5).  A step is accepted only when it stays strictly
 * inside the box, reduces |g| and does not raise f above its resolution, so
 * the result is never worse than the input.  Declines (returns false, x and
 * fx unchanged) when x is on a box bound, n > FM_POLISH_MAX_DIM, the Hessian
 * is not positive definite, or no step was accepted.  x, fx in/out. */
#define FM_POLISH_MAX_DIM 10
bool fm_polish_min(Expr* f, FmVarBind* binds, Expr** g_exprs, size_t n,
                   const FmOpts* opts, const FmBox* boxes, double* x, double* fx);
#ifdef USE_MPFR
Expr* fm_build_result_mpfr(const mpfr_t fmin, Expr** vars,
                                  mpfr_t const* vals, size_t n);
mpfr_t* fm_mpfr_array(size_t count, long bits);
void fm_mpfr_array_free(mpfr_t* arr, size_t count);
bool fm_run_bfgs_mpfr(Expr* f, Expr** vars, size_t n,
                             FmVarBind* binds, Expr** g_exprs,
                             mpfr_t* x, /* in/out */
                             const FmBox* boxes,
                             const FmOpts* opts,
                             mpfr_t fx_out);
/* Gradient polish of an MPFR minimiser: quasi-Newton steps judged by the
 * gradient (fm_run_bfgs_mpfr's final polish), which resolve the minimiser
 * to nearly the working precision where tests on values of f stop at half
 * of it.  The inverse Hessian is seeded from the exact Hessian when H_exprs
 * (may be NULL) evaluates at x, else from a difference Hessian of the
 * gradient (g_exprs may be NULL: differences of f).  A coordinate on a bound
 * of its box is held and the others are polished; a polished point that
 * leaves the box, or a Hessian that is not positive definite, leaves x
 * unchanged.  x, fx in/out; true when the polish moved x. */
bool fm_polish_min_mpfr(Expr* f, FmVarBind* binds, Expr** g_exprs, Expr*** H_exprs,
                        size_t n, const FmOpts* opts, const FmBox* boxes,
                        mpfr_t* x, mpfr_t fx);
/* f at the MPFR point x (n coordinates) into out, at opts->wp_bits; false
 * when f is not real-valued there. */
bool fm_eval_at_mpfr(Expr* f, FmVarBind* binds, mpfr_t* x, size_t n,
                     const FmOpts* opts, mpfr_t out);
/* --- shared pieces of the WorkingPrecision solvers (findmin_common.c) --- */
/* The gradient at x: the symbolic one when g_exprs evaluates there, else
 * central differences of f at the working precision. */
bool fm_gradient_mpfr(Expr* f, FmVarBind* binds, Expr** g_exprs,
                      mpfr_t* x, size_t n, const FmOpts* opts, mpfr_t* g_out);
/* The symbolic Hessian H_exprs (n x n) at x into H_out (row-major, n*n);
 * false when H_exprs is NULL or an entry is not a real number there. */
bool fm_eval_hessian_mpfr(Expr*** H_exprs, FmVarBind* binds, mpfr_t* x, size_t n,
                          const FmOpts* opts, mpfr_t* H_out);
/* A forward-difference Hessian of the gradient (symbolic, else central
 * differences) at x into A (n*n), symmetrised; the columns of coordinates
 * marked in act (may be NULL) are skipped and left zero. */
bool fm_fd_hessian_mpfr(Expr* f, FmVarBind* binds, Expr** g_exprs,
                        mpfr_t* x, size_t n, const FmOpts* opts,
                        const bool* act, mpfr_t* A);
/* Projected Armijo line search along d from x (value f0, gradient g,
 * g.d = g_dot_d < 0) at the working precision; the accepted step, value and
 * point into alpha_out, f_out, x_out.  False when no step decreases f. */
bool fm_line_search_mpfr(Expr* f, FmVarBind* binds, size_t n,
                         mpfr_t const* x, mpfr_t const* d, mpfr_t const* g,
                         const mpfr_t f0, const mpfr_t g_dot_d,
                         const FmBox* boxes, const FmOpts* opts,
                         mpfr_t alpha_out, mpfr_t f_out, mpfr_t* x_out);
void fm_project_box_mpfr(mpfr_t* x, size_t n, const FmBox* boxes);
void fm_mpfr_norm2(mpfr_t out, mpfr_t* v, size_t n);
/* out = 10^-digits (0 for an infinite goal). */
void fm_tol_from_digits(mpfr_t out, double digits);
/* Brent's parabolic minimiser of a function of one real variable at the
 * working precision on the bracket a < b < c (any order of a and c), the
 * iterates clamped to [lo, hi] (either may be NULL: unbounded).  With line
 * true it is a line search of a multi-variable method: the bracket-width
 * test alone (no test on the value), no StepMonitor, no cvmit.  The
 * minimiser and its value into x_out, fx_out; false when ev fails. */
typedef bool (*FmMpfrLineFn)(void* ctx, const mpfr_t t, mpfr_t out);
bool fm_brent_core_mpfr(FmMpfrLineFn ev, void* ctx, const FmOpts* opts,
                        mpfr_srcptr a_in, mpfr_srcptr b_in, mpfr_srcptr c_in,
                        mpfr_srcptr lo, mpfr_srcptr hi, bool line,
                        mpfr_t x_out, mpfr_t fx_out);
/* Newton (exact or user Hessian, Levenberg-shifted Cholesky), Polak-Ribiere+
 * conjugate gradient and Powell's principal-axis method at the working
 * precision: the MPFR twins of fm_run_newton / fm_run_cg / fm_run_powell,
 * box constraints only.  x in/out at opts->wp_bits, the minimum into fx_out;
 * false when f or its gradient cannot be evaluated at the start. */
bool fm_run_newton_mpfr(Expr* f, size_t n, FmVarBind* binds, Expr** g_exprs,
                        Expr*** H_exprs, mpfr_t* x, const FmBox* boxes,
                        const FmOpts* opts, mpfr_t fx_out);
bool fm_run_cg_mpfr(Expr* f, size_t n, FmVarBind* binds, Expr** g_exprs,
                    mpfr_t* x, const FmBox* boxes, const FmOpts* opts, mpfr_t fx_out);
bool fm_run_powell_mpfr(Expr* f, size_t n, FmVarBind* binds, Expr** g_exprs,
                        mpfr_t* x, const FmBox* boxes, const FmOpts* opts, mpfr_t fx_out);
#endif /* USE_MPFR */
FmSpecKind fm_parse_var_spec(Expr* spec, Expr** var_out,
                                    Expr** x0_out, Expr** x1_out,
                                    Expr** xmin_out, Expr** xmax_out);
/* A variable atom: a bare symbol x, or an indexed accessor v[k] (a function with
 * a symbol head other than List). See fm_parse_var_spec / the driver. */
bool fm_is_var_atom(const Expr* e);
/* True when the symbol `s` can serve as an optimization variable: it evaluates
 * to itself (no OwnValue, e.g. not an active Table/Do iterator) and is not a
 * numeric constant such as Pi or E. Used to tell the variable list {x, y} from
 * the scalar spec {x, x0} when x0 is written as a symbol carrying a value. */
bool fm_symbol_is_free(Expr* s);
/* Mark in act[i] the BINDING box bounds at x: coordinate i sits on (within
 * 1e-12 relative of) a bound and the gradient g pushes it outward, so a
 * projected descent step must hold it fixed. Returns the number marked; with
 * boxes == NULL clears act and returns 0. */
size_t fm_box_binding_mask(const double* x, const double* g, size_t n,
                           const FmBox* boxes, bool* act);
bool fm_constraint_to_g(Expr* cmp, Expr** expr_out, bool* equality_out);
bool fm_bool_supported(Expr* c);
bool fm_collect_constraints(Expr* cons, Expr** vars, size_t nvars,
                                   FmBox* boxes,
                                   FmGenCon** gens_inout, size_t* ngens_inout,
                                   size_t* gens_cap_inout,
                                   FmDisjunction** disj_inout,
                                   size_t* ndisj_inout, size_t* disj_cap_inout);
void fm_project_box(double* x, size_t n, const FmBox* boxes);
#ifdef USE_MPFR
/* The lower (upper = false) or upper bound of `b` at out's precision: the
 * exact bound rounded toward the inside of the box when there is one, else
 * the double. */
void fm_box_bound_mpfr(const FmBox* b, bool upper, mpfr_t out);
/* After a 1-D Brent search at the working precision: move x onto a bound of
 * box1 that lies within a few PrecisionGoal tolerances of it when f is no
 * larger there (x, fx updated in place). */
void fm_brent_snap_bound_mpfr(Expr* f, FmVarBind* bind, const FmOpts* opts,
                              const FmBox* box1, mpfr_t x, mpfr_t fx);
#endif
bool fm_eval_penalty(const FmGenCon* gens, size_t ngens,
                            FmVarBind* binds, const double* x, size_t n,
                            const FmOpts* opts, double* pen_out);
bool fm_eval_augmented(Expr* f, FmVarBind* binds,
                              const double* x, size_t n,
                              const FmGenCon* gens, size_t ngens,
                              double mu, const FmOpts* opts, double* out);
bool fm_eval_aug_gradient(Expr* f, Expr** g_exprs,
                                 const FmGenCon* gens, size_t ngens,
                                 double mu,
                                 FmVarBind* binds, const double* x, size_t n,
                                 const FmOpts* opts, double* g_out);
bool fm_line_search(Expr* f, FmVarBind* binds, size_t n,
                           const double* x, const double* d,
                           double f0, double g_dot_d,
                           const FmGenCon* gens, size_t ngens, double mu,
                           const FmBox* boxes,
                           const FmOpts* opts,
                           double* alpha_out, double* f_out, double* x_out);
bool fm_bracket(Expr* f, FmVarBind* binds, const FmOpts* opts,
                       double x0, const FmBox* box1,
                       double* a_out, double* b_out, double* c_out);
/* As fm_bracket, but the downhill search starts from the TWO user-supplied
 * points x0 and x1 (the FindMinimum[f, {x, x0, x1}] form) instead of x0 and
 * an automatic step. */
bool fm_bracket2(Expr* f, FmVarBind* binds, const FmOpts* opts,
                        double x0, double x1, const FmBox* box1,
                        double* a_out, double* b_out, double* c_out);
#ifdef USE_MPFR
/* MPFR bracket. When has_x1, the search starts from x0 and x1 (two-start
 * form); otherwise from x0 and an automatic step. */
bool fm_bracket_mpfr(Expr* f, FmVarBind* bind, const FmOpts* opts,
                            const mpfr_t x0, bool has_x1, double x1,
                            const FmBox* box1,
                            mpfr_t a, mpfr_t b, mpfr_t c,
                            mpfr_t fa, mpfr_t fb, mpfr_t fc);
bool fm_brent_min_mpfr(Expr* f, FmVarBind* bind, const FmOpts* opts,
                              const mpfr_t a_in, const mpfr_t b_in, const mpfr_t c_in,
                              const FmBox* box1,
                              mpfr_t x_out, mpfr_t fx_out);
#endif /* USE_MPFR */
bool fm_brent_min(Expr* f, FmVarBind* bind, const FmOpts* opts,
                         double a, double b, double c,
                         const FmBox* box1,
                         double* x_out, double* fx_out);
bool fm_chol_factor(double* H, size_t n, double tau);
void fm_chol_solve(const double* L, size_t n,
                          const double* b, double* x);
bool fm_run_bfgs(Expr* f, Expr** vars, size_t n,
                        FmVarBind* binds, Expr** g_exprs,
                        double* x, /* in/out */
                        const FmGenCon* gens, size_t ngens, double mu,
                        const FmBox* boxes,
                        const FmOpts* opts,
                        double* fx_out);
/* Step-capped Armijo BFGS on f (no penalty): stays in its starting basin.
 * BasinHopping's quench; see findmin_bfgs.c. */
bool fm_run_bfgs_local(Expr* f, Expr** vars, size_t n,
                       FmVarBind* binds, Expr** g_exprs,
                       double* x, /* in/out */
                       const FmBox* boxes,
                       const FmOpts* opts,
                       double* fx_out);
bool fm_run_cg(Expr* f, Expr** vars, size_t n,
                      FmVarBind* binds, Expr** g_exprs,
                      double* x,
                      const FmGenCon* gens, size_t ngens, double mu,
                      const FmBox* boxes,
                      const FmOpts* opts,
                      double* fx_out);
bool fm_run_newton(Expr* f, Expr** vars, size_t n,
                          FmVarBind* binds, Expr** g_exprs, Expr*** H_exprs,
                          double* x,
                          const FmGenCon* gens, size_t ngens, double mu,
                          const FmBox* boxes,
                          const FmOpts* opts,
                          double* fx_out);
bool fm_lbfgs_fg(const FmLbfgsCtx* c, const double* p, double* fval, double* g);
bool fm_lbfgs_linesearch(const FmLbfgsCtx* c, const double* x, const double* d,
                                double f0, double dphi0, double alpha_max,
                                double* xa, double* ga, double* f_out, double* a_out);
/* fm_lbfgs_linesearch whose first trial step is a_init (capped at alpha_max)
 * instead of the unit step: L-BFGS-B's first iteration, whose direction -g
 * carries no curvature scale, starts at 1/|d| as the reference code does. */
/* Set by fm_lbfgs_linesearch(_from) when its expansion budget ran out with f
 * still falling steeply, the step grown FM_LS_UNBOUNDED_STEP-fold or more over
 * its first trial: the objective decreases without bound along d.  Cleared on
 * entry. */
#define FM_LS_UNBOUNDED_STEP 1e9
extern bool g_fm_ls_unbounded;
/* Whether the last fm_run_bfgs stopped because its line search found the
 * objective unbounded below along the search direction (set by every run). */
extern bool g_fm_bfgs_unbounded;
bool fm_lbfgs_linesearch_from(const FmLbfgsCtx* c, const double* x, const double* d,
                              double f0, double dphi0, double alpha_max, double a_init,
                              double* xa, double* ga, double* f_out, double* a_out);
bool fm_run_lbfgsb(Expr* f, Expr** vars, size_t n,
                          FmVarBind* binds, Expr** g_exprs,
                          double* x, /* in/out */
                          const FmGenCon* gens, size_t ngens, double mu,
                          const FmBox* boxes,
                          const FmOpts* opts,
                          double* fx_out);
bool fm_run_gradient(Expr* f, Expr** vars, size_t n,
                          FmVarBind* binds, Expr** g_exprs,
                          double* x, /* in/out */
                          const FmGenCon* gens, size_t ngens, double mu,
                          const FmBox* boxes,
                          const FmOpts* opts,
                          double* fx_out);
bool fm_tnc_grad(const FmLbfgsCtx* c, const double* p, double* g);
bool fm_tnc_hessvec(const FmLbfgsCtx* c, const double* x, const double* g_base,
                           const double* v, const bool* active,
                           double* xpert, double* gpert, double* Hv);
void fm_tnc_cg(const FmLbfgsCtx* c, const double* x, const double* g_base,
                      const double* gm, const bool* active,
                      double* p, double* r, double* d, double* Hd,
                      double* xpert, double* gpert);
bool fm_run_tnc(Expr* f, Expr** vars, size_t n,
                       FmVarBind* binds, Expr** g_exprs,
                       double* x, /* in/out */
                       const FmGenCon* gens, size_t ngens, double mu,
                       const FmBox* boxes,
                       const FmOpts* opts,
                       double* fx_out);
double fm_dot(const double* a, const double* b, size_t n);
void fm_matvec(const double* B, size_t n, const double* v, double* out);
bool fm_quad_matvec(const FmQuad* q, const double* v, double* out);
bool fm_tr_dogleg(const FmQuad* q, const double* g, double gnorm,
                         double Delta, double* p, bool* hits);
bool fm_tr_steihaug(const FmQuad* q, const double* g, double gnorm,
                           double Delta, double* p, bool* hits);
bool fm_tr_moresorensen(const FmQuad* q, const double* g, double gnorm,
                               double Delta, double* p, bool* hits);
bool fm_tr_gltr(const FmQuad* q, const double* g, double gnorm,
                       double Delta, double* p, bool* hits);
bool fm_run_trust_region(Expr* f, Expr** vars, size_t n,
                                FmVarBind* binds, Expr** g_exprs, Expr*** H_exprs,
                                double* x, /* in/out */ const FmBox* boxes,
                                const FmOpts* opts, double* fx_out,
                                FmSubSolver solve_sub, bool needs_dense_B);
bool fm_run_newton_cg(Expr* f, Expr** vars, size_t n, FmVarBind* binds,
                             Expr** g_exprs, double* x, /* in/out */
                             const FmGenCon* gens, size_t ngens, double mu,
                             const FmBox* boxes, const FmOpts* opts, double* fx_out);
int fm_slsqp_activeset(const double* L, size_t nv, const double* g,
                              const double* Nrm, const double* b,
                              const int* is_eq, size_t m,
                              double* d, double* mult);
bool fm_slsqp_qp(const double* L, size_t n, const double* g,
                        const FmGenCon* gens, const double* c,
                        const double* Jac, size_t ngens,
                        const FmBox* boxes, const double* x,
                        double* d, double* lam);
bool fm_run_slsqp(Expr* f, Expr** vars, size_t n,
                         FmVarBind* binds, Expr** g_exprs,
                         double* x, /* in/out */
                         const FmGenCon* gens, size_t ngens, double mu,
                         const FmBox* boxes,
                         const FmOpts* opts,
                         double* fx_out);
/* Whether the last fm_run_slsqp stopped on its MaxIterations budget (set by
 * every run; read by a caller that ran it quietly and must still report
 * FindMinimum::cvmit for a result it keeps). */
extern bool g_fm_slsqp_hit_maxit;
/* A minimax objective Max[p_1, ..., p_m] in epigraph form (findmin_minimax.c):
 * each piece smooth, an Abs piece as its real part (FM_MM_REAL_ABS) or its
 * squared modulus Re^2 + Im^2 (FM_MM_COMPLEX_ABS) for real variables. */
enum { FM_MM_SMOOTH = 0, FM_MM_REAL_ABS = 1, FM_MM_COMPLEX_ABS = 2 };
typedef struct {
    size_t  n;        /* variables                                   */
    size_t  np;       /* pieces                                      */
    Expr**  piece;    /* owned: p_k, Re[e_k], or Re[e_k]^2 + Im[e_k]^2 */
    int*    kind;
    Expr*** grad;     /* owned: grad[k][i] = d piece_k / d vars_i    */
} FmMinimax;
/* Recognise f (evaluated) as Max of >= 2 smooth pieces in vars; false (mm
 * empty) otherwise. */
bool fm_minimax_detect(Expr* f, Expr** vars, size_t n, FmMinimax* mm);
void fm_minimax_free(FmMinimax* mm);
/* min t s.t. piece_k <= t by SQP from x (in/out, machine); *fx_out = f(x). */
bool fm_minimax_solve(const FmMinimax* mm, Expr* f, Expr** vars, size_t n,
                      FmVarBind* binds, const FmBox* boxes, const FmOpts* opts,
                      double* x, double* fx_out);
#ifdef USE_MPFR
/* Newton on the active set of the machine minimax point xm, certified (every
 * piece <= t, non-negative multipliers); x_out (n) and fx_out pre-initialised. */
bool fm_minimax_refine_mpfr(const FmMinimax* mm, Expr* f, Expr** vars, size_t n,
                            const FmBox* boxes, const FmOpts* opts,
                            const double* xm, mpfr_t* x_out, mpfr_t fx_out);
#endif
/* Every general constraint is linear in vars (its gradient is free of them). */
bool fm_gens_all_linear(const FmGenCon* gens, size_t ngens, Expr** vars, size_t n);
#ifdef USE_MPFR
/* Refine the machine solution xm of a problem with LINEAR general constraints
 * and box bounds to the working precision: its active bounds pinned, its active
 * rows eliminated exactly, the reduced unconstrained problem solved by the MPFR
 * quasi-Newton.  x_out (n entries) and fx_out pre-initialised by the caller.
 * False (outputs unspecified) when the active set does not survive. */
bool fm_linear_refine_mpfr(Expr* f, Expr** vars, size_t n, FmVarBind* binds,
                           const FmGenCon* gens, size_t ngens,
                           const FmBox* boxes, const FmOpts* opts,
                           const double* xm, mpfr_t* x_out, mpfr_t fx_out);
/* Refine the machine solution xm of a problem with general constraints
 * (linear or NONLINEAR) and box bounds to the working precision by Newton's
 * method on the KKT system of its active set: the active bounds pinned,
 * unknowns the free coordinates and one multiplier per active constraint, the
 * Lagrangian Hessian a difference Hessian of VALUES.  The active set is
 * corrected (a free coordinate leaving its box is pinned, a violated inactive
 * inequality activated, a wrong-signed multiplier released) and the solve
 * repeated.  g_exprs: the objective's symbolic gradient, or NULL.  x_out (n)
 * and fx_out pre-initialised by the caller; false (outputs unspecified) when
 * the iteration does not converge to a KKT point. */
bool fm_kkt_refine_mpfr(Expr* f, size_t n, FmVarBind* binds, Expr** g_exprs,
                        const FmGenCon* gens, size_t ngens,
                        const FmBox* boxes, const FmOpts* opts,
                        const double* xm, mpfr_t* x_out, mpfr_t fx_out);
#endif
bool fm_run_powell(Expr* f, Expr** vars, size_t n,
                          FmVarBind* binds, Expr** g_exprs,
                          double* x, /* in/out */
                          const FmGenCon* gens, size_t ngens, double mu,
                          const FmBox* boxes,
                          const FmOpts* opts,
                          double* fx_out);
void fm_nm_sort_idx(size_t* idx, const double* fsim, size_t np);
bool fm_run_neldermead(Expr* f, Expr** vars, size_t n,
                              FmVarBind* binds, Expr** g_exprs,
                              double* x, /* in/out */
                              const FmGenCon* gens, size_t ngens, double mu,
                              const FmBox* boxes,
                              const FmOpts* opts,
                              double* fx_out);
bool fm_cobyla_eval(Expr* f, const FmGenCon* gens, size_t ngens,
                           FmVarBind* binds, const FmOpts* opts,
                           const double* p, size_t n, double* fout, double* gv);
bool fm_run_cobyla(Expr* f, Expr** vars, size_t n,
                          FmVarBind* binds, Expr** g_exprs,
                          double* x, /* in/out */
                          const FmGenCon* gens, size_t ngens, double mu,
                          const FmBox* boxes,
                          const FmOpts* opts,
                          double* fx_out);
bool fm_run_cobyqa(Expr* f, Expr** vars, size_t n,
                          FmVarBind* binds, Expr** g_exprs,
                          double* x, /* in/out */
                          const FmGenCon* gens, size_t ngens, double mu,
                          const FmBox* boxes,
                          const FmOpts* opts,
                          double* fx_out);
bool fm_run_penalty(Expr* f, Expr** vars, size_t n,
                           FmVarBind* binds, FmMethod method,
                           Expr** g_exprs, Expr*** H_exprs,
                           double* x, /* in/out */
                           const FmGenCon* gens, size_t ngens,
                           const FmBox* boxes,
                           const FmOpts* opts,
                           double* fx_out);
Expr* builtin_findminimum(Expr* res);
Expr* builtin_findmaximum(Expr* res);
void nm_rng_seed(NmRng* r, uint64_t seed);
uint64_t nm_rng_next(NmRng* r);
double nm_rng_unif(NmRng* r);
double nm_rng_range(NmRng* r, double lo, double hi);
double nm_rng_normal(NmRng* r);
bool nm_is_head(const Expr* e, const char* sym);
bool nm_is_constraint_tree(const Expr* e);
Expr* nm_subst(Expr* e, Expr* const* from, Expr* const* to, size_t n);
Expr* nm_fresh_symbol(void);
void nm_heads_localize(NmHeadSave* sv, const char** names, size_t m);
void nm_heads_restore(NmHeadSave* sv, size_t m);
bool fm_bool_penalty(Expr* c, FmVarBind* binds, const double* x, size_t n,
                            const FmOpts* opts, Expr* penalty_fn, double* out);
bool nm_eval_pen(NmDriver* D, const double* xr, double* out);
void nm_eval(NmDriver* D, const double* x, double* f_out, double* pen_out);
bool nm_better(double fa, double pa, double fb, double pb);
bool nm_better_return(double fa, double pa, double fb, double pb);
void nm_project(NmDriver* D, double* x);
double nm_phi(NmDriver* D, const double* x);
void nm_detect_onehots(NmDriver* D);
void nm_free_onehots(NmDriver* D);
bool nm_expr_contains_symbol(const Expr* e, const char* sym);
void nm_local_polish(NmDriver* D, double* x, double* f_out, double* pen_out);
void nm_de(NmDriver* D, const NmConfig* nc, NmRng* rng,
                  double* xbest, double* fbest, double* penbest);
bool nm_simplex_from_points(NmDriver* D, const Expr* pts, size_t n, double* V);
void nm_neldermead(NmDriver* D, const NmConfig* nc, NmRng* rng,
                          double* xbest, double* fbest, double* penbest);
void nm_randomsearch(NmDriver* D, const NmConfig* nc, NmRng* rng,
                            double* xbest, double* fbest, double* penbest);
void nm_sa(NmDriver* D, const NmConfig* nc, NmRng* rng,
                  double* xbest, double* fbest, double* penbest);
void nm_dual_annealing(NmDriver* D, const NmConfig* nc, NmRng* rng,
                              double* xbest, double* fbest, double* penbest);
void nm_shgo(NmDriver* D, const NmConfig* nc, NmRng* rng,
                    double* xbest, double* fbest, double* penbest);
void nm_direct(NmDriver* D, const NmConfig* nc, NmRng* rng,
                      double* xbest, double* fbest, double* penbest);
void nm_basin_hopping(NmDriver* D, const NmConfig* nc, NmRng* rng,
                             double* xbest, double* fbest, double* penbest);
bool nm_apply_option(Expr* rule, FmOpts* opts, NmConfig* nc, const char* fn);
void nm_varset_free(NmVarSet* vs);
bool nm_parse_vars(Expr* var_arg, NmVarSet* vs, const char* fn);
Expr* nm_filter_int(Expr* cons, Expr** vars, size_t n, bool* is_int);
Expr* nm_build_result(double fmin, Expr** vars, const double* vals,
                             const bool* is_int, size_t n);
Expr* nm_build_infeasible(Expr** vars, size_t n);
Expr* nm_minimize_driver(Expr* res, const char* fn_name);
/* NMaximize under the head fn_name (NArgMax, NMaxValue); res borrowed. */
Expr* nm_maximize_driver(Expr* res, const char* fn_name);
/* Levenberg-Marquardt over the residual list `resid` (a List of expressions
 * in the k symbols vars) -- FindFit's LM core in residual-vector mode
 * (find_fit.c): compiled residual and symbolic Jacobian, box projection,
 * monitors.  x (k) is the start in and the result out.  bits > 0: refined by
 * Gauss-Newton at that MPFR precision.  *result receives {sum of squares,
 * {result_vars[j] -> value, ...}} (owned).  Returns 0 converged, 1
 * MaxIterations reached, 2 stalled, -1 failed (not real at the start), -2
 * (only with require_template, before any work) when the residuals are not
 * one template over data columns -- the long-sum gate of Automatic. */
int find_fit_lm_residuals(Expr* resid, Expr** vars, size_t k, double* x,
                          const FmBox* boxes, int64_t maxit, double ag, double pg,
                          Expr* evalmon, Expr* stepmon, long bits,
                          Expr** result_vars, Expr** result, bool require_template);

/* FindMinimum's driver under another head's name (findmin_driver.c). */
Expr* findmin_driver_named(Expr* res, const char* fn_name);
/* FindMaximum under the head fn_name (FindArgMax, FindMaxValue); res borrowed. */
Expr* findmax_driver_named(Expr* res, const char* fn_name);
Expr* builtin_nminimize(Expr* res);
Expr* builtin_nmaximize(Expr* res);
/* Registers FindArgMin, FindMinValue, FindArgMax, FindMaxValue, NArgMin,
 * NMinValue, NArgMax and NMaxValue (findmin_argvalue.c). */
void findmin_argvalue_init(void);

#endif /* FINDMIN_INTERNAL_H */
