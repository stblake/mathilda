/*
 * dsolve_common.h — shared substrate for the DSolve method cascade.
 *
 * A user call DSolve[eqns, funcs, vars, opts] is parsed once into a
 * DSolveProblem (dsolve_parse); every method then reads that struct, produces
 * candidate general-solution bodies, and the substrate verifies them, fits any
 * initial/boundary conditions, and assembles the Mathematica-shaped result
 * {{u -> Function[{x}, ...]}} / {{u[x] -> ...}}.
 *
 * Scope: Phase-1 ordinary differential equations.  The struct carries the
 * fields the current methods need and is deliberately extensible (systems /
 * PDEs add fields, they do not reshape it).  The small derivative matchers are
 * reimplemented here (rather than shared from the numeric NDSolve module, whose
 * copies are file-static) so the symbolic solver has no link dependency on the
 * numeric one.
 */
#ifndef MATHILDA_DSOLVE_COMMON_H
#define MATHILDA_DSOLVE_COMMON_H

#include "../expr.h"
#include <stddef.h>
#include <stdbool.h>
#include <stdint.h>

/* One initial/boundary condition, e.g. y''[0]==5. */
typedef struct {
    size_t fi;      /* index into DSolveProblem.fun_names                     */
    int    order;   /* derivative order (0 = value condition)                 */
    Expr*  point;   /* owned: where imposed (the funcapp argument, e.g. 0)    */
    Expr*  value;   /* owned: required value (e.g. 5)                         */
} DSolveCond;

typedef struct {
    /* dependent functions */
    const char** fun_names;   /* interned; length nfun (borrowed pointers)     */
    size_t       nfun;
    int*         max_order;   /* per-function highest derivative order          */

    /* independent variables */
    const char** ind_names;   /* interned; length nind                         */
    size_t       nind;
    Expr*        xmin;        /* owned or NULL (from {x, xmin, xmax})           */
    Expr*        xmax;        /* owned or NULL                                 */

    /* equations, as residuals R == 0 (R = lhs - rhs), derivatives in
     * Derivative[...] form; conditions are split out into `conds`.            */
    Expr**       eq_residuals; /* owned; length neq                            */
    size_t       neq;

    /* initial / boundary conditions */
    DSolveCond*  conds;       /* length ncond                                  */
    size_t       ncond;

    bool         is_pde;      /* nind >= 2                                     */
    bool         applied;     /* arg2 was u[x] (bare-expr result) vs u (Function) */

    /* parsed options */
    const char*  param_head;  /* GeneratedParameters head, default "C"          */
    Expr*        assumptions; /* owned or NULL                                 */
    const char*  method;      /* pinned Method name, or NULL = Automatic         */
    bool         include_singular;
} DSolveProblem;

/* Parse a DSolve/DSolve`Method call `res` into `P`.  Returns false (leaving the
 * call to stay symbolic) on a shape it does not understand.  On true the caller
 * must dsolve_problem_free(P). */
bool  dsolve_parse(Expr* res, DSolveProblem* P);
void  dsolve_problem_free(DSolveProblem* P);

/* A method's core routine: given the parsed problem, return a freshly malloc'd
 * array of *nbranch general-solution bodies (each an expression in the
 * independent-variable symbol and the generated constants C[k]) for the single
 * dependent function, or NULL to decline.  Ownership of the array and its
 * elements passes to the caller. */
typedef Expr** (*DSolveTryFn)(DSolveProblem* P, size_t* nbranch);

/* Run one method end-to-end: call `fn`, drop any branch whose back-substitution
 * is decidably non-zero, fit initial/boundary conditions, and assemble the
 * result.  Returns the {{...}} rule-list, or NULL if the method declined or no
 * branch survived verification. */
Expr* dsolve_run(DSolveProblem* P, DSolveTryFn fn);

/* ---- implicit (first-integral) solutions of a first-order ODE ----
 * The try-fn returns the left-hand side G of the general integral G == C[1]
 * (one per branch); `dsolve_run_implicit` verifies each by implicit
 * differentiation (y' == -G_x/G_y satisfies the ODE), fits the constant to an
 * initial condition when present, and assembles {{ G(x, y[x]) == C[1] }}.  Used
 * when no explicit y[x] -> body inversion exists (e.g. homogeneous log-spirals).
 * `dsolve_method_builtin_implicit` is the strict pinned-method entry. */
Expr* dsolve_run_implicit(DSolveProblem* P, DSolveTryFn fn);
/* An IVP answer's implicit branches F(x, y[x]) == c replaced by the explicit
 * LOCAL solution through the initial point, when Solve inverts the relation to a
 * body that meets every condition exactly and solves the ODE on both sides of
 * the point (issues #262, #266).  Other branches are kept.  Consumes `result`. */
Expr* dsolve_explicit_local_ivp(const DSolveProblem* P, Expr* result);
Expr* dsolve_method_builtin_implicit(Expr* res, DSolveTryFn fn);

/* First-integral LHS G with G == C[1] equivalent to `rel` (an Equal carrying the
 * default generated constant C[1]), or NULL; `rel` consumed. */
Expr* dsolve_isolate_constant(Expr* rel);
/* Append every branch of a sub-DSolve result `r` (for yname[xvar]) to *rel as a
 * first-integral LHS -- explicit {y[x] -> g} via y[x] == g, implicit {lhs == rhs}
 * as is.  All or nothing: false (nothing appended) unless every branch converts. */
bool  dsolve_result_relations(const Expr* r, const char* yname, const char* xvar,
                              Expr*** rel, size_t* nrel);
/* Per-top-level stash of first-integral LHSs, from a method's explicit pass to its
 * own later implicit pass: put adopts G[0..n); take removes and returns (or NULL). */
void   dsolve_stash_put(int tag, uint64_t h, Expr** G, size_t n);
Expr** dsolve_stash_take(int tag, uint64_t h, size_t* n);
bool   dsolve_stash_has(int tag, uint64_t h);   /* peek: is an entry waiting? */

/* ---- first integrals R(x, y[x], y'[x]) == C[1] of a SECOND-order ODE ----
 * The try-fn returns, per branch, the first-integral LHS Rf (an expression in x,
 * y[x] and y'[x]); `dsolve_run_first_integral` verifies each (d/dx(Rf) vanishes
 * modulo y'' == Phi), and assembles {{ Rf == C[1] }}.  A reduction-of-order
 * answer for a nonlinear 2nd-order ODE whose reduced first-order ODE has no
 * elementary explicit solution (the integrating-factor methods).  An IVP is
 * declined (one constant cannot fit two conditions).
 * `dsolve_method_builtin_first_integral` is the strict pinned-method entry. */
Expr* dsolve_run_first_integral(DSolveProblem* P, DSolveTryFn fn);
Expr* dsolve_method_builtin_first_integral(Expr* res, DSolveTryFn fn);

/* ---- parametric solutions of a first-order ODE ----
 * The try-fn returns, per branch, the wrapper DSolve`Param[X, Y, t] giving the
 * parametric solution { x == X(t), y == Y(t) } in the parameter symbol `t`
 * (which is the slope y').  `dsolve_run_parametric` verifies each by substituting
 * y'[x] == D[Y,t]/D[X,t], y[x] == Y, x == X into the residual, and assembles
 * {{ x -> Function[{t}, X], y -> Function[{t}, Y] }}.  Used for Lagrange /
 * d'Alembert equations whose general solution has no explicit y[x] form.  An IVP
 * (ncond > 0) is declined — parametric constant-fitting is future work, and
 * declining never silently ignores a condition.  `dsolve_method_builtin_parametric`
 * is the strict pinned-method entry. */
Expr* dsolve_run_parametric(DSolveProblem* P, DSolveTryFn fn);
/* The substrate's own check of one parametric pair {x = X(t), y = Y(t)} against the
 * original residual (exposed so a method can try another parametrisation when its
 * first candidate would be dropped). */
bool  dsolve_verify_parametric(const DSolveProblem* P, const Expr* X, const Expr* Y,
                               const char* tname);
Expr* dsolve_method_builtin_parametric(Expr* res, DSolveTryFn fn);

/* ---- systems (nfun > 1): a solution is one body per dependent function ---- */
/* A system method: given the parsed problem, produce `bodies[i]` for each
 * dependent function (in x and the generated constants), or NULL to decline. */
typedef Expr** (*DSolveSysFn)(DSolveProblem* P);

/* Assemble {{y1 -> Function[{x},b1], ..., yn -> Function[{x},bn]}} (or the
 * applied u[x] -> b form), renaming C[k] to the GeneratedParameters head.
 * `bodies` is borrowed (length nfun). */
Expr* dsolve_assemble_system(const DSolveProblem* P, Expr** bodies);

/* Fit the system's initial/boundary conditions in place: collect the constants
 * across all bodies, solve the conditions for them, and back-substitute into
 * every body.  No-op when there are no conditions.  Sets *no_solution (when
 * non-NULL) true iff Solve proves the conditions inconsistent (empty {} result),
 * i.e. an over-determined system BVP with no solution. */
void  dsolve_fit_system(const DSolveProblem* P, Expr** bodies, bool* no_solution);

/* True unless some equation, under y_j -> Function[{x}, bodies[j]] for all j,
 * back-substitutes to a decidably non-zero residual. */
bool  dsolve_verify_system(const DSolveProblem* P, Expr** bodies);

/* Run one system method end-to-end: call `fn` for the per-function bodies,
 * verify, fit conditions, assemble.  NULL if declined or verification fails. */
Expr* dsolve_run_system(DSolveProblem* P, DSolveSysFn fn);

/* Renumber the generated constants C[1..m] in `body` to C[*offset+1..*offset+m]
 * and advance *offset by m, so per-function solutions in a system do not
 * collide.  `body` is consumed; result owned.  (m <= 0 is a no-op.) */
Expr* dsolve_renumber_constants(Expr* body, int m, int* offset);

/* Extract the solution body for the interned name `fname` from a scalar DSolve
 * result {{fname -> Function[{x}, body]}}.  NULL if absent; `r` borrowed,
 * result owned. */
Expr* dsolve_extract_system_body(Expr* r, const char* fname);

/* Run one PDE method (single function of the nind independent variables): call
 * `fn` for the body (bodies[0]), verify it against the equation, and assemble
 * {{u -> Function[{v1,...,vk}, body]}} (or the applied u[...] -> body form). */
Expr* dsolve_run_pde(DSolveProblem* P, DSolveSysFn fn);

/* ---- shared PDE terms (any number n = P->nind of independent variables) ----
 * ds_pde_uapp            u[x1, ..., xn] for the problem's single unknown.
 * ds_pde_deriv           Derivative[a1, ..., an][u][x1, ..., xn] (ord borrowed).
 * ds_pde_dsym            the interned placeholder DSolve`pdeD<a1>_..._<an>.
 * ds_pde_multi_indices   every alpha with 1 <= |alpha| <= maxord, highest
 *                        order first (malloc'd count*n ints; NULL if none).
 * ds_pde_placeholders    CONSUMES R: every D^alpha u (|alpha| <= maxord) ->
 *                        ds_pde_dsym(alpha), then u[x1..xn] -> usym.
 * ds_pde_order           max |alpha| over the D^alpha u terms in e. */
Expr*       ds_pde_uapp(const DSolveProblem* P);
Expr*       ds_pde_deriv(const char* u, const int* ord, const char* const* vars, size_t n);
const char* ds_pde_dsym(const int* alpha, size_t n);
int*        ds_pde_multi_indices(size_t n, int maxord, size_t* count);
Expr*       ds_pde_placeholders(Expr* R, const DSolveProblem* P, int maxord, const char* usym);
int         ds_pde_order(const Expr* e, const DSolveProblem* P);

/* ---- PDE initial / boundary conditions ----
 * A condition fixes exactly one variable (slot `fixed`) at a value `at` free of
 * every variable, may differentiate only in that slot (ord[], `order` ==
 * ord[fixed]), and is linear in its u-term: the term equals `rhs`.
 * ds_pde_split_conditions sorts P's equations into the single PDE (*pde, an
 * index into eq_residuals) and at most maxc conditions; false when there is not
 * exactly one PDE, too many conditions, or a nonlinear condition (c[0..*nc)
 * are owned either way: release with ds_pde_conds_free).  ds_pde_conds_hold
 * checks every condition against an explicit body by ds_is_zero. */
#define DS_PDE_MAXIND 8

/* The n - 1 invariants of the vector field sum a_k d/dx_k (dsolve_pde_char_n.c):
 * the ODE system cascade or polynomial first integrals.  Count or 0; xi owned. */
int ds_char_invariants(Expr* const* a, const char* const* vars, size_t n, Expr** xi);
typedef struct {
    int   fixed;                 /* index of the fixed variable                  */
    Expr* at;                    /* its value                                    */
    int   ord[DS_PDE_MAXIND];    /* derivative multi-index (nonzero only at fixed) */
    int   order;                 /* == ord[fixed]                                */
    Expr* rhs;                   /* the data, in the free variables              */
} DSPdeCond;
/* ds_pde_find_point: the first such u-term in e (borrowed), its fixed slot and
 * orders (o[] has room for DS_PDE_MAXIND), or NULL. */
const Expr* ds_pde_find_point(const Expr* e, const DSolveProblem* P, int* fixed, int* o);
bool  ds_pde_split_conditions(const DSolveProblem* P, int* pde, DSPdeCond* c, int maxc, int* nc);
void  ds_pde_conds_free(DSPdeCond* c, int nc);
/* ds_arb_fn: the arbitrary function C[k][a1, ..., am] (args adopted; the
 * pointer array is borrowed).  The explicit-answer verifier pins every arity. */
Expr* ds_arb_fn(int k, Expr** args, size_t m);
/* ds_pde_body_solves: u -> body makes the residual R provably zero (ds_is_zero). */
bool  ds_pde_body_solves(const DSolveProblem* P, const Expr* R, const Expr* body);
bool  ds_pde_conds_hold(const DSolveProblem* P, const Expr* body, const DSPdeCond* c, int nc);
/* ds_pde_verify_explicit: the explicit body solves residual R (arbitrary
 * functions symbolic, then pinned); ds_pde_zero_judge: r is zero by proof or
 * budgeted PossibleZeroQ; ds_pde_assemble: {{u[..] -> body}} or {{u ->
 * Function[..]}} as P asks (body borrowed). */
bool  ds_pde_verify_explicit(const DSolveProblem* P, const Expr* R, const Expr* body);
bool  ds_pde_zero_judge(const Expr* r);
Expr* ds_pde_assemble(const DSolveProblem* P, Expr* body);

/* Run one first-order quasilinear PDE method whose solution is naturally
 * IMPLICIT.  `fn` returns bodies[0] carrying one of two wrapper heads (in the
 * bare u-symbol DSolve`pdeU): DSolve`PDEImplicit[phi1, phi2] for the implicit
 * relation phi1 == C[1][phi2] between two characteristic first integrals
 * (verified by the implicit-function rule u_vi = -Psi_vi/Psi_u), or
 * DSolve`PDEExplicit[body] for a semilinear u == body(v1,v2) solution (routed to
 * the ordinary explicit PDE verify/assemble).  Assembles
 * {{ phi1(...,u[v1,v2]) == C[1][phi2(...)] }} or {{u -> Function[...]}}.
 * `dsolve_method_builtin_pde_implicit` is the strict pinned-method entry. */
Expr* dsolve_run_pde_implicit(DSolveProblem* P, DSolveSysFn fn);
Expr* dsolve_method_builtin_pde_implicit(Expr* res, DSolveSysFn fn);

/* Shared REPL entry for a `DSolve`Method[...]` builtin: parse `res`, run `fn`
 * once (strict, no cascade), free the problem.  Returns the result or NULL. */
Expr* dsolve_method_builtin(Expr* res, DSolveTryFn fn);

/* Pinned REPL entries for the system (`nfun>1`) and PDE method builtins: parse `res`,
 * run the single system/PDE solver `fn` (strict, no cascade), free the problem.  The
 * system entry declines a PDE input; the PDE entry declines a non-PDE input. */
Expr* dsolve_method_builtin_system(Expr* res, DSolveSysFn fn);
Expr* dsolve_method_builtin_pde(Expr* res, DSolveSysFn fn);

/* Extract every solution body from an applied-form DSolve result
 * {{f[x] -> b1}, {f[x] -> b2}, ...}: the RHS of each order-0 rule f[x] -> body
 * across all branches (the form produced by recursing DSolve[..., f[x], x]).
 * `fname` interned; `r` borrowed.  Returns a malloc'd array of *n owned bodies,
 * or NULL if none.  Used by Factorable / NthAlgebraic to union sub-solutions. */
Expr** dsolve_extract_applied_bodies(Expr* r, const char* fname, size_t* n);

/* For a single ODE, return F such that (the order-n derivative) == F, where F
 * is an expression in the independent-variable symbol and the dependent
 * funcapps of order < n.  NULL if the equation is not (uniquely) solvable for
 * the top derivative (e.g. it enters nonlinearly).  Caller owns the result. */
Expr* dsolve_solve_top_derivative(DSolveProblem* P, int n);

/* The unique solution of a first-order scalar IVP y' == F(x, y), y(x0) == y0 when
 * that solution is the tangent line y0 + F(x0, y0) (x - x0): the line is PROVED to
 * satisfy the ODE and F_y(x0, y0) is finite (Picard-Lindelof).  NULL otherwise, or
 * for any other problem shape.  Owned (dsolve_tangentline.c). */
Expr* dsolve_tangent_line_solution(DSolveProblem* P);

/* The single first-order ODE's residual with y[x] -> the plain symbol `Yname`
 * and y'[x] -> the plain symbol `Pname` (both interned).  Lets methods that need
 * the form NOT solved for y' (Exact, Clairaut) work algebraically.  Owned. */
Expr* dsolve_algebraic_residual(DSolveProblem* P, const char* Yname, const char* Pname);

/* Solve the linear first-order ODE  v' + Pcoef(x) v == Qcoef(x)  by the
 * integrating factor mu = Exp[Integrate[Pcoef, x]], returning the general body
 * (Integrate[mu Qcoef, x] + C[1]) / mu, or NULL if an integral is not
 * elementary.  Pcoef and Qcoef are consumed. */
Expr* dsolve_linear_factor_solve(Expr* Pcoef, Expr* Qcoef, const char* xvar);

/* As above, but for a GENERAL solution (no point conditions): a non-elementary
 * Integrate[Pcoef, x] yields the inert form E^-I1 (C[1] + Inactive[Integrate][E^I1
 * Qcoef, x]) with I1 = Inactive[Integrate][Pcoef, x] instead of NULL.  Elementary
 * cases are byte-identical to dsolve_linear_factor_solve.  Args consumed. */
Expr* dsolve_linear_factor_solve_inert(Expr* Pcoef, Expr* Qcoef, const char* xvar);
/* Integrate[f, x] bounded to `secs` seconds and muted; on timeout / refusal the
 * quadrature is Inactive[Integrate][f, x].  f consumed. */
Expr* ds_integrate_or_inert(Expr* f, const char* xvar, int secs);
/* ds_inert_definite: Inactive[Integrate][g(K[1]), {K[1], 1, upper}] (g and upper
 * consumed); the definite inert antiderivative of g in var, safe under later
 * substitution of var or of variables g depends on.
 * ds_quadrature: an antiderivative of g in var (g consumed) -- Integrate's
 * closed form within `secs` CPU seconds, else ds_inert_definite(g, var, var). */
Expr* ds_inert_definite(Expr* g, const char* var, Expr* upper);
Expr* ds_quadrature(Expr* g, const char* var, int secs);
/* Nesting counter of the inert solver's bounded elementary attempt (see
 * dsolve_common.c); exposed only for tc_register_unwind_counter. */
extern int g_linfac_inert_active;

/* Causal (definite-convolution) variant for a distributional / impulse forcing:
 * y = mu^-1 (C[1] + Integrate[mu(s) Qcoef(s), {s, 0, x}]).  The definite integral
 * sifts a DiracDelta Qcoef to a HeavisideTheta where the indefinite form above
 * stays inert and corrupts the IC fit.  Pcoef and Qcoef are consumed. */
Expr* dsolve_linear_factor_solve_causal(Expr* Pcoef, Expr* Qcoef, const char* xvar);

/* Extract the RHS values of the single-variable solutions in a Solve result
 * List[List[Rule[var, val]], ...] whose rule LHS is the symbol `varname`.
 * Returns a malloc'd array of *n owned values, or NULL if none.  Borrows solres. */
Expr** dsolve_extract_solutions(Expr* solres, const char* varname, size_t* n);

/* Distinct roots of a polynomial with per-root multiplicity + Im part, used to
 * build the fundamental set of a linear ODE (constant- or Euler-coefficient).
 * `roots`/`im` are owned arrays of length `ndist`; `total` is the sum of the
 * multiplicities (== degree when the polynomial fully factors). */
typedef struct {
    Expr** roots;   /* distinct roots (owned)                    */
    int*   mult;    /* multiplicity of each                       */
    Expr** im;      /* Im[root] (owned)                          */
    bool*  isreal;  /* Im[root] == 0                             */
    size_t ndist;
    int    total;   /* sum of mult                               */
} DSolveRoots;

/* Solve poly == 0 for `var`, dedupe, and fill multiplicities (derivative test)
 * + Im parts.  Returns false (leaving *out zeroed) if no roots are found. */
int   dsolve_root_multiplicity(const Expr* poly, const char* var, const Expr* root, int cap);
bool  dsolve_has_inexact(const Expr* e);
bool  dsolve_analyze_roots(const Expr* poly, const char* var, int degree, DSolveRoots* out);
void  dsolve_roots_free(DSolveRoots* r);

/* Build the fundamental set of a constant-coefficient linear ODE from the
 * characteristic polynomial `charpoly` (in the symbol `lam`, degree `n`): each
 * real root of multiplicity m gives x^j E^(r x) (j=0..m-1); a complex-conjugate
 * pair a±bi gives the real forms x^j E^(a x) Cos[b x], x^j E^(a x) Sin[b x].
 * Returns a malloc'd array of *count owned basis functions in `xvar`, or NULL if
 * the roots do not account for degree n.  Shared by LinearConstantCoefficients
 * and UndeterminedCoefficients. */
Expr** dsolve_homog_basis(const Expr* charpoly, const char* lam, const char* xvar,
                          int n, size_t* count);

/* For a single ODE linear in y and its derivatives, extract the coefficient
 * c_k(x) of y^(k)[x] (k = 0..order) and the forcing g(x), so the equation reads
 * Σ c_k y^(k) == g.  Returns false when the equation is not linear.  On true,
 * *coeffs is a malloc'd array of order+1 owned Exprs, *forcing is owned, and
 * *order is the highest derivative order. */
bool  dsolve_linear_coeffs(DSolveProblem* P, Expr*** coeffs, Expr** forcing, int* order);

/* Normalize a coefficient vector for the const-coeff / Euler detectors: clear
 * denominators to polynomial coefficients, then divide by their polynomial GCD.
 * c[] (length order+1) and *forcing updated in place. */
void  dsolve_linear_normalize(Expr** c, Expr** forcing, int order, const char* xvar);

/* ---- second-order linear normal form (shared by SpecialFunctionForm,
 *      Kovacic, and Frobenius/PowerSeries) ---- */

/* For a homogeneous second-order linear ODE, extract the normalized
 * coefficients P(x) of y' and Q(x) of y, so the equation reads
 * y'' + P y' + Q y == 0.  Returns false unless nfun==1, neq==1, the highest
 * order is 2, the equation is linear, and the forcing is zero.  On true, *Pc
 * and *Qc are owned (Simplify-reduced). */
bool  dsolve_second_order_PQ(DSolveProblem* P, Expr** Pc, Expr** Qc);
/* As above but also accepts an inhomogeneous 2nd-order linear ODE (returns P, Q
 * of the homogeneous part; the caller handles the forcing). */
bool  dsolve_second_order_PQ_forced(DSolveProblem* P, Expr** Pc, Expr** Qc);

/* The Liouville normal-form potential of y'' + P y' + Q y == 0.  Substituting
 * y = z * Exp[-Integrate[P/2, x]] kills the first-derivative term, leaving the
 * reduced equation z'' == r z with r = P^2/4 + P'/2 - Q.  Returns r (owned,
 * Simplify-reduced).  When `recovery_out` is non-NULL it receives the recovery
 * factor Exp[-Integrate[P/2, x]] (owned) — or NULL if that integral is not
 * elementary (r is still returned).  `Pc`, `Qc` borrowed. */
Expr* dsolve_normal_form(const Expr* Pc, const Expr* Qc, const char* xvar,
                         Expr** recovery_out);

/* Particular solution of a linear ODE by variation of parameters over the
 * fundamental set `basis` (length n), forcing `g`, leading coefficient
 * `leadcoef` (the coefficient of y^(n); constant or x-dependent).  Returns the
 * particular solution, or NULL only when the Wronskian is a structural zero.
 * A per-term Wronskian integral that does not close is KEPT as an unevaluated
 * `Integrate[...]`, so callers that need a fully closed form must test for it
 * (`ds_has_active_integrate`).  `basis`, `g`, `leadcoef` are borrowed. */
Expr* dsolve_variation_of_parameters(Expr** basis, size_t n, const Expr* g,
                                     const Expr* leadcoef, const char* xvar);

/* VP_ELEMENTARY is the historical behaviour above, byte for byte.
 * VP_ALLOW_INERT additionally (a) SKIPS the integration attempt outright when the
 * antiderivative provably will not be found — a special function in the integrand's
 * DENOMINATOR, which is what the Wronskian of a Bessel/hypergeometric fundamental
 * set puts there — and (b) returns each such term as the INERT `Inactive[Integrate]`
 * rather than a raw unevaluated `Integrate`.  Both matter: the failing `Integrate`
 * attempt on a Bessel Wronskian quotient costs tens of seconds (measured 47.8 s for
 * 9 x^2 y'' + (3x+2) y == x^4+x^2), and a raw unevaluated `Integrate` re-enters the
 * integration cascade on every later re-evaluation of the body (~1.7 s per pass).
 * `*inert_out`, when non-NULL, reports whether any term came back inert. */
typedef enum { VP_ELEMENTARY = 0, VP_ALLOW_INERT = 1 } DSolveVPMode;
Expr* dsolve_variation_of_parameters_mode(Expr** basis, size_t n, const Expr* g,
                                          const Expr* leadcoef, const char* xvar,
                                          DSolveVPMode mode, bool* inert_out);

/* Optional per-term CPU-time budget (seconds) for the Wronskian integrals of
 * either variation-of-parameters entry point.  0 — the default — is unbounded and
 * byte-identical to the historical behaviour.  A caller that needs an ELEMENTARY
 * closure sets it around its call and restores 0 after: the structural
 * `vp_integral_hopeless` screen only catches a SPECIAL FUNCTION in the
 * denominator, and an integrand can be elementary-looking yet still not close —
 * `DSolve`Kovacic`'s own Exp[c ArcTanh[radical]] fundamental set for
 * (x^3+2x^2)y''-x y'+(1-x)y == x^2(x+1)^2 cost a measured 222 s to fail, which
 * blows every solve budget while the answer was going to be declined anyway.
 *
 * A term whose bounded attempt times out does NOT come back as a raw unevaluated
 * `Integrate[...]`: that re-enters the integration cascade on every later
 * re-evaluation of the body, which is the same unbounded search again (3 s of budget
 * became 375 s over the re-evaluations).  In VP_ALLOW_INERT it becomes the mode's own
 * re-evaluation-proof `Inactive[Integrate]`; in VP_ELEMENTARY the whole particular is
 * abandoned (NULL), since that caller requires a closed form and there is nothing
 * useful to hand it. */
void dsolve_vp_set_integral_budget(int secs);

/* Rewrite every indefinite `Integrate[f, v]` (v a symbol) to `Inactive[Integrate][f, v]`.
 * `e` consumed, result owned.  Definite (3-arg) integrals are left alone. */
Expr* ds_inactivate_integrate(Expr* e);

/* `ds_has_head(e, SYM_Integrate)` is a NAME-occurrence test, so it is true for
 * `Inactive[Integrate][...]` as well.  These two distinguish the forms. */
bool ds_has_active_integrate(const Expr* e);

/* Collapse c Cos[u]^2 + c Sin[u]^2 -> c and c Cosh[u] +- c Sinh[u] -> c E^(+-u)
 * wherever a Plus carries such a pair (exact identities).  Consumes `e`. */
Expr* ds_collapse_identities(Expr* e);

/* mu = Exp[Integrate[r, x]] in an integrable form: E^(a + q Log[w]) -> E^a w^q
 * (an identity), then PowerExpand (a locally constant change, so still an
 * integrating factor).  Consumes mu. */
Expr* ds_integrating_factor_form(Expr* mu);

bool ds_has_inactive_integrate(const Expr* e);

/* Correctness gate for a branch whose particular carries `Inactive[Integrate]`.
 *
 * Such a branch is accepted UNCONDITIONALLY by every other verifier in the
 * substrate: `ds_residual_numeric_zero` and `ds_branch_num_ok` both bail to KEEP on
 * an `Integrate` head, and `zero_test`/`PossibleZeroQ` answers True for any residual
 * containing an inert integral.  So this is the only barrier between an inert answer
 * and a corpus PASS, and it must be sound on its own.
 *
 * It works by exploiting the fact that the VoP particular is LINEAR in its inert
 * integrals: writing Z_i for the i-th of them, the residual is
 * c_0(x) + Sum_i c_i(x) Z_i, where c_0 must cancel the forcing (by the fundamental
 * theorem of calculus) and each c_i == L[basis_i] must vanish (because the basis
 * solves the homogeneous equation).  Substituting a distinct symbol for each Z_i and
 * splitting with `Coefficient` checks those independently — on small expressions
 * rather than the whole residual, and without relying on a generic draw.
 *
 * Each piece is tested at EXACT-RATIONAL sample points, relative to the sum of the
 * magnitudes of its own terms.  Both choices are load-bearing: a Bessel residual at
 * machine reals reads 1e-7 through sheer cancellation of 1e4-magnitude terms, where
 * the same residual at exact rationals reads 1e-28. */
bool ds_inert_vop_verified(const DSolveProblem* P, const Expr* body);

/* Positive numeric certificate for a CLOSED body: the residual vanishes relative
 * to its own terms at exact-rational sample points (parameters and C[k]
 * instantiated).  False when it cannot numericize. */
bool ds_residual_rel_verified(const DSolveProblem* P, const Expr* body);

/* ---- shared building blocks used by the methods ---- */

/* head[a] / head[a, b] — head is an interned symbol pointer; args consumed. */
Expr* ds_call1(const char* head, Expr* a);
Expr* ds_call2(const char* head, Expr* a, Expr* b);
/* True iff e is a rational function of xvar (polynomial numerator & denominator
 * after Together); gates the polynomial coefficient normaliser. */
bool ds_is_rational_in(const Expr* e, const char* xvar);

/* D[e, v] / Integrate[e, v] / Solve[eq, v] from C; args consumed, result owned.
 * ds_integrate (and ds_integrate_or_inert) hand the integrator every generated
 * constant C[k] as a symbol (ds_sym_consts), restored in the answer: the
 * integrator reads a symbol, not the application C[k], as a symbolic parameter, and
 * its tower stages decline a radicand in C[k] that they close in a symbol. */
Expr* ds_d(Expr* e, Expr* v);
Expr* ds_integrate(Expr* e, Expr* v);
Expr* ds_solve(Expr* eq, Expr* v);
/* ds_solve as an internal probe: the Solve that fits the generated constants to
 * the conditions (Solve[ArcCos[C[1] Sqrt[2]] == Pi/4, C[1]]) is DSolve's own
 * bookkeeping, so its advisories -- Solve::ifun on that inversion, ::nongen on
 * a parametric one -- are neither printed nor seen by an enclosing Check[]; the
 * user's DSolve reports its own outcome (a missing branch, an unfitted
 * constant) itself.  Args consumed, result owned. */
Expr* ds_solve_quiet(Expr* eq, Expr* v);

/* ReplaceAll[body, from -> to], evaluated; body/from/to consumed. */
Expr* ds_subst(Expr* body, Expr* from, Expr* to);

/* Build the literal y[x] (order 0) or Derivative[m][y][x] (m>=1). */
Expr* ds_make_funcapp(const char* fname, int order, const char* xvar);

/* The generated constant C[k]. */
Expr* ds_const(int k);

/* forward: every C[k] (k an integer) -> the symbol DSolve`symK<k>; !forward: back.
 * Evaluated; `e` consumed (returned unchanged when there is nothing to rename). */
Expr* ds_sym_consts(Expr* e, bool forward);

/* Rewrite every generated constant C[k] in `e` to head[k] (the GeneratedParameters
 * head).  `e` borrowed, result owned (a no-op deep copy when head == "C"). */
Expr* ds_rename_param(const Expr* e, const char* head);
/* Answer tidy: fresh tree with every symbolic Power exponent Expand-ed
 * (x^(2 (1/2 + a/2)) -> x^(1 + a)), so integer exponent shifts merge with
 * neighbouring powers of the same base once the caller Expands.  Exact: only the
 * exponent's own form changes, never the base or the branch. */
Expr* ds_expand_power_exponents(const Expr* e);
/* Fresh, evaluated copy of e with every Sqrt[R] rewritten to pull R's square
 * factors outside: Sqrt[s^2 r] -> s Sqrt[r] (FactorSquareFreeList).  s Sqrt[r] ==
 * +-Sqrt[s^2 r] pointwise, NOT identically, so a caller must re-verify the
 * rewritten expression against the equation it is meant to satisfy (NthAlgebraic
 * re-checks its quadratic's roots; LowerDerivativeReduction its reduced ODE). */
Expr* ds_sqrt_extract_squares(const Expr* e);
/* Together form of an inert integral's integrand when strictly smaller (an
 * identity rewrite for answer readability).  f consumed. */
Expr* ds_tidy_integrand(Expr* f);

/* True iff the interned symbol `name` occurs anywhere in `e` (head or arg). */
bool  ds_contains(const Expr* e, const char* name);

/* True iff `e` does not depend on the variable `var` — tested robustly as
 * D[e, var] == 0, so it holds even when `e` is unsimplified (e.g. a rational
 * form that only cancels the variable after Together).  `var` is a symbol name. */
bool  ds_free_of(const Expr* e, const char* var);

/* Simplify[e]; `e` consumed, result owned.  Used to reduce a value that is known
 * to be constant (e.g. a recovered exponent) to its closed form. */
Expr* ds_simplify(Expr* e);

/* Materialize a packed NDArray list to a plain List (recursively over its
 * direct elements); consumes e, returns owned.  No-op on a plain expression. */
Expr* ds_delist(Expr* e);

/* Zero recognition: strict (proved zero) / proved-nonzero, via zero_test. */
bool  ds_is_zero(const Expr* e);      /* ZERO_TEST_TRUE                        */
bool  ds_is_zero_real_params(const Expr* e);  /* ds_is_zero, free symbols real */
bool  ds_is_nonzero(const Expr* e);   /* ZERO_TEST_FALSE                       */
/* STRUCTURAL zero (Expand[e] === 0): gate constructions on a possibly-DECAYING
 * expression with this, never ds_is_zero -- zero_test false-positives on decay. */
bool  ds_is_structural_zero(const Expr* e);

/* True iff `e` still contains the head `Integrate` / `Solve` (i.e. a call the
 * subsolver could not carry out) — used by methods that require a closed form. */
bool  ds_has_head(const Expr* e, const char* head);

/* True iff `e` carries an arbitrary/undefined function of the variable (a head
 * with no builtin and no DownValues, e.g. the forcing f in y''=f(x)) or an inert
 * Derivative.  Such a residual/forcing does not numericize, so a numeric verify
 * must skip it and leave the (VoP integral / series) branch to the symbolic
 * keep-on-undecidable policy. */
bool  ds_has_undefined_function(const Expr* e);

/* Numeric REJECT filter over a candidate solution BODY: returns false only when the
 * body's residual against the original ODE(s) is CONFIDENTLY, robustly NONZERO — a
 * wrong inversion branch, a spurious +/- sign, a wrong fitted-constant root, or a
 * complex principal-root value.  Matches the corpus prelude's own numeric verdict
 * (which flags a complex-large |residual| as BAD via Abs), catching the wrong branches
 * that dsolve_verify_body's keep-on-undecidable (Solve) policy lets through.  Returns
 * true (KEEP) whenever it cannot be confident — residual ~0, non-numericizable,
 * distributional, or MIXED (some samples ~0: a partial-domain-valid branch) — so a
 * correct branch is NEVER dropped.  Mirror of the internal numeric KEEP short-circuit
 * in the reject direction. */
bool  ds_branch_num_ok(const DSolveProblem* P, const Expr* body);

/* True iff `e` contains a Power with a NON-integer exponent (a radical: Rational,
 * Real, or symbolic exponent) — the cheap structural pre-check that gates the numeric
 * branch filters: only a fractional-power solution can hide a spurious principal-root /
 * pole-crossing branch, so a purely rational/exp/trig/log body skips the numeric probe. */
bool  ds_has_radical_power(const Expr* e);

/* Verify an implicit relation G(x, y[x]) == C of a SECOND-order scalar ODE (the
 * shared implicit verify only substitutes y' and is vacuous at order two): along a
 * level curve y' = -G_x/G_y, y'' its total derivative; the residual must vanish at
 * every (x, y).  Sampled numerically (constants and parameters drawn, two draws),
 * or decided symbolically when an inert quadrature or arbitrary function makes it
 * unsamplable.  Defined in dsolve_scaling2.c. */
bool  dsolve_verify_implicit2(const DSolveProblem* P, const Expr* G);
/* Is the residual R(xv, Yv) identically zero, where R carries inert integrals,
 * arbitrary functions or C[k] that cannot be sampled as they stand?  Each such atom
 * is abstracted to a fresh symbol and the result sampled at moderate values (three
 * draws; never the symbolic zero test, which reads a decaying E^(-a) (...) as 0).
 * xv and Yv may coincide.  `R` consumed.  Defined in dsolve_scaling2.c. */
bool  dsolve_abstract_zero(Expr* R, const char* xv, const char* Yv);

/* Reduction of order from a known solution y1 (borrowed) of the homogeneous part of
 * a 2nd-order linear ODE (dsolve_knownsol.c); quadratures held inert when they do not
 * close; self-verified.  Returns the general solution body (owned) or NULL. */
Expr* dsolve_knownsol_reduce(DSolveProblem* P, const Expr* y1);

/* Numeric gate for a 2nd-order linear candidate (C[1], C[2] allowed) of
 * y'' + Pc y' + Qc y == 0: the residual relative to its terms at five complex
 * points (off every real branch cut), 20 digits, parameters instantiated
 * (dsolve_specialform.c).  All borrowed. */
bool dsolve_num_ok_complex(const Expr* cand, const Expr* Pc, const Expr* Qc, const char* xv);

#endif /* MATHILDA_DSOLVE_COMMON_H */
