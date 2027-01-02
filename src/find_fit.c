/* find_fit.c — FindFit.
 *
 *   FindFit[data, expr, pars, vars]
 *   FindFit[data, {expr, cons}, pars, vars]
 *   FindFit[data, exprspec, pars, vars, "prop" | {"prop1", ...}]
 *
 * finds numerical values of the parameters `pars` that make `expr` (a function
 * of the variables `vars`) a best fit to `data`, and returns {p1 -> v1, ...}.
 *
 * Data is {f1, f2, ...} (coordinate 1, 2, ...) or {{x1, y1, ..., f1}, ...}, as
 * a List, a packed List or a visible NDArray.  A parameter is p (start 1),
 * {p, p0}, {p, p0, p1} or {p, p0, lo, hi} (start p0, kept inside [lo, hi]);
 * indexed parameters a[1] are allowed.
 *
 * Solution strategy (the first arm that applies)
 * ----------------------------------------------
 *  1. LINEAR.  When every D[expr, p_j] is free of the parameters, the model is
 *     a + sum p_j f_j(x) and the fit is Fit's problem: the design matrix
 *     f_j(x_i) is built column-wise by fit_design_buffer and solved by
 *     fit_solve_design, which handles every norm and regularization Fit does.
 *     The answer is the global optimum and does not depend on start values.
 *  2. LEVENBERG-MARQUARDT.  A 2-norm fit with no constraint other than a
 *     parameter box and with at most quadratic regularization (Tikhonov /
 *     Variation / Curvature, appended to the residual as rows sqrt(l) G p)
 *     is solved by a scaled LM (Nielsen damping, Marquardt column scaling,
 *     a thin QR of the Jacobian per iteration and a small k x k damped solve
 *     per trial step), projected onto the box.
 *  3. GENERAL.  Any other norm, a LASSO / TotalVariation / function
 *     regularizer, constraints, an explicit FindMinimum method, or
 *     Method -> NMinimize is handed to FindMinimum / NMinimize.  They see an
 *     OPAQUE objective Internal`FindFitObjective[id, p1, ...] evaluated here
 *     on the residual buffer (never a per-point symbolic sum, whose symbolic
 *     gradient grows with the data), and an exact gradient
 *     Internal`FindFitGradient[id, j, p1, ...] (J^T times the derivative of the
 *     norm, plus the symbolic gradient of the regularization).
 *
 * The residual and the Jacobian are evaluated in the cheapest tier that works:
 * a program compiled with the variables as rank-1 machine arrays (one call per
 * model or Jacobian column per iteration), then a scalar program run over the
 * points, then the interpreter with the variables bound to packed columns,
 * then the interpreter point by point.  D[expr, p_j] gives the Jacobian, or
 * the Gradient option, or central differences (Gradient -> "FiniteDifference",
 * or when D does not reduce to numbers).
 *
 * WorkingPrecision above machine precision first solves at machine precision
 * and then refines: Gauss-Newton steps solved by LeastSquares at the working
 * precision for arms 1-2, FindMinimum at the working precision on the explicit
 * objective for arm 3.
 *
 * Memory: the builtin follows the evaluator's ownership contract (it never
 * frees `res`); everything an FfProblem owns is released by ff_problem_free on
 * every path.
 */

#include "find_fit.h"
#include "fit.h"
#include "fit_convex.h"
#include "expr.h"
#include "eval.h"
#include "core.h"    /* tc_register_unwind_counter */
#include "symtab.h"
#include "sym_names.h"
#include "attr.h"
#include "match.h"
#include "numeric.h"
#include "common.h"
#include "ndarray.h"
#include "pack.h"
#include "message.h"
#include "print.h"
#include "arithmetic.h"
#include "compile/compile.h"
#include "numerical_calculus/findmin_internal.h"

#include <float.h>
#include <math.h>
#include <stdarg.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define FF "FindFit"
/* MaxIterations -> Automatic: LM iterations (Jacobians).  500, as FindMinimum:
 * a curved valley -- a (1 + b x + c x^2) at y ~ 1e4..1e6 from the start
 * (1, 1, 1), where a must travel to 1e4..1e6 with a b and a c fixed -- takes
 * 159..285 iterations (scipy's lm fails at 1e6); an easy fit stops in ~10. */
#define FF_DEFAULT_MAXIT 500

/* ================================================================== *
 *  Small helpers                                                      *
 * ================================================================== */

/* Park a Throw / Abort[] raised by the user's code (the model, a monitor, a
 * norm function or regularizer) so it unwinds the FindFit call: it is user
 * code run on purpose, so it is parked even under an internal-probe mute
 * (eval_park_unwind does nothing while arithmetic warnings are muted, and
 * FindMinimum evaluates FindFit's objective under one: a Throw from
 * NormFunction -> (Throw[v] &) was swallowed and FindFit stayed unevaluated). */
static void ff_park_user_unwind(const Expr* r) {
    int saved = g_arith_warnings_muted;
    g_arith_warnings_muted = 0;
    eval_park_unwind(r);
    g_arith_warnings_muted = saved;
}

/* FindFit's messages: none once a Throw / Abort from the user's code is
 * unwinding the call (a cvmit or nrnum after it is noise, and the call's
 * value is the thrown one). */
static void ff_msg(const char* tag, const char* fmt, ...) {
    if (eval_unwind_pending()) return;
    va_list ap;
    va_start(ap, fmt);
    mth_message_v(0, FF, tag, fmt, ap);
    va_end(ap);
}

static bool ff_is_list(const Expr* e) { return head_is(e, SYM_List); }
static size_t ff_len(const Expr* e) {
    return (e && e->type == EXPR_FUNCTION) ? e->data.function.arg_count : 0;
}
static Expr* ff_at(const Expr* e, size_t i) { return e->data.function.args[i]; }

static Expr* ff_list_take(Expr** elems, size_t n) {
    return expr_new_function(expr_new_symbol(SYM_List), elems, n);
}
static Expr* ff_fn1(const char* h, Expr* a) {
    return expr_new_function(expr_new_symbol(h), (Expr*[]){ a }, 1);
}
static Expr* ff_fn2(const char* h, Expr* a, Expr* b) {
    return expr_new_function(expr_new_symbol(h), (Expr*[]){ a, b }, 2);
}
#ifdef USE_MPFR   /* used only by the MPFR refinement */
static Expr* ff_reals_list(const double* x, size_t n) {
    Expr** el = malloc(sizeof(Expr*) * (n ? n : 1));
    for (size_t i = 0; i < n; i++) el[i] = expr_new_real(x[i]);
    Expr* l = ff_list_take(el, n);
    free(el);
    return l;
}
#endif

/* A start value for the delegated solver: an MPFR number at working precision
 * wp (bits) when wp > 0, else the machine real.  A USE_MPFR=0 build has no
 * MPFR numbers, so it always starts from the machine real. */
static Expr* ff_start_value(double v, long wp) {
#ifdef USE_MPFR
    if (wp > 0) return expr_new_mpfr_from_d(v, wp);
#else
    (void)wp;
#endif
    return expr_new_real(v);
}
static bool ff_is_rule(const Expr* e) {
    return e && e->type == EXPR_FUNCTION && e->data.function.arg_count == 2 &&
           (head_is(e, SYM_Rule) || head_is(e, SYM_RuleDelayed)) &&
           e->data.function.args[0]->type == EXPR_SYMBOL;
}
static bool ff_contains_head(const Expr* e, const char* h) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    if (e->data.function.head->type == EXPR_SYMBOL &&
        e->data.function.head->data.symbol.name == h) return true;
    if (ff_contains_head(e->data.function.head, h)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (ff_contains_head(e->data.function.args[i], h)) return true;
    return false;
}
static bool ff_contains_sym(const Expr* e, const char* name) {
    if (!e) return false;
    if (e->type == EXPR_SYMBOL) return e->data.symbol.name == name;
    if (e->type != EXPR_FUNCTION) return false;
    if (ff_contains_sym(e->data.function.head, name)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (ff_contains_sym(e->data.function.args[i], name)) return true;
    return false;
}

/* +1 for Infinity, -1 for -Infinity, 0 otherwise. */
static int ff_inf_sign(const Expr* e) {
    if (!e) return 0;
    if (e->type == EXPR_SYMBOL && e->data.symbol.name == SYM_Infinity) return 1;
    if (head_is(e, SYM_DirectedInfinity) && e->data.function.arg_count == 1) {
        const Expr* a = e->data.function.args[0];
        if (a->type == EXPR_INTEGER) return a->data.integer > 0 ? 1 : (a->data.integer < 0 ? -1 : 0);
    }
    if (head_is(e, SYM_Times) && e->data.function.arg_count == 2) {   /* -Infinity unevaluated */
        const Expr* a = e->data.function.args[0];
        const Expr* b = e->data.function.args[1];
        if (a->type == EXPR_INTEGER && a->data.integer == -1 && ff_inf_sign(b) == 1) return -1;
    }
    return 0;
}

/* Wrap a double column as a float64 rank-1 NDArray (copying). */
static Expr* ff_col_nd(const double* x, size_t n) {
    double* buf = malloc(sizeof(double) * (n ? n : 1));
    memcpy(buf, x, sizeof(double) * n);
    int64_t dims[1] = { (int64_t)n };
    return expr_new_ndarray_raw(1, dims, buf, NDT_FLOAT64);
}

/* The same column as a packed List: what the user's own code (a norm
 * function, a penalty) is given -- a visible NDArray[...] is not a List. */
static Expr* ff_col_packed(const double* x, size_t n) {
    Expr* v = ff_col_nd(x, n);
    v->data.ndarray.present_as = NDA_HEAD_LIST;
    return v;
}

/* Read an evaluated value that should be n reals (an NDArray, a List, or a
 * scalar to broadcast) into out[].  False on anything else. */
static bool ff_read_vector(const Expr* v, size_t n, double* out) {
    if (is_ndarray(v)) {
        const NDArrayData* nd = &v->data.ndarray;
        if (nd->rank != 1 || (size_t)nd->dims[0] != n || ndt_is_complex(nd->dtype)) return false;
        if (nd->dtype == NDT_FLOAT64) memcpy(out, nd->data, sizeof(double) * n);
        else for (size_t i = 0; i < n; i++) { double im; ndt_get(nd->data, i, nd->dtype, &out[i], &im); }
        for (size_t i = 0; i < n; i++) if (!isfinite(out[i])) return false;
        return true;
    }
    if (ff_is_list(v)) {
        if (ff_len(v) != n) return false;
        for (size_t i = 0; i < n; i++) {
            const Expr* el = ff_at(v, i);
            if (el->type == EXPR_REAL) out[i] = el->data.real;
            else if (!fit_value_to_double(el, &out[i])) return false;
            if (!isfinite(out[i])) return false;
        }
        return true;
    }
    double s;
    if (v->type == EXPR_REAL) s = v->data.real;
    else if (!fit_value_to_double(v, &s)) return false;
    if (!isfinite(s)) return false;
    for (size_t i = 0; i < n; i++) out[i] = s;
    return true;
}

/* ================================================================== *
 *  The problem                                                        *
 * ================================================================== */

typedef enum { FF_M_AUTO, FF_M_LM, FF_M_NMIN, FF_M_FINDMIN } FfMethod;

typedef enum { FF_PROP_RULES, FF_PROP_BESTFIT, FF_PROP_FUNCTION, FF_PROP_COORDS,
               FF_PROP_RESPONSE, FF_PROP_PREDICTED, FF_PROP_RESIDUALS } FfProp;

typedef struct {
    int64_t id;                 /* key of the opaque objective / gradient      */
    /* data */
    size_t  n, d, k;            /* points, coordinates, parameters             */
    double* X;                  /* column-major: coordinate c of point i at X[c*n+i] */
    double* y;                  /* response                                    */
    Expr**  xcol;               /* d float64 NDArray columns of X              */
    const Expr* data;           /* borrowed: the user's data                   */
    /* symbols */
    Expr**  psym;               /* effective (symbol) parameters               */
    Expr**  porig;              /* the parameters as the user wrote them       */
    bool*   pfresh;             /* psym[j] synthesized for an indexed a[j]     */
    Expr**  vsym;               /* variables (internal symbols for t[1])       */
    Expr**  vorig;              /* the variables as the user wrote them        */
    bool    vindexed;           /* some variable is indexed (t[1]): vsym != vorig */
    const char** names;         /* k + d compile argument names                */
    /* model */
    Expr*   model;              /* over psym / vsym                            */
    Expr*   model_user;         /* the evaluated user expression (porig)       */
    Expr**  dmodel;             /* k derivative expressions, or NULL           */
    bool    fd;                 /* Jacobian by central differences             */
    Expr*   cons;               /* constraints as the user wrote them, or NULL */
    /* compiled tiers */
    CompiledProgram*  cvec;     /* model, variables as rank-1 arrays           */
    CompiledProgram** cvec_d;   /* k derivative columns (entries may be NULL)  */
    CompiledProgram** cscal;    /* k+1 all-real programs: model, d_1..d_k      */
    bool    cscal_jac;          /* cscal[1..k] all present                      */
    bool    compiled;           /* ff_prepare_compile has run                   */
    /* Hoisted shared subexpressions (vector tier): the expensive var-dependent
     * subtrees that occur more than once across the model and its derivative
     * columns (Exp[-k x] in a Exp[-k x] + c and in both derivatives), each
     * compiled on its own and cached at the last parameter point, so a
     * Jacobian at an accepted trial point reuses the transcendentals the trial
     * already computed. */
    size_t  nt;
    Expr**  tsym;               /* fresh symbols standing for the subtrees      */
    CompiledProgram** tprog;    /* subtree i over (params, vars)                */
    CompiledProgram*  hvec;     /* model over (params, vars, temporaries)       */
    CompiledProgram** hvec_d;   /* derivative columns, likewise                 */
    long*   hcol_t;             /* column j IS temporary hcol_t[j] (else -1)    */
    Expr**  tval;               /* temporaries at tp (NDArrays)                 */
    double* tp;
    bool    tvalid;
    bool    cvec_ok, cscal_ok;  /* tier still trusted (cleared on decline)      */
    /* bounds */
    FmBox*  boxes;              /* k, or NULL                                  */
    Expr**  blo;                /* k exact lower bounds (entries NULL), or NULL */
    Expr**  bhi;                /* k exact upper bounds                         */
    Expr*   maxit_rule;         /* owned MaxIterations -> n for FindMinimum      */
    /* options */
    FitOpts fo;
    FfMethod method;
    Expr*   method_name;        /* borrowed: the FindMinimum method string     */
    Expr*   nmin_sub;           /* borrowed: {"NMinimize", subopts...}         */
    int64_t maxit;
    double  ag, pg;             /* goals in digits                             */
    long    wp_bits;            /* 0: machine                                  */
    Expr*   evalmon;            /* borrowed                                    */
    Expr*   stepmon;            /* borrowed                                    */
    Expr*   user_grad;          /* borrowed: Gradient -> {...}                 */
    Expr**  fm_opts;            /* borrowed FindMinimum-family option rules    */
    size_t  nfm_opts;
    /* monitors */
    FmVarBind* binds;
    bool    bound;
    /* IRLS (a convex non-smooth objective): row i of the least-squares
     * residual is rw[i] (f_i - y_i - rsh[i]); NULL means 1 and 0 */
    double* rw;
    double* rsh;
    /* LM's residual scale (0: none): data at 1e-200 has a sum of squares of
     * 1e-400, zero in double, and at 1e200 one that overflows -- the LM is
     * invariant to scaling the residual vector, so ff_lm works on rscale r */
    double  rscale;
    /* quadratic regularization rows (LM) */
    double* S;                  /* ns x k row-major                            */
    size_t  ns;
    /* opaque-objective state */
    Expr*   reg_total;          /* sum of regularization terms over psym       */
    Expr**  reg_grad;           /* its gradient, or NULL                        */
    double* gc_p;               /* gradient cache key                          */
    double* gc_g;               /* gradient cache value                        */
    bool    gc_valid;
} FfProblem;

/* Problems the opaque builtins may be asked about.  A stack: a FindFit inside a
 * model evaluated by another FindFit nests. */
static FfProblem** g_ff_active = NULL;
/* an int, registered with tc_register_unwind_counter: a TimeConstrained timeout
 * that unwinds a FindFit restores the stack's length, dropping the entries
 * the abandoned calls left (their ids are never asked for again) */
static int g_ff_nactive = 0;
static size_t g_ff_capactive = 0;
static int64_t g_ff_next_id = 1;

static void ff_register(FfProblem* P) {
    if ((size_t)g_ff_nactive == g_ff_capactive) {
        size_t nc = g_ff_capactive ? 2 * g_ff_capactive : 4;
        FfProblem** a = realloc(g_ff_active, nc * sizeof(*a));
        if (!a) return;
        g_ff_active = a; g_ff_capactive = nc;
    }
    g_ff_active[g_ff_nactive++] = P;
}
static void ff_unregister(FfProblem* P) {
    for (size_t i = (size_t)g_ff_nactive; i-- > 0; )
        if (g_ff_active[i] == P) {
            memmove(&g_ff_active[i], &g_ff_active[i + 1],
                    ((size_t)g_ff_nactive - i - 1) * sizeof(*g_ff_active));
            g_ff_nactive--;
            return;
        }
}
static FfProblem* ff_lookup(int64_t id) {
    for (size_t i = (size_t)g_ff_nactive; i-- > 0; )
        if (g_ff_active[i]->id == id) return g_ff_active[i];
    return NULL;
}

/* Internal symbol `FindFit`Private`<kind><depth>x<j>`: a hoisted temporary
 * (kind 't') or the stand-in for an indexed parameter (kind 'p').  Names are
 * reused across calls -- a fresh counter per call (nm_fresh_symbol) interned a
 * new name every fit, and the intern table only grows -- and keyed by nesting
 * depth so a FindFit inside a model being fitted gets its own. */
static Expr* ff_internal_symbol(char kind, size_t depth, size_t j) {
    char buf[64];
    snprintf(buf, sizeof buf, "FindFit`Private`%c%zux%zu", kind, depth, j);
    return expr_new_symbol(buf);
}

static void ff_free_exprs(Expr** a, size_t n) {
    if (!a) return;
    for (size_t i = 0; i < n; i++) if (a[i]) expr_free(a[i]);
    free(a);
}

static void ff_unbind(FfProblem* P) {
    if (!P->bound) return;
    for (size_t j = 0; j < P->k; j++) { fm_bind_clear_temp(&P->binds[j]); }
    for (size_t j = P->k; j-- > 0; ) fm_bind_restore(&P->binds[j]);
    P->bound = false;
}

static void ff_problem_free(FfProblem* P) {
    if (!P) return;
    ff_unregister(P);
    ff_unbind(P);
    free(P->binds);
    free(P->X); free(P->y);
    ff_free_exprs(P->xcol, P->d);
    if (P->cvec) compiled_free(P->cvec);
    if (P->cvec_d) { for (size_t j = 0; j < P->k; j++) if (P->cvec_d[j]) compiled_free(P->cvec_d[j]); free(P->cvec_d); }
    if (P->cscal) { for (size_t j = 0; j <= P->k; j++) if (P->cscal[j]) compiled_free(P->cscal[j]); free(P->cscal); }
    if (P->hvec) compiled_free(P->hvec);
    if (P->hvec_d) { for (size_t j = 0; j < P->k; j++) if (P->hvec_d[j]) compiled_free(P->hvec_d[j]); free(P->hvec_d); }
    free(P->hcol_t);
    if (P->tprog) { for (size_t i = 0; i < P->nt; i++) if (P->tprog[i]) compiled_free(P->tprog[i]); free(P->tprog); }
    ff_free_exprs(P->tval, P->nt);
    free(P->tp);
    if (P->tsym) {
        for (size_t i = 0; i < P->nt; i++) {
            const char* nm = P->tsym[i]->data.symbol.name;
            expr_free(P->tsym[i]);
            symtab_remove_symbol(nm);
        }
        free(P->tsym);
    }
    ff_free_exprs(P->dmodel, P->k);
    if (P->model) expr_free(P->model);
    if (P->model_user) expr_free(P->model_user);
    if (P->cons) expr_free(P->cons);
    if (P->reg_total) expr_free(P->reg_total);
    ff_free_exprs(P->reg_grad, P->k);
    /* Synthesized parameter symbols: free the nodes, then drop their symtab
     * entries (a compile or a monitor binding may have created them). */
    if (P->psym) {
        for (size_t j = 0; j < P->k; j++) {
            if (!P->psym[j]) continue;
            const char* nm = P->pfresh && P->pfresh[j] ? P->psym[j]->data.symbol.name : NULL;
            expr_free(P->psym[j]);
            if (nm) symtab_remove_symbol(nm);
        }
        free(P->psym);
    }
    ff_free_exprs(P->porig, P->k);
    free(P->pfresh);
    ff_free_exprs(P->vsym, P->d);
    ff_free_exprs(P->vorig, P->d);
    free(P->names);
    free(P->boxes);
    ff_free_exprs(P->blo, P->k);
    ff_free_exprs(P->bhi, P->k);
    if (P->maxit_rule) expr_free(P->maxit_rule);
    free(P->S);
    free(P->rw); free(P->rsh);
    free(P->gc_p); free(P->gc_g);
    free(P->fm_opts);
    free(P);
}

/* ================================================================== *
 *  Monitors                                                           *
 * ================================================================== */

/* Evaluate `mon` with the parameters Block-bound to p (as FindMinimum does). */
static void ff_fire(FfProblem* P, Expr* mon, const double* p) {
    if (!mon) return;
    if (!P->bound) {
        if (!P->binds) P->binds = calloc(P->k, sizeof(FmVarBind));
        for (size_t j = 0; j < P->k; j++)
            fm_bind_snapshot(&P->binds[j], P->psym[j]->data.symbol.name);
        P->bound = true;
    }
    Expr** vals = malloc(sizeof(Expr*) * P->k);
    for (size_t j = 0; j < P->k; j++) vals[j] = expr_new_real(p[j]);
    Expr* null = expr_new_symbol(SYM_Null);
    Expr* r = fm_eval_with_bindings(null, P->binds, vals, P->k, mon, numeric_machine_spec());
    if (r) expr_free(r);
    expr_free(null);
    ff_free_exprs(vals, P->k);
}

/* ================================================================== *
 *  Model / Jacobian evaluation                                        *
 * ================================================================== */

static CompiledProgram* ff_compile(const Expr* body, const char* const* names,
                                   size_t k, size_t d, bool vector) {
    CompileType* t = malloc(sizeof(CompileType) * (k + d));
    for (size_t j = 0; j < k; j++) t[j] = CT_REAL;
    for (size_t c = 0; c < d; c++) t[k + c] = vector ? CT_ARRAY(CT_REAL, 1) : CT_REAL;
    CompiledProgram* p = compile_expr(body, names, t, k + d);   /* d counts any temporaries */
    free(t);
    if (!p) return NULL;
    CompileType rt = compiled_result_type(p);
    bool ok = vector
        ? (rt == CT_REAL || rt == CT_INT || rt == CT_ARRAY(CT_REAL, 1) || rt == CT_ARRAY(CT_INT, 1))
        : compiled_program_all_real(p);
    if (!ok) { compiled_free(p); return NULL; }
    return p;
}

/* Run a vector program: parameters p, variables the NDArray columns. */
static bool ff_run_vec_t(FfProblem* P, const CompiledProgram* prog, const double* p,
                         Expr* const* temps, size_t nt, double* out) {
    size_t k = P->k, d = P->d;
    CompileValue* args = malloc(sizeof(CompileValue) * (k + d + nt));
    for (size_t j = 0; j < k; j++) { args[j].type = CT_REAL; args[j].v.r = p[j]; }
    for (size_t c = 0; c < d; c++) { args[k + c].type = CT_ARRAY(CT_REAL, 1); args[k + c].v.a = P->xcol[c]; }
    for (size_t i = 0; i < nt; i++) { args[k + d + i].type = CT_ARRAY(CT_REAL, 1); args[k + d + i].v.a = temps[i]; }
    CompileValue o;
    bool ok = compiled_eval(prog, args, &o);
    free(args);
    if (!ok) return false;
    if (CT_IS_ARRAY(o.type)) {
        ok = ff_read_vector(o.v.a, P->n, out);
        expr_free(o.v.a);
        return ok;
    }
    double s = o.type == CT_REAL ? o.v.r : o.type == CT_INT ? (double)o.v.i : NAN;
    if (!isfinite(s)) return false;
    for (size_t i = 0; i < P->n; i++) out[i] = s;
    return true;
}

static bool ff_run_vec(FfProblem* P, const CompiledProgram* prog, const double* p, double* out) {
    return ff_run_vec_t(P, prog, p, NULL, 0, out);
}

/* The hoisted temporaries at p (cached at the last point asked for). */
static bool ff_temps(FfProblem* P, const double* p) {
    if (P->tvalid && memcmp(P->tp, p, sizeof(double) * P->k) == 0) return true;
    P->tvalid = false;
    size_t k = P->k, d = P->d;
    CompileValue* args = malloc(sizeof(CompileValue) * (k + d));
    for (size_t j = 0; j < k; j++) { args[j].type = CT_REAL; args[j].v.r = p[j]; }
    for (size_t c = 0; c < d; c++) { args[k + c].type = CT_ARRAY(CT_REAL, 1); args[k + c].v.a = P->xcol[c]; }
    bool ok = true;
    for (size_t i = 0; i < P->nt && ok; i++) {
        if (P->tval[i]) { expr_free(P->tval[i]); P->tval[i] = NULL; }
        CompileValue o;
        ok = compiled_eval(P->tprog[i], args, &o);
        if (!ok) break;
        if (!CT_IS_ARRAY(o.type) || o.v.a->type != EXPR_NDARRAY ||
            o.v.a->data.ndarray.dtype != NDT_FLOAT64 || o.v.a->data.ndarray.rank != 1 ||
            (size_t)o.v.a->data.ndarray.dims[0] != P->n) {
            if (CT_IS_ARRAY(o.type)) expr_free(o.v.a);
            ok = false;
            break;
        }
        P->tval[i] = o.v.a;
    }
    free(args);
    if (!ok) return false;
    memcpy(P->tp, p, sizeof(double) * k);
    P->tvalid = true;
    return true;
}

/* A vector-compiled model (j < 0) or derivative column j at p: the hoisted
 * program first, then the plain one. */
static bool ff_vec(FfProblem* P, long j, const double* p, double* out) {
    if (j >= 0 && P->hcol_t && P->hcol_t[j] >= 0 && P->cvec_ok && ff_temps(P, p)) {
        memcpy(out, P->tval[P->hcol_t[j]]->data.ndarray.data, sizeof(double) * P->n);
        return true;
    }
    const CompiledProgram* h = j < 0 ? P->hvec : (P->hvec_d ? P->hvec_d[j] : NULL);
    if (h && P->cvec_ok && ff_temps(P, p) && ff_run_vec_t(P, h, p, P->tval, P->nt, out))
        return true;
    const CompiledProgram* c = j < 0 ? P->cvec : (P->cvec_d ? P->cvec_d[j] : NULL);
    return c && P->cvec_ok && ff_run_vec(P, c, p, out);
}

/* The interpreter: `e` with the parameters at p and the variables bound to the
 * packed columns, evaluated once; falling back point by point. */
static bool ff_interp(FfProblem* P, Expr* e, const double* p, double* out) {
    size_t k = P->k, d = P->d, n = P->n;
    bool ok = false;
    arith_warnings_mute_push();
    MatchEnv* env = env_new();
    for (size_t j = 0; j < k; j++) {
        Expr* v = expr_new_real(p[j]);
        env_set(env, P->psym[j]->data.symbol.name, v);
        expr_free(v);
    }
    for (size_t c = 0; c < d; c++) env_set(env, P->vsym[c]->data.symbol.name, P->xcol[c]);
    Expr* r = eval_and_free(replace_bindings(e, env));
    env_free(env);
    if (r && eval_is_inflight_unwind(r)) {   /* a Throw / Abort from the model */
        arith_warnings_mute_pop();
        ff_park_user_unwind(r);                 /* parks only outside the mute */
        expr_free(r);
        return false;
    }
    if (r) { ok = ff_read_vector(r, n, out); expr_free(r); }
    if (!ok) {
        ok = true;
        for (size_t i = 0; i < n && ok; i++) {
            MatchEnv* pe = env_new();
            for (size_t j = 0; j < k; j++) {
                Expr* v = expr_new_real(p[j]);
                env_set(pe, P->psym[j]->data.symbol.name, v);
                expr_free(v);
            }
            for (size_t c = 0; c < d; c++) {
                Expr* v = expr_new_real(P->X[c * n + i]);
                env_set(pe, P->vsym[c]->data.symbol.name, v);
                expr_free(v);
            }
            Expr* ri = eval_and_free(replace_bindings(e, pe));
            env_free(pe);
            if (ri && eval_is_inflight_unwind(ri)) {
                arith_warnings_mute_pop();
                ff_park_user_unwind(ri);
                expr_free(ri);
                return false;
            }
            double s = NAN;
            if (ri && ri->type == EXPR_REAL) s = ri->data.real;
            else if (!(ri && fit_value_to_double(ri, &s))) s = NAN;
            if (isfinite(s)) out[i] = s; else ok = false;
            if (ri) expr_free(ri);
        }
    }
    arith_warnings_mute_pop();
    return ok;
}

/* Scalar compiled programs over the points: progs[0..m-1] share the argument
 * layout; out_cols[q] (n each) receives program q. */
static bool ff_run_scalar(FfProblem* P, CompiledProgram* const* progs, size_t m,
                          const double* p, double** out_cols) {
    size_t k = P->k, d = P->d, n = P->n;
    double* args = malloc(sizeof(double) * (k + d));
    double* o = malloc(sizeof(double) * (m ? m : 1));
    memcpy(args, p, sizeof(double) * k);
    bool ok = true;
    for (size_t i = 0; i < n && ok; i++) {
        for (size_t c = 0; c < d; c++) args[k + c] = P->X[c * n + i];
        ok = compiled_eval_real_batch((const CompiledProgram* const*)progs, m, args, k + d, o);
        if (ok) for (size_t q = 0; q < m; q++) out_cols[q][i] = o[q];
    }
    free(args); free(o);
    return ok;
}

/* f(x_i; p) for every point.  Fires the EvaluationMonitor. */
static bool ff_eval_model(FfProblem* P, const double* p, double* out) {
    if (eval_unwind_pending()) return false;   /* a Throw is unwinding: stop */
    ff_fire(P, P->evalmon, p);
    if (eval_unwind_pending()) return false;
    if (ff_vec(P, -1, p, out)) return true;
    if (P->cscal && P->cscal[0] && P->cscal_ok) {
        double* cols[1] = { out };
        if (ff_run_scalar(P, P->cscal, 1, p, cols)) return true;
    }
    return ff_interp(P, P->model, p, out);
}

/* Column-major Jacobian of the model at p: column j at J + j * ld (ld >= n;
 * the least-squares solve keeps its regularization rows below the n data
 * rows, so its leading dimension is larger than n). */
static bool ff_eval_jac(FfProblem* P, const double* p, double* J, size_t ld) {
    size_t n = P->n, k = P->k;
    if (!P->fd) {
        bool ok = true;
        /* Vector-compiled columns where available, then the scalar batch, then
         * the interpreter, per column. */
        bool need_scalar = false;
        for (size_t j = 0; j < k; j++) {
            if (ff_vec(P, (long)j, p, J + j * ld)) continue;
            need_scalar = true;
            break;
        }
        if (!need_scalar) return true;
        if (P->cscal && P->cscal_jac && P->cscal_ok) {
            double** cols = malloc(sizeof(double*) * k);
            for (size_t j = 0; j < k; j++) cols[j] = J + j * ld;
            ok = ff_run_scalar(P, P->cscal + 1, k, p, cols);
            free(cols);
            if (ok) return true;
        }
        ok = true;
        for (size_t j = 0; j < k && ok; j++) ok = ff_interp(P, P->dmodel[j], p, J + j * ld);
        if (ok) return true;
        /* D gave something that does not evaluate to numbers: switch to
         * differences for the rest of the solve. */
        P->fd = true;
    }
    /* Central differences, h ~ eps^(1/3) scaled to the parameter. */
    double* pp = malloc(sizeof(double) * k);
    double* fp = malloc(sizeof(double) * n);
    double* fm = malloc(sizeof(double) * n);
    bool ok = true;
    Expr* save = P->evalmon; P->evalmon = NULL;    /* probes are not evaluations */
    for (size_t j = 0; j < k && ok; j++) {
        memcpy(pp, p, sizeof(double) * k);
        double h = 6.0554544523933395e-06 * (fabs(p[j]) > 1.0 ? fabs(p[j]) : 1.0);
        pp[j] = p[j] + h;
        volatile double hp = pp[j] - p[j];
        ok = ff_eval_model(P, pp, fp);
        pp[j] = p[j] - h;
        volatile double hm = p[j] - pp[j];
        if (ok) ok = ff_eval_model(P, pp, fm);
        if (ok) for (size_t i = 0; i < n; i++) J[j * ld + i] = (fp[i] - fm[i]) / (hp + hm);
    }
    P->evalmon = save;
    free(pp); free(fp); free(fm);
    return ok;
}

/* The derivative columns: D[model, p_j], unless given or differenced. */
static void ff_prepare_derivs(FfProblem* P) {
    size_t k = P->k, d = P->d;
    P->names = malloc(sizeof(char*) * (k + d));
    for (size_t j = 0; j < k; j++) P->names[j] = P->psym[j]->data.symbol.name;
    for (size_t c = 0; c < d; c++) P->names[k + c] = P->vsym[c]->data.symbol.name;

    if (!P->fd && !P->dmodel) {
        P->dmodel = calloc(k, sizeof(Expr*));
        for (size_t j = 0; j < k && !P->fd; j++) {
            Expr* dj = eval_and_free(ff_fn2(SYM_D, expr_copy(P->model), expr_copy(P->psym[j])));
            /* A derivative the system could not take (an opaque f[x_?NumericQ],
             * an unevaluated D) is not a Jacobian. */
            if (!dj || ff_contains_head(dj, SYM_Derivative) || ff_contains_head(dj, SYM_D))
                P->fd = true;
            P->dmodel[j] = dj;
        }
        if (P->fd) { ff_free_exprs(P->dmodel, k); P->dmodel = NULL; }
    }
}

static bool ff_depends_on_vars(const FfProblem* P, const Expr* e) {
    for (size_t c = 0; c < P->d; c++)
        if (ff_contains_sym(e, P->vsym[c]->data.symbol.name)) return true;
    return false;
}

/* A node worth computing once: anything but the cheap arithmetic heads
 * (Plus, Times, and Power to an integer). */
static bool ff_expensive(const Expr* e) {
    if (e->type != EXPR_FUNCTION || e->data.function.head->type != EXPR_SYMBOL) return false;
    const char* h = e->data.function.head->data.symbol.name;
    if (h == SYM_Plus || h == SYM_Times || h == SYM_List) return false;
    if (h == SYM_Power && e->data.function.arg_count == 2 &&
        e->data.function.args[1]->type == EXPR_INTEGER) return false;
    return true;
}

#define FF_MAX_HOIST 8
static void ff_collect(const FfProblem* P, const Expr* e, Expr** cand, int* cnt, size_t* nc) {
    if (e->type != EXPR_FUNCTION) return;
    if (ff_expensive(e) && ff_depends_on_vars(P, e)) {
        for (size_t i = 0; i < *nc; i++)
            if (expr_eq((Expr*)e, cand[i])) { cnt[i]++; return; }
        if (*nc < 4 * FF_MAX_HOIST) { cand[*nc] = (Expr*)e; cnt[(*nc)++] = 1; }
        return;                       /* maximal: do not look inside */
    }
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        ff_collect(P, e->data.function.args[i], cand, cnt, nc);
}

/* Build the hoisted programs; leaves P->nt == 0 when nothing is shared or a
 * piece does not compile. */
static void ff_prepare_hoist(FfProblem* P) {
    size_t k = P->k, d = P->d;
    Expr* cand[4 * FF_MAX_HOIST]; int cnt[4 * FF_MAX_HOIST]; size_t nc = 0;
    ff_collect(P, P->model, cand, cnt, &nc);
    for (size_t j = 0; j < k; j++) ff_collect(P, P->dmodel[j], cand, cnt, &nc);
    Expr* from[FF_MAX_HOIST]; size_t nt = 0;
    for (size_t i = 0; i < nc && nt < FF_MAX_HOIST; i++) if (cnt[i] >= 2) from[nt++] = cand[i];
    if (nt == 0) return;
    Expr** tsym = malloc(sizeof(Expr*) * nt);
    for (size_t i = 0; i < nt; i++) tsym[i] = ff_internal_symbol('t', (size_t)g_ff_nactive, i);
    const char** names = malloc(sizeof(char*) * (k + d + nt));
    memcpy(names, P->names, sizeof(char*) * (k + d));
    for (size_t i = 0; i < nt; i++) names[k + d + i] = tsym[i]->data.symbol.name;
    bool ok = true;
    CompiledProgram** tprog = calloc(nt, sizeof(CompiledProgram*));
    for (size_t i = 0; i < nt && ok; i++) {
        tprog[i] = ff_compile(from[i], P->names, k, d, true);
        ok = tprog[i] && CT_IS_ARRAY(compiled_result_type(tprog[i]));
    }
    CompiledProgram* hvec = NULL;
    CompiledProgram** hvec_d = calloc(k, sizeof(CompiledProgram*));
    long* hcol_t = malloc(sizeof(long) * (k ? k : 1));
    if (ok) {
        Expr* m = nm_subst(P->model, from, tsym, nt);
        hvec = ff_compile(m, names, k, d + nt, true);
        expr_free(m);
        ok = hvec != NULL;
    }
    for (size_t j = 0; j < k && ok; j++) {
        Expr* dj = nm_subst(P->dmodel[j], from, tsym, nt);
        hcol_t[j] = -1;
        for (size_t i = 0; i < nt; i++)        /* the column is a temporary itself */
            if (dj->type == EXPR_SYMBOL && dj->data.symbol.name == tsym[i]->data.symbol.name)
                hcol_t[j] = (long)i;
        if (hcol_t[j] < 0) hvec_d[j] = ff_compile(dj, names, k, d + nt, true);
        expr_free(dj);
        ok = hcol_t[j] >= 0 || hvec_d[j] != NULL;
    }
    free(names);
    if (!ok) {
        for (size_t i = 0; i < nt; i++) if (tprog[i]) compiled_free(tprog[i]);
        free(tprog);
        if (hvec) compiled_free(hvec);
        for (size_t j = 0; j < k; j++) if (hvec_d[j]) compiled_free(hvec_d[j]);
        free(hvec_d);
        free(hcol_t);
        for (size_t i = 0; i < nt; i++) {
            const char* nm = tsym[i]->data.symbol.name;
            expr_free(tsym[i]);
            symtab_remove_symbol(nm);
        }
        free(tsym);
        return;
    }
    P->nt = nt; P->tsym = tsym; P->tprog = tprog; P->hvec = hvec; P->hvec_d = hvec_d;
    P->hcol_t = hcol_t;
    P->tval = calloc(nt, sizeof(Expr*));
    P->tp = malloc(sizeof(double) * (k ? k : 1));
}

/* The compiled tiers (vector, hoisted, scalar).  Idempotent. */
static void ff_prepare_compile(FfProblem* P) {
    if (P->compiled) return;
    P->compiled = true;
    size_t k = P->k, d = P->d;
    P->cvec = ff_compile(P->model, P->names, k, d, true);
    P->cvec_ok = P->cscal_ok = true;
    if (P->dmodel) {
        P->cvec_d = calloc(k, sizeof(CompiledProgram*));
        for (size_t j = 0; j < k; j++) P->cvec_d[j] = ff_compile(P->dmodel[j], P->names, k, d, true);
    }
    /* The scalar tier is the fallback when the vector program cannot be built
     * (a head with a scalar lowering only); skip it otherwise. */
    bool vec_all = P->cvec != NULL;
    if (P->dmodel) for (size_t j = 0; j < k; j++) vec_all = vec_all && P->cvec_d[j];
    if (vec_all && P->dmodel) ff_prepare_hoist(P);
    if (!vec_all) {
        P->cscal = calloc(k + 1, sizeof(CompiledProgram*));
        P->cscal[0] = ff_compile(P->model, P->names, k, d, false);
        P->cscal_jac = P->dmodel != NULL && P->cscal[0] != NULL;
        if (P->dmodel)
            for (size_t j = 0; j < k; j++) {
                P->cscal[j + 1] = ff_compile(P->dmodel[j], P->names, k, d, false);
                if (!P->cscal[j + 1]) P->cscal_jac = false;
            }
    }
}

/* ================================================================== *
 *  Residuals of the least-squares problem                             *
 * ================================================================== */

/* r = f(p) - y (n rows), then the quadratic-regularization rows S p. */
static bool ff_residual(FfProblem* P, const double* p, double* r, double* F) {
    size_t n = P->n, k = P->k;
    if (!ff_eval_model(P, p, r)) return false;
    double s = 0.0;
    for (size_t i = 0; i < n; i++) {
        r[i] -= P->y[i] + (P->rsh ? P->rsh[i] : 0.0);
        if (P->rw) r[i] *= P->rw[i];
        if (P->rscale) r[i] *= P->rscale;
        s += r[i] * r[i];
    }
    for (size_t q = 0; q < P->ns; q++) {
        double v = 0.0;
        for (size_t j = 0; j < k; j++) v += P->S[q * k + j] * p[j];
        r[n + q] = v; s += v * v;
    }
    if (!isfinite(s)) return false;
    *F = s;
    return true;
}

/* ================================================================== *
 *  Levenberg-Marquardt                                                *
 * ================================================================== */

/* Householder QR of the m x c column-major A (overwritten).  On return R
 * (c x c, column-major, upper) and qtb = (Q^T b)[0..c-1]; b is overwritten
 * with Q^T b.  A rank-deficient column leaves a zero diagonal. */
static void ff_qr(double* A, size_t m, size_t c, double* b, double* R) {
    for (size_t j = 0; j < c; j++) {
        double* a = A + j * m;
        double nrm = 0.0, scale = 0.0;
        for (size_t i = j; i < m; i++) { double v = fabs(a[i]); if (v > scale) scale = v; }
        if (scale > 0.0) {
            for (size_t i = j; i < m; i++) { double v = a[i] / scale; nrm += v * v; }
            nrm = scale * sqrt(nrm);
        }
        if (nrm == 0.0) {
            for (size_t i = 0; i < c; i++) R[j * c + i] = i < j ? a[i] : 0.0;
            continue;
        }
        double alpha = a[j] > 0.0 ? -nrm : nrm;
        /* v = a - alpha e_j, stored in a[j..m); beta = 1 / (v^T v / 2) */
        a[j] -= alpha;
        double vtv = 0.0;
        for (size_t i = j; i < m; i++) vtv += a[i] * a[i];
        double beta = 2.0 / vtv;
        for (size_t t = j + 1; t < c; t++) {
            double* at = A + t * m;
            double s = 0.0;
            for (size_t i = j; i < m; i++) s += a[i] * at[i];
            s *= beta;
            for (size_t i = j; i < m; i++) at[i] -= s * a[i];
        }
        { double s = 0.0;
          for (size_t i = j; i < m; i++) s += a[i] * b[i];
          s *= beta;
          for (size_t i = j; i < m; i++) b[i] -= s * a[i]; }
        for (size_t i = 0; i < c; i++) R[j * c + i] = i < j ? a[i] : (i == j ? alpha : 0.0);
    }
}

/* Solve min || [R; sqrt(lam) D] x + [qtb; 0] || for the c x c upper R
 * (column-major), by a small Householder QR of the 2c x c stack.  x = -sol. */
static bool ff_damped_solve(const double* R, const double* qtb, const double* D,
                            double lam, size_t c, double* x) {
    size_t m = 2 * c;
    double* A = calloc(m * c, sizeof(double));
    double* b = calloc(m, sizeof(double));
    double* Rs = malloc(sizeof(double) * c * c);
    double sl = sqrt(lam);
    for (size_t j = 0; j < c; j++) {
        for (size_t i = 0; i <= j; i++) A[j * m + i] = R[j * c + i];
        A[j * m + c + j] = sl * D[j];
    }
    for (size_t i = 0; i < c; i++) b[i] = -qtb[i];
    ff_qr(A, m, c, b, Rs);
    bool ok = true;
    for (size_t ii = c; ii-- > 0; ) {
        double s = b[ii];
        for (size_t j = ii + 1; j < c; j++) s -= Rs[j * c + ii] * x[j];
        double dg = Rs[ii * c + ii];
        if (fabs(dg) < 1e-300) { ok = false; x[ii] = 0.0; continue; }
        x[ii] = s / dg;
    }
    free(A); free(b); free(Rs);
    return ok;
}

static void ff_project(const FfProblem* P, double* p) {
    if (!P->boxes) return;
    for (size_t j = 0; j < P->k; j++) {
        if (P->boxes[j].has_lo && p[j] < P->boxes[j].lo) p[j] = P->boxes[j].lo;
        if (P->boxes[j].has_hi && p[j] > P->boxes[j].hi) p[j] = P->boxes[j].hi;
    }
}

typedef enum { FF_LM_CONV, FF_LM_MAXIT, FF_LM_STALL, FF_LM_FAIL } FfLmStatus;

/* Cholesky of the c x c SPD matrix A (row-major, overwritten by L in the
 * lower triangle).  False if a pivot is not positive. */
static bool ff_chol(double* A, size_t c) {
    for (size_t j = 0; j < c; j++) {
        double d = A[j * c + j];
        for (size_t t = 0; t < j; t++) d -= A[j * c + t] * A[j * c + t];
        if (!(d > 0.0)) return false;
        d = sqrt(d);
        A[j * c + j] = d;
        for (size_t i = j + 1; i < c; i++) {
            double v = A[i * c + j];
            for (size_t t = 0; t < j; t++) v -= A[i * c + t] * A[j * c + t];
            A[i * c + j] = v / d;
        }
    }
    return true;
}
static void ff_chol_solve(const double* L, size_t c, const double* b, double* x) {
    for (size_t i = 0; i < c; i++) {
        double v = b[i];
        for (size_t t = 0; t < i; t++) v -= L[i * c + t] * x[t];
        x[i] = v / L[i * c + i];
    }
    for (size_t i = c; i-- > 0; ) {
        double v = x[i];
        for (size_t t = i + 1; t < c; t++) v -= L[t * c + i] * x[t];
        x[i] = v / L[i * c + i];
    }
}

/* G = J^T J (k x k, row-major) and g = J^T r in ONE sweep over the rows of
 * the column-major m x k Jacobian: the solve's only O(m k^2) work, and
 * memory-bound, so one pass instead of a QR's ~3k passes matters. */
static void ff_gram(const double* J, const double* r, size_t m, size_t k, double* G, double* g) {
    memset(G, 0, sizeof(double) * k * k);
    memset(g, 0, sizeof(double) * k);
    if (k == 1) {
        double s0 = 0.0, s1 = 0.0;
        for (size_t i = 0; i < m; i++) { double a = J[i]; s0 += a * a; s1 += a * r[i]; }
        G[0] = s0; g[0] = s1;
        return;
    }
    if (k == 2) {
        const double* a = J; const double* b = J + m;
        double aa = 0, ab = 0, bb = 0, ar = 0, br = 0;
        for (size_t i = 0; i < m; i++) {
            double x = a[i], y = b[i], z = r[i];
            aa += x * x; ab += x * y; bb += y * y; ar += x * z; br += y * z;
        }
        G[0] = aa; G[1] = G[2] = ab; G[3] = bb; g[0] = ar; g[1] = br;
        return;
    }
    if (k == 3) {
        const double* a = J; const double* b = J + m; const double* c = J + 2 * m;
        double aa = 0, ab = 0, ac = 0, bb = 0, bc = 0, cc = 0, ar = 0, br = 0, cr = 0;
        for (size_t i = 0; i < m; i++) {
            double x = a[i], y = b[i], w = c[i], z = r[i];
            aa += x * x; ab += x * y; ac += x * w; bb += y * y; bc += y * w; cc += w * w;
            ar += x * z; br += y * z; cr += w * z;
        }
        G[0] = aa; G[1] = G[3] = ab; G[2] = G[6] = ac; G[4] = bb; G[5] = G[7] = bc; G[8] = cc;
        g[0] = ar; g[1] = br; g[2] = cr;
        return;
    }
    /* General k: blocks of rows, accumulating the upper triangle. */
    for (size_t p = 0; p < k; p++) {
        const double* jp = J + p * m;
        for (size_t q = p; q < k; q++) {
            const double* jq = J + q * m;
            double s = 0.0;
            for (size_t i = 0; i < m; i++) s += jp[i] * jq[i];
            G[p * k + q] = G[q * k + p] = s;
        }
        double s = 0.0;
        for (size_t i = 0; i < m; i++) s += jp[i] * r[i];
        g[p] = s;
    }
}

/* Levenberg-Marquardt on F(p) = ||r(p)||^2 (r includes the quadratic
 * regularization rows).  Marquardt scaling D_j = max over iterations of
 * ||J_j||; Nielsen's damping update.  Each iteration forms J^T J and J^T r in
 * one pass and solves the damped k x k system by Cholesky; when the
 * column-scaled Gram matrix is too ill-conditioned for the normal equations
 * (reciprocal condition < 1e-10, i.e. cond(J) > 1e5) that iteration uses a
 * Householder QR of J instead, which does not square the condition number.
 * Box bounds: variables held on a binding bound are frozen, steps are
 * projected. */
static FfLmStatus ff_lm(FfProblem* P, double* p, double* Fout) {
    size_t n = P->n, k = P->k, m = n + P->ns;
    double* r   = malloc(sizeof(double) * (m ? m : 1));
    double* rt  = malloc(sizeof(double) * (m ? m : 1));
    double* qb  = NULL;
    double* J   = malloc(sizeof(double) * (m ? m : 1) * k);
    double* Jf  = NULL;
    double* R   = malloc(sizeof(double) * k * k);
    double* G   = malloc(sizeof(double) * k * k);
    double* Gf  = malloc(sizeof(double) * k * k);
    double* L   = malloc(sizeof(double) * k * k);
    double* Dg  = calloc(k, sizeof(double));
    double* Df  = malloc(sizeof(double) * k);
    double* cs  = malloc(sizeof(double) * (k ? k : 1));   /* column equilibration (1: none) */
    for (size_t j = 0; j < k; j++) cs[j] = 1.0;
    double* g   = malloc(sizeof(double) * k);
    double* gf  = malloc(sizeof(double) * k);
    double* dlt = malloc(sizeof(double) * k);
    double* xs  = malloc(sizeof(double) * k);
    double* pt  = malloc(sizeof(double) * k);
    size_t* fr  = malloc(sizeof(size_t) * k);
    bool*   act = malloc(sizeof(bool) * k);
    FfLmStatus st = FF_LM_MAXIT;

    double atol = pow(10.0, -P->ag), rtol = pow(10.0, -P->pg);
    double ftol = pow(10.0, -2.0 * P->pg);
    if (ftol < 4.0 * DBL_EPSILON) ftol = 4.0 * DBL_EPSILON;

    ff_project(P, p);
    /* plain least squares on data far outside [1e-100, 1e100]: scale the
     * residuals by a power of two (P->rscale) */
    P->rscale = 0.0;
    {
        double ymax = 0.0;
        for (size_t i = 0; i < n; i++) ymax = fmax(ymax, fabs(P->y[i]));
        if (!P->rw && !P->rsh && P->ns == 0 && ymax > 0.0 && isfinite(ymax) &&
            (ymax < 1e-100 || ymax > 1e100)) {
            int e;
            frexp(ymax, &e);
            P->rscale = ldexp(1.0, -e);
        }
    }
    double F;
    if (!ff_residual(P, p, r, &F)) { st = FF_LM_FAIL; *Fout = INFINITY; goto done; }
    /* Rounding in F: each r_i = f_i - y_i carries ~eps |y_i|, so F = ||r||^2
     * is known to about 2 eps ||y|| ||r||; fnoise * sqrt(F) is that bound
     * with a safety factor. */
    double fnoise = 0.0;
    {
        double ys = P->rscale ? P->rscale : 1.0;    /* in the scaled units: 1e200^2 overflows */
        for (size_t i = 0; i < n; i++) fnoise += (P->y[i] * ys) * (P->y[i] * ys);
    }
    double ynorm = sqrt(fnoise);
    fnoise = 16.0 * DBL_EPSILON * ynorm;
    double lam = 1e-3, nu = 2.0;
    int64_t it;
    for (it = 0; it < P->maxit; it++) {
        if (F == 0.0) { st = FF_LM_CONV; break; }
        if (!ff_eval_jac(P, p, J, m)) { st = FF_LM_FAIL; break; }
        if (P->rw)
            for (size_t j = 0; j < k; j++)
                for (size_t i = 0; i < n; i++) J[j * m + i] *= P->rw[i];
        if (P->rscale)
            for (size_t j = 0; j < k; j++)
                for (size_t i = 0; i < n; i++) J[j * m + i] *= P->rscale;
        for (size_t q = 0; q < P->ns; q++)
            for (size_t j = 0; j < k; j++) J[j * m + n + q] = P->S[q * k + j];
        ff_gram(J, r, m, k, G, g);
        /* Columns far apart in size (a parameter at 1e-200 next to one at 1:
         * its column is 1 while the other's is 1e-200) overflow or underflow
         * J'J itself.  Then the step is solved in u_j = cs_j p_j, the columns
         * divided by their norms (exact up to rounding: the Marquardt scaling
         * below is by those norms anyway), and converted back.  Detected from
         * J'J's diagonal, which the sweep has just formed -- a separate pass
         * over J every iteration cost ~20% of a 1e6-point fit. */
        {
            double gmin = INFINITY, gmax = 0.0;
            bool bad = false;
            for (size_t j = 0; j < k; j++) {
                double gj = G[j * k + j];
                if (!isfinite(gj)) { bad = true; break; }
                if (gj > 0.0) { gmin = fmin(gmin, gj); gmax = fmax(gmax, gj); continue; }
                for (size_t i = 0; i < m; i++)        /* 0: underflowed, or a dead column? */
                    if (J[j * m + i] != 0.0) { bad = true; break; }
                if (bad) break;
            }
            bool eq = bad || (gmax > 0.0 && (gmax > 1e290 || gmin < 1e-290 || gmax > 1e200 * gmin));
            if (eq) {
                for (size_t j = 0; j < k; j++) {
                    double c2 = 0.0, sc = 0.0;
                    for (size_t i = 0; i < m; i++) sc = fmax(sc, fabs(J[j * m + i]));
                    if (sc > 0.0) {
                        for (size_t i = 0; i < m; i++) { double v = J[j * m + i] / sc; c2 += v * v; }
                        cs[j] = sc * sqrt(c2);
                        for (size_t i = 0; i < m; i++) J[j * m + i] /= cs[j];
                    } else cs[j] = 1.0;
                }
                ff_gram(J, r, m, k, G, g);
            } else {
                for (size_t j = 0; j < k; j++) cs[j] = 1.0;
            }
        }
        /* Marquardt scaling by the CURRENT column norms (diag(J'J)), not
         * MINPACK's running maximum: when a parameter's column shrinks by
         * orders of magnitude during the solve -- a(1 + b x + c x^2) with the
         * data at 1e-8, where a falls from its start 1 to 1e-8 and takes the
         * b and c columns with it -- a maximum kept from the start leaves
         * lambda D_b^2 dwarfing the real curvature and freezes b and c
         * (they stopped at -0.233, 0.415 against 2, 0.5). */
        double dmax = 0.0;
        for (size_t j = 0; j < k; j++) {
            Dg[j] = sqrt(G[j * k + j]);
            if (Dg[j] > dmax) dmax = Dg[j];
        }
        for (size_t j = 0; j < k; j++)          /* a dead column: scale 1 relative */
            if (!(Dg[j] > 1e-150 * dmax)) Dg[j] = dmax > 0.0 ? dmax : 1.0;
        if (P->boxes) fm_box_binding_mask(p, g, k, P->boxes, act);
        else memset(act, 0, sizeof(bool) * k);
        size_t kf = 0;
        double gmax = 0.0, rn = sqrt(F);
        for (size_t j = 0; j < k; j++) {
            if (act[j]) continue;
            fr[kf++] = j;
            double dj = Dg[j] > 0.0 ? Dg[j] : 1.0;
            double gc = fabs(g[j]) / (dj * rn);
            if (gc > gmax) gmax = gc;
        }
        if (kf == 0 || gmax <= 1e-15) { st = FF_LM_CONV; break; }
        for (size_t t = 0; t < kf; t++) {
            Df[t] = Dg[fr[t]] > 0.0 ? Dg[fr[t]] : 1.0;
            gf[t] = g[fr[t]];
            for (size_t u = 0; u < kf; u++) Gf[t * kf + u] = G[fr[t] * k + fr[u]];
        }
        /* Conditioning of the column-scaled Gram matrix decides the solver. */
        bool use_qr = false;
        {
            for (size_t t = 0; t < kf; t++)
                for (size_t u = 0; u < kf; u++) L[t * kf + u] = Gf[t * kf + u] / (Df[t] * Df[u]);
            if (!ff_chol(L, kf)) use_qr = true;
            else {
                double dmin = INFINITY, dmax = 0.0;
                for (size_t t = 0; t < kf; t++) {
                    double dd = L[t * kf + t] * L[t * kf + t];
                    if (dd < dmin) dmin = dd;
                    if (dd > dmax) dmax = dd;
                }
                use_qr = !(dmin > 1e-10 * dmax);
            }
        }
        double qn2 = 0.0;
        if (use_qr) {
            if (!Jf) { Jf = malloc(sizeof(double) * (m ? m : 1) * k); qb = malloc(sizeof(double) * (m ? m : 1)); }
            for (size_t t = 0; t < kf; t++) memcpy(Jf + t * m, J + fr[t] * m, sizeof(double) * m);
            memcpy(qb, r, sizeof(double) * m);
            ff_qr(Jf, m, kf, qb, R);
            for (size_t t = 0; t < kf; t++) qn2 += qb[t] * qb[t];
        }

        bool accepted = false, small_step = false;
        double Fnew = F;
        for (int tries = 0; tries < 64; tries++) {
            if (use_qr) {
                ff_damped_solve(R, qb, Df, lam, kf, xs);
            } else {
                for (size_t t = 0; t < kf; t++) {
                    for (size_t u = 0; u < kf; u++) L[t * kf + u] = Gf[t * kf + u];
                    L[t * kf + t] += lam * Df[t] * Df[t];
                }
                double* ng = dlt;                   /* scratch: -gf */
                for (size_t t = 0; t < kf; t++) ng[t] = -gf[t];
                if (!ff_chol(L, kf)) { lam *= nu; nu *= 2.0; if (lam > 1e30) break; continue; }
                ff_chol_solve(L, kf, ng, xs);
            }
            for (size_t j = 0; j < k; j++) dlt[j] = 0.0;
            for (size_t t = 0; t < kf; t++) dlt[fr[t]] = xs[t] / cs[fr[t]];
            for (size_t j = 0; j < k; j++) pt[j] = p[j] + dlt[j];
            ff_project(P, pt);
            /* Converged step, scale-invariant (MINPACK's form in the scaled
             * norm): ||D dp|| -- the linearised change of the fitted values --
             * below 10^-PG of ||D p|| plus 10^-AG of the data's own size.  A
             * per-parameter absolute 10^-AG swamped every parameter near 1e-8
             * and declared convergence with the gradient still at 0.3. */
            double dn = 0.0, pn = 0.0;
            for (size_t j = 0; j < k; j++) {
                dlt[j] = pt[j] - p[j];
                double dj = Dg[j] * cs[j];           /* D in the user's units */
                dn += (dj * dlt[j]) * (dj * dlt[j]);
                pn += (dj * p[j]) * (dj * p[j]);
            }
            bool tiny = sqrt(dn) <= rtol * sqrt(pn) + atol * ynorm;
            /* predicted reduction of the linearised model, on the free set */
            double pred;
            if (use_qr) {
                double pr = 0.0;
                for (size_t i = 0; i < kf; i++) {
                    double s2 = qb[i];
                    for (size_t t = i; t < kf; t++) s2 += R[t * kf + i] * dlt[fr[t]] * cs[fr[t]];
                    pr += s2 * s2;
                }
                pred = qn2 - pr;
            } else {
                double dg = 0.0, dGd = 0.0;
                for (size_t t = 0; t < kf; t++) {
                    double dt = dlt[fr[t]] * cs[fr[t]], gd = 0.0;
                    dg += dt * gf[t];
                    for (size_t u = 0; u < kf; u++) gd += Gf[t * kf + u] * dlt[fr[u]] * cs[fr[u]];
                    dGd += dt * gd;
                }
                pred = -(2.0 * dg + dGd);
            }
            double Ft;
            bool ok = ff_residual(P, pt, rt, &Ft);
            double rho = (ok && pred > 0.0) ? (F - Ft) / pred : -1.0;
            /* A step already below the goals is the converged Gauss-Newton
             * correction; its decrease of F is below F's rounding (F changes
             * as the SQUARE of the step), so accept it unless F rose beyond
             * rounding -- rejecting it threw away the last ~1e-9 of the
             * parameters. */
            bool final_step = ok && tiny && Ft <= F + fnoise * sqrt(F);
            if (ok && ((Ft <= F && rho > 1e-4) || final_step)) {
                double* sw = r; r = rt; rt = sw;
                memcpy(p, pt, sizeof(double) * k);
                Fnew = Ft;
                double tq = 2.0 * rho - 1.0;
                double fac = 1.0 - tq * tq * tq;
                lam *= fac > 1.0 / 3.0 ? fac : 1.0 / 3.0;
                if (lam < 1e-16) lam = 1e-16;
                nu = 2.0;
                accepted = true;
                small_step = tiny;
                ff_fire(P, P->stepmon, p);
                break;
            }
            if (tiny) { small_step = true; break; }
            lam *= nu; nu *= 2.0;
            if (lam > 1e30) break;
        }
        if (!accepted) {
            /* No decrease is available: a step below the goals means we are
             * at the minimum to the requested tolerance. */
            st = small_step ? FF_LM_CONV : FF_LM_STALL;
            break;
        }
        double dF = F - Fnew;
        F = Fnew;
        if (small_step || dF <= ftol * F) { st = FF_LM_CONV; break; }
    }
    if (it >= P->maxit) st = FF_LM_MAXIT;
    *Fout = P->rscale ? F / (P->rscale * P->rscale) : F;
done:
    P->rscale = 0.0;
    free(r); free(rt); free(qb); free(J); free(Jf); free(R); free(G); free(Gf); free(L);
    free(Dg); free(Df); free(g); free(gf); free(dlt); free(xs); free(pt); free(fr); free(act); free(cs);
    return st;
}

/* ================================================================== *
 *  A convex non-smooth objective: IRLS over the weighted LM            *
 * ================================================================== */

/* The model residuals f - y at p (n), quietly (no monitor). */
static bool ff_raw_residual(FfProblem* P, const double* p, double* r) {
    Expr* em = P->evalmon; P->evalmon = NULL;
    bool ok = ff_eval_model(P, p, r);
    P->evalmon = em;
    if (ok) for (size_t i = 0; i < P->n; i++) r[i] -= P->y[i];
    return ok;
}

/* L1 / Huber / deadzone data with LASSO / TV / quadratic regularization on a
 * nonlinear model (fit_convex.h): iteratively reweighted least squares, each
 * round a weighted Levenberg-Marquardt solve over the compiled residual --
 * where the explicit objective handed to FindMinimum cost 0.7 ms per data
 * point (27 s for 3e4 points) and fails outright for a model that only
 * evaluates at numbers (f[x_?NumericQ]).  A deadzone term is split into two
 * shifted absolute values (fit_convex.c), which in a weighted least-squares
 * row is one row with weight W = w1 + w2 and shift s = alpha (w1 - w2) / W.
 * Finished by Newton active-set polish steps on the Jacobian. */
static bool ff_solve_convex(FfProblem* P, const FitConvex* cv, double* p) {
    size_t n = P->n, k = P->k, m = cv->m;
    bool dead = cv->dkind == FC_DEAD;
    FitConvex ab = *cv;                       /* the 1-norm form of a deadzone */
    if (dead) { ab.dkind = FC_ABS; ab.dlam = 0.5 * cv->dlam; ab.dalpha = 0.0; }
    double* r   = malloc(sizeof(double) * (n ? n : 1));
    double* r2  = malloc(sizeof(double) * 2 * (n ? n : 1));
    double* w   = malloc(sizeof(double) * 2 * (n ? n : 1));
    double* wr  = malloc(sizeof(double) * (m ? m : 1));
    double* best = malloc(sizeof(double) * (k ? k : 1));
    double* prev = malloc(sizeof(double) * (k ? k : 1));
    double* J   = malloc(sizeof(double) * (n ? n : 1) * (k ? k : 1));
    double* A2  = malloc(sizeof(double) * 2 * (n ? n : 1) * (k ? k : 1));
    double* cn  = malloc(sizeof(double) * (k ? k : 1));
    P->rw  = malloc(sizeof(double) * (n ? n : 1));
    P->rsh = calloc(n ? n : 1, sizeof(double));
    P->S   = m ? malloc(sizeof(double) * m * k) : NULL;
    P->ns  = m;
    int64_t maxit = P->maxit;
    bool ok = ff_raw_residual(P, p, r);
    double fbest = ok ? fit_convex_value(cv, r, n, p) : INFINITY;
    memcpy(best, p, sizeof(double) * k);
    double eps = 1.0, eps_min = 1e-14;
    if (ok) {
        if (dead) {
            for (size_t i = 0; i < n; i++) { r2[i] = r[i] - cv->dalpha; r2[n + i] = r[i] + cv->dalpha; }
            fit_convex_eps_range(&ab, r2, 2 * n, p, &eps, &eps_min);
        } else fit_convex_eps_range(cv, r, n, p, &eps, &eps_min);
    }
    bool kinks = fit_convex_nonsmooth(cv);
    int at_eps = 0;
    P->maxit = 25;
    for (int outer = 0; ok && outer < 300; outer++) {
        if (dead) {
            for (size_t i = 0; i < n; i++) { r2[i] = r[i] - cv->dalpha; r2[n + i] = r[i] + cv->dalpha; }
            fit_convex_weights(&ab, r2, 2 * n, p, eps, w, wr);
            for (size_t i = 0; i < n; i++) {
                double W = w[i] + w[n + i];
                P->rw[i] = sqrt(W);
                P->rsh[i] = W > 0.0 ? cv->dalpha * (w[i] - w[n + i]) / W : 0.0;
            }
        } else {
            fit_convex_weights(cv, r, n, p, eps, w, wr);
            for (size_t i = 0; i < n; i++) P->rw[i] = sqrt(w[i]);
        }
        for (size_t q = 0; q < m; q++)
            for (size_t j = 0; j < k; j++) P->S[q * k + j] = sqrt(wr[q]) * cv->G[q * k + j];
        memcpy(prev, p, sizeof(double) * k);
        double F;
        if (ff_lm(P, p, &F) == FF_LM_FAIL) { memcpy(p, prev, sizeof(double) * k); break; }
        if (!ff_raw_residual(P, p, r)) { memcpy(p, prev, sizeof(double) * k); break; }
        double f = fit_convex_value(cv, r, n, p);
        if (f < fbest) { fbest = f; memcpy(best, p, sizeof(double) * k); }
        double dn = 0.0, pn = 0.0;
        for (size_t j = 0; j < k; j++) { dn += (p[j] - prev[j]) * (p[j] - prev[j]); pn += p[j] * p[j]; }
        bool settled = sqrt(dn) <= 1e-9 * (sqrt(pn) + 1e-300);
        at_eps++;
        if (kinks) {
            if (settled || at_eps >= 30) {
                if (eps <= eps_min && settled) break;
                eps = eps * 0.1 > eps_min ? eps * 0.1 : eps_min;
                at_eps = 0;
            }
        } else if (sqrt(dn) <= 1e-13 * (sqrt(pn) + 1e-300)) break;
    }
    P->maxit = maxit;
    free(P->rw); P->rw = NULL;
    free(P->rsh); P->rsh = NULL;
    free(P->S); P->S = NULL; P->ns = 0;
    memcpy(p, best, sizeof(double) * k);
    /* Sequential linear programming: linearise the residuals at p
     * (r(c) ~ r + J (c - p), i.e. A = J, b = J p - r), run the exact finish
     * of the linear problem (fit_convex_refine: active-set polish and the
     * local vertex search), keep the point when the TRUE objective drops. */
    if (ok && kinks) {
        double* bl = malloc(sizeof(double) * (n ? n : 1));
        double* rn = malloc(sizeof(double) * (n ? n : 1));
        for (int pol = 0; pol < 20; pol++) {
            if (!ff_raw_residual(P, p, r)) break;
            Expr* em = P->evalmon; P->evalmon = NULL;
            bool jok = ff_eval_jac(P, p, J, n);
            P->evalmon = em;
            if (!jok) break;
            for (size_t i = 0; i < n; i++) {
                double s = -r[i];
                for (size_t j = 0; j < k; j++) {
                    A2[i * k + j] = J[j * n + i];
                    s += J[j * n + i] * p[j];
                }
                bl[i] = s;
            }
            memcpy(cn, p, sizeof(double) * k);
            fit_convex_refine(A2, bl, n, k, cv, cn);
            if (!ff_raw_residual(P, cn, rn)) break;
            double f = fit_convex_value(cv, rn, n, cn);
            if (!(f < fbest * (1.0 - 4.0 * DBL_EPSILON))) break;
            fbest = f;
            memcpy(p, cn, sizeof(double) * k);
        }
        free(bl); free(rn);
    }
    free(r); free(r2); free(w); free(wr); free(best); free(prev); free(J); free(A2); free(cn);
    return ok;
}

/* ================================================================== *
 *  Working precision > machine: Gauss-Newton by LeastSquares          *
 * ================================================================== */

/* The data as Lists: one per coordinate, and the response.  bits == 0: the
 * machine values of the buffers.  bits > 0: realised at that precision from
 * the user's ORIGINAL values, so exact data keeps every digit.  bits < 0: the
 * original values themselves (WorkingPrecision -> Infinity). */
static void ff_data_lists(const FfProblem* P, long bits, Expr*** xs, Expr** ys) {
    if (bits < 0 && ff_is_list(P->data)) {
        size_t n = P->n, d = P->d;
        Expr** cols = malloc(sizeof(Expr*) * (d ? d : 1));
        Expr** cells = malloc(sizeof(Expr*) * (n ? n : 1));
        for (size_t c = 0; c <= d; c++) {
            for (size_t i = 0; i < n; i++) {
                const Expr* row = ff_at(P->data, i);
                if (ff_is_list(row)) cells[i] = expr_copy(ff_at(row, c < d ? c : ff_len(row) - 1));
                else cells[i] = c < d ? expr_new_integer((int64_t)(i + 1)) : expr_copy((Expr*)row);
            }
            Expr* l = ff_list_take(cells, n);
            if (c < d) cols[c] = l; else *ys = l;
        }
        free(cells);
        *xs = cols;
        return;
    }
    if (bits < 0) bits = 0;
    size_t n = P->n, d = P->d;
    Expr** cols = malloc(sizeof(Expr*) * (d ? d : 1));
    Expr** cells = malloc(sizeof(Expr*) * (n ? n : 1));
#ifdef USE_MPFR
    NumericSpec sp; sp.mode = NUMERIC_MODE_MPFR; sp.bits = bits;
    bool list = bits > 0 && ff_is_list(P->data);
#else
    (void)bits;
#endif
    for (size_t c = 0; c <= d; c++) {             /* c == d: the response */
        for (size_t i = 0; i < n; i++) {
            double v = c < d ? P->X[c * n + i] : P->y[i];
#ifdef USE_MPFR
            if (bits > 0) {
                Expr* src = NULL;
                if (list) {
                    const Expr* row = ff_at(P->data, i);
                    if (ff_is_list(row)) src = ff_at(row, c < d ? c : ff_len(row) - 1);
                    else if (c == d) src = (Expr*)row;
                }
                if (src) cells[i] = numericalize(src, sp);
                else if (list && c < d) {                 /* {f1, ...}: coordinate i + 1 */
                    Expr* ix = expr_new_integer((int64_t)(i + 1));
                    cells[i] = numericalize(ix, sp);
                    expr_free(ix);
                } else cells[i] = expr_new_mpfr_from_d(v, bits);
                continue;
            }
#endif
            cells[i] = expr_new_real(v);
        }
        Expr* l = ff_list_take(cells, n);
        if (c < d) cols[c] = l; else *ys = l;
    }
    free(cells);
    *xs = cols;
}

#ifdef USE_MPFR
/* A List (consumed) with its arbitrary-precision zeros exact. Where the model
 * does not depend on a parameter the two values of a central difference are
 * equal, and their zero divided by 2 h would carry the accuracy lost to h into
 * every sum of the normal equations: the fit lost digits at each iteration. */
static Expr* ff_exact_zeros(Expr* l) {
    if (!l || l->type != EXPR_FUNCTION) return l;
    const size_t n = l->data.function.arg_count;
    Expr** a = malloc((n ? n : 1) * sizeof(Expr*));
    for (size_t i = 0; i < n; i++) {
        const Expr* x = l->data.function.args[i];
        a[i] = x->type == EXPR_MPFR && mpfr_zero_p(x->data.mpfr) ? expr_new_integer(0)
                                                                 : expr_copy((Expr*)x);
    }
    Expr* r = expr_new_function(expr_copy(l->data.function.head), a, n);
    free(a);
    expr_free(l);
    return r;
}

/* e(p, X) at the MPFR values: a List of n numbers, or NULL. */
static Expr* ff_mpfr_column(const FfProblem* P, Expr* e, Expr* const* pv, Expr* const* xs) {
    MatchEnv* env = env_new();
    for (size_t j = 0; j < P->k; j++) env_set(env, P->psym[j]->data.symbol.name, pv[j]);
    for (size_t c = 0; c < P->d; c++) env_set(env, P->vsym[c]->data.symbol.name, xs[c]);
    arith_warnings_mute_push();
    Expr* r = eval_and_free(replace_bindings(e, env));
    arith_warnings_mute_pop();
    env_free(env);
    if (r && !ff_is_list(r) && expr_is_numeric_quantity(r)) {   /* a constant column: broadcast */
        Expr** el = malloc(sizeof(Expr*) * (P->n ? P->n : 1));
        for (size_t i = 0; i < P->n; i++) el[i] = expr_copy(r);
        expr_free(r);
        r = ff_list_take(el, P->n);
        free(el);
    }
    bool ok = r && ff_is_list(r) && ff_len(r) == P->n;
    for (size_t i = 0; i < P->n && ok; i++)    /* numbers, exact ones included */
        if (!expr_is_numeric_quantity(ff_at(r, i))) ok = false;
    if (ok) return r;
    if (r) expr_free(r);
    if (P->d == 0) return NULL;
    /* point by point: a model that takes numbers only (f[a_?NumericQ, x_?NumericQ])
     * does not evaluate on a whole column */
    Expr** el = calloc(P->n ? P->n : 1, sizeof(Expr*));
    ok = true;
    for (size_t i = 0; i < P->n && ok; i++) {
        MatchEnv* pe = env_new();
        for (size_t j = 0; j < P->k; j++) env_set(pe, P->psym[j]->data.symbol.name, pv[j]);
        for (size_t c = 0; c < P->d; c++) env_set(pe, P->vsym[c]->data.symbol.name, ff_at(xs[c], i));
        arith_warnings_mute_push();
        el[i] = eval_and_free(replace_bindings(e, pe));
        arith_warnings_mute_pop();
        env_free(pe);
        if (!el[i] || eval_is_inflight_unwind(el[i]) || !expr_is_numeric_quantity(el[i])) ok = false;
    }
    if (!ok) { ff_free_exprs(el, P->n); return NULL; }
    r = ff_list_take(el, P->n);
    free(el);
    return r;
}

static double ff_mpfr_sumsq(const Expr* r) {
    double s = 0.0, v;
    for (size_t i = 0; i < ff_len(r); i++)
        if (fit_value_to_double(ff_at(r, i), &v)) s += v * v; else return INFINITY;
    return s;
}

/* Refine p (machine) to MPFR values pv[k] at `bits` by Gauss-Newton steps on
 * [r; S p], each solved by LeastSquares at the working precision.  Returns
 * false (pv untouched) when the model cannot be evaluated at that precision. */
static bool ff_refine_mpfr(FfProblem* P, const double* p, long bits, Expr** pv_out) {
    size_t k = P->k;
    NumericSpec sp; sp.mode = NUMERIC_MODE_MPFR; sp.bits = bits;
    Expr** xs = NULL; Expr* ys = NULL;
    ff_data_lists(P, bits, &xs, &ys);
    Expr** pv = malloc(sizeof(Expr*) * k);
    for (size_t j = 0; j < k; j++) pv[j] = expr_new_mpfr_from_d(p[j], bits);
    Expr* Sx = NULL;                             /* exact regularization rows */
    if (P->ns) {
        Expr** rows = malloc(sizeof(Expr*) * P->ns);
        for (size_t q = 0; q < P->ns; q++) rows[q] = ff_reals_list(P->S + q * k, k);
        Sx = ff_list_take(rows, P->ns);
        free(rows);
        Expr* t = numericalize(Sx, sp); expr_free(Sx); Sx = t;
    }
    double digits = numeric_bits_to_digits(bits);
    /* Aim for the working precision itself (less a few guard digits), not
     * just the goals (WorkingPrecision/2 by default): each Gauss-Newton step
     * is cheap, and an answer shown to 40 digits should not be right to 22. */
    double ag = P->ag > digits - 5.0 ? P->ag : digits - 5.0;
    double pg = P->pg > digits - 5.0 ? P->pg : digits - 5.0;
    double tol_a = pow(10.0, -ag), tol_r = pow(10.0, -pg);
    double ynorm = 0.0;
    for (size_t i = 0; i < P->n; i++) ynorm += P->y[i] * P->y[i];
    ynorm = sqrt(ynorm);
    double* cn = calloc(k ? k : 1, sizeof(double));
    bool ok = false;
    double F = INFINITY;
    for (int it = 0; it < 40; it++) {
        Expr* f = ff_mpfr_column(P, P->model, pv, xs);
        if (!f) break;
        Expr* r = eval_and_free(ff_fn2(SYM_Plus, f, ff_fn2(SYM_Times, expr_new_integer(-1), expr_copy(ys))));
        Expr* Jt = NULL;   /* k columns */
        Expr** jc = malloc(sizeof(Expr*) * k);
        bool jok = true;
        for (size_t j = 0; j < k && jok; j++) {
            /* the symbolic column, unless it does not evaluate to numbers (an
             * opaque f[a_?NumericQ, ...]: the machine solve switched to
             * differences, P->fd) -- then central differences at the
             * working precision */
            jc[j] = P->dmodel && !P->fd ? ff_mpfr_column(P, P->dmodel[j], pv, xs) : NULL;
            if (!jc[j]) {
                /* central difference at the working precision */
                Expr* h = expr_new_mpfr_from_d(pow(10.0, -digits / 3.0), bits);
                Expr* sc = eval_and_free(ff_fn2(SYM_Times, h,
                              ff_fn2(SYM_Max, expr_new_integer(1), ff_fn1(SYM_Abs, expr_copy(pv[j])))));
                Expr* keep = pv[j];
                pv[j] = eval_and_free(ff_fn2(SYM_Plus, expr_copy(keep), expr_copy(sc)));
                Expr* fp = ff_mpfr_column(P, P->model, pv, xs);
                expr_free(pv[j]);
                pv[j] = eval_and_free(ff_fn2(SYM_Plus, expr_copy(keep),
                            ff_fn2(SYM_Times, expr_new_integer(-1), expr_copy(sc))));
                Expr* fm = ff_mpfr_column(P, P->model, pv, xs);
                expr_free(pv[j]);
                pv[j] = keep;
                if (fp && fm)
                    jc[j] = eval_and_free(ff_fn2(SYM_Times,
                                ff_exact_zeros(eval_and_free(ff_fn2(SYM_Plus, fp,
                                    ff_fn2(SYM_Times, expr_new_integer(-1), fm)))),
                                ff_fn2(SYM_Power, ff_fn2(SYM_Times, expr_new_integer(2), sc), expr_new_integer(-1))));
                else { if (fp) expr_free(fp); if (fm) expr_free(fm); expr_free(sc); jc[j] = NULL; }
            }
            if (!jc[j]) jok = false;
        }
        if (!jok) { ff_free_exprs(jc, k); expr_free(r); break; }
        /* column norms (doubles are plenty for a scale) for the scaled step test */
        for (size_t j = 0; j < k; j++) {
            double c2 = 0.0, v;
            for (size_t i = 0; i < ff_len(jc[j]); i++)
                if (fit_value_to_double(ff_at(jc[j], i), &v)) c2 += v * v;
            cn[j] = sqrt(c2);
        }
        Jt = ff_list_take(jc, k);
        free(jc);
        Expr* rhs = eval_and_free(ff_fn2(SYM_Times, expr_new_integer(-1), r));
        if (Sx) {                                 /* append -S p */
            Expr** pc = malloc(sizeof(Expr*) * k);
            for (size_t j = 0; j < k; j++) pc[j] = expr_copy(pv[j]);
            Expr* pl = ff_list_take(pc, k); free(pc);
            Expr* negsp = eval_and_free(ff_fn2(SYM_Times, expr_new_integer(-1),
                                               ff_fn2(SYM_Dot, expr_copy(Sx), pl)));
            rhs = eval_and_free(ff_fn2(SYM_Join, rhs, negsp));
        }
        F = ff_mpfr_sumsq(rhs);
        /* Projected Gauss-Newton: a parameter on its bound whose step points
         * out of the box is held there, its column dropped from the solve --
         * clamping after a full step left the others with the share of the
         * step that assumed it moved (a fit with b <= 1/2 active gave
         * a = 0.624996 at 30 digits, for 5/8). */
        bool* fixed = calloc(k ? k : 1, sizeof(bool));
        Expr* dl = NULL;
        for (size_t pass = 0; pass <= k; pass++) {
            size_t nfree = 0;
            for (size_t j = 0; j < k; j++) nfree += !fixed[j];
            if (nfree == 0) break;
            Expr** cols = malloc(sizeof(Expr*) * nfree);
            Expr** idx = malloc(sizeof(Expr*) * nfree);
            size_t c = 0;
            for (size_t j = 0; j < k; j++)
                if (!fixed[j]) { cols[c] = expr_copy(ff_at(Jt, j)); idx[c] = expr_new_integer((int64_t)j + 1); c++; }
            Expr* J = eval_and_free(ff_fn1(SYM_Transpose, ff_list_take(cols, nfree)));
            free(cols);
            Expr* il = ff_list_take(idx, nfree);
            free(idx);
            if (Sx) {
                Expr* Ssub = eval_and_free(ff_fn1(SYM_Transpose,
                                 ff_fn2(SYM_Part, ff_fn1(SYM_Transpose, expr_copy(Sx)), expr_copy(il))));
                J = eval_and_free(ff_fn2(SYM_Join, J, Ssub));
            }
            Expr* dsub = eval_and_free(ff_fn2(SYM_LeastSquares, J, expr_copy(rhs)));
            bool good = ff_is_list(dsub) && ff_len(dsub) == nfree;
            if (good) {
                Expr** full = malloc(sizeof(Expr*) * k);
                for (size_t j = 0, c2 = 0; j < k; j++)
                    full[j] = fixed[j] ? expr_new_mpfr_from_d(0.0, bits) : expr_copy(ff_at(dsub, c2++));
                if (dl) expr_free(dl);
                dl = ff_list_take(full, k);
                free(full);
            }
            expr_free(dsub);
            expr_free(il);
            if (!good || !P->boxes) break;
            /* any free parameter at a bound that this step pushes outward? */
            bool more = false;
            for (size_t j = 0; j < k; j++) {
                if (fixed[j]) continue;
                double dj = 0.0;
                if (!fit_value_to_double(ff_at(dl, j), &dj) || dj == 0.0) continue;
                for (int side = 0; side < 2 && !fixed[j]; side++) {
                    Expr* bnd = side == 0 ? (P->blo ? P->blo[j] : NULL) : (P->bhi ? P->bhi[j] : NULL);
                    if (!bnd || (side == 0 ? dj > 0.0 : dj < 0.0)) continue;
                    Expr* bmp = numericalize(bnd, sp);
                    Expr* diff = eval_and_free(ff_fn2(SYM_Plus, expr_copy(pv[j]),
                                     ff_fn2(SYM_Times, expr_new_integer(-1), expr_copy(bmp))));
                    double dd = 1.0, bv = 0.0;
                    fit_value_to_double(diff, &dd);
                    fit_value_to_double(bmp, &bv);
                    expr_free(diff);
                    if (fabs(dd) <= 1e-12 * (fabs(bv) + 1e-300)) {   /* on the bound */
                        expr_free(pv[j]); pv[j] = bmp;                /* exactly there */
                        fixed[j] = true; more = true;
                    } else expr_free(bmp);
                }
            }
            if (!more) break;
        }
        free(fixed);
        expr_free(Jt);
        if (!dl || !ff_is_list(dl) || ff_len(dl) != k) { if (dl) expr_free(dl); expr_free(rhs); break; }
        expr_free(rhs);
        /* damped acceptance: halve until the residual does not grow */
        bool step_ok = false, tiny = true;
        for (int h = 0; h < 30 && !step_ok; h++) {
            Expr** cand = malloc(sizeof(Expr*) * k);
            Expr* fac = expr_new_mpfr_from_d(ldexp(1.0, -h), bits);
            for (size_t j = 0; j < k; j++)
                cand[j] = eval_and_free(ff_fn2(SYM_Plus, expr_copy(pv[j]),
                              ff_fn2(SYM_Times, expr_copy(fac), expr_copy(ff_at(dl, j)))));
            expr_free(fac);
            /* the box at the working precision, from the EXACT bounds: a
             * comparison in double cannot see 0.1000...055 > 1/10 */
            if (P->boxes) for (size_t j = 0; j < k; j++) {
                for (int side = 0; side < 2; side++) {
                    Expr* bnd = side == 0 ? (P->blo ? P->blo[j] : NULL) : (P->bhi ? P->bhi[j] : NULL);
                    if (!bnd) continue;
                    Expr* bmp = numericalize(bnd, sp);
                    Expr* diff = eval_and_free(ff_fn2(SYM_Plus, expr_copy(cand[j]),
                                     ff_fn2(SYM_Times, expr_new_integer(-1), expr_copy(bmp))));
                    double dd = 0.0;
                    bool out = fit_value_to_double(diff, &dd) && (side == 0 ? dd < 0.0 : dd > 0.0);
                    expr_free(diff);
                    if (out) { expr_free(cand[j]); cand[j] = bmp; }
                    else expr_free(bmp);
                }
            }
            Expr* fc = ff_mpfr_column(P, P->model, cand, xs);
            double Fc = INFINITY;
            if (fc) {
                Expr* rc = eval_and_free(ff_fn2(SYM_Plus, fc, ff_fn2(SYM_Times, expr_new_integer(-1), expr_copy(ys))));
                Fc = ff_mpfr_sumsq(rc);
                expr_free(rc);
                if (Sx) {   /* add ||S p||^2 */
                    Expr** pc = malloc(sizeof(Expr*) * k);
                    for (size_t j = 0; j < k; j++) pc[j] = expr_copy(cand[j]);
                    Expr* sp2 = eval_and_free(ff_fn2(SYM_Dot, expr_copy(Sx), ff_list_take(pc, k)));
                    free(pc);
                    Fc += ff_mpfr_sumsq(sp2);
                    expr_free(sp2);
                }
            }
            if (Fc <= F * (1.0 + 1e-12) || Fc == 0.0) {
                /* The step's size from its own components (small numbers a
                 * double holds well), never as a difference of two converted
                 * parameter values: at 40 digits a 1e-20 change vanishes in
                 * double, and every step after the first looked like zero. */
                /* ...and in the scaled norm, as ff_lm: ||D dp|| against
                 * 10^-PG ||D p|| + 10^-AG ||y||, so a parameter near 1e-8 is
                 * resolved relatively, not to an absolute 10^-AG. */
                double fd = ldexp(1.0, -h), dn = 0.0, pn = 0.0;
                for (size_t j = 0; j < k; j++) {
                    double dj = 0.0, b = 0.0;
                    fit_value_to_double(ff_at(dl, j), &dj);
                    fit_value_to_double(pv[j], &b);
                    dn += (cn[j] * fd * dj) * (cn[j] * fd * dj);
                    pn += (cn[j] * b) * (cn[j] * b);
                    expr_free(pv[j]); pv[j] = cand[j];
                }
                tiny = sqrt(dn) <= tol_r * sqrt(pn) + tol_a * ynorm;
                free(cand);                     /* its elements moved into pv */
                step_ok = true;
            } else {
                ff_free_exprs(cand, k);
            }
        }
        expr_free(dl);
        if (!step_ok) { ok = true; break; }
        ok = true;
        if (tiny) break;
    }
    free(cn);
    ff_free_exprs(xs, P->d);
    expr_free(ys);
    if (Sx) expr_free(Sx);
    if (!ok) { ff_free_exprs(pv, k); return false; }
    for (size_t j = 0; j < k; j++) pv_out[j] = pv[j];
    free(pv);
    return true;
}
#endif

/* ================================================================== *
 *  Arm 1: linear in the parameters -> the Fit pipeline                *
 * ================================================================== */

/* Affine in the parameters: every derivative is free of every parameter. */
static bool ff_is_linear(const FfProblem* P) {
    if (!P->dmodel) return false;
    for (size_t j = 0; j < P->k; j++)
        for (size_t q = 0; q < P->k; q++)
            if (ff_contains_sym(P->dmodel[j], P->psym[q]->data.symbol.name)) return false;
    return true;
}

/* model at p = 0: the part of an affine model that carries no parameter. */
static Expr* ff_offset_expr(const FfProblem* P) {
    MatchEnv* env = env_new();
    Expr* z = expr_new_integer(0);
    for (size_t j = 0; j < P->k; j++) env_set(env, P->psym[j]->data.symbol.name, z);
    expr_free(z);
    Expr* f0 = eval_and_free(replace_bindings(P->model, env));
    env_free(env);
    return f0;
}

static Expr* ff_vars_list(const FfProblem* P) {
    Expr** el = malloc(sizeof(Expr*) * (P->d ? P->d : 1));
    for (size_t c = 0; c < P->d; c++) el[c] = expr_copy(P->vsym[c]);
    Expr* l = ff_list_take(el, P->d);
    free(el);
    return l;
}

/* Solve by fit_coefficients at the requested precision (machine, MPFR or
 * exact).  On success *coeffs is the List of values (in parameter order). */
static bool ff_solve_linear(FfProblem* P, Expr** coeffs) {
    Expr* f0 = ff_offset_expr(P);
    bool zero = f0->type == EXPR_INTEGER && f0->data.integer == 0;
    Expr* vars = ff_vars_list(P);
    *coeffs = fit_coefficients(P->data, P->dmodel, P->k, vars, zero ? NULL : f0,
                               &P->fo, FF, NULL, NULL);
    expr_free(vars);
    expr_free(f0);
    return *coeffs && ff_is_list(*coeffs) && ff_len(*coeffs) == P->k;
}

/* ================================================================== *
 *  Arm 3: the opaque objective handed to FindMinimum / NMinimize      *
 * ================================================================== */

/* normf of the residual vector r (n), without regularization. */
static bool ff_norm_value(FfProblem* P, const double* r, double* out) {
    size_t n = P->n;
    double s = 0.0, a = 0.0;
    switch (P->fo.norm_kind) {
        case FIT_NORM_L2:
            for (size_t i = 0; i < n; i++) s += r[i] * r[i];
            break;
        case FIT_NORM_L1:
            for (size_t i = 0; i < n; i++) s += fabs(r[i]);
            break;
        case FIT_NORM_HUBER:
            fit_value_to_double(P->fo.norm_alpha, &a);
            for (size_t i = 0; i < n; i++) {
                double v = fabs(r[i]), c = v < a ? v : a;
                s += c * (2.0 * v - c);
            }
            break;
        case FIT_NORM_DEADZONE:
            fit_value_to_double(P->fo.norm_alpha, &a);
            for (size_t i = 0; i < n; i++) { double v = fabs(r[i]) - a; if (v > 0.0) s += v; }
            break;
        default: {
            Expr* e = eval_and_free(fit_norm_apply_expr(ff_col_packed(r, n), &P->fo));
            if (e && eval_is_inflight_unwind(e)) {     /* a Throw from the user's normf */
                ff_park_user_unwind(e);
                expr_free(e);
                return false;
            }
            bool ok = e && fit_value_to_double(e, &s);
            if (e) expr_free(e);
            if (!ok) return false;
        }
    }
    *out = s;
    return isfinite(s);
}

/* Value of an expression in the parameters at p (the regularization terms). */
static bool ff_param_value(const FfProblem* P, Expr* e, const double* p, double* out) {
    MatchEnv* env = env_new();
    for (size_t j = 0; j < P->k; j++) {
        Expr* v = expr_new_real(p[j]);
        env_set(env, P->psym[j]->data.symbol.name, v);
        expr_free(v);
    }
    Expr* r = eval_and_free(replace_bindings(e, env));
    env_free(env);
    if (r && eval_is_inflight_unwind(r)) {             /* a Throw from the user's rfun */
        ff_park_user_unwind(r);
        expr_free(r);
        return false;
    }
    bool ok = r && fit_value_to_double(r, out) && isfinite(*out);
    if (r) expr_free(r);
    return ok;
}

static bool ff_objective(FfProblem* P, const double* p, double* out) {
    double* r = malloc(sizeof(double) * (P->n ? P->n : 1));
    bool ok = ff_eval_model(P, p, r);
    if (ok) for (size_t i = 0; i < P->n; i++) r[i] -= P->y[i];
    double v = 0.0, rg = 0.0;
    if (ok) ok = ff_norm_value(P, r, &v);
    if (ok && P->reg_total) ok = ff_param_value(P, P->reg_total, p, &rg);
    free(r);
    if (ok) *out = v + rg;
    return ok;
}

/* Gradient of the objective: J^T w with w = d normf / d r, plus the gradient
 * of the regularization.  A general normf is differenced. */
static bool ff_objective_grad(FfProblem* P, const double* p, double* g) {
    size_t n = P->n, k = P->k;
    double* f = malloc(sizeof(double) * (n ? n : 1));
    double* J = malloc(sizeof(double) * (n ? n : 1) * k);
    double* w = malloc(sizeof(double) * (n ? n : 1));
    bool ok = ff_eval_model(P, p, f) && ff_eval_jac(P, p, J, n);
    double a = 0.0;
    if (P->fo.norm_alpha) fit_value_to_double(P->fo.norm_alpha, &a);
    FitNormKind nk = P->fo.norm_kind;
    if (ok && (nk == FIT_NORM_OTHER || nk == FIT_NORM_PENALTY || nk == FIT_NORM_INF)) {
        /* d normf / d r_i is not known: difference along J's columns instead,
         * normf(r + h J_j) - normf(r - h J_j) / 2h, which is exact to O(h^2)
         * in the linearised residual. */
        double* rp = malloc(sizeof(double) * (n ? n : 1));
        for (size_t j = 0; j < k && ok; j++) {
            double h = 6.0554544523933395e-06 * (fabs(p[j]) > 1.0 ? fabs(p[j]) : 1.0);
            double vp, vm;
            for (size_t i = 0; i < n; i++) rp[i] = f[i] - P->y[i] + h * J[j * n + i];
            ok = ff_norm_value(P, rp, &vp);
            for (size_t i = 0; i < n; i++) rp[i] = f[i] - P->y[i] - h * J[j * n + i];
            if (ok) ok = ff_norm_value(P, rp, &vm);
            if (ok) g[j] = (vp - vm) / (2.0 * h);
        }
        free(rp);
    } else if (ok) {
        for (size_t i = 0; i < n; i++) {
            double r = f[i] - P->y[i];
            double sg = r > 0.0 ? 1.0 : (r < 0.0 ? -1.0 : 0.0);
            switch (nk) {
                case FIT_NORM_L2:       w[i] = 2.0 * r; break;
                case FIT_NORM_L1:       w[i] = sg; break;
                case FIT_NORM_HUBER:    w[i] = fabs(r) <= a ? 2.0 * r : 2.0 * a * sg; break;
                case FIT_NORM_DEADZONE: w[i] = fabs(r) > a ? sg : 0.0; break;
                default:                w[i] = 0.0;
            }
        }
        for (size_t j = 0; j < k; j++) {
            double s = 0.0;
            for (size_t i = 0; i < n; i++) s += J[j * n + i] * w[i];
            g[j] = s;
        }
    }
    if (ok && P->reg_grad)
        for (size_t j = 0; j < k && ok; j++) {
            double v;
            ok = ff_param_value(P, P->reg_grad[j], p, &v);
            if (ok) g[j] += v;
        }
    free(f); free(J); free(w);
    return ok;
}

/* Read machine parameter values from the opaque builtins' arguments. */
static FfProblem* ff_opaque_args(Expr* res, size_t lead, double** p_out) {
    if (res->type != EXPR_FUNCTION || res->data.function.arg_count < lead) return NULL;
    Expr* ide = res->data.function.args[0];
    if (ide->type != EXPR_INTEGER) return NULL;
    FfProblem* P = ff_lookup(ide->data.integer);
    if (!P || res->data.function.arg_count != lead + P->k) return NULL;
    double* p = malloc(sizeof(double) * (P->k ? P->k : 1));
    for (size_t j = 0; j < P->k; j++) {
        Expr* a = res->data.function.args[lead + j];
        if (a->type == EXPR_REAL) p[j] = a->data.real;
        else if (!(a->type == EXPR_INTEGER || head_is(a, SYM_Rational)) ||
                 !fit_value_to_double(a, &p[j])) { free(p); return NULL; }
    }
    *p_out = p;
    return P;
}

/* Internal`FindFitObjective[id, p1, ..., pk] */
static Expr* builtin_findfit_objective(Expr* res) {
    double* p = NULL;
    FfProblem* P = ff_opaque_args(res, 1, &p);
    if (!P) return NULL;
    double v;
    bool ok = ff_objective(P, p, &v);
    free(p);
    return ok ? expr_new_real(v) : expr_new_symbol(SYM_Indeterminate);
}

/* Internal`FindFitGradient[id, j, p1, ..., pk] -- component j of the gradient;
 * the whole vector is computed once per point and cached. */
static Expr* builtin_findfit_gradient(Expr* res) {
    double* p = NULL;
    FfProblem* P = ff_opaque_args(res, 2, &p);
    if (!P) return NULL;
    Expr* je = res->data.function.args[1];
    if (je->type != EXPR_INTEGER || je->data.integer < 1 || (size_t)je->data.integer > P->k) {
        free(p); return NULL;
    }
    size_t j = (size_t)je->data.integer - 1;
    if (!P->gc_valid || memcmp(P->gc_p, p, sizeof(double) * P->k) != 0) {
        if (!P->gc_p) { P->gc_p = malloc(sizeof(double) * P->k); P->gc_g = malloc(sizeof(double) * P->k); }
        P->gc_valid = ff_objective_grad(P, p, P->gc_g);
        memcpy(P->gc_p, p, sizeof(double) * P->k);
        if (!P->gc_valid) { free(p); return expr_new_symbol(SYM_Indeterminate); }
    }
    free(p);
    return expr_new_real(P->gc_g[j]);
}

/* Find the value of `var` in a {lhs -> v, ...} rule list. */
static Expr* ff_rule_value(const Expr* rules, const Expr* var) {
    for (size_t r = 0; r < ff_len(rules); r++) {
        const Expr* ru = ff_at(rules, r);
        if (head_is(ru, SYM_Rule) && ff_len(ru) == 2 && expr_eq(ff_at(ru, 0), (Expr*)var))
            return ff_at(ru, 1);
    }
    return NULL;
}

/* A head that makes a function kinked or discontinuous. */
static bool ff_has_kink(const Expr* e) {
    if (!e || e->type != EXPR_FUNCTION) return false;
    if (e->data.function.head->type == EXPR_SYMBOL) {
        const char* h = e->data.function.head->data.symbol.name;
        if (h == SYM_Abs || h == SYM_Max || h == SYM_Min || h == SYM_Sign || h == SYM_Clip ||
            h == SYM_Ramp || h == SYM_UnitStep || h == SYM_If || h == SYM_Piecewise ||
            h == SYM_Floor || h == SYM_Ceiling || h == SYM_Round || h == SYM_Which ||
            h == SYM_Switch) return true;
        if (h == SYM_Norm && e->data.function.arg_count == 2) {
            const Expr* q = e->data.function.args[1];
            double qv;
            if (ff_inf_sign(q) || !fit_value_to_double(q, &qv) || qv <= 1.0) return true;
        }
    }
    if (ff_has_kink(e->data.function.head)) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (ff_has_kink(e->data.function.args[i])) return true;
    return false;
}

static bool ff_is_nonsmooth(const FfProblem* P) {
    FitNormKind nk = P->fo.norm_kind;
    if (nk == FIT_NORM_L1 || nk == FIT_NORM_DEADZONE || nk == FIT_NORM_INF) return true;
    /* a user norm function or penalty: by its kinks (Norm[#, 3] and #^4 are
     * smooth and refine at a WorkingPrecision; Abs and Max are not) */
    if ((nk == FIT_NORM_OTHER || nk == FIT_NORM_PENALTY) && ff_has_kink(P->fo.norm_fun)) return true;
    for (size_t i = 0; i < P->fo.nreg; i++)
        if (P->fo.reg[i].kind == FIT_REG_LASSO || P->fo.reg[i].kind == FIT_REG_TOTALVARIATION ||
            P->fo.reg[i].kind == FIT_REG_FUNCTION) return true;
    return false;
}

/* Does the chosen method need derivatives (and so a smooth objective)?
 * Levenberg-Marquardt and every FindMinimum method but the derivative-free
 * ones (Brent, Powell, PrincipalAxis, NelderMead, COBYLA, COBYQA). */
static bool ff_gradient_method(const FfProblem* P) {
    if (P->method == FF_M_LM) return true;
    if (P->method != FF_M_FINDMIN) return false;
    if (!P->method_name || P->method_name->type != EXPR_STRING) return true;
    static const char* const dfree[] = { "Brent", "Powell", "PrincipalAxis", "NelderMead",
                                         "COBYLA", "COBYQA", NULL };
    for (size_t i = 0; dfree[i]; i++)
        if (strcmp(P->method_name->data.string, dfree[i]) == 0) return false;
    return true;
}

/* Is the max-norm fit solved as its epigraph (ff_general_explicit)?  Machine
 * precision, up to 5000 points (2n constraints), a local method or Automatic
 * (NMinimize takes the max-norm objective itself), and no user norm. */
static bool ff_epigraph(const FfProblem* P, long bits) {
    return P->fo.norm_kind == FIT_NORM_INF && bits == 0 && P->n <= 5000 && P->d > 0 &&
           P->method != FF_M_NMIN && (!P->method_name || ff_gradient_method(P));
}

/* A box bound as an Expr: the exact bound when the user wrote one (b <= 1/10
 * must hold at a WorkingPrecision; the double 0.1 does not), else the double. */
static Expr* ff_box_bound(const FmBox* b, bool hi) {
    Expr* x = hi ? b->hi_x : b->lo_x;
    return x ? expr_copy(x) : expr_new_real(hi ? b->hi : b->lo);
}

/* Is parameter j's box passed to the delegate in its variable spec
 * ({p, p0, lo, hi}: FindMinimum's two-sided box)?  The rest of every box is
 * passed as constraints (ff_with_cons): a one-sided bound has no spec form,
 * and NMinimize's {p, lo, hi} is a start region, not a bound. */
static bool ff_box_in_spec(const FfProblem* P, size_t j, bool nmin) {
    return !nmin && P->boxes && P->boxes[j].has_lo && P->boxes[j].has_hi;
}

/* The objective's first argument: obj, or {obj, cons...}, where cons are the
 * user's constraints plus the box bounds the variable specs do not carry
 * (ff_box_only moved single-parameter bounds into P->boxes for the LM arm;
 * every other arm must still honour them). */
static Expr* ff_with_cons(const FfProblem* P, Expr* obj, bool nmin, Expr* xcons) {
    size_t nc = !P->cons ? 0 : ff_is_list(P->cons) ? ff_len(P->cons) : 1;
    size_t nx = xcons ? ff_len(xcons) : 0;
    size_t nb = 0;
    if (P->boxes)
        for (size_t j = 0; j < P->k; j++)
            if (!ff_box_in_spec(P, j, nmin)) nb += (size_t)P->boxes[j].has_lo + (size_t)P->boxes[j].has_hi;
    if (nc + nb + nx == 0) { if (xcons) expr_free(xcons); return obj; }
    Expr** el = malloc(sizeof(Expr*) * (nc + nb + nx + 1));
    size_t m = 0;
    el[m++] = obj;
    for (size_t i = 0; i < nc; i++)
        el[m++] = expr_copy(ff_is_list(P->cons) ? ff_at(P->cons, i) : P->cons);
    if (nb)
        for (size_t j = 0; j < P->k; j++) {
            if (ff_box_in_spec(P, j, nmin)) continue;
            const FmBox* b = &P->boxes[j];
            if (b->has_lo) el[m++] = ff_fn2(SYM_GreaterEqual, expr_copy(P->porig[j]), ff_box_bound(b, false));
            if (b->has_hi) el[m++] = ff_fn2(SYM_LessEqual, expr_copy(P->porig[j]), ff_box_bound(b, true));
        }
    for (size_t i = 0; i < nx; i++) el[m++] = expr_copy(ff_at(xcons, i));
    if (xcons) expr_free(xcons);
    Expr* l = ff_list_take(el, m);
    free(el);
    return l;
}

static Expr* ff_rule(const char* name, Expr* v) {
    return ff_fn2(SYM_Rule, expr_new_symbol(name), v);
}

/* Solve through FindMinimum or NMinimize.  `objective` (consumed) is the
 * objective expression in the user's parameters; `grad` (consumed, may be
 * NULL) a Gradient list.  `wp` > 0: at that working precision.  On success
 * the values come back in vals[] (owned Exprs, parameter order). */
static bool ff_delegate(FfProblem* P, Expr* objective, Expr* grad, const double* p,
                        long wp, Expr** vals, Expr* xspec, Expr* xcons) {
    size_t k = P->k;
    Expr** opts = malloc(sizeof(Expr*) * (P->nfm_opts + 8));
    size_t no = 0;
    bool nmin = P->method == FF_M_NMIN;
    Expr** specs = malloc(sizeof(Expr*) * (k + 1));
    for (size_t j = 0; j < k; j++) {
        bool box2 = P->boxes && P->boxes[j].has_lo && P->boxes[j].has_hi;
        if (nmin) {
            /* a two-sided box is also NMinimize's start region */
            specs[j] = box2 ? ff_list_take((Expr*[]){ expr_copy(P->porig[j]),
                                expr_new_real(P->boxes[j].lo), expr_new_real(P->boxes[j].hi) }, 3)
                            : expr_copy(P->porig[j]);
        } else if (ff_box_in_spec(P, j, nmin)) {
            Expr* x0 = ff_start_value(p[j], wp);
            specs[j] = ff_list_take((Expr*[]){ expr_copy(P->porig[j]), x0,
                                ff_box_bound(&P->boxes[j], false), ff_box_bound(&P->boxes[j], true) }, 4);
        } else {
            Expr* x0 = ff_start_value(p[j], wp);
            specs[j] = ff_list_take((Expr*[]){ expr_copy(P->porig[j]), x0 }, 2);
        }
    }
    if (xspec) specs[k] = xspec;           /* an auxiliary variable (the epigraph's t) */
    Expr* speclist = ff_list_take(specs, k + (xspec ? 1 : 0));
    free(specs);

    for (size_t i = 0; i < P->nfm_opts; i++) opts[no++] = expr_copy(P->fm_opts[i]);
    if (wp > 0)
        opts[no++] = ff_rule(SYM_WorkingPrecision, expr_new_real(numeric_bits_to_digits(wp)));
    if (nmin) {
        if (P->nmin_sub) opts[no++] = ff_rule(SYM_Method, expr_copy(P->nmin_sub));
    } else {
        if (P->method_name) opts[no++] = ff_rule(SYM_Method, expr_copy(P->method_name));
        if (grad) { opts[no++] = ff_rule(SYM_Gradient, grad); grad = NULL; }
    }
    if (grad) expr_free(grad);

    Expr** cargs = malloc(sizeof(Expr*) * (no + 2));
    cargs[0] = ff_with_cons(P, objective, nmin, xcons);
    cargs[1] = speclist;
    for (size_t i = 0; i < no; i++) cargs[2 + i] = opts[i];
    free(opts);
    Expr* call = expr_new_function(expr_new_symbol(nmin ? SYM_NMinimize : SYM_FindMinimum),
                                   cargs, no + 2);
    free(cargs);
    Expr* r = nmin ? nm_minimize_driver(call, FF) : findmin_driver_named(call, FF);
    expr_free(call);
    bool ok = r && ff_is_list(r) && ff_len(r) == 2 && ff_is_list(ff_at(r, 1));
    for (size_t j = 0; j < k && ok; j++) {
        Expr* v = ff_rule_value(ff_at(r, 1), P->porig[j]);
        if (!v || !expr_is_numeric_quantity(v)) { ok = false; break; }
        vals[j] = expr_copy(v);
    }
    if (!ok) for (size_t j = 0; j < k; j++) { if (vals[j]) { expr_free(vals[j]); vals[j] = NULL; } }
    if (r) expr_free(r);
    return ok;
}

/* The machine-precision opaque objective and its gradient, in the user's
 * parameters. */
static Expr* ff_opaque_call(const FfProblem* P, const char* head, int64_t comp) {
    size_t lead = comp > 0 ? 2 : 1;
    Expr** el = malloc(sizeof(Expr*) * (P->k + lead));
    el[0] = expr_new_integer(P->id);
    if (comp > 0) el[1] = expr_new_integer(comp);
    for (size_t j = 0; j < P->k; j++) el[lead + j] = expr_copy(P->porig[j]);
    Expr* c = expr_new_function(expr_new_symbol(head), el, P->k + lead);
    free(el);
    return c;
}

static bool ff_solve_general(FfProblem* P, double* p) {
    size_t k = P->k;
    Expr** av = malloc(sizeof(Expr*) * (k ? k : 1));
    for (size_t j = 0; j < k; j++) av[j] = expr_copy(P->psym[j]);
    Expr* avec = ff_list_take(av, k);
    free(av);
    P->reg_total = fit_reg_total_expr(avec, &P->fo);
    expr_free(avec);
    if (P->reg_total) {
        Expr* rt = eval_and_free(expr_copy(P->reg_total));
        expr_free(P->reg_total);
        P->reg_total = rt;
        P->reg_grad = fm_compute_gradient(P->reg_total, P->psym, k);
    }
    Expr* obj = ff_opaque_call(P, "Internal`FindFitObjective", 0);
    Expr* grad = NULL;
    if (P->method != FF_M_NMIN) {
        Expr** g = malloc(sizeof(Expr*) * (k ? k : 1));
        for (size_t j = 0; j < k; j++) g[j] = ff_opaque_call(P, "Internal`FindFitGradient", (int64_t)j + 1);
        grad = ff_list_take(g, k);
        free(g);
    }
    Expr** vals = calloc(k ? k : 1, sizeof(Expr*));
    /* The monitors are FindMinimum's to fire now (it binds the parameters). */
    Expr* em = P->evalmon; Expr* sm = P->stepmon;
    P->evalmon = P->stepmon = NULL;
    bool ok = ff_delegate(P, obj, grad, p, 0, vals, NULL, NULL);
    P->evalmon = em; P->stepmon = sm;
    for (size_t j = 0; j < k && ok; j++) ok = fit_value_to_double(vals[j], &p[j]);
    ff_free_exprs(vals, k);
    return ok;
}

/* Arm 3 on the EXPLICIT objective normf[model(X) - Y] + reg over the data
 * as Lists: at a working precision (bits > 0, FindMinimum's
 * arbitrary-precision path, started from the machine answer), or at machine
 * precision for a method that differentiates the objective twice (Newton),
 * which the opaque objective cannot be. */
/* Gaussian elimination with partial pivoting on the d x d system K x = rhs
 * (row-major, both destroyed). */
static bool ff_gauss(double* K, double* rhs, size_t d, double* x) {
    for (size_t c = 0; c < d; c++) {
        size_t piv = c;
        for (size_t r = c + 1; r < d; r++) if (fabs(K[r * d + c]) > fabs(K[piv * d + c])) piv = r;
        if (K[piv * d + c] == 0.0) return false;
        if (piv != c) {
            for (size_t t = 0; t < d; t++) { double u = K[c * d + t]; K[c * d + t] = K[piv * d + t]; K[piv * d + t] = u; }
            double u = rhs[c]; rhs[c] = rhs[piv]; rhs[piv] = u;
        }
        for (size_t r = c + 1; r < d; r++) {
            double f = K[r * d + c] / K[c * d + c];
            for (size_t t = c; t < d; t++) K[r * d + t] -= f * K[c * d + t];
            rhs[r] -= f * rhs[c];
        }
    }
    for (size_t i = d; i-- > 0; ) {
        double v = rhs[i];
        for (size_t t = i + 1; t < d; t++) v -= K[i * d + t] * x[t];
        x[i] = v / K[i * d + i];
    }
    return true;
}

/* The max-norm fit's exact finish (Remez): at a minimax optimum k + 1
 * residuals equioscillate, r_i = s_i h.  Newton on those k + 1 equations in
 * (p, h), the set the k + 1 largest |r_i| with their signs, kept while the
 * maximum residual falls.  Unregularized and unconstrained only (the
 * equations are those of max |r| alone). */
static void ff_minimax_polish(FfProblem* P, double* p) {
    size_t n = P->n, k = P->k, d = k + 1;
    if (n < d || P->fo.nreg || P->cons || P->boxes) return;
    double* m  = malloc(sizeof(double) * n);
    double* J  = malloc(sizeof(double) * n * k);
    double* K  = malloc(sizeof(double) * d * d);
    double* rh = malloc(sizeof(double) * d);
    double* sol = malloc(sizeof(double) * d);
    double* q  = malloc(sizeof(double) * k);
    size_t* E  = malloc(sizeof(size_t) * d);
    Expr* em = P->evalmon; P->evalmon = NULL;
    double fmax_cur = INFINITY;
    if (ff_eval_model(P, p, m)) {
        fmax_cur = 0.0;
        for (size_t i = 0; i < n; i++) fmax_cur = fmax(fmax_cur, fabs(m[i] - P->y[i]));
    }
    for (int it = 0; it < 30 && isfinite(fmax_cur); it++) {
        if (!ff_eval_model(P, p, m) || !ff_eval_jac(P, p, J, n)) break;
        /* the k + 1 largest |r| */
        for (size_t e = 0; e < d; e++) E[e] = n;
        for (size_t i = 0; i < n; i++) {
            double a = fabs(m[i] - P->y[i]);
            size_t pos = d;
            while (pos > 0 && (E[pos - 1] == n || fabs(m[E[pos - 1]] - P->y[E[pos - 1]]) < a)) pos--;
            if (pos < d) {
                for (size_t e = d - 1; e > pos; e--) E[e] = E[e - 1];
                E[pos] = i;
            }
        }
        for (size_t e = 0; e < d; e++) {
            size_t i = E[e];
            double r = m[i] - P->y[i];
            double sgn = r >= 0.0 ? 1.0 : -1.0;
            for (size_t j = 0; j < k; j++) K[e * d + j] = J[j * n + i];
            K[e * d + k] = -sgn;
            rh[e] = -r;
        }
        if (!ff_gauss(K, rh, d, sol)) break;
        for (size_t j = 0; j < k; j++) q[j] = p[j] + sol[j];
        if (!ff_eval_model(P, q, m)) break;
        double fq = 0.0;
        for (size_t i = 0; i < n; i++) fq = fmax(fq, fabs(m[i] - P->y[i]));
        if (!(fq < fmax_cur)) break;
        bool small = true;
        for (size_t j = 0; j < k; j++)
            if (fabs(sol[j]) > 1e-15 * (fabs(p[j]) + 1e-300)) small = false;
        memcpy(p, q, sizeof(double) * k);
        fmax_cur = fq;
        if (small) break;
    }
    P->evalmon = em;
    free(m); free(J); free(K); free(rh); free(sol); free(q); free(E);
}

static bool ff_general_explicit(FfProblem* P, const double* p, long bits, Expr** vals) {
    Expr** xs = NULL; Expr* ys = NULL;
    ff_data_lists(P, bits, &xs, &ys);
    MatchEnv* env = env_new();
    for (size_t c = 0; c < P->d; c++) env_set(env, P->vsym[c]->data.symbol.name, xs[c]);
    Expr* mu = P->vindexed ? nm_subst(P->model_user, P->vorig, P->vsym, P->d) : NULL;
    Expr* fx = replace_bindings(mu ? mu : P->model_user, env);
    if (mu) expr_free(mu);
    env_free(env);
    Expr* r = ff_fn2(SYM_Plus, fx, ff_fn2(SYM_Times, expr_new_integer(-1), ys));
    Expr** av = malloc(sizeof(Expr*) * (P->k ? P->k : 1));
    for (size_t j = 0; j < P->k; j++) av[j] = expr_copy(P->porig[j]);
    Expr* avec = ff_list_take(av, P->k);
    free(av);
    Expr* xspec = NULL; Expr* xcons = NULL;
    Expr* obj = NULL;
    if (ff_epigraph(P, bits)) {
        /* max-norm: min t + reg(p) subject to -t <= r_i(p) <= t, a smooth
         * problem in (p, t) -- the max-norm objective's kinks stopped every
         * search 0.16% above the optimum with a Tikhonov term */
        Expr* rv = eval_and_free(expr_copy(r));
        double* mv = malloc(sizeof(double) * (P->n ? P->n : 1));
        Expr* em0 = P->evalmon; P->evalmon = NULL;
        bool okm = ff_eval_model(P, p, mv);
        P->evalmon = em0;
        if (okm && ff_is_list(rv) && ff_len(rv) == P->n) {
            double t0 = 0.0;
            for (size_t i = 0; i < P->n; i++) t0 = fmax(t0, fabs(mv[i] - P->y[i]));
            Expr* tsym = ff_internal_symbol('e', (size_t)g_ff_nactive, 0);
            Expr** cl = malloc(sizeof(Expr*) * 2 * P->n);
            for (size_t i = 0; i < P->n; i++) {
                cl[2 * i] = ff_fn2(SYM_LessEqual, expr_copy(ff_at(rv, i)), expr_copy(tsym));
                cl[2 * i + 1] = ff_fn2(SYM_LessEqual,
                    ff_fn2(SYM_Times, expr_new_integer(-1), expr_copy(ff_at(rv, i))), expr_copy(tsym));
            }
            xcons = ff_list_take(cl, 2 * P->n);
            free(cl);
            Expr* reg = fit_reg_total_expr(avec, &P->fo);
            obj = reg ? ff_fn2(SYM_Plus, expr_copy(tsym), reg) : expr_copy(tsym);
            xspec = ff_list_take((Expr*[]){ tsym, expr_new_real(t0) }, 2);
            expr_free(r);
        }
        free(mv);
        expr_free(rv);
    }
    if (!obj) obj = fit_objective_expr(r, avec, &P->fo);
    expr_free(avec);
    ff_free_exprs(xs, P->d);
    Expr* em = P->evalmon; Expr* sm = P->stepmon;
    P->evalmon = P->stepmon = NULL;
    /* the epigraph's constraints are FindFit's own (always feasible): with
     * none of the user's, its messages are not the user's either -- the
     * minimax polish then finishes */
    bool saved_q = g_fm_quiet;
    if (xspec && !P->cons && !P->boxes) g_fm_quiet = true;
    bool ok = ff_delegate(P, obj, NULL, p, bits, vals, xspec, xcons);
    g_fm_quiet = saved_q;
    P->evalmon = em; P->stepmon = sm;
    return ok;
}

/* ---- constraints ---- */

/* Every symbol of the constraints is a parameter or a system symbol (Pi,
 * True, ...): a constraint in another symbol -- the variable, or a typo --
 * cannot be satisfied by choosing parameters. */
static bool ff_cons_symbols_ok(const FfProblem* P, const Expr* e) {
    if (!e) return true;
    if (e->type == EXPR_SYMBOL) {
        for (size_t j = 0; j < P->k; j++)
            if (P->psym[j]->data.symbol.name == e->data.symbol.name) return true;
        SymbolDef* d = symtab_lookup(e->data.symbol.name);
        return d && (d->attributes & ATTR_PROTECTED);
    }
    if (e->type != EXPR_FUNCTION) return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)   /* heads are functions */
        if (!ff_cons_symbols_ok(P, e->data.function.args[i])) return false;
    return true;
}

static long ff_param_index(const FfProblem* P, const Expr* e) {
    if (!e || e->type != EXPR_SYMBOL) return -1;
    for (size_t j = 0; j < P->k; j++)
        if (P->psym[j]->data.symbol.name == e->data.symbol.name) return (long)j;
    return -1;
}

/* Record one bound p >= v (lower) or p <= v (upper) with the exact value. */
static bool ff_add_bound(FfProblem* P, FmBox* bx, Expr** lo, Expr** hi, size_t j,
                         const Expr* v, bool lower) {
    double d;
    if (!expr_is_numeric_quantity(v) || !fit_value_to_double(v, &d)) return false;
    if (lower) {
        if (!bx[j].has_lo || d > bx[j].lo) {
            bx[j].has_lo = true; bx[j].lo = d;
            if (lo[j]) expr_free(lo[j]);
            lo[j] = expr_copy((Expr*)v);
        }
    } else {
        if (!bx[j].has_hi || d < bx[j].hi) {
            bx[j].has_hi = true; bx[j].hi = d;
            if (hi[j]) expr_free(hi[j]);
            hi[j] = expr_copy((Expr*)v);
        }
    }
    (void)P;
    return true;
}

/* One comparison a OP b with OP one of < <= > >=: a parameter on one side, a
 * number on the other. */
static bool ff_pair_bound(FfProblem* P, FmBox* bx, Expr** lo, Expr** hi,
                          const Expr* a, const char* op, const Expr* b) {
    bool less = op == SYM_Less || op == SYM_LessEqual;
    bool greater = op == SYM_Greater || op == SYM_GreaterEqual;
    if (!less && !greater) return false;
    long ja = ff_param_index(P, a), jb = ff_param_index(P, b);
    if (ja >= 0 && jb < 0) return ff_add_bound(P, bx, lo, hi, (size_t)ja, b, greater);  /* p < v: upper */
    if (jb >= 0 && ja < 0) return ff_add_bound(P, bx, lo, hi, (size_t)jb, a, less);     /* v < p: lower */
    return false;
}

/* The constraints, if they are all simple bounds on single parameters
 * (p < v, v <= p <= w, conjunctions and lists of those): their box with the
 * EXACT bound values.  Such a fit stays in the least-squares arm with exact
 * projection -- FindMinimum's one-variable path ignored bounds -- and the
 * working-precision refinement clamps at the bound's own value (b <= 1/10
 * held only to the double 0.1).  False (nothing changed) otherwise. */
static bool ff_box_only(FfProblem* P, const Expr* cons) {
    size_t k = P->k;
    FmBox* bx = calloc(k, sizeof(FmBox));
    Expr** lo = calloc(k, sizeof(Expr*));
    Expr** hi = calloc(k, sizeof(Expr*));
    if (P->boxes) memcpy(bx, P->boxes, sizeof(FmBox) * k);
    for (size_t j = 0; j < k; j++) {
        if (P->blo[j]) lo[j] = expr_copy(P->blo[j]);
        if (P->bhi[j]) hi[j] = expr_copy(P->bhi[j]);
    }
    /* flatten List / And into conjuncts */
    const Expr* stack[256];
    size_t sp = 0;
    bool ok = true;
    stack[sp++] = cons;
    while (sp && ok) {
        const Expr* c = stack[--sp];
        if ((ff_is_list(c) || head_is(c, SYM_And)) && sp + ff_len(c) < 256) {
            for (size_t i = 0; i < ff_len(c); i++) stack[sp++] = ff_at(c, i);
            continue;
        }
        if (c->type != EXPR_FUNCTION || c->data.function.head->type != EXPR_SYMBOL) { ok = false; break; }
        const char* h = c->data.function.head->data.symbol.name;
        size_t na = c->data.function.arg_count;
        if (h == SYM_Inequality) {          /* Inequality[a, op, b, op, c, ...] */
            if (na < 3 || na % 2 == 0) { ok = false; break; }
            for (size_t i = 0; i + 2 < na && ok; i += 2) {
                const Expr* opx = ff_at(c, i + 1);
                ok = opx->type == EXPR_SYMBOL &&
                     ff_pair_bound(P, bx, lo, hi, ff_at(c, i), opx->data.symbol.name, ff_at(c, i + 2));
            }
        } else if (na >= 2) {              /* Less[a, b, c] chains */
            for (size_t i = 0; i + 1 < na && ok; i++)
                ok = ff_pair_bound(P, bx, lo, hi, ff_at(c, i), h, ff_at(c, i + 1));
        } else ok = false;
    }
    for (size_t j = 0; j < k && ok; j++)
        if (bx[j].has_lo && bx[j].has_hi && bx[j].lo > bx[j].hi) ok = false;
    if (!ok) { free(bx); ff_free_exprs(lo, k); ff_free_exprs(hi, k); return false; }
    free(P->boxes);
    P->boxes = bx;
    ff_free_exprs(P->blo, k); P->blo = lo;
    ff_free_exprs(P->bhi, k); P->bhi = hi;
    return true;
}

/* ================================================================== *
 *  Properties                                                         *
 * ================================================================== */

static const char* const FF_PROP_NAMES[] = {
    "BestFitParameters", "BestFit", "Function", "Coordinates", "Response",
    "PredictedResponse", "FitResiduals"
};
#define FF_NPROP 7

/* The predicted response at the answer: machine values when the answer is
 * machine, else the model evaluated at the MPFR values. */
static Expr* ff_predicted(FfProblem* P, Expr* const* vals, bool mp, const double* p) {
#ifdef USE_MPFR
    if (P->wp_bits < 0 && vals) {        /* exact (WorkingPrecision -> Infinity) */
        Expr** xs = NULL; Expr* ys = NULL;
        ff_data_lists(P, -1, &xs, &ys);
        Expr* f = ff_mpfr_column(P, P->model, vals, xs);
        ff_free_exprs(xs, P->d);
        expr_free(ys);
        if (f) return f;
    }
#endif
#ifdef USE_MPFR
    if (mp) {
        long bits = 0;
        for (size_t j = 0; j < P->k; j++) {
            long b = fit_data_mpfr_bits(vals[j]);
            if (b > bits) bits = b;
        }
        if (bits > 0) {
            Expr** xs = NULL; Expr* ys = NULL;
            ff_data_lists(P, bits, &xs, &ys);
            Expr* f = ff_mpfr_column(P, P->model, vals, xs);
            ff_free_exprs(xs, P->d);
            expr_free(ys);
            if (f) return f;
        }
    }
#else
    (void)vals; (void)mp;
#endif
    double* f = malloc(sizeof(double) * (P->n ? P->n : 1));
    Expr* save = P->evalmon; P->evalmon = NULL;
    bool ok = ff_eval_model(P, p, f);
    P->evalmon = save;
    Expr* out = ok ? fit_vector_like(P->data, f, P->n) : NULL;
    free(f);
    return out;
}

static Expr* ff_prop(FfProblem* P, int which, Expr* rules, Expr* const* vals, bool mp,
                     const double* p) {
    switch (which) {
        case 0: return expr_copy(rules);
        case 1:
        case 2: {
            Expr* bf = eval_and_free(ff_fn2(SYM_ReplaceAll, expr_copy(P->model_user), expr_copy(rules)));
            if (which == 1) return bf;
            Expr* vl = ff_vars_list(P);
            return ff_fn2(SYM_Function, vl, bf);
        }
        case 3: return fit_data_coordinates(P->data);
        case 4: return fit_data_response(P->data);
        case 5: return ff_predicted(P, vals, mp, p);
        case 6: {       /* fitted - observed, as Fit's (the reference's Fit convention) */
            Expr* pr = ff_predicted(P, vals, mp, p);
            if (!pr) return NULL;
            return eval_and_free(ff_fn2(SYM_Plus, pr,
                                        ff_fn2(SYM_Times, expr_new_integer(-1), fit_data_response(P->data))));
        }
        default: return NULL;
    }
}

/* ================================================================== *
 *  Argument parsing                                                   *
 * ================================================================== */

/* Method -> Automatic | "LevenbergMarquardt" | NMinimize | "NMinimize" |
 * {"NMinimize", subopts...} | a FindMinimum method name. */
static bool ff_parse_method(FfProblem* P, Expr* v) {
    if (v->type == EXPR_SYMBOL && v->data.symbol.name == SYM_Automatic) { P->method = FF_M_AUTO; return true; }
    if (v->type == EXPR_SYMBOL && v->data.symbol.name == SYM_NMinimize) { P->method = FF_M_NMIN; return true; }
    Expr* name = v;
    Expr* sub = NULL;
    if (ff_is_list(v) && ff_len(v) >= 1) {
        name = ff_at(v, 0);
        if (ff_len(v) > 1) sub = v;
    }
    if (name->type == EXPR_SYMBOL && name->data.symbol.name == SYM_NMinimize) {
        P->method = FF_M_NMIN;
    } else if (name->type == EXPR_STRING) {
        const char* s = name->data.string;
        if (strcmp(s, "LevenbergMarquardt") == 0 || strcmp(s, "GaussNewton") == 0) {
            P->method = FF_M_LM; return true;
        }
        if (strcmp(s, "NMinimize") == 0) P->method = FF_M_NMIN;
        else {
            /* Validate against FindMinimum's own method table. */
            FmOpts probe;
            memset(&probe, 0, sizeof probe);
            Expr* rule = ff_fn2(SYM_Rule, expr_new_symbol(SYM_Method), expr_copy(name));
            g_fm_name = FF;
            bool ok = fm_apply_option(rule, &probe);
            expr_free(rule);
            if (!ok) return false;
            P->method = FF_M_FINDMIN;
            P->method_name = name;
            return true;
        }
    } else {
        ff_msg("bdmtd", "Value of option Method is not Automatic, "
                    "\"LevenbergMarquardt\", NMinimize, or a FindMinimum method.");
        return false;
    }
    /* NMinimize: {"NMinimize", Method -> m} passes m on. */
    if (sub) {
        for (size_t i = 1; i < ff_len(sub); i++) {
            Expr* o = ff_at(sub, i);
            if (ff_is_rule(o) && ff_at(o, 0)->data.symbol.name == SYM_Method) P->nmin_sub = ff_at(o, 1);
        }
    }
    return true;
}

/* Parameter specs into porig / p0 / boxes.  Returns k or 0 (with a message). */
static size_t ff_parse_pars(FfProblem* P, Expr* pars, double** p0_out) {
    Expr** items;
    size_t m;
    Expr* single[1];
    /* A list is a list of parameters, each p or {p, p0, ...}: {a, 1} is the
     * two "parameters" a and 1, and 1 is FindFit::ivar, as in the reference
     * (it was read as a single spec, a starting at 1). */
    if (ff_is_list(pars)) { items = pars->data.function.args; m = ff_len(pars); }
    else { single[0] = pars; items = single; m = 1; }
    if (m == 0) { ff_msg("fitp", "The parameter list is empty."); return 0; }
    P->porig = calloc(m, sizeof(Expr*));
    P->blo = calloc(m, sizeof(Expr*));
    P->bhi = calloc(m, sizeof(Expr*));
    double* p0 = malloc(sizeof(double) * m);
    FmBox* boxes = calloc(m, sizeof(FmBox));
    bool any_box = false;
    for (size_t j = 0; j < m; j++) {
        Expr *var, *x0, *x1, *lo, *hi;
        FmSpecKind kd = fm_parse_var_spec(items[j], &var, &x0, &x1, &lo, &hi);
        bool ok = kd != FM_SPEC_BAD && var && fm_is_var_atom(var);
        /* a parameter is a free symbol (or an indexed v[k]): not Pi, E, or a
         * symbol holding a value (it gave D::ivar) */
        if (ok && var->type == EXPR_SYMBOL && !fm_symbol_is_free(var)) ok = false;
        p0[j] = 1.0;
        if (ok && x0 && !fit_value_to_double(x0, &p0[j])) ok = false;
        if (ok && kd == FM_SPEC_BRACKET) {
            /* {p, p0, lo, hi}: either bound may be -Infinity / Infinity */
            double l = 0.0, h = 0.0;
            int il = ff_inf_sign(lo), ih = ff_inf_sign(hi);
            bool okl = il < 0 || (il == 0 && fit_value_to_double(lo, &l));
            bool okh = ih > 0 || (ih == 0 && fit_value_to_double(hi, &h));
            if (il > 0 || ih < 0 || !okl || !okh || (il == 0 && ih == 0 && l > h)) ok = false;
            else {
                if (il == 0) { boxes[j].has_lo = true; boxes[j].lo = l; P->blo[j] = expr_copy(lo); }
                if (ih == 0) { boxes[j].has_hi = true; boxes[j].hi = h; P->bhi[j] = expr_copy(hi); }
                if (boxes[j].has_lo || boxes[j].has_hi) any_box = true;
            }
        }
        if (x0) expr_free(x0);
        if (x1) expr_free(x1);
        if (lo) expr_free(lo);
        if (hi) expr_free(hi);
        if (!ok) {
            char* t = expr_to_string(items[j]);
            if (!ff_is_list(items[j]))       /* Pi, 3, f[x]: the reference's ivar */
                ff_msg("ivar", "%s is not a valid variable.", t ? t : "?");
            else
                ff_msg("fitp", "%s is not a valid parameter specification.", t ? t : "?");
            free(t);
            P->k = j;
            free(p0); free(boxes);
            return 0;
        }
        P->porig[j] = expr_copy(var);   /* fm_parse_var_spec's var is BORROWED */
    }
    for (size_t j = 0; j < m; j++)
        for (size_t q = 0; q < j; q++)
            if (expr_eq(P->porig[j], P->porig[q])) {
                char* t = expr_to_string(P->porig[j]);
                ff_msg("fitp", "The parameter %s is given more than once.", t ? t : "?");
                free(t);
                P->k = m;
                free(p0); free(boxes);
                return 0;
            }
    P->k = m;
    if (any_box) P->boxes = boxes; else free(boxes);
    *p0_out = p0;
    return m;
}

/* ================================================================== *
 *  The builtin                                                        *
 * ================================================================== */

/* Does e hold a Complex number? */
static bool ff_has_complex(const Expr* e) {
    if (!e) return false;
    if (is_ndarray(e)) return ndt_is_complex(e->data.ndarray.dtype);
    if (e->type != EXPR_FUNCTION) return false;
    if (e->data.function.head->type == EXPR_SYMBOL && e->data.function.head->data.symbol.name == SYM_Complex)
        return true;
    for (size_t i = 0; i < e->data.function.arg_count; i++)
        if (ff_has_complex(e->data.function.args[i])) return true;
    return false;
}

/* Complex data and a model linear in the parameters: Fit's least squares,
 * which takes complex responses (the reference fits a + b x to complex data
 * with complex a, b).  No constraints, options or properties; parameters plain
 * symbols (or {p, p0}).  NULL (no message) when the form is not this one. */
static Expr* ff_complex_linear(Expr* data, Expr* model, Expr* pars, Expr* vars) {
    if (ff_is_list(model)) return NULL;                      /* constraints */
    size_t k = ff_is_list(pars) ? ff_len(pars) : 1;
    if (k == 0) return NULL;
    Expr** ps = malloc(sizeof(Expr*) * k);
    for (size_t j = 0; j < k; j++) {
        Expr* q = ff_is_list(pars) ? ff_at(pars, j) : pars;
        if (ff_is_list(q) && ff_len(q) >= 1) q = ff_at(q, 0);
        if (q->type != EXPR_SYMBOL) { free(ps); return NULL; }
        ps[j] = q;
    }
    Expr** dm = calloc(k, sizeof(Expr*));
    bool linear = true;
    for (size_t j = 0; j < k && linear; j++) {
        dm[j] = eval_and_free(ff_fn2(SYM_D, expr_copy(model), expr_copy(ps[j])));
        for (size_t q = 0; q < k && linear; q++)
            if (!dm[j] || ff_contains_sym(dm[j], ps[q]->data.symbol.name)) linear = false;
    }
    Expr* out = NULL;
    if (linear) {
        MatchEnv* env = env_new();
        Expr* zero = expr_new_integer(0);
        for (size_t j = 0; j < k; j++) env_set(env, ps[j]->data.symbol.name, zero);
        expr_free(zero);
        Expr* f0 = eval_and_free(replace_bindings(model, env));
        env_free(env);
        bool z = f0->type == EXPR_INTEGER && f0->data.integer == 0;
        FitOpts fo; fit_opts_init(&fo);
        Expr* vl = ff_is_list(vars) ? expr_copy(vars) : ff_list_take((Expr*[]){ expr_copy(vars) }, 1);
        Expr* c = fit_coefficients(data, dm, k, vl, z ? NULL : f0, &fo, FF, NULL, NULL);
        expr_free(vl);
        expr_free(f0);
        if (c && ff_is_list(c) && ff_len(c) == k) {
            Expr** rl = malloc(sizeof(Expr*) * k);
            for (size_t j = 0; j < k; j++) rl[j] = ff_fn2(SYM_Rule, expr_copy(ps[j]), expr_copy(ff_at(c, j)));
            out = ff_list_take(rl, k);
            free(rl);
        }
        if (c) expr_free(c);
    }
    ff_free_exprs(dm, k);
    free(ps);
    return out;
}

Expr* builtin_findfit(Expr* res) {
    if (res->type != EXPR_FUNCTION) return NULL;
    Expr** args = res->data.function.args;
    size_t argc = res->data.function.arg_count;
    size_t npos = argc;
    while (npos > 0 && ff_is_rule(args[npos - 1])) npos--;
    if (npos < 4 || npos > 5) {
        if (npos > 5) {
            char* t = expr_to_string(args[5]);
            ff_msg("nonopt", "Options expected (instead of %s) beyond position 5 in "
                        "FindFit. An option must be a rule or a list of rules.", t ? t : "?");
            free(t);
        } else {
            ff_msg("argrx", "FindFit called with %zu arguments; 4 or 5 arguments "
                        "are expected.", npos);
        }
        return NULL;
    }
    Expr* data = args[0];
    Expr* exprspec = args[1];
    Expr* pars = args[2];
    Expr* vars = args[3];
    Expr* prop = npos == 5 ? args[4] : NULL;

    if (!prop && npos == argc && ff_has_complex(data)) {
        Expr* cl = ff_complex_linear(data, exprspec, pars, vars);
        if (cl) return cl;
    }

    int pidx[FF_NPROP * 4]; size_t npidx = 0; bool plisted = false;
    if (prop) {
        bool strs = prop->type == EXPR_STRING;
        if (ff_is_list(prop)) { strs = ff_len(prop) > 0;
            for (size_t i = 0; i < ff_len(prop); i++) strs = strs && ff_at(prop, i)->type == EXPR_STRING; }
        if (!strs) {
            char* t = expr_to_string(prop);
            ff_msg("nonopt", "Options expected (instead of %s) beyond position 4 in "
                        "FindFit. An option must be a rule or a list of rules.", t ? t : "?");
            free(t);
            return NULL;
        }
        if (!fit_parse_props(FF, prop, FF_PROP_NAMES, FF_NPROP, pidx,
                             sizeof pidx / sizeof pidx[0], &npidx, &plisted))
            return NULL;
    }

    FfProblem* P = calloc(1, sizeof(FfProblem));
    P->data = data;
    P->id = g_ff_next_id++;
    fit_opts_init(&P->fo);
    P->maxit = FF_DEFAULT_MAXIT;
    P->fm_opts = malloc(sizeof(Expr*) * (argc ? argc : 1));
    double ag = -1.0, pg = -1.0;
    double* p = NULL;
    Expr* out = NULL;
    Expr** vals = NULL;
    Expr* lin_coeffs = NULL;
    const char* saved_name = g_fm_name;
    g_fm_name = FF;

    /* ---- options ---- */
    for (size_t i = npos; i < argc; i++) {
        Expr* o = args[i];
        const char* nm = ff_at(o, 0)->data.symbol.name;
        Expr* v = ff_at(o, 1);
        if (fit_is_fit_option(o)) {
            if (!fit_apply_option(FF, o, &P->fo)) goto fail;
        } else if (nm == SYM_Method) {
            if (!ff_parse_method(P, v)) goto fail;
        } else if (nm == SYM_MaxIterations) {
            if (v->type == EXPR_SYMBOL && v->data.symbol.name == SYM_Automatic) continue;
            if (ff_inf_sign(v) > 0) {             /* no iteration limit */
                P->maxit = INT64_C(1000000000);
                if (P->maxit_rule) expr_free(P->maxit_rule);
                P->maxit_rule = ff_fn2(SYM_Rule, expr_new_symbol(SYM_MaxIterations),
                                       expr_new_integer(P->maxit));
                P->fm_opts[P->nfm_opts++] = P->maxit_rule;
                continue;
            }
            if (v->type != EXPR_INTEGER || v->data.integer <= 0) {
                ff_msg("ioppm", "Value of option MaxIterations -> %s should be a "
                            "positive integer or Automatic.", "the given value");
                goto fail;
            }
            P->maxit = v->data.integer;
            P->fm_opts[P->nfm_opts++] = o;
        } else if (nm == SYM_AccuracyGoal || nm == SYM_PrecisionGoal) {
            double dg;
            if (!fm_parse_goal(v, &dg)) {
                ff_msg("ioppf", "Value of option %s should be a number, Automatic or Infinity.", nm);
                goto fail;
            }
            if (nm == SYM_AccuracyGoal) ag = dg; else pg = dg;
            P->fm_opts[P->nfm_opts++] = o;
        } else if (nm == SYM_Gradient) {
            if (v->type == EXPR_STRING && strcmp(v->data.string, "FiniteDifference") == 0) P->fd = true;
            else if (ff_is_list(v)) P->user_grad = v;
            else if (!(v->type == EXPR_SYMBOL && v->data.symbol.name == SYM_Automatic)) {
                ff_msg("gdsm", "Value of option Gradient should be Automatic, "
                            "\"FiniteDifference\" or a list of derivatives of the model.");
                goto fail;
            }
        } else if (nm == SYM_EvaluationMonitor || nm == SYM_StepMonitor) {
            if (v->type == EXPR_SYMBOL && v->data.symbol.name == SYM_None) continue;
            if (nm == SYM_EvaluationMonitor) P->evalmon = v; else P->stepmon = v;
            P->fm_opts[P->nfm_opts++] = o;
        } else {
            char* t = expr_to_string(o);
            ff_msg("optx", "Unknown option %s in FindFit.", t ? t : "?");
            free(t);
            goto fail;
        }
    }

    /* ---- precision and goals ---- */
    switch (P->fo.wp_mode) {
        case FIT_WP_MPFR:     P->wp_bits = P->fo.wp_bits; break;
        case FIT_WP_AUTO:     P->wp_bits = fit_data_working_bits(data); break;
        case FIT_WP_MACHINE:  P->wp_bits = 0; break;
        case FIT_WP_INFINITY: P->wp_bits = -1; break;   /* exact: linear models only */
    }
#ifndef USE_MPFR
    if (P->wp_bits > 0) P->wp_bits = 0;
#endif
    {
        double wpd = P->wp_bits > 0 ? numeric_bits_to_digits(P->wp_bits) : NUMERIC_MACHINE_PRECISION_DIGITS;
        P->ag = ag >= 0.0 ? ag : wpd / 2.0;
        P->pg = pg >= 0.0 ? pg : wpd / 2.0;
    }

    /* ---- data, variables ---- */
    if (!fit_read_numeric_data(data, &P->n, &P->d, &P->X, &P->y)) {
        char* t = expr_to_string(data);
        ff_msg("fitd", "The first argument %s%s in FindFit is not a list or a "
                    "rectangular array of real numbers.", t && strlen(t) < 60 ? t : "",
                    t && strlen(t) < 60 ? "" : "(data)");
        free(t);
        goto fail;
    }
    {
        size_t nv = ff_is_list(vars) ? ff_len(vars) : 1;
        if (nv != P->d) {
            ff_msg("fdss", "Number of coordinates (%zu) is not equal to the number "
                        "of variables (%zu).", P->d, nv);
            goto fail;
        }
        P->vsym = calloc(P->d, sizeof(Expr*));
        P->vorig = calloc(P->d, sizeof(Expr*));
        for (size_t c = 0; c < P->d; c++) {
            Expr* s = ff_is_list(vars) ? ff_at(vars, c) : vars;
            /* a symbol, or an indexed variable t[1] (bound through an internal
             * symbol, as indexed parameters are; the reference fits in t[1]) */
            if (s->type != EXPR_SYMBOL && !(s->type == EXPR_FUNCTION && fm_is_var_atom(s))) {
                char* t = expr_to_string(s);
                ff_msg("ivar", "%s is not a valid variable.", t ? t : "?");
                free(t);
                goto fail;
            }
            P->vorig[c] = expr_copy(s);
            if (s->type == EXPR_SYMBOL) P->vsym[c] = expr_copy(s);
            else { P->vsym[c] = ff_internal_symbol('v', (size_t)g_ff_nactive, c); P->vindexed = true; }
        }
        P->xcol = calloc(P->d, sizeof(Expr*));
        for (size_t c = 0; c < P->d; c++) P->xcol[c] = ff_col_nd(P->X + c * P->n, P->n);
    }

    /* ---- model, constraints ---- */
    size_t ne = ff_is_list(exprspec) ? exprspec->data.function.arg_count : 0;
    if (ne >= 2) {
        P->model_user = expr_copy(ff_at(exprspec, 0));
        if (ne == 2) P->cons = expr_copy(ff_at(exprspec, 1));
        else {
            Expr** el = calloc(ne, sizeof(Expr*));
            for (size_t i = 1; i < ne; i++) el[i - 1] = expr_copy(ff_at(exprspec, i));
            P->cons = ff_list_take(el, ne - 1);
            free(el);
        }
        if (P->cons->type == EXPR_SYMBOL && P->cons->data.symbol.name == SYM_True) {
            expr_free(P->cons); P->cons = NULL;
        }
    } else {
        P->model_user = expr_copy(ff_is_list(exprspec) && ff_len(exprspec) == 1 ? ff_at(exprspec, 0) : exprspec);
    }

    /* ---- parameters ---- */
    if (!ff_parse_pars(P, pars, &p)) goto fail;
    for (size_t j = 0; j < P->k; j++)
        for (size_t c = 0; c < P->d; c++)
            if (expr_eq(P->porig[j], P->vorig[c])) {
                char* t = expr_to_string(P->vorig[c]);
                ff_msg("fitp", "%s is both a parameter and a variable.", t ? t : "?");
                free(t);
                goto fail;
            }
    P->psym = calloc(P->k, sizeof(Expr*));
    P->pfresh = calloc(P->k, sizeof(bool));
    {
        bool indexed = false;
        for (size_t j = 0; j < P->k; j++) {
            if (P->porig[j]->type == EXPR_SYMBOL) P->psym[j] = expr_copy(P->porig[j]);
            else { P->psym[j] = ff_internal_symbol('p', (size_t)g_ff_nactive, j); P->pfresh[j] = true; indexed = true; }
        }
        P->model = indexed ? nm_subst(P->model_user, P->porig, P->psym, P->k)
                           : expr_copy(P->model_user);
        if (P->user_grad) {
            if (ff_len(P->user_grad) != P->k) {
                ff_msg("gdsm", "The Gradient list must have one derivative per parameter.");
                goto fail;
            }
            Expr* g = indexed ? nm_subst(P->user_grad, P->porig, P->psym, P->k)
                              : expr_copy(P->user_grad);
            P->dmodel = calloc(P->k, sizeof(Expr*));
            for (size_t j = 0; j < P->k; j++) P->dmodel[j] = expr_copy(ff_at(g, j));
            expr_free(g);
        }
        if (P->vindexed) {                      /* t[1] -> its internal symbol */
            Expr* m2 = nm_subst(P->model, P->vorig, P->vsym, P->d);
            expr_free(P->model); P->model = m2;
            if (P->dmodel)
                for (size_t j = 0; j < P->k; j++) {
                    Expr* d2 = nm_subst(P->dmodel[j], P->vorig, P->vsym, P->d);
                    expr_free(P->dmodel[j]); P->dmodel[j] = d2;
                }
        }
    }
    /* ---- constraints: over the effective parameters ---- */
    if (P->cons) {
        bool any_indexed = false;
        for (size_t j = 0; j < P->k; j++) any_indexed |= P->pfresh[j];
        Expr* cps = any_indexed ? nm_subst(P->cons, P->porig, P->psym, P->k) : expr_copy(P->cons);
        if (!ff_cons_symbols_ok(P, cps)) {
            char* t = expr_to_string(P->cons);
            ff_msg("fitc", "The constraints %s involve symbols that are not parameters.",
                        t ? t : "?");
            free(t);
            expr_free(cps);
            goto fail;
        }
        if (ff_box_only(P, cps)) { expr_free(P->cons); P->cons = NULL; }
        else if (ff_contains_head(P->cons, SYM_Xor) || ff_contains_head(P->cons, SYM_Not) ||
                 ff_contains_head(P->cons, SYM_Nor) || ff_contains_head(P->cons, SYM_Nand) ||
                 ff_contains_head(P->cons, SYM_Implies)) {
            /* to disjunctive normal form, which NMinimize takes */
            Expr* dnf = eval_and_free(ff_fn1(SYM_LogicalExpand, expr_copy(P->cons)));
            expr_free(P->cons);
            P->cons = dnf;
        }
        expr_free(cps);
    }
    ff_register(P);
    ff_prepare_derivs(P);

    /* ---- solve ---- */
    bool quad_reg = P->fo.nreg == 0 || fit_reg_quadratic_only(&P->fo);
    bool lsq = P->fo.norm_kind == FIT_NORM_L2 && quad_reg && !P->cons;
    /* Newton's method on a sum of squares is Gauss-Newton: the LM arm.  On any
     * other objective FindMinimum's Newton needs a Hessian, which only the
     * explicit objective can give. */
    bool newton = P->method == FF_M_FINDMIN && P->method_name &&
                  strcmp(P->method_name->data.string, "Newton") == 0;
    if (newton && lsq) P->method = FF_M_LM;
    /* A non-smooth objective (1-norm, max-norm, deadzone, LASSO, TV, a kinked
     * norm function) under a gradient method: the method assumes a smooth
     * objective and stops on a kink -- Newton on a max-norm fit ended at a
     * maximum residual of 1.95 against 0.05, QuasiNewton 20% above the optimum
     * with a constraint.  FindFit::nsmooth, then the Automatic route
     * (reweighted least squares, or the explicit objective with a
     * derivative-free polish).  A derivative-free method is the user's to keep. */
    if (ff_is_nonsmooth(P) && ff_gradient_method(P)) {
        ff_msg("nsmooth", "The objective is not smooth, which Method -> %s assumes; "
                    "it was minimised by the methods for a non-smooth objective.",
                    P->method == FF_M_LM ? "\"LevenbergMarquardt\"" :
                    P->method_name ? P->method_name->data.string : "FindMinimum");
        P->method = FF_M_AUTO;
        P->method_name = NULL;
        newton = false;
    }
    /* A disjunction (a > 1 || b > 2) is NMinimize's: FindMinimum's local
     * methods take conjunctions only. */
    if (P->method == FF_M_AUTO && P->cons &&
        (ff_contains_head(P->cons, SYM_Or) || ff_contains_head(P->cons, SYM_Xor) ||
         ff_contains_head(P->cons, SYM_Not) || ff_contains_head(P->cons, SYM_Nor) ||
         ff_contains_head(P->cons, SYM_Nand)))
        P->method = FF_M_NMIN;
    bool general = !lsq || P->method == FF_M_NMIN || P->method == FF_M_FINDMIN;
    /* An affine model is Fit's problem whatever the norm or regularization
     * (Fit's pipeline falls back to its own minimiser where it must). */
    bool linear = P->method == FF_M_AUTO && !P->cons && !P->boxes && !P->evalmon &&
                  !P->stepmon && ff_is_linear(P);
    if (P->wp_bits < 0 && !linear) {
        ff_msg("wprec", "WorkingPrecision -> Infinity requires a model that is "
                    "linear in the parameters.");
        goto fail;
    }
    bool mp = P->wp_bits > 0;
    vals = calloc(P->k, sizeof(Expr*));
    if (linear && ff_solve_linear(P, &lin_coeffs)) {
        for (size_t j = 0; j < P->k; j++) {
            vals[j] = expr_copy(ff_at(lin_coeffs, j));
            double v; if (fit_value_to_double(vals[j], &v)) p[j] = v;
        }
        mp = P->wp_bits != 0;
    } else {
        if (linear && lin_coeffs) { expr_free(lin_coeffs); lin_coeffs = NULL; }
        if (P->wp_bits < 0) goto fail;
        ff_prepare_compile(P);
        if (!general || (!P->cons && P->method == FF_M_AUTO)) {
            /* least squares: the answer, or the warm start of arm 3 (where the
             * monitors are FindMinimum's to fire, not the warm start's) */
            Expr* em = P->evalmon; Expr* sm = P->stepmon;
            if (general) P->evalmon = P->stepmon = NULL;
            if (quad_reg && P->fo.nreg) P->S = fit_reg_stack(&P->fo, P->k, &P->ns);
            double F = 0.0;
            double* p_user = malloc(sizeof(double) * P->k);
            memcpy(p_user, p, sizeof(double) * P->k);
            FfLmStatus st = ff_lm(P, p, &F);
            P->evalmon = em; P->stepmon = sm;
            if (st == FF_LM_FAIL) {
                if (!general) {
                    free(p_user);
                    ff_msg("nrnum", "The model could not be evaluated to real "
                                "numbers at the data points for the current parameter values.");
                    goto fail;
                }
                memcpy(p, p_user, sizeof(double) * P->k);   /* start the general solver as given */
            } else if (!general && st == FF_LM_MAXIT) {
                ff_msg("cvmit", "Failed to converge to the requested accuracy or "
                            "precision within %lld iterations.", (long long)P->maxit);
            } else if (!general && st == FF_LM_STALL) {
                ff_msg("lstol", "The line search decreased the step size to within "
                            "the tolerance specified by AccuracyGoal and PrecisionGoal but was "
                            "unable to find a sufficient decrease in the norm of the residual.");
            }
            free(p_user);
            free(P->S); P->S = NULL; P->ns = 0;
        }
        bool explicit_done = false;
        /* An L1 / Huber / deadzone / LASSO / TV objective without constraints:
         * IRLS over the compiled weighted LM (also for Newton, which needs a
         * smooth objective -- the reference's Newton stalled at 0.376 against
         * 0.4175 on an L1 fit). */
        FitConvex cvx;
        bool cvx_ok = general && !P->cons && !P->boxes &&
                      P->method == FF_M_AUTO && fit_convex_init(&cvx, &P->fo, P->k);
        if (cvx_ok) {
            bool okc = ff_solve_convex(P, &cvx, p);
            fit_convex_free(&cvx);
            if (!okc) {
                ff_msg("nrnum", "The model could not be evaluated to real "
                            "numbers at the data points for the current parameter values.");
                goto fail;
            }
            explicit_done = true;
        }
        /* The explicit objective for Newton (it needs a Hessian) and for a
         * non-smooth objective: FindMinimum recognises the Abs / Max / kink
         * structure of an explicit 1-norm, max-norm or deadzone objective and
         * handles it (an L1 fit reached 0.4175 where a derivative-free search on
         * the opaque objective stalled at 0.4199); the opaque objective hides
         * that structure.  NMinimize needs values only. */
        if (cvx_ok) {
            /* solved above */
        } else if (general && (newton || (ff_is_nonsmooth(P) && P->method != FF_M_NMIN))) {
            ff_unbind(P);
            /* Under Method -> Automatic the polish below decides (and reports):
             * a gradient run stopping on a kink (lstol, cvmit) is not a failure. */
            bool polish = P->method == FF_M_AUTO && !P->cons &&
                          !(ff_epigraph(P, 0) && (P->fo.nreg == 0 || fit_reg_quadratic_only(&P->fo)));
            bool saved_q = g_fm_quiet;
            if (polish) g_fm_quiet = true;
            explicit_done = ff_general_explicit(P, p, 0, vals);
            g_fm_quiet = saved_q;
            if (!explicit_done) goto fail;
            for (size_t j = 0; j < P->k; j++) {
                fit_value_to_double(vals[j], &p[j]);
                expr_free(vals[j]); vals[j] = NULL;
            }
            if (ff_epigraph(P, 0)) ff_minimax_polish(P, p);
            /* A gradient-based search can stop on a kink of a non-smooth
             * objective (L1, deadzone): under Method -> Automatic a
             * derivative-free polish from its point decides, and the lower
             * objective wins. */
            if (polish) {
                double* q = malloc(sizeof(double) * P->k);
                memcpy(q, p, sizeof(double) * P->k);
                Expr* nm = expr_new_string("NelderMead");
                P->method_name = nm;
                bool okq = ff_general_explicit(P, q, 0, vals);
                P->method_name = NULL;
                expr_free(nm);
                if (okq) {
                    for (size_t j = 0; j < P->k; j++) {
                        fit_value_to_double(vals[j], &q[j]);
                        expr_free(vals[j]); vals[j] = NULL;
                    }
                    double fp, fq;
                    Expr* em = P->evalmon; P->evalmon = NULL;
                    if (ff_objective(P, q, &fq) && (!ff_objective(P, p, &fp) || fq < fp))
                        memcpy(p, q, sizeof(double) * P->k);
                    P->evalmon = em;
                } else {
                    for (size_t j = 0; j < P->k; j++) if (vals[j]) { expr_free(vals[j]); vals[j] = NULL; }
                }
                free(q);
            }
        } else if (general && !ff_solve_general(P, p)) {
            goto fail;
        }
        if (mp) {
#ifdef USE_MPFR
            ff_unbind(P);
            bool ok;
            if (general && ff_is_nonsmooth(P)) {
                /* The arbitrary-precision minimiser is a smooth (BFGS) method:
                 * at a kink of an L1 / max-norm / deadzone objective it cannot
                 * deliver the digits a WorkingPrecision promises, so the machine
                 * answer stands, labelled as such, rather than 30 digits of
                 * which most are wrong. */
                ok = false;
                ff_msg("nsmooth", "The objective is not smooth; the fit was "
                            "computed with machine precision.");
            } else if (general) {
                ok = ff_general_explicit(P, p, P->wp_bits, vals);
            } else {
                if (quad_reg && P->fo.nreg) P->S = fit_reg_stack(&P->fo, P->k, &P->ns);
                ok = ff_refine_mpfr(P, p, P->wp_bits, vals);
            }
            if (!ok) {
                ff_free_exprs(vals, P->k);
                vals = calloc(P->k, sizeof(Expr*));
                mp = false;
            }
#else
            mp = false;
#endif
        }
        if (!mp) for (size_t j = 0; j < P->k; j++) {
            if (vals[j]) expr_free(vals[j]);
            vals[j] = expr_new_real(p[j]);
        }
    }
    ff_unbind(P);

    /* ---- answer ---- */
    {
        Expr** rl = malloc(sizeof(Expr*) * P->k);
        for (size_t j = 0; j < P->k; j++) rl[j] = ff_fn2(SYM_Rule, expr_copy(P->porig[j]), expr_copy(vals[j]));
        Expr* rules = ff_list_take(rl, P->k);
        free(rl);
        if (!prop) out = rules;
        else {
            Expr** el = calloc(npidx ? npidx : 1, sizeof(Expr*));
            bool ok = true;
            for (size_t i = 0; i < npidx && ok; i++) {
                el[i] = ff_prop(P, pidx[i], rules, vals, mp, p);
                if (!el[i]) ok = false;
            }
            if (!ok) { ff_free_exprs(el, npidx); out = NULL; }
            else if (!plisted) { out = el[0]; free(el); }
            else { out = ff_list_take(el, npidx); free(el); }
            expr_free(rules);
        }
    }

fail:
    g_fm_name = saved_name;
    if (lin_coeffs) expr_free(lin_coeffs);
    if (vals) ff_free_exprs(vals, P->k);
    free(p);
    ff_problem_free(P);
    return out;
}

/* ================================================================== *
 *  FindMinimum[..., Method -> "LevenbergMarquardt"]                    *
 * ================================================================== */

/* ---- residual templates (anti-unification) ----
 *
 * A sum of squares built from data, Total[(a Exp[b xs] - ys)^2], reaches
 * FindMinimum as 10^5 separate residual expressions that differ only in their
 * numbers.  Differentiated and compiled term by term, LM took 12 s on such a
 * sum (and FindMinimum's quasi-Newton 48 s), where FindFit fits the same data
 * in 0.04 s.  ff_antiunify finds the template: the first residual with every
 * numeric leaf that varies across the residuals replaced by a data symbol,
 * those leaves read into columns.  The residual vector is then an ordinary
 * FindFit model over d data columns (with y = 0), compiled once over the
 * columns.  Any structural difference (a term that vanished for one data
 * point) declines, and the residuals are taken one by one as before. */

static bool ff_is_num_leaf(const Expr* e) {
    if (e->type == EXPR_INTEGER || e->type == EXPR_REAL || e->type == EXPR_BIGINT) return true;
#ifdef USE_MPFR
    if (e->type == EXPR_MPFR) return true;
#endif
    return e->type == EXPR_FUNCTION && e->data.function.head->type == EXPR_SYMBOL &&
           e->data.function.head->data.symbol.name == SYM_Rational && e->data.function.arg_count == 2;
}

/* Walk t (the template candidate) and e in lockstep; the l-th numeric leaf of
 * t pairs with e's, whose value goes to vals[l * stride + col]. */
static bool ff_au_walk(const Expr* t, const Expr* e, size_t* l, size_t L,
                       double* vals, size_t stride, size_t col) {
    if (ff_is_num_leaf(t)) {
        double v;
        if (*l >= L || !ff_is_num_leaf(e) || !fit_value_to_double(e, &v) || !isfinite(v)) return false;
        vals[(*l)++ * stride + col] = v;
        return true;
    }
    if (t->type != e->type) return false;
    switch (t->type) {
        case EXPR_SYMBOL: return t->data.symbol.name == e->data.symbol.name;
        case EXPR_STRING: return strcmp(t->data.string, e->data.string) == 0;
        case EXPR_FUNCTION: {
            size_t na = t->data.function.arg_count;
            if (e->data.function.arg_count != na) return false;
            if (!ff_au_walk(t->data.function.head, e->data.function.head, l, L, vals, stride, col)) return false;
            for (size_t i = 0; i < na; i++)
                if (!ff_au_walk(t->data.function.args[i], e->data.function.args[i], l, L, vals, stride, col))
                    return false;
            return true;
        }
        default: return false;                 /* an NDArray or other atom: not a template */
    }
}

static size_t ff_au_count(const Expr* t) {
    if (ff_is_num_leaf(t)) return 1;
    if (t->type != EXPR_FUNCTION) return 0;
    size_t c = ff_au_count(t->data.function.head);
    for (size_t i = 0; i < t->data.function.arg_count; i++) c += ff_au_count(t->data.function.args[i]);
    return c;
}

/* Copy t with numeric leaf l replaced by syms[col_of[l]] where col_of[l] != SIZE_MAX. */
static Expr* ff_au_build(const Expr* t, size_t* l, const size_t* col_of, Expr* const* syms) {
    if (ff_is_num_leaf(t)) {
        size_t c = col_of[(*l)++];
        return c == (size_t)-1 ? expr_copy((Expr*)t) : expr_copy(syms[c]);
    }
    if (t->type != EXPR_FUNCTION) return expr_copy((Expr*)t);
    Expr* h = ff_au_build(t->data.function.head, l, col_of, syms);
    size_t na = t->data.function.arg_count;
    Expr** a = malloc(sizeof(Expr*) * (na ? na : 1));
    for (size_t i = 0; i < na; i++) a[i] = ff_au_build(t->data.function.args[i], l, col_of, syms);
    Expr* r = expr_new_function(h, a, na);
    free(a);
    return r;
}

/* On success: *tmpl (owned) the residual template over the data symbols
 * syms[0..d-1] (owned), X (n x d column-major, owned).  Only for n >= 2 and
 * at most 64 varying leaves. */
static bool ff_antiunify(const Expr* resid, Expr** tmpl, Expr*** syms_out, double** X_out, size_t* d_out) {
    size_t n = ff_len(resid);
    if (n < 2) return false;
    const Expr* t = ff_at(resid, 0);
    size_t L = ff_au_count(t);
    if (L == 0 || L > 4096) return false;
    double* vals = malloc(sizeof(double) * L * n);    /* leaf-major: vals[l * n + i] */
    bool ok = true;
    for (size_t i = 0; i < n && ok; i++) {
        size_t l = 0;
        ok = ff_au_walk(t, ff_at(resid, i), &l, L, vals, n, i) && l == L;
    }
    size_t* col_of = malloc(sizeof(size_t) * L);
    size_t d = 0;
    if (ok)
        for (size_t l = 0; l < L; l++) {
            bool vary = false;
            for (size_t i = 1; i < n && !vary; i++) vary = vals[l * n + i] != vals[l * n];
            col_of[l] = vary ? d++ : (size_t)-1;
        }
    if (!ok || d == 0 || d > 64) { free(vals); free(col_of); return false; }
    double* X = malloc(sizeof(double) * n * d);
    Expr** syms = malloc(sizeof(Expr*) * d);
    for (size_t l = 0; l < L; l++)
        if (col_of[l] != (size_t)-1) memcpy(X + col_of[l] * n, vals + l * n, sizeof(double) * n);
    for (size_t c = 0; c < d; c++) syms[c] = ff_internal_symbol('z', (size_t)g_ff_nactive, c);
    size_t l = 0;
    *tmpl = ff_au_build(t, &l, col_of, syms);
    *syms_out = syms; *X_out = X; *d_out = d;
    free(vals); free(col_of);
    return true;
}

int find_fit_lm_residuals(Expr* resid, Expr** vars, size_t k, double* x,
                          const FmBox* boxes, int64_t maxit, double ag, double pg,
                          Expr* evalmon, Expr* stepmon, long bits,
                          Expr** result_vars, Expr** result, bool require_template) {
    *result = NULL;
    if (!ff_is_list(resid) || k == 0) return -1;
    Expr* tmpl = NULL; Expr** zs = NULL; double* X = NULL; size_t d = 0;
    bool templ = bits == 0 && ff_antiunify(resid, &tmpl, &zs, &X, &d);
    if (require_template && !templ) return -2;
    FfProblem* P = calloc(1, sizeof(FfProblem));
    P->id = g_ff_next_id++;
    P->n = ff_len(resid);
    P->d = 0;                                /* residual-vector mode: no data variables */
    P->k = k;
    P->y = calloc(P->n ? P->n : 1, sizeof(double));
    P->psym = calloc(k, sizeof(Expr*));
    P->porig = calloc(k, sizeof(Expr*));
    P->pfresh = calloc(k, sizeof(bool));
    for (size_t j = 0; j < k; j++) { P->psym[j] = expr_copy(vars[j]); P->porig[j] = expr_copy(vars[j]); }
    /* machine precision: the residuals as one template over data columns
     * (ff_antiunify); a WorkingPrecision keeps them one by one, so the
     * refinement sees their exact numbers */
    if (templ) {
        P->d = d;
        P->X = X;
        P->vsym = zs;
        P->xcol = calloc(d, sizeof(Expr*));
        for (size_t c = 0; c < d; c++) P->xcol[c] = ff_col_nd(P->X + c * P->n, P->n);
        P->model = tmpl;
        P->model_user = expr_copy(tmpl);
    } else {
        P->model = expr_copy(resid);
        P->model_user = expr_copy(resid);
    }
    if (boxes) { P->boxes = malloc(sizeof(FmBox) * k); memcpy(P->boxes, boxes, sizeof(FmBox) * k); }
    fit_opts_init(&P->fo);
    P->maxit = maxit > 0 ? maxit : FF_DEFAULT_MAXIT;
    P->ag = ag >= 0.0 ? ag : NUMERIC_MACHINE_PRECISION_DIGITS / 2.0;
    P->pg = pg >= 0.0 ? pg : NUMERIC_MACHINE_PRECISION_DIGITS / 2.0;
    P->evalmon = evalmon;
    P->stepmon = stepmon;
    P->wp_bits = bits;
    ff_register(P);
    ff_prepare_derivs(P);
    ff_prepare_compile(P);
    double F = 0.0;
    FfLmStatus st = ff_lm(P, x, &F);
    ff_unbind(P);
    Expr** vals = NULL;
    Expr* fexpr = NULL;
    if (st != FF_LM_FAIL) {
        vals = calloc(k, sizeof(Expr*));
#ifdef USE_MPFR
        /* at the working precision: the residuals' own numbers (the data in
         * them) numericalised there, as FindMinimum does its objective */
        if (bits > 0) {
            NumericSpec sp; sp.mode = NUMERIC_MODE_MPFR; sp.bits = bits;
            Expr* m2 = numericalize(P->model, sp);
            expr_free(P->model); P->model = m2;
            if (P->dmodel)
                for (size_t j = 0; j < k; j++) {
                    Expr* d2 = numericalize(P->dmodel[j], sp);
                    expr_free(P->dmodel[j]); P->dmodel[j] = d2;
                }
        }
        if (bits > 0 && ff_refine_mpfr(P, x, bits, vals)) {
            /* the sum of squares at the refined point, at the working precision */
            Expr** xs = NULL; Expr* ys = NULL;
            ff_data_lists(P, bits, &xs, &ys);
            Expr* r = ff_mpfr_column(P, P->model, vals, xs);
            ff_free_exprs(xs, 0);
            expr_free(ys);
            if (r) fexpr = eval_and_free(ff_fn1(SYM_Total, ff_fn2(SYM_Power, r, expr_new_integer(2))));
        } else
#endif
        {
            for (size_t j = 0; j < k; j++) { if (vals[j]) expr_free(vals[j]); vals[j] = expr_new_real(x[j]); }
            fexpr = expr_new_real(F);
        }
        if (!fexpr) fexpr = expr_new_real(F);
        Expr** rl = malloc(sizeof(Expr*) * k);
        for (size_t j = 0; j < k; j++) rl[j] = ff_fn2(SYM_Rule, expr_copy(result_vars[j]), vals[j]);
        free(vals);
        *result = ff_list_take((Expr*[]){ fexpr, ff_list_take(rl, k) }, 2);
        free(rl);
    }
    ff_problem_free(P);
    switch (st) {
        case FF_LM_CONV:  return 0;
        case FF_LM_MAXIT: return 1;
        case FF_LM_STALL: return 2;
        default:          return -1;
    }
}

/* ================================================================== *
 *  Registration                                                       *
 * ================================================================== */

void find_fit_init(void) {
    tc_register_unwind_counter(&g_ff_nactive);
    symtab_add_builtin(SYM_FindFit, builtin_findfit);
    symtab_get_def(SYM_FindFit)->attributes |= ATTR_PROTECTED;
    symtab_add_builtin("Internal`FindFitObjective", builtin_findfit_objective);
    symtab_get_def("Internal`FindFitObjective")->attributes |= ATTR_PROTECTED;
    symtab_add_builtin("Internal`FindFitGradient", builtin_findfit_gradient);
    symtab_get_def("Internal`FindFitGradient")->attributes |= ATTR_PROTECTED;
}
